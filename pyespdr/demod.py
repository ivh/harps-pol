"""Polarimetric demodulation of S2D spectra produced by the espdr pipeline.

The espdr science recipe extracts the two polarimetric beams into separate
products (fibre A and fibre B).  A HARPSpol observation is a cycle of 2 or 4
exposures taken at different retarder angles, possibly repeated for signal to
noise; combining them with the ratio method gives the Stokes parameter, the
intensity, and -- for 4-exposure cycles -- a null spectrum.

The sequence position of each exposure is taken from the retarder angle in the
header, not from the filename or the exposure time, because the science recipe
does not classify its products by angle and the workflow is free to hand us the
frames in any order.
"""

from __future__ import annotations

import os
import re
from collections.abc import Sequence
from dataclasses import dataclass, field

import numpy as np
from astropy.io import fits
from scipy.interpolate import PchipInterpolator

PRO_CATG_I = "S2D_POL_I"
PRO_CATG_STOKES = "S2D_POL_STOKES"
PRO_CATG_NULL = "S2D_POL_NULL"

TAGS_A = ("S2D_A", "S2D_BLAZE_A")
TAGS_B = ("S2D_B", "S2D_BLAZE_B")

RECIPE_NAME = "espdr_demod_pol"

_RET_KEY = re.compile(r"^ESO INS RET(\d+) POS$")

#: Retarder unit -> (multiple of the plate angle the beams respond to,
#: {that phase: (Stokes parameter, which way round the beams are)}).  RET25 is
#: the quarter-wave plate, swapping the V beams every 90 degrees; RET50 the
#: half-wave plate, swapping the Q beams every 45 degrees, with U 22.5 degrees
#: off.  Checked against archive OBs named for what they measure:
#: kappa-Pav-Stokes-Q (111.24ZW.001) runs RET50 at 0/45/90/135 and
#: kappa-Pav-Stokes-U at 22.5/67.5/112.5/157.5.
MODULATION = {
    25: (2, {90: ("V", +1), 270: ("V", -1)}),
    50: (4, {0: ("Q", +1), 90: ("U", +1), 180: ("Q", -1), 270: ("U", -1)}),
}

#: Observing template suffix -> the Stokes parameters it can measure, to catch
#: a header whose retarder disagrees with the template.
TEMPLATE_STOKES = {"cir": {"V"}, "lin": {"Q", "U"}}

#: The ratio method needs no more than two pairs per cycle; a longer run of
#: distinct angles (RET50 at 0, 45, ..., 315) is two cycles.
MAX_CYCLE = 4

#: Two orders are the same order if their first wavelength agrees to this many
#: Angstrom.  Adjacent echelle orders start ~40 A apart, so this is very loose.
ORDER_MATCH_TOL = 1.0

#: Retarder angles are compared modulo 360 with this tolerance, in degrees.
ANGLE_TOL = 1.0


@dataclass
class Spectrum:
    """One S2D file: the beam of one fibre at one retarder angle."""

    filename: str
    fiber: str
    angle: float
    retarder: int
    mjd: float
    wave: np.ndarray
    dll: np.ndarray
    flux: np.ma.MaskedArray
    err: np.ma.MaskedArray
    header: fits.Header = field(repr=False)
    tpl_id: str = ""
    tpl_name: str = ""
    tpl_start: str = ""
    expno: int = 0

    @property
    def norders(self) -> int:
        return self.flux.shape[0]

    @property
    def stokes(self) -> str:
        return modulation(self.retarder, self.angle)[0]

    @property
    def sign(self) -> int:
        return modulation(self.retarder, self.angle)[1]

    @property
    def template(self) -> tuple[str, str]:
        """Identity of the observing template this exposure belongs to."""
        return (self.tpl_id, self.tpl_start)


def retarder_angle(header: fits.Header) -> tuple[int, float]:
    """Return (retarder unit number, angle in degrees) from an S2D header."""
    found = [(int(m.group(1)), header[key]) for key in header
             if (m := _RET_KEY.match(str(key)))]
    if not found:
        raise ValueError("No 'ESO INS RET<n> POS' keyword found; "
                         "is this a polarimetric observation?")
    if len(found) > 1:
        raise ValueError(f"More than one retarder unit in header: "
                         f"{[n for n, _ in found]}")
    unit, angle = found[0]
    return unit, float(angle) % 360.0


def modulation(unit: int, angle: float) -> tuple[str, int]:
    """(Stokes parameter, beam sign) that retarder ``unit`` at ``angle`` gives."""
    try:
        factor, states = MODULATION[unit]
    except KeyError:
        raise ValueError(f"Unknown retarder unit RET{unit}") from None
    phase = (factor * angle) % 360.0
    for centre, state in states.items():
        if abs((phase - centre + 180.0) % 360.0 - 180.0) <= factor * ANGLE_TOL:
            return state
    stokes = "/".join(sorted({st for st, _ in states.values()}))
    raise ValueError(f"RET{unit} at {angle:g} deg is not a position that "
                     f"modulates Stokes {stokes}")


def read_s2d(filename: str, fiber: str) -> Spectrum:
    """Load flux, error and barycentric vacuum wavelengths from an S2D file."""
    with fits.open(filename) as hdul:
        header = hdul[0].header.copy()
        flux = hdul["SCIDATA"].data
        wave = hdul["WAVEDATA_VAC_BARY"].data
        dll = hdul["DLLDATA_VAC_BARY"].data
        err = hdul["ERRDATA"].data

    mask = (flux == 0) | np.isnan(flux)
    retarder, angle = retarder_angle(header)
    return Spectrum(
        filename=filename,
        fiber=fiber,
        angle=angle,
        retarder=retarder,
        mjd=float(header["MJD-OBS"]),
        wave=wave,
        dll=dll,
        flux=np.ma.array(flux, mask=mask),
        err=np.ma.array(err, mask=mask),
        header=header,
        tpl_id=str(header.get("ESO TPL ID", "")),
        tpl_name=str(header.get("ESO TPL NAME", "")),
        tpl_start=str(header.get("ESO TPL START", "")),
        expno=int(header.get("ESO TPL EXPNO", 0)),
    )


def match_orders(wave_a: np.ndarray, wave_b: np.ndarray) -> np.ndarray:
    """Index array selecting the orders of A that also exist in B.

    Fibre B is extracted with one order fewer than fibre A.  Rather than
    hard-coding which one is missing, match the orders by their first
    wavelength; the wavelength scales are not rewritten by the demodulation, so
    they have to correspond anyway.
    """
    dist = np.abs(wave_b[:, 0][:, None] - wave_a[:, 0][None, :])
    idx = dist.argmin(axis=1)
    worst = dist[np.arange(len(idx)), idx].max()
    if worst > ORDER_MATCH_TOL:
        raise ValueError(f"Could not match orders between fibres: worst "
                         f"start-wavelength mismatch is {worst:.3f} A")
    if len(set(idx)) != len(idx):
        raise ValueError("Order matching between fibres is not one-to-one")
    return idx


def order_sequence(specs: Sequence[Spectrum]) -> list[Spectrum]:
    """Put the exposures of one fibre into demodulation order, by angle.

    The ratio method pairs an exposure with the beams one way round with one
    that has them swapped, the former first: (45, 135) and (225, 315) for V,
    (0, 45) and (90, 135) for Q, (22.5, 67.5) and (112.5, 157.5) for U.  The
    beam sign comes from the angle, so a sequence that starts on a swapped
    position still gets the Stokes parameter the right way up.
    """
    n = len(specs)
    if n not in (2, 4):
        raise ValueError(f"Need 2 or 4 exposures per fibre, got {n}")

    units = {s.retarder for s in specs}
    if len(units) != 1:
        raise ValueError(f"Exposures use different retarder units: {units}")

    ordered = sorted(specs, key=lambda s: (s.angle, s.mjd))
    angles = [s.angle for s in ordered]
    if len(set(angles)) != n:
        raise ValueError(f"Repeated retarder angles in sequence: {angles}. "
                         f"Split the template into sub-sequences first.")

    stokes = {s.stokes for s in ordered}
    if len(stokes) != 1:
        raise ValueError(f"Sequence mixes Stokes {sorted(stokes)} at angles "
                         f"{angles}; split it with split_stokes first")

    plus = [s for s in ordered if s.sign > 0]
    minus = [s for s in ordered if s.sign < 0]
    if len(plus) != len(minus):
        raise ValueError(
            f"Retarder angles {angles} put the beams one way round "
            f"{len(plus)} times and swapped {len(minus)} times; the ratio "
            f"method needs as many of each")
    return [s for pair in zip(plus, minus) for s in pair]


def stokes_parameter(specs: Sequence[Spectrum]) -> str:
    """Which Stokes parameter this sequence measures.

    The retarder unit and angle decide it; the observing template
    (``HARPS_pol_obs_cir`` / ``_lin``) only has to agree.
    """
    found = {s.stokes for s in specs}
    if len(found) != 1:
        raise ValueError(f"Sequence mixes Stokes {sorted(found)}; split it "
                         f"with split_stokes first")
    stokes = found.pop()

    name = specs[0].tpl_name
    suffix = name.rsplit("_", 1)[-1].lower() if name else ""
    allowed = TEMPLATE_STOKES.get(suffix)
    if allowed is not None and stokes not in allowed:
        raise ValueError(
            f"Retarder angles say Stokes {stokes}, but template {name!r} "
            f"measures {'/'.join(sorted(allowed))}")
    return stokes


def split_stokes(specs: Sequence[Spectrum]) -> dict[str, list[Spectrum]]:
    """Group one fibre's exposures by the Stokes parameter they measure.

    A linear template may interleave Q and U -- RET50 at 0, 22.5, 45, 67.5 is
    common in the archive -- and each is demodulated on its own.
    """
    groups: dict[str, list[Spectrum]] = {}
    for spec in specs:
        groups.setdefault(spec.stokes, []).append(spec)
    return dict(sorted(groups.items()))


def split_cycles(specs: Sequence[Spectrum]) -> list[list[Spectrum]]:
    """Split one fibre's exposures into demodulation cycles.

    A longer template is just the 2- or 4-exposure cycle repeated for signal to
    noise, so walk the exposures in template order and start a new cycle
    whenever a retarder angle comes round again or the cycle is full.  Each
    cycle is then put in angle order by :func:`order_sequence`.
    """
    if not specs:
        raise ValueError("No exposures to split into cycles")

    templates = {s.template for s in specs}
    if len(templates) > 1:
        raise ValueError(f"Exposures come from {len(templates)} different "
                         f"observing templates: {sorted(templates)}")

    cycles: list[list[Spectrum]] = []
    current: list[Spectrum] = []
    seen: set[float] = set()
    for spec in sorted(specs, key=lambda s: (s.expno, s.mjd)):
        if spec.angle in seen or len(current) == MAX_CYCLE:
            cycles.append(current)
            current, seen = [], set()
        current.append(spec)
        seen.add(spec.angle)
    cycles.append(current)

    lengths = {len(c) for c in cycles}
    if len(lengths) > 1:
        raise ValueError(f"Template splits into cycles of unequal length: "
                         f"{[len(c) for c in cycles]}")
    return [order_sequence(c) for c in cycles]


def _ratio(seq: Sequence[Spectrum], invert: bool,
           swap: bool) -> np.ma.MaskedArray:
    """Product of the intra-pair flux ratios of one fibre.

    Fibre B is built the other way up than fibre A (``invert``) because the
    retarder swaps the two beams between the fibres.  ``swap`` inverts every
    pair but the first, which is what turns the Stokes demodulation into the
    null demodulation.
    """
    out = None
    for k, (first, second) in enumerate(zip(seq[0::2], seq[1::2])):
        flip = invert ^ (swap and k > 0)
        ratio = first.flux / second.flux if flip else second.flux / first.flux
        out = ratio if out is None else out * ratio
    return out


def _relative_error(specs: Sequence[Spectrum]) -> np.ma.MaskedArray:
    """Relative error of the ratio R.

    Every spectrum enters R exactly once, as a numerator or a denominator, so
    the relative errors simply add in quadrature regardless of which.  Pass the
    fibre-aligned spectra: R lives on fibre A's grid and its error has to as
    well.
    """
    return np.sqrt(sum((s.err / s.flux) ** 2 for s in specs))


def demodulate(seq_a: Sequence[Spectrum], seq_b: Sequence[Spectrum],
               null: bool = True) -> dict[str, np.ndarray]:
    """Ratio-method demodulation of a 2- or 4-exposure polarimetric sequence.

    ``seq_a`` and ``seq_b`` must already be in angle order and matched to each
    other exposure by exposure.  Returns intensity, Stokes and (for a
    4-exposure sequence) null spectra with their errors, all on the wavelength
    scale of fibre B's orders.
    """
    npairs = len(seq_a) // 2
    if len(seq_b) != len(seq_a):
        raise ValueError("Fibre A and B sequences have different lengths")
    if null and npairs < 2:
        raise ValueError("A null spectrum needs 4 exposures")

    # Restrict fibre A to the orders that fibre B also has.
    keep = match_orders(seq_a[0].wave, seq_b[0].wave)
    seq_a = [_select_orders(s, keep) for s in seq_a]
    _check_wavelengths([s.wave for s in seq_a] + [s.wave for s in seq_b])

    wave_a = seq_a[0].wave
    wave_b = seq_b[0].wave
    dll_a = seq_a[0].dll
    allspec = [s for pair in zip(seq_a, seq_b) for s in pair]

    # The two fibres are sampled about 0.3 pixels apart, so fibre B has to be
    # put on fibre A's grid before they are co-added.  Exposure to exposure
    # within one fibre the grids drift by only ~0.03 pixels (the barycentric
    # velocity moves a few tens of m/s across a sequence), which is not worth
    # a further interpolation.
    aligned = [s if s.fiber == "A" else resample_spectrum(s, wave_a, dll_a)
               for s in allspec]

    nspec = len(aligned)
    intensity = sum(s.flux for s in aligned) / nspec
    intensity_err = np.sqrt(sum(s.err**2 for s in aligned)) / nspec

    # The ratio itself is resampled as a ratio rather than built from the
    # aligned fluxes -- a ratio has the continuum divided out and interpolates
    # better -- but its error has to come from the aligned spectra, so that it
    # lands on the same grid as the value it belongs to.
    rel_err = _relative_error(aligned)
    out: dict[str, np.ndarray] = {
        "I": intensity,
        "I_ERR": intensity_err,
        "NEXP": len(seq_a),
    }

    exponent = 1.0 / (2 * npairs)
    for name, swap in (("STOKES", False), ("NULL", True)):
        if name == "NULL" and not null:
            continue
        ratio_a = _ratio(seq_a, invert=False, swap=swap)
        ratio_b = _resample_to(_ratio(seq_b, invert=True, swap=swap),
                               wave_b, wave_a)
        ratio = ratio_a * ratio_b

        root = ratio**exponent
        value = (root - 1.0) / (root + 1.0)
        # dX/dR for X = (R**p - 1)/(R**p + 1)
        dvalue = 2.0 * exponent * ratio ** (exponent - 1.0) / (root + 1.0) ** 2
        out[name] = value
        out[f"{name}_ERR"] = np.abs(dvalue) * ratio * rel_err

    return out


def demodulate_cycles(cycles_a: Sequence[Sequence[Spectrum]],
                      cycles_b: Sequence[Sequence[Spectrum]],
                      null: bool = True) -> dict[str, np.ndarray]:
    """Demodulate each cycle of a template separately, then combine them.

    Each cycle is demodulated on its own rather than folded into one long
    ratio, so that a cycle taken in worse conditions cannot quietly drag the
    others and so that every cycle gets its own null.  The Stokes and null
    spectra are then combined by inverse-variance weighting; the intensity is
    the plain mean, as it already is within a cycle.
    """
    if len(cycles_a) != len(cycles_b):
        raise ValueError(f"{len(cycles_a)} cycles in fibre A but "
                         f"{len(cycles_b)} in fibre B")

    per_cycle = [demodulate(a, b, null=null)
                 for a, b in zip(cycles_a, cycles_b)]
    if len(per_cycle) == 1:
        out = dict(per_cycle[0])
        out["NCYCLE"] = 1
        return out

    _check_wavelengths([c[0].wave for c in cycles_b])

    n = len(per_cycle)
    out: dict[str, np.ndarray] = {
        "I": sum(p["I"] for p in per_cycle) / n,
        "I_ERR": np.sqrt(sum(p["I_ERR"] ** 2 for p in per_cycle)) / n,
        "NEXP": sum(p["NEXP"] for p in per_cycle),
        "NCYCLE": n,
    }
    for key in ("STOKES", "NULL"):
        if key not in per_cycle[0]:
            continue
        weights = [1.0 / p[f"{key}_ERR"] ** 2 for p in per_cycle]
        total = sum(weights)
        out[key] = sum(w * p[key] for w, p in zip(weights, per_cycle)) / total
        out[f"{key}_ERR"] = 1.0 / np.sqrt(total)
    return out


def _select_orders(spec: Spectrum, keep: np.ndarray) -> Spectrum:
    return Spectrum(
        filename=spec.filename,
        fiber=spec.fiber,
        angle=spec.angle,
        retarder=spec.retarder,
        mjd=spec.mjd,
        wave=spec.wave[keep],
        dll=spec.dll[keep],
        flux=spec.flux[keep],
        err=spec.err[keep],
        header=spec.header,
        tpl_id=spec.tpl_id,
        tpl_name=spec.tpl_name,
        tpl_start=spec.tpl_start,
        expno=spec.expno,
    )


def _resample_to(values: np.ma.MaskedArray, wave_from: np.ndarray,
                 wave_to: np.ndarray) -> np.ma.MaskedArray:
    """Interpolate a per-order quantity onto another wavelength scale.

    Monotonic cubic (PCHIP) rather than linear: at the ~0.3 pixel offset
    between the two fibres' grids, linear interpolation broadens a
    HARPS-sampled line by 6.3% and this by 2.4%.  Being monotonic it also
    cannot overshoot the way a natural cubic spline can across a line core or a
    masked gap, which for a flux ratio would mean going negative.

    Only the unmasked samples enter the interpolation, so a masked pixel does
    not poison the output around it.
    """
    data = np.ma.getdata(values)
    mask = np.ma.getmaskarray(values) | ~np.isfinite(data)

    out = np.empty_like(data, dtype=float)
    out_mask = np.zeros(mask.shape, dtype=bool)
    for i in range(data.shape[0]):
        good = ~mask[i]
        if good.sum() < 2:
            out[i] = np.nan
            out_mask[i] = True
            continue
        out[i] = PchipInterpolator(wave_from[i][good], data[i][good],
                                   extrapolate=True)(wave_to[i])
        out_mask[i] = _transfer_mask(mask[i], wave_from[i], wave_to[i])
    return np.ma.array(out, mask=out_mask)


def _bin_edges(wave: np.ndarray, dll: np.ndarray) -> np.ndarray:
    """Pixel edges of one order, as espdr_rebin builds them."""
    edges = np.concatenate([wave - dll / 2.0, [wave[-1] + dll[-1] / 2.0]])
    if np.any(np.diff(edges) <= 0):
        raise ValueError("Wavelength bin edges are not increasing")
    return edges


def _transfer_mask(mask: np.ndarray, wave_from: np.ndarray,
                   wave_to: np.ndarray) -> np.ndarray:
    """Carry a mask across grids, widening it by the samples it can reach."""
    return np.interp(wave_to, wave_from, mask.astype(float),
                     left=1.0, right=1.0) > 0.0


def _rebin_conservative(values: np.ndarray, edges_from: np.ndarray,
                        edges_to: np.ndarray) -> np.ndarray:
    """Flux-conserving rebin: difference a monotonic cubic cumulative sum.

    Total flux is exact by telescoping whatever the interpolant, and the
    monotonic cubic keeps the line width (see :func:`_resample_to`).  This is
    espdr_rebin's algorithm with gsl_interp_cspline swapped for PCHIP, which
    cannot overshoot into negative flux.
    """
    cumulative = np.concatenate([[0.0], np.cumsum(values)])
    return np.diff(PchipInterpolator(edges_from, cumulative,
                                     extrapolate=True)(edges_to))


def resample_spectrum(spec: Spectrum, wave_to: np.ndarray,
                      dll_to: np.ndarray) -> Spectrum:
    """Put a spectrum's flux and error onto another wavelength scale.

    Used to align fibre B with fibre A before co-adding them into the
    intensity; the two fibres are sampled about 0.3 pixels apart, so summing
    them as they come smears the result.

    The variance goes through the same conservative operator as the flux.  That
    is an approximation: resampling correlates neighbouring output pixels and
    no covariance is tracked, exactly as in HDRL and espdr_rebin.
    """
    flux = np.ma.getdata(spec.flux)
    err = np.ma.getdata(spec.err)
    mask = np.ma.getmaskarray(spec.flux) | ~np.isfinite(flux)

    new_flux = np.empty_like(flux, dtype=float)
    new_err = np.empty_like(err, dtype=float)
    new_mask = np.zeros(mask.shape, dtype=bool)
    for i in range(flux.shape[0]):
        edges_from = _bin_edges(spec.wave[i], spec.dll[i])
        edges_to = _bin_edges(wave_to[i], dll_to[i])
        clean_flux = np.where(mask[i], 0.0, flux[i])
        clean_var = np.where(mask[i], 0.0, err[i] ** 2)
        new_flux[i] = _rebin_conservative(clean_flux, edges_from, edges_to)
        new_err[i] = np.sqrt(
            np.abs(_rebin_conservative(clean_var, edges_from, edges_to)))
        new_mask[i] = _transfer_mask(mask[i], spec.wave[i], wave_to[i])

    return Spectrum(
        filename=spec.filename,
        fiber=spec.fiber,
        angle=spec.angle,
        retarder=spec.retarder,
        mjd=spec.mjd,
        wave=wave_to,
        dll=dll_to,
        flux=np.ma.array(new_flux, mask=new_mask),
        err=np.ma.array(new_err, mask=new_mask),
        header=spec.header,
        tpl_id=spec.tpl_id,
        tpl_name=spec.tpl_name,
        tpl_start=spec.tpl_start,
        expno=spec.expno,
    )


def _check_wavelengths(waves: Sequence[np.ndarray], delta: float = 0.1) -> None:
    """All frames and fibres must share the same order start wavelengths."""
    reference = waves[0]
    for order in range(reference.shape[0]):
        starts = [w[order][0] for w in waves]
        if not np.allclose(starts, reference[order][0], atol=delta):
            raise ValueError(f"Order {order} wavelengths disagree between "
                             f"frames: {starts}")


def write_products(template: Spectrum, products: dict[str, np.ndarray],
                   inputs: Sequence[Spectrum], stokes: str,
                   outdir: str | None = None,
                   version: str = "0.1") -> list[tuple[str, str]]:
    """Write the demodulated spectra as S2D files, one per product.

    The first exposure of fibre B is used as the template, because fibre B
    carries the order set the products are on.  The products themselves are on
    fibre A's grid, though -- :func:`demodulate` resamples fibre B onto it -- so
    the wavelength extensions are replaced by those of the same exposure's
    fibre A, restricted to the matched orders.  Left as fibre B's, every line
    would be labelled ~0.3 pixels (some 0.25 km/s) to the red.

    Products land next to their inputs unless ``outdir`` says otherwise; a
    recipe run under pyesorex passes ``"."``, since pyesorex collects products
    from the working directory.
    """
    if outdir is None:
        outdir = os.path.dirname(template.filename)
    base = os.path.basename(template.filename)
    for tag in TAGS_B:
        if base.endswith(f"_{tag}.fits"):
            suffix = tag
            break
    else:
        raise ValueError(f"Template {base!r} is not a fibre B S2D product")

    twin = _fibre_a_twin(template, inputs)
    keep = match_orders(twin.wave, template.wave)
    with fits.open(twin.filename) as hdul_a:
        grid = {ext: hdul_a[ext].data[keep].copy() for ext in WAVE_EXTENSIONS
                if ext in hdul_a}

    written: list[tuple[str, str]] = []
    todo = [(PRO_CATG_I, "I", "I_ERR"), (PRO_CATG_STOKES, "STOKES", "STOKES_ERR")]
    if "NULL" in products:
        todo.append((PRO_CATG_NULL, "NULL", "NULL_ERR"))

    for catg, flux_key, err_key in todo:
        outname = os.path.join(outdir, base.replace(f"_{suffix}.fits", f"_{catg}.fits"))
        with fits.open(template.filename) as hdul:
            hdul["SCIDATA"].data = _filled(products[flux_key])
            hdul["ERRDATA"].data = _filled(products[err_key])
            for ext, data in grid.items():
                hdul[ext].data = data
            _set_product_header(hdul[0].header, catg, inputs, stokes,
                                version, int(products.get("NCYCLE", 1)))
            hdul.writeto(outname, overwrite=True)
        written.append((outname, catg))
    return written


#: The per-pixel wavelength and pixel-width extensions of an S2D file.
WAVE_EXTENSIONS = ("WAVEDATA_VAC_BARY", "WAVEDATA_AIR_BARY",
                   "DLLDATA_VAC_BARY", "DLLDATA_AIR_BARY")


def _fibre_a_twin(template: Spectrum, inputs: Sequence[Spectrum]) -> Spectrum:
    """The fibre A spectrum from the same exposure as a fibre B one."""
    for spec in inputs:
        if (spec.fiber == "A" and abs(spec.mjd - template.mjd) < 1e-9
                and abs(spec.angle - template.angle) < 1e-6):
            return spec
    raise ValueError(f"No fibre A input from the exposure of {template.filename}")


def _filled(a) -> np.ndarray:
    return a.filled(np.nan) if isinstance(a, np.ma.MaskedArray) else a


#: A FITS card is 80 characters: "HIERARCH " + keyword + " = " + 'value'.
_CARD_LENGTH = 80


def _card_value(keyword: str, value: str) -> str:
    """Trim a string so ``HIERARCH <keyword> = '<value>'`` still fits a card.

    astropy has no CONTINUE convention for HIERARCH keywords, so an over-long
    value raises rather than wrapping.  The tail of a filename is the
    distinctive part, so that is what is kept.
    """
    room = _CARD_LENGTH - len("HIERARCH " + keyword + " = ") - 2
    if len(value) <= room:
        return value
    return "..." + value[-(room - 3):]


def _input_name(spec: Spectrum) -> str:
    """Filename of an input, with the tag left to the adjacent CATG keyword.

    Without dropping it, a blaze-corrected product's name overflows the card.
    """
    name = os.path.basename(spec.filename)
    catg = str(spec.header.get("ESO PRO CATG", ""))
    if catg and name.endswith(f"_{catg}.fits"):
        return name[: -len(f"_{catg}.fits")] + ".fits"
    return name


def _next_rec_index(header: fits.Header) -> int:
    used = {int(m.group(1)) for key in header
            if (m := re.match(r"^ESO PRO REC(\d+) ID$", str(key)))}
    return max(used, default=0) + 1


def _set_product_header(header: fits.Header, catg: str,
                        inputs: Sequence[Spectrum], stokes: str,
                        version: str, ncycles: int = 1) -> None:
    """Stamp DFS product keywords on a header inherited from the template.

    Without this the products keep the template's ``ESO PRO CATG`` and claim to
    be S2D_B.  Full provenance would come from ``cpl.dfs`` once the recipe is
    built against the pipeline proper; what is set here is the subset that
    matters for classification and for tracing the inputs.
    """
    # An earlier version of this code wrote a literal 'PRO_CATG' keyword, which
    # is not the hierarchical DFS one and left the inherited S2D_B in place.
    if "PRO_CATG" in header:
        del header["PRO_CATG"]
    header["ESO PRO CATG"] = catg
    header["ESO PRO TECH"] = "ECHELLE,POLARIMETRY"
    header["ESO PRO TYPE"] = "REDUCED"

    rec = _next_rec_index(header)
    new = {
        f"ESO PRO REC{rec} ID": RECIPE_NAME,
        f"ESO PRO REC{rec} PIPE ID": f"pyespdr/{version}",
        f"ESO PRO REC{rec} PARAM1 NAME": "nexp",
        f"ESO PRO REC{rec} PARAM1 VALUE": str(len(inputs) // 2),
        "ESO QC POL NCYCLE": ncycles,
        "ESO QC POL ANGLES": ",".join(
            f"{s.angle:g}" for s in inputs if s.fiber == "A"),
        "ESO QC POL STOKES": stokes,
    }
    for i, spec in enumerate(inputs, start=1):
        key = f"ESO PRO REC{rec} RAW{i} NAME"
        new[key] = _card_value(key, _input_name(spec))
        new[f"ESO PRO REC{rec} RAW{i} CATG"] = spec.header.get("ESO PRO CATG", "")

    for key, value in new.items():
        # The explicit prefix keeps astropy from warning about long keywords.
        header[f"HIERARCH {key}"] = value
