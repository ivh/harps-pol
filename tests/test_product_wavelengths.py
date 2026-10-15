"""The products carry the wavelengths of the grid their values are on.

demodulate() puts fibre B onto fibre A's grid, while write_products() uses a
fibre B file as the template.  The template's wavelength extensions must not
survive into the products, or every line is labelled with fibre B's grid, some
0.3 pixels off.  Synthetic data, so this runs without the reference set.
"""

import os

import numpy as np
import pytest
from astropy.io import fits

from pyespdr.demod import demodulate_cycles, read_s2d, split_cycles, write_products

C_KMS = 299792.458
NPIX = 600
DLAM = 0.0134            # A per pixel, HARPS near 5300 A
OFFSET_PX = 0.31         # median offset of fibre B's grid from fibre A's
SIGMA_PX = 3.18 / 2.3548  # HARPS samples a line FWHM with 3.18 pixels
WAVE_EXTENSIONS = ("WAVEDATA_VAC_BARY", "WAVEDATA_AIR_BARY",
                   "DLLDATA_VAC_BARY", "DLLDATA_AIR_BARY")
START = (5300.0, 5340.0)


def _line(wave, centre):
    return 1.0 - 0.6 * np.exp(-0.5 * ((wave - centre) / (SIGMA_PX * DLAM)) ** 2)


def _write(path, wave, flux, catg, angle, mjd, expno):
    hdr = fits.Header()
    hdr["MJD-OBS"] = mjd
    hdr["HIERARCH ESO INS RET25 POS"] = angle
    hdr["HIERARCH ESO TPL ID"] = "HARPS_pol_obs_all"
    hdr["HIERARCH ESO TPL NAME"] = "HARPS_pol_obs_cir"
    hdr["HIERARCH ESO TPL START"] = "2024-01-02T00:36:00"
    hdr["HIERARCH ESO TPL EXPNO"] = expno
    hdr["HIERARCH ESO PRO CATG"] = catg
    hdr["HIERARCH ESO PRO TYPE"] = "REDUCED"
    hdr["HIERARCH ESO PRO TECH"] = "ECHELLE"
    hdus = [fits.PrimaryHDU(header=hdr)]
    for name, data in [("SCIDATA", flux), ("ERRDATA", np.sqrt(flux)),
                       ("WAVEDATA_VAC_BARY", wave),
                       ("WAVEDATA_AIR_BARY", wave / 1.000277),
                       ("DLLDATA_VAC_BARY", np.full_like(wave, DLAM)),
                       ("DLLDATA_AIR_BARY", np.full_like(wave, DLAM / 1.000277))]:
        hdus.append(fits.ImageHDU(data, name=name))
    fits.HDUList(hdus).writeto(path)


@pytest.fixture
def sequence(tmp_path):
    """A 4-exposure V sequence with one unpolarised line per order.

    Fibre A has an extra order that fibre B lacks, as in the real products.
    """
    pix = np.arange(NPIX, dtype=float)
    wave_a = np.array([s + pix * DLAM for s in (*START, 5380.0)])
    wave_b = wave_a[:2] + OFFSET_PX * DLAM
    centres = wave_a[:2, NPIX // 2] + 0.137 * DLAM
    specs = []
    for k, angle in enumerate((45.0, 135.0, 225.0, 315.0)):
        for fiber, wave in (("A", wave_a), ("B", wave_b)):
            flux = np.ones_like(wave) * 5e4
            flux[:2] *= _line(wave[:2], centres[:, None])
            path = os.path.join(tmp_path, f"r.HARPS.T{k}_S2D_{fiber}.fits")
            _write(path, wave, flux, f"S2D_{fiber}", angle, 60311.0 + k * 0.01, k + 1)
            specs.append(read_s2d(path, fiber))
    return specs, wave_a[:2], centres, tmp_path


def test_products_are_labelled_with_the_grid_they_are_on(sequence):
    specs, wave_a, centres, outdir = sequence
    cycles_a = split_cycles([s for s in specs if s.fiber == "A"])
    cycles_b = split_cycles([s for s in specs if s.fiber == "B"])
    products = demodulate_cycles(cycles_a, cycles_b, null=True)
    inputs = [s for cycle in zip(cycles_a, cycles_b)
              for pair in zip(*cycle) for s in pair]
    written = {catg: name for name, catg in write_products(
        cycles_b[0][0], products, inputs, "V", outdir=str(outdir))}

    with fits.open(written["S2D_POL_I"]) as hdul:
        intensity = hdul["SCIDATA"].data
        np.testing.assert_array_equal(hdul["WAVEDATA_VAC_BARY"].data, wave_a)
        for ext in WAVE_EXTENSIONS:
            assert hdul[ext].data.shape == intensity.shape

    core = slice(NPIX // 2 - 12, NPIX // 2 + 13)
    for order, centre in enumerate(centres):
        depth = 1.0 - intensity[order, core] / np.nanmedian(intensity[order])
        found = np.sum(wave_a[order, core] * depth) / np.sum(depth)
        assert abs(found - centre) / centre * C_KMS < 0.01  # km/s
