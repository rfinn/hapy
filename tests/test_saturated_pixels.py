"""Tests for keeping real values in saturated pixels."""

import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS

from hapy.hatools.coadd_images import CoaddImage
from hapy.imagetools.imutils import estimate_and_subtract_sky, find_saturated_pixels
from hapy.scripts.run_analysis import add_saturated_core_limits
from hapy.utils.results_table import correct_saturated_limits


def make_image():
    """Sky of 10 +/- 1, a saturated core, a gap at 0, and a sky-level seam."""
    rng = np.random.default_rng(0)
    data = rng.normal(10.0, 1.0, (200, 200))
    weight = np.ones_like(data)

    core = np.zeros(data.shape, dtype=bool)
    core[95:105, 95:105] = True
    data[core] = 500.0
    weight[core] = 0

    data[:, :10] = 0
    weight[:, :10] = 0
    weight[150:152, :] = 0
    return data, weight, core


def test_only_bright_zero_weight_pixels_are_saturated():
    data, weight, core = make_image()
    assert np.array_equal(find_saturated_pixels(data, weight, 10.0, 1.0), core)
    assert not find_saturated_pixels(data, None, 10.0, 1.0).any()


def test_gap_is_not_saturated_when_sky_is_negative():
    data, weight, core = make_image()
    data[data != 0] -= 30
    assert np.array_equal(find_saturated_pixels(data, weight, -20.0, 1.0), core)


def test_sky_subtraction_keeps_saturated_values():
    data, weight, core = make_image()
    out, med, std = estimate_and_subtract_sky(data, weightimage=weight)
    assert abs(med - 10) < 0.1
    assert np.allclose(out[core], 500 - med)
    assert np.all(out[(weight == 0) & ~core] == 0)


def test_cutout_records_saturated_pixels(tmp_path):
    data, weight, core = make_image()
    wcs = WCS(naxis=2)
    wcs.wcs.crpix = [100, 100]
    wcs.wcs.crval = [180, 30]
    wcs.wcs.cdelt = [-0.45 / 3600, 0.45 / 3600]
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    header = wcs.to_header()
    header["GAIN"] = 1.0
    header["EXPTIME"] = 1.0
    image = tmp_path / "x-r.fits"
    fits.writeto(image, data, header)
    fits.writeto(tmp_path / "x-r.weight.fits", weight)

    coadd = CoaddImage(str(image), verbose=False)
    status, cut, hdr = coadd.make_cutout(
        180, 30, 60, output_name=str(tmp_path / "cut-R.fits"), subtract_sky=True
    )
    assert status == "ok"
    assert coadd.saturated.sum() == core.sum() == hdr["NSATPIX"]
    assert np.all(cut[coadd.saturated] > 400)


class FakePhotometry:
    def __init__(self, npix_r, npix_h, core_flux):
        self.core = (npix_r, npix_h, core_flux)

    def get_saturated_core(self):
        return self.core


def make_row(ncore):
    return {
        "NSATPIX_CORE_R": ncore,
        "NSATPIX_CORE_H": 0,
        "R_FLUX_LOWER_LIMIT": False,
        "H_FLUX_CORE_EXCLUDED": False,
        "H_TOT_FLUX_CGS": 2.0,
        "H_TOT_FLUX_CGS_UPLIM": np.nan,
    }


def test_saturated_core_limits():
    row = make_row(40)
    add_saturated_core_limits(row, FakePhotometry(40, 0, 0.5))
    assert row["R_FLUX_LOWER_LIMIT"] and row["H_FLUX_CORE_EXCLUDED"]
    assert row["H_TOT_FLUX_CGS_UPLIM"] == 2.5

    # no upper limit if the narrowband is saturated or the core flux is negative
    for core in [(40, 5, np.nan), (40, 0, -0.5)]:
        row = make_row(40)
        add_saturated_core_limits(row, FakePhotometry(*core))
        assert row["R_FLUX_LOWER_LIMIT"]
        assert np.isnan(row["H_TOT_FLUX_CGS_UPLIM"])


def test_flagged_pixels_away_from_core_are_not_limits():
    row = make_row(0)
    add_saturated_core_limits(row, FakePhotometry(300, 0, 0.5))
    assert row == pytest.approx(make_row(0), nan_ok=True)


def test_correct_saturated_limits():
    tab = Table(
        {
            "NSATPIX_CORE_R": [135, 0, 150, 0],
            "R_FLUX_LOWER_LIMIT": [True, True, True, False],
            "H_FLUX_CORE_EXCLUDED": [True, True, True, False],
            "H_TOT_FLUX_CGS": [1.0, 2.0, 2.0, 2.0],
            "H_TOT_FLUX_CGS_UPLIM": [3.0, 1.5, 1.5, np.nan],
        }
    )
    tab = correct_saturated_limits(tab)
    assert list(tab["R_FLUX_LOWER_LIMIT"]) == [True, False, True, False]
    assert list(tab["H_FLUX_CORE_EXCLUDED"]) == [True, False, True, False]
    assert tab["H_TOT_FLUX_CGS_UPLIM"][0] == 3.0
    assert np.all(np.isnan(tab["H_TOT_FLUX_CGS_UPLIM"][1:]))
