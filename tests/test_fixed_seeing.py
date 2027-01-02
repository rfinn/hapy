"""Tests for the Halpha clumps measured at a fixed seeing."""

import numpy as np
import pytest

from hapy.ellipse.clumps import ClumpDetectionConfig, analyze_halpha_clumps
from hapy.ellipse.fixed_seeing import (
    FLAG_NO_FOOTPRINT, FLAG_NO_SEEING, FLAG_POOR_SEEING, FixedSeeingConfig,
    aperture_fraction, empty_columns, match_seeing, measure_fixed_seeing_clumps,
)

PIXSCALE = 0.4
SCALE = 1e-17
CENTER = (100, 100)
CLUMPS = [(130, 100), (100, 125), (78, 88)]
BAD = np.zeros((201, 201), bool)


def gaussian(x0, y0, fwhm):
    y, x = np.indices(BAD.shape)
    sigma = fwhm / PIXSCALE / 2.3548
    return np.exp(-((x - x0) ** 2 + (y - y0) ** 2) / 2 / sigma**2) / (2 * np.pi * sigma**2)


def galaxy(fwhm, noise=0.0):
    """A smooth r disk and three Halpha clumps, seen at the given seeing."""
    y, x = np.indices(BAD.shape)
    rng = np.random.default_rng(1)
    r = 300 * np.exp(-np.hypot(x - 100, y - 100) / 20) + rng.normal(0, 5 * noise, BAD.shape)
    h = 1000 * sum(gaussian(*xy, fwhm) for xy in CLUMPS) + rng.normal(0, noise, BAD.shape)
    return r, h


def run(fwhm=1.2, noise=0.0, h_scale=SCALE, **kwargs):
    r, h = galaxy(fwhm, noise)
    return measure_fixed_seeing_clumps(
        r, SCALE, fwhm, h * SCALE / h_scale, h_scale, fwhm, CENTER, PIXSCALE, **kwargs
    )


def test_finds_the_clumps():
    row = run()
    assert row["OK"] and row["FLAG"] == 0
    assert row["NCLUMP"] == 3 and row["NNUCLEAR"] == 0
    assert row["BRIGHT_FRAC"] == pytest.approx(1 / 3, abs=0.02)
    assert row["RMAX_ARCSEC"] == pytest.approx(30 * PIXSCALE, rel=0.01)
    assert set(row) == set(empty_columns())


def test_results_do_not_depend_on_seeing_depth_or_flux_scale():
    sharp, blurred, scaled = run(1.0), run(1.7, noise=0.5), run(1.0, h_scale=1e-19)
    for other in (blurred, scaled):
        assert other["NCLUMP"] == sharp["NCLUMP"]
        for name in ("FLUX_FRAC", "AREA_FRAC", "RFLUXWT_ARCSEC"):
            assert other[name] == pytest.approx(sharp[name], rel=0.05)


def test_smoothing_gives_the_fixed_seeing():
    matched = match_seeing(gaussian(100, 100, 1.2), 1.2, BAD, PIXSCALE, FixedSeeingConfig())
    assert matched.max() == pytest.approx(gaussian(100, 100, FixedSeeingConfig.fwhm).max(), rel=0.02)


def test_flags():
    assert run(2.6)["FLAG"] == FLAG_POOR_SEEING
    r, h = galaxy(1.2)
    unknown = measure_fixed_seeing_clumps(r, SCALE, 1.2, h, SCALE, np.nan, CENTER, PIXSCALE)
    assert unknown["OK"] and unknown["FLAG"] == FLAG_NO_SEEING
    empty = measure_fixed_seeing_clumps(0 * r, SCALE, 1.2, h, SCALE, 1.2, CENTER, PIXSCALE)
    assert empty["FLAG"] == FLAG_NO_FOOTPRINT and not empty["OK"]


@pytest.mark.parametrize("kind", ["mask", "satmask"])
def test_masked_and_saturated_pixels_are_left_out(kind):
    bad = BAD.copy()
    bad[92:109, 122:139] = True
    assert run(**{kind: bad})["NCLUMP"] == 2


def test_galaxy_without_clumps():
    r, h = galaxy(1.2)
    row = measure_fixed_seeing_clumps(
        r, SCALE, 1.2, 0 * h + 0.1, SCALE, 1.2, CENTER, PIXSCALE
    )
    assert row["OK"] and row["NCLUMP"] == 0
    assert row["FLUX_SUM"] == row["FLUX_FRAC"] == row["AREA_FRAC"] == 0


def test_aperture_fraction():
    flat = np.ones(BAD.shape)
    usable = BAD.copy()
    usable[60:141, 60:141] = True
    fraction = aperture_fraction(flat, usable, CENTER, 8, 0.9)
    assert fraction == pytest.approx(np.pi * 64 / usable.sum())
    usable[92:101, 92:109] = False
    assert np.isnan(aperture_fraction(flat, usable, CENTER, 8, 0.9))


def test_aperture_fractions_compare_the_two_bands():
    r, h = galaxy(1.2)
    h += 20 * r.max() * gaussian(100, 100, 1.2)
    row = measure_fixed_seeing_clumps(r, SCALE, 1.2, h, SCALE, 1.2, CENTER, PIXSCALE)
    assert row["APER_RADIUS_ARCSEC"] == 1.5 * FixedSeeingConfig.fwhm
    assert 0 < row["APER_FRAC_R"] < row["APER_FRAC_H"] < 1
    assert run()["APER_FRAC_H"] == pytest.approx(0, abs=0.01)
    saturated = BAD.copy()
    saturated[95:106, 95:106] = True
    row = run(satmask=saturated)
    assert np.isnan(row["APER_FRAC_R"]) and np.isnan(row["APER_FRAC_H"])


def test_outputs_are_saved(tmp_path):
    row = run(output_dir=tmp_path, basename="a")
    assert row["SEGMAP"] == str(tmp_path / "a-fixed-seeing-clumps-segm.fits")
    assert (tmp_path / "a-fixed-seeing-clumps.png").exists()


def test_native_clumps_still_use_the_image_noise():
    _, h = galaxy(1.2, noise=0.5)
    footprint = np.ones(BAD.shape, int)
    summary = analyze_halpha_clumps(h, footprint, 1).summary
    assert summary.threshold == pytest.approx(
        summary.background_median + 3 * summary.background_rms
    )
    fixed = analyze_halpha_clumps(h, footprint, 1, config=ClumpDetectionConfig(threshold=4.0))
    assert fixed.summary.threshold == 4.0
