"""Tests for the Halpha clumps measured at a fixed seeing."""

import numpy as np
import pytest

from hapy.ellipse.clumps import ClumpDetectionConfig, analyze_halpha_clumps
from hapy.ellipse.fixed_seeing import (
    FLAG_EDGE_ON, FLAG_NO_FOOTPRINT, FLAG_NOISY, FLAG_NOISY_SUBTRACTED, FLAG_NO_SEEING, FLAG_POOR_SEEING, FixedSeeingConfig,
    aperture_fraction, empty_columns, match_seeing, measure_halpha_clumps,
    fwhm_for_physical_size, measure_r_clumps,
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
    return measure_halpha_clumps(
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
    unknown = measure_halpha_clumps(r, SCALE, 1.2, h, SCALE, np.nan, CENTER, PIXSCALE)
    assert unknown["OK"] and unknown["FLAG"] == FLAG_NO_SEEING
    empty = measure_halpha_clumps(0 * r, SCALE, 1.2, h, SCALE, 1.2, CENTER, PIXSCALE)
    assert empty["FLAG"] == FLAG_NO_FOOTPRINT and not empty["OK"]


@pytest.mark.parametrize("kind", ["mask", "satmask"])
def test_masked_and_saturated_pixels_are_left_out(kind):
    bad = BAD.copy()
    bad[92:109, 122:139] = True
    assert run(**{kind: bad})["NCLUMP"] == 2


def test_galaxy_without_clumps():
    r, h = galaxy(1.2)
    row = measure_halpha_clumps(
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
    row = measure_halpha_clumps(r, SCALE, 1.2, h, SCALE, 1.2, CENTER, PIXSCALE)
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


def r_clumps(fwhm=1.2, noise=0.0, clumps=True, **kwargs):
    r, _ = galaxy(fwhm, noise)
    if clumps:
        r += 4000 * sum(gaussian(*xy, fwhm) for xy in CLUMPS)
    return measure_r_clumps(r, SCALE, fwhm, CENTER, PIXSCALE, **kwargs)


def test_r_clumps_need_the_smooth_light_subtracted():
    row = r_clumps()
    assert set(row) == set(empty_columns("R"))
    assert row["SMOOTH_SUBTRACTED"] and row["NCLUMP"] - row["NNUCLEAR"] == 3
    kept = r_clumps(config=FixedSeeingConfig(subtract_smooth_light=False))
    assert not kept["SMOOTH_SUBTRACTED"]
    assert kept["FLUX_FRAC"] > 0.9


def test_r_clump_fraction_is_low_for_a_smooth_galaxy():
    smooth_galaxy, clumpy = r_clumps(clumps=False), r_clumps()
    assert smooth_galaxy["NCLUMP"] == smooth_galaxy["NNUCLEAR"] == 1
    assert smooth_galaxy["FLUX_FRAC"] < 0.1
    assert clumpy["FLUX_FRAC"] > smooth_galaxy["FLUX_FRAC"]


def test_r_clumps_do_not_depend_on_seeing_or_depth():
    sharp, blurred = r_clumps(1.0), r_clumps(1.7, noise=0.5)
    assert sharp["NCLUMP"] == blurred["NCLUMP"]
    for name in ("FLUX_FRAC", "AREA_FRAC", "RFLUXWT_ARCSEC"):
        assert blurred[name] == pytest.approx(sharp[name], rel=0.07)


def test_edge_on_flag():
    assert r_clumps(axis_ratio=0.2)["FLAG"] == FLAG_EDGE_ON
    assert r_clumps(axis_ratio=0.6)["FLAG"] == 0


def test_halpha_clumps_with_the_smooth_light_subtracted():
    r, h = galaxy(1.2)
    diffuse = measure_halpha_clumps(
        r, SCALE, 1.2, h + r / 5, SCALE, 1.2, CENTER, PIXSCALE
    )
    assert diffuse["SUB_NCLUMP"] - diffuse["SUB_NNUCLEAR"] == 3
    assert diffuse["SUB_FLUX_FRAC"] < diffuse["FLUX_FRAC"]
    off = run(config=FixedSeeingConfig(subtract_smooth_light=False))
    assert off["NCLUMP"] == 3 and off["SUB_NCLUMP"] == -1


def test_run_analysis_fills_every_column(tmp_path):
    from types import SimpleNamespace

    from hapy.scripts.run_analysis import fixed_seeing_columns, run_fixed_seeing_clumps

    r, h = galaxy(1.2)
    e = SimpleNamespace(
        image=r, image2=h, uconversion1=SCALE, uconversion2=SCALE, xcenter=100,
        ycenter=100, pixel_scale=PIXSCALE, boolmask=None, satmask=None,
    )
    row = {"R_FWHM_PSF": 1.2, "H_FWHM_PSF": 1.2, "FILTER_CORRECTION": 1.2, "ELLIP_BA": 0.7}
    run_fixed_seeing_clumps(row, e, e, FixedSeeingConfig(), tmp_path, "a")
    assert row["RCL_FS_OK"] and row["HCL_FS_OK"] and row["CSGR_HCL_FS_OK"]
    assert set(fixed_seeing_columns("FS")) <= set(row)
    assert row["HCL_FS_NCLUMP"] == 3
    assert len(list(tmp_path.glob("*.fits"))) == 3

    e.image = None
    run_fixed_seeing_clumps(row, e, None, FixedSeeingConfig(), tmp_path, "a")
    assert row["RCL_FS_FLAG"] == 8


def test_physical_size_sets_the_seeing_and_the_aperture(tmp_path):
    from types import SimpleNamespace

    from hapy.scripts.run_analysis import (
        fixed_seeing_columns, physical_size_label, run_fixed_seeing_clumps,
    )

    # 0.4 kpc is 5 arcsec at 16.5 Mpc
    fwhm = fwhm_for_physical_size(0.4, 16.5)
    assert fwhm == pytest.approx(5.0, abs=0.01)
    r, h = galaxy(1.2)
    e = SimpleNamespace(
        image=r, image2=h, uconversion1=SCALE, uconversion2=SCALE, xcenter=100,
        ycenter=100, pixel_scale=PIXSCALE, boolmask=None, satmask=None,
    )
    row = {"R_FWHM_PSF": 1.2, "H_FWHM_PSF": 1.2, "FILTER_CORRECTION": 1.0, "ELLIP_BA": 0.7}
    label = physical_size_label(0.4)
    assert label == "400PC"
    run_fixed_seeing_clumps(
        row, e, e, FixedSeeingConfig(fwhm=fwhm), tmp_path, "a", label=label
    )
    assert set(fixed_seeing_columns(label)) <= set(row)
    assert row["HCL_400PC_FWHM_ARCSEC"] == fwhm
    assert row["HCL_400PC_APER_RADIUS_ARCSEC"] == pytest.approx(1.5 * fwhm)


@pytest.mark.parametrize("fwhm", [1.4, 2.25, 6.0])
def test_smoothing_stays_within_ten_percent_of_the_target(fwhm):
    config = FixedSeeingConfig(fwhm=fwhm)
    image = gaussian(100, 100, 0.97 * fwhm)
    matched = match_seeing(image, 0.97 * fwhm, BAD, PIXSCALE, config)
    got = fwhm * np.sqrt(gaussian(100, 100, fwhm).max() / matched.max())
    assert 0.98 * fwhm < got < 1.1 * fwhm


def test_noisy_images_are_flagged():
    assert run(noise=0.5)["FLAG"] == 0
    flag = run(noise=30)["FLAG"]
    assert flag & FLAG_NOISY and flag & FLAG_NOISY_SUBTRACTED
    assert r_clumps(noise=30)["FLAG"] & FLAG_NOISY
