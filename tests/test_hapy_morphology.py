"""Tests for the detection limits used in the HAPY morphology."""

import numpy as np
import pytest
from astropy.io import fits
from astropy.wcs import WCS

from hapy.ellipse.photometry import run_ellipse_photometry
from hapy.scripts.run_analysis import HAPY_MORPH_LIMITS

PIXSCALE = 0.4


def write_image(path, peak, noise, photzp, hfilter):
    """Exponential disk plus noise, with its own zeropoint."""
    ny, nx = 121, 121
    y, x = np.indices((ny, nx))
    r = np.hypot((x - 60) / 1.0, (y - 60) / 0.7)
    rng = np.random.default_rng(0)
    data = peak * np.exp(-r / 8) + rng.normal(0, noise, (ny, nx))

    wcs = WCS(naxis=2)
    wcs.wcs.crpix = [61, 61]
    wcs.wcs.crval = [180, 30]
    wcs.wcs.cdelt = [-PIXSCALE / 3600, PIXSCALE / 3600]
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    header = wcs.to_header()
    header["PHOTZP"] = photzp
    header["FILTER"] = hfilter
    header["GAIN"] = 1.0
    fits.writeto(path, data.astype("f4"), header)
    return str(path)


def measure(tmp_path, h_noise=0.005):
    """INT-like case: the r and Halpha flux scales differ by a large factor."""
    r_fits = write_image(tmp_path / "a-R.fits", 100.0, 0.05, 25.0, "r")
    h_fits = write_image(tmp_path / "a-CS-gr.fits", 5.0, h_noise, 26.0, "4")
    mask = tmp_path / "a-R-mask.fits"
    fits.writeto(mask, np.zeros((121, 121), dtype="i2"), fits.getheader(r_fits))
    e = run_ellipse_photometry(
        r_fits=r_fits, cs_fits=h_fits, mask_fits=str(mask), image2_filter="4",
        filter_ratio=0.05, objra=180.0, objdec=30.0,
    )
    e.run_hapy_morphology(save_diag=False, **HAPY_MORPH_LIMITS)
    return e


def limit_cgs(threshold, conversion, e):
    return threshold * conversion / e.pixel_scale**2


def test_limits_use_each_images_own_flux_scale(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    e = measure(tmp_path)
    assert e.uconversion1 / e.uconversion2 > 10
    assert e.im2_skynoise < HAPY_MORPH_LIMITS["HSKY_SIGMA_FLOOR_SB"]
    assert limit_cgs(e.r_gini_threshold, e.uconversion1, e) == pytest.approx(1.2e-15, rel=1e-6, abs=0)
    assert limit_cgs(e.ha_gini_threshold, e.uconversion2, e) == pytest.approx(1.5e-16, rel=1e-6, abs=0)


def test_noisy_halpha_image_uses_its_own_noise(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    e = measure(tmp_path, h_noise=3.0)
    assert e.im2_skynoise > HAPY_MORPH_LIMITS["HSKY_SIGMA_FLOOR_SB"]
    assert e.ha_gini_threshold == pytest.approx(3 * e.sky_noise2)
