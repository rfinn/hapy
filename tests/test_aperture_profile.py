"""Aperture spacing and isophotal radii, checked against model galaxies."""

from types import SimpleNamespace

import numpy as np
import pytest

from hapy.ellipse.photometry import EllipsePhotometry, seeing_log_apertures
from hapy.ellipse.profile_summary import (
    _crossing_radius,
    _interp_mag,
    fit_exponential_profile,
    ring_radius,
)


def exponential_disk(sma, scale):
    """Cumulative flux and ring-averaged brightness of exp(-r/scale)."""
    flux = 2 * np.pi * scale**2 * (1 - np.exp(-sma / scale) * (1 + sma / scale))
    sb = np.diff(np.r_[0, flux]) / np.diff(np.r_[0, np.pi * sma**2])
    return flux, sb


def grid(fwhm, pixel_scale, half_size):
    fake = SimpleNamespace(
        pa_fit=0.3, theta=0.3, eps_fit=0.4, fwhm=fwhm, pixel_scale=pixel_scale,
        xcenter_fit=half_size, ycenter_fit=half_size,
        ximage_max=2 * half_size, yimage_max=2 * half_size,
    )
    return EllipsePhotometry._build_aperture_grid(fake)[0]


def test_spacing_follows_seeing_then_radius():
    a = seeing_log_apertures(4.0, 500.0)
    step = np.diff(a)
    assert a[0] == 2.0
    assert np.allclose(step, np.maximum(2.0, 0.1 * a[:-1]))
    assert a[-1] < 500 <= a[-1] * 1.1


def test_grid_converts_seeing_to_pixels():
    a = grid(fwhm=1.5, pixel_scale=0.3, half_size=300)
    assert a[0] == pytest.approx(2.5)


def test_grid_reaches_the_edge_of_a_large_cutout():
    half_size = 2300
    a = grid(fwhm=1.1, pixel_scale=0.333, half_size=half_size)
    assert a[-1] > half_size / np.cos(0.3) / 1.1
    assert len(a) < 70


def test_grid_without_seeing_still_works():
    assert len(grid(fwhm=np.nan, pixel_scale=0.333, half_size=200)) > 10


def test_ring_radius_is_mid_ring():
    assert np.allclose(ring_radius([2, 4, 8]), [1, 3, 6])


@pytest.mark.parametrize("growth", [0.03, 0.1, 0.2])
@pytest.mark.parametrize("r24", [20.0, 60.0, 300.0])
def test_isophotal_radius_does_not_depend_on_spacing(r24, growth):
    scale = r24 / 3.2
    sma = seeing_log_apertures(1.5, 2 * r24, growth=growth)
    _, sb = exponential_disk(sma, scale)
    mag = -2.5 * np.log10(sb)
    iso = -2.5 * np.log10(np.exp(-r24 / scale))
    radius, _ = _crossing_radius(ring_radius(sma), mag, iso, decreasing=False)
    assert radius == pytest.approx(r24, rel=0.003)


def test_isophotal_magnitude_is_at_the_isophotal_radius():
    sma = seeing_log_apertures(1.5, 120.0)
    flux, _ = exponential_disk(sma, 20.0)
    truth, _ = exponential_disk(np.array([63.0]), 20.0)
    mag = _interp_mag(63.0, sma, -2.5 * np.log10(flux))
    assert mag == pytest.approx(-2.5 * np.log10(truth[0]), abs=0.005)


def test_scale_length_is_recovered():
    sma = seeing_log_apertures(1.5, 120.0)
    _, sb = exponential_disk(sma, 20.0)
    fit = fit_exponential_profile(ring_radius(sma), sb)
    assert fit["EXPFIT_RE_ARCSEC"] == pytest.approx(20.0, rel=0.01)
