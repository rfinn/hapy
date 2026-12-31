"""Tests for the Halpha - r color correction used in CS-gr."""

import numpy as np
import pytest

from hapy.hatools.filter_transformations import (
    HALPHA_MINUS_R_COEFFS,
    halpha_minus_r_color,
)

# Median Halpha - r of the MaStar stars, with Halpha absorption removed, at
# g-r = 0.3, 0.5 and 0.7. These come from the stars, not from the fits.
STAR_MEDIANS = {
    ("BOK", "BOK90prime-BASSr.fits", "90prime-Ha+4nm.fits"): [-0.028, -0.053, -0.074],
    ("MOS", "MOS-SDSSr.fits", "MOS-Ha+4nm.fits"): [-0.042, -0.078, -0.109],
    ("MOS", "MOS-HarrisR.fits", "MOS-Ha+4nm.fits"): [-0.018, -0.029, -0.037],
    ("HDI", "HDI-SDSSr.fits", "HDI-Ha+4nm.fits"): [-0.048, -0.088, -0.122],
    ("HDI", "HDI-HarrisR.fits", "HDI-Ha+4nm.fits"): [-0.021, -0.036, -0.046],
    ("INT", "WFC-SDSSr-214.fits", "WFC-Ha-197.fits"): [-0.039, -0.076, -0.109],
    ("INT", "WFC-SDSSr-214.fits", "WFC-Ha-227.fits"): [-0.052, -0.094, -0.133],
}


@pytest.mark.parametrize("filters", STAR_MEDIANS)
def test_color_correction_matches_stars(filters):
    delta_mag = halpha_minus_r_color(*filters, np.array([0.3, 0.5, 0.7]))
    assert np.allclose(delta_mag, STAR_MEDIANS[filters], atol=0.005)


def test_coefficients_are_in_polyval_order():
    """Redder stars are brighter in Halpha relative to r in every filter."""
    for hfilters in HALPHA_MINUS_R_COEFFS.values():
        for coeffs in hfilters.values():
            assert len(coeffs) == 3
            blue, red = np.polyval(coeffs, [0.2, 0.9])
            assert blue - red > 0.03
            assert abs(np.polyval(coeffs, 0.0)) < 0.03
