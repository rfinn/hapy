"""Tests for the color correction in make_cs_gr."""

import json

import numpy as np
import pytest
from astropy.io import fits
from astropy.wcs import WCS

pytest.importorskip("reproject")

from hapy.hatools.filter_transformations import halpha_minus_r_color
from hapy.scripts.make_cs_gr import fill_missing_color, make_cs_gr_image

FILTERS = ("INT", "WFC-SDSSr-214.fits", "WFC-Ha-197.fits")


def test_missing_color_uses_galaxy_median():
    gr = np.full((20, 20), np.nan)
    gr[:10, :10] = 0.5
    gr[15:, 15:] = 1.2  # another object
    galaxy = np.zeros(gr.shape, dtype=bool)
    galaxy[:12, :12] = True

    filled, median_gr = fill_missing_color(gr, galaxy)

    assert median_gr == 0.5
    assert np.all(filled[:15, :15] == 0.5)
    assert np.all(filled[15:, 15:] == 1.2)
    assert np.isnan(gr).any()  # the input is not changed


@pytest.mark.parametrize("galaxy", [None, np.ones((20, 20), dtype=bool)])
def test_missing_color_not_filled_without_enough_pixels(galaxy):
    gr = np.full((20, 20), np.nan)
    gr[0, :5] = 0.5
    filled, median_gr = fill_missing_color(gr, galaxy)
    assert np.isnan(median_gr)
    assert np.array_equal(filled, gr, equal_nan=True)


def test_faint_disk_has_no_false_halpha(tmp_path):
    """A galaxy with no Halpha emission leaves nothing in its faint outskirts."""
    tag = "VFID0000-TEST-INT-20190101-p001"
    cutdir = tmp_path / tag
    (cutdir / "legacy").mkdir(parents=True)

    n = 301
    rng = np.random.default_rng(1)
    y, x = np.indices((n, n)) - n // 2
    radius = np.hypot(x, y)
    disk = 50 * np.exp(-radius / 18)
    gr = 0.5

    w = WCS(naxis=2)
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    w.wcs.crval = [200.0, 30.0]
    w.wcs.crpix = [n // 2 + 1, n // 2 + 1]
    w.wcs.cdelt = [-0.4 / 3600, 0.4 / 3600]
    header = w.to_header()
    header["PHOTZP"] = 25.0

    def save(name, data, noise):
        image = data + rng.normal(0, noise, data.shape)
        fits.writeto(cutdir / name, image.astype("f4"), header)

    continuum = disk * 10 ** (-0.4 * halpha_minus_r_color(*FILTERS, gr))
    save(f"{tag}-R.fits", disk, 0.01)
    save(f"{tag}-Ha.fits", continuum, 0.01)
    save("legacy/VFID0000-r-ha.fits", disk, 0.3)
    save("legacy/VFID0000-g-ha.fits", disk * 10 ** (-0.4 * gr), 0.3)
    segmentation = (radius < 70).astype("i4")
    fits.writeto(cutdir / f"{tag}-R-phot-segmentation.fits", segmentation, header)

    (cutdir / "metadata.json").write_text(json.dumps({
        "tag": tag, "objid": "VFID0000-TEST", "telescope": "INT",
        "ra": 200.0, "dec": 30.0,
        "rfilter_name": FILTERS[1], "hafilter": "Ha197", "hafilter_name": FILTERS[2],
        "hafilter_center_A": 6568.0, "hafilter_width_A": 95.0, "filter_ratio": 1.0,
    }))

    assert make_cs_gr_image(cutdir, overwrite=True)

    csgr, header = fits.getdata(cutdir / f"{tag}-CS-gr.fits", header=True)
    saved_gr = fits.getdata(cutdir / "legacy" / "VFID0000-gr-smooth.fits")
    faint = (radius > 80) & (radius < 100)

    assert header["CONTSCL"] == 1.0  # automatic scaling is off by default
    assert header["GRMED"] == pytest.approx(gr, abs=0.02)
    assert np.isnan(saved_gr[faint]).mean() > 0.9
    assert abs(csgr[faint].mean() / continuum[faint].mean()) < 0.02
