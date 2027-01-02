"""Tests for the color correction in make_cs_gr."""

import json

import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS

pytest.importorskip("reproject")

from hapy.hatools.filter_transformations import halpha_minus_r_color
from hapy.scripts.make_cs_gr import fill_missing_color, make_cs_gr_image
from hapy.utils.csgr_continuum_scale import CONTINUUM_SCALE_FILE, get_continuum_scale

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


def make_test_cutout(tmp_path):
    """Cutout folder for a galaxy with a continuum but no Halpha emission."""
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
    return cutdir, radius, continuum


def test_faint_disk_has_no_false_halpha(tmp_path):
    """A galaxy with no Halpha emission leaves nothing in its faint outskirts."""
    cutdir, radius, continuum = make_test_cutout(tmp_path)
    tag = cutdir.name
    gr = 0.5

    assert make_cs_gr_image(cutdir, overwrite=True)

    csgr, header = fits.getdata(cutdir / f"{tag}-CS-gr.fits", header=True)
    saved_gr = fits.getdata(cutdir / "legacy" / "VFID0000-gr-smooth.fits")
    faint = (radius > 80) & (radius < 100)

    assert header["CONTSCL"] == 1.0  # automatic scaling is off by default
    assert header["GRMED"] == pytest.approx(gr, abs=0.02)
    assert np.isnan(saved_gr[faint]).mean() > 0.9
    assert abs(csgr[faint].mean() / continuum[faint].mean()) < 0.02


def test_listed_continuum_scales():
    table = Table.read(CONTINUUM_SCALE_FILE, format="ascii.csv", comment="#")
    assert len(set(table["TAG"])) == len(table) == 29
    assert np.all((table["SCALE"] > 0.9) & (table["SCALE"] < 1.1) & (table["SCALE"] != 1))

    assert get_continuum_scale("VFID2761-NGC2968-HDI-20180313-p019") == 0.96
    assert get_continuum_scale("VFID2761-NGC2968-INT-20190206-p035") == 1.0


def test_continuum_scale_changes_only_the_continuum(tmp_path):
    """A lower scale leaves the matching fraction of the continuum in CS-gr."""
    images = {}
    for scale in (1.0, 0.95):
        folder = tmp_path / str(scale)
        folder.mkdir()
        cutdir, radius, continuum = make_test_cutout(folder)
        assert make_cs_gr_image(cutdir, contscale=scale, overwrite=True)
        images[scale], header = fits.getdata(cutdir / f"{cutdir.name}-CS-gr.fits", header=True)
        assert header["CONTSCL"] == scale
    inner = radius < 30
    left = (images[0.95] - images[1.0])[inner].sum() / continuum[inner].sum()
    left /= header["CONTOSUB"] * header["FILT_COR"]
    assert left == pytest.approx(0.05, abs=0.002)
