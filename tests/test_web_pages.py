"""Tests of the cutout inspection pages in scripts/."""
import sys
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table
from PIL import Image

sys.path.insert(0, str(Path(__file__).parents[1] / "scripts"))
import build_cutout_index  # noqa: E402
import build_web_cutouts as web  # noqa: E402
from build_web_common import science_problems  # noqa: E402
from hapy.utils.results_table import add_science_ready_columns  # noqa: E402

TAGS = ["VFID0001-A+1-BOK-20200101-p001", "VFID0001-A+1-INT-20200101-p002"]


def make_table(**columns):
    data = dict(
        TAG=TAGS, GALNAME=["A+1"] * 2, TELESCOPE=["BOK", "INT"], PIXSCALE=[0.45] * 2,
        H_SCALE_ADU_CGS=[1e-16] * 2, CSGR_SCALE_ADU_CGS=[1e-16] * 2,
        FILTER_CORRECTION=[1.0, 1.2], PHOT_OK=[True] * 2, MASK_OK=[True] * 2,
        CATALOG_USE=["CLEAN"] * 2, CUTOUT_ELL0_MISSING_FRAC_MAX=[0.0] * 2,
        ELLIP_XCENTROID=[30.0] * 2, ELLIP_YCENTROID=[30.0] * 2, ELLIP_SMA_PIX=[15.0] * 2,
        ELLIP_BA=[0.5] * 2, ELLIP_THETA_RAD=[0.0] * 2, DUP_GALID=["VFID0001"] * 2,
        N_DUP=[2, 2], USE_FOR_SCIENCE=[True, False],
    )
    data.update(columns)
    return add_science_ready_columns(Table(data))


@pytest.fixture
def run(tmp_path):
    """A run directory with two small cutouts of one galaxy."""
    y, x = np.indices((60, 60))
    galaxy = np.exp(-np.hypot(x - 30, y - 30) / 5)
    noise = np.random.default_rng(1).normal(0, 0.02, galaxy.shape)
    header = fits.Header({"CD1_1": -0.45 / 3600, "CD2_2": 0.45 / 3600})
    for tag in TAGS:
        folder = tmp_path / "cutouts" / tag
        folder.mkdir(parents=True)
        for name, scale in [("R", 10), ("Ha", 2), ("CS-ZP", 1), ("CS-gr", 0.5)]:
            fits.writeto(folder / f"{tag}-{name}.fits", scale * galaxy + noise, header)
        fits.writeto(folder / f"{tag}-mask.fits", ((x < 5) & (y < 5)).astype(int), header)
    return tmp_path


def build(run, tab):
    cutouts, out = run / "cutouts", run / "html" / "cutouts"
    assert all([web.build_one(t, TAGS, cutouts, out, tab) for t in TAGS])
    return out


def test_pages_and_index(run):
    tab = make_table()
    out = build(run, tab)
    page = (out / TAGS[0] / f"{TAGS[0]}.html").read_text()
    assert "Science ready" in page and "2 observations" in page
    # links to the other observation, with the + quoted
    assert f'href="../{TAGS[1].replace("+", "%2B")}/' in page
    index = build_cutout_index.build_index(run, tab, "Test").read_text()
    assert index.count("<tr data-") == 2
    assert "no page" not in index


def test_cszp_and_csgr_are_different_images(run):
    """CS-gr used to be saved over CS-ZP, so the page showed CS-gr twice."""
    out = build(run, make_table()) / TAGS[0]
    images = [np.asarray(Image.open(out / f"close-{k}.png"), int) for k in ("cs-zp", "cs-gr")]
    assert np.abs(images[0] - images[1]).max() > 20


def test_filter_correction_is_applied_to_cszp_only(run):
    tab = make_table()
    cutout = web.Cutout(run / "cutouts" / TAGS[1], tab[1])
    plain = fits.getdata(cutout.cszp_file) / 0.45**2
    assert np.allclose(cutout.halpha("CS-ZP"), 1.2 * plain)
    assert np.allclose(cutout.halpha("CS-gr"), fits.getdata(cutout.csgr_file) / 0.45**2)


def test_page_without_a_results_table(run):
    out = build(run, None)
    assert "Not in results table" in (out / TAGS[0] / f"{TAGS[0]}.html").read_text()


def test_problems_match_science_ready():
    cases = [
        {}, {"CATALOG_USE": ["CAUTION", "USE"]}, {"PHOT_OK": [False, True]},
        {"MASKFRAC_GUESS_ELLIPSE": [0.5, 0.1]}, {"ELL0_MASK_WARN": [True, False]},
        {"BRIGHT_STAR_FLAG": [True, False]}, {"FILTER_CORRECTION": [1.6, 1.4]},
        {"CUTOUT_ELL0_MISSING_FRAC_MAX": [0.4, 0.2]}, {"NSATPIX_CORE_R": [9, 0]},
    ]
    for case in cases:
        tab = make_table(**case)
        assert [not science_problems(r) for r in tab] == list(tab["SCIENCE_READY"]), case
        assert tab["SCIENCE_READY"][0] == (not case), case
