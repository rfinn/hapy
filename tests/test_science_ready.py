"""Tests for the SCIENCE_READY flag and the VFS-matched catalog."""

import importlib.util
from pathlib import Path

import numpy as np
import pytest
from astropy.table import Table

from hapy.utils.results_table import add_science_ready_columns, get_core_alt_tags

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
SATURATED_TAG = "VFID1589-NGC5198-BOK-20210315-VFID1573"


def load_rowmatched():
    path = SCRIPTS / "make_vfs_hapy_rowmatched.py"
    spec = importlib.util.spec_from_file_location("rowmatched", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def make_table():
    n = 6
    return Table({
        "TAG": ["VFID0000-A", "VFID0001-B", "VFID0002-C", "VFID0003-D",
                SATURATED_TAG, "VFID0005-F"],
        "CATALOG_USE": ["CLEAN", "CAUTION", "", "CLEAN", "CLEAN", "USE"],
        "FILTER_CORRECTION": [1.0, 1.0, 1.0, 1.5, 1.0, 1.1],
        "PHOT_OK": np.ones(n, bool),
        "MASK_OK": np.ones(n, bool),
        "BRIGHT_STAR_FLAG": np.zeros(n, bool),
        "CUTOUT_ELL0_MISSING_FRAC_MAX": np.zeros(n),
    })


def test_science_ready():
    tab = add_science_ready_columns(make_table())
    assert list(tab["SCIENCE_READY"]) == [True, False, False, False, False, True]
    assert list(tab["HCLEAN"]) == [True, False, True, False, True, True]
    assert list(tab["BLANK_BOK_R_CORE"]) == [False] * 4 + [True, False]


def test_science_ready_replaces_old_values():
    tab = make_table()
    tab["SCIENCE_READY"] = np.ones(len(tab), bool)
    tab = add_science_ready_columns(tab)
    assert tab["SCIENCE_READY"].sum() == 2


def test_saturated_pixels_near_center():
    tab = make_table()
    tab["NSATPIX_CORE_R"] = [140, 0, 0, 0, 0, 1]
    tab = add_science_ready_columns(tab)
    assert list(tab["BLANK_BOK_R_CORE"]) == [True, False, False, False, True, False]
    assert list(tab["SCIENCE_READY"]) == [False] * 5 + [True]


def test_core_alt_tag():
    tags = [
        "VFID2648-CGCG186-009-BOK-20210418-VFID2704",
        "VFID0520-NGC3796-BOK-20210417-VFID0520",
        "not-saturated",
    ]
    assert list(get_core_alt_tags(Table({"TAG": tags}))) == [
        "VFID2648-CGCG186-009-HDI-20200229-p018",
        "",
        "",
    ]


def test_unobserved_galaxies_are_false(tmp_path):
    mod = load_rowmatched()

    tab = Table({"VFID": ["VFID0001"], "USE_FOR_SCIENCE": [True],
                 "SCIENCE_READY": [True]})
    outfile = tmp_path / "out.fits"
    mod.make_vfs_hapy_rowmatched(tab, n_vfs=3).write(outfile)
    out = Table.read(outfile)
    assert list(out["USE_FOR_SCIENCE"]) == [False, True, False]
    assert list(out["SCIENCE_READY"]) == [False, True, False]
    assert list(out["HAPY_HAS_OBS"]) == [False, True, False]


def test_merge_date_works_for_any_year():
    get_merge_date = load_rowmatched().get_merge_date
    for date in ["20260628", "20261231", "20270105"]:
        assert get_merge_date(f"merged_results_virgo_{date}_with_best_duplicate") == date
    with pytest.raises(ValueError, match="--outfile"):
        get_merge_date("merged_results")
