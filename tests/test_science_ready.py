"""Tests for the SCIENCE_READY flag and the VFS-matched catalog."""

import importlib.util
from pathlib import Path

from types import SimpleNamespace

import numpy as np
import pytest
from astropy.table import Table

from hapy.hatools.filter_transmission import smooth_for_beam
from hapy.utils.results_table import (
    TYPICAL_NII_HA_RATIO,
    add_science_ready_columns,
    apply_filter_corrections,
    correct_saturated_limits,
    get_nii_filter_correction,
    predict_nii_ha_ratio,
    get_core_alt_tags,
)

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
        "FILTER_CORRECTION": [1.0, 1.0, 1.0, 1.6, 1.0, 1.1],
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


def test_r_zero_point_warning_does_not_change_science_ready():
    tab = make_table()
    before = add_science_ready_columns(tab.copy())
    tab["TAG"] = ["VFID2153-NGC5346-HDI-20170520-p013",
                  "VFID2066-NGC5350-HDI-20170522-p016",
                  "VFID2135-KUG1350+399-HDI-20170522-p012",
                  "VFID0003-D-INT-20190206-p013", SATURATED_TAG, "VFID0005-F"]
    after = add_science_ready_columns(tab)
    assert list(after["R_ZP_WARNING"]) == [True, True] + [False] * 4
    assert list(after["SCIENCE_READY"]) == list(before["SCIENCE_READY"])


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


@pytest.mark.parametrize("scores, ready, expected", [
    ([1.0, 3.0], [True, True], (0, 0)),
    ([1.0, 3.0], [False, True], (1, 0)),
    ([1.0, 3.0], [False, False], (0, 0)),
    ([1.0, 5.0, 3.0], [False, True, True], (2, 0)),
    ([1.0, np.nan], [False, True], (0, 0)),
])
def test_choose_duplicate(scores, ready, expected):
    path = SCRIPTS / "inspect_cs_images.py"
    spec = importlib.util.spec_from_file_location("inspect_cs_images", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    assert mod.choose_duplicate(scores, ready) == expected


def test_nobs_counts_duplicates(tmp_path, monkeypatch):
    mod = load_rowmatched()
    monkeypatch.setattr(mod, "prepare_analysis_table", lambda tab: tab)
    Table({"VFID": ["VFID0001", "VFID0001", "VFID0002"],
           "BEST_DUPLICATE": [True, False, True],
           "USE_FOR_SCIENCE": [True, False, True]}).write(tmp_path / "in.fits")
    outfile = tmp_path / "out.fits"
    monkeypatch.setattr("sys.argv", ["x", str(tmp_path / "in.fits"), "--n-vfs", "4",
                                     "--outfile", str(outfile)])
    mod.main()
    assert list(Table.read(outfile)["HAPY_NOBS"]) == [0, 2, 1, 0]


def test_clumps_are_matched_by_tag(tmp_path):
    mod = load_rowmatched()
    outtab = mod.make_vfs_hapy_rowmatched(
        Table({"VFID": ["VFID0002", "VFID0000"], "TAG": ["c", "a"]}), n_vfs=3
    )
    clumps = Table({
        "TAG": ["a", "b", "c"], "VFID": ["VFID0000", "VFID0000", "VFID0002"],
        "RCL_FS_NCLUMP": [1, 2, 3], "RCL_FS_OK": [True, True, True],
        "RCL_FS_FLUX": [0.1, 0.2, 0.3],
    })
    outfile = tmp_path / "clumps.fits"
    mod.match_clumps(outtab, clumps).write(outfile)
    out = Table.read(outfile)
    assert list(out["VFID"]) == ["VFID0000", "VFID0001", "VFID0002"]
    assert list(out["RCL_FS_NCLUMP"][[0, 2]]) == [1, 3]
    assert np.ma.is_masked(out["RCL_FS_NCLUMP"][1])
    assert list(out["RCL_FS_OK"]) == [True, False, True]
    with pytest.raises(ValueError, match="same merge"):
        mod.match_clumps(outtab, clumps[:2])


def test_merge_date_works_for_any_year():
    get_merge_date = load_rowmatched().get_merge_date
    for date in ["20260628", "20261231", "20270105"]:
        assert get_merge_date(f"merged_results_virgo_{date}_with_best_duplicate") == date
    with pytest.raises(ValueError, match="--outfile"):
        get_merge_date("merged_results")


def test_filter_correction_limits():
    tab = make_table()
    tab["FILTER_CORRECTION"] = [1.4, 1.0, 1.0, 1.51, 1.0, 1.2]
    tab = add_science_ready_columns(tab)
    assert list(tab["SCIENCE_READY"]) == [True, False, False, False, False, True]
    assert list(tab["HMORPH_READY"]) == [False] * 5 + [True]


def make_flux_table():
    return Table({
        "TELESCOPE": ["INT", "INT", "INT", "BOK"],
        "HFILTER": ["Halpha", "Halpha", "Ha6657", "Ha4nm"],
        "HFILTER_FILENAME": ["WFC-Ha-197.fits", "WFC-Ha-197.fits",
                             "WFC-Ha-227.fits", "90prime-Ha+4nm.fits"],
        "RFILTER_FILENAME": ["WFC-SDSSr-214.fits"] * 3 + ["BOK90prime-BASSr.fits"],
        "VR": [1500.0, 2000.0, 2900.0, 2000.0],
        "FILTER_CORRECTION": [1.084, 1.050, 1.9, 1.029],
        "H_TOT_FLUX_CGS": np.ones(4),
        "H_TOT_FLUX_CGS_ERR": np.full(4, 0.1),
        "H_PETRO_MAG": np.full(4, 15.0),
        "CSGR_H_TOT_FLUX_CGS": np.ones(4),
        "R24_FLUX_CGS": np.ones(4),
        "H50_ARCSEC": np.ones(4),
    })


def test_filter_corrections():
    old = np.array(make_flux_table()["FILTER_CORRECTION"])
    tab = apply_filter_corrections(make_flux_table())
    new = np.array(tab["FILTER_CORRECTION"])

    assert new[0] == pytest.approx(1.10, abs=0.02)
    assert new[1] == pytest.approx(1.94, abs=0.05)
    assert new[2] == pytest.approx(1.18, abs=0.03)  # was about 1.9 with no shift
    assert new[3] == pytest.approx(1.01, abs=0.01)
    assert np.allclose(tab["FILTER_CORRECTION_CSGR"], old)

    # CS-gr images already have the old filter correction and the constant factor
    oversub = np.array(tab["CONT_OVERSUB"])
    total = new * np.array(tab["NII_FILTER_CORRECTION"]) * oversub
    assert np.allclose(tab["H_TOT_FLUX_CGS"], total)
    assert np.allclose(tab["H_TOT_FLUX_CGS_ERR"], 0.1 * total)
    assert np.allclose(tab["CSGR_H_TOT_FLUX_CGS"], total / oversub / old)
    assert np.allclose(tab["H_PETRO_MAG"], 15 - 2.5 * np.log10(total))
    assert np.allclose(tab["R24_FLUX_CGS"], 1)
    assert np.allclose(tab["H50_ARCSEC"], 1)


def test_uncorrected_fluxes_are_kept():
    tab = make_flux_table()
    old = np.array(tab["FILTER_CORRECTION"])
    tab["H_TOT_FLUX_CGS_UPLIM"] = [2.0, 0.5, 2.0, 2.0]  # the second is no limit
    tab["NSATPIX_CORE_R"] = [100] * 4
    tab = correct_saturated_limits(apply_filter_corrections(tab))

    assert np.allclose(tab["H_TOT_FLUX_CGS_UNCORR"], 1)
    assert np.allclose(tab["H_TOT_FLUX_CGS_ERR_UNCORR"], 0.1)
    assert np.allclose(tab["CSGR_H_TOT_FLUX_CGS_UNCORR"], 1 / old / tab["CONT_OVERSUB"])

    assert np.allclose(tab["CONT_OVERSUB"], [1.0768, 1.0768, 1.0656, 1.0734], atol=1e-3)

    total = tab["FILTER_CORRECTION"] * tab["NII_FILTER_CORRECTION"] * tab["CONT_OVERSUB"]
    for col in ["H_TOT_FLUX_CGS", "H_TOT_FLUX_CGS_ERR", "CSGR_H_TOT_FLUX_CGS"]:
        assert np.allclose(tab[col], tab[f"{col}_UNCORR"] * total)
    for col in ["H_TOT_FLUX_CGS_UPLIM", "H_TOT_FLUX_CGS_UPLIM_UNCORR"]:
        assert list(np.isnan(tab[col])) == [False, True, False, False]


def test_single_row_is_corrected():
    tab = apply_filter_corrections(make_flux_table()[:1])
    assert tab["FILTER_CORRECTION"][0] == pytest.approx(1.10, abs=0.02)


def test_nii_ratio():
    # at 50 Mpc, r = 13.494 is M_r = -20 and M_B = -19
    ratio = predict_nii_ha_ratio([13.494, 5.0, np.nan], [50.0, 50.0, 50.0])
    assert ratio[0] == pytest.approx(10 ** (0.173 * 19 - 3.903), rel=0.01)
    assert ratio[1] == 0.54
    assert ratio[2] == TYPICAL_NII_HA_RATIO


def test_nii_filter_correction():
    wave = np.arange(6400.0, 6800.0)
    trace = SimpleNamespace(wave=wave, trans=np.where(wave < 6570, 90.0, 0.0))

    # both 6548 and Halpha pass, 6583 is lost
    nii = 0.3
    expected = (1 + nii) / (1 + nii * 0.327 / 1.327)
    assert get_nii_filter_correction(trace, 0.0, nii) == pytest.approx(expected)
    assert get_nii_filter_correction(trace, 0.0, 0.0) == pytest.approx(1)

    # a flat filter needs no correction
    trace.trans = np.full(len(wave), 50.0)
    assert get_nii_filter_correction(trace, 0.005, nii) == pytest.approx(1)


def test_beam_smoothing_shifts_and_softens_the_filter():
    wave = np.arange(6400.0, 6750.0)
    trans = np.where((wave > 6530) & (wave < 6620), 90.0, 0.0)
    smooth = smooth_for_beam(wave, trans, 8.5)

    center = np.sum(wave * trans) / trans.sum()
    smooth_center = np.sum(wave * smooth) / smooth.sum()
    assert smooth_center - center == pytest.approx(-8.5, abs=0.1)
    assert smooth.sum() == pytest.approx(trans.sum(), rel=0.01)
    assert np.sum((smooth > 1) & (smooth < 89)) == pytest.approx(34, abs=3)


def test_filter_corrections_are_applied_once():
    once = apply_filter_corrections(make_flux_table())
    flux = np.array(once["H_TOT_FLUX_CGS"])
    twice = apply_filter_corrections(once.copy())
    assert np.array_equal(twice["H_TOT_FLUX_CGS"], flux)
