"""Tests for the stellar absorption and Milky Way dust corrections."""

import numpy as np
import pytest
from astropy.table import Table

from hapy.utils.halpha_corrections import (
    add_fully_corrected_fluxes,
    add_ps1_magnitudes,
    get_absorption_ew,
)
from hapy.utils.results_table import correct_saturated_limits


def make_table():
    n = 3
    return Table({
        "VFID": ["VFID0001", "VFID0002", "VFID9999"],
        "SCHEME": ["virgo"] * n,
        "TELESCOPE": ["BOK"] * n,
        "RFILTER_FILENAME": ["BOK90prime-BASSr.fits"] * n,
        "HFILTER_FILENAME": ["90prime-Ha+4nm.fits"] * n,
        "RFILTER_CENTER": np.full(n, 6410.8),
        "RFILTER_WIDTH": np.full(n, 1400.0),
        "HFILTER_CENTER": np.full(n, 6410.8),
        "VR": np.zeros(n),
        "NII_FILTER_CORRECTION": np.ones(n),
        "R24_ARCSEC": np.full(n, 10.0),
        "R50_ARCSEC": np.full(n, 5.0),
        "R75_ARCSEC": np.full(n, 8.0),
        "R24_FLUX_CGS": np.full(n, 1400.0),
        "R_TOT_FLUX_CGS_SNR": np.full(n, 1600.0),
        "H_R24_FLUX_CGS": [10.0, -1.0, 10.0],
        "H_R24_FLUX_CGS_ERR": np.full(n, 1.0),
        "H_TOT_FLUX_CGS": np.full(n, 10.0),
        "H_TOT_FLUX_CGS_UPLIM": [20.0, 5.0, 20.0],
        "H_MAXDET_ARCSEC": [10.0, 20.0, 10.0],
        "NSATPIX_CORE_R": np.full(n, 100),
    })


@pytest.fixture
def legacy(tmp_path):
    filename = tmp_path / "legacy.fits"
    Table({
        "VFID": ["VFID0001", "VFID0002"],
        "FLUX_G": [1.0, 1.0], "FLUX_R": [1.5849, 100.0],  # g-r = 0.5, 5
        "MW_TRANSMISSION_G": [0.9, 0.9], "MW_TRANSMISSION_R": [0.9, 0.9],
    }).write(filename)
    return filename


def test_corrected_flux(legacy):
    before = make_table()
    tab = add_fully_corrected_fluxes(make_table(), legacy)
    dust = 0.9 ** -0.967
    shift = 10 ** (0.4 * 0.0524)  # BOK continuum at Halpha for g-r = 0.5

    assert np.allclose(tab["MW_EXTINCTION_FACTOR"][:2], dust)
    assert list(tab["HA_ABS_SOURCE"]) == ["g-r", "typical", "typical"]
    absorption = tab["HA_ABS_EW"][0]
    assert absorption == pytest.approx(2.36, abs=0.01)
    assert tab["H_R24_FLUX_CGS_CORR"][0] == pytest.approx(
        (10 + absorption * shift) * dust, rel=1e-3)
    assert tab["H_R24_FLUX_CGS_CORR"][1] > 0  # absorption hid the emission
    assert tab["H_R24_FLUX_CGS_CORR_ERR"][0] == pytest.approx(
        dust * np.hypot(1, 0.5 * shift), rel=1e-3)
    # the total flux uses the continuum inside its own radius
    added = tab["H_TOT_FLUX_CGS_CORR"][1] / dust - 10
    assert added == pytest.approx(2.3 * shift * 1600 / 1400, rel=1e-3)

    assert np.isnan(tab["H_R24_FLUX_CGS_CORR"][2])  # no dust value
    for col in before.colnames:
        assert np.all(before[col] == tab[col])


def test_upper_limits_stay_matched(legacy):
    tab = correct_saturated_limits(add_fully_corrected_fluxes(make_table(), legacy))
    assert np.isfinite(tab["H_TOT_FLUX_CGS_CORR_UPLIM"][0])
    assert np.isnan(tab["H_TOT_FLUX_CGS_CORR_UPLIM"][1])


def test_missing_legacy_table(tmp_path):
    with pytest.raises(FileNotFoundError):
        add_fully_corrected_fluxes(make_table(), tmp_path / "none.fits")
    tab = make_table()
    tab["SCHEME"] = ["other"] * 3
    tab = add_fully_corrected_fluxes(tab, tmp_path / "none.fits")
    assert "H_R24_FLUX_CGS_CORR" not in tab.colnames


def test_measured_absorption_is_used():
    ew, source = get_absorption_ew(["VFID2153", "VFID9999"], np.array([0.5, np.nan]))
    assert list(source) == ["sdss", "typical"]
    assert ew[1] == 2.3


def test_total_flux_without_r24(legacy):
    tab = make_table()
    tab["R24_ARCSEC"][0] = tab["R24_FLUX_CGS"][0] = np.nan
    tab = add_fully_corrected_fluxes(tab, legacy)
    assert np.isnan(tab["H_R24_FLUX_CGS_CORR"][0])
    assert tab["H_TOT_FLUX_CGS_CORR"][0] > tab["H_TOT_FLUX_CGS"][0]


def add_csgr(tab):
    n = len(tab)
    for col, value in {
        "PIXSCALE": 0.5, "ELL0_BA": 1 / np.pi, "CSGR_SKYSTD_PHYS": 0.02,
        "FILTER_CORRECTION": 1.1, "FILTER_CORRECTION_FRACERR": 0.1, "CONT_OVERSUB": 1.0, "R30R24_FLUX_CGS": 280.0,
        "CSGR_H_MAXDET_ARCSEC": 10.0, "CSGR_H_TOT_FLUX_CGS": 10.0,
    }.items():
        tab[col] = np.full(n, value)
    tab["CSGR_H_R24_FLUX_CGS"] = [100.0, 1.0, 100.0]
    tab["CSGR_H30R24_FLUX_CGS"] = [50.0, 50.0, 50.0]
    return tab


def test_upper_limits(legacy):
    tab = add_fully_corrected_fluxes(add_csgr(make_table()), legacy)
    assert list(tab["CSGR_H_R24_STATUS"]) == ["detected", "limit", "no_error"]
    assert list(tab["CSGR_H30R24_DETECTED"]) == [True, True, False]

    dust = 0.9 ** -0.967
    shift = 10 ** (0.4 * 0.0524)
    sky = 0.02 * 0.5 * 10 * 1.1 * np.hypot(1.3, 0.065 * 10)
    error = dust * np.sqrt(
        sky ** 2 + ((2.3 * 1.1) ** 2 + 0.5 ** 2) * shift ** 2 + (0.1 * 100) ** 2)
    assert tab["CSGR_H_R24_FLUX_CGS_CORR_FULLERR"][0] == pytest.approx(error, rel=1e-3)
    limit = tab["CSGR_H_R24_FLUX_CGS_CORR_UPLIM3SIG"]
    assert limit[1] == pytest.approx(3 * tab["CSGR_H_R24_FLUX_CGS_CORR_FULLERR"][1])
    assert np.isnan(limit[0]) and np.isnan(limit[2])


def test_upper_limit_without_flux_or_r24(legacy):
    tab = add_csgr(make_table())
    tab["CSGR_H_R24_FLUX_CGS"][0] = np.nan
    tab["R24_ARCSEC"][1] = tab["R24_FLUX_CGS"][1] = np.nan
    tab = add_fully_corrected_fluxes(tab, legacy)
    assert list(tab["CSGR_H_R24_STATUS"]) == ["limit", "no_r24", "no_error"]
    limit = tab["CSGR_H_R24_FLUX_CGS_CORR_UPLIM3SIG"]
    assert limit[0] > 0 and np.isnan(limit[1])
    assert tab["CSGR_H_TOT_FLUX_CGS_CORR_FULLERR"][1] > 0


def test_ps1_magnitudes(legacy):
    tab = make_table()
    tab["R24_MAG"] = np.full(3, 15.0)
    tab["R_TOT_MAG_SNR"] = np.full(3, 14.5)
    tab = add_ps1_magnitudes(tab, legacy)
    bok = lambda gr: 0.0092 * gr ** 2 - 0.1027 * gr + 0.0119
    assert np.allclose(tab["R24_MAG_PS1"], 15 - np.array([bok(0.5), bok(0.6), bok(0.6)]), atol=1e-5)
    assert np.allclose(tab["R_TOT_MAG_PS1"] - 14.5, tab["R24_MAG_PS1"] - 15)
    assert list(np.isfinite(tab["GR_OBSERVED"])) == [True, False, False]
    assert np.all(tab["R24_MAG"] == 15)
