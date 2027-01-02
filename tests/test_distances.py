"""Tests for Vbest and the code that gets distances from it."""

import json
import sys

import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS

from hapy.scripts import make_mstar_map, make_sfr_map, make_vbest_table
from hapy.utils.distances import VBEST_FILENAME, add_vbest, get_scheme_distance
from hapy.utils.halpha_corrections import LEGACY_FILE
from hapy.utils.results_table import apply_filter_corrections, get_distances


def make_env():
    return Table({
        "VFID": ["VFID0003", "VFID0001", "VFID0002"],
        "cluster_member": [False, True, False],
        "Vcosmic": [1480.0, 300.0, 2220.0],
        "Vmedian": [1480.0, 300.0, 0.0],
    })


@pytest.fixture
def tabledir(tmp_path):
    add_vbest(make_env()).write(tmp_path / VBEST_FILENAME)
    Table({
        "VFID": ["VFID0001", "VFID0002"],
        "FLUX_G": [1.0, 1.0], "FLUX_R": [1.5, 1.5],
        "MW_TRANSMISSION_G": [0.93, 0.85], "MW_TRANSMISSION_R": [0.95, 0.9],
    }).write(tmp_path / LEGACY_FILE.name)
    return tmp_path


def run(module, monkeypatch, *args):
    monkeypatch.setattr(sys, "argv", ["script", *map(str, args)])
    module.main()


def test_vbest():
    env = add_vbest(make_env())
    assert np.allclose(env["Vbest"], [1480, 16.5 * 74, 2220])
    assert list(env["Vbest_source"]) == ["measured", "virgo_cluster", "flow_model"]

    env["Vcosmic"][2] = -50
    with pytest.raises(ValueError, match="1 galaxies"):
        add_vbest(env)


def test_make_vbest_table_keeps_the_original(tmp_path, monkeypatch):
    original = tmp_path / "vf_v2_environment.fits"
    make_env().write(original)
    before = original.read_bytes()
    run(make_vbest_table, monkeypatch, "--tabledir", tmp_path)

    assert original.read_bytes() == before
    new = Table.read(tmp_path / VBEST_FILENAME)
    assert new.colnames == make_env().colnames + ["Vbest", "Vbest_source"]


def test_results_table_distances(tabledir):
    tab = Table({
        "VFID": ["VFID0001", "VFID0002", "VFID0003", "VFID0009"],
        "VR": [-200.0, 2100.0, 1400.0, 1400.0],
    })
    distance, source = get_distances(tab, tabledir / VBEST_FILENAME)
    assert np.allclose(distance, [16.5, 30.0, 20.0, 20.0])
    assert list(source) == ["virgo_cluster", "flow_model", "measured", "velocity"]

    # without the table, every galaxy uses its velocity
    distance, source = get_distances(tab, tabledir / "missing.fits")
    assert np.isnan(distance[0])
    assert np.allclose(distance[1:], [30.0, 20.0, 20.0])
    assert set(source) == {"velocity"}

    # a Virgo table must have it
    tab["SCHEME"] = "virgo"
    with pytest.raises(FileNotFoundError, match="make_vbest_table"):
        get_distances(tab, tabledir / "missing.fits")


def test_missing_vbest_is_an_error(tabledir):
    with pytest.raises(FileNotFoundError, match="make_vbest_table"):
        get_scheme_distance("VFID0001-x", "virgo", tabledir / "nowhere")
    with pytest.raises(ValueError, match="VFID0009"):
        get_scheme_distance("VFID0009-x", "virgo", tabledir)
    assert get_scheme_distance("VFID0001-x") is None


def make_cutout(path, vfid):
    """A small cutout directory with what the map scripts need."""
    tag = f"{vfid}-TEST-INT-20190101-p001"
    cutout = path / tag
    (cutout / "legacy").mkdir(parents=True)
    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    wcs.wcs.cdelt = [-1e-4, 1e-4]
    header = wcs.to_header()
    header["PHOTZP"] = 25.0
    image = np.ones((20, 20))
    fits.writeto(cutout / f"{tag}-CS-gr.fits", image, header)
    fits.writeto(cutout / f"{tag}-CS-ZP.fits", image, header)
    Table({
        "TAG": [tag], "VFID": [vfid], "SCHEME": ["virgo"], "VR": [2100.0],
        "TELESCOPE": ["INT"], "HFILTER": ["Halpha"],
        "HFILTER_FILENAME": ["WFC-Ha-197.fits"],
        "RFILTER_FILENAME": ["WFC-SDSSr-214.fits"], "R24_MAG": [13.0],
        "FILTER_CORRECTION": [1.1], "H_R24_FLUX_CGS": [1.0],
        "CSGR_H_R24_FLUX_CGS": [1.0],
    }).write(cutout / f"{tag}-results.ecsv", format="ascii.ecsv")
    fits.writeto(cutout / "legacy" / f"{tag}-legacy-20-r-ha.fits", image, header)
    fits.writeto(cutout / "legacy" / f"{tag}-legacy-20-gr-smooth.fits", 0.5 * image, header)
    (cutout / "metadata.json").write_text(json.dumps({
        "vr": 900.0, "hafilter_width_A": 95.0, "hafilter_center_A": 6568.0,
    }))
    return cutout


@pytest.mark.parametrize("vfid, distance", [("VFID0001", 16.5), ("VFID0002", 30.0)])
def test_maps_use_vbest(tabledir, monkeypatch, vfid, distance):
    cutout = make_cutout(tabledir, vfid)
    options = ["--scheme", "virgo", "--tabledir", tabledir, "--overwrite"]
    outputs = {
        make_mstar_map: cutout / f"{cutout.name}-mstar-vbest.fits",
        make_sfr_map: cutout / f"{cutout.name}-sfr.fits",
    }
    for module, output in outputs.items():
        run(module, monkeypatch, cutout, *options)
        data, header = fits.getdata(output, header=True)
        assert header["DISTMPC"] == pytest.approx(distance)

        # twice the distance is four times the mass or SFR
        run(module, monkeypatch, cutout, *options,
            "--distance-mpc", 2 * distance)
        assert np.allclose(fits.getdata(output), 4 * data)


@pytest.mark.parametrize("image, flux", [
    ("csgr", "CSGR_H_R24_FLUX_CGS"), ("cszp", "H_R24_FLUX_CGS"),
])
def test_sfr_map_matches_the_table_without_nii(tabledir, monkeypatch, image, flux):
    cutout = make_cutout(tabledir, "VFID0002")
    output = cutout / f"{cutout.name}-sfr.fits"
    run(make_sfr_map, monkeypatch, cutout, "--distance-mpc", 30, "--prefer", image)
    plain, header = fits.getdata(output, header=True)
    assert not header["SFRHAONL"]

    run(make_sfr_map, monkeypatch, cutout, "--distance-mpc", 30, "--prefer", image,
        "--scheme", "virgo", "--tabledir", tabledir, "--overwrite")
    corrected, header = fits.getdata(output, header=True)

    # the table flux started at 1, so it is the correction
    results = Table.read(cutout / f"{cutout.name}-results.ecsv")
    table = apply_filter_corrections(results, tabledir / VBEST_FILENAME)[0]
    assert header["SFRHAONL"]
    assert header["SFRFCOR"] == pytest.approx(table[flux])
    assert header["SFRNIIHA"] == pytest.approx(table["NII_HA_RATIO"])
    assert header["SFRMWEXT"] == pytest.approx(0.9 ** -0.967)
    expected = table[flux] / (1 + table["NII_HA_RATIO"]) * header["SFRMWEXT"]
    assert np.allclose(corrected, plain * expected)


def test_mass_map_corrects_for_milky_way_dust(tabledir, monkeypatch):
    cutout = make_cutout(tabledir, "VFID0002")
    options = ["--distance-mpc", 30, "--overwrite"]
    run(make_mstar_map, monkeypatch, cutout, *options, "--output-suffix", "plain")
    run(make_mstar_map, monkeypatch, cutout, *options,
        "--scheme", "virgo", "--tabledir", tabledir)
    plain = fits.getdata(cutout / f"{cutout.name}-mstar-plain.fits")
    data, header = fits.getdata(cutout / f"{cutout.name}-mstar-vbest.fits", header=True)
    a_g, a_r = -2.5 * np.log10([0.85, 0.9])
    assert header["MWEXT_R"] == pytest.approx(a_r)
    assert np.allclose(data, plain * 10 ** (0.4 * a_r - 1.497 * (a_g - a_r)))


def test_sfr_map_needs_milky_way_dust(tabledir, monkeypatch):
    cutout = make_cutout(tabledir, "VFID0002")
    (tabledir / LEGACY_FILE.name).unlink()
    with pytest.raises(FileNotFoundError, match="MW_TRANSMISSION_R"):
        run(make_sfr_map, monkeypatch, cutout, "--scheme", "virgo", "--tabledir", tabledir)


def test_sfr_map_needs_results(tabledir, monkeypatch):
    cutout = make_cutout(tabledir, "VFID0002")
    (cutout / f"{cutout.name}-results.ecsv").unlink()
    with pytest.raises(FileNotFoundError, match="run_analysis"):
        run(make_sfr_map, monkeypatch, cutout, "--scheme", "virgo", "--tabledir", tabledir)
