"""Tests for merging per-galaxy result tables."""

import numpy as np
from astropy.table import Table

from hapy.scripts.merge_results import merge_tables


def test_merge_keeps_full_strings(tmp_path):
    names = ["NGC3512", "WISEAJ152209.95+583819.7", "UGC1"]
    sources = ["auto", "manual", "built"]
    files = []
    for i, (name, source) in enumerate(zip(names, sources)):
        tab = Table({"TAG": [f"VFID{i}"], "GALNAME": [name], "MASK_SOURCE": [source]})
        tab["CSGR_FITS"] = [f"VFID{i}-CS-gr.fits"] if i != 2 else [np.nan]
        tab["R50"] = [1.5] if i != 1 else [2]
        files.append(tmp_path / f"VFID{i}-results.ecsv")
        tab.write(files[-1], format="ascii.ecsv")

    out = tmp_path / "merged.fits"
    merge_tables(files, str(out), "run_analysis")
    merged = Table.read(out)
    assert list(merged["GALNAME"]) == names
    assert list(merged["MASK_SOURCE"]) == sources
    assert list(merged["CSGR_FITS"])[:2] == ["VFID0-CS-gr.fits", "VFID1-CS-gr.fits"]
    assert list(merged["R50"]) == [1.5, 2.0, 1.5]


def test_fixed_seeing_clumps_go_in_their_own_table(tmp_path):
    # FITS tables hold at most 999 columns
    files = []
    for i in range(2):
        tab = Table({"TAG": [f"VFID{i}-X"], "VFID": [f"VFID{i}"], "HCL_NCLUMP": [i]})
        for j in range(700):
            tab[f"OTHER_{j}"] = [1.0]
        for prefix in ["RCL_FS_", "HCL_300PC_SUB_", "CSGR_HCL_400PC_"]:
            for j in range(120):
                tab[f"{prefix}{j}"] = [float(i)]
        files.append(tmp_path / f"VFID{i}-results.ecsv")
        tab.write(files[-1], format="ascii.ecsv")

    out = tmp_path / "merged.fits"
    merge_tables(files, str(out), "run_analysis")
    merged = Table.read(out)
    clumps = Table.read(tmp_path / "merged_clumps.fits")
    assert "HCL_NCLUMP" in merged.colnames
    assert not any("_FS_" in c or "00PC_" in c for c in merged.colnames)
    assert len(clumps.colnames) == 2 + 360
    assert list(clumps["TAG"]) == list(merged["TAG"])
    assert list(clumps["RCL_FS_0"]) == [0.0, 1.0]
