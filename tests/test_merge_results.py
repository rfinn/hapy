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
