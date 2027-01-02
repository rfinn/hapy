#!/usr/bin/env python

"""

RUN COMMAND:

python ~/github/hapy/scripts/make_vfs_hapy_rowmatched.py merged_results_virgo_20260514_with_best_duplicate.fits

OUTPUT:
merged_results_virgo_20260514_with_best_duplicate_vfs_rowmatched.fits

"""

import argparse
import re
import numpy as np
from pathlib import Path
from astropy.table import Table
from hapy.utils.results_table import prepare_analysis_table

def safe_str(x):
    try:
        return str(x).strip()
    except Exception:
        return ""


def infer_vfid_from_tag(tag):
    """
    Extract VFID0000-style ID from a HAPY TAG.
    """
    parts = safe_str(tag).split("-")
    for part in parts:
        if part.startswith("VFID"):
            return part
    return ""


def get_vfid_col(tab):
    """
    Prefer DUP_GALID if present, otherwise VFID, otherwise parse TAG.
    """
    if "DUP_GALID" in tab.colnames:
        return np.array([safe_str(x) for x in tab["DUP_GALID"]])

    if "VFID" in tab.colnames:
        return np.array([safe_str(x) for x in tab["VFID"]])

    if "TAG" in tab.colnames:
        return np.array([infer_vfid_from_tag(x) for x in tab["TAG"]])

    raise ValueError("Could not find DUP_GALID, VFID, or TAG column.")


def make_vfs_hapy_rowmatched(tab, n_vfs=6780, all_vfids=None):
    """
    Make 6780-row HAPY table row-matched to VFS VFID order.

    Keeps only rows with USE_FOR_SCIENCE=True if that column exists.
    HAPY column names are preserved.
    Adds:
      HAPY_HAS_OBS
      HAPY_NOBS : number of observations of the galaxy

    all_vfids : VFID of every observation, used for HAPY_NOBS. Pass this if the
    duplicates were already removed from tab. Default: the VFIDs in tab.
    """
    if all_vfids is None:
        all_vfids = get_vfid_col(tab)

    if "USE_FOR_SCIENCE" in tab.colnames:
        use_tab = tab[np.array(tab["USE_FOR_SCIENCE"], dtype=bool)]
    else:
        print("WARNING: USE_FOR_SCIENCE not found; using all rows.")
        use_tab = tab

    use_vfids = get_vfid_col(use_tab)

    rows = []

    # columns to copy from HAPY table
    copy_cols = list(tab.colnames)

    for i in range(n_vfs):
        vfid = f"VFID{i:04d}"

        all_matches = np.where(all_vfids == vfid)[0]
        use_matches = np.where(use_vfids == vfid)[0]

        out = {
            "VFID": vfid,
            "HAPY_HAS_OBS": len(all_matches) > 0,
            "HAPY_NOBS": len(all_matches),
        }

        if len(use_matches) == 1:
            row = use_tab[use_matches[0]]
            for col in copy_cols:
                out[col] = row[col]

        elif len(use_matches) > 1:
            print(f"WARNING: {vfid} has {len(use_matches)} USE_FOR_SCIENCE rows; using first.")
            row = use_tab[use_matches[0]]
            for col in copy_cols:
                out[col] = row[col]

        rows.append(out)

    outtab = Table(rows=rows)

    # Galaxies with no HAPY data have empty cells. FITS would write empty
    # true/false cells as True, so set them to False.
    for col in outtab.colnames:
        if outtab[col].dtype.kind == "b" and hasattr(outtab[col], "filled"):
            outtab[col] = outtab[col].filled(False)

    return outtab


def get_merge_date(stem):
    """
    Return the date (YYYYMMDD) in a merged table name, such as
    merged_results_virgo_20261231_with_best_duplicate.
    """
    for part in stem.split("_"):
        if re.fullmatch(r"20\d{6}", part):
            return part
    raise ValueError(
        f"No date like 20261231 found in {stem}. Use --outfile to name the output."
    )


def main():
    parser = argparse.ArgumentParser(
        description="Create a VFS-row-matched HAPY table ordered by VFID."
    )

    parser.add_argument(
        "hapy_table",
        help="HAPY merged_results table, preferably *_with_best_duplicate.fits",
    )

    parser.add_argument(
        "--outfile",
        default=None,
        help="Output FITS file. Default: <input_stem>_vfs_rowmatched.fits",
    )

    parser.add_argument(
        "--n-vfs",
        type=int,
        default=6780,
        help="Number of VFS rows/VFIDs. Default: 6780.",
    )

    args = parser.parse_args()

    infile = Path(args.hapy_table)
    tab = Table.read(infile)

    # add additional columns
    tab = prepare_analysis_table(tab)

    # count the observations before the duplicates are removed
    all_vfids = get_vfid_col(tab)

    # get best duplicate    
    if 'BEST_DUPLICATE' in tab.colnames:
        tab = tab[tab['BEST_DUPLICATE']]
    else:
        print("WARNING: BEST_DUPLICATE column was not found in", args.hapy_table)
        print("PLEASE SELECT BEST DUPLICATE")
    


    
    outtab = make_vfs_hapy_rowmatched(tab, n_vfs=args.n_vfs, all_vfids=all_vfids)

    from datetime import datetime
    today = datetime.now().strftime("%Y%m%d")

    if args.outfile is None:
        merge_date = get_merge_date(infile.stem)
        outfile = infile.parent / f"vf_v2_hapy_v{merge_date}_{today}.fits"
    else:
        outfile = Path(args.outfile)

    outtab.write(outfile, overwrite=True)

    print(f"Wrote row-matched HAPY table:")
    print(f"  {outfile}")
    print(f"Rows: {len(outtab)}")
    print(f"HAPY detections: {np.sum(outtab['HAPY_HAS_OBS'])}")


if __name__ == "__main__":
    main()
