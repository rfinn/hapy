#!/usr/bin/env python

"""
Add Vbest and Vbest_source to a copy of vf_v2_environment.fits.

The original table is not changed. See hapy/utils/distances.py for what Vbest is.
"""

import argparse
from collections import Counter
from pathlib import Path

from astropy.table import Table

from hapy.utils.distances import VBEST_FILENAME, VIRGO_TABLE_DIR, add_vbest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--tabledir",
        default=str(VIRGO_TABLE_DIR),
        help="Directory with vf_v2_environment.fits. The new table goes here too.",
    )
    args = parser.parse_args()

    tabledir = Path(args.tabledir).expanduser()
    env = add_vbest(Table.read(tabledir / "vf_v2_environment.fits"))

    outfile = tabledir / VBEST_FILENAME
    env.write(outfile, overwrite=True)
    print(f"Wrote {outfile}")
    print(dict(Counter(str(s) for s in env["Vbest_source"])))


if __name__ == "__main__":
    main()
