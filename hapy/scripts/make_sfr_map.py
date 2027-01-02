#!/usr/bin/env python

import argparse
from functools import partial
from pathlib import Path

from hapy.hatools.sfr import make_sfr_map
from hapy.utils.distances import VBEST_FILENAME, VIRGO_TABLE_DIR, get_scheme_distance
from hapy.utils.results_table import get_halpha_map_correction


def main():
    parser = argparse.ArgumentParser(
        description="Make linear SFR map from HAPY continuum-subtracted Halpha image."
    )

    parser.add_argument("cutout_dir", help="HAPY cutout directory")

    parser.add_argument(
        "--scheme",
        choices=["generic", "virgo", "agc"],
        default="generic",
        help="Dataset scheme; virgo uses Vbest from vf_v2_environment_vbest.fits, "
        "and corrects the flux for the filter and [NII] (needs run_analysis results).",
    )

    parser.add_argument(
        "--tabledir",
        default=None,
        help="Directory containing Virgo tables; used for --scheme virgo.",
    )

    parser.add_argument(
        "--velocity",
        type=float,
        default=None,
        help="Velocity for distance, km/s. Overrides metadata unless --scheme virgo is used.",
    )

    parser.add_argument(
        "--distance-mpc",
        type=float,
        default=None,
        help="Distance in Mpc. Overrides velocity-based distance.",
    )

    parser.add_argument(
        "--prefer",
        choices=["csgr", "cszp"],
        default="csgr",
        help="Preferred continuum-subtracted image.",
    )

    parser.add_argument(
        "--output-suffix",
        default="",
        help="Optional output suffix, e.g. csgr or cszp.",
    )

    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Overwrite existing output.",
    )

    args = parser.parse_args()

    # an explicit --distance-mpc wins; otherwise virgo galaxies use Vbest
    distance = args.distance_mpc
    if distance is None:
        distance = get_scheme_distance(args.cutout_dir, args.scheme, args.tabledir)

    get_correction = None
    if args.scheme == "virgo":
        vbest_file = Path(args.tabledir or VIRGO_TABLE_DIR) / VBEST_FILENAME
        get_correction = partial(get_halpha_map_correction, environment_file=vbest_file)

    out = make_sfr_map(
        args.cutout_dir,
        velocity_kms=args.velocity if distance is None else None,
        distance_mpc=distance,
        prefer=args.prefer,
        output_suffix=args.output_suffix,
        overwrite=args.overwrite,
        get_correction=get_correction,
    )

    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
