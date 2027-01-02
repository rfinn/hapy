#!/usr/bin/env python

import argparse
from pathlib import Path

from hapy.hatools.sfr import make_sfr_map
from hapy.utils.distances import VBEST_FILENAME, VIRGO_TABLE_DIR, get_scheme_distance
from hapy.utils.halpha_corrections import LEGACY_FILE, get_mw_extinction_factor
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
        "and corrects the flux for the filter, [NII] and Milky Way dust (needs "
        "run_analysis results and vf_v2_legacy_dr9.fits).",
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
        tabledir = Path(args.tabledir or VIRGO_TABLE_DIR)

        def get_correction(cutout_dir, is_csgr):
            correction = get_halpha_map_correction(
                cutout_dir, is_csgr, environment_file=tabledir / VBEST_FILENAME
            )
            correction["mw_extinction"] = get_mw_extinction_factor(
                cutout_dir, tabledir / LEGACY_FILE.name
            )
            return correction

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
