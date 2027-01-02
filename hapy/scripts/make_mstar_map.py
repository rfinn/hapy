#!/usr/bin/env python

import argparse
from pathlib import Path

from hapy.utils.distances import VIRGO_TABLE_DIR, get_scheme_distance
from hapy.utils.halpha_corrections import LEGACY_FILE, get_mw_extinction_gr
from hapy.hatools.mstar import make_mstar_map


def main():
    parser = argparse.ArgumentParser(
        description="Make stellar-mass map from Legacy r and g-r images."
    )

    parser.add_argument("cutout_dir", help="HAPY cutout directory")
    parser.add_argument("--velocity", type=float, default=None, help="Velocity for distance, km/s")
    parser.add_argument("--distance-mpc", type=float, default=None, help="Distance in Mpc")
    parser.add_argument("--smoothing", type=int, default=15, help="Boxcar smoothing size")
    parser.add_argument("--output-suffix", default=None,
                        help="Output filename suffix. Default: vbest for --scheme virgo, otherwise vcosmic.")
    parser.add_argument("--overwrite", action="store_true", help="Overwrite existing output")
    parser.add_argument(
        "--scheme",
        choices=["generic", "virgo", "agc"],
        default="generic",
        help="Dataset scheme; virgo uses Vbest distances and corrects for Milky Way "
        "dust (needs vf_v2_legacy_dr9.fits).",
    )

    parser.add_argument(
        "--tabledir",
        default=None,
        help="Directory containing Virgo tables; used for --scheme virgo.",
    )
    args = parser.parse_args()
    # an explicit --distance-mpc wins; otherwise virgo galaxies use Vbest
    distance = args.distance_mpc
    if distance is None:
        distance = get_scheme_distance(args.cutout_dir, args.scheme, args.tabledir)

    suffix = args.output_suffix or ("vbest" if args.scheme == "virgo" else "vcosmic")

    mw_extinction = (0.0, 0.0)
    if args.scheme == "virgo":
        tabledir = Path(args.tabledir or VIRGO_TABLE_DIR)
        mw_extinction = get_mw_extinction_gr(args.cutout_dir, tabledir / LEGACY_FILE.name)

    out = make_mstar_map(
        args.cutout_dir,
        velocity_kms=args.velocity if distance is None else None,
        distance_mpc=distance,
        smoothing=args.smoothing,
        output_suffix=suffix,
        overwrite=args.overwrite,
        mw_extinction=mw_extinction,
    )

    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
