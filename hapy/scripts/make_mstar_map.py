#!/usr/bin/env python

import argparse

from hapy.utils.distances import get_scheme_distance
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
        help="Filename parsing scheme for coadd images.",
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

    out = make_mstar_map(
        args.cutout_dir,
        velocity_kms=args.velocity if distance is None else None,
        distance_mpc=distance,
        smoothing=args.smoothing,
        output_suffix=suffix,
        overwrite=args.overwrite,
    )

    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
