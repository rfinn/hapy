"""
Filter color transformations for CS-gr continuum subtraction.

The fits return:

    Halpha_mag - R_mag = f(g-r)

where f is a polynomial in g-r.

Coefficients are stored in np.polyval order:

    [a2, a1, a0]

so:

    delta_mag = a2*(g-r)^2 + a1*(g-r) + a0

Use in CS-gr as:

    mag_r_to_Ha = mag_r + delta_mag
    delta_flux = 10**(-0.4 * delta_mag)
"""

from pathlib import Path

import numpy as np

from hapy.hatools.filter_transmission import (
    get_halpha_filtername,
    get_rband_filtername,
)


def _filter_stem(filtername):
    """
    Convert canonical filter filename to lookup key.
    """
    stem = Path(str(filtername)).stem

    # Remove plus signs used in some Halpha names
    stem = stem.replace("+", "")

    # BOK Halpha filter files may be named 90prime-Ha4nm,
    # while coefficient table uses BOK90prime-Ha4nm.
    if stem.startswith("90prime-Ha"):
        return "BOK" + stem

    # Historical key for INT/WFC r-band transformation table
    if stem == "WFC-SDSSr-214":
        return "WFC-SDSSr214"

    # Historical keys for INT/WFC Halpha transformation table
    if stem == "WFC-Ha-197":
        return "WFC-Ha197"

    if stem == "WFC-Ha-227":
        return "WFC-Ha227"

    return stem


# def _filter_stem(filtername):
#     """
#     Convert canonical filter filename to lookup key.

#     Examples
#     --------
#     BOK90prime-BASSr.fits -> BOK90prime-BASSr
#     WFC-SDSSr-214.fits   -> WFC-SDSSr214
#     90prime-Ha+4nm.fits  -> BOK90prime-Ha4nm
#     """
#     stem = Path(str(filtername)).stem

#     # Remove plus signs used in metadata/filter filenames
#     stem = stem.replace("+", "")

#     # Historical key for INT/WFC transformation table
#     if stem == "WFC-SDSSr-214":
#         return "WFC-SDSSr214"

#     # BOK Halpha filter files may be named 90prime-Ha4nm,
#     # while coefficient table uses BOK90prime-Ha4nm.
#     if stem.startswith("90prime-Ha"):
#         return "BOK" + stem

#     return stem


# Quadratic fits to synthetic magnitudes of about 6100 MaStar stars with
# 0 < g-r < 1 (Pan-STARRS g and r), with 3-sigma clipping.
#
# Halpha absorption is removed from the stars before fitting: 6528-6600 A is
# replaced with a straight line between the mean fluxes at 6500-6528 A and
# 6600-6625 A. The fits therefore describe the stellar continuum only, and
# CS-gr fluxes are not corrected for stellar Halpha absorption.
#
# The WFC-Ha197 curve is shifted 7 A blueward. Using the 8.5 A beam shift and
# smoothing in filter_transmission.py instead changes the fit by about 0.001 mag.
#
# These replace the fits from filter_transformations/notebooks/filtertrans-dev.ipynb.
# That notebook prints coefficients with the constant first (astropy
# Polynomial1D order). Reverse them before using them here.
HALPHA_MINUS_R_COEFFS = {
    "BOK90prime-BASSr": {
        "BOK90prime-Ha4nm": [0.0270, -0.1509, 0.0163],
    },
    "MOS-SDSSr": {
        "MOS-Ha4nm": [0.0366, -0.2167, 0.0220],
        "MOS-Ha8nm": [0.0337, -0.2212, 0.0192],
        "MOS-Ha12nm": [0.0436, -0.2390, 0.0197],
        "MOS-Ha16nm": [0.0540, -0.2570, 0.0219],
    },
    "MOS-HarrisR": {
        "MOS-Ha4nm": [0.0398, -0.0914, 0.0062],
        "MOS-Ha8nm": [0.0366, -0.0941, 0.0028],
        "MOS-Ha12nm": [0.0415, -0.1074, 0.0025],
        "MOS-Ha16nm": [0.0476, -0.1223, 0.0043],
    },
    "HDI-SDSSr": {
        "HDI-Ha4nm": [0.0427, -0.2439, 0.0242],
        "HDI-Ha8nm": [0.0362, -0.2450, 0.0196],
        "HDI-Ha12nm": [0.0492, -0.2678, 0.0214],
        "HDI-Ha16nm": [0.0633, -0.2903, 0.0247],
    },
    "HDI-HarrisR": {
        "HDI-Ha4nm": [0.0439, -0.1131, 0.0093],
        "HDI-Ha8nm": [0.0354, -0.1108, 0.0038],
        "HDI-Ha12nm": [0.0439, -0.1298, 0.0048],
        "HDI-Ha16nm": [0.0545, -0.1501, 0.0080],
    },
    "WFC-SDSSr214": {
        "WFC-Ha197": [0.0426, -0.2293, 0.0279],
        "WFC-Ha227": [0.0364, -0.2478, 0.0213],
    },
}


def get_halpha_minus_r_coeffs(instrument, rfilter, hfilter):
    """
    Return polynomial coefficients for Halpha_mag - R_mag as a function of g-r.

    Parameters
    ----------
    instrument : str
        Instrument name, e.g. BOK, MOS, HDI, INT.
    rfilter : str
        r-band FITS FILTER keyword or canonical r-band filter filename.
    hfilter : str
        Halpha filter name from metadata, e.g. Ha+4nm, Ha4nm, Ha197.

    Returns
    -------
    coeffs : list[float]
        Polynomial coefficients in np.polyval order.
    """

    # Allow already-canonical filenames from metadata.json
    if str(rfilter).endswith(".fits"):
        rband_filtername = str(rfilter)
    else:
        rband_filtername = get_rband_filtername(instrument, rfilter)

    if str(hfilter).endswith(".fits"):
        halpha_filtername = str(hfilter)
    else:
        halpha_filtername = get_halpha_filtername(instrument, hfilter)

    rkey = _filter_stem(rband_filtername)
    hkey = _filter_stem(halpha_filtername)

    try:
        return HALPHA_MINUS_R_COEFFS[rkey][hkey]
    except KeyError as exc:
        available = {
            rk: list(hdict.keys())
            for rk, hdict in HALPHA_MINUS_R_COEFFS.items()
        }

        raise KeyError(
            "No Halpha-R color transformation found for:\n"
            f"  instrument = {instrument}\n"
            f"  rfilter    = {rfilter}\n"
            f"  hfilter    = {hfilter}\n"
            f"  canonical r filter  = {rband_filtername} -> {rkey}\n"
            f"  canonical Ha filter = {halpha_filtername} -> {hkey}\n"
            f"Available transformations:\n{available}"
        ) from exc


def halpha_minus_r_color(instrument, rfilter, hfilter, gr):
    """
    Evaluate Halpha_mag - R_mag as a function of g-r color.

    Parameters
    ----------
    instrument : str
        Instrument name, e.g. BOK, MOS, HDI, INT.
    rfilter : str
        r-band FITS FILTER keyword or canonical r-band filter filename.
    hfilter : str
        Halpha filter name from metadata or canonical Halpha filter filename.
    gr : array-like
        g-r color image or scalar.

    Returns
    -------
    delta_mag : array-like
        Halpha_mag - R_mag correction in magnitudes.
    """

    coeffs = get_halpha_minus_r_coeffs(instrument, rfilter, hfilter)
    return np.polyval(coeffs, gr)


def halpha_minus_r_color_from_metadata(meta, gr):
    """
    Convenience wrapper using metadata.json contents.

    Expected metadata keys:
        telescope
        rfilter_name
        hafilter or hafilter_name
    """

    instrument = meta["telescope"]
    rfilter = meta.get("rfilter_name")

    if rfilter is None:
        raise KeyError("metadata is missing required key 'rfilter_name'")

    hfilter = meta.get("hafilter_name", meta.get("hafilter"))

    if hfilter is None:
        raise KeyError("metadata is missing required key 'hafilter' or 'hafilter_name'")

    return halpha_minus_r_color(instrument, rfilter, hfilter, gr)
