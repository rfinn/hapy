"""
Milky Way dust and stellar absorption corrections for Halpha fluxes.

These give the *_FLUX_CGS_CORR columns. The other flux columns do not change.
SFR maps (make_sfr_map.py) use the Milky Way dust correction only. Stellar mass
maps (make_mstar_map.py) use the g and r extinctions from the same table.
Dust inside each galaxy is not corrected.
"""

from pathlib import Path

import numpy as np
from astropy.table import Table

from hapy.hatools.filter_transformations import halpha_minus_r_color
from hapy.utils.distances import VIRGO_TABLE_DIR

LEGACY_FILE = VIRGO_TABLE_DIR / "vf_v2_legacy_dr9.fits"

# A(Halpha) / A(DECam r), for the Fitzpatrick (1999) curve with R_V = 3.1
HALPHA_TO_R_EXTINCTION = 0.967

# Stellar Halpha absorption in Angstroms, H_ALPHA_REQW - H_ALPHA_EQW in the SDSS
# galSpecLine table (MPA-JHU), for galaxies observed in Halpha
SDSS_ABSORPTION_FILE = Path(__file__).with_name("sdss_halpha_absorption.csv")

# Linear fit of those values against Legacy g-r, for 370 galaxies with
# 0 < g-r < 1. The scatter is 0.45 A.
ABSORPTION_VS_GR = [-1.195, 2.960]
TYPICAL_ABSORPTION_EW = 2.3
ABSORPTION_EW_ERR = 0.5

# Continuum subtraction error in Angstroms, from the scatter between duplicate
# CS-gr observations with weak Halpha (19 pairs, after removing the sky noise).
# The filter correction multiplies it, because the continuum is subtracted first.
CONTINUUM_EW_ERR = 2.3

# Sky noise in an aperture, relative to sqrt(npix) times the noise per pixel:
#     sqrt(a**2 + (b * sqrt(area in arcsec^2))**2)
# a is correlated noise and b is the uneven background. From empty boxes of
# 3 to 60 arcsec in 100 cutouts. MOS is rough: few of its cutouts are that big.
SKY_NOISE_GROWTH = {
    "BOK": (1.3, 0.065),
    "INT": (1.5, 0.147),
    "HDI": (1.2, 0.060),
    "MOS": (3.0, 0.26),
}
UPPER_LIMIT_NSIGMA = 3

# r magnitude in each filter minus Pan-STARRS r, as [c2, c1, c0] for
# c2*(g-r)**2 + c1*(g-r) + c0. These must match filter_trans_dict in
# HalphaImaging/python3/getzp.py, which sets the r-band zero points.
R_MINUS_PS1_R = {
    "BOK90prime-BASSr.fits": [0.0092, -0.1027, 0.0119],
    "WFC-SDSSr-214.fits": [0.0002, -0.0125, 0.0029],
    "HDI-HarrisR.fits": [0.0030, -0.1440, 0.0156],
    "HDI-SDSSr.fits": [0.0011, -0.0080, -0.0024],
    "MOS-HarrisR.fits": [0.0060, -0.1660, 0.0181],
    "MOS-SDSSr.fits": [0.0027, -0.0356, 0.0027],
}
TYPICAL_OBSERVED_GR = 0.6


def _text(values):
    return np.array([
        (x.decode() if isinstance(x, bytes) else str(x)).strip() for x in values
    ])


def _floats(tab, col):
    return np.ma.filled(np.ma.asarray(tab[col], dtype=float), np.nan)


def read_legacy(filename=LEGACY_FILE):
    """Return {VFID: (r-band Milky Way transmission, dereddened g-r)}."""
    filename = Path(filename).expanduser()
    if not filename.exists():
        raise FileNotFoundError(f"{filename} not found. It has MW_TRANSMISSION_R.")
    tab = Table.read(filename)
    trans_g = _floats(tab, "MW_TRANSMISSION_G")
    trans_r = _floats(tab, "MW_TRANSMISSION_R")
    with np.errstate(divide="ignore", invalid="ignore"):
        gr = -2.5 * np.log10(
            _floats(tab, "FLUX_G") / trans_g / (_floats(tab, "FLUX_R") / trans_r)
        )
    return {v: (t, c) for v, t, c in zip(_text(tab["VFID"]), trans_r, gr)}


def add_ps1_magnitudes(tab, legacy_file=LEGACY_FILE):
    """
    Add r magnitudes in the Pan-STARRS system, for comparing telescopes.

    R24_MAG and R_TOT_MAG_SNR are in the native system of each telescope's
    filter. R24_MAG_PS1 and R_TOT_MAG_PS1 are the same measurements minus the
    filter color term in getzp.py. They are not corrected for dust, and R24 is
    still the 24 mag/arcsec^2 isophote in the native filter.

    GR_OBSERVED is the Legacy g-r behind the color term, without a dust
    correction. It is NaN if it is missing or outside 0 to 1.2. The color term
    then uses TYPICAL_OBSERVED_GR.
    """
    if "R24_MAG_PS1" in tab.colnames or "VFID" not in tab.colnames:
        return tab
    if "R24_MAG" not in tab.colnames or not Path(legacy_file).expanduser().exists():
        return tab

    legacy = Table.read(Path(legacy_file).expanduser())
    with np.errstate(divide="ignore", invalid="ignore"):
        color = -2.5 * np.log10(_floats(legacy, "FLUX_G") / _floats(legacy, "FLUX_R"))
    colors = dict(zip(_text(legacy["VFID"]), color))
    gr = np.array([colors.get(v, np.nan) for v in _text(tab["VFID"])], dtype=float)
    gr[~((gr > 0) & (gr < 1.2))] = np.nan

    color_term = np.array([
        np.polyval(R_MINUS_PS1_R.get(name, [np.nan]), c)
        for name, c in zip(_text(tab["RFILTER_FILENAME"]),
                           np.where(np.isfinite(gr), gr, TYPICAL_OBSERVED_GR))
    ])
    tab["GR_OBSERVED"] = gr
    for native, ps1 in [("R24_MAG", "R24_MAG_PS1"), ("R_TOT_MAG_SNR", "R_TOT_MAG_PS1")]:
        if native in tab.colnames:
            tab[ps1] = _floats(tab, native) - color_term
    return tab


def get_dust_factor(transmission):
    """Factor that corrects Halpha for Milky Way dust, from MW_TRANSMISSION_R."""
    transmission = np.array(transmission, dtype=float)
    transmission[~(transmission > 0)] = np.nan
    return transmission ** -HALPHA_TO_R_EXTINCTION


def get_mw_extinction_factor(cutout_dir, legacy_file=LEGACY_FILE):
    """MW_EXTINCTION_FACTOR for a cutout directory named VFIDxxxx-..."""
    vfid = Path(cutout_dir).name.split("-")[0]
    transmission = read_legacy(legacy_file).get(vfid, (np.nan, np.nan))[0]
    factor = float(get_dust_factor(transmission))
    if not np.isfinite(factor):
        raise ValueError(f"No Milky Way transmission for {vfid} in {legacy_file}")
    return factor


def get_mw_extinction_gr(cutout_dir, legacy_file=LEGACY_FILE):
    """Milky Way A_g and A_r in mag for a cutout directory named VFIDxxxx-..."""
    vfid = Path(cutout_dir).name.split("-")[0]
    filename = Path(legacy_file).expanduser()
    if not filename.exists():
        raise FileNotFoundError(f"{filename} not found. It has MW_TRANSMISSION_R.")
    tab = Table.read(filename)
    rows = np.where(_text(tab["VFID"]) == vfid)[0]
    trans = [_floats(tab, f"MW_TRANSMISSION_{b}")[rows[0]] if len(rows) else np.nan for b in "GR"]
    if not all(t > 0 for t in trans):
        raise ValueError(f"No Milky Way transmission for {vfid} in {legacy_file}")
    return tuple(float(-2.5 * np.log10(t)) for t in trans)


def get_absorption_ew(vfids, gr):
    """
    Stellar Halpha absorption EW (rest frame, positive) and its source.

    The source is sdss (measured in the 3 arcsec fiber), g-r (from the fit to
    those measurements) or typical (no usable color).
    """
    listed = Table.read(SDSS_ABSORPTION_FILE, format="ascii.csv")
    measured = {str(v).strip(): float(ew) for v, ew in zip(listed["VFID"], listed["HA_ABS_EW"])}

    has_color = (gr > 0) & (gr < 1)
    ew = np.where(has_color, np.polyval(ABSORPTION_VS_GR, gr), TYPICAL_ABSORPTION_EW)
    source = np.where(has_color, "g-r", "typical").astype("U7")
    for i, vfid in enumerate(vfids):
        if vfid in measured:
            ew[i], source[i] = measured[vfid], "sdss"
    return ew, source


def _r_flux_within(tab, radius):
    """
    r-band flux inside a radius, from the radii and fluxes in the table.

    Interpolates between the 50%, 75% and R24 values. Outside R24, the flux
    rises to the total at 2 * R24. Galaxies too faint to have an R24 use
    2 * R75 instead.
    """
    r24, f24 = _floats(tab, "R24_ARCSEC"), _floats(tab, "R24_FLUX_CGS")
    total = _floats(tab, "R_TOT_FLUX_CGS_SNR")
    r50, r75 = _floats(tab, "R50_ARCSEC"), _floats(tab, "R75_ARCSEC")
    flux = np.full(len(tab), np.nan)
    for i in range(len(tab)):
        points = [(0.0, 0.0), (r50[i], 0.5 * total[i]), (r75[i], 0.75 * total[i])]
        if np.isfinite(r24[i]) and np.isfinite(f24[i]):
            points = [p for p in points if p[0] < r24[i] and p[1] < f24[i]]
            points += [(r24[i], f24[i]), (2 * r24[i], max(total[i], f24[i]))]
        else:
            points.append((2 * r75[i], total[i]))
        if np.isfinite(radius[i]) and np.all(np.isfinite(points)):
            flux[i] = np.interp(radius[i], *zip(*points))
    return flux


def _aperture_sky_noise(tab, radius):
    """CS-gr sky noise (erg/s/cm^2) in an elliptical aperture, with the filter corrections."""
    growth = np.array([
        SKY_NOISE_GROWTH.get(t, (np.nan, np.nan)) for t in _text(tab["TELESCOPE"])
    ], dtype=float)
    side = np.sqrt(np.pi * radius ** 2 * _floats(tab, "ELL0_BA"))
    white = _floats(tab, "CSGR_SKYSTD_PHYS") * _floats(tab, "PIXSCALE") * side
    for col in ["FILTER_CORRECTION", "NII_FILTER_CORRECTION", "CONT_OVERSUB"]:
        white = white * _floats(tab, col)
    return white * np.hypot(growth[:, 0], growth[:, 1] * side)


def _add_upper_limits(tab, per_ew, absorption, dust):
    """
    Add full errors, upper limits and detection flags for the CS-gr fluxes.

    CSGR_H_R24_FLUX_CGS_CORR_FULLERR  : error from sky noise, continuum
    CSGR_H_TOT_FLUX_CGS_CORR_FULLERR    subtraction, stellar absorption and the
                                        filter shift
    CSGR_H_R24_FLUX_CGS_CORR_UPLIM3SIG: 3 * FULLERR if status is limit, or NaN
    CSGR_H_R24_STATUS : detected (above 3 sigma), limit, no_r24 (no R24, so no
                        R24 flux or limit) or no_error (an input is missing)
    CSGR_H30R24_DETECTED : above 3 sigma inside 0.3 * R24. False does not mean
                           that there is no central Halpha.
    """
    continuum_ew_err = CONTINUUM_EW_ERR * _floats(tab, "FILTER_CORRECTION")

    def full_error(radius, r_flux, flux_col):
        # the filter error scales with the flux, and is 0 if none was measured
        flux = np.nan_to_num(_floats(tab, flux_col))
        return dust * np.sqrt(
            _aperture_sky_noise(tab, radius) ** 2
            + (continuum_ew_err ** 2 + ABSORPTION_EW_ERR ** 2) * (r_flux * per_ew) ** 2
            + (_floats(tab, "FILTER_CORRECTION_FRACERR") * flux) ** 2
        )

    r24 = _floats(tab, "R24_ARCSEC")
    error = full_error(r24, _floats(tab, "R24_FLUX_CGS"), "CSGR_H_R24_FLUX_CGS")
    # a galaxy without a flux has no significant Halpha, so it is a limit
    detected = _floats(tab, "CSGR_H_R24_FLUX_CGS_CORR") > UPPER_LIMIT_NSIGMA * error
    status = np.where(detected, "detected", "limit")
    status[~np.isfinite(error)] = "no_error"
    status[~np.isfinite(r24)] = "no_r24"
    tab["CSGR_H_R24_FLUX_CGS_CORR_FULLERR"] = error
    tab["CSGR_H_R24_FLUX_CGS_CORR_UPLIM3SIG"] = np.where(
        status == "limit", UPPER_LIMIT_NSIGMA * error, np.nan)
    tab["CSGR_H_R24_STATUS"] = status

    radius = _floats(tab, "CSGR_H_MAXDET_ARCSEC")
    tab["CSGR_H_TOT_FLUX_CGS_CORR_FULLERR"] = full_error(
        radius, _r_flux_within(tab, radius), "CSGR_H_TOT_FLUX_CGS")

    r_flux = _floats(tab, "R30R24_FLUX_CGS")
    flux = (_floats(tab, "CSGR_H30R24_FLUX_CGS") + absorption * r_flux * per_ew) * dust
    tab["CSGR_H30R24_DETECTED"] = flux > UPPER_LIMIT_NSIGMA * full_error(
        0.3 * r24, r_flux, "CSGR_H30R24_FLUX_CGS")


def add_fully_corrected_fluxes(tab, legacy_file=LEGACY_FILE):
    """
    Add Halpha fluxes corrected for stellar absorption and Milky Way dust.

    Run this after apply_filter_corrections, which adds the filter corrections.

    HA_ABS_EW, HA_ABS_SOURCE : stellar absorption EW in Angstroms (see
                               get_absorption_ew)
    MW_EXTINCTION_FACTOR     : multiply by this to correct for Milky Way dust

    Each H_R24 and H_TOT flux, for CS-ZP and CS-gr, gets

        flux_CORR = (flux + HA_ABS_EW * (1 + z) * continuum * NII_FILTER_CORRECTION)
                    * MW_EXTINCTION_FACTOR

    The continuum is the r-band flux density in the same aperture, moved to
    Halpha with the g-r color. flux_CORR is total Halpha + [NII]. Errors include
    ABSORPTION_EW_ERR. Galaxies that are not in the Legacy table get NaN.
    _add_upper_limits describes the CS-gr upper limits.
    """
    if "MW_EXTINCTION_FACTOR" in tab.colnames:
        return tab
    if "NII_FILTER_CORRECTION" not in tab.colnames:
        raise ValueError("Run apply_filter_corrections first")

    vfids = _text(tab["VFID"]) if "VFID" in tab.colnames else np.full(len(tab), "")
    try:
        legacy = read_legacy(legacy_file)
    except FileNotFoundError as err:
        if "SCHEME" in tab.colnames and "virgo" in set(_text(tab["SCHEME"])):
            raise
        print(f"WARNING: no fully corrected Halpha fluxes. {err}")
        return tab

    values = np.array([legacy.get(v, (np.nan, np.nan)) for v in vfids], dtype=float)
    transmission, gr = values[:, 0], values[:, 1]
    dust = get_dust_factor(transmission)
    absorption, source = get_absorption_ew(vfids, gr)

    # r-band flux density (per Angstrom) -> continuum at Halpha
    color = np.where((gr > 0) & (gr < 1), gr, 0.5)
    offset = np.array([
        halpha_minus_r_color(inst, rfilt, hfilt, c)
        for inst, rfilt, hfilt, c in zip(
            _text(tab["TELESCOPE"]), _text(tab["RFILTER_FILENAME"]),
            _text(tab["HFILTER_FILENAME"]), color)
    ], dtype=float)
    to_halpha = (
        (_floats(tab, "RFILTER_CENTER") / _floats(tab, "HFILTER_CENTER")) ** 2
        * 10 ** (-0.4 * offset) / _floats(tab, "RFILTER_WIDTH")
    )
    per_ew = to_halpha * (1 + _floats(tab, "VR") / 3.0e5) * _floats(tab, "NII_FILTER_CORRECTION")

    tab["HA_ABS_EW"] = absorption
    tab["HA_ABS_SOURCE"] = source
    tab["MW_EXTINCTION_FACTOR"] = dust

    for prefix in ["", "CSGR_"]:
        apertures = [(f"{prefix}H_R24_FLUX_CGS", None),
                     (f"{prefix}H_TOT_FLUX_CGS", f"{prefix}H_MAXDET_ARCSEC")]
        for col, radius_col in apertures:
            if col not in tab.colnames:
                continue
            r_flux = (_floats(tab, "R24_FLUX_CGS") if radius_col is None
                      else _r_flux_within(tab, _floats(tab, radius_col)))
            added = absorption * r_flux * per_ew
            tab[f"{col}_CORR"] = (_floats(tab, col) + added) * dust
            if f"{col}_ERR" in tab.colnames:
                tab[f"{col}_CORR_ERR"] = dust * np.hypot(
                    _floats(tab, f"{col}_ERR"), ABSORPTION_EW_ERR * r_flux * per_ew
                )
            if f"{col}_UPLIM" in tab.colnames:
                tab[f"{col}_CORR_UPLIM"] = (_floats(tab, f"{col}_UPLIM") + added) * dust
    if "CSGR_SKYSTD_PHYS" in tab.colnames:
        _add_upper_limits(tab, per_ew, absorption, dust)
    return tab
