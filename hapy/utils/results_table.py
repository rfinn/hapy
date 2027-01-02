#!/usr/bin/env python

"""
results_table.py

Utilities for working with merged HAPY results tables.

Provides:
- safe column extraction helpers
- derived science quantities
- QC flags and tiers
- sample selection

This module is intended to be the single source of truth for
table-level logic used across QC, validation, and science scripts.
"""

from __future__ import annotations

import re

import numpy as np
from astropy.table import Table
from astropy.table import Column

from pathlib import Path

from hapy.utils.distances import VBEST_FILE, read_vbest


#from hapy.utils.astro import KE_SFR_from_redshift

# ----------------------------------------------------------------------
# QC defaults
# ----------------------------------------------------------------------

QC_DEFAULTS = {
    "r_profile_ngood_min": 20,
    "ha_profile_ngood_min": 8,
    "ha_npix_min_extent": 50,
    "ha_npix_min_morph": 100,
    "ha_snr_det_min": 3.0,
    "filter_correction_warn": 1.5,
    "filter_correction_warn_morph": 1.2,
}


# observations with saturated r-band cores, one TAG per row. CORE_ALT_TAG is the
# observation to use instead for total Halpha flux and sizes, if there is one.
SATURATED_CORE_FILE = Path(__file__).with_name("saturated_r_cores.csv")

# this many saturated pixels near the center count as a saturated core
MIN_SATURATED_CORE_PIXELS = 5


# [NII]/Halpha for galaxies with no prediction: the median of the Virgo sample.
# A constant gives the same answer for one galaxy as for the whole table.
TYPICAL_NII_HA_RATIO = 0.088


# ----------------------------------------------------------------------
# basic helpers
# ----------------------------------------------------------------------

def ensure_dir(path: Path) -> None:
    path.mkdir(parents=True, exist_ok=True)

def safe_bool_array(tab: Table, colname: str, default: bool = False) -> np.ndarray:
    if colname not in tab.colnames:
        return np.full(len(tab), default, dtype=bool)

    col = tab[colname]

    try:
        if hasattr(col, "filled"):
            col = col.filled(default)
    except Exception:
        pass

    out = np.zeros(len(tab), dtype=bool)

    for i, v in enumerate(col):
        if v is None:
            out[i] = default
        elif isinstance(v, (bool, np.bool_)):
            out[i] = bool(v)
        else:
            s = str(v).strip().lower()
            if s in ("true", "t", "1", "yes", "y"):
                out[i] = True
            elif s in ("false", "f", "0", "no", "n", "", "none", "nan"):
                out[i] = False
            else:
                out[i] = default

    return out

def safe_float_array(tab: Table, colname: str, default=np.nan) -> np.ndarray:
    if colname not in tab.colnames:
        return np.full(len(tab), default, dtype=float)

    col = tab[colname]

    try:
        if hasattr(col, "filled"):
            col = col.filled(default)
    except Exception:
        pass

    out = np.full(len(tab), default, dtype=float)
    for i, v in enumerate(col):
        try:
            out[i] = float(v)
        except Exception:
            out[i] = default
    return out

def safe_str_array(tab: Table, colname: str, default: str = "") -> np.ndarray:
    """Return a clean string numpy array for a table column."""
    if colname not in tab.colnames:
        return np.full(len(tab), default, dtype=object)

    col = tab[colname]

    try:
        if hasattr(col, "filled"):
            col = col.filled(default)
    except Exception:
        pass

    out = np.full(len(tab), default, dtype=object)

    for i, v in enumerate(col):
        if v is None:
            continue

        s = str(v).strip()

        if s.lower() in ("none", "nan", "null", ""):
            continue

        out[i] = s

    return out

def safe_ratio(num: np.ndarray, den: np.ndarray) -> np.ndarray:
    """Safely divide two float arrays."""
    out = np.full(len(num), np.nan, dtype=float)
    good = np.isfinite(num) & np.isfinite(den) & (den > 0)
    out[good] = num[good] / den[good]
    return out

def first_existing_col(tab: Table, names: list[str]) -> str | None:
    """Return the first existing column from a list of candidate names."""
    for name in names:
        if name in tab.colnames:
            return name
    return None

def first_populated_col(tab: Table, names: list[str]) -> str | None:
    """
    Return the first existing column that has at least one finite value.
    Useful for handling old typo columns like R_FHWM / H_FHWM.
    """
    for name in names:
        if name not in tab.colnames:
            continue
        vals = safe_float_array(tab, name)
        if np.any(np.isfinite(vals)):
            return name
    return None

def median_and_mad(dx: np.ndarray) -> tuple[float, float]:
    """Return median and MAD-like robust scatter."""
    good = np.isfinite(dx)
    if np.sum(good) == 0:
        return np.nan, np.nan
    med = np.nanmedian(dx[good])
    mad = np.nanmedian(np.abs(dx[good] - med))
    return med, mad

def get_std(dx: np.ndarray) -> tuple[float, float]:
    """Return median and MAD-like robust scatter."""
    good = np.isfinite(dx)
    if np.sum(good) == 0:
        return np.nan, np.nan
    std = np.nanstd(dx[good])
    return std


# ----------------------------------------------------------------------
# functions for filtering based on visual inspection
# ----------------------------------------------------------------------

def read_review_csv(review_csv):
    """
    Read Google Sheets review CSV and keep only real galaxy rows.

    Summary rows are ignored by requiring VFID to start with 'VFID'.
    """
    review_csv = Path(review_csv)
    review = Table.read(review_csv, format="ascii.csv")

    tag = np.array([str(x).strip() for x in review["TAG"]])
    keep = np.array([(x not in ("", "None", "nan")) and ("-" in x) for x in tag])

    return review[keep]


def get_excluded_tags(review_csv):
    """
    Return set of TAG values where CATALOG_USE == EXCLUDE.
    """
    review = read_review_csv(review_csv)

    if "TAG" not in review.colnames:
        raise ValueError("Review CSV does not contain TAG column")

    if "CATALOG_USE" not in review.colnames:
        return set()

    tags = np.array([str(x).strip() for x in review["TAG"]])
    use = np.array([str(x).strip().upper() for x in review["CATALOG_USE"]])

    exclude = use == "EXCLUDE"
    return set(tags[exclude])

def write_filtered_cutout_lists(cutout_dir, review_csv, out_prefix="cutouts_keep"):
    """
    Write both:
      - cutouts/<tag> list
      - <tag> list

    Excludes rows with CATALOG_USE == EXCLUDE.
    """
    cutout_dir = Path(cutout_dir)
    excluded = get_excluded_tags(review_csv)

    dirs = sorted([p for p in cutout_dir.iterdir() if p.is_dir()])
    keep_dirs = [p for p in dirs if p.name not in excluded]
    keep_tags = [p.name for p in keep_dirs]

    with open(f"{out_prefix}_with_dir.txt", "w") as fh:
        for p in keep_dirs:
            fh.write(str(p) + "\n")

    with open(f"{out_prefix}_tags.txt", "w") as fh:
        for tag in keep_tags:
            fh.write(tag + "\n")

    print(f"Found {len(dirs)} cutout dirs")
    print(f"Excluded {len(excluded)} reviewed objects")
    print(f"Wrote {len(keep_dirs)} kept dirs")

def add_review_columns(tab, review_csv, key="TAG", review_cols=None):
    """
    Add selected columns from review CSV to merged results table by matching TAG.
    """
    import numpy as np
    from astropy.table import MaskedColumn

    review = read_review_csv(review_csv)

    if review_cols is None:
        review_cols = [
            "REVIEWED",
            "STATUS",
            "CATALOG_USE",
            "VIS_CLASS",
            "VIS_NOTE",
            "MASK_FIX_NEEDED",
            "MASK_FIXED",
            "MASK_ISSUE",
            "MASK_NOTE",
        ]

    if key not in tab.colnames:
        raise ValueError(f"Input table does not contain key column {key}")
    if key not in review.colnames:
        raise ValueError(f"Review CSV does not contain key column {key}")

    review_cols = [c for c in review_cols if c in review.colnames]

    review_map = {
        str(row[key]).strip(): row
        for row in review
        if str(row[key]).strip() not in ("", "None", "nan")
    }

    tags = [str(x).strip() for x in tab[key]]


    for col in review_cols:
        values = []

        for tag in tags:
            if tag in review_map:
                val = review_map[tag][col]
                values.append(str(val).strip())
            else:
                values.append("")

        outname = f"REVIEW_{col}" if col in tab.colnames else col

        maxlen = max([len(v) for v in values] + [1])
        arr = np.array(values, dtype=f"<U{maxlen}")

        if outname in tab.colnames:
            tab[outname] = arr
        else:
            tab.add_column(arr, name=outname)
        
    
    return tab
    
# ----------------------------------------------------------------------
# science columns
# ----------------------------------------------------------------------

def add_science_columns(tab: Table) -> Table:
    """
    Add core derived science columns if missing.
    Safe to call multiple times.
    """
    # raw columns
    r50 = safe_float_array(tab, "R50_ARCSEC")
    h50 = safe_float_array(tab, "H50_ARCSEC")

    r75 = safe_float_array(tab, "R75_ARCSEC")
    h75 = safe_float_array(tab, "H75_ARCSEC")

    r_c30 = safe_float_array(tab, "R_C30")
    h_c30 = safe_float_array(tab, "H_C30_R24")
    
    r25 = safe_float_array(tab, "R25_ARCSEC")
    hmax = safe_float_array(tab, "H_MAXDET_ARCSEC")

    r_p50 = safe_float_array(tab, "R_PETRO_R50_ARCSEC")
    h_p50 = safe_float_array(tab, "H_PETRO_R50_ARCSEC")

    r_gini = safe_float_array(tab, "R_HAPY_GINI")
    h_gini = safe_float_array(tab, "H_HAPY_GINI")

    r_m20 = safe_float_array(tab, "R_HAPY_M20")
    h_m20 = safe_float_array(tab, "H_HAPY_M20")
    
    r_sm_gini = safe_float_array(tab, "R_SM_GINI")
    h_sm_gini = safe_float_array(tab, "H_SM_GINI")

    r_sm_m20 = safe_float_array(tab, "R_SM_M20")
    h_sm_m20 = safe_float_array(tab, "H_SM_M20")

    # optional, but useful for consistency with validation/science plots
    r_asym = safe_float_array(tab, "R_HAPY_ASYM")
    h_asym = safe_float_array(tab, "H_HAPY_ASYM")

    r_mtot = safe_float_array(tab, "R_HAPY_MTOT")
    h_mtot = safe_float_array(tab, "H_HAPY_MTOT")

    r_flux_r24 = safe_float_array(tab, "R24_FLUX_CGS")
    h_flux_r24 = safe_float_array(tab, "H_R24_FLUX_CGS")    

    r_rmom = safe_float_array(tab,"R_HAPY_RMOM_ARCSEC")
    h_rmom = safe_float_array(tab,"H_HAPY_RMOM_ARCSEC")
    
    # derived
    if "H50_R50_RATIO" not in tab.colnames:
        tab["H50_R50_RATIO"] = safe_ratio(h50, r50)
    if "H75_R75_RATIO" not in tab.colnames:
        tab["H75_R75_RATIO"] = safe_ratio(h75, r75)
    if "H_MAXDET_R25_RATIO" not in tab.colnames:
        tab["H_MAXDET_R25_RATIO"] = safe_ratio(hmax, r25)
    if "H_PETRO_R50_RATIO" not in tab.colnames:
        tab["H_PETRO_R50_RATIO"] = safe_ratio(h_p50, r_p50)

    if "HAPY_RMOM_RATIO" not in tab.colnames:
        tab["HAPY_RMOM_RATIO"] = h_rmom/r_rmom
         
    if "DELTA_C30" not in tab.colnames:
        tab["DELTA_C30"] = h_c30 - r_c30

    if "DELTA_GINI" not in tab.colnames:
        tab["DELTA_GINI"] = h_gini - r_gini
    if "DELTA_M20" not in tab.colnames:
        tab["DELTA_M20"] = h_m20 - r_m20
    if "DELTA_ASYM" not in tab.colnames:
        tab["DELTA_ASYM"] = h_asym - r_asym

    if "DELTA_SM_GINI" not in tab.colnames:
        tab["DELTA_SM_GINI"] = h_sm_gini - r_sm_gini
    if "DELTA_SN_M20" not in tab.colnames:
        tab["DELTA_SM_M20"] = h_sm_m20 - r_sm_m20

    if "RATIO_HAPY_MTOT" not in tab.colnames:
        tab["RATIO_HAPY_MTOT"] = np.sqrt(h_mtot/r_mtot)

        
    
    return tab




# ----------------------------------------------------------------------
# QC flags
# ----------------------------------------------------------------------

def add_duplicate_metadata(tab, id_col="VFID"):
    ids = np.array(tab[id_col]).astype(str)

    unique, counts = np.unique(ids, return_counts=True)
    count_map = dict(zip(unique, counts))

    ndup = np.array([count_map[i] for i in ids])

    tab["N_DUP"] = ndup
    tab["IS_DUPLICATE"] = ndup > 1

    return tab




def add_center_offset_columns(tab):
    """
    Add center-offset columns comparing:
      - input coords vs photutils center
      - input coords vs GALFIT center
      - input coords vs GALFIT+conv center
      - photutils center vs GALFIT center
      - photutils center vs GALFIT+conv center
      - GALFIT center vs GALFIT+conv center

    Offsets are added in both pixels and arcsec.

    Expected input columns
    ----------------------
    ELL0_XC, ELL0_YC
    ELLIP_XCENTROID, ELLIP_YCENTROID
    GAL_XC, GAL_YC
    GAL_CXC, GAL_CYC
    PIXSCALE
    """

    def _get(name):
        return np.asarray(tab[name], dtype=float)

    def _offsets(x1, y1, x2, y2, pixscale):
        dx = x2 - x1
        dy = y2 - y1
        dr_pix = np.hypot(dx, dy)

        bad = (
            ~np.isfinite(x1) | ~np.isfinite(y1) |
            ~np.isfinite(x2) | ~np.isfinite(y2)
        )
        dr_pix[bad] = np.nan

        dr_arcsec = dr_pix * pixscale
        bad_arc = bad | ~np.isfinite(pixscale) | (pixscale <= 0)
        dr_arcsec[bad_arc] = np.nan

        dx[bad] = np.nan
        dy[bad] = np.nan
        return dx, dy, dr_pix, dr_arcsec

    try:
        xin = _get("ELL0_XC")
        yin = _get("ELL0_YC")
    except KeyError:
        print("WARNING: did not add center offset columns")
        return tab

    xph = _get("ELLIP_XCENTROID")
    yph = _get("ELLIP_YCENTROID")

    xg = _get("GAL_XC")
    yg = _get("GAL_YC")

    xgc = _get("GAL_CXC")
    ygc = _get("GAL_CYC")

    pixscale = _get("PIXSCALE")

    pairs = [
        ("IN_PHOT", xin, yin, xph, yph),
        ("IN_GAL", xin, yin, xg, yg),
        ("IN_GALC", xin, yin, xgc, ygc),
        ("PHOT_GAL", xph, yph, xg, yg),
        ("PHOT_GALC", xph, yph, xgc, ygc),
        ("GAL_GALC", xg, yg, xgc, ygc),
    ]

    for tag, x1, y1, x2, y2 in pairs:
        dx, dy, dr_pix, dr_arcsec = _offsets(x1, y1, x2, y2, pixscale)

        cols = {
            f"DX_{tag}_PIX": dx,
            f"DY_{tag}_PIX": dy,
            f"DOFF_{tag}_PIX": dr_pix,
            f"DOFF_{tag}_ARCSEC": dr_arcsec,
        }

        for name, values in cols.items():
            if name in tab.colnames:
                tab[name] = values
            else:
                tab.add_column(Column(values, name=name))

    return tab


def add_center_offset_flags(tab, warn_arcsec=2.0, severe_arcsec=5.0):
    """
    Add QC flags based on center offsets in arcsec.

    Uses these scalar offset columns (created by add_center_offset_columns):
      DOFF_IN_PHOT_ARCSEC
      DOFF_IN_GAL_ARCSEC
      DOFF_IN_GALC_ARCSEC
      DOFF_PHOT_GAL_ARCSEC
      DOFF_PHOT_GALC_ARCSEC
      DOFF_GAL_GALC_ARCSEC

    Parameters
    ----------
    warn_arcsec : float
        Threshold for warning flags.
    severe_arcsec : float
        Threshold for severe flags.
    """

    def _flag_from_offset(colname, thresh):
        vals = np.asarray(tab[colname], dtype=float)
        return np.isfinite(vals) & (vals > thresh)

    flag_map_warn = {
        "WARN_CEN_IN_PHOT": "DOFF_IN_PHOT_ARCSEC",
        "WARN_CEN_IN_GAL": "DOFF_IN_GAL_ARCSEC",
        "WARN_CEN_IN_GALC": "DOFF_IN_GALC_ARCSEC",
        "WARN_CEN_PHOT_GAL": "DOFF_PHOT_GAL_ARCSEC",
        "WARN_CEN_PHOT_GALC": "DOFF_PHOT_GALC_ARCSEC",
        "WARN_CEN_GAL_GALC": "DOFF_GAL_GALC_ARCSEC",
    }

    flag_map_severe = {
        "SEVERE_CEN_IN_PHOT": "DOFF_IN_PHOT_ARCSEC",
        "SEVERE_CEN_IN_GAL": "DOFF_IN_GAL_ARCSEC",
        "SEVERE_CEN_IN_GALC": "DOFF_IN_GALC_ARCSEC",
        "SEVERE_CEN_PHOT_GAL": "DOFF_PHOT_GAL_ARCSEC",
        "SEVERE_CEN_PHOT_GALC": "DOFF_PHOT_GALC_ARCSEC",
        "SEVERE_CEN_GAL_GALC": "DOFF_GAL_GALC_ARCSEC",
    }

    for flagname, offcol in flag_map_warn.items():
        vals = _flag_from_offset(offcol, warn_arcsec)
        if flagname in tab.colnames:
            tab[flagname] = vals
        else:
            tab.add_column(Column(vals, name=flagname))

    for flagname, offcol in flag_map_severe.items():
        vals = _flag_from_offset(offcol, severe_arcsec)
        if flagname in tab.colnames:
            tab[flagname] = vals
        else:
            tab.add_column(Column(vals, name=flagname))

    # combined summary flags
    warn_any = np.zeros(len(tab), dtype=bool)
    severe_any = np.zeros(len(tab), dtype=bool)

    for name in flag_map_warn:
        warn_any |= np.asarray(tab[name], dtype=bool)

    for name in flag_map_severe:
        severe_any |= np.asarray(tab[name], dtype=bool)

    if "WARN_CEN_ANY" in tab.colnames:
        tab["WARN_CEN_ANY"] = warn_any
    else:
        tab.add_column(Column(warn_any, name="WARN_CEN_ANY"))

    if "SEVERE_CEN_ANY" in tab.colnames:
        tab["SEVERE_CEN_ANY"] = severe_any
    else:
        tab.add_column(Column(severe_any, name="SEVERE_CEN_ANY"))

    return tab

def build_row_qc_flags(
    tab, max_ha_filter_correction: float = QC_DEFAULTS["filter_correction_warn"]
) -> dict[str, np.ndarray]:
    """
    Unified row-level QC flags for merged HAPY results.

    Returns a dict of boolean and float arrays that both qc_results.py
    and qc_duplicates.py can use.
    """
    flags = {}

    # -----------------------------
    # Core stage booleans
    # -----------------------------
    flags["PSF_OK"] = safe_bool_array(tab, "PSF_OK")
    flags["MASK_OK"] = safe_bool_array(tab, "MASK_OK")
    flags["PHOT_OK"] = safe_bool_array(tab, "PHOT_OK")
    flags["R_PROFILE_OK"] = safe_bool_array(tab, "R_PROFILE_OK")
    flags["H_PROFILE_OK"] = safe_bool_array(tab, "H_PROFILE_OK")
    flags["WARN_R_PROFILE_PEAK"] = safe_bool_array(tab, "R_PROFILE_NONCENTRAL_PEAK")
    flags["R_SM_OK"] = safe_bool_array(tab, "R_SM_OK")
    flags["H_SM_OK"] = safe_bool_array(tab, "H_SM_OK")
    flags["GAL_NC_OK"] = safe_bool_array(tab, "GAL_NC_OK")
    flags["GAL_CV_OK"] = safe_bool_array(tab, "GAL_CV_OK")
    flags["HAPY_MORPH_OK"] = safe_bool_array(tab, "HAPY_MORPH_OK")

    # -----------------------------
    # Warning booleans
    # -----------------------------
    flags["BRIGHT_STAR_FLAG"] = safe_bool_array(tab, "BRIGHT_STAR_FLAG")
    flags["ELL0_MASK_WARN"] = safe_bool_array(tab, "ELL0_MASK_WARN")
    flags["ELL_MISMATCH"] = safe_bool_array(tab, "ELL_MISMATCH")
    flags["WARN_CUTOUT_MISSING"] = (
        np.isfinite(tab["CUTOUT_ELL0_MISSING_FRAC_MAX"]) &
        (tab["CUTOUT_ELL0_MISSING_FRAC_MAX"] > 0.3)
        )
    flags["WARN_CUTOUT_MISSING_SHAPE"] = (
        flags["WARN_CUTOUT_MISSING"] &
        flags["ELL_MISMATCH"]
    )
    # -----------------------------
    # Filter correction
    # -----------------------------
    filt_col = first_existing_col(tab, ["FILTER_CORRECTION", "FILT_COR"])
    if filt_col is not None:
        filtcor = safe_float_array(tab, filt_col)
    else:
        filtcor = np.full(len(tab), np.nan)

    flags["FILTER_CORR"] = filtcor
    flags["FILTER_WARNING"] = np.isfinite(filtcor) & (filtcor > max_ha_filter_correction)

    # -----------------------------
    # Numeric QC helpers
    # -----------------------------
    flags["R_PROFILE_NGOOD"] = safe_float_array(tab, "R_PROFILE_NGOOD")
    flags["H_PROFILE_NGOOD"] = safe_float_array(tab, "H_PROFILE_NGOOD")
    flags["MASKFRAC_GUESS_ELLIPSE"] = safe_float_array(tab, "MASKFRAC_GUESS_ELLIPSE")
    flags["R_PROFILE_MASKFRAC_MAX"] = safe_float_array(tab, "R_PROFILE_MASKFRAC_MAX")    
    flags["H_PROFILE_MASKFRAC_MAX"] = safe_float_array(tab, "H_PROFILE_MASKFRAC_MAX")
    flags["H_HAPY_NPIX"] = safe_float_array(tab, "H_HAPY_NPIX")
    flags["H_HAPY_SNP_DET"] = safe_float_array(tab, "H_HAPY_SNP_DET")
    flags["R50_ARCSEC"] = safe_float_array(tab, "R50_ARCSEC")
    flags["H50_ARCSEC"] = safe_float_array(tab, "H50_ARCSEC")
    flags["H_MAXDET_ARCSEC"] = safe_float_array(tab, "H_MAXDET_ARCSEC")

    # -----------------------------
    # Science-oriented row families
    # -----------------------------
    flags["MASK_PHOT_OK"] = flags["MASK_OK"] & flags["PHOT_OK"]

    flags["PROFILE_OK"] = (
        flags["MASK_OK"] &
        flags["PHOT_OK"] &
        flags["R_PROFILE_OK"] &
        flags["H_PROFILE_OK"]
    )

    flags["R_STRUCTURE_GOOD"] = (
        flags["PHOT_OK"] &
        flags["R_PROFILE_OK"] &
        np.isfinite(flags["R50_ARCSEC"]) & (flags["R50_ARCSEC"] > 0) &
        np.isfinite(flags["R_PROFILE_NGOOD"]) & (flags["R_PROFILE_NGOOD"] >= 20) &
        (
            ~np.isfinite(flags["R_PROFILE_MASKFRAC_MAX"]) |
            (flags["R_PROFILE_MASKFRAC_MAX"] < 0.5)
        ) &
        (~flags["ELL0_MASK_WARN"])
    )

    flags["HA_EXTENT_GOOD"] = (
        flags["PHOT_OK"] &
        flags["H_PROFILE_OK"] &
        np.isfinite(flags["H50_ARCSEC"]) & (flags["H50_ARCSEC"] > 0) &
        np.isfinite(flags["H_MAXDET_ARCSEC"]) & (flags["H_MAXDET_ARCSEC"] > 0) &
        np.isfinite(flags["H_HAPY_NPIX"]) & (flags["H_HAPY_NPIX"] >= 50) &
        np.isfinite(flags["H_PROFILE_NGOOD"]) & (flags["H_PROFILE_NGOOD"] >= 8) &
        (
            ~np.isfinite(flags["H_HAPY_SNP_DET"]) |
            (flags["H_HAPY_SNP_DET"] > 3)
        ) &
        (
            ~np.isfinite(flags["H_PROFILE_MASKFRAC_MAX"]) |
            (flags["H_PROFILE_MASKFRAC_MAX"] < 0.5)
        ) &
        (~flags["FILTER_WARNING"])
    )

    flags["HA_MORPH_GOOD"] = (
        flags["HAPY_MORPH_OK"] &
        #flags["H_SM_OK"] &
        np.isfinite(flags["H_HAPY_NPIX"]) & (flags["H_HAPY_NPIX"] >= 100) &
        (
            ~np.isfinite(flags["H_HAPY_SNP_DET"]) |
            (flags["H_HAPY_SNP_DET"] > 5)
        ) &
        (~flags["FILTER_WARNING"])
    )

    flags["GALFIT_ANY_OK"] = flags["GAL_NC_OK"] | flags["GAL_CV_OK"]
    flags["GALFIT_BOTH_OK"] = flags["GAL_NC_OK"] & flags["GAL_CV_OK"]

    flags["WARN_MASK"] = (
        flags["ELL0_MASK_WARN"] |
        (np.isfinite(flags["MASKFRAC_GUESS_ELLIPSE"]) & (flags["MASKFRAC_GUESS_ELLIPSE"] > 0.3))
        #(np.isfinite(flags["R_PROFILE_MASKFRAC_MAX"]) & (flags["R_PROFILE_MASKFRAC_MAX"] > 0.3)) |
        #(np.isfinite(flags["H_PROFILE_MASKFRAC_MAX"]) & (flags["H_PROFILE_MASKFRAC_MAX"] > 0.3))
    )

    flags["WARN_WEAK_HA"] = (
        (np.isfinite(flags["H_HAPY_NPIX"]) & (flags["H_HAPY_NPIX"] < 50)) |
        (np.isfinite(flags["H_PROFILE_NGOOD"]) & (flags["H_PROFILE_NGOOD"] < 8)) |
        (np.isfinite(flags["H_HAPY_SNP_DET"]) & (flags["H_HAPY_SNP_DET"] < 3))
    )

    # Measurement quality only: ignores CATALOG_USE and saturated cores, and
    # requires well-detected Halpha. The catalog's SCIENCE_READY flag is set
    # in add_science_ready_columns().
    flags["QC_SCIENCE_READY"] = (
        flags["R_STRUCTURE_GOOD"] &
        flags["HA_EXTENT_GOOD"] &
        (~flags["BRIGHT_STAR_FLAG"]) &
        (~flags["ELL_MISMATCH"])
    )

    flags["TECHNICAL_PROBLEM"] = ~flags["MASK_PHOT_OK"]

    flags["SCIENCE_PROBLEM"] = (
        ~flags["PROFILE_OK"] |
        flags["FILTER_WARNING"] |
        flags["WARN_MASK"] |
        flags["WARN_WEAK_HA"] |
        flags["BRIGHT_STAR_FLAG"] |
        flags["ELL_MISMATCH"]
    )

    return flags


# -- this is a duplicate function from when I was building this in scripts
# -- this is currently NOT USED!!!
# -- keeping in case some part is useful down the road...
# def add_qc_flags(tab: Table, qc: dict | None = None) -> Table:
#     """
#     Add QC tiering and usability flags.

#     Parameters
#     ----------
#     tab : astropy.table.Table
#         Input merged results table.

#     qc : dict or None
#         Optional override dictionary for QC thresholds.
#         Keys may include:
#           - r_profile_ngood_min
#           - ha_profile_ngood_min
#           - ha_npix_min_extent
#           - ha_npix_min_morph
#           - ha_snr_det_min
#           - filter_correction_warn
#     """

#     if "QC_TIER" in tab.colnames:
#         return tab

#     cfg = QC_DEFAULTS.copy()
#     if qc is not None:
#         cfg.update(qc)

#     n = len(tab)

#     phot_ok = safe_bool_array(tab, "PHOT_OK")
#     rprof_ok = safe_bool_array(tab, "R_PROFILE_OK")
#     hprof_ok = safe_bool_array(tab, "H_PROFILE_OK")
#     morph_ok = safe_bool_array(tab, "HAPY_MORPH_OK")
#     h_sm_ok = safe_bool_array(tab, "H_SM_OK")
#     gal_nc_ok = safe_bool_array(tab, "GAL_NC_OK")
#     gal_cv_ok = safe_bool_array(tab, "GAL_CV_OK")

#     bright_star = safe_bool_array(tab, "BRIGHT_STAR_FLAG")
#     mask_warn = safe_bool_array(tab, "ELL0_MASK_WARN")
#     ell_warn = safe_bool_array(tab, "ELL_MISMATCH")

#     filt = safe_float_array(tab, "FILTER_CORRECTION")
#     warn_filter = np.isfinite(filt) & (filt > cfg["filter_correction_warn"])

#     r50 = safe_float_array(tab, "R50_ARCSEC")
#     h50 = safe_float_array(tab, "H50_ARCSEC")
#     hmax = safe_float_array(tab, "H_MAXDET_ARCSEC")

#     h_npix = safe_float_array(tab, "H_HAPY_NPIX")
#     h_ngood = safe_float_array(tab, "H_PROFILE_NGOOD")
#     h_snr = safe_float_array(tab, "H_HAPY_SNP_DET")
#     r_ngood = safe_float_array(tab, "R_PROFILE_NGOOD")

#     use_r = np.zeros(n, dtype=int)
#     use_ha = np.zeros(n, dtype=int)
#     use_hm = np.zeros(n, dtype=int)
#     use_gf = np.zeros(n, dtype=int)

#     good_r = (
#         phot_ok &
#         rprof_ok &
#         np.isfinite(r50) & (r50 > 0) &
#         np.isfinite(r_ngood) & (r_ngood >= cfg["r_profile_ngood_min"])
#     )
#     use_r[good_r] = 2
#     use_r[good_r & mask_warn] = 1

#     good_ha = (
#         phot_ok &
#         hprof_ok &
#         np.isfinite(h50) & (h50 > 0) &
#         np.isfinite(hmax) & (hmax > 0) &
#         np.isfinite(h_npix) & (h_npix >= cfg["ha_npix_min_extent"]) &
#         np.isfinite(h_ngood) & (h_ngood >= cfg["ha_profile_ngood_min"]) &
#         (~warn_filter)
#     )
#     use_ha[good_ha] = 2

#     weak_ha = (
#         (np.isfinite(h_npix) & (h_npix < cfg["ha_npix_min_extent"])) |
#         (np.isfinite(h_ngood) & (h_ngood < cfg["ha_profile_ngood_min"])) |
#         (np.isfinite(h_snr) & (h_snr < cfg["ha_snr_det_min"]))
#     )
#     use_ha[good_ha & weak_ha] = 1

#     good_hm = (
#         morph_ok &
#         h_sm_ok &
#         np.isfinite(h_npix) & (h_npix >= cfg["ha_npix_min_morph"]) &
#         (~warn_filter)
#     )
#     use_hm[good_hm] = 2
#     use_hm[good_hm & weak_ha] = 1

#     use_gf[gal_nc_ok | gal_cv_ok] = 2

#     tab["USE_R_STRUCTURE"] = use_r
#     tab["USE_HA_EXTENT"] = use_ha
#     tab["USE_HA_MORPH"] = use_hm
#     tab["USE_GALFIT"] = use_gf

#     if "WARN_FILTER" not in tab.colnames:
#         tab["WARN_FILTER"] = warn_filter
#     if "WARN_MASK" not in tab.colnames:
#         tab["WARN_MASK"] = mask_warn
#     if "WARN_BRIGHT_STAR" not in tab.colnames:
#         tab["WARN_BRIGHT_STAR"] = bright_star
#     if "WARN_ELLIPSE" not in tab.colnames:
#         tab["WARN_ELLIPSE"] = ell_warn
#     if "WARN_WEAK_HA" not in tab.colnames:
#         tab["WARN_WEAK_HA"] = weak_ha

#     center_warn = tab["WARN_CEN_ANY"]
    
#     tier = np.full(n, "F", dtype="U1")

#     for i in range(n):
#         if not phot_ok[i]:
#             tier[i] = "F"
#         elif use_r[i] == 0 or use_ha[i] == 0:
#             tier[i] = "D"
#         elif mask_warn[i] or bright_star[i] or warn_filter[i] or ell_warn[i] or center_warn[i]:
#         tier[i] = "C"
#         elif use_hm[i] < 2:
#             tier[i] = "B"
#         else:
#             tier[i] = "A"

#     tab["QC_TIER"] = tier

#     return tab


# ----------------------------------------------------------------------
# pipeline interface
# ----------------------------------------------------------------------

# def prepare_results_table(tab: Table, qc: dict | None = None) -> Table:
#     """
#     Apply standard derived science and QC columns.

#     Parameters
#     ----------
#     tab : astropy.table.Table
#         Input merged results table.

#     qc : dict or None
#         Optional QC-threshold overrides passed to add_qc_flags().
#     """
#     tab = add_science_columns(tab)
#     tab = add_qc_flags(tab, qc=qc)
#     return tab


def add_qc_columns(
    tab: Table,
    max_ha_filter_correction: float = QC_DEFAULTS["filter_correction_warn"],
) -> Table:
    """
    Attach QC columns from build_row_qc_flags() to the table.

    This replaces the older science_firstlook-specific add_qc_flags()
    implementation and uses the canonical QC logic.
    """
    flags = build_row_qc_flags(tab, max_ha_filter_correction=max_ha_filter_correction)
    for key, val in flags.items():
        if key not in tab.colnames:
            tab[key] = val
    return tab


def add_qc_tier(tab: Table) -> Table:
    """
    Add a minimal QC tier if missing.

    Uses canonical QC columns if available; otherwise computes them first.
    Safe to call multiple times.
    """
    if "QC_TIER" in tab.colnames:
        return tab

    if "R_STRUCTURE_GOOD" not in tab.colnames:
        tab = add_qc_columns(tab)

    phot_ok = safe_bool_array(tab, "PHOT_OK")
    use_r = safe_bool_array(tab, "R_STRUCTURE_GOOD")
    use_ha = safe_bool_array(tab, "HA_EXTENT_GOOD")
    use_hm = safe_bool_array(tab, "HA_MORPH_GOOD")

    bright_star = safe_bool_array(tab, "BRIGHT_STAR_FLAG")
    mask_warn = safe_bool_array(tab, "WARN_MASK")
    ell_warn = safe_bool_array(tab, "ELL_MISMATCH")
    warn_filter = safe_bool_array(tab, "FILTER_WARNING")
    center_warn = tab["WARN_CEN_ANY"]
    r_profile_offcenter = tab["WARN_R_PROFILE_PEAK"]

    cutout_missing_warn = tab["WARN_CUTOUT_MISSING"]
    cutout_missing_shape = tab["WARN_CUTOUT_MISSING_SHAPE"]     
    n = len(tab)
    tier = np.full(n, "F", dtype="U1")

    for i in range(n):
        if not phot_ok[i]:
            tier[i] = "F"
        elif (not use_r[i]) or (not use_ha[i]):
            tier[i] = "D"
        elif mask_warn[i] or bright_star[i] or warn_filter[i] or ell_warn[i] or center_warn[i] or r_profile_offcenter[i] or cutout_missing_warn[i]:
            tier[i] = "C"
        elif not use_hm[i]:
            tier[i] = "B"
        else:
            tier[i] = "A"

    tab["QC_TIER"] = tier
    return tab

def add_vfindex(tab):
    vfindex = np.full(len(tab), -1, dtype=int)

    for i in range(len(tab)):
        val = tab["VFID"][i]

        if isinstance(val, str) and val.startswith("VFID"):
            try:
                vfindex[i] = int(val.replace("VFID", ""))
            except ValueError:
                pass

    tab["VFINDEX"] = vfindex
    return tab

# def add_vfindex(tab):
#     vfindex = np.zeros(len(tab))

#     for i in range(len(tab)):
#         vfindex[i] = int(tab['VFID'][i].replace('VFID',''))
#     vfindex = np.array(vfindex,'i')
#     tab["VFINDEX"] = vfindex
#     return tab


def select_sample(tab: Table, sample: str = "AB") -> np.ndarray:
    """
    Select QC subset.

    Parameters
    ----------
    sample : str
        One of: A, AB, ABC, ALL
    """
    tier = safe_str_array(tab, "QC_TIER", default="F")
    sample = sample.upper()

    if sample == "A":
        return tier == "A"
    elif sample == "AB":
        return np.isin(tier, ["A", "B"])
    elif sample == "ABC":
        return np.isin(tier, ["A", "B", "C"])
    elif sample == "ALL":
        return np.ones(len(tab), dtype=bool)

    raise ValueError(f"Unknown sample: {sample}")


def get_review_priority(tab: Table) -> np.ndarray:
    """
    Review priority focused on core science reliability.

    High = fundamental measurement failure
    Medium = caution / common issues
    Low = not urgent
    """
    if "QC_TIER" not in tab.colnames:
        tab = prepare_analysis_table(tab, copy=False)

    n = len(tab)
    priority = np.full(n, "low", dtype="U16")

    # -----------------------------
    # HIGH: core failures
    # -----------------------------
    high = (
        ~safe_bool_array(tab, "PHOT_OK") |
        ~safe_bool_array(tab, "HAPY_MORPH_OK") |
        safe_bool_array(tab, "BRIGHT_STAR_FLAG") |
        safe_bool_array(tab, "WARN_MASK") |
        safe_bool_array(tab, "SEVERE_CEN_ANY") |
        safe_bool_array(tab, "WARN_CUTOUT_MISSING_SHAPE")
    )

    priority[high] = "high"

    # -----------------------------
    # MEDIUM: cautionary
    # -----------------------------
    medium = (
        safe_bool_array(tab, "ELL_MISMATCH") |
        safe_bool_array(tab, "WARN_WEAK_HA") |
        safe_bool_array(tab, "WARN_CEN_ANY") |
        safe_bool_array(tab, "WARN_R_PROFILE_PEAK") |
        safe_bool_array(tab, "WARN_CUTOUT_MISSING") 
        )

    priority[medium & (~high)] = "medium"

    return priority

def get_clean_science_mask(tab, exclude_caution=True, exclude_tbd=True):
    """
    Return boolean mask for clean science/validation samples.
    """
    import numpy as np

    keep = np.ones(len(tab), dtype=bool)

    if "CATALOG_USE" in tab.colnames:
        use = np.array([str(x).strip().upper() for x in tab["CATALOG_USE"]])

        keep &= use != "EXCLUDE"

        if exclude_caution:
            keep &= use != "CAUTION"

        if exclude_tbd:
            keep &= use != "TBD"

    # Basic quality cuts
    for col in ["PHOT_OK", "MASK_OK"]:
        if col in tab.colnames:
            keep &= np.asarray(tab[col], dtype=bool)

    # Avoid known warning cases
    for col in [
        "WARN_MASK",
        "BRIGHT_STAR_FLAG",
        "WARN_CUTOUT_MISSING",
        "WARN_CUTOUT_MISSING_SHAPE",
    ]:
        if col in tab.colnames:
            keep &= ~np.asarray(tab[col], dtype=bool)

    return keep

def get_saturated_core_mask(tab):
    """
    Return True for observations with a saturated r-band core.

    Uses the TAGs listed in saturated_r_cores.csv, any rows already marked in a
    BLANK_BOK_R_CORE column, and rows where run_analysis found saturated r-band
    pixels near the galaxy center (NSATPIX_CORE_R).
    """
    saturated = safe_bool_array(tab, "BLANK_BOK_R_CORE")

    if "NSATPIX_CORE_R" in tab.colnames:
        saturated |= safe_float_array(tab, "NSATPIX_CORE_R") >= MIN_SATURATED_CORE_PIXELS

    if "TAG" in tab.colnames:
        listed = Table.read(SATURATED_CORE_FILE, format="ascii.csv")
        listed_tags = {str(x).strip() for x in listed["TAG"]}
        saturated |= np.array(
            [str(x).strip() in listed_tags for x in tab["TAG"]], dtype=bool
        )

    return saturated


def get_core_alt_tags(tab):
    """
    Return the observation to use for total Halpha flux and sizes when the
    r-band core is saturated. Blank when there is none.
    """
    if "TAG" not in tab.colnames:
        return np.full(len(tab), "", dtype="U1")

    listed = Table.read(SATURATED_CORE_FILE, format="ascii.csv")
    alt_tags = {
        str(row["TAG"]).strip(): str(row["CORE_ALT_TAG"]).strip()
        for row in listed
        if not np.ma.is_masked(row["CORE_ALT_TAG"])
    }
    return np.array([alt_tags.get(str(x).strip(), "") for x in tab["TAG"]], dtype=str)


def correct_saturated_limits(tab):
    """
    Keep the saturation limits only where they describe a saturated core.

    Early versions of run_analysis set R_FLUX_LOWER_LIMIT, H_FLUX_CORE_EXCLUDED
    and the Halpha upper limits for flagged pixels anywhere in the galaxy, such
    as a star or bleed trail. They need at least MIN_SATURATED_CORE_PIXELS
    flagged pixels near the center. An upper limit below the measured flux is
    not a limit, so it is set to NaN.
    """
    if "NSATPIX_CORE_R" not in tab.colnames:
        return tab

    has_core = np.zeros(len(tab), dtype=bool)
    for col in ["NSATPIX_CORE_R", "NSATPIX_CORE_H"]:
        if col in tab.colnames:
            has_core |= safe_float_array(tab, col) >= MIN_SATURATED_CORE_PIXELS

    for col in ["R_FLUX_LOWER_LIMIT", "H_FLUX_CORE_EXCLUDED"]:
        if col in tab.colnames:
            tab[col] = safe_bool_array(tab, col) & has_core

    for col in ["H_TOT_FLUX_CGS", "CSGR_H_TOT_FLUX_CGS"]:
        limit = f"{col}_UPLIM"
        if col in tab.colnames and limit in tab.colnames:
            values = safe_float_array(tab, limit).copy()
            values[~has_core | (values < safe_float_array(tab, col))] = np.nan
            tab[limit] = values
            for other in [f"{limit}_UNCORR", f"{col}_CORR_UPLIM"]:
                if other in tab.colnames:
                    tab[other][np.isnan(values)] = np.nan

    return tab


def get_halpha_flux_columns(tab, prefix=""):
    """Halpha columns in erg/s/cm^2, with their errors and upper limits."""
    return [
        c for c in tab.colnames
        if re.fullmatch(prefix + r"H\w*_FLUX_CGS(_ERR|_UPLIM)?", c)
    ]


def get_distances(tab, environment_file=VBEST_FILE):
    """
    Return each galaxy's distance in Mpc, and where it comes from.

    Distances are Vbest / 74 and the sources are Vbest_source (see
    hapy.utils.distances). Galaxies without a Vbest use VR / 70, and their
    source is "velocity". A Virgo table needs the Vbest file, so that a missing
    file is not overlooked.
    """
    velocity = safe_float_array(tab, "VR")
    distance = np.where(velocity > 0, velocity, np.nan) / 70.0
    source = np.full(len(tab), "velocity", dtype="U13")

    if "VFID" not in tab.colnames:
        return distance, source
    try:
        best = read_vbest(environment_file)
    except FileNotFoundError as err:
        if "virgo" in set(safe_str_array(tab, "SCHEME")):
            raise
        print(f"WARNING: using VR / 70 for distances. {err}")
        return distance, source

    for i, vfid in enumerate(safe_str_array(tab, "VFID")):
        if vfid in best:
            distance[i], source[i] = best[vfid]
    return distance, source


def predict_nii_ha_ratio(r_mag, distance_mpc):
    """
    Predict [NII]/Halpha, with both [NII] lines, from r-band luminosity.

    Uses the integrated relation of Kennicutt et al. (2008, ApJS, 178, 247),
    log([NII]/Halpha) = -0.173 M_B - 3.903, with an upper limit of 0.54.
    Assumes M_B = M_r + 1. Galaxies without a magnitude or distance get
    TYPICAL_NII_HA_RATIO.
    """
    r_mag = np.asarray(r_mag, dtype=float)
    distance_pc = np.asarray(distance_mpc, dtype=float) * 1e6
    abs_mag_b = r_mag - 5 * np.log10(distance_pc / 10.0) + 1.0
    ratio = np.minimum(10 ** (-0.173 * abs_mag_b - 3.903), 0.54)
    return np.where(np.isfinite(ratio), ratio, TYPICAL_NII_HA_RATIO)


def get_nii_filter_correction(trace, redshift, nii_ha):
    """
    Extra factor that turns transmission-corrected Halpha into Halpha + [NII].

    Multiplying a flux by FILTER_CORRECTION assumes that [NII] has the same
    transmission as Halpha. This factor accounts for the real transmission of
    the [NII] 6548 and 6583 lines. It is above 1 when the filter loses more [NII]
    than Halpha.
    """
    ratio_6548 = 0.327  # [NII] 6548 / 6583

    def transmission(rest_wave):
        wave = rest_wave * (1 + np.asarray(redshift, dtype=float))
        return np.interp(wave, trace.wave, trace.trans, left=0, right=0)

    t_ha = transmission(6562.8)
    t_nii = (transmission(6583.5) + ratio_6548 * transmission(6548.05)) / (1 + ratio_6548)
    return (1 + nii_ha) * t_ha / (t_ha + nii_ha * t_nii)


def apply_filter_corrections(tab, environment_file=VBEST_FILE):
    """
    Correct Halpha fluxes for the filter transmission at each galaxy's velocity.

    FILTER_CORRECTION is the correction for Halpha alone. It is updated for
    filters with an entry in filter_shift (hapy.hatools.filter_transmission),
    and the science-ready flags use it. FILTER_CORRECTION_CSGR keeps the value
    that make_cs_gr.py already applied to the CS-gr image.

    NII_FILTER_CORRECTION accounts for [NII] light that the filter loses, so that
    corrected fluxes from every telescope are total Halpha + [NII]. It uses
    NII_HA_RATIO, which is predicted from r-band luminosity, not measured.
    DISTANCE_MPC and DISTANCE_SOURCE hold the distance behind that luminosity
    (see get_distances).

    FILTER_CORRECTION_FRACERR is the fractional error in the product of those two
    corrections, from the uncertainty in the filter shift (filter_shift_err).

    CONT_OVERSUB is a constant for each filter pair. It restores the Halpha
    light that is subtracted with the continuum, because the r-band image also
    contains the line.

    CS-gr images already include FILTER_CORRECTION_CSGR and CONT_OVERSUB, from
    make_cs_gr.py. CS-ZP images include neither. Each corrected flux, error and
    upper limit has an _UNCORR column with none of these corrections, so that
    for both versions

        flux = flux_UNCORR * FILTER_CORRECTION * NII_FILTER_CORRECTION
               * CONT_OVERSUB

    Magnitudes match the corrected fluxes.

    Sizes, morphology, sky noise and fluxes in image units are not changed.
    HAFLUX_FILTER_CORRECTED marks a corrected table, so that running this again
    does nothing.
    """
    if "HAFLUX_FILTER_CORRECTED" in tab.colnames:
        return tab

    from hapy.hatools.filter_properties import get_continuum_oversubtraction
    from hapy.hatools.filter_transmission import FilterTrace, filter_shift, filter_shift_err

    applied = safe_float_array(tab, "FILTER_CORRECTION")
    correction = applied.copy()
    nii_correction = np.ones(len(tab))
    fractional_err = np.zeros(len(tab))
    names = np.array([str(x).strip() for x in tab["HFILTER_FILENAME"]])
    velocity = safe_float_array(tab, "VR")
    distance, distance_source = get_distances(tab, environment_file)
    nii_ha = predict_nii_ha_ratio(safe_float_array(tab, "R24_MAG"), distance)

    for name in filter_shift:
        rows = np.where((names == name) & np.isfinite(applied))[0]
        if len(rows) == 0:
            continue
        redshift = velocity[rows] / 3.0e5  # same c as the cutout stage

        def get_corrections(shift_offset=0.0):
            trace = FilterTrace(
                str(tab["HFILTER"][rows[0]]).strip(),
                instrument=str(tab["TELESCOPE"][rows[0]]).strip(),
                shift_offset=shift_offset,
            )
            # get_trans_correction needs more than one value
            halpha = trace.get_trans_correction(np.append(redshift, redshift[0]))[:-1]
            return halpha, get_nii_filter_correction(trace, redshift, nii_ha[rows])

        correction[rows], nii_correction[rows] = get_corrections()
        low, high = [
            np.prod(get_corrections(sign * filter_shift_err[name]), axis=0) for sign in (-1, 1)
        ]
        fractional_err[rows] = np.abs(high - low) / 2 / (correction[rows] * nii_correction[rows])

    tab["FILTER_CORRECTION"] = correction
    tab["FILTER_CORRECTION_CSGR"] = applied
    tab["DISTANCE_MPC"] = distance
    tab["DISTANCE_SOURCE"] = distance_source
    tab["NII_HA_RATIO"] = nii_ha
    tab["NII_FILTER_CORRECTION"] = nii_correction
    tab["FILTER_CORRECTION_FRACERR"] = fractional_err
    oversub = np.array([
        get_continuum_oversubtraction(str(r).strip(), h)
        for r, h in zip(tab["RFILTER_FILENAME"], names)
    ])
    tab["CONT_OVERSUB"] = oversub

    total = correction * nii_correction * oversub
    for prefix, already in [("", np.ones(len(tab))), ("CSGR_", applied * oversub)]:
        factor = total / already
        for col in get_halpha_flux_columns(tab, prefix):
            tab[f"{col}_UNCORR"] = tab[col] / already
            tab[col] = tab[col] * factor
        col = f"{prefix}H_PETRO_MAG"
        if col in tab.colnames:
            tab[col] = tab[col] - 2.5 * np.log10(factor)

    tab["HAFLUX_FILTER_CORRECTED"] = np.isfinite(correction)
    return tab


def get_halpha_map_correction(cutout_dir, is_csgr, environment_file=VBEST_FILE):
    """
    Corrections for one galaxy's continuum-subtracted image.

    Uses the galaxy's *-results.ecsv from run_analysis and the same code as the
    merged table. Returns a dictionary:

    flux_correction : multiply the image by this to get total Halpha + [NII],
                      as in the table. It allows for the corrections that are
                      already in CS-gr images.
    nii_ha          : predicted [NII]/Halpha. Divide by 1 + nii_ha to get
                      Halpha alone.
    """
    cutout_dir = Path(cutout_dir)
    results = cutout_dir / f"{cutout_dir.name}-results.ecsv"
    if not results.exists():
        raise FileNotFoundError(f"{results} not found. Run run_analysis first.")

    tab = apply_filter_corrections(
        Table.read(results, format="ascii.ecsv"), environment_file
    )
    row = tab[-1]
    correction = float(row["FILTER_CORRECTION"]) * float(row["NII_FILTER_CORRECTION"])
    if is_csgr:
        correction /= float(row["FILTER_CORRECTION_CSGR"])
    else:
        correction *= float(row["CONT_OVERSUB"])
    if not (np.isfinite(correction) and correction > 0):
        raise ValueError(f"No usable filter correction in {results}")
    return {"flux_correction": correction, "nii_ha": float(row["NII_HA_RATIO"])}


# HDI Harris R coadds whose zero point depends on the brightness of the stars
# used in the fit, so R (and the subtracted continuum) may be too bright
UNCERTAIN_R_ZP_COADDS = ("HDI-20170520-p013", "HDI-20170522-p016")


def get_uncertain_r_zp_mask(tab):
    """True for observations from a coadd in UNCERTAIN_R_ZP_COADDS."""
    if "TAG" not in tab.colnames:
        return np.zeros(len(tab), dtype=bool)
    suffixes = tuple(f"-{coadd}" for coadd in UNCERTAIN_R_ZP_COADDS)
    tags = np.asarray(tab["TAG"]).astype(str)
    return np.array([tag.strip().endswith(suffixes) for tag in tags], dtype=bool)


def add_science_ready_columns(
    tab,
    max_ha_filter_correction=QC_DEFAULTS["filter_correction_warn"],
    max_morph_filter_correction=QC_DEFAULTS["filter_correction_warn_morph"],
):
    """
    Add the sample-selection flags, replacing any existing values.

    FILTER_WARNING   : Halpha filter correction above the limit
    BLANK_BOK_R_CORE : saturated r-band core (see saturated_r_cores.csv)
    CORE_ALT_TAG     : observation to use for total Halpha flux and sizes when
                       the core is saturated
    CLEAN            : passes get_clean_science_mask()
    HCLEAN           : CLEAN and no FILTER_WARNING
    SCIENCE_READY    : HCLEAN, reviewed (CATALOG_USE is CLEAN or USE), and
                       no saturated r-band core
    HMORPH_READY     : SCIENCE_READY, with the stricter filter-correction limit
                       for Halpha morphology and sizes
    R_ZP_WARNING     : uncertain R zero point (see UNCERTAIN_R_ZP_COADDS).
                       A warning only: it doesn't change the flags above.

    These describe each observation. To get one row per galaxy, also require
    USE_FOR_SCIENCE.
    """
    tab = correct_saturated_limits(tab)

    flags = build_row_qc_flags(
        tab, max_ha_filter_correction=max_ha_filter_correction
    )

    # get_clean_science_mask() reads the warning flags as table columns
    cols = [
        c for c in ["CATALOG_USE", "PHOT_OK", "MASK_OK", "BRIGHT_STAR_FLAG"]
        if c in tab.colnames
    ]
    qc = tab[cols].copy() if cols else Table()
    for col in ["WARN_MASK", "WARN_CUTOUT_MISSING", "WARN_CUTOUT_MISSING_SHAPE"]:
        qc[col] = flags[col]

    clean = get_clean_science_mask(qc)
    hclean = clean & ~flags["FILTER_WARNING"]
    saturated = get_saturated_core_mask(tab)

    if "CATALOG_USE" in tab.colnames:
        use = np.array([str(x).strip().upper() for x in tab["CATALOG_USE"]])
        reviewed = np.isin(use, ["CLEAN", "USE"])
    else:
        print("WARNING: no CATALOG_USE column; SCIENCE_READY ignores the visual review")
        reviewed = np.ones(len(tab), dtype=bool)

    tab["FILTER_WARNING"] = flags["FILTER_WARNING"]
    tab["BLANK_BOK_R_CORE"] = saturated
    tab["CORE_ALT_TAG"] = get_core_alt_tags(tab)
    tab["CLEAN"] = clean
    tab["HCLEAN"] = hclean
    tab["SCIENCE_READY"] = hclean & reviewed & ~saturated
    morph_warning = np.isfinite(flags["FILTER_CORR"]) & (
        flags["FILTER_CORR"] > max_morph_filter_correction
    )
    tab["HMORPH_READY"] = tab["SCIENCE_READY"] & ~morph_warning
    tab["R_ZP_WARNING"] = get_uncertain_r_zp_mask(tab)

    return tab

def prepare_analysis_table(
    tab: Table,
    add_qc: bool = True,
    add_tier: bool = True,    
    #add_derived: bool = True,
    add_duplicates=True,    
    add_science: bool = True,    
    copy: bool = True,
) -> Table:
    """
    Standard table preparation for QC, validation, and first-look science.

    Safe to call from qc_results.py, validate_measurements.py,
    validate_duplicates.py, validate_dashboards.py, and science_firstlook.py.
    """
    if copy:
        tab = tab.copy()
        
    if add_qc:
        tab = add_center_offset_columns(tab)
        tab = add_center_offset_flags(tab)
        tab = add_qc_columns(tab)

    if add_tier:
        tab = add_qc_tier(tab)

    #if add_derived:
    #    tab = add_derived_columns(tab)

    if add_duplicates:
        tab = add_duplicate_metadata(tab)

    if add_science:
        tab = add_science_columns(tab)

    # add vfindex
    #if ("VFID" in tab.colnames) and ("VFINDEX" not in tab.colnames):
    #    tab = add_vfindex(tab)

    # improving logic so it doesn't call add_vfindex if VFID column is empty
    if ("VFID" in tab.colnames) and ("VFINDEX" not in tab.colnames):
        #vfid = np.asarray(tab["VFID"])
        vfid = tab["VFID"]
        has_valid_vfid = np.any([isinstance(x, str) and x.startswith("VFID") for x in vfid])
        if has_valid_vfid:
            print("UPDATE: adding VFINDEX")
            tab = add_vfindex(tab)
        else:
            print("WARNING: not adding VFINDEX")

        
    if "REVIEW_PRIORITY" not in tab.colnames:
        tab["REVIEW_PRIORITY"] = get_review_priority(tab)
        priority = tab["REVIEW_PRIORITY"]
        vals, counts = np.unique(priority, return_counts=True)
        print("REVIEW_PRIORITY SUMMARY")
        print(dict(zip(vals, counts)))

        for name in ["ELL_MISMATCH", "FILTER_WARNING", "WARN_MASK", "BRIGHT_STAR_FLAG", "WARN_WEAK_HA"]:
            arr = safe_bool_array(tab, name)
            print(name, np.sum(arr))
    tab = add_science_ready_columns(tab)
    return tab
