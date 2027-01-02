# Reviewing Sample

- using `review_sample_20260612`
- setting `CATALOG_USE`
  
|	  `CATALOG_USE` | Meaning |
|---|---|
|  `CLEAN` | Science ready |
| `CAUTION` | significant contamination from neighbor or star, or partial coverage |
| `EXCLUDE` | swamped by neighbor or star |

`VIS_CLASS` should indicate reason (e.g. star or neighbor)

# Flags in the catalog

`add_science_ready_columns()` in `hapy/utils/results_table.py` sets these.
`inspect_cs_images.py make-table` adds them to the merged catalog, and
`make_vfs_hapy_rowmatched.py` adds them to the VFS-matched catalog.

| Column | True when |
|---|---|
| `SCIENCE_READY` | `HCLEAN`, `CATALOG_USE` is `CLEAN` or `USE`, and the r-band core is not saturated |
| `HCLEAN` | `CLEAN` and the filter correction is 1.5 or less |
| `CLEAN` | `CATALOG_USE` is not `CAUTION`, `TBD` or `EXCLUDE`, photometry and mask are OK, no more than 30% of the galaxy is masked or missing, and there is no bright-star flag |
| `FILTER_WARNING` | the filter correction is above 1.5 |
| `BLANK_BOK_R_CORE` | the r-band core is saturated |
| `R_ZP_WARNING` | the R zero point is uncertain (HDI fields 20170520-p013 and 20170522-p016). R may be too bright, so the Halpha flux may be too low. This is only a warning and does not change `SCIENCE_READY` |
| `QC_SCIENCE_READY` | the r-band and Halpha measurements are both well determined. This was called `SCIENCE_READY` before December 2026. It ignores `CATALOG_USE` and leaves out galaxies with weak Halpha |

- The flags describe each observation. For one row per galaxy in the merged
  catalog, also require `USE_FOR_SCIENCE`.
- `USE_FOR_SCIENCE` picks the duplicate with the best score (seeing, sky noise and
  filter correction) among the `SCIENCE_READY` ones. If none is science ready, it
  picks the best score of all. `DUP_NOTES` says when a better score was passed
  over. Tags in `MANUAL_BEST_TAG` in `inspect_cs_images.py` override this.
- Saturated cores are listed by `TAG` in `hapy/utils/saturated_r_cores.csv`.
  Add new ones there. `CORE_ALT_TAG` in the same file names the observation to
  use for total Halpha flux and sizes. It is blank when there isn't one. Results from new cutouts are also flagged when
  `NSATPIX_CORE_R` is 5 or more. Saturated cores affect total Halpha flux, sizes, Gini and M20. For
  work on the disk only, use `HCLEAN`, which keeps these galaxies.

# Halpha flux columns

`inspect_cs_images.py make-table` writes three versions of `H_R24_FLUX_CGS`,
`H_TOT_FLUX_CGS` and the matching `CSGR_` columns:

| Column | Includes |
|---|---|
| `*_FLUX_CGS_UNCORR` | no corrections |
| `*_FLUX_CGS` | filter transmission, [NII] lost by the filter, and Halpha light in the r band |
| `*_FLUX_CGS_CORR` | all of those, plus stellar Halpha absorption and Milky Way dust |

- All three contain [NII]. Divide the last two by `1 + NII_HA_RATIO` for Halpha alone.
- None is corrected for dust inside the galaxy.
- `HA_ABS_EW` is the stellar absorption in Angstroms. `HA_ABS_SOURCE` is `sdss`
  (measured in the SDSS fiber), `g-r` (estimated from color) or `typical` (2.3).
- `MW_EXTINCTION_FACTOR` comes from `MW_TRANSMISSION_R` in `vf_v2_legacy_dr9.fits`.
- Below an EW of about 5 Angstroms, `_CORR` is mostly the absorption correction.
  `_CORR_ERR` allows 0.5 Angstroms for its uncertainty.
- Magnitudes, sizes, morphology and other Halpha fluxes do not have the last two
  corrections. SFR maps have the Milky Way dust correction but not absorption.

# R magnitudes

The other R magnitudes are in the native filter system of each telescope, which
can differ by up to about 0.1 mag. Use these to compare telescopes:

- `R24_MAG_PS1` and `R_TOT_MAG_PS1` are `R24_MAG` and `R_TOT_MAG_SNR` converted to
  Pan-STARRS r with the color terms in `getzp.py`. They are AB magnitudes and are
  not corrected for dust.
- `R24_ARCSEC` does not change. It is the isophote in the native filter.
- `GR_OBSERVED` is the Legacy g-r used for the color term. If it is NaN, the
  conversion assumes 0.6.
- If the color terms in `getzp.py` change, change `R_MINUS_PS1_R` in
  `hapy/utils/halpha_corrections.py` too.

# Halpha upper limits

These columns use CS-gr inside R24, with the same corrections as `_CORR`.

| Column | Meaning |
|---|---|
| `CSGR_H_R24_STATUS` | `detected` (at least 3 sigma), `limit`, `no_r24` or `no_error` |
| `CSGR_H_R24_FLUX_CGS_CORR_UPLIM3SIG` | the 3-sigma limit; NaN unless the status is `limit` |
| `CSGR_H_R24_FLUX_CGS_CORR_FULLERR` | full error for the R24 flux |
| `CSGR_H_TOT_FLUX_CGS_CORR_FULLERR` | full error for the total flux |
| `CSGR_H30R24_DETECTED` | at least 3 sigma inside 0.3 x R24 |

- The full error combines sky noise, 2.3 Angstroms of continuum subtraction error
  (times `FILTER_CORRECTION`), 0.5 Angstroms of absorption error and the filter
  shift error. `_CORR_ERR` leaves out the continuum and filter errors and is about
  4 times smaller.
- `FILTER_CORRECTION_FRACERR` is the fractional flux error from the filter shift,
  which is uncertain by 4 Angstroms for BOK and 2 for the other telescopes. It is
  about 13% for INT galaxies with `FILTER_CORRECTION` above 1.2. Those galaxies
  still scatter more between duplicates than the full errors predict.
- The sky noise is `CSGR_SKYSTD_PHYS`, scaled up for correlated noise and an
  uneven background.
- A limit is for the total flux inside R24. It does not mean there is no Halpha:
  some of these galaxies have central emission in SDSS. When
  `CSGR_H30R24_DETECTED` is True, central Halpha is detected. False does not rule
  it out, because the flag misses about half of the SDSS cases above 10 Angstroms.
- `no_r24` galaxies have no R24 flux and no limit. Most are large, bright
  galaxies. Use their total flux and its full error.
- `no_error` means that an input such as the Milky Way dust value is missing.

# Saturated pixels

`get_cutouts` keeps the real values of saturated pixels in the R, Ha and CS-ZP
cutouts. A pixel counts as saturated when its weight is 0 and it is more than 5
sigma above the sky. Other zero-weight pixels, such as chip gaps, are still 0.

- `<tag>-saturated.fits` marks the saturated pixels: 1 in r, 2 in Halpha, 3 in
  both. It is only written when there are some. `NSATPIX` in the cutout headers
  gives the number for that filter.
- The flagged pixels may be saturated, nonlinear, next to a bleed, or filled in
  by the pipeline. In each case the r value is expected to be too low.
- r-band fluxes, sizes, Gini, M20 and statmorph include these pixels.
  `R_FLUX_LOWER_LIMIT` is True when the galaxy has a saturated core.
- Halpha fluxes, sizes, Gini, M20, clumps and statmorph leave them out, because
  an r value that is too low leaves false Halpha. `H_FLUX_CORE_EXCLUDED` is True
  when this happens in a saturated core.
- `H_TOT_FLUX_CGS_UPLIM` and `CSGR_H_TOT_FLUX_CGS_UPLIM` add the core back in.
  They are upper limits, and are blank when the core is not saturated,
  when the narrowband image is saturated too, or when adding the core lowers the
  flux. A saturated core has 5 or more flagged pixels within 3 arcsec of the
  center.
- GALFIT leaves these pixels out.
- `<tag>-mask.fits` and the mask-fraction columns do not include them.
- `NSATPIX_CORE_R` and `NSATPIX_CORE_H` count saturated pixels within 3 arcsec
  of the center.
