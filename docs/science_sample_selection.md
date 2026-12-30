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
| `HCLEAN` | `CLEAN` and the filter correction is 1.2 or less |
| `CLEAN` | `CATALOG_USE` is not `CAUTION`, `TBD` or `EXCLUDE`, photometry and mask are OK, no more than 30% of the galaxy is masked or missing, and there is no bright-star flag |
| `FILTER_WARNING` | the filter correction is above 1.2 |
| `BLANK_BOK_R_CORE` | the r-band core is saturated |
| `QC_SCIENCE_READY` | the r-band and Halpha measurements are both well determined. This was called `SCIENCE_READY` before December 2026. It ignores `CATALOG_USE` and leaves out galaxies with weak Halpha |

- The flags describe each observation. For one row per galaxy in the merged
  catalog, also require `USE_FOR_SCIENCE`.
- Saturated cores are listed by `TAG` in `hapy/utils/saturated_r_cores.csv`.
  Add new ones there. They affect total Halpha flux, sizes, Gini and M20. For
  work on the disk only, use `HCLEAN`, which keeps these galaxies.
