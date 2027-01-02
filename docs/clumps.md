# HAPY Hα Clump Analysis

HAPY includes an optional Hα clump-analysis module designed to quantify the internal structure of star formation within the stellar extent of each galaxy.

The clump analysis is implemented in:

```text
hapy/ellipse/clumps.py
```

and is run from `run_analysis.py` with:

```bash
run_analysis --cutout-dir <cutout_dir> --clumps
```

## Overview

The goal of the clump analysis is to identify and measure discrete Hα star-forming regions inside the R-band footprint of the central galaxy.

The current workflow is:

1. Use the existing R-band footprint/segmentation from `EllipsePhotometry`.
2. Restrict the continuum-subtracted Hα image to that R-band footprint.
3. Estimate a local Hα background and detection threshold using `hapy.imagetools.imutils.calculate_background_photutils`.
4. Run `photutils.segmentation.detect_sources` on the restricted Hα image.
5. Optionally run `photutils.segmentation.deblend_sources` to separate connected emission into individual clumps.
6. Measure the clumps with `photutils.segmentation.SourceCatalog`.
7. Save the clump catalog, segmentation map, local peak catalog, and diagnostic plot.
8. Store summary quantities in the main HAPY results table.

The primary clump definition is segmentation-based. Local peaks are also measured as a secondary diagnostic, but they are not treated as clumps unless they are part of the segmented clump catalog.

## Default input image

The first implementation runs on the standard CS-ZP continuum-subtracted Hα image.

In the output table, this is recorded as:

```text
HCL_INPUT_IMAGE = "CS-ZP"
```

Future runs on the CS-gr Hα image should use a different prefix, for example:

```text
CSGR_HCL
```

so that CS-ZP and CS-gr clump measurements can coexist in the same results table.

## Default parameters

The current recommended default configuration is:

```python
ClumpDetectionConfig(
    nsigma=3.0,
    npixels=5,
    deblend=True,
    nlevels=64,
    contrast=0.001,
    mode="linear",
    find_peaks=True,
)
```

The detection threshold is:

```text
threshold = background_median + nsigma * background_rms
```

where the background quantities are estimated using `calculate_background_photutils`.

## Saved output products

For a cutout tag `<tag>`, clump analysis saves the following products in the main cutout directory:

```text
<tag>-halpha-clumps.ecsv
<tag>-halpha-clumps-segm.fits
<tag>-halpha-clump-peaks.ecsv
<tag>-halpha-clumps-diagnostic.png
```

Optional point-source-like detections may also be saved if that mode is enabled:

```text
<tag>-halpha-clump-pointsrc.ecsv
```

## Main results-table columns

The examples below use the default prefix `HCL_`. If the clump analysis is run on CS-gr images, the same columns can be written with a different prefix such as `CSGR_HCL_`.

All clump offset and area summary quantities in the main HAPY results table are stored in angular units. The pixel-to-arcsec conversion uses the existing image pixel-scale column already stored in the main results table.

### Status and provenance

| Column            | Meaning                                         |
| ----------------- | ----------------------------------------------- |
| `HCL_OK`          | `True` if clump analysis completed successfully |
| `HCL_STATUS`      | "not_run", "ok", or "failed"                 |
| `HCL_INPUT_IMAGE` | Input Hα image used, e.g. `CS-ZP` or `CS-gr`    |

### Detection counts

| Column                | Meaning                                                                                   |
| --------------------- | ----------------------------------------------------------------------------------------- |
| `HCL_NCLUMP`          | Number of Hα clumps from `detect_sources` plus `deblend_sources`                          |
| `HCL_NCLUMP_GOOD`     | Number of clumps passing optional `min_flux` and `min_area` cuts                          |
| `HCL_NPEAK`           | Number of local Hα peaks found by `find_peaks`                                            |
| `HCL_NPEAK_IN_CLUMPS` | Number of local peaks that fall inside segmented clump regions                            |
| `HCL_NPOINTSRC`       | Number of optional point-source-like detections; usually zero unless this mode is enabled |

### Threshold and background

| Column           | Meaning                                                  |
| ---------------- | -------------------------------------------------------- |
| `HCL_THRESHOLD`  | Final Hα clump detection threshold                       |
| `HCL_BKG_MEAN`   | Background mean from `calculate_background_photutils`    |
| `HCL_BKG_MEDIAN` | Background median from `calculate_background_photutils`  |
| `HCL_BKG_RMS`    | Background RMS/std from `calculate_background_photutils` |

### Flux and area summaries

| Column                   | Meaning                                                       |
| ------------------------ | ------------------------------------------------------------- |
| `HCL_FLUX_FOOTPRINT`     | Total Hα flux inside the central R-band footprint             |
| `HCL_FLUX_SUM`           | Sum of fluxes in detected good Hα clumps                      |
| `HCL_FLUX_FRAC`          | `HCL_FLUX_SUM / HCL_FLUX_FOOTPRINT`                           |
| `HCL_BRIGHT_FLUX`        | Flux of the brightest Hα clump                                |
| `HCL_BRIGHT_FRAC`        | Brightest clump flux divided by total clump flux              |
| `HCL_TOP2_FRAC`          | Sum of the two brightest clumps divided by total clump flux   |
| `HCL_TOP3_FRAC`          | Sum of the three brightest clumps divided by total clump flux |
| `HCL_AREA_ARCSEC2`           | Number of pixels  (arcsec2) assigned to detected good clumps             |
| `HCL_FOOTPRINT_AREA_ARECSEC2` | Number of valid pixels (arcsec2) in the central R-band footprint        |
| `HCL_AREA_FRAC`          | `HCL_AREA_PIX / HCL_FOOTPRINT_AREA_PIX`                       |

### Peak and optional point-source summaries

| Column                  | Meaning                                                                                                      |
| ----------------------- | ------------------------------------------------------------------------------------------------------------ |
| `HCL_PEAK_MAX`          | Maximum local peak value from `find_peaks`                                                                   |
| `HCL_PEAK_SUM`          | Sum of local peak values from `find_peaks`                                                                   |
| `HCL_POINTSRC_FLUX_SUM` | Sum of flux proxy from optional point-source finder; blank or NaN when point-source detection is not enabled |

### Clump centroid summaries

| Column            | Meaning                                      |
| ----------------- | -------------------------------------------- |
| `HCL_XCEN_FLUXWT` | Flux-weighted mean x centroid of good clumps |
| `HCL_YCEN_FLUXWT` | Flux-weighted mean y centroid of good clumps |
| `HCL_XCEN_BRIGHT` | x centroid of the brightest clump            |
| `HCL_YCEN_BRIGHT` | y centroid of the brightest clump            |

### Nuclear Clumps
A nuclear clump is defined as a good Hα clump whose centroid lies within 1.5 times the measured Hα FWHM of the adopted galaxy center. The factor is recorded in `HCL_PARAM_NUCLEAR_RADIUS_FWHM`.

`HCL_NUCLEAR_FLUX_FRAC` is set to 0.0 when good clumps are detected but none lie within the adopted nuclear radius. It is set to NaN only when the fraction is undefined, for example when there are no good positive-flux clumps or the nuclear radius cannot be computed.

| Column | Meaning |
|---|---|
| `HCL_HAS_NUCLEAR` | True if at least one good clump lies within the adopted nuclear radius.|
| `HCL_NNUCLEAR` | Number of good clumps within the adopted nuclear radius. |
| `HCL_NUCLEAR_FLUX_FRAC` | Fraction of total good-clump flux contained in nuclear clumps |
| `HCL_NUCLEAR_RADIUS_ARCSEC` | Nuclear radius used for the classification, equal to the measured Hα seeing FWHM |
| `HCL_PARAM_NUCLEAR_RADIUS_FWHM` | multiple of FWHM to use when defining the nuclear region. |

This definition is intentionally tied to the image resolution rather than a fixed fraction of galaxy size, so the nuclear flag identifies clumps that are unresolved or marginally resolved from the adopted center.
### Clump centroid offsets from the galaxy center

These quantities use the clump centroids relative to the adopted galaxy center.

| Column              | Meaning                                                |
| ------------------- | ------------------------------------------------------ |
| `HCL_RMIN_ARCSEC`      | Minimum clump-centroid offset from the galaxy center   |
| `HCL_RMAX_ARCSEC`      | Maximum clump-centroid offset from the galaxy center   |
| `HCL_RMED_ARCSEC`      | Median clump-centroid offset                           |
| `HCL_RMEAN_ARCSEC`     | Mean clump-centroid offset                             |
| `HCL_RFLUXWT_ARCSEC`   | Flux-weighted mean clump-centroid offset               |
| `HCL_RBRIGHT_ARCSEC`   | Offset of the brightest clump from the galaxy center   |
| `HCL_DX_BRIGHT_ARCSEC` | x offset of the brightest clump from the galaxy center |
| `HCL_DY_BRIGHT_ARCSEC` | y offset of the brightest clump from the galaxy center |

### Saved product paths

| Column         | Meaning                                        |
| -------------- | ---------------------------------------------- |
| `HCL_CATALOG`  | Path to saved clump catalog ECSV               |
| `HCL_SEGMAP`   | Path to saved Hα clump segmentation FITS image |
| `HCL_PEAKS`    | Path to saved local peak table ECSV            |
| `HCL_POINTSRC` | Path to optional point-source table ECSV       |
| `HCL_DIAG`     | Path to clump diagnostic plot                  |

### Important configuration parameters

| Column                    | Meaning                                                 |
| ------------------------- | ------------------------------------------------------- |
| `HCL_PARAM_NSIGMA`        | Detection threshold in units of local background RMS    |
| `HCL_PARAM_NARCSECELS`       | Minimum connected pixels required for a clump detection |
| `HCL_PARAM_DEBLEND`       | Whether deblending was enabled                          |
| `HCL_PARAM_NLEVELS`       | Number of deblending levels                             |
| `HCL_PARAM_CONTRAST`      | Deblend contrast                                        |
| `HCL_PARAM_MODE`          | Deblend mode, e.g. `linear`, `exponential`, or `sinh`   |
| `HCL_PARAM_FIND_PEAKS`    | Whether local peak finding was enabled                  |
| `HCL_PARAM_PEAK_BOX_SIZE` | Box size used for `find_peaks`                          |
| `HCL_PARAM_PEAK_MIN_SEP`  | Minimum peak separation if used; `-1` means not set     |

## Clumps at a fixed seeing or a fixed physical size

The columns above use each image at its own seeing, with a limit set by its own noise. They keep the full detail of each image, but the limit differs between images, so the clump numbers and fractions can differ a lot between repeat observations.

`--clumps` therefore also measures clumps in a way that is the same for every image. These are in `hapy/ellipse/fixed_seeing.py`. Use them to compare galaxies, or Hα with r, and the native-seeing columns to study one galaxy in detail.

There are three versions. They differ only in the seeing that the images are smoothed to:

| Label | Seeing | Galaxies in the sample of 432 with Hα seeing this good |
| --- | --- | --- |
| `FS` | 2.25 arcsec in every galaxy | 91% |
| `300PC` | 0.3 kpc at the distance of the galaxy | 77% |
| `400PC` | 0.4 kpc at the distance of the galaxy | 93% |

Use `300PC` or `400PC` to compare galaxies at different distances. **`FS` is fixed in arcsec, not in kpc.** Its seeing of 2.25 arcsec is about 180 pc at 16.5 Mpc and 360 pc at twice that distance, so more distant galaxies have fewer, more blended clumps, and its central aperture covers more of the galaxy.

The column names combine an image and a label. With `FS` as the example:

| Prefix | Clumps in |
| --- | --- |
| `RCL_FS_` | r, with the smooth light subtracted |
| `HCL_FS_`, `CSGR_HCL_FS_` | Hα from CS-ZP and CS-gr |
| `HCL_FS_SUB_`, `CSGR_HCL_FS_SUB_` | the same Hα images with the smooth light subtracted, as in r |

For 0.4 kpc these are `RCL_400PC_`, `HCL_400PC_`, `HCL_400PC_SUB_` and so on. Every step below is the same for all three.

**These columns are in a separate table**, because FITS tables hold at most 999 columns. `merge_results` writes them to `merged_results_X_clumps.fits`, next to `merged_results_X.fits` and with the same rows in the same order. `make_vfs_hapy_rowmatched.py` writes `vf_v2_hapy_clumps_vX.fits`, with the same rows as `vf_v2_hapy_vX.fits`. To join them to a selection of rows, match on `TAG`. The native-seeing clump columns (`HCL_`, `CSGR_HCL_`) stay in the main table.

1. Both images are smoothed to the chosen seeing. Every image is smoothed by at least 0.44 times that seeing, to lower the noise, so the result can be up to 10% broader than the target. `--clump-fixed-fwhm` sets the seeing for `FS`, where 0 skips it. `--clump-fixed-kpc` sets the physical sizes, and no value skips them. The distances come from `vf_v2_environment_vbest.fits`, in the folder given by `--tabledir`, and the one used is in `CLUMP_DISTANCE_MPC`.
2. The footprint is the r-band light above 1.2e-15 erg/s/cm²/arcsec² that connects to the galaxy center.
3. For the r and `SUB_` clumps, the smooth light is subtracted. It is the image smoothed by a further 3 times the chosen seeing (6.75 arcsec for `FS`). Without this, the whole galaxy is one r clump. `--clump-keep-smooth-light` turns the subtraction off.
4. Clumps cover at least one seeing disk and are above a fixed surface brightness, in erg/s/cm²/arcsec²: 8e-16 in r, 1.5e-16 in Hα, and 1e-16 in Hα with the smooth light subtracted.

The CS-ZP limits include `FILTER_CORRECTION`. CS-gr images already include it. The later corrections made in the results table, such as the one for [NII], are not in the limits.

These columns have the same meaning as the `HCL_` columns with the same name:

`NCLUMP`, `NNUCLEAR`, `FLUX_SUM`, `FLUX_FRAC`, `BRIGHT_FLUX`, `BRIGHT_FRAC`, `TOP2_FRAC`, `TOP3_FRAC`, `NUCLEAR_FLUX_FRAC`, `AREA_ARCSEC2`, `AREA_FRAC`, `RMIN_ARCSEC`, `RMED_ARCSEC`, `RMEAN_ARCSEC`, `RMAX_ARCSEC`, `RFLUXWT_ARCSEC`, `RBRIGHT_ARCSEC`

- `FLUX_FRAC` is always divided by all the light in the footprint, before any subtraction. A smooth galaxy therefore has a low r value, with only its nucleus counted.
- To compare how clumpy r and Hα are, use `RCL_FS_` with `HCL_FS_SUB_`. Both have the smooth light subtracted.
- A galaxy with no clumps has `FLUX_SUM`, `FLUX_FRAC` and `AREA_FRAC` equal to 0.
- The nuclear radius is 1.5 times the chosen seeing: 3.375 arcsec for `FS`, 0.45 kpc for `300PC` and 0.6 kpc for `400PC`. The nucleus of most galaxies is an r clump, so subtract `NNUCLEAR` from `NCLUMP` to count the others.

Each set of clumps also has:

| Column | Meaning |
| --- | --- |
| `LIMIT_SB` | Clump limit in erg/s/cm²/arcsec² |
| `LIMIT_SNR` | Clump limit divided by the noise of the image the clumps are found in. Below about 3, some clumps can be noise |

Each image (`RCL_FS_`, `HCL_FS_`, `CSGR_HCL_FS_`) also has:

| Column | Meaning |
| --- | --- |
| `OK` | `True` if the measurement was made |
| `FLAG` | Sum of: 1 = no footprint at the galaxy center, 2 = the seeing of this image is worse than the chosen seeing, 4 = its seeing is not known, 8 = the measurement failed, 16 = nearly edge-on (r only), 32 = `LIMIT_SNR` is below 3, 64 = `SUB_LIMIT_SNR` is below 3 (Hα only) |
| `FWHM_ARCSEC` | The chosen seeing in arcsec. It is the same for every galaxy in `FS` only |
| `FLUX_FOOTPRINT` | All the light in the footprint, in image units |
| `FOOTPRINT_AREA_ARCSEC2` | Area of the footprint |
| `SEGMAP` | Path to a FITS file with the footprint and the clump labels |
| `RCL_FS_SMOOTH_SUBTRACTED` | `True` if the smooth light was subtracted in r |
| `HCL_FS_APER_RADIUS_ARCSEC` | Radius of the central aperture, equal to the nuclear radius |
| `HCL_FS_APER_FRAC_R` | r light in the central aperture divided by the r light in the footprint |
| `HCL_FS_APER_FRAC_H` | The same for Hα |

With a flag of 2, the clumps are measured at the same limit, but neighbouring clumps are more blended. With 32 or 64, the image is so noisy that many clumps can be noise. The noise is measured outside the galaxy, so it can be too high for a galaxy that fills its cutout.

A flag of 16 means that the galaxy has an axis ratio (`ELLIP_BA`) below 0.35. Subtracting the smooth light leaves a thin disk behind, so the disk itself is counted as one or more r clumps. The same can happen in the `SUB_` Hα columns when Hα fills the disk. Spiral arms also count as r clumps in galaxies that are not edge-on.

`HCL_FS_APER_FRAC_R` and `HCL_FS_APER_FRAC_H` compare how much of the light is in the center in the two bands. They use the same pixels in both bands and do not depend on finding clumps. They are NaN if more than 10% of the aperture is masked or saturated. The Hα value means little when Hα is not detected. It is negative when the continuum subtraction removes slightly too much light from a bright center with little Hα, as in NGC 5337. This is not flagged. Treat those values as no measurable Hα in the center. `NUCLEAR_FLUX_FRAC` is different: it is the share of the *clump* flux that is in nuclear clumps.

The saved files are `<tag>-fixed-seeing-clumps-segm.fits` and `<tag>-fixed-seeing-clumps.png` for CS-ZP, with `<tag>-csgr` for CS-gr and `<tag>-r` for r. For the physical sizes, `<tag>` is followed by `-300pc` or `-400pc`.

## Interpretation notes

`HCL_NCLUMP` is the primary clump count. It measures robust segmented Hα clumps inside the R-band footprint.

`HCL_NPEAK` is a secondary diagnostic. It measures local maxima and can be sensitive to noise, especially in low surface-brightness regions.

A useful distinction is:

```text
HCL_NCLUMP = number of segmented Hα clumps
HCL_NPEAK = number of local Hα peaks
HCL_NPEAK_IN_CLUMPS = number of peaks inside segmented clumps
```

For example, a galaxy with one large Hα complex but many local maxima may have:

```text
HCL_NCLUMP = 1
HCL_NPEAK_IN_CLUMPS > 1
```

This indicates a multi-peaked star-forming complex rather than several fully separated clumps.

`HCL_BRIGHT_FRAC` and `HCL_TOP2_FRAC` are useful for distinguishing galaxies dominated by one central Hα region from galaxies dominated by two or more major clumps.

`HCL_RBRIGHT_ARCSEC`, `HCL_RFLUXWT_ARCSEC`, and `HCL_RMAX_ARCSEC` summarize how centrally concentrated or off-center the detected clumps are relative to the adopted galaxy center.

## Known caveats

The clump catalog is sensitive to detection threshold, minimum connected-pixel area, and deblending mode.

Faint visual features may not be segmented as clumps if they do not have enough connected pixels above the detection threshold.

The peak catalog can identify local maxima that are not robust enough to satisfy the segmentation-based clump definition.

For the first science runs, the clump analysis should be treated as a quantitative morphology diagnostic rather than a complete HII-region catalog.
