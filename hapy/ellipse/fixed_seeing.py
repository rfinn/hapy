"""
H-alpha clumps and nuclear light fractions at a fixed seeing and fixed limits.

The HCL_ measurements use each image at its own seeing, with a limit set by its own
noise. That keeps the full detail of each image, but the results differ between
repeat observations. The measurements here are made for comparing galaxies:

1. Smooth r and H-alpha to the same seeing in every image.
2. Use the pixels above a fixed r-band surface brightness as the galaxy footprint.
3. Find H-alpha clumps above a fixed surface brightness.
4. Measure the fraction of the r and H-alpha light in one central aperture.

Column names start with HCL_FS_ (CS-ZP) and CSGR_HCL_FS_ (CS-gr). See docs/clumps.md.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.stats import gaussian_sigma_to_fwhm, sigma_clipped_stats
from photutils.aperture import CircularAperture
from photutils.segmentation import detect_sources
from scipy.ndimage import binary_dilation, find_objects, gaussian_filter

from hapy.ellipse.clumps import ClumpDetectionConfig, analyze_halpha_clumps

FLAG_NO_FOOTPRINT = 1
FLAG_POOR_SEEING = 2
FLAG_NO_SEEING = 4
FLAG_FAILED = 8


@dataclass
class FixedSeeingConfig:
    """Surface brightnesses are in erg/s/cm2/arcsec2, and seeing in arcsec."""

    # About 90% of the science-ready galaxies have H-alpha seeing this good or better.
    fwhm: float = 2.25
    # An image is always smoothed by at least this much. Otherwise an image that
    # already has the fixed seeing would keep its full pixel-to-pixel noise.
    min_kernel_fwhm: float = 1.0

    footprint_sb: float = 1.2e-15
    clump_sb: float = 1.5e-16

    # Sets the radius of both the nuclear clumps and the central aperture.
    nuclear_radius_fwhm: float = 1.5
    # The aperture fractions are NaN if less of the aperture than this is usable.
    min_aperture_coverage: float = 0.9


COUNTS = {"NCLUMP": "n_clumps", "NNUCLEAR": "n_nuclear"}
FLUXES = {
    "FLUX_FOOTPRINT": "total_halpha_flux_footprint",
    "FLUX_SUM": "total_clump_flux",
    "FLUX_FRAC": "clump_flux_fraction",
    "BRIGHT_FLUX": "brightest_clump_flux",
    "BRIGHT_FRAC": "brightest_clump_fraction",
    "TOP2_FRAC": "top2_clump_fraction",
    "TOP3_FRAC": "top3_clump_fraction",
    "NUCLEAR_FLUX_FRAC": "nuclear_flux_frac",
    "AREA_FRAC": "clump_area_fraction",
}
RADII = {
    "RMIN_ARCSEC": "rmin_pix",
    "RMED_ARCSEC": "rmed_pix",
    "RMEAN_ARCSEC": "rmean_pix",
    "RMAX_ARCSEC": "rmax_pix",
    "RFLUXWT_ARCSEC": "rfluxwt_pix",
    "RBRIGHT_ARCSEC": "rbright_pix",
}
APERTURE = ("APER_RADIUS_ARCSEC", "APER_FRAC_R", "APER_FRAC_H")
AREAS = {"AREA_ARCSEC2": "clump_area_pix", "FOOTPRINT_AREA_ARCSEC2": "footprint_area_pix"}


def empty_columns():
    """Every output column, without its prefix, with its default value."""
    row = {"OK": False, "FLAG": 0, "FWHM_ARCSEC": np.nan, "LIMIT_SB": np.nan}
    row.update({name: -1 for name in COUNTS})
    row.update({name: np.nan for name in [*FLUXES, *AREAS, *RADII]})
    row.update({name: np.nan for name in APERTURE})
    row.update({"LIMIT_SNR": np.nan, "SEGMAP": ""})
    return row


def smooth(image, fwhm_pix, mask):
    """Gaussian smoothing that leaves masked pixels out. Masked pixels return 0."""
    sigma = fwhm_pix / gaussian_sigma_to_fwhm
    good = ~mask & np.isfinite(image)
    weight = gaussian_filter(good.astype(float), sigma)
    total = gaussian_filter(np.where(good, image, 0.0), sigma)
    return np.where(good, total / np.maximum(weight, 1e-3), 0.0)


def match_seeing(image, fwhm, mask, pixel_scale, config):
    """Smooth an image with seeing fwhm to the fixed seeing."""
    kernel = config.min_kernel_fwhm
    if np.isfinite(fwhm) and fwhm < config.fwhm:
        kernel = max(kernel, np.sqrt(config.fwhm**2 - fwhm**2))
    return smooth(image, kernel / pixel_scale, mask)


def find_footprint(r_matched, limit, mask, center, pixel_scale, max_offset=3.0):
    """Pixels above the limit that connect to the galaxy center, or None."""
    segm = detect_sources(r_matched, limit, 10, mask=mask)
    if segm is None:
        return None
    # The central pixel can be masked, so use the nearest segment.
    y, x = np.nonzero(segm.data)
    offset = np.hypot(x - center[0], y - center[1])
    nearest = offset.argmin()
    if offset[nearest] * pixel_scale > max_offset:
        return None
    return segm.data == segm.data[y[nearest], x[nearest]]


def aperture_fraction(image, usable, center, radius, min_coverage):
    """
    Fraction of the light in the usable pixels that is inside a central aperture.

    Parameters
    ----------
    image : 2D array
    usable : 2D bool array
        The galaxy footprint without bad pixels. Its total light is the denominator.
    center, radius : tuple, float
        Aperture center (x, y) and radius in pixels.
    min_coverage : float
        Return NaN if a smaller fraction of the aperture is usable.
    """
    weights = CircularAperture(center, radius).to_mask(method="exact").to_image(image.shape)
    total = image[usable].sum()
    if weights is None or total <= 0:
        return np.nan
    if weights[usable].sum() < min_coverage * np.pi * radius**2:
        return np.nan
    return float((image * weights)[usable].sum() / total)


def measure_fixed_seeing_clumps(
    r_image,
    r_scale,
    r_fwhm,
    h_image,
    h_scale,
    h_fwhm,
    center,
    pixel_scale,
    mask=None,
    satmask=None,
    config=None,
    output_dir=None,
    basename="hapy",
):
    """
    Measure the clumps and aperture fractions of one galaxy at the fixed seeing.

    Parameters
    ----------
    r_image, h_image : 2D array
        Sky-subtracted r and continuum-subtracted H-alpha images.
    r_scale, h_scale : float
        erg/s/cm2 per image unit. h_scale should include the filter correction, if
        the image does not.
    r_fwhm, h_fwhm : float
        Seeing in arcsec. NaN if it is not known.
    center : tuple
        Galaxy center (x, y) in pixels.
    mask : 2D bool array
        True for pixels to leave out.
    satmask : 2D bool array
        True for saturated pixels, which are left out of H-alpha only.
    output_dir : path or None
        If given, save the clump labels and a diagnostic plot there.

    Returns
    -------
    dict
        The columns listed in empty_columns(). Fluxes are in image units.
    """
    config = config or FixedSeeingConfig()
    row = empty_columns()
    row["FWHM_ARCSEC"] = config.fwhm
    row["LIMIT_SB"] = config.clump_sb
    if not np.isfinite(h_fwhm):
        row["FLAG"] = FLAG_NO_SEEING
    elif h_fwhm > config.fwhm:
        row["FLAG"] = FLAG_POOR_SEEING

    r_image = np.asarray(r_image, dtype=float)
    h_image = np.asarray(h_image, dtype=float)
    r_bad = ~np.isfinite(r_image)
    if mask is not None:
        r_bad |= np.asarray(mask, dtype=bool)
    h_bad = r_bad | ~np.isfinite(h_image)
    if satmask is not None:
        h_bad |= np.asarray(satmask, dtype=bool)

    r_matched = match_seeing(r_image, r_fwhm, r_bad, pixel_scale, config)
    footprint = find_footprint(
        r_matched, config.footprint_sb * pixel_scale**2 / r_scale, r_bad, center, pixel_scale
    )
    if footprint is None or not np.any(footprint & ~h_bad):
        row["FLAG"] |= FLAG_NO_FOOTPRINT
        return row

    h_matched = match_seeing(h_image, h_fwhm, h_bad, pixel_scale, config)
    limit = config.clump_sb * pixel_scale**2 / h_scale
    nuclear_radius = config.nuclear_radius_fwhm * config.fwhm
    seeing_disk = np.pi / 4 * (config.fwhm / pixel_scale) ** 2
    result = analyze_halpha_clumps(
        h_matched,
        footprint.astype(int),
        1,
        mask=h_bad,
        xcenter=center[0],
        ycenter=center[1],
        nuclear_radius_pix=nuclear_radius / pixel_scale,
        config=ClumpDetectionConfig(
            threshold=limit, npixels=max(5, int(seeing_disk)), find_peaks=False
        ),
    )
    summary = result.summary
    if summary.n_clumps == 0:
        summary.total_clump_flux = summary.clump_area_fraction = 0.0
        if summary.total_halpha_flux_footprint > 0:
            summary.clump_flux_fraction = 0.0

    row["OK"] = True
    row.update({name: int(getattr(summary, attr)) for name, attr in COUNTS.items()})
    row.update({name: float(getattr(summary, attr)) for name, attr in FLUXES.items()})
    for name, attr in RADII.items():
        row[name] = float(getattr(summary, attr)) * pixel_scale
    for name, attr in AREAS.items():
        row[name] = float(getattr(summary, attr)) * pixel_scale**2

    # The same pixels in both bands, so the two fractions can be compared.
    usable = footprint & ~h_bad
    row["APER_RADIUS_ARCSEC"] = nuclear_radius
    for name, image in (("APER_FRAC_R", r_matched), ("APER_FRAC_H", h_matched)):
        row[name] = aperture_fraction(
            image, usable, center, nuclear_radius / pixel_scale, config.min_aperture_coverage
        )

    near_galaxy = binary_dilation(footprint, iterations=int(5 / pixel_scale))
    sky = h_matched[~near_galaxy & ~h_bad]
    if sky.size > 100:
        noise = sigma_clipped_stats(sky, sigma=3)[2]
        row["LIMIT_SNR"] = float(limit / noise) if noise > 0 else np.nan

    if output_dir is not None:
        labels = np.zeros(h_image.shape, int) if result.segm is None else result.segm.data
        row["SEGMAP"] = save_labels(labels, footprint, config, output_dir, basename)
        save_diagnostic(h_matched / limit, labels, footprint, center, output_dir, basename)
    return row


def save_labels(labels, footprint, config, output_dir, basename):
    """Save the clump labels and the footprint in one FITS file."""
    header = fits.Header()
    header["FSFWHM"] = (config.fwhm, "fixed seeing [arcsec]")
    header["CLUMPSB"] = (config.clump_sb, "Halpha limit [erg/s/cm2/arcsec2]")
    header["FOOTSB"] = (config.footprint_sb, "r footprint limit [erg/s/cm2/arcsec2]")
    path = Path(output_dir) / f"{basename}-fixed-seeing-clumps-segm.fits"
    fits.HDUList(
        [
            fits.PrimaryHDU(labels.astype("i4"), header=header),
            fits.ImageHDU(footprint.astype("i2"), name="FOOTPRINT"),
        ]
    ).writeto(path, overwrite=True)
    return str(path)


def save_diagnostic(image, labels, footprint, center, output_dir, basename):
    """Show H-alpha in units of the clump limit, without and with the clump outlines."""
    from matplotlib.figure import Figure

    y, x = np.nonzero(footprint)
    half = 1.15 * max(np.abs(x - center[0]).max(), np.abs(y - center[1]).max()) + 5
    fig = Figure(figsize=(9, 4.8), layout="constrained")
    axes = fig.subplots(1, 2)
    for ax in axes:
        ax.imshow(image, origin="lower", cmap="gray_r", vmin=-1, vmax=5)
        ax.contour(footprint, levels=[0.5], colors="tab:blue", linewidths=0.8)
        ax.set_xlim(center[0] - half, center[0] + half)
        ax.set_ylim(center[1] - half, center[1] + half)
        ax.set_xlabel("x [pix]")
    axes[0].set_title("Footprint", fontsize=10)
    axes[1].set_title(f"{labels.max()} clumps", fontsize=10)
    # Draw each clump in its own cutout, which is much faster for large images.
    pad = np.pad(labels, 1)
    for label, box in enumerate(find_objects(pad), start=1):
        if box is None:
            continue
        rows, cols = (slice(s.start - 1, s.stop + 1) for s in box)
        axes[1].contour(
            np.arange(cols.start, cols.stop) - 1,
            np.arange(rows.start, rows.stop) - 1,
            pad[rows, cols] == label,
            levels=[0.5], colors="tab:orange", linewidths=0.8,
        )
    fig.suptitle(basename, fontsize=10)
    fig.savefig(Path(output_dir) / f"{basename}-fixed-seeing-clumps.png", dpi=100)
