"""
Clumps and nuclear light fractions at a fixed seeing and fixed limits.

The HCL_ measurements use each image at its own seeing, with a limit set by its own
noise. That keeps the full detail of each image, but the results differ between
repeat observations. The measurements here are made for comparing galaxies:

1. Smooth r and H-alpha to the same seeing in every image.
2. Use the pixels above a fixed r-band surface brightness as the galaxy footprint.
3. Find clumps above a fixed surface brightness. In r, the smooth light of the galaxy
   is subtracted first, because otherwise the whole galaxy is one clump. H-alpha
   clumps are measured with and without this subtraction.
4. Measure the fraction of the r and H-alpha light in one central aperture.

run_analysis does this at one seeing in arcsec (columns RCL_FS_, HCL_FS_ and
CSGR_HCL_FS_) and at fixed physical sizes, where the seeing in arcsec depends on the
distance (such as RCL_300PC_, HCL_300PC_ and CSGR_HCL_300PC_). The central aperture,
the smallest clump and the smooth light scale with the seeing. See docs/clumps.md.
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
FLAG_EDGE_ON = 16
FLAG_NOISY = 32
FLAG_NOISY_SUBTRACTED = 64


@dataclass
class FixedSeeingConfig:
    """Surface brightnesses are in erg/s/cm2/arcsec2, and seeing in arcsec."""

    # About 90% of the science-ready galaxies have H-alpha seeing this good or better.
    fwhm: float = 2.25
    # An image is always smoothed by at least this fraction of fwhm. Otherwise an image
    # that already has the fixed seeing would keep its full pixel-to-pixel noise.
    min_kernel_factor: float = 1 / 2.25

    footprint_sb: float = 1.2e-15
    clump_sb: float = 1.5e-16

    # Subtract the smooth light to find r clumps, and for the SUB_ columns. The
    # smooth light is the image smoothed by smooth_light_factor times the fixed seeing.
    subtract_smooth_light: bool = True
    smooth_light_factor: float = 3.0
    r_clump_sb: float = 8e-16
    subtracted_clump_sb: float = 1e-16

    # Flag r clumps in galaxies with a smaller axis ratio. Subtracting the smooth
    # light leaves a thin disk behind, which then counts as one or more clumps.
    edge_on_axis_ratio: float = 0.35

    # Flag images whose clump limit is fewer than this many times their noise.
    min_limit_snr: float = 3.0

    # Sets the radius of both the nuclear clumps and the central aperture.
    nuclear_radius_fwhm: float = 1.5
    # The aperture fractions are NaN if less of the aperture than this is usable.
    min_aperture_coverage: float = 0.9


def fwhm_for_physical_size(size_kpc, distance_mpc):
    """Seeing in arcsec that covers size_kpc at distance_mpc."""
    return size_kpc / (distance_mpc * 1000) * 206265


COUNTS = {"NCLUMP": "n_clumps", "NNUCLEAR": "n_nuclear"}
FLUXES = {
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


def empty_clumps():
    """The columns measured for each set of clumps, with their default values."""
    row = {"LIMIT_SB": np.nan, "LIMIT_SNR": np.nan}
    row.update({name: -1 for name in COUNTS})
    row.update({name: np.nan for name in [*FLUXES, "AREA_ARCSEC2", *RADII]})
    return row


def empty_columns(band="H"):
    """Every output column for the r ("R") or an H-alpha ("H") image, without its prefix."""
    row = {
        "OK": False,
        "FLAG": 0,
        "FWHM_ARCSEC": np.nan,
        "FLUX_FOOTPRINT": np.nan,
        "FOOTPRINT_AREA_ARCSEC2": np.nan,
        **empty_clumps(),
        "SEGMAP": "",
    }
    if band == "H":
        row.update({"APER_RADIUS_ARCSEC": np.nan, "APER_FRAC_R": np.nan, "APER_FRAC_H": np.nan})
        row.update({"SUB_" + name: value for name, value in empty_clumps().items()})
    else:
        row["SMOOTH_SUBTRACTED"] = False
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
    kernel = config.min_kernel_factor * config.fwhm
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


def subtract_smooth_light(image, mask, pixel_scale, config):
    """Remove structure larger than the smooth-light kernel, such as the disk and bulge."""
    kernel = config.smooth_light_factor * config.fwhm / pixel_scale
    return np.where(mask, 0.0, image - smooth(image, kernel, mask))


def measure_clumps(detect, light, footprint, mask, surface_brightness, scale, center,
                   pixel_scale, config):
    """
    Find the clumps in one image and return their columns and labels.

    Clump fluxes come from detect. FLUX_FRAC divides them by all the light in the
    footprint of the image light, which still has the smooth light.
    """
    row = empty_clumps()
    row["LIMIT_SB"] = surface_brightness
    limit = surface_brightness * pixel_scale**2 / scale
    seeing_disk = np.pi / 4 * (config.fwhm / pixel_scale) ** 2
    result = analyze_halpha_clumps(
        detect,
        footprint.astype(int),
        1,
        mask=mask,
        xcenter=center[0],
        ycenter=center[1],
        nuclear_radius_pix=config.nuclear_radius_fwhm * config.fwhm / pixel_scale,
        config=ClumpDetectionConfig(
            threshold=limit, npixels=max(5, int(seeing_disk)), find_peaks=False
        ),
    )
    summary = result.summary
    if summary.n_clumps == 0:
        summary.total_clump_flux = summary.clump_area_fraction = 0.0
    total = light[footprint & ~mask].sum()
    summary.clump_flux_fraction = summary.total_clump_flux / total if total > 0 else np.nan

    row.update({name: int(getattr(summary, attr)) for name, attr in COUNTS.items()})
    row.update({name: float(getattr(summary, attr)) for name, attr in FLUXES.items()})
    for name, attr in RADII.items():
        row[name] = float(getattr(summary, attr)) * pixel_scale
    row["AREA_ARCSEC2"] = float(summary.clump_area_pix) * pixel_scale**2

    near_galaxy = binary_dilation(footprint, iterations=int(5 / pixel_scale))
    sky = detect[~near_galaxy & ~mask]
    if sky.size > 100:
        noise = sigma_clipped_stats(sky, sigma=3)[2]
        row["LIMIT_SNR"] = float(limit / noise) if noise > 0 else np.nan

    labels = np.zeros(detect.shape, int) if result.segm is None else result.segm.data
    return row, labels


def start_row(band, fwhm, config):
    """Empty columns with the seeing and its flag filled in."""
    row = empty_columns(band)
    row["FWHM_ARCSEC"] = config.fwhm
    if not np.isfinite(fwhm):
        row["FLAG"] = FLAG_NO_SEEING
    elif fwhm > config.fwhm:
        row["FLAG"] = FLAG_POOR_SEEING
    return row


def prepare_r(r_image, r_scale, r_fwhm, mask, center, pixel_scale, config):
    """Return the smoothed r image, its bad pixels, and the galaxy footprint."""
    r_image = np.asarray(r_image, dtype=float)
    bad = ~np.isfinite(r_image)
    if mask is not None:
        bad |= np.asarray(mask, dtype=bool)
    matched = match_seeing(r_image, r_fwhm, bad, pixel_scale, config)
    limit = config.footprint_sb * pixel_scale**2 / r_scale
    return matched, bad, find_footprint(matched, limit, bad, center, pixel_scale)


def measure_r_clumps(
    r_image,
    r_scale,
    r_fwhm,
    center,
    pixel_scale,
    mask=None,
    axis_ratio=np.nan,
    config=None,
    output_dir=None,
    basename="hapy",
):
    """
    Measure the r-band clumps of one galaxy at the fixed seeing.

    axis_ratio is b/a of the galaxy, used for the edge-on flag. The other parameters
    are the same as in measure_halpha_clumps.
    """
    config = config or FixedSeeingConfig()
    row = start_row("R", r_fwhm, config)
    row["SMOOTH_SUBTRACTED"] = config.subtract_smooth_light
    if np.isfinite(axis_ratio) and axis_ratio < config.edge_on_axis_ratio:
        row["FLAG"] |= FLAG_EDGE_ON

    light, bad, footprint = prepare_r(
        r_image, r_scale, r_fwhm, mask, center, pixel_scale, config
    )
    if footprint is None:
        row["FLAG"] |= FLAG_NO_FOOTPRINT
        return row

    detect = light
    if config.subtract_smooth_light:
        detect = subtract_smooth_light(light, bad, pixel_scale, config)
    clumps, labels = measure_clumps(
        detect, light, footprint, bad, config.r_clump_sb, r_scale, center, pixel_scale, config
    )
    row.update(clumps)
    if clumps["LIMIT_SNR"] < config.min_limit_snr:
        row["FLAG"] |= FLAG_NOISY
    row["OK"] = True
    row["FLUX_FOOTPRINT"] = float(light[footprint].sum())
    row["FOOTPRINT_AREA_ARCSEC2"] = footprint.sum() * pixel_scale**2

    if output_dir is not None:
        limit = config.r_clump_sb * pixel_scale**2 / r_scale
        row["SEGMAP"] = save_outputs(
            {"CLUMPS": (detect / limit, labels, config.r_clump_sb)},
            footprint, center, config, output_dir, basename,
        )
    return row


def measure_halpha_clumps(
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
    Measure the H-alpha clumps and aperture fractions of one galaxy at the fixed seeing.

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
        True for saturated pixels, which are left out of H-alpha.
    output_dir : path or None
        If given, save the clump labels and a diagnostic plot there.

    Returns
    -------
    dict
        The columns listed in empty_columns(). Fluxes are in image units.
    """
    config = config or FixedSeeingConfig()
    row = start_row("H", h_fwhm, config)
    h_image = np.asarray(h_image, dtype=float)
    r_light, r_bad, footprint = prepare_r(
        r_image, r_scale, r_fwhm, mask, center, pixel_scale, config
    )
    bad = r_bad | ~np.isfinite(h_image)
    if satmask is not None:
        bad |= np.asarray(satmask, dtype=bool)
    if footprint is None or not np.any(footprint & ~bad):
        row["FLAG"] |= FLAG_NO_FOOTPRINT
        return row

    light = match_seeing(h_image, h_fwhm, bad, pixel_scale, config)
    jobs = [("", "CLUMPS", light, config.clump_sb, FLAG_NOISY)]
    if config.subtract_smooth_light:
        residual = subtract_smooth_light(light, bad, pixel_scale, config)
        jobs.append(("SUB_", "CLUMPS_SUB", residual, config.subtracted_clump_sb,
                     FLAG_NOISY_SUBTRACTED))
    panels = {}
    for prefix, name, detect, surface_brightness, noisy in jobs:
        clumps, labels = measure_clumps(
            detect, light, footprint, bad, surface_brightness, h_scale, center,
            pixel_scale, config,
        )
        row.update({prefix + key: value for key, value in clumps.items()})
        if clumps["LIMIT_SNR"] < config.min_limit_snr:
            row["FLAG"] |= noisy
        limit = surface_brightness * pixel_scale**2 / h_scale
        panels[name] = (detect / limit, labels, surface_brightness)

    usable = footprint & ~bad
    row["OK"] = True
    row["FLUX_FOOTPRINT"] = float(light[usable].sum())
    row["FOOTPRINT_AREA_ARCSEC2"] = usable.sum() * pixel_scale**2

    # The same pixels in both bands, so the two fractions can be compared.
    radius = config.nuclear_radius_fwhm * config.fwhm
    row["APER_RADIUS_ARCSEC"] = radius
    for name, image in (("APER_FRAC_R", r_light), ("APER_FRAC_H", light)):
        row[name] = aperture_fraction(
            image, usable, center, radius / pixel_scale, config.min_aperture_coverage
        )

    if output_dir is not None:
        row["SEGMAP"] = save_outputs(
            panels, footprint, center, config, output_dir, basename
        )
    return row


def save_outputs(panels, footprint, center, config, output_dir, basename):
    """
    Save the clump labels in a FITS file and a plot of the clumps.

    panels has an (image in units of the clump limit, labels, limit) for each set of
    clumps.
    """
    header = fits.Header()
    header["FSFWHM"] = (config.fwhm, "fixed seeing [arcsec]")
    header["FOOTSB"] = (config.footprint_sb, "r footprint limit [erg/s/cm2/arcsec2]")
    hdus = [fits.PrimaryHDU(header=header)]
    hdus.append(fits.ImageHDU(footprint.astype("i2"), name="FOOTPRINT"))
    for name, (_, labels, surface_brightness) in panels.items():
        hdu = fits.ImageHDU(labels.astype("i4"), name=name)
        hdu.header["CLUMPSB"] = (surface_brightness, "clump limit [erg/s/cm2/arcsec2]")
        hdus.append(hdu)
    path = Path(output_dir) / f"{basename}-fixed-seeing-clumps-segm.fits"
    fits.HDUList(hdus).writeto(path, overwrite=True)
    save_diagnostic(panels, footprint, center, output_dir, basename)
    return str(path)


def save_diagnostic(panels, footprint, center, output_dir, basename):
    """Show each image in units of its clump limit, without and with the clump outlines."""
    from matplotlib.figure import Figure

    y, x = np.nonzero(footprint)
    half = 1.15 * max(np.abs(x - center[0]).max(), np.abs(y - center[1]).max()) + 5
    fig = Figure(figsize=(9, 4.6 * len(panels)), layout="constrained")
    axes = fig.subplots(len(panels), 2, squeeze=False)
    for (left, right), (name, (image, labels, _)) in zip(axes, panels.items()):
        for ax in (left, right):
            ax.imshow(image, origin="lower", cmap="gray_r", vmin=-1, vmax=5)
            ax.contour(footprint, levels=[0.5], colors="tab:blue", linewidths=0.8)
            ax.set_xlim(center[0] - half, center[0] + half)
            ax.set_ylim(center[1] - half, center[1] + half)
        subtracted = " (smooth light subtracted)" if name == "CLUMPS_SUB" else ""
        left.set_title("Footprint" + subtracted, fontsize=10)
        right.set_title(f"{labels.max()} clumps", fontsize=10)
        draw_outlines(right, labels)
    fig.suptitle(basename, fontsize=10)
    fig.savefig(Path(output_dir) / f"{basename}-fixed-seeing-clumps.png", dpi=100)


def draw_outlines(ax, labels):
    """Outline each clump. Using small cutouts is much faster for large images."""
    padded = np.pad(labels, 1)
    for label, box in enumerate(find_objects(padded), start=1):
        if box is None:
            continue
        rows, cols = (slice(s.start - 1, s.stop + 1) for s in box)
        ax.contour(
            np.arange(cols.start, cols.stop) - 1,
            np.arange(rows.start, rows.stop) - 1,
            padded[rows, cols] == label,
            levels=[0.5], colors="tab:orange", linewidths=0.8,
        )
