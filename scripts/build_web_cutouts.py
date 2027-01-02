#!/usr/bin/env python
"""
Build one inspection webpage for each HAPY cutout.

USAGE
-----
One cutout:

    python build_web_cutouts.py --cutoutdir ROOT/cutouts --outdir ROOT/html/cutouts \
        --results-table ROOT/merged_results_with_best_duplicate.fits --oneimage TAG

All of them (or run one job per tag with GNU parallel):

    python build_web_cutouts.py --cutoutdir ROOT/cutouts --outdir ROOT/html/cutouts \
        --results-table ROOT/merged_results_with_best_duplicate.fits --ncpu 16

The results table is the merged table written by inspect_cs_images.py make-table. It
has the science-ready flags, the visual review, the selected duplicate, and the
corrected fluxes. Without it, the pages use only the results file in each cutout folder.

Run build_cutout_index.py afterwards to make the index page.
"""

import argparse
import glob
import multiprocessing as mp
import os
import re
import shutil
import sys
import traceback
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import numpy as np
from astropy.io import fits
from astropy.table import Table
from astropy.visualization import AsinhStretch, ImageNormalize, simple_norm
from matplotlib.figure import Figure
from matplotlib.patches import Ellipse
from PIL import Image

from build_web_common import (
    PAGE_CSS, PIPELINE_STEPS, THUMB_HA, THUMB_RGB, esc, failed_steps, find_results_file,
    flag, fmt, legacy_viewer_link, number, read_results_row, read_results_table,
    science_badge, science_cautions, science_problems, tag_index, text, url,
)

ELLIPSE_COLOR = "#d6006c"
MASK_COLOR = "#e08a00"
BAND_COLORS = {"r": "#5b636b", "CS-ZP": "#1f77b4", "CS-gr": "#d6006c"}

# bits of the FLAG columns of the clumps at a fixed seeing (see docs/clumps.md)
CLUMP_FLAGS = [
    (1, "no footprint"), (2, "image seeing is worse"), (4, "seeing unknown"),
    (8, "failed"), (16, "edge-on"), (32, "noisy"), (64, "noisy (smooth light subtracted)"),
]

EXTRA_CSS = """
.grid{display:grid;gap:10px;grid-template-columns:repeat(auto-fit,minmax(230px,1fr))}
.grid.wide{grid-template-columns:repeat(auto-fit,minmax(min(100%,560px),1fr))}
figure{margin:0}figcaption{font-size:13px;margin:0 0 4px;font-weight:600}
figcaption span{font-weight:400;color:var(--soft)}
figure img{width:100%;height:auto}
[hidden]{display:none!important}
.grid.few{grid-template-columns:repeat(auto-fill,minmax(min(100%,340px),1fr))}
figure a{display:block;border:1px solid var(--line)}
.none{border:1px dashed var(--line);color:var(--soft);aspect-ratio:1;display:grid;place-items:center;text-align:center;font-size:13px;padding:12px}
.head{display:grid;grid-template-columns:minmax(0,1fr) auto;gap:14px 40px;padding:22px 0 8px;align-items:start}
.head ul{margin:10px 0 0;padding-left:18px}
.key{display:flex;flex-wrap:wrap;gap:10px 26px;margin:0}
.key dt{font-size:13px;color:var(--soft)}.key dd{margin:0;font-size:19px;font-variant-numeric:tabular-nums}
.steps{display:flex;flex-wrap:wrap;gap:4px 16px;margin:10px 0 0;font-size:13px}
details{border-top:1px solid var(--line);margin-top:22px;padding-top:10px}
summary{cursor:pointer;font-size:17px;font-weight:600}
details embed{width:100%;height:800px;border:0}
.pick{display:flex;gap:6px;flex-wrap:wrap;margin:16px 0 10px}
.pick button{font:inherit;padding:5px 14px;border:1px solid var(--accent);background:#fff;color:var(--accent);border-radius:3px;cursor:pointer}
.pick button[aria-pressed=true]{background:var(--accent);color:#fff}
@media(max-width:800px){.head{grid-template-columns:minmax(0,1fr)}}
"""

PAGE_SCRIPT = """
document.addEventListener('keydown', e => {
  if (e.altKey || e.ctrlKey || e.metaKey) return;
  const link = {ArrowLeft: 'prev', ArrowRight: 'next'}[e.key];
  const a = link && document.getElementById(link);
  if (a) location.href = a.href;
});
for (const b of document.querySelectorAll('.pick button')) b.onclick = () => {
  for (const o of b.parentNode.children) o.setAttribute('aria-pressed', o === b);
  for (const s of document.querySelectorAll('[data-clumps]')) s.hidden = s.dataset.clumps !== b.dataset.show;
};
// load each PDF only when its section is opened
for (const d of document.querySelectorAll('details')) d.addEventListener('toggle', () => {
  for (const s of d.querySelectorAll('[data-pdf]')) {
    const e = document.createElement('embed');
    e.src = s.dataset.pdf; e.type = 'application/pdf'; s.replaceWith(e);
  }
});
"""


# ----------------------------------------------------------------------
# Cutout data
# ----------------------------------------------------------------------

def first(folder, *patterns):
    """First file matching any of the patterns, in order, or None."""
    for pattern in patterns:
        matches = sorted(glob.glob(os.path.join(glob.escape(str(folder)), pattern)))
        if matches:
            return matches[0]
    return None


class Row:
    """
    The results for one cutout.

    Values come from the merged results table when it has them, because those include
    the later corrections, and otherwise from the results file in the cutout folder.
    """

    def __init__(self, table_row=None, cutout_row=None):
        self.rows = [r for r in (table_row, cutout_row) if r is not None]
        self.names = {name for r in self.rows for name in r.colnames}

    def __getitem__(self, key):
        masked = False
        for row in self.rows:
            if key in row.colnames:
                if row[key] is not np.ma.masked:
                    return row[key]
                masked = True
        if masked:
            return np.ma.masked
        raise KeyError(key)


class Cutout:
    """The images and results of one cutout folder."""

    def __init__(self, folder, table_row=None):
        self.folder = Path(folder)
        self.tag = self.folder.name
        results_file = find_results_file(self.folder)
        self.row = Row(table_row, read_results_row(results_file) if results_file else None)

        self.r_file = first(self.folder, "*-R.fits", "*-r.fits")
        # the archive cutouts have only a -CS.fits image
        self.cszp_file = first(self.folder, "*-CS-ZP.fits", "*-CS.fits")
        self.csgr_file = first(self.folder, "*-CS-gr.fits")
        self.ha_file = first(self.folder, "*-Ha.fits")
        if self.r_file is None:
            raise FileNotFoundError(f"no r-band image in {self.folder}")

        self.header = fits.getheader(self.r_file)
        self.pixscale = number(self.row, "PIXSCALE")
        if not np.isfinite(self.pixscale):
            cd = [self.header.get("CD1_1", self.header.get("CDELT1", np.nan)),
                  self.header.get("CD2_1", 0)]
            self.pixscale = 3600 * np.hypot(*cd)
        self.r = self.read(self.r_file)
        # the manual mask replaces the automatic one
        mask_file = first(self.folder, "*-mask-manual.fits", "*-mask.fits")
        self.manual_mask = mask_file is not None and mask_file.endswith("-manual.fits")
        mask = self.read(mask_file)
        self.mask = None if mask is None or mask.shape != self.r.shape else mask > 0
        self.ellipse = self.get_ellipse()

    @staticmethod
    def read(path):
        return None if path is None else np.asarray(fits.getdata(path), dtype=float)

    def get_ellipse(self):
        """Center, semi-major axis, b/a and angle from +x, in pixels and degrees."""
        row = self.row
        values = [number(row, k) for k in
                  ("ELLIP_XCENTROID", "ELLIP_YCENTROID", "ELLIP_SMA_PIX", "ELLIP_BA")]
        values.append(np.degrees(number(row, "ELLIP_THETA_RAD")))
        return values if np.all(np.isfinite(values)) and values[2] > 0 else None

    def halpha(self, kind):
        """
        A continuum-subtracted image in 1e-16 erg/s/cm2/arcsec2, or None.

        CS-gr images already include the filter correction. CS-ZP images do not, so it
        is applied here and the two can be compared.
        """
        if kind == "CS-gr":
            image, scale = self.read(self.csgr_file), number(self.row, "CSGR_SCALE_ADU_CGS")
        else:
            image, scale = self.read(self.cszp_file), number(self.row, "H_SCALE_ADU_CGS")
            correction = number(self.row, "FILTER_CORRECTION")
            if np.isfinite(correction) and correction > 0:
                scale = scale * correction
        if image is None or not np.isfinite(scale):
            return None
        return image * scale / self.pixscale**2 / 1e-16


# ----------------------------------------------------------------------
# Images
# ----------------------------------------------------------------------

def close_up_box(cutout, half_arcsec=None):
    """x and y limits around the galaxy, and the half size in arcsec."""
    ny, nx = cutout.r.shape
    if cutout.ellipse is None:
        xc, yc, half = nx / 2, ny / 2, max(nx, ny) / 2
    else:
        xc, yc, half = cutout.ellipse[0], cutout.ellipse[1], 1.25 * cutout.ellipse[2]
    if half_arcsec is not None:
        half = half_arcsec / cutout.pixscale
    return (xc - half, xc + half, yc - half, yc + half), half * cutout.pixscale


def r_norm(image, mask):
    good = np.isfinite(image) if mask is None else np.isfinite(image) & ~mask
    return simple_norm(image[good] if good.any() else image, "asinh", percent=99.8)


def halpha_norm(images, cutout):
    """One stretch for all the Halpha images: from -3 sigma to the brightest pixels."""
    images = [i for i in images if i is not None]
    good = np.isfinite(images[0])
    if cutout.mask is not None:
        good &= ~cutout.mask
    yy, xx = np.indices(cutout.r.shape)
    inside = good
    if cutout.ellipse is not None:
        xc, yc, sma = cutout.ellipse[:3]
        inside = good & (np.hypot(xx - xc, yy - yc) < sma)
    low, high = 0, 0
    for image in images:
        sky = image[good & np.isfinite(image)]
        if sky.size == 0:
            continue
        median = np.median(sky)
        sigma = 1.48 * np.median(np.abs(sky - median))
        low = min(low, median - 3 * sigma)
        high = max(high, median + 8 * sigma)
        bright = image[inside & np.isfinite(image)]
        if bright.size:
            high = max(high, np.percentile(bright, 99.7))
    if not high > low:
        low, high = 0, 1
    return ImageNormalize(vmin=low, vmax=high, stretch=AsinhStretch(0.2))


def draw(path, image, norm, pixscale, mask=None, ellipse=None, box=None, cmap="gray_r",
         size=6):
    """
    Save an image that fills the whole picture, with a scale bar.

    Masked pixels are outlined rather than blanked, so what was masked can be seen.
    """
    fig = Figure(figsize=(size, size), dpi=100)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_facecolor("#e6e6e6")
    ax.imshow(image, norm=norm, cmap=cmap, origin="lower", interpolation="nearest")
    if mask is not None and mask.any():
        ax.contour(mask, levels=[0.5], colors=MASK_COLOR, linewidths=0.8)
    if ellipse is not None:
        xc, yc, sma, ba, angle = ellipse
        ax.add_patch(Ellipse((xc, yc), 2 * sma, 2 * sma * ba, angle=angle, fill=False,
                             edgecolor=ELLIPSE_COLOR, lw=1.2))
    ny, nx = image.shape[:2]
    x0, x1, y0, y1 = box if box is not None else (-0.5, nx - 0.5, -0.5, ny - 0.5)
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.axis("off")
    width = (x1 - x0) * pixscale
    bar = max([b for b in (5, 10, 20, 30, 60, 120, 300) if b < 0.4 * width], default=5)
    dark = image.ndim == 3
    color = "white" if dark else "black"
    left = x0 + 0.04 * (x1 - x0)
    base = y0 + 0.05 * (y1 - y0)
    ax.plot([left, left + bar / pixscale], [base, base], color=color, lw=3)
    ax.text(left, base + 0.015 * (y1 - y0), f'{bar}"', color=color, fontsize=15, va="bottom")
    fig.savefig(path)


def save_thumbnail(source, path, size=220):
    if source is not None and os.path.exists(source):
        image = Image.open(source).convert("RGB")
        image.thumbnail((size, size))
        image.save(path, quality=85)


def table(header, rows, numeric=(), marked=()):
    """HTML table. numeric and marked are the column and row numbers to style."""
    def cells(values, tag):
        return "".join(
            f'<{tag}{" class=num" if i in numeric else ""}>{v}</{tag}>'
            for i, v in enumerate(values)
        )
    body = "".join(
        f'<tr{" class=this" if i in marked else ""}>{cells(r, "td")}</tr>'
        for i, r in enumerate(rows)
    )
    return (f'<div class="scroll"><table><tr>{cells(header, "th")}</tr>'
            f"{body}</table></div>")


# ----------------------------------------------------------------------
# Page
# ----------------------------------------------------------------------

class CutoutPage:
    """Makes the images and the HTML page for one cutout."""

    def __init__(self, cutout, outdir, cutoutdir, tab=None, index=None,
                 previous=None, following=None):
        self.cutout = cutout
        self.row = cutout.row
        self.tag = cutout.tag
        self.outdir = Path(outdir) / cutout.tag
        self.cutoutdir = Path(cutoutdir)
        self.tab = tab
        self.index = index or {}
        self.previous = previous
        self.following = following
        self.parts = []
        self.broken = []

    def add(self, html):
        self.parts.append(html)

    def copy(self, *patterns):
        """Copy the first matching file to the page folder and return its name."""
        source = first(self.cutout.folder, *patterns)
        if source is None:
            return None
        target = self.outdir / os.path.basename(source)
        if target.exists():
            target.unlink()
        shutil.copyfile(source, target)
        return target.name

    def figure(self, name, title, note=""):
        """HTML for an image that opens at full size, or an empty box if there is none."""
        caption = f"<figcaption>{title} <span>{note}</span></figcaption>"
        if name is None:
            return f'<figure>{caption}<div class="none">Not available</div></figure>'
        link = url(name)
        # with its size, the page keeps its layout while the images load
        with Image.open(self.outdir / name) as image:
            width, height = image.size
        return (f'<figure>{caption}<a href="{link}" target="_blank"><img loading="lazy" '
                f'src="{link}" width="{width}" height="{height}" alt="{title}"></a></figure>')

    def num(self, key, spec=".2f"):
        return fmt(number(self.row, key), spec)

    def with_error(self, key, scale=1.0, spec=".2f"):
        value, error = number(self.row, key) / scale, number(self.row, key + "_ERR") / scale
        if not np.isfinite(value):
            return "–"
        return fmt(value, spec) + (f" ± {error:{spec}}" if np.isfinite(error) else "")

    # ---------------------------- sections ----------------------------

    def header(self):
        row = self.row
        name = text(row, "GALNAME", self.tag)
        bar = ['<a href="../index.html">All cutouts</a>']
        for section, label in [("mask", "Mask"), ("images", "Images"), ("observations", "Observations"),
                               ("fluxes", "Hα fluxes"), ("profiles", "Profiles"),
                               ("clumps", "Clumps"), ("morphology", "Morphology"),
                               ("fits", "Fits")]:
            if section != "observations" or len(self.observations()) > 1:
                bar.append(f'<a href="#{section}">{label}</a>')
        bar.append('<span class="sp"></span>')
        for key, other, label in [("prev", self.previous, "← Previous"),
                                  ("next", self.following, "Next →")]:
            if other:
                bar.append(f'<a id="{key}" title="{esc(other)}" '
                           f'href="../{url(other, other + ".html")}">{label}</a>')
        self.add(f'<nav class="bar">{" ".join(bar)}</nav><main>')

        problems, cautions = science_problems(row), science_cautions(row)
        badges = [science_badge(row)]
        use = flag(row, "USE_FOR_SCIENCE")
        if len(self.observations()) > 1 and use is not None:
            badges.append('<span class="tag good">Selected observation</span>' if use
                          else '<span class="tag warn">Another observation is selected</span>')
        # without the results table, the review is unknown rather than missing
        notes = problems if flag(row, "SCIENCE_READY") is False else []
        items = [f'<li class="bad">{esc(p)}</li>' for p in notes]
        alternative = text(row, "CORE_ALT_TAG")
        if flag(row, "BLANK_BOK_R_CORE") and alternative:
            items.append(f'<li>For total Hα flux and sizes, use {self.link(alternative)}</li>')
        items += [f'<li class="warn">{esc(c)}</li>' for c in cautions]
        review = " · ".join(x for x in (
            text(row, "CATALOG_USE"), text(row, "VIS_CLASS"), text(row, "VIS_NOTE"),
            text(row, "MASK_ISSUE"), text(row, "MASK_NOTE")) if x)
        if review:
            items.append(f"<li>Visual review: {esc(review)}</li>")

        ra, dec = number(row, "RA"), number(row, "DEC")
        where = ""
        if np.isfinite(ra) and np.isfinite(dec):
            where = (f' · <a target="_blank" href="{esc(legacy_viewer_link(ra, dec))}">'
                     f"{ra:.4f}, {dec:+.4f}</a>")
        parent = text(row, "PARENT_RIMAGE")
        if parent:
            parent = re.sub(r"-[rR]\.fits$", "", os.path.basename(parent))
            where += f' · <a href="../../coadds/{url(parent, parent + ".html")}">coadd</a>'
        key = [
            ("Seeing r / Hα", f'{self.num("R_FWHM_PSF")}″ / {self.num("H_FWHM_PSF")}″'),
            ("Filter correction", self.num("FILTER_CORRECTION", ".3f")),
            ("r mag (R24)", self.num("R24_MAG")),
            ("cz (km/s)", self.num("VR", ".0f")),
            ("Distance (Mpc)", self.num("DISTANCE_MPC", ".1f")),
        ]
        keys = "".join(f"<div><dt>{k}</dt><dd>{v}</dd></div>" for k, v in key)
        failed = failed_steps(row)
        steps = ("Failed or not run: " + ", ".join(failed)) if failed else "All steps ran"
        self.add(
            f'<div class="head"><div><h1>{esc(name)}</h1>'
            f'<div class="soft">{esc(self.tag)}{where}</div>'
            f'<p>{" ".join(badges)}</p><ul>{"".join(items)}</ul></div>'
            f'<div><dl class="key">{keys}</dl><p class="soft">{esc(steps)}<br>'
            f'HAPY {esc(text(row, "HAPY_VERSION", "?"))}, run {esc(text(row, "RUN_DATE", "?"))}'
            f"</p></div></div>"
        )

    def link(self, tag):
        """Link to the page of another observation, if it has a cutout here."""
        if (self.cutoutdir / tag).is_dir():
            return f'<a href="../{url(tag, tag + ".html")}">{esc(tag)}</a>'
        return esc(tag)

    def images(self):
        c = self.cutout
        out = self.outdir
        overlay = dict(pixscale=c.pixscale, mask=c.mask, ellipse=c.ellipse)
        self.add('<h2 id="images">Images</h2><div class="grid">')

        legacy = first(c.folder / "legacy", "*.jpg")
        name = None
        if legacy is not None:
            name = "legacy.jpg"
            rgb = np.asarray(Image.open(legacy).convert("RGB"))
            pixscale = c.pixscale * c.r.shape[1] / rgb.shape[1]
            header_file = first(c.folder / "legacy", "*-g.fits", "*-r.fits")
            if header_file:
                head = fits.getheader(header_file)
                pixscale = 3600 * abs(head.get("CD1_1", head.get("CDELT1", pixscale / 3600)))
            # the jpg has north in its first row, and FITS images have it in their last
            draw(out / name, rgb[::-1], None, pixscale)
            save_thumbnail(out / name, out / THUMB_RGB)
        self.add(self.figure(name, "Legacy grz"))

        draw(out / "r.png", c.r, r_norm(c.r, c.mask), **overlay)
        self.add(self.figure("r.png", "r"))
        name = None
        ha = c.read(c.ha_file)
        if ha is not None:
            name = "ha.png"
            draw(out / name, ha, r_norm(ha, c.mask), **overlay)
        self.add(self.figure(name, "Hα + continuum"))

        cs = {k: c.halpha(k) for k in ("CS-ZP", "CS-gr")}
        self.norm = None
        if any(i is not None for i in cs.values()):
            self.norm = halpha_norm(cs.values(), c)
        for kind, image in cs.items():
            name = None
            if image is not None:
                name = f"{kind.lower()}.png"
                draw(out / name, image, self.norm, **overlay)
            self.add(self.figure(name, kind))
        self.add("</div>")

        box, self.half_arcsec = close_up_box(c)
        self.add('<h3>Close-up</h3><div class="grid">')
        draw(out / "close-r.png", c.r, r_norm(c.r, c.mask), c.pixscale, c.mask, box=box)
        self.add(self.figure("close-r.png", "r"))
        for kind, image in cs.items():
            name = None
            if image is not None:
                name = f"close-{kind.lower()}.png"
                draw(out / name, image, self.norm, c.pixscale, c.mask, box=box)
            self.add(self.figure(name, kind))
        name = None
        if all(i is not None for i in cs.values()):
            name = "close-difference.png"
            difference = cs["CS-ZP"] - cs["CS-gr"]
            limit = 0.5 * self.norm.vmax
            draw(out / name, difference, ImageNormalize(vmin=-limit, vmax=limit),
                 c.pixscale, c.mask, box=box, cmap="RdBu_r")
        self.add(self.figure(name, "CS-ZP − CS-gr", "red: CS-ZP is brighter"))
        self.add("</div>")
        kind = "cs-gr" if cs["CS-gr"] is not None else "cs-zp"
        save_thumbnail(out / f"close-{kind}.png", out / THUMB_HA)

        scale = ""
        if self.norm is not None:
            scale = (f" All the CS images use one scale, {self.norm.vmin:.2f} to "
                     f"{self.norm.vmax:.2f} × 10⁻¹⁶ erg/s/cm²/arcsec², with the filter "
                     f"correction included.")
        self.add(
            f'<p class="soft">North is up and east is left. '
            f'<b style="color:{MASK_COLOR}">Orange</b> outlines the '
            f'{"manual " if c.manual_mask else ""}mask and '
            f'<b style="color:{ELLIPSE_COLOR}">pink</b> is the photometry ellipse.{scale}</p>'
        )

    def observations(self):
        """Row numbers of all the observations of this galaxy in the results table."""
        if self.tab is None or self.tag not in self.index or "DUP_GALID" not in self.tab.colnames:
            return []
        galid = self.tab["DUP_GALID"]
        return list(np.flatnonzero(galid == galid[self.index[self.tag]]))

    def observations_section(self):
        rows = [self.tab[i] for i in self.observations()]
        if len(rows) < 2:
            return
        self.add(f'<h2 id="observations">{len(rows)} observations of this galaxy</h2>')
        lines = []
        for r in rows:
            tag = text(r, "TAG")
            selected = '<span class="tag good">Selected</span>' if flag(r, "USE_FOR_SCIENCE") else ""
            notes = "; ".join(science_problems(r) + science_cautions(r))
            lines.append([
                f"<b>{esc(tag)}</b>" if tag == self.tag else self.link(tag),
                selected, science_badge(r), fmt(number(r, "R_FWHM_PSF")),
                fmt(number(r, "H_FWHM_PSF")), fmt(number(r, "FILTER_CORRECTION"), ".3f"),
                fmt(number(r, "R24_MAG")), fmt(number(r, "H_TOT_FLUX_CGS") / 1e-14),
                fmt(number(r, "CSGR_H_TOT_FLUX_CGS") / 1e-14), esc(notes),
            ])
        marked = [i for i, r in enumerate(rows) if text(r, "TAG") == self.tag]
        self.add(table(
            ["Observation", "", "", "Seeing r (″)", "Seeing Hα (″)", "Filter correction",
             "r mag (R24)", "Hα CS-ZP", "Hα CS-gr", "Warnings"],
            lines, numeric=range(3, 9), marked=marked,
        ))
        self.add('<p class="soft">Hα fluxes are total fluxes in 10⁻¹⁴ erg/s/cm².</p>')
        note = text(self.row, "DUP_NOTES")
        if note:
            self.add(f"<p>How it was selected: {esc(note)}</p>")

        # CS-gr of every observation, with the same scale and field of view
        self.add('<h3>CS-gr, same scale and field</h3><div class="grid few">')
        for i, r in enumerate(rows):
            tag = text(r, "TAG")
            name = None
            try:
                other = self.cutout if tag == self.tag else Cutout(self.cutoutdir / tag, r)
                image = other.halpha("CS-gr")
                if image is not None and self.norm is not None:
                    name = f"observation-{i + 1}.png"
                    box, _ = close_up_box(other, self.half_arcsec)
                    draw(self.outdir / name, image, self.norm, other.pixscale, other.mask, box=box)
            except (OSError, ValueError) as err:
                print(f"WARNING: no comparison image for {tag}: {err}")
            self.add(self.figure(name, esc(text(r, "TELESCOPE", tag)),
                            f'{esc(text(r, "DATEOBS"))} {esc(text(r, "POINTING"))}'))
        self.add("</div>")

    def fluxes(self):
        self.add('<h2 id="fluxes">Hα fluxes and sizes</h2>')
        corrected = flag(self.row, "HAFLUX_FILTER_CORRECTED")
        lines = []
        for label, prefix in [("CS-ZP", ""), ("CS-gr", "CSGR_")]:
            lines.append([label] + [
                self.with_error(prefix + k, 1e-14) for k in
                ("H_R24_FLUX_CGS", "H_TOT_FLUX_CGS", "H_ISO17E18_FLUX_CGS",
                 "H_ISO5E17_FLUX_CGS", "H_R24_FLUX_CGS_CORR", "H_TOT_FLUX_CGS_CORR")
            ] + [self.num(prefix + k, s) for k, s in
                 (("H50_ARCSEC", ".1f"), ("H_MAXDET_ARCSEC", ".1f"), ("H_C30_R24", ".2f"))])
        self.add(table(
            ["Image", "Inside R24", "Total", "To 1.7e-17", "To 5e-17",
             "Inside R24, fully corrected", "Total, fully corrected", "H50 (″)",
             "Last detection (″)", "C30"], lines, numeric=range(1, 10)))
        kind = ("include the filter correction" if corrected
                else "of CS-ZP do not include the filter correction")
        self.add(f'<p class="soft">Fluxes are in 10⁻¹⁴ erg/s/cm² and {kind}. The fully '
                 f"corrected ones are also corrected for stellar Hα absorption and Milky Way dust. "
                 f"All of them are Hα + [NII].</p>")
        extra = [("R_FLUX_LOWER_LIMIT", "r flux is a lower limit"),
                 ("H_FLUX_CORE_EXCLUDED", "Hα flux leaves out the saturated core")]
        for key, label in extra:
            if flag(self.row, key):
                self.add(f'<p class="bad">{label}</p>')
        self.add("<h3>r magnitudes and sizes</h3>")
        keys = [("R24 mag", "R24_MAG", ".2f"), ("R25 mag", "R25_ISO_MAG", ".2f"),
                ("R25.5 mag", "R25P5_MAG", ".2f"), ("Petrosian mag", "R_PETRO_MAG", ".2f"),
                ("Segment mag", "ELLIP_SEGMENT_MAG", ".2f"), ("GALFIT mag", "GAL_MAG", ".2f"),
                ("R50 (″)", "R50_ARCSEC", ".1f"), ("R24 (″)", "R24_ARCSEC", ".1f"),
                ("C30", "R_C30", ".2f")]
        self.add(table([k[0] for k in keys], [[self.num(k[1], k[2]) for k in keys]],
                       numeric=range(len(keys))))

    def profiles(self):
        self.add('<h2 id="profiles">Radial profiles</h2>')
        correction = number(self.row, "FILTER_CORRECTION")
        if not np.isfinite(correction) or correction <= 0:
            correction = 1.0
        tables = []
        for label, path in [("r", self.cutout.r_file), ("CS-ZP", self.cutout.cszp_file),
                            ("CS-gr", self.cutout.csgr_file)]:
            path = path and path.replace(".fits", "_phot.fits")
            if path and os.path.exists(path):
                tables.append((label, Table.read(path)))
        if not tables:
            self.add("<p>There are no photometry tables.</p>")
            return
        plots = [
            ("enclosed-flux", "flux_cgs", "Enclosed flux (erg/s/cm²)", "log", "Enclosed flux"),
            ("sb-log", "sb_cgs_arcsec2", "Surface brightness (erg/s/cm²/arcsec²)", "log",
             "Surface brightness"),
            ("sb-linear", "sb_cgs_arcsec2", "Surface brightness (erg/s/cm²/arcsec²)", "linear",
             "Surface brightness, linear"),
            ("enclosed-mag", "mag_cum", "Enclosed magnitude (AB)", "mag", "Enclosed magnitude"),
            ("sb-mag", "sb_mag_arcsec2", "Surface brightness (mag/arcsec²)", "mag",
             "Surface brightness in magnitudes"),
        ]
        made = []
        for name, column, ylabel, scale, title in plots:
            self.plot_profile(f"{name}.png", tables, column, ylabel, scale, correction)
            made.append(self.figure(f"{name}.png", title))
        self.add(f'<div class="grid">{"".join(made)}</div>')
        self.add('<p class="soft">Hα is multiplied by 100 in the flux and surface '
                 "brightness plots, and CS-ZP includes the filter correction. Points need "
                 "S/N above 2, except in the linear plot. The dashed line is R24.</p>")

    def plot_profile(self, name, tables, column, ylabel, scale, correction):
        fig = Figure(figsize=(6, 5.4), dpi=100, layout="constrained")
        ax = fig.add_subplot()
        outer = 0
        for label, t in tables:
            if column not in t.colnames:
                continue
            x = np.asarray(t["sma_arcsec"], float)
            y = np.asarray(t[column], float)
            err = np.asarray(t[column + "_err"], float)
            keep = np.isfinite(x) & np.isfinite(y)
            snr = next((c for c in ("snr_per_pixel", "sb_avg_snr") if c in t.colnames), None)
            if snr and (scale != "linear" or label == "r"):
                keep &= np.asarray(t[snr], float) > 2
            factor = correction if label == "CS-ZP" else 1.0
            if scale == "mag":
                y = y - 2.5 * np.log10(factor)
            else:
                factor *= 1 if label == "r" else 100
                y, err = y * factor, err * factor
            if scale == "log":
                keep &= y > 0
            if not keep.any():
                continue
            outer = max(outer, x[keep].max()) if label == "r" or outer == 0 else outer
            color = BAND_COLORS[label]
            ax.plot(x[keep], y[keep], color=color, lw=2,
                    label=label if label == "r" or scale == "mag" else f"{label} × 100")
            ax.fill_between(x[keep], (y - err)[keep], (y + err)[keep], color=color,
                            alpha=0.25, lw=0)
        r24 = number(self.row, "R24_ARCSEC")
        if np.isfinite(r24) and r24 > 0:
            ax.axvline(r24, color="0.6", ls="--", lw=1)
        if scale == "log":
            ax.set_yscale("log")
        elif scale == "mag":
            ax.invert_yaxis()
        else:
            ax.axhline(0, color="0.3", lw=0.8)
        if outer > 0:
            ax.set_xlim(0, 1.03 * outer)
        ax.set_xlabel("Semi-major axis (arcsec)", fontsize=14)
        ax.set_ylabel(ylabel, fontsize=14)
        ax.tick_params(labelsize=12)
        ax.spines[["top", "right"]].set_visible(False)
        if ax.lines:
            ax.legend(frameon=False, fontsize=13)
        fig.savefig(self.outdir / name)

    def clump_sizes(self):
        """(label, name, file name part) of each set of clumps that was measured."""
        sizes = []
        for column in self.row.names:
            match = re.fullmatch(r"RCL_(\w+)_FWHM_ARCSEC", column)
            if match:
                sizes.append(match.group(1))
        sizes.sort(key=lambda s: (s != "FS", len(s), s))
        out = []
        for size in sizes:
            parsec = re.fullmatch(r"(\d+)PC", size)
            if parsec:
                out.append((size, f"{int(parsec.group(1)) / 1000:g} kpc", f"-{size.lower()}"))
            else:
                out.append((size, f'{self.num(f"RCL_{size}_FWHM_ARCSEC", "g")}″', ""))
        return out

    def clumps(self):
        self.add('<h2 id="clumps">Clumps</h2>')
        row = self.row
        header = ["Smoothed to", "Image", "Seeing (″)", "Clumps", "Light in clumps",
                  "Brightest clump", "Nuclear clump", "Limit S/N", "Warnings"]

        def line(size, label, prefix, flags="", shared=None):
            # the subtracted clumps share the seeing column of the unsubtracted ones
            seeing = shared or prefix
            return [size, label, self.num(seeing + "FWHM_ARCSEC"),
                    self.num(prefix + "NCLUMP", ".0f"), self.num(prefix + "FLUX_FRAC"),
                    self.num(prefix + "BRIGHT_FRAC"), self.num(prefix + "NUCLEAR_FLUX_FRAC"),
                    self.num(prefix + "LIMIT_SNR", ".1f"), flags]

        lines = []
        for label, prefix in [("Hα CS-gr", "CSGR_HCL_"), ("Hα CS-ZP", "HCL_")]:
            entry = line("" if lines else "<b>Not smoothed</b>", label, prefix)
            entry[2] = self.num("H_FWHM_PSF")
            entry[8] = esc("" if flag(row, prefix + "OK") else text(row, prefix + "STATUS", "not run"))
            lines.append(entry)
        sizes = self.clump_sizes()
        for size, name, _ in sizes:
            for label, prefix, sub in [
                ("r, smooth light subtracted", f"RCL_{size}_", ""),
                ("Hα CS-gr, smooth light subtracted", f"CSGR_HCL_{size}_", "SUB_"),
                ("Hα CS-gr", f"CSGR_HCL_{size}_", ""),
                ("Hα CS-ZP", f"HCL_{size}_", ""),
            ]:
                bits = number(row, prefix + "FLAG")
                bits = int(bits) if np.isfinite(bits) else 0
                flags = ", ".join(t for b, t in CLUMP_FLAGS if bits & b)
                lines.append(line("" if label.startswith("Hα") else f"<b>{name}</b>", label,
                                  prefix + sub, esc(flags), prefix))
        self.add(table(header, lines, numeric=range(2, 8)))
        self.add('<p class="soft">Light in clumps is a fraction of the light in the footprint. '
                 "The brightest and nuclear clumps are fractions of the light in clumps.</p>")
        if not sizes:
            self.add("<p>This run has no clumps at a fixed seeing or physical size.</p>")

        sets = [("native", "Not smoothed",
                 [("Hα CS-gr", ["*-csgr-halpha-clumps-diagnostic.png"]),
                  ("Hα CS-ZP", [f"{glob.escape(self.tag)}-halpha-clumps-diagnostic.png"])])]
        base = glob.escape(self.tag)
        for size, name, part in sizes:
            sets.append((size, name, [
                (label, [f"{base}{part}{band}-fixed-seeing-clumps.png"])
                for label, band in [("r", "-r"), ("Hα CS-gr", "-csgr"), ("Hα CS-ZP", "")]]))
        buttons = "".join(
            f'<button data-show="{esc(k)}" aria-pressed="{str(i == 0).lower()}">{esc(n)}</button>'
            for i, (k, n, _) in enumerate(sets))
        if len(sets) > 1:
            self.add(f'<div class="pick">{buttons}</div>')
        for i, (key, _, plots) in enumerate(sets):
            figures = "".join(self.figure(self.copy(*p), label) for label, p in plots)
            # the native plots are wide, and the fixed-seeing ones are square
            width = "wide" if key == "native" else "few"
            self.add(f'<div class="grid {width}" data-clumps="{esc(key)}"'
                     f'{"" if i == 0 else " hidden"}>{figures}</div>')

    def morphology(self):
        self.add('<h2 id="morphology">Morphology</h2>')
        lines = []
        for label, hapy, sm, petro, c30 in [
            ("r", "R_HAPY", "R_SM", "R_PETRO_CON", "R_C30"),
            ("Hα CS-gr", "CSGR_HAPY", None, "CSGR_H_PETRO_CON", "CSGR_H_C30_R24"),
            ("Hα CS-ZP", "H_HAPY", "H_SM", "H_PETRO_CON", "H_C30_R24"),
        ]:
            lines.append([
                label, self.num(hapy + "_GINI"), self.num(hapy + "_M20"),
                self.with_error(hapy + "_ASYM"), self.num(c30), self.num(petro),
                self.num(hapy + "_FILLFRAC"), self.num(hapy + "_SNP_DET", ".1f"),
            ] + ([self.num(f"{sm}_{k}") for k in ("GINI", "M20", "C", "A", "S")]
                 + [self.num(f"{sm}_FLAG", ".0f")] if sm else ["–"] * 6))
        self.add(table(
            ["Image", "Gini", "M20", "Asymmetry", "C30", "Petrosian C", "Fill fraction",
             "S/N of detected pixels", "Statmorph Gini", "Statmorph M20", "C", "A", "S",
             "Statmorph flag"], lines, numeric=range(1, 14)))
        self.add('<p class="soft">A statmorph flag of 0 is a good fit.</p>'
                 '<div class="grid wide">')
        # the CS-gr name also matches the CS-ZP pattern, so give the full ending
        name = Path(self.cutout.r_file).stem
        name = glob.escape(name)
        self.add(self.figure(self.copy(f"{name}-csgr-hapy-morphology-diag.png"), "HAPY, CS-gr"))
        self.add(self.figure(self.copy(f"{name}-hapy-morphology-diag.png"), "HAPY, CS-ZP"))
        self.add("</div>")
        pdfs = [(self.copy(p), t) for p, t in
                [("*-statmorph-r.pdf", "r"), ("*-statmorph-ha.pdf", "Hα CS-ZP")]]
        self.add("<details><summary>Statmorph plots</summary>")
        for name, label in pdfs:
            if name:
                self.add(f'<h3><a href="{url(name)}" target="_blank">{label}</a></h3>'
                         f'<div data-pdf="{url(name)}"></div>')
            else:
                self.add(f'<p class="soft">There is no statmorph plot for {label}.</p>')
        self.add("</details>")

    def mask(self):
        self.add('<h2 id="mask">Mask and ellipses</h2>')
        keys = [("Masked, starting ellipse", "ELL0_MASKFRAC", ".2f"),
                ("Masked, photometry ellipse", "MASKFRAC_GUESS_ELLIPSE", ".2f"),
                ("Masked, worst r annulus", "R_PROFILE_MASKFRAC_MAX", ".2f"),
                ("Missing from image", "CUTOUT_ELL0_MISSING_FRAC_MAX", ".2f"),
                ("Bright star distance (″)", "BRIGHT_STAR_DIST_ARCSEC", ".0f"),
                ("Bright star mask radius (″)", "BRIGHT_STAR_MASKRAD_ARCSEC", ".0f"),
                ("Bright star mag", "BRIGHT_STAR_MAG", ".1f"),
                ("Saturated r pixels in core", "NSATPIX_CORE_R", ".0f")]
        kind = "manual" if self.cutout.manual_mask else "automatic"
        self.add(table(["Mask"] + [k[0] for k in keys],
                       [[kind] + [self.num(k[1], k[2]) for k in keys]],
                       numeric=range(1, len(keys) + 1)))
        name = self.copy(f"{glob.escape(self.tag)}-seg-diagnostic.png")
        self.add(f'<p class="soft">Cyan is the starting ellipse and magenta is the photometry '
                 f'ellipse.</p>{self.figure(name, "Mask and segmentation")}')
        self.copy(f"{glob.escape(self.tag)}-diagnostic.png")

    def galfit(self):
        self.add('<h2 id="fits">GALFIT r-band fits</h2>')
        lines = []
        for label, p, ok, numerical in [
            ("Without PSF", "GAL_", "GAL_NC_OK", "GAL_NUMERR"),
            ("With PSF", "GAL_C", "GAL_CV_OK", "GAL_CNUMERR"),
        ]:
            good = flag(self.row, ok)
            ran = np.isfinite(number(self.row, p + "MAG"))
            status = ('<span class="good">OK</span>' if good
                      else f'<span class="bad">{"Failed checks" if ran else "No fit"}</span>')
            error = number(self.row, numerical)
            if np.isfinite(error) and error != 0:
                status += ' <span class="warn">numerical error</span>'
            lines.append([label, status] + [self.num(p + k, s) for k, s in
                         (("MAG", ".2f"), ("RE_ARCSEC", ".2f"), ("N", ".2f"), ("BA", ".2f"),
                          ("PA", ".0f"), ("SKY", ".3f"), ("CHISQ", ".2f"))])
        self.add(table(["Fit", "Status", "Mag", "Re (″)", "Sérsic n", "b/a", "PA (°)", "Sky",
                        "χ²/ν"], lines, numeric=range(2, 9)))
        for label, ending, part in [("without PSF", "-1Comp-galfit-out.fits", "galfit"),
                                    ("with PSF", "-1Comp-galfit-out-conv.fits", "galfit-psf")]:
            path = first(self.cutout.folder, f"*{ending}")
            if path is None:
                self.add(f'<p class="soft">There is no model image for the fit {label}.</p>')
                continue
            with fits.open(path) as hdus:
                image, model, residual = (np.asarray(hdus[i].data, float) for i in (1, 2, 3))
            mask = self.cutout.mask
            if mask is not None and mask.shape != image.shape:
                mask = None
            norm = r_norm(image, mask)
            good = np.isfinite(residual) if mask is None else np.isfinite(residual) & ~mask
            limit = np.percentile(np.abs(residual[good]), 99.5) if good.any() else 1
            self.add(f'<h3>Fit {label}</h3><div class="grid">')
            for name, data, scale, cmap in [
                ("image", image, norm, "gray_r"), ("model", model, norm, "gray_r"),
                ("residual", residual, ImageNormalize(vmin=-limit, vmax=limit), "RdBu_r"),
            ]:
                target = f"{part}-{name}.png"
                draw(self.outdir / target, data, scale, self.cutout.pixscale, mask, cmap=cmap)
                self.add(self.figure(target, name.capitalize(),
                                "red: brighter than the model" if name == "residual" else ""))
            self.add("</div>")

    def build(self):
        self.outdir.mkdir(parents=True, exist_ok=True)
        self.header()
        # the mask comes first because it needs the most careful review
        for section in (self.mask, self.images, self.observations_section, self.fluxes,
                        self.profiles, self.clumps, self.morphology, self.galfit):
            # one bad file should not lose the rest of the page
            try:
                section()
            except Exception:
                print(f"WARNING: problem with {section.__name__} for {self.tag}")
                traceback.print_exc()
                self.broken.append(section.__name__)
                self.add(f'<p class="bad">This section ({section.__name__}) could not be '
                         f"made. See the log.</p>")
        title = esc(f'{text(self.row, "GALNAME", self.tag)} {text(self.row, "TELESCOPE")}')
        page = (
            '<!DOCTYPE html>\n<html lang="en"><head><meta charset="utf-8">'
            f"<title>{title}</title>"
            '<meta name="viewport" content="width=device-width,initial-scale=1">'
            f"<style>{PAGE_CSS}{EXTRA_CSS}</style></head><body>\n"
            + "\n".join(self.parts)
            + f"</main><script>{PAGE_SCRIPT}</script></body></html>\n"
        )
        outfile = self.outdir / f"{self.tag}.html"
        outfile.write_text(page, encoding="utf-8")
        return outfile


# ----------------------------------------------------------------------
# Running
# ----------------------------------------------------------------------

def build_one(tag, tags, cutoutdir, outdir, tab=None):
    """Build the page for one cutout. Returns False if any part of it could not be made."""
    index = {} if tab is None else tag_index(tab)
    if tab is not None and tag not in index:
        print(f"WARNING: {tag} is not in the results table")
    i = tags.index(tag)
    try:
        cutout = Cutout(Path(cutoutdir) / tag, tab[index[tag]] if tag in index else None)
        page = CutoutPage(
            cutout, outdir, cutoutdir, tab=tab, index=index,
            previous=tags[i - 1] if i > 0 else None,
            following=tags[i + 1] if i + 1 < len(tags) else None,
        )
        print("Wrote", page.build())
        return not page.broken
    except Exception:
        print(f"ERROR: no page for {tag}")
        traceback.print_exc()
        return False


_shared = {}


def _start_worker(*args):
    _shared["args"] = args


def _build_in_worker(tag):
    return build_one(tag, *_shared["args"])


def main():
    parser = argparse.ArgumentParser(description="Build inspection pages for HAPY cutouts.")
    parser.add_argument("--cutoutdir", default=".", help="Directory with the cutout folders")
    parser.add_argument("--outdir", required=True, help="Output directory for the pages")
    parser.add_argument(
        "--results-table",
        help="Merged results table with the science-ready and duplicate columns",
    )
    parser.add_argument("--oneimage", help="Build the page of only this cutout folder")
    parser.add_argument("--ncpu", type=int, default=8,
                        help="Number of pages to build at once, without --oneimage")
    args = parser.parse_args()

    cutoutdir = Path(args.cutoutdir).resolve()
    outdir = Path(args.outdir).resolve()
    tags = sorted(p.name for p in cutoutdir.iterdir() if p.is_dir())
    outdir.mkdir(parents=True, exist_ok=True)
    tab = read_results_table(args.results_table) if args.results_table else None

    if args.oneimage is not None:
        tag = args.oneimage.rstrip("/").split("/")[-1]
        if tag not in tags:
            sys.exit(f"Could not find {tag} in {cutoutdir}")
        sys.exit(0 if build_one(tag, tags, cutoutdir, outdir, tab) else 1)

    with mp.Pool(args.ncpu, _start_worker, (tags, cutoutdir, outdir, tab)) as pool:
        done = pool.map(_build_in_worker, tags, chunksize=1)
    failed = [t for t, ok in zip(tags, done) if not ok]
    print(f"Built {len(tags) - len(failed)} of {len(tags)} pages without problems")
    if failed:
        sys.exit("Problems with: " + ", ".join(failed))


if __name__ == "__main__":
    main()
