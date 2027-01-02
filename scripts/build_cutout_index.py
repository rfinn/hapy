#!/usr/bin/env python
"""
Build the index page for the pages made by build_web_cutouts.py.

USAGE
-----
    python build_cutout_index.py --runroot ROOT \
        --results-table ROOT/merged_results_with_best_duplicate.fits

Expected layout:

    ROOT/cutouts/<tag>/             cutout folders
    ROOT/html/cutouts/<tag>/        pages from build_web_cutouts.py
    ROOT/html/cutouts/index.html    written here

Use the results table written by inspect_cs_images.py make-table, which has the
science-ready flags and the selected duplicates.
"""

import argparse
from pathlib import Path

import numpy as np

from build_web_common import (
    PAGE_CSS, THUMB_HA, THUMB_RGB, esc, failed_steps, flag, fmt, number,
    read_results_table, science_cautions, science_problems, tag_index, text, url,
)
from hapy.utils.results_table import prepare_analysis_table

INDEX_CSS = """
main{max-width:none}
h1{margin:22px 0 4px}
td small{font-size:13px;overflow-wrap:anywhere}td:first-child{min-width:210px}
th,td{white-space:normal}td.num{white-space:nowrap}
form{display:flex;flex-wrap:wrap;gap:10px 14px;align-items:end;margin:14px 0}
label{font-size:13px;color:var(--soft)}
input,select{display:block;font:inherit;color:var(--ink);padding:6px 8px;border:1px solid var(--soft);border-radius:3px;background:#fff;height:36px}
input{width:230px}
form button{font:inherit;height:36px;padding:0 14px;border:1px solid var(--accent);background:#fff;color:var(--accent);border-radius:3px;cursor:pointer}
thead th{position:sticky;top:0;background:#fff;z-index:2;border-bottom:2px solid var(--ink)}
th button{all:unset;cursor:pointer}th button:focus-visible{outline:2px solid var(--accent)}
th[aria-sort=ascending] button::after{content:" ▲"}th[aria-sort=descending] button::after{content:" ▼"}
td img{max-width:none;width:110px;height:110px;object-fit:cover;background:#eee}
td.why{min-width:190px;font-size:14px}
tr[hidden]{display:none}
"""

INDEX_SCRIPT = """
{
const form = document.querySelector('form'), body = document.querySelector('tbody');
const rows = [...body.rows], count = document.getElementById('count');
const show = {
  all: r => true,
  ready: r => r.dataset.ready === '1',
  sample: r => r.dataset.ready === '1' && r.dataset.use === '1',
  notready: r => r.dataset.ready === '0',
  repeat: r => +r.dataset.n > 1,
  failed: r => r.dataset.failed === '1',
  high: r => r.dataset.priority === 'high',
};
const apply = () => {
  const words = form.q.value.toLowerCase().split(/\\s+/).filter(Boolean);
  let n = 0;
  for (const r of rows) {
    const ok = show[form.show.value](r)
      && (!form.tel.value || r.dataset.tel === form.tel.value)
      && (!form.use.value || r.dataset.review === form.use.value)
      && words.every(w => r.dataset.text.includes(w));
    r.hidden = !ok;
    n += ok;
  }
  count.textContent = `Showing ${n} of ${rows.length}`;
};
form.addEventListener('input', apply);
form.addEventListener('submit', e => e.preventDefault());
form.addEventListener('reset', () => setTimeout(apply));
// the browser puts the filters back when you return from a cutout page
addEventListener('pageshow', () => setTimeout(apply));
document.querySelectorAll('th button').forEach(b => b.onclick = () => {
  const th = b.parentNode, up = th.getAttribute('aria-sort') !== 'ascending';
  for (const o of th.parentNode.cells) o.removeAttribute('aria-sort');
  th.setAttribute('aria-sort', up ? 'ascending' : 'descending');
  const value = r => r.cells[th.cellIndex].dataset.v ?? r.cells[th.cellIndex].textContent;
  const numeric = th.classList.contains('num');
  rows.sort((a, c) => {
    const x = value(a), y = value(c);
    if (numeric) {
      // missing values always go last
      if (x === '' || y === '') return (x === '') - (y === '');
      return up ? x - y : y - x;
    }
    return up ? x.localeCompare(y) : y.localeCompare(x);
  });
  body.append(...rows);
});
apply();
}
"""


def number_cell(value, spec):
    """Table cell that sorts by its full value."""
    data = repr(float(value)) if np.isfinite(value) else ""
    return f'<td class="num" data-v="{data}">{fmt(value, spec)}</td>'


def image_cell(html_root, tag, name):
    if not (html_root / tag / name).exists():
        return '<td class="soft">–</td>'
    page = url(tag, tag + ".html")
    return (f'<td><a href="{page}"><img loading="lazy" width="110" height="110" '
            f'src="{url(tag, name)}" alt=""></a></td>')


def index_row(html_root, tag, row):
    """One row of the index table. row is None if the tag is not in the results table."""
    has_page = (html_root / tag / f"{tag}.html").exists()
    name = esc(text(row, "GALNAME", tag))
    link = f'<a href="{url(tag, tag + ".html")}"><b>{name}</b></a>' if has_page else (
        f'<b>{name}</b> <span class="bad">no page</span>')
    ready, use = flag(row, "SCIENCE_READY"), flag(row, "USE_FOR_SCIENCE")
    review = text(row, "CATALOG_USE")
    priority = text(row, "REVIEW_PRIORITY").lower()
    count = number(row, "N_DUP")
    count = int(count) if np.isfinite(count) else 1
    failed = failed_steps(row)
    problems = science_problems(row) if ready is False else []
    cautions = science_cautions(row)

    if ready is None:
        status = '<span class="soft">not in table</span>'
    else:
        status = (f'<span class="tag {"good" if ready else "bad"}">'
                  f'{"Ready" if ready else "Not ready"}</span>')
    observations = "1"
    if count > 1:
        observations = f'{count}, ' + ("<b>selected</b>" if use else "not selected")
    why = [f'<span class="bad">{esc(p)}</span>' for p in problems]
    why += [f'<span class="warn">{esc(c)}</span>' for c in cautions]
    notes = [text(row, k) for k in ("VIS_CLASS", "VIS_NOTE", "MASK_ISSUE", "MASK_NOTE")]
    notes = "; ".join(n for n in notes if n)
    tier = text(row, "QC_TIER")
    shade = {"high": "bad", "medium": "warn"}.get(priority, "soft")
    telescope = text(row, "TELESCOPE")

    search = " ".join([tag, name, review, notes, *problems, *cautions, *failed]).lower()
    data = dict(
        text=search, tel=telescope, review=review.upper(), priority=priority, n=count,
        ready="" if ready is None else int(ready), use="" if use is None else int(use),
        failed=int(bool(failed)),
    )
    attributes = " ".join(f'data-{k}="{esc(v)}"' for k, v in data.items())
    return (
        f"<tr {attributes}>"
        f'<td data-v="{esc(tag)}">{link}<br><small class="soft">{esc(tag)}</small></td>'
        + image_cell(html_root, tag, THUMB_RGB) + image_cell(html_root, tag, THUMB_HA)
        + f"<td>{esc(telescope)}</td><td>{status}</td>"
        f'<td class="num" data-v="{count}">{observations}</td>'
        f'<td class="why">{"<br>".join(why)}</td>'
        f'<td class="why"><b>{esc(review)}</b> {esc(notes)}</td>'
        f'<td class="{shade}" data-v="{dict(high=1, medium=2, low=3).get(priority, 4)}">'
        f"{esc(priority)}</td><td>{esc(tier)}</td>"
        + number_cell(number(row, "R_FWHM_PSF"), ".2f")
        + number_cell(number(row, "H_FWHM_PSF"), ".2f")
        + number_cell(number(row, "FILTER_CORRECTION"), ".2f")
        + number_cell(number(row, "R24_MAG"), ".2f")
        + number_cell(number(row, "H_TOT_FLUX_CGS") / 1e-14, ".2f")
        + number_cell(number(row, "CSGR_H_TOT_FLUX_CGS") / 1e-14, ".2f")
        + f'<td class="why">{esc(", ".join(failed))}</td></tr>'
    )


# (title, numeric, whether it can be sorted)
COLUMNS = [
    ("Cutout", False, True), ("Legacy", False, False), ("CS-gr", False, False),
    ("Telescope", False, True), ("Science", False, True), ("Observations", True, True),
    ("Warnings", False, True), ("Visual review", False, True), ("Priority", False, True),
    ("QC tier", False, True), ("Seeing r (″)", True, True), ("Seeing Hα (″)", True, True),
    ("Filter corr.", True, True), ("r mag (R24)", True, True),
    ("Hα CS-ZP", True, True), ("Hα CS-gr", True, True), ("Failed or not run", False, True),
]


def options(values, everything):
    return f'<option value="">{everything}</option>' + "".join(
        f'<option value="{esc(v)}">{esc(v)}</option>' for v in values)


def build_index(runroot, tab, title):
    """Write the index page and return its path."""
    html_root = Path(runroot) / "html" / "cutouts"
    index = tag_index(tab)
    tags = {p.name for p in html_root.iterdir() if p.is_dir()}
    cutouts = Path(runroot) / "cutouts"
    if cutouts.is_dir():
        # list the cutouts without a page too, so a failed page is not missed
        tags |= {p.name for p in cutouts.iterdir() if p.is_dir()}
    tags = sorted(tags)
    get = {t: tab[index[t]] if t in index else None for t in tags}
    rows = [index_row(html_root, t, get[t]) for t in tags]

    ready = [t for t in tags if flag(get[t], "SCIENCE_READY")]
    sample = [t for t in ready if flag(get[t], "USE_FOR_SCIENCE")]
    summary = f"{len(tags)} cutouts, {len(ready)} science ready"
    if "USE_FOR_SCIENCE" in tab.colnames:
        summary += f", {len(sample)} science-ready galaxies"
    telescopes = sorted({text(r, "TELESCOPE") for r in get.values()} - {""})
    reviews = sorted({text(r, "CATALOG_USE").upper() for r in get.values()} - {""})
    header = "".join(
        f'<th{" class=num" if numeric else ""}>'
        + (f'<button type="button">{t}</button>' if sortable else t) + "</th>"
        for t, numeric, sortable in COLUMNS)

    page = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><title>{esc(title)}</title>
<meta name="viewport" content="width=device-width,initial-scale=1">
<style>{PAGE_CSS}{INDEX_CSS}</style></head><body><main>
<h1>{esc(title)}</h1>
<div class="soft">{summary}. Hα fluxes are totals in 10⁻¹⁴ erg/s/cm².</div>
<form>
<label>Search names, notes and warnings<input id="q" name="q" type="search"></label>
<label>Show<select id="show" name="show">
<option value="all">All cutouts</option>
<option value="sample">Science ready and selected</option>
<option value="ready">Science ready</option>
<option value="notready">Not science ready</option>
<option value="repeat">Galaxies observed more than once</option>
<option value="high">High review priority</option>
<option value="failed">A step failed or was not run</option></select></label>
<label>Telescope<select id="tel" name="tel">{options(telescopes, "All")}</select></label>
<label>Visual review<select id="use" name="use">{options(reviews, "All")}</select></label>
<button type="reset">Clear</button><span id="count"></span>
</form>
<table><thead><tr>{header}</tr></thead>
<tbody>
{chr(10).join(rows)}
</tbody></table></main><script>{INDEX_SCRIPT}</script></body></html>
"""
    outfile = html_root / "index.html"
    outfile.write_text(page, encoding="utf-8")
    missing = [t for t in tags if not (html_root / t / f"{t}.html").exists()]
    if missing:
        print(f"WARNING: {len(missing)} cutouts have no page: {', '.join(missing[:10])}")
    print(f"Wrote {outfile} with {len(tags)} cutouts")
    return outfile


def main():
    parser = argparse.ArgumentParser(description="Build the index of the HAPY cutout pages.")
    parser.add_argument("--runroot", required=True,
                        help="Run directory containing cutouts/ and html/cutouts/")
    parser.add_argument("--results-table", required=True,
                        help="Merged results table with the science-ready and duplicate columns")
    parser.add_argument("--title", help="Page title. Default: the name of the run directory")
    args = parser.parse_args()

    runroot = Path(args.runroot).resolve()
    # adds REVIEW_PRIORITY and QC_TIER
    tab = prepare_analysis_table(read_results_table(args.results_table))
    build_index(runroot, tab, args.title or f"HAPY cutouts: {runroot.name}")


if __name__ == "__main__":
    main()
