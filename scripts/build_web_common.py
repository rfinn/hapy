import html as html_lib
from urllib.parse import quote

from astropy.io import fits
from matplotlib import pyplot as plt
import numpy as np
from astropy import wcs
import os

import numpy as np
from astropy.table import Table
from pathlib import Path

def any_flag(*flags):
    present = [f for f in flags if f is not None]
    if len(present) == 0:
        return None
    return any(bool(f) for f in present)

def read_results_row(results_file):
    """
    Read a per-cutout results ECSV file and return the first row.
    Returns None if the file is missing or unreadable.
    """
    results_file = Path(results_file)
    if not results_file.exists():
        return None
    try:
        tab = Table.read(results_file, format="ascii.ecsv")
        if len(tab) == 0:
            return None
        return tab[0]
    except Exception as e:
        print(f"WARNING: could not read results file {results_file}: {e}")
        return None


def find_results_file(cutout_dir, pattern="*-results.ecsv"):
    """
    Find the per-cutout results file in a cutout directory.
    Returns Path or None.
    """
    cutout_dir = Path(cutout_dir)
    matches = sorted(cutout_dir.glob(pattern))
    if len(matches) == 0:
        return None
    return matches[0]


def get_result(row, key, default=np.nan):
    """
    Safe accessor for a results-row entry.
    """
    if row is None:
        return default
    try:
        return row[key]
    except Exception:
        return default


def fmt_result(row, key, fmt="{:.2f}", default="--"):
    """
    Format a results value for HTML display.
    """
    val = get_result(row, key, np.nan)
    try:
        if np.isfinite(val):
            return fmt.format(val)
    except Exception:
        if isinstance(val, str) and len(val) > 0:
            return val
    return default


def status_cell(flag, with_text=False):
    """
    Return a colored status circle for HTML.

    green  = True
    red    = False
    yellow = missing / unknown
    """
    if flag is None:
        circle = '<span style="color:goldenrod; font-size:30px;">&#9679;</span>'
        text = " --"
    else:
        try:
            if bool(flag):
                circle = '<span style="color:green; font-size:30px;">&#9679;</span>'
                text = " OK"
            else:
                circle = '<span style="color:red; font-size:30px;">&#9679;</span>'
                text = " FAIL"
        except Exception:
            circle = '<span style="color:goldenrod; font-size:30px;">&#9679;</span>'
            text = " --"

    return circle + text if with_text else circle


def combined_flag(*flags):
    """
    Combine multiple pipeline flags into one summary flag.

    Returns:
      True  -> all present flags are True
      False -> at least one present flag is False
      None  -> all flags missing
    """
    present = [f for f in flags if f is not None]
    if len(present) == 0:
        return None
    return all(bool(f) for f in present)


def legacy_viewer_link(ra, dec, layer="ls-dr10", zoom=13):
    return f"https://www.legacysurvey.org/viewer?ra={ra:.4f}&dec={dec:.4f}&layer={layer}&zoom={zoom}"


def write_coadd_prop_table(html,filter,zp,fwhm_arcsec):
    html.write('<h3>Image Characteristics</h3>\n')
    html.write('<table>\n')
    html.write('<tr>')
    html.write('<th ">Filter</th>\n')
    html.write('<th ">ZP<br />mag</th>\n')
    html.write('<th ">PSF FWHM <br />arcsec</th>\n')
    html.write('</tr>\n')
    html.write('<tr><td>{}</td><td>{:.2f}</td><td>{:.2f}</td>\n'.format(filter,zp,fwhm_arcsec))
    html.write('</tr>\n')
    html.write('</table>\n')

def write_table(html,images=None,labels=None,images2=None,width="100%"):    
    html.write('<table width="90%"; table-layout: fixed>\n')
    html.write('<tr>')
    for l in labels:
        html.write('<th>{}</th>'.format(l))
    html.write('</tr></p>\n')        
    html.write('<tr>')
    for i in images:
        html.write(f'<td style="text-align: left;"><a href="{i}"><img src="{i}" alt="Missing file {i}" height="auto" width={width}></a></td>')
    html.write('</tr>\n')
    if images2 is not None:
        html.write('<tr>')
        for i in images2:
            html.write(f'<td style="text-align: left;"><a href="{i}"><img src="{i}" alt="Missing file {i}" height="auto" width={width}></a></td>')

        html.write('</tr>\n')            
    
    html.write('</table>\n')

def write_text_table(html,labels,data,data2=None, data3=None):    
    html.write('<table width="90%"; table-layout: fixed>\n')
    html.write('<tr>')
    for l in labels:
        html.write('<th>{}</th>'.format(l))
    html.write('</tr></p>\n')        
    html.write('<tr>')
    for d in data:
        html.write('<td>{}</td>'.format(d))
    html.write('</tr>\n')            
    if data2 is not None:
        html.write('<tr>')
        for d in data2:
            html.write('<td>{}</td>'.format(d))
        html.write('</tr>\n')            

    if data3 is not None:
        html.write('<tr>')
        for d in data3:
            html.write('<td>{}</td>'.format(d))
        html.write('</tr>\n')            
        
        
    html.write('</table>\n')

def get_galaxies_fov(imagename,RA,DEC):
    '''
    get the galaxies in the FOV  

    INPUT:
    * imagename
    * RA - array of RA values, like v.main['RA']
    * DEC - array of DEC values, like v.main['DEC']

    RETURNS:
    * imx, imy - RA and DEC, translated to image pixel coordinates
    * keepflag - boolean array, same length as RA and DEC
    * true for galaxies that fall within FOV of image

    '''
    # get image header
    header = fits.getheader(imagename)
    # define instance of wcs
    imwcs = wcs.WCS(header)

    # convert RA and DEC from catalog to pixels coordinates
    imx,imy = imwcs.wcs_world2pix(RA,DEC,1)

    # get image dimensions
    xmax = header['NAXIS1']
    ymax = header['NAXIS2']    

    # keep galaxies that fall within image boundary
    keepflag = (imx > 1) & (imx < xmax) & (imy > 1) & (imy < ymax)

    # should also check the weight image and remove galaxies with weight=0
    # this won't take care of images with partial exposures, but we can deal with that later...
    # TODO - how to handle images with partial exposures, meaning only part of galaxy is in FOV?
    if imagename.find('shifted.fits') > -1:
        weightimage = imagename.replace('-r-shifted.fits','-r.weight-shifted.fits')
    else:
        weightimage = imagename.replace('.fits','.weight.fits')
    if 'MOS' not in imagename:
        if os.path.exists(weightimage):
            print()
            print("cross checking object locations with weight image")
            print()
            whdu = fits.open(weightimage)
            # just check center position?
            int_imx = np.array(imx,'i')
            int_imy = np.array(imy,'i')        
            centerpixvals = whdu[0].data[int_imy[keepflag],int_imx[keepflag]]
            # weight image will have value > 0 if there is data there
            weightflag = centerpixvals > 0
            keepflag[keepflag] = keepflag[keepflag] & weightflag
    return imx, imy, keepflag

def plot_vf_gals(imx,imy,keepflag,cat,ax,galsize=120):
    ''' plot galaxies on the coadd png images

    INPUT:
    * imx, imy : pixel locations of the galaxies
    * keepflag : flag that tells which galaxies to plot
    * cat : vf main catalog, 
    * ax : plot axis

    OPTIONAL INPUT:
    * galsize : number or array, the size of the rectangle size; default is 120 pixels

    RETURNS:
    * Null
    '''
    gindex=np.arange(len(imx))[keepflag]
    galsizes = cat['radius']/.4*2

    for j in gindex:
        galsize = galsizes[j]
        rect= plt.Rectangle((imx[j]-galsize/2.,imy[j]-galsize/2.), galsize, galsize,fill=False, color='b',lw=2)
        ax.add_artist(rect)
        s='{}\n vr={:.0f}'.format(cat['VFID'][j],cat['vr'][j])
        plt.text(imx[j],imy[j]+galsize/2.,s,fontsize=10,clip_on=True,horizontalalignment='center',verticalalignment='bottom',bbox=dict(facecolor='c',alpha=.3))
        plt.text(imx[j],imy[j]-galsize/2.,cat['NEDname'][j],fontsize=10,clip_on=True,horizontalalignment='center',verticalalignment='top',bbox=dict(facecolor='c',alpha=.3))
        #if cat['COflag'][j]:
        #    size=galsize+10
        #    rect= plt.Rectangle((imx[j]-size/2.,imy[j]-size/2.), size, size,fill=False, color='g',lw=1.5)
        #    ax.add_artist(rect)
        if cat['COflag'][j]:
            size=galsize
            #rect= plt.Circle((ran-size/2.,decn-size/2.), size,fill=False, color='g')
            rect= plt.Circle((imx[j],imy[j]), size/2,fill=False, color='g',lw=1.5)
            ax.add_artist(rect)
        if cat['A100flag'][j]:
            size=galsize+20
            rect= plt.Rectangle((imx[j]-size/2.,imy[j]-size/2.), size, size,fill=False, color='c',lw=1)
            ax.add_artist(rect)
        #if cat['HAobsflag'][j]:
        #    size=galsize+2*.005
        #    rect= plt.Rectangle((imx[i]-size/2.,imy[j]-size/2.), size, size,fill=False, color='r')
        #    ax.add_artist(rect)
    pass


# ----------------------------------------------------------------------
# Helpers for the cutout inspection pages
# (build_web_cutouts.py and build_cutout_index.py)
# ----------------------------------------------------------------------

THUMB_RGB = "thumb-rgb.jpg"
THUMB_HA = "thumb-ha.jpg"

# pipeline steps shown on the pages: (label, column)
PIPELINE_STEPS = [
    ("PSF", "PSF_OK"),
    ("Mask", "MASK_OK"),
    ("Photometry", "PHOT_OK"),
    ("CS-gr photometry", "CSGR_PHOT_OK"),
    ("r profile", "R_PROFILE_OK"),
    ("Hα profile", "H_PROFILE_OK"),
    ("HAPY morphology", "HAPY_MORPH_OK"),
    ("Clumps CS-ZP", "HCL_OK"),
    ("Clumps CS-gr", "CSGR_HCL_OK"),
    ("Statmorph r", "R_SM_OK"),
    ("Statmorph Hα", "H_SM_OK"),
    ("GALFIT", "GAL_NC_OK"),
    ("GALFIT + PSF", "GAL_CV_OK"),
]

PAGE_CSS = """
:root{color-scheme:light;--ink:#14161a;--soft:#5b636b;--line:#d9dee1;--accent:#0b5d63;
--good:#1a7340;--warn:#8a5a00;--bad:#b3261e;--tint:#eef5f5}
*{box-sizing:border-box;min-width:0}
html{scroll-padding-top:64px}
body{margin:0;background:#fff;color:var(--ink);font:15px/1.45 system-ui,-apple-system,"Segoe UI",Helvetica,Arial,sans-serif}
a{color:var(--accent)}
img{max-width:100%;display:block}
main{max-width:1560px;margin:auto;padding:0 20px 60px}
h1{font-size:30px;line-height:1.1;margin:0}
h2{font-size:20px;margin:38px 0 10px;padding-top:12px;border-top:2px solid var(--ink)}
h3{font-size:15px;margin:18px 0 6px}
.soft{color:var(--soft)}
.bar{position:sticky;top:0;z-index:5;background:var(--accent);color:#fff;padding:9px 20px;display:flex;gap:6px 18px;flex-wrap:wrap;align-items:center}
.bar a{color:#fff;text-decoration:none}.bar a:hover{text-decoration:underline}
.bar .sp{flex:1}
.scroll{overflow-x:auto}
table{border-collapse:collapse;font-variant-numeric:tabular-nums}
th,td{padding:5px 12px 5px 0;text-align:left;border-bottom:1px solid var(--line);vertical-align:top}
th{font-weight:600;color:var(--soft);font-size:13px;vertical-align:bottom}
td.num,th.num{text-align:right}
tr.this td{background:var(--tint)}
.tag{display:inline-block;padding:1px 8px;border-radius:3px;font-size:13px;font-weight:600;border:1px solid currentColor;white-space:nowrap}
.good{color:var(--good)}.warn{color:var(--warn)}.bad{color:var(--bad)}
"""


def esc(value):
    """Escape a value for HTML."""
    return html_lib.escape(str(value), quote=True)


def url(*parts):
    """Relative link with each part quoted. Some tags contain + signs."""
    return "/".join(quote(str(p)) for p in parts)


def text(row, key, default=""):
    """A string value, with masked and empty values replaced by the default."""
    value = get_result(row, key, None)
    if value is None or value is np.ma.masked:
        return default
    value = str(value).strip()
    return default if value.lower() in ("", "--", "nan", "none", "masked") else value


def number(row, key):
    """A float, or NaN if the value is missing."""
    value = get_result(row, key, np.nan)
    if value is None or value is np.ma.masked:
        return np.nan
    try:
        return float(value)
    except (TypeError, ValueError):
        return np.nan


def flag(row, key):
    """True, False, or None if the value is missing."""
    value = get_result(row, key, None)
    if value is None or value is np.ma.masked:
        return None
    if isinstance(value, str):
        return {"true": True, "false": False}.get(value.strip().lower())
    try:
        return bool(value)
    except (TypeError, ValueError):
        return None


def fmt(value, spec=".2f", default="–"):
    """Format a number, or return the default if it is not finite."""
    return format(value, spec) if np.isfinite(value) else default


def science_problems(row):
    """
    The reasons an observation is not SCIENCE_READY, in words.

    These follow add_science_ready_columns() in hapy/utils/results_table.py.
    """
    problems = []
    use = text(row, "CATALOG_USE").upper()
    if use not in ("CLEAN", "USE"):
        problems.append(f"visual review is {use}" if use else "no visual review")
    if flag(row, "PHOT_OK") is not True:
        problems.append("photometry failed")
    if flag(row, "MASK_OK") is not True:
        problems.append("mask failed")
    if flag(row, "ELL0_MASK_WARN") or number(row, "MASKFRAC_GUESS_ELLIPSE") > 0.3:
        fraction = np.nanmax(
            [0, number(row, "MASKFRAC_GUESS_ELLIPSE"), number(row, "ELL0_MASKFRAC")]
        )
        problems.append(f"{100 * fraction:.0f}% of the galaxy is masked")
    if number(row, "CUTOUT_ELL0_MISSING_FRAC_MAX") > 0.3:
        missing = number(row, "CUTOUT_ELL0_MISSING_FRAC_MAX")
        problems.append(f"{100 * missing:.0f}% of the galaxy is off the image")
    if flag(row, "BRIGHT_STAR_FLAG"):
        problems.append("bright star nearby")
    if flag(row, "FILTER_WARNING"):
        problems.append(f"filter correction is {number(row, 'FILTER_CORRECTION'):.2f}")
    if flag(row, "BLANK_BOK_R_CORE"):
        problems.append("saturated r-band core")
    return problems


def science_cautions(row):
    """Warnings that do not change SCIENCE_READY, in words."""
    cautions = []
    if flag(row, "R_ZP_WARNING"):
        cautions.append("uncertain r zero point")
    if flag(row, "SCIENCE_READY") and flag(row, "HMORPH_READY") is False:
        cautions.append("filter correction too large for Hα morphology")
    if flag(row, "ELL_MISMATCH"):
        cautions.append("starting and final ellipses differ")
    if flag(row, "R_PROFILE_NONCENTRAL_PEAK"):
        cautions.append("r profile peaks away from the center")
    if text(row, "CSGR_H_R24_STATUS") == "limit":
        cautions.append("Hα flux is an upper limit")
    return cautions


def failed_steps(row):
    """Labels of the pipeline steps that did not succeed."""
    return [label for label, key in PIPELINE_STEPS if flag(row, key) is False]


def read_results_table(path):
    """Read the merged results table, adding the science-ready flags if needed."""
    tab = Table.read(path)
    if "SCIENCE_READY" not in tab.colnames:
        from hapy.utils.results_table import add_science_ready_columns
        tab = add_science_ready_columns(tab)
    return tab


def tag_index(tab):
    """Dictionary from TAG to row number."""
    return {str(t).strip(): i for i, t in enumerate(tab["TAG"])}


def science_badge(row):
    """Coloured label for SCIENCE_READY."""
    ready = flag(row, "SCIENCE_READY")
    if ready is None:
        return '<span class="tag soft">Not in results table</span>'
    if ready:
        return '<span class="tag good">Science ready</span>'
    return '<span class="tag bad">Not science ready</span>'
