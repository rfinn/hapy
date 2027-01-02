#!/usr/bin python 
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from scipy.stats import scoreatpercentile
import scipy.ndimage as ndi
import numpy as np
import os
import warnings
warnings.simplefilter("always", RuntimeWarning)
from pathlib import Path
import logging


try:
    from photutils import detect_threshold, detect_sources#, make_source_mask
except ImportError:
    from photutils.segmentation import detect_threshold, detect_sources#, make_source_mask

import astropy.units as u
from astropy.io import fits
from astropy.wcs import WCS
from astropy.table import Table, Column
from astropy.visualization import SqrtStretch
from astropy.visualization.mpl_normalize import ImageNormalize

from astropy.stats import sigma_clip, SigmaClip,sigma_clipped_stats
from astropy.visualization import simple_norm
from astropy.utils import lazyproperty
    
# changing to remove deprecated function source_properties
#from photutils import source_properties
from photutils.segmentation import SourceCatalog

try:
    from photutils import Background2D, MedianBackground
except ImportError:
    from photutils.background import Background2D, MedianBackground

try:
    from photutils import EllipticalAperture
    from photutils import aperture_photometry    
except ImportError:
    from photutils.aperture import EllipticalAperture
    from photutils.aperture import aperture_photometry
    
from photutils.utils import calc_total_error
from photutils.isophote import EllipseGeometry, Ellipse

from photutils.morphology import gini

from hapy.imagetools import imutils

from hapy.hatools import morphology as morph
from hapy.imagetools.plotting import display_image
from hapy.geometry.adapters import pa_ccw_north_deg_to_photutils_theta_rad
from hapy.io.schemas import PHOT_TABLE_SCHEMA


from hapy.ellipse.clumps import analyze_halpha_clumps, ClumpDetectionConfig
from hapy.ellipse.profile_summary import ring_radius


# This overwrites the photutils task
#from hapy.masktools.types import EllipseParams 
#import .adapters

## filter information
## from https://www.noao.edu/kpno/mosaic/filters/

translate_filter = {'ha4':'4'}

# TODONE:
# calculate central wavelength and width of these filters from new filter traces

# HDI are 4, 8,
#'ha4 s2k':(6615.45, 60.80)

# TODO - photometry should take the center wavelength and dwavelength from image header
# or pass into EllipsePhotometry
central_wavelength = {'4':6620.52,\
                          '8':6656.68,\
                          '12':6697.77,\
                          '16':6736.52,\
                          'ha4':6620.52,\
                          'ha8':6656.68,\
                          'ha12':6697.77,\
                          'ha16':6736.52,\
                          'ha4 H-alpha+4nm k1010':6620.52,\
                          'ha8 H-alpha+8nm k1011':6634.47,\
                          'ha12 H-alpha+12nm k1012':6671.64,\
                          'ha16 H-alpha+16nm k1013':6705.37,\
                          'r SDSS k1018':6292.28,\
                          'r Harris k1004':6525.5,                          
                          'HDI R':6404.63,\
                          'R':6513.5,\
                          'r':6292.28,\
                          'inthalpha':6568.,\
                          'intha6657':6657,\
                          'intr':6240,
                          } # angstrom
dwavelength = {'4':60.44,\
                   '8':59.88,\
                   '12':62.95,
                   '16':61.80,\
                   'ha4':60.44,\
                   'ha8':59.88,\
                   'ha12':62.95,\
                   'ha16':61.80,\
                   'ha4 H-alpha+4nm k1010':80.48,\
                   'Ha+4nm':80.48,\
                   'ha8 H-alpha+8nm k1011':81.33,\
                   'ha12 H-alpha+12nm k1012':82.53,\
                   'ha16 H-alpha+16nm k1013':80.77,\
                   'r SDSS k1018':1475.17,\
                   'R Harris k1004':1474.04,                   
                   'HDI R':1508.19,\
                   'R':1511.3,\
                   'r':1475.17,
                   'inthalpha':95.,\
                   'intha6657':80,\
                   'intr':1347,\
                   } # angstrom

# define colors - need this for plotting line and fill_between in the same color
mycolors = plt.rcParams['axes.prop_cycle'].by_key()['color']



def find_segment_center(
    image,
    segmap,
    label=None,
    mask=None,
    method="windowed",
    box_radius=5,
    use_only_positive=True,
    x0=None,
    y0=None,
    anchor_mode="peak",
):
    """
    Find a galaxy center within a segmentation region.

    Parameters
    ----------
    image : 2D ndarray
        Science image.
    segmap : 2D ndarray
        Boolean mask or integer-labeled segmentation map.
    label : int, optional
        Segment label to use if segmap is integer-valued.
        Ignored if segmap is already boolean.
    mask : 2D ndarray of bool, optional
        Bad-pixel mask, where True means ignore pixel.
    method : {'peak', 'weighted', 'windowed'}
        Centering method:
          - 'peak'     : brightest pixel in the segment
          - 'weighted' : flux-weighted centroid over whole segment
          - 'windowed' : weighted centroid in a local box
    box_radius : int
        Half-size of local box for method='windowed'.
    use_only_positive : bool
        If True, only use positive-flux pixels in weighted centroid.
    x0, y0 : float, optional
        Input anchor position in pixel coordinates. Used when
        anchor_mode='input' and method='windowed'.
    anchor_mode : {'peak', 'input'}
        Defines how the local window center is chosen for method='windowed':
          - 'peak'  : center local box on brightest pixel in the segment
          - 'input' : center local box on (x0, y0)

    Returns
    -------
    xc, yc : float
        Center coordinates in pixel units.
    info : dict
        Diagnostic information.
    """
    img = np.asarray(image, dtype=float)

    if segmap.dtype == bool:
        segmask = segmap.copy()
    else:
        if label is None:
            raise ValueError("label must be provided when segmap is not boolean")
        segmask = (segmap == label)

    if mask is not None:
        segmask = segmask & (~np.asarray(mask, dtype=bool))

    segmask = segmask & np.isfinite(img)

    if not np.any(segmask):
        raise ValueError("Segmentation region is empty after applying mask/finite cut")

    yy, xx = np.nonzero(segmask)
    vals = img[segmask]

    imax = np.argmax(vals)
    xpeak = float(xx[imax])
    ypeak = float(yy[imax])
    peak_flux = float(vals[imax])

    def weighted_centroid(xarr, yarr, fluxarr, fallback_x, fallback_y):
        w = np.asarray(fluxarr, dtype=float)

        if use_only_positive:
            good = w > 0
            xarr = xarr[good]
            yarr = yarr[good]
            w = w[good]

        if len(w) == 0 or np.sum(w) <= 0:
            return fallback_x, fallback_y, False

        xc = float(np.sum(xarr * w) / np.sum(w))
        yc = float(np.sum(yarr * w) / np.sum(w))
        return xc, yc, True

    if method == "peak":
        return xpeak, ypeak, {
            "method": "peak",
            "anchor_mode": "peak",
            "xpeak": xpeak,
            "ypeak": ypeak,
            "peak_flux": peak_flux,
            "npix": len(vals),
        }

    if method == "weighted":
        xc, yc, ok = weighted_centroid(
            xx.astype(float), yy.astype(float), vals, xpeak, ypeak
        )
        return xc, yc, {
            "method": "weighted",
            "anchor_mode": "global",
            "xpeak": xpeak,
            "ypeak": ypeak,
            "peak_flux": peak_flux,
            "npix": len(vals),
            "success": ok,
        }

    if method == "windowed":
        ny, nx = img.shape

        if anchor_mode == "peak":
            x_anchor = xpeak
            y_anchor = ypeak
        elif anchor_mode == "input":
            if x0 is None or y0 is None:
                raise ValueError("x0 and y0 must be provided when anchor_mode='input'")
            x_anchor = float(x0)
            y_anchor = float(y0)
        else:
            raise ValueError(f"Unknown anchor_mode: {anchor_mode}")

        x0_box = max(0, int(np.floor(x_anchor)) - box_radius)
        x1_box = min(nx, int(np.floor(x_anchor)) + box_radius + 1)
        y0_box = max(0, int(np.floor(y_anchor)) - box_radius)
        y1_box = min(ny, int(np.floor(y_anchor)) + box_radius + 1)

        local_seg = segmask[y0_box:y1_box, x0_box:x1_box]

        if not np.any(local_seg):
            fallback_x = x_anchor if anchor_mode == "input" else xpeak
            fallback_y = y_anchor if anchor_mode == "input" else ypeak
            fallback_name = "input" if anchor_mode == "input" else "peak"
            return fallback_x, fallback_y, {
                "method": "windowed",
                "anchor_mode": anchor_mode,
                "x_anchor": x_anchor,
                "y_anchor": y_anchor,
                "xpeak": xpeak,
                "ypeak": ypeak,
                "peak_flux": peak_flux,
                "npix": len(vals),
                "success": False,
                "fallback": fallback_name,
            }

        lyy, lxx = np.nonzero(local_seg)
        lxx = lxx.astype(float) + x0_box
        lyy = lyy.astype(float) + y0_box
        lvals = img[y0_box:y1_box, x0_box:x1_box][local_seg]

        fallback_x = x_anchor if anchor_mode == "input" else xpeak
        fallback_y = y_anchor if anchor_mode == "input" else ypeak

        xc, yc, ok = weighted_centroid(lxx, lyy, lvals, fallback_x, fallback_y)

        return xc, yc, {
            "method": "windowed",
            "anchor_mode": anchor_mode,
            "x_anchor": x_anchor,
            "y_anchor": y_anchor,
            "xpeak": xpeak,
            "ypeak": ypeak,
            "peak_flux": peak_flux,
            "npix": len(vals),
            "local_npix": len(lvals),
            "success": ok,
        }

    raise ValueError(f"Unknown method: {method}")


def _fraction_unmasked_pixels(cat, idx):
    """
    Return (n_total, n_unmasked, frac_unmasked) for the object's segment pixels.
    """
    label = cat.label[idx]
    seg = cat.segment[idx] == label
    #print(np.sum(seg), seg)
    npixels = np.sum(seg)
    
    # data_ma is a MaskedArray cutout; its mask marks excluded pixels
    masked = cat.data_ma[idx].mask
    
    #print(masked)
    testmask = np.ones_like(seg,'bool')
    testmask = np.array(masked, 'bool')
    nmasked = np.sum(seg & testmask)
    #print(f"DEBUG: npixels={npixels}, nmasked={nmasked}") 
        

    # plt.figure(figsize=(10,4))
    # plt.subplot(1,2,1)
    # display_image(cat.segment[idx],cmap='viridis')
    # plt.colorbar()
    # plt.subplot(1,2,2)
    # display_image(cat.data_ma[idx],cmap='viridis')
    # plt.savefig('debug_fraction_masked.png')
    n_total = int(np.sum(seg))
    n_unmasked = int(np.sum(seg & ~masked))
    frac_unmasked = (n_unmasked / n_total) if n_total > 0 else np.nan
    print("DEBUG: ",n_total, n_unmasked, frac_unmasked)
    return n_total, n_unmasked, frac_unmasked




def compute_sky_stats(data, mask=None):
    """
    Compute robust sky mean and RMS using sigma clipping.
    Ignores masked pixels if mask provided.
    """
    if mask is not None:
        good = mask == 0
        sample = data[good]
    else:
        sample = data

    mean, median, std = sigma_clipped_stats(
        sample,
        sigma=3.0,
        maxiters=5
    )

    return float(median), float(std)
def get_M20(catalog,objectIndex):
    """ 
    calculate M20 according to Lotz+2004 for central object only
    https://iopscience.iop.org/article/10.1086/421849/fulltext/  

    PARAMS:
    * catalog - this is a photutils.SourceCatalog
    * objectIndex - the object number in the catalog

    RETURNS:
    * M20

    NOTES:
    cat.data_ma = A 2D MaskedArray cutout from the data using the minimal bounding box of the source.
    cat.segment = A 2D ndarray cutout of the segmentation image using the minimal bounding box of the source.
    cat.cutout_centroid = The (x, y) coordinate, relative to the cutout data, of the centroid within the isophotal source segment.

    """
    # total second-order moment Mtot is the flux in each pixel fi multiplied by distance^2 of pixel to center,
    # summed over all pixels assigned to the segmentation map

    objNumber = catalog.label[objectIndex]

    # data_ma returns a 2D array with the unmasked values
    # using the min bounding box that fits the galaxy    
    dat = catalog.data_ma[objectIndex]

    # create flag for pixels associated with object in segmentation map
    segflag = catalog.segment[objectIndex] == objNumber

    # get the center coordinates of the object
    xc,yc = catalog.cutout_centroid[objectIndex]

    # can't make sense of moments that photutils includes in the catalog, so recalculating here
    ymax,xmax = catalog.data_ma[objectIndex].shape

    # create a meshgrid to represent pixels in segmentation
    X,Y = np.meshgrid(np.arange(xmax),np.arange(ymax))

    # calculate distance of each point from center of galaxy
    # this is for 2nd order moment
    distsq = (X-xc)**2 + (Y-yc)**2

    # second Moment total
    # segflag ensures that we are just counting the pixels assoc with object
    second_moment_tot = np.sum(dat[segflag]*distsq[segflag])

    ##
    # getting the second moment of 20% highest pixels
    ##

    # using https://github.com/vrodgom/statmorph/blob/master/statmorph/statmorph.py#L1430    
    # Calculate threshold pixel value
    # TODONE - update to fix M20
    sorted_pixelvals = np.sort(dat.flatten())
    flux_fraction = np.cumsum(sorted_pixelvals) / np.sum(sorted_pixelvals)
    sorted_pixelvals_20 = sorted_pixelvals[flux_fraction >= 0.8]

    threshold_brightest20 = sorted_pixelvals_20[0]

    #threshold_brightest20 = scoreatpercentile(dat[segflag].flatten(),80)

    # define flag for pixels that contain top 20% of total flux
    brightest20 = dat > threshold_brightest20

    # sum the second moment of brightest 20
    second_moment_20 = np.sum(dat[segflag & brightest20]*distsq[segflag & brightest20])

    # now calculate M20 as
    # M20 = log10(Sum_Mi/Mtot)

    M20 = np.log10(second_moment_20/second_moment_tot)

    return M20

def get_noise_in_aper(flux, area, gain, sky_noise=None):
    ''' calculate the noise in an area '''
    if sky_noise is not None:
        # if flux/pixel > n * sky_noise


        noise_source_e = np.sqrt(np.abs(flux)*gain)

        #noise_sky_e = self.sky_noise* np.sqrt(area) *self.gain
        # variance in sky = SUM_1^npix (sky_noise_per_pixel * gain)**2 = area * (skynoise * gain)**2
        # noise in sky = sqrt(area) * skynoise * gain
        noise_sky_e = sky_noise * np.sqrt(area) * gain

        noise_total_e = np.sqrt(noise_source_e**2 + noise_sky_e**2)
        noise_adu = noise_total_e/gain
    else:
        noise_adu = np.nan
    return noise_adu


def compute_annulus_snr(flux, prev_flux, area_unmasked, prev_area_unmasked, sky_noise, gain=1):
    """
    Compute annulus-based SNR metrics.

    Returns:
        dF, dA, snr_total, snr_per_pixel, snr_image_units
    """
    if prev_flux is None:
        dF = flux
        dA = area_unmasked
    else:
        dF = flux - prev_flux
        dA = area_unmasked - prev_area_unmasked

    if dA <= 0 or not np.isfinite(dA):
        return dF, dA, -np.inf, -np.inf, -np.inf

    ave_sb_adu = dF / dA
    noise_per_pixel_adu = np.sqrt((sky_noise * gain) ** 2 + gain * np.abs(ave_sb_adu)) / gain
    snr_per_pixel = ave_sb_adu / noise_per_pixel_adu if noise_per_pixel_adu > 0 else -np.inf

    sigma_ann = get_noise_in_aper(dF, dA, gain, sky_noise=sky_noise)
    snr_total = dF / sigma_ann if (sigma_ann is not None and np.isfinite(sigma_ann) and sigma_ann > 0) else -np.inf

    snr_image_units = ave_sb_adu / sky_noise if np.isfinite(sky_noise) and sky_noise > 0 else -np.inf

    return dF, dA, snr_total, snr_per_pixel, snr_image_units
def seeing_log_apertures(fwhm_pix, rmax, growth=0.1):
    """
    Semi-major axes of the photometry apertures, in pixels.

    The first aperture is at half the seeing FWHM. Each step is half the FWHM
    or ``growth`` times the current radius, whichever is larger, so rings are
    never much narrower than the seeing and a large galaxy needs only a few
    more apertures than a small one. There is no limit on the number: the
    apertures always continue to ``rmax``.
    """
    step_min = 0.5 * fwhm_pix
    apertures = []
    a = step_min
    while a < rmax:
        apertures.append(a)
        a += max(step_min, growth * a)
    return np.array(apertures, dtype=float)


def _get_fwhm_arcsec(header, pixel_scale=np.nan):
    """
    Return PSF FWHM in arcsec from FITS header.

    Priority:
    1. SEFWHM is assumed to already be in arcsec.
    2. FWHM is assumed to be in pixels and converted using pixel_scale.
    3. Return np.nan if unavailable or invalid.
    """

    # Try SEFWHM first: assumed arcsec
    val = header.get("SEFWHM", np.nan)

    try:
        val = float(val)
    except (TypeError, ValueError):
        val = np.nan

    if np.isfinite(val) and val > 0:
        return val

    # Fall back to FWHM: assumed pixels
    val = header.get("FWHM", np.nan)

    try:
        val = float(val)
    except (TypeError, ValueError):
        val = np.nan

    try:
        pixel_scale = float(pixel_scale)
    except (TypeError, ValueError):
        pixel_scale = np.nan

    if np.isfinite(val) and val > 0 and np.isfinite(pixel_scale) and pixel_scale > 0:
        return val * pixel_scale

    return np.nan

class EllipsePhotometry():
    '''
    class to run photometry routines on image

    INPUT
    * image         - primary image (this is usually rband)
    * image2        - image2 is designed to be the Halpha image, 
                      but it can be any second image whereby you define 
                      the ellipse geometry using image 1, and
                      measure the photometry on image 1 and image 2
    * mask          - mask to apply when measuring photometry.  
                      this is usually created from the r-band image
    * image_frame   - image frame for plotting inside a gui; like if this is called from halphamain
    * use_mpl       - use mpl for testing purposes, before integrating with pyqt gui
    * napertures    - number of apertures for measuring photmetry in. default is 20.
    * apertures     - list of apetures to use, instead of generating them automatically
    * image2_filter - this is used to calculate the flux levels in the second filter.  
                      this should be one of standard halpha filters in our dictionary 
                      ('4','inthalpha','intha6657').
    * mask2         - if mask2 is provided, mask2 will be applied to image2; else mask will be applied to image2.
    * filter_ratio  - ratio of flux in image2/image1
    * psf           - used by statmorph (not sure if this is the image or the image name)
    * psf_ha        - used by statmorph



    '''
    def __init__(self, image, image2 = None, mask = None, image_frame=None, use_mpl=False, napertures=80,apertures=None, image2_filter=None, mask2 = None, filter_ratio=None,psf=None,psf_ha=None,objra=None,objdec=None,fixcenter=False,logger=None,fileid=None,saturated=None):
        '''  inputs described above '''

        self.tag = image.replace('.fits','')
        self.image, self.header = fits.getdata(image, header=True)
        self.image_name = image

        try:
            self.magzp = float(self.header['PHOTZP'])
        except KeyError:
            warnings.warn(f"No PHOTZP keyword in image {image} header. \nAssuming ZP=22.5")
            self.magzp = 22.5
        # get image dimensions - will use this to determine the max sma to measure
        self.yimage_max, self.ximage_max = self.image.shape

        self.objra = objra
        self.objdec = objdec
        self.fixcenter = fixcenter

        # -- set up logging
        self.logger = logger if logger is not None else logging.getLogger(__name__)

        self.pixel_scale = imutils.get_pixel_scale(self.header)        
        # check to see if obj position is passed in - need to do this for off-center objects
        # and to unmask central elliptical region around object
        if (objra is not None): 
            # get wcs from mask image
            wcs = WCS(self.header)
            
            # get x and y coord of galaxy from (RA,DEC) using mask wcs
            self.xcenter,self.ycenter = wcs.wcs_world2pix(self.objra,self.objdec,0)
            self.xcenter_ra = self.xcenter
            self.ycenter_dec = self.ycenter            
            # convert sma to pixels using pixel scale from mask wcs
            #self.pixel_scale = wcs.pixel_scale_matrix[1][1]
            #self.objsma_pixels = self.objsma/(self.pixel_scale*3600)
        #print(f"DEBUG inside EllipsePhotometry: xc={self.xcenter:.1f},yc={self.ycenter:.1f},\nra={self.objra:.6f},dec={self.objdec:.6f}")
        # image 2 is designed to be the Halpha image, but it can be any second
        # image whereby you define the ellipse geometry using image 1, and
        # measure the photometry on image 1 and image 2
        #
        # self.image2_flag is True is image2 is provided
        if image2 is not None:
            print("running in two image mode")
            self.image2_name = image2
            self.image2,self.header2 = fits.getdata(image2, header=True)
            self.image2_flag = True

            try:
                self.magzp2 = float(self.header2['PHOTZP'])
            except KeyError:
                warnings.warn(f"No PHOTZP keyword in image {image2} header. \nAssuming ZP=22.5")
                self.magzp2 = 22.5
            self.gain2 = float(self.header2.get("GAIN",1))
            self.mask2 = mask2
        else:
            self.image2_flag = False
            self.image2 = None
            self.image2_name = None
            self.header2 = None
            self.magzp2 = np.nan
            self.gain2 = 1
            self.mask2 = mask2
        self.image2_filter = image2_filter
        self.filter_ratio = filter_ratio

        self.fileid = fileid #None
        # will use the gain to calculate the noise in the image
        try:
            self.gain = self.header['GAIN']
        except KeyError:
            print("WARNING: no GAIN keyword in header. Setting gain=1")
            self.gain = 1.
        self.psf = psf
        self.psf_ha = psf_ha

        if self.psf is not None:
            self.psf_data = fits.getdata(self.psf)
        if self.psf_ha is not None:
            self.hpsf_data = fits.getdata(self.psf_ha)
        # the mask should identify all pixels in the cutout image that are not
        # associated with the target galaxy
        # these will be ignored when defining the shape of the ellipse and when measuring the photometry
        #
        # self.mask_flag is True if a mask is provided

        ###########################################
        #-------       MASK BLOCK         -------#
        ###########################################        
        if mask is not None:
            self.mask_image, self.mask_header = fits.getdata(mask, header=True)
            self.mask_flag = True

            # True = bad pixel
            self.boolmask = np.asarray(self.mask_image, dtype=bool)

            self.masked_image = np.ma.array(self.image, mask=self.boolmask)

            self.image_for_ellipse = np.array(self.image, dtype=float, copy=True)
            self.image_for_ellipse[self.boolmask] = np.nan

            if self.image2_flag:
                if self.mask2 is not None:
                    mask2_image = fits.getdata(mask2)
                    self.boolmask2 = np.asarray(mask2_image, dtype=bool)
                else:
                    self.boolmask2 = self.boolmask
                self.masked_image2 = np.ma.array(self.image2, mask=self.boolmask2)
                self.image2_for_ellipse = np.array(self.image2, dtype=float, copy=True)
                self.image2_for_ellipse[self.boolmask2] = np.nan
        else:
            print('not using a mask')
            self.mask_flag = False
            self.mask_image = None
            self.mask_header = None
            self.boolmask = None

            self.masked_image = self.image
            self.image_for_ellipse = np.asarray(self.image, dtype=float)

            if self.image2_flag:
                self.masked_image2 = self.image2
                self.image2_for_ellipse = np.asarray(self.image2, dtype=float)
        
        # Pixels flagged as saturated or bleed are kept separate from the object
        # mask. Their r values are too low but still useful, so the r-band
        # measurements include them, as lower limits. In the continuum-subtracted
        # image they leave false Halpha, so measure_mask keeps them out of the
        # image2 flux, Gini, M20 and clumps.
        self.satmask = None
        self.satmask_r = None
        self.satmask_h = None
        self.measure_mask = self.boolmask
        if saturated is not None:
            satdata = fits.getdata(saturated).astype(int)
            satmask = satdata > 0
            if satmask.shape != self.image.shape:
                raise ValueError(
                    f"{saturated} has shape {satmask.shape}, but the image has {self.image.shape}"
                )
            if np.any(satmask):
                self.satmask = satmask
                self.satmask_r = (satdata & 1) > 0
                self.satmask_h = (satdata & 2) > 0
                if self.boolmask is None:
                    self.measure_mask = satmask
                else:
                    self.measure_mask = self.boolmask | satmask

        # image frame for plotting inside a gui
        # like if this is called from halphamain.py
        self.image_frame = image_frame

        # alternatively, for plotting with matplotlib
        # use this if running this code as the main program
        self.use_mpl = use_mpl
        self.napertures = napertures
        # assuming a typical fwhm

        # Get PSF FWHM estimates in arcsec.
        # SEFWHM is assumed to be in arcsec.
        # FWHM is assumed to be in pixels and converted using pixel_scale.

        self.fwhm = _get_fwhm_arcsec(self.header, self.pixel_scale)

        # Always define fwhm2, even if there is no second image
        self.fwhm2 = np.nan

        if self.image2_flag:
            self.fwhm2 = _get_fwhm_arcsec(self.header2, self.pixel_scale)

        # Get maximum valid FWHM in arcsec
        _fwhm_values = np.array([self.fwhm, self.fwhm2], dtype=float)
        _good = np.isfinite(_fwhm_values) & (_fwhm_values > 0)

        if np.any(_good):
            self.fwhm_max_arcsec = np.max(_fwhm_values[_good])
        else:
            self.fwhm_max_arcsec = np.nan

            

    def run_two_image_phot(self,write1=False):
        ''' 
        batch all of the functions that we run for the gui, including:

        self.detect_objects()
        self.find_central_object()
        self.get_ellipse_guess()
        self.measure_phot()
        self.calc_sb()
        self.convert_units()
        self.get_image2_gini()
        self.get_asymmetry()
        self.write_phot_tables()
        self.write_phot_fits_tables()
        self.get_sky_noise()
        '''

        self.measure_sky()
        # we subtract the sky in each cutout already in get_cutouts.py
        #self.subtract_sky()
        
        #print("detect objects")
        self.detect_objects()
        #print("find central")        
        self.find_central_object() 
        #print("find ellipse guess")               
        self.get_ellipse_guess()
        #print("get frac masked pixels")                
        self.set_guess_ellipse_mask_metrics()
        #print("measure phot")                
        self.measure_phot()
   
        self.calc_sb()
 
        self.write_phot_fits_table2_simple()
        #self.get_sky_noise()

    
    def run_for_gui(self,runStatmorphFlag=True, subtract_sky=True):
        ''' 
        batch all of the functions that we run for the gui, including:

        self.detect_objects()
        self.find_central_object()
        self.get_ellipse_guess()
        self.measure_phot()
        self.calc_sb()
        self.convert_units()
        self.get_image2_gini()
        self.get_asymmetry()
        self.write_phot_tables()
        self.write_phot_fits_tables()
        self.get_sky_noise()
        '''

        print("measure sky")
        self.measure_sky()

        # we subtract the sky in get_cutouts already - don't redo

        # 2026-06-12 HAPY run:
        # now I have an issue where the cutouts have a negative sky value,
        # presumably b/c sky in r-band cutout is not zero.
        # going to put this back in to see if it helps
        if subtract_sky:
            print("subtract sky")
            
            self.subtract_sky()
        
        print("detect objects")
        self.detect_objects()
        self.save_segmentation_png()
        print("find central")        
        self.find_central_object() 
        print("find ellipse guess")               
        self.get_ellipse_guess()

        print("finding center of flux")
        #self.find_peak_flux_center()
        self.choose_best_flux_center()
        print("fit central ellipse") 
        self.fit_central_ellipse()
        
        print("get frac masked pixels")
        self.set_guess_ellipse_mask_metrics()        
        print("measure phot")                
        self.measure_phot()
        print("get M20")                
        self.get_all_M20()

        #self.get_all_frac_masked_pixels()
        print("calc sb")         
        self.calc_sb()
        print("convert units")                
        self.convert_units()
        print("get asym")        
        self.get_image2_detected_gini()
        try:
            self.get_asymmetry()
        except:
            warnings.warn(f"{self.tag}: problem measuring asymmetry")
            self.asym = np.nan
            self.asym_err = np.nan
            self.asym2 = np.nan
            self.asym2_err = np.nan
        #self.run_statmorph()

        self.get_sky_noise()
        print("writing tables")
        #self.write_phot_tables()
        self.write_phot_fits_tables()


        print()
        print("finished with photutils")
        print()
        #if self.use_mpl:
        #    self.draw_phot_results_mpl()
        #else:
        #    self.draw_phot_results()

    def run_statmorph_supervisor(self):
        #self.run_statmorph(save_figs=True)
        try:
            print("running statmorph - please be patient...")
            self.run_statmorph(save_figs=True)
            print()
            self.statmorph_flag = True
            #print("statmorph flag = ",self.statmorph_flag)            
        except:
            self.statmorph_flag = False            
            print("WARNING: problem running statmorph")
            #print("statmorph flag = ",self.statmorph_flag)

    def run_with_galfit_ellipse(self, xc,yc,BA=1,THETA=0):
        '''
        replicating run_for_gui(), but taking input ellipse geometry from galfit

        '''
        self.measure_sky()

        # we subtract the sky in get_cutouts
        #self.subtract_sky()
        self.detect_objects()
        self.find_central_object()
        self.get_ellipse_guess()

        ### RESET ELLIPSE GEOMETRY USING GALFIT VALUES
        self.xcenter = float(xc)
        self.ycenter = float(yc)
        self.position = (self.xcenter, self.ycenter)
        # leave sma as it is defined in get_ellipse_guess
        # so that we measure photometry over the same approximate region
        # in practice this could be different areas if the ellipticity is very different
        # self.sma = r

        # need to reset b to be consistent with galfit ellipticity
        BA = float(BA)
        THETA = float(THETA)
        #print('THETA inside phot wrapper',THETA, BA)
        self.b = BA*self.sma
        self.eps = 1 - BA

        # THETA is galfit version - convert to photutils
        self.theta = pa_deg_ccw_from_north_to_photutils_theta_rad(THETA)

        # replace sith 
        # EllipticalAperture gives rotation angle in radians from +x axis, CCW
        self.aperture = EllipticalAperture(self.position, self.sma, self.b, theta=self.theta)
        # EllipseGeometry using angle in radians, CCW from +x axis
        self.guess = EllipseGeometry(x0=self.xcenter,y0=self.ycenter,sma=self.sma,eps = self.eps, pa = self.theta)

        ### AND NOW BACK TO OUR REGULAR PROGRAMMING
        #print('measuring phot')
        self.measure_phot()
        #print('measuring phot')
        self.calc_sb()
        #print('measuring converting units')
        self.convert_units()
        #print('writing table')
        #self.get_image2_gini()
        try:
            self.get_asymmetry()
        except:
            print("\nWARNING: problem calculating asymmetry, probably b/c image is rectangular...")
            self.asym = -99
            self.asym_err = -99
            self.asym2 = -99
            self.asym2_err = -99
            print()
        self.write_phot_fits_tables(prefix='GAL')
        #if self.use_mpl:
        #    self.draw_phot_results_mpl()
        #else:
        #    self.draw_phot_results()

    def measure_sky(self):
        skymean, skymedian, skystd = imutils.calculate_background_photutils(self.image)

        self.sky_mean = skymean
        self.sky = skymedian
        self.sky_noise = skystd

        print(f"DEBUG: photutils sky_noise = {self.sky_noise:.3f}")

        if self.image2 is not None:
            skymean, skymedian, skystd = imutils.calculate_background_photutils(self.image2)

            self.sky_mean2 = skymean
            self.sky2 = skymedian
            self.sky_noise2 = skystd
            print(f"DEBUG: photutils sky_noise2 = {self.sky_noise2:.3f}")            

    def subtract_sky(self):
        print(f"DEBUG: subtracting {self.sky:.2e} from image1")
        self.image -= self.sky
        if self.image2 is not None:
            print(f"DEBUG: subtracting {self.sky2:.2e} from image2")
            self.image2 -= self.sky2

        #TODO add this into image header
    def detect_objects(self, snrcut=2.5,npixels=10):
        ''' 
        run photutils detect_sources to find objects in fov.  
        you can specify the snrcut, and only pixels above this value will be counted.
        
        this also measures the sky noise as the mean of the threshold image

        had set the snrcut to 10, but this is too high and I am just getting the central pixels in some galaxies.
        '''               
        if self.mask_flag:
            #if np.isfinite(self.sky_noise):
            #    self.threshold = float(snrcut*self.sky_noise)
            #else:
            #    self.threshold = detect_threshold(self.image, nsigma=snrcut,mask=self.boolmask)
            #print(f"DEBUG in detect_object, skynoise={self.sky_noise:.3f}, threshold=
            self.threshold = detect_threshold(self.image, nsigma=snrcut,mask=self.boolmask)
            self.segmentation = detect_sources(self.image, self.threshold, npixels=npixels, mask=self.boolmask)

            # 
            #from photutils.segmentation import deblend_sources
            #self.segment_map2 = deblend_sources(self.image, self.segmentation, 10)
                                   
            #self.cat = source_properties(self.image, self.segmentation, mask=self.boolmask)
            self.cat = SourceCatalog(self.image, self.segmentation, mask=self.boolmask)
            if self.image2 is not None:
                # measure halpha properties using same segmentation image
                self.cat2 = SourceCatalog(self.image2, self.segmentation, mask=self.measure_mask)
        else:
            if np.isfinite(self.sky_noise):
                self.threshold = self.sky_noise
            else:
            
                self.threshold = detect_threshold(self.image, nsigma=snrcut)
            self.segmentation = detect_sources(self.image, self.threshold, npixels=npixels)
            #self.cat = source_properties(self.image, self.segmentation)
            self.cat = SourceCatalog(self.image, self.segmentation)
            if self.image2 is not None:
                # measure halpha properties using same segmentation image
                self.cat2 = SourceCatalog(self.image2, self.segmentation, mask=self.measure_mask)
        #print(f"DEBUG: self.threshold={self.threshold}")
    def save_segmentation_png(self):
        """ save photutils segmentation image """
        outname = self.image_name.replace(".fits","-phot-segmentation.png")
        plt.figure()
        #plt.subplot(1,2,1)
        plt.imshow(self.segmentation,origin="lower")
        plt.colorbar()
        #plt.subplot(1,2,2)
        #plt.imshow(self.segment_map2,origin="lower")
        #plt.colorbar()
        plt.savefig(outname)

        outname = self.image_name.replace(".fits","-phot-segmentation.fits")
        fits.writeto(outname,data=self.segmentation, header=self.header,overwrite=True)
        #outname = self.image_name.replace(".fits","-phot-segmentation2.fits")
        #fits.writeto(outname,data=self.segment_map2, header=self.header,overwrite=True)        
        
    def detect_objectsv2(self, snrcut=1.5,npixels=10):
        ''' 
        run photutils detect_sources to find objects in fov.  
        you can specify the snrcut, and only pixels above this value will be counted.
        
        this also measures the sky noise as the mean of the threshold image
        '''
        # this is not right, because the mask does not include the galaxy
        # updating based on photutils documentation
        # https://photutils.readthedocs.io/en/stable/background.html
        
        # get a rough background estimate
        sigma_clip = SigmaClip(sigma=3.0, maxiters=10)
        if self.mask_flag:
            threshold = detect_threshold(self.image, nsigma=snrcut,sigclip_sigma=3.0, mask=self.boolmask)
        else:
            threshold = detect_threshold(self.image, nsigma=snrcut,sigclip_sigma=3.0)

        segmentation = detect_sources(self.image, threshold, npixels=npixels)


        # make an object mask, expanding the area using a circular footprint
        #mask = make_source_mask(data,nsigma=3,npixels=5,dilate_size=5)
        #mask = make_source_mask(self.image,1.5,10,dilate_size=11)        
        try:
            from photutils import make_source_mask
            mask = make_source_mask(self.image,1.5,10,dilate_size=11)
        except ImportError:
            mask = segmentation.make_source_mask(self.image,1.5,10,dilate_size=11)
        #plt.figure()
        #plt.imshow(mask,origin="lower")
        mean, median, std = sigma_clipped_stats(self.image, sigma=3.0, mask=mask)
        self.sky = mean
        self.sky_noise = std
        self.image -= self.sky

        if self.image2 is not None:
            # measure halpha properties using same segmentation image
            mean, median, std = sigma_clipped_stats(self.image2, sigma=3.0, mask=mask)            
            #self.cat2 = SourceCatalog(self.image2, self.segmentation, mask=self.boolmask)
            self.sky2 = mean
            self.sky_noise2 = std

            # subtract sky
            self.image2 -= self.sky2
        
        
        # now make a new segmentation image based on the new noise estimate
        # default is 1.5*std
        #self.segmentation = detect_sources(self.image, snrcut*std, npixels=npixels)


        # subtract the sky, again...
        #print("\nsky value = ",self.sky)
        #self.image -= self.sky

        ##
        # old code
        ##


        if self.mask_flag:
            self.threshold = detect_threshold(self.image, nsigma=snrcut,mask=self.boolmask)
            self.segmentation = detect_sources(self.image, self.threshold, npixels=npixels, mask=self.boolmask)
            #self.cat = source_properties(self.image, self.segmentation, mask=self.boolmask)
            self.cat = SourceCatalog(self.image, self.segmentation, mask=self.boolmask)
            if self.image2 is not None:
                # measure halpha properties using same segmentation image
                self.cat2 = SourceCatalog(self.image2, self.segmentation, mask=self.boolmask)
        else:
            self.threshold = detect_threshold(self.image, nsigma=snrcut)
            self.segmentation = detect_sources(self.image, self.threshold, npixels=npixels)
            #self.cat = source_properties(self.image, self.segmentation)
            self.cat = SourceCatalog(self.image, self.segmentation)
            if self.image2 is not None:
                # measure halpha properties using same segmentation image
                self.cat2 = SourceCatalog(self.image2, self.segmentation, mask=self.boolmask)
        
        #self.threshold = detect_threshold(self.image, nsigma=snrcut,mask=self.boolmask)
        #self.segmentation = detect_sources(self.image, self.threshold, npixels=npixels, mask=self.boolmask)
        #self.cat = source_properties(self.image, self.segmentation, mask=self.boolmask)
        #self.cat = SourceCatalog(self.image, self.segmentation, mask=self.boolmask)
        
    def detect_objects_old(self, snrcut=1.5,npixels=11):
        ''' 
        run photutils detect_sources to find objects in fov.  
        you can specify the snrcut, and only pixels above this value will be counted.
        
        this also measures the sky noise as the mean of the threshold image
        '''

        if self.mask_flag:
            self.threshold = detect_threshold(self.image, nsigma=snrcut,mask=self.boolmask)
            self.segmentation = detect_sources(self.image, self.threshold, npixels=npixels, mask=self.boolmask)
            #self.cat = source_properties(self.image, self.segmentation, mask=self.boolmask)
            self.cat = SourceCatalog(self.image, self.segmentation, mask=self.boolmask)
            if self.image2 is not None:
                # measure halpha properties using same segmentation image
                self.cat2 = SourceCatalog(self.image2, self.segmentation, mask=self.boolmask)
        else:
            self.threshold = detect_threshold(self.image, nsigma=snrcut)
            self.segmentation = detect_sources(self.image, self.threshold, npixels=npixels)
            #self.cat = source_properties(self.image, self.segmentation)
            self.cat = SourceCatalog(self.image, self.segmentation)
            if self.image2 is not None:
                # measure halpha properties using same segmentation image
                self.cat2 = SourceCatalog(self.image2, self.segmentation, mask=self.boolmask)
            
        # get average sky noise per pixel
        # threshold is the sky noise at the snrcut level, so need to divide by this
        self.sky_noise = np.mean(self.threshold)/snrcut


    def get_saturated_core(self):
        """
        Summarize the saturated pixels that belong to the target galaxy.

        Returns
        -------
        npix_r, npix_h : int
            Pixels flagged in the r-band and narrowband images.
        flux2_erg : float
            Flux that image2 holds in those pixels. The image2 measurements
            leave it out. NaN when a narrowband pixel is flagged, because the
            sum is then not an upper limit.
        """
        if self.satmask is None:
            return 0, 0, 0.0

        in_galaxy = self.segmentation.data == self.cat.label[self.objectIndex]
        if self.boolmask is not None:
            in_galaxy = in_galaxy & ~self.boolmask

        npix_r = int(np.sum(in_galaxy & self.satmask_r))
        npix_h = int(np.sum(in_galaxy & self.satmask_h))

        flux2_erg = np.nan
        if self.image2 is not None and npix_h == 0:
            core = in_galaxy & self.satmask & np.isfinite(self.image2)
            flux2_erg = float(self.uconversion2 * np.sum(self.image2[core]))
        return npix_r, npix_h, flux2_erg

    def get_all_M20(self):
        # as a kludge, I am going to set all objects' M20 equal to this value
        # in the end, I will only keep the value for the central object...
        myM20 = get_M20(self.cat,self.objectIndex)
        M20 = morph.m20_from_sourcecatalog(self.cat, self.objectIndex)
        print(f"comparing myM20={myM20:.3f} vs chatgptM20={M20:.3f}")
        allM20 = M20*np.ones(len(self.cat))
        self.cat.add_extra_property('M20',allM20)
        self.M20_1 = M20

        # repeat for image2 if it's included
        if self.image2 is not None:
            #M20 = get_M20(self.cat2,self.objectIndex)
            M20 = morph.m20_from_sourcecatalog(self.cat2, self.objectIndex)            
            allM20 = M20*np.ones(len(self.cat))
            self.cat2.add_extra_property('M20',allM20)
            self.M20_2 = M20
            
    def get_all_frac_masked_pixels(self):
        # as a kludge, I am going to set all objects' masked fraction equal to this value
        # in the end, I will only keep the value for the central object...
        ntotal,nunmasked,frac_unmasked = _fraction_unmasked_pixels(self.cat,self.objectIndex)
        frac_masked = 1.0 - frac_unmasked
        allfmasked = frac_masked*np.ones(len(self.cat))
        self.cat.add_extra_property('MASKEDFRAC',allfmasked)

        
        self.masked_fraction = frac_masked
        self.pixel_area = ntotal
        self.masked_pixel_area = ntotal - nunmasked
        print("DEBUG: masked_fraction = ",self.masked_fraction)
    def get_sky_noise(self):
        '''
        * get the noise in image1 and image2 
        * noise is stored as SKYERR in image header
          - units of sky noise are erg/s/cm^2/arcsec^2
        '''

        # I already calculate this in detect_objects
        # get sky noise for image 1
        #if self.mask_flag:
        #    threshold = detect_threshold(self.image, nsigma=1,mask=self.boolmask)
        #else:
        #    threshold = detect_threshold(self.image, nsigma=snrcut)

        # add sky noise to image 1 header

        if not hasattr(self, "sky_noise"):
            self.sky_noise = np.nan
        if not hasattr(self, "sky"):
            self.sky = np.nan
        if not hasattr(self, "sky_noise2"):
            self.sky_noise2 = np.nan
        if not hasattr(self, "sky2"):
            self.sky2 = np.nan

        #print("DEBUG uconv1,uconv2,pixscale:", self.uconversion1, self.uconversion2, self.pixel_scale)
        #print("DEBUG sky_noise ADU:", self.sky_noise, self.sky_noise2)
        
        sky_noise_erg = self.sky_noise*self.uconversion1/self.pixel_scale**2

        print('r sky noise = ',sky_noise_erg)
        try:
            self.header.set('PHOT_SKY','{:.3e}'.format(self.sky),'sky in ADU')
        except AttributeError:
            print("Warning, self.sky not found, setting to zero")
            self.sky = 0
        self.header.set('SKYSTD','{:.3e}'.format(self.sky_noise),'sky noise in ADU')        
        self.header.set('SKYERR','{:.3e}'.format(sky_noise_erg),'sky noise in erg/s/cm^2/arcsec^2')
        # save files
        fits.writeto(self.image_name,self.image,header=self.header,overwrite=True)
        self.im1_skynoise = sky_noise_erg
        # get sky noise for image 2
        if self.image2 is not None and np.isfinite(self.sky_noise2):
            try:
                sky_noise_erg2 = self.sky_noise2*self.uconversion2/self.pixel_scale**2
                self.header2.set('PHOT_SKY','{:.3e}'.format(self.sky2),'sky in ADU')
                self.header2.set('SKYSTD','{:.3e}'.format(self.sky_noise2),'sky noise in ADU')        
                self.header2.set('SKYERR','{:.3e}'.format(sky_noise_erg2),'sky noise in erg/s/cm^2/arcsec^2')
                fits.writeto(self.image2_name,self.image2,header=self.header2,overwrite=True)
            
            except AttributeError:
                print("Warning, self.sky not found, setting to zero")
                self.sky2 = 0
                self.sky_noise2 = 0
                sky_noise_erg2 = 0
            

            self.im2_skynoise = sky_noise_erg2
            print('ha sky noise = ',sky_noise_erg2)

    def find_central_object(self):
        ''' 
        find the central object in the image and get its objid in segmentation image.
        object is stored as self.objectIndex
        '''

        # TODONE - need to be able to handle objects that are not at the center - should have option to pass in RA/DEC and then do like in maskwrapper
        if self.objra is not None:
            #print()
            print("getting object position from RA and DEC")
            #print()
            xc = self.xcenter_ra
            yc = self.ycenter_dec
        else:
            ydim,xdim = self.image.shape
            xc = xdim/2
            yc = ydim/2            
        distance = np.sqrt((np.ma.array(self.cat.xcentroid) - xc)**2 + (np.ma.array(self.cat.ycentroid) - yc)**2)        
        #distance = np.sqrt((self.cat.xcentroid.value - xdim/2.)**2 + (self.cat.ycentroid.value - ydim/2.)**2)
        # save object ID as the row in table with source that is closest to center

        # check to see if len(distance) is > 1

        if len(distance) > 1:
            try:
                self.objectIndex = np.arange(len(distance))[(distance == min(distance))][0]
            except IndexError:
                print("another $#@$# version change???",np.arange(len(distance))[(distance == min(distance))],len(distance))
                print('x vars: ',self.cat.xcentroid, xc)
                print('y vars: ', self.cat.ycentroid, yc)                
                print(self.cat)
                sys.exit()
        else:
            self.objectIndex = 0
            print("WARNING: only one object in the SourceCatalog!",distance)
        #print(self.objectIndex)
        if self.image2 is not None:
            self.objectIndex2 = self.objectIndex
        #     # the object index in cat 2 is not necessarily the same
        #     # not sure if this is something I changed or if this has always been the case...
            
        #     distance = np.sqrt((np.ma.array(self.cat2.xcentroid) - xc)**2 + (np.ma.array(self.cat2.ycentroid) - yc)**2)        
        #     # save object ID as the row in table with source that is closest to center
        #     self.objectIndex2 = np.arange(len(distance))[(distance == min(distance))][0]


        if self.objra is not None:
            # check that distance of this object is not far from the original position
            xcat = self.cat.xcentroid[self.objectIndex]
            ycat = self.cat.ycentroid[self.objectIndex]

            offset = np.sqrt((xcat-self.xcenter_ra)**2 + (ycat-self.ycenter_dec)**2)
            if offset > 100:
                print()
                print("Hold the horses - something is not right!!!")
            

            #print("")            
            #print(f"comparing xcenter {xcat:.1f} and from ra {self.xcenter_ra:.1f}")
            #print(f"comparing ycenter {ycat:.1f} and from dec {self.ycenter_dec:.1f}")
            #print()



    def run_statmorph(self, save_figs = True):
        try:
            from hapy.hatools.morphology import run_statmorph_for_photometry
        except ImportError as e:
            raise RuntimeError("statmorph not installed; install extras to run morphology") from e

        object_label = int(self.cat.label[self.objectIndex])
        mask = (self.mask_image > 0) if self.mask_image is not None else None

        stem1 = str(Path(self.image_name).with_suffix(""))
        stem2 = str(Path(self.image2_name).with_suffix("")) if self.image2_name else None

        # using higher snr segmentation map for statmorph
        # same seg map we use for calculating hapy_gini
        if self.r_gini_mask is None:
            self.r_gini_mask, self.r_gini_seg, self.r_gini_threshold = self.build_rband_gini_mask(snrcut=2.5, npixels=10)
        seg_for_statmorph = self.r_gini_mask.astype(int)
        res = run_statmorph_for_photometry(
            image=self.image,
            segmentation_data=seg_for_statmorph,
            object_label=1,
            gain=float(self.gain),
            mask=mask,
            mask2=self.measure_mask,
            psf=getattr(self, "psf_data", None),
            image2=self.image2 if self.image2_flag else None,
            psf2=getattr(self, "hpsf_data", None),
            make_fig=save_figs,
            make_diag=True,
            diag_outfile=f"{stem1}-statmorph-diag.pdf",
        )

        self.morph = res.morph_r
        self.morph2 = res.morph_img2

        #print("res.fig_r is None?", res.fig_r is None)
        #print("res.fig_img2 is None?", res.fig_img2 is None)

        if save_figs and res.fig_r is not None:
            out1 = f"{stem1}-statmorph-r.pdf"
            print("Saving:", out1)
            res.fig_r.savefig(out1)

        if save_figs and res.fig_img2 is not None and stem2 is not None:
            out2 = f"{stem2}-statmorph-ha.pdf"
            print("Saving:", out2)
            res.fig_img2.savefig(out2)



            
    def get_image2_detected_gini(self, snrcut=1.5):
        """
        Calculate Gini coefficient for image2 using pixels that are associated
        with the r-band object ID and are detected in image2.
        """
        thismask = self.measure_mask

        self.threshold2 = None
        self.segmentation2 = None
        self.gini_pixels = None
        self.gini2 = np.nan

        if self.image2 is None:
            return

        finite = np.isfinite(self.image2)
        usable = finite if thismask is None else (finite & (~thismask))
        if np.sum(usable) == 0:
            return

        self.threshold2 = detect_threshold(self.image2, nsigma=snrcut, mask=thismask)
        self.segmentation2 = detect_sources(
            self.image2,
            self.threshold2,
            npixels=10,
            mask=thismask,
        )

    
         # No Halpha detections
        if self.segmentation2 is None:
            return

        r_label = self.cat.label[self.objectIndex]

        self.gini_pixels = (
            (self.segmentation.data == r_label) &
            (self.segmentation2.data > 0) &
            finite
        )

        if thismask is not None:
            self.gini_pixels &= (~thismask)

        if np.sum(self.gini_pixels) == 0:
            self.gini_pixels = None
            return

        vals = self.image2[self.gini_pixels]

        if vals.size == 0:
            self.gini_pixels = None
            return

        self.gini2 = gini(vals)
    

    def build_rband_gini_mask(self, snrcut=2.5, npixels=10,threshold=None):
        obj_label = int(self.cat.label[self.objectIndex])
        base_mask = self.segmentation.data == obj_label

        if self.mask_flag:
            if threshold is None:
                threshold = detect_threshold(self.image, nsigma=snrcut, mask=self.boolmask)
            seg = detect_sources(self.image, threshold, npixels=npixels, mask=self.boolmask)
        else:
            if threshold is None:
                threshold = detect_threshold(self.image, nsigma=snrcut)
            seg = detect_sources(self.image, threshold, npixels=npixels)

        if seg is None:
            return base_mask, None, threshold

        labels = seg.data[base_mask]
        labels = labels[labels > 0]

        if labels.size == 0:
            # fallback to original mask if stricter segmap misses the target
            return base_mask, seg, threshold

        keep_label = np.bincount(labels).argmax()
        gini_mask = seg.data == keep_label

        return gini_mask, seg, threshold


    def run_hapy_morphology(self, nsigma=3.0, npixels=10, save_diag=True, RSKY_SIGMA_FLOOR_SB=None, HSKY_SIGMA_FLOOR_SB=None):
        """
        Compute custom HAPY morphology metrics.

        Definition of HAPY_MORPH_OK:
            True only if both the R-band and Halpha morphology quantities
            are computed successfully.

        HAPY_MORPH_FLAG bit meanings:
            1  = invalid or empty r-band morphology mask
            2  = no Halpha image available
            4  = no Halpha pixels above threshold inside r-mask
            8  = invalid/non-finite core morphology metric
            16 = exception during HAPY morphology calculation
        """
        from hapy.hatools.morphology import (
            HapyMorphology,
            compute_gini,
            compute_m20,
            compute_flux_centroid,
            compute_asymmetry,
            compute_second_moment_metrics,
            plot_hapy_morphology_diagnostic,
        )

        # Create dataclass and keep a handle on self
        morph = HapyMorphology()
        self.hapy_morph = morph

        # Backward-compatible attributes: initialize everything explicitly
        self.HAPY_MORPH_OK = False
        self.HAPY_MORPH_FLAG = 0

        self.R_HAPY_GINI = np.nan
        self.H_HAPY_GINI = np.nan
        self.R_HAPY_M20 = np.nan
        self.H_HAPY_M20 = np.nan
        self.R_HAPY_ASYM = np.nan
        self.H_HAPY_ASYM = np.nan
        self.R_HAPY_ASYM_ERR = np.nan
        self.H_HAPY_ASYM_ERR = np.nan
        self.R_HAPY_ASYM_XC = np.nan
        self.R_HAPY_ASYM_YC = np.nan        
        self.R_HAPY_MTOT = np.nan
        self.H_HAPY_MTOT = np.nan
        self.R_HAPY_M20SUM = np.nan
        self.H_HAPY_M20SUM = np.nan
        self.R_HAPY_NPIX = 0
        self.H_HAPY_NPIX = 0
        self.H_HAPY_FILLFRAC = np.nan
        self.R_HAPY_SNP_ALL = np.nan
        self.H_HAPY_SNP_DET = np.nan
        self.H_HAPY_SNP_ALL = np.nan
        self.R_HAPY_XC = np.nan
        self.R_HAPY_YC = np.nan

        self.R_HAPY_FLUX_SEG = np.nan
        self.R_HAPY_MTOT2 = np.nan
        self.R_HAPY_RMOM = np.nan

        self.H_HAPY_FLUX_SEG = np.nan
        self.H_HAPY_MTOT2 = np.nan
        self.H_HAPY_RMOM = np.nan
        

        self.R_HAPY_ASYM_XC = np.nan
        self.R_HAPY_ASYM_YC = np.nan

        self.r_gini_mask = None
        self.r_gini_seg = None
        self.r_gini_threshold = np.nan
        self.ha_gini_threshold = np.nan
        self.ha_gini_image = None
        self.hapy_ha_detect = None

        try:
            # -------------------------------------------------
            # Build the r-band morphology mask / segmentation
            # -------------------------------------------------

            r_sigma_sky_cgs = getattr(self, "im1_skynoise", None)
        
            if (RSKY_SIGMA_FLOOR_SB is not None) and (r_sigma_sky_cgs is not None):
                #r_sky_noise_sb = r_sigma_sky_cgs * self.uconversion1 / self.pixel_scale**2
                r_sigma_used_sb = max(r_sigma_sky_cgs, RSKY_SIGMA_FLOOR_SB)
                r_sigma_used_adu = r_sigma_used_sb * self.pixel_scale**2 / self.uconversion1
                self.r_gini_mask, self.r_gini_seg, self.r_gini_threshold = self.build_rband_gini_mask(
                    snrcut=nsigma, npixels=npixels, threshold=nsigma*r_sigma_used_adu
                    )
            
            else:
            

                self.r_gini_mask, self.r_gini_seg, self.r_gini_threshold = self.build_rband_gini_mask(
                    snrcut=nsigma, npixels=npixels
                )

            morph.r_mask = self.r_gini_mask
            morph.r_seg = self.r_gini_seg
            morph.r_threshold = self.r_gini_threshold

            rmask = np.asarray(self.r_gini_mask, dtype=bool) if self.r_gini_mask is not None else None
            if rmask is None or np.sum(rmask) == 0:
                self.HAPY_MORPH_FLAG |= 1
                morph.flag = self.HAPY_MORPH_FLAG
                morph.note = "Invalid or empty r-band morphology mask"
                return

            # -------------------------------------------------
            # R-band metrics
            # -------------------------------------------------
            self.R_HAPY_NPIX = int(np.sum(rmask))
            morph.r_npix = self.R_HAPY_NPIX

            rvals = np.array(self.image[rmask], dtype=float)
            self.R_HAPY_GINI = compute_gini(rvals, allow_negative=False)
            morph.r_gini = self.R_HAPY_GINI

            r_sigma_sky = getattr(self, "sky_noise", None)
            morph.r_sigma_sky = r_sigma_sky if r_sigma_sky is not None else np.nan
            if r_sigma_sky is not None and np.isfinite(r_sigma_sky) and r_sigma_sky > 0:
                rvals_pos = np.clip(rvals, 0, None)
                good = np.isfinite(rvals_pos)
                if np.any(good):
                    self.R_HAPY_SNP_ALL = float(np.nanmean(rvals_pos[good] / r_sigma_sky))
            morph.r_snp_all = self.R_HAPY_SNP_ALL

            # -- use the same xcenter_flux and ycenter_flux from fit_center_ellipse
            # xc_r, yc_r = compute_flux_centroid(self.image, rmask)
            xc_r, yc_r = self.xcenter_flux, self.ycenter_flux
            self.R_HAPY_XC = xc_r
            self.R_HAPY_YC = yc_r
            print(f"DEBUG in photometry, from compute_flux_centroid:\n \tR_HAPY_XC,YC={self.R_HAPY_XC},{self.R_HAPY_YC}")
            morph.xc = xc_r
            morph.yc = yc_r

            self.R_HAPY_M20, self.R_HAPY_MTOT, self.R_HAPY_M20SUM = compute_m20(
                self.image, rmask, xc=xc_r, yc=yc_r
            )
            morph.r_m20 = self.R_HAPY_M20
            morph.r_mtot = self.R_HAPY_MTOT
            morph.r_m20sum = self.R_HAPY_M20SUM

            self.R_HAPY_FLUX_SEG, self.R_HAPY_MTOT2, self.R_HAPY_RMOM, _, _ = compute_second_moment_metrics(
                self.image, rmask, xc=xc_r, yc=yc_r
            )

            morph.r_flux_seg = self.R_HAPY_FLUX_SEG
            morph.r_mtot2 = self.R_HAPY_MTOT2
            morph.r_rmom = self.R_HAPY_RMOM


            
            self.R_HAPY_ASYM, self.R_HAPY_ASYM_ERR, self.R_HAPY_ASYM_CENTER, self.R_HAPY_ASYM_GRID = compute_asymmetry(
                self.image, rmask, xc=xc_r, yc=yc_r, search_radius=1, step=1.0
            )
            
            morph.r_asym = self.R_HAPY_ASYM
            morph.r_asym_err = self.R_HAPY_ASYM_ERR
            morph.r_asym_center = self.R_HAPY_ASYM_CENTER
            morph.r_asym_grid = self.R_HAPY_ASYM_GRID
            self.R_HAPY_ASYM_YC = self.R_HAPY_ASYM_CENTER[0]
            self.R_HAPY_ASYM_XC = self.R_HAPY_ASYM_CENTER[1]
            print(f"DEBUG in photometry, R_HAPY_ASYM, XC, YC ={self.R_HAPY_ASYM}, {self.R_HAPY_ASYM_XC}, {self.R_HAPY_ASYM_YC}, {self.R_HAPY_ASYM_CENTER}")
            # -------------------------------------------------
            # Halpha availability
            # -------------------------------------------------
            if not getattr(self, "image2_flag", False) or self.image2 is None:
                self.HAPY_MORPH_FLAG |= 2
                morph.flag = self.HAPY_MORPH_FLAG
                morph.note = "No Halpha image available"
                self.HAPY_MORPH_OK = False
                morph.ok = False
                return

            # -------------------------------------------------
            # Halpha threshold / sky noise
            # -------------------------------------------------
            h_sigma_sky_cgs = getattr(self, "im2_skynoise", None)
        
            if (HSKY_SIGMA_FLOOR_SB is not None) and (h_sigma_sky_cgs is not None):
                h_sigma_used_sb = max(h_sigma_sky_cgs, HSKY_SIGMA_FLOOR_SB)
                sigma_sky = h_sigma_used_sb * self.pixel_scale**2 / self.uconversion2
            else:
                sigma_sky = getattr(self, "sky_noise2", None)
                if sigma_sky is None:
                    sigma_sky = getattr(self, "sky2", None)

            morph.h_sigma_sky = sigma_sky if sigma_sky is not None else np.nan

            if sigma_sky is None or not np.isfinite(sigma_sky) or sigma_sky <= 0:
                self.HAPY_MORPH_FLAG |= 8
                morph.flag = self.HAPY_MORPH_FLAG
                morph.note = "Invalid Halpha sky noise"
                self.HAPY_MORPH_OK = False
                morph.ok = False
                return

            # TODO change this to a fixed, physical threshold, or something less sensitive to SNR
            threshold = nsigma * sigma_sky
            self.ha_gini_threshold = threshold
            morph.h_threshold = threshold

            # -------------------------------------------------
            # Halpha mask, SNP, Gini image
            # -------------------------------------------------
            hmask = rmask if self.satmask is None else (rmask & ~self.satmask)
            if np.sum(hmask) == 0:
                self.HAPY_MORPH_FLAG |= 1
                morph.flag = self.HAPY_MORPH_FLAG
                morph.note = "No unsaturated pixels for Halpha morphology"
                self.HAPY_MORPH_OK = False
                morph.ok = False
                return
            hvals = np.array(self.image2[hmask], dtype=float)
            det_mask_1d = np.isfinite(hvals) & (hvals >= threshold)

            self.hapy_ha_detect = np.zeros_like(self.image2, dtype=bool)
            self.hapy_ha_detect[hmask] = det_mask_1d
            morph.h_detect_mask = self.hapy_ha_detect

            self.H_HAPY_NPIX = int(np.sum(det_mask_1d))
            morph.h_npix = self.H_HAPY_NPIX

            self.H_HAPY_FILLFRAC = (
                self.H_HAPY_NPIX / int(np.sum(hmask))
            )
            morph.h_fillfrac = self.H_HAPY_FILLFRAC

            if self.H_HAPY_NPIX == 0:
                self.HAPY_MORPH_FLAG |= 4

            hsnr = np.array(hvals / sigma_sky, dtype=float)
            if np.any(det_mask_1d):
                self.H_HAPY_SNP_DET = float(np.nanmean(hsnr[det_mask_1d]))
            morph.h_snp_det = self.H_HAPY_SNP_DET

            hsnr_all = np.array(hsnr, copy=True)
            hsnr_all[~det_mask_1d] = 0.0
            if hsnr_all.size > 0:
                self.H_HAPY_SNP_ALL = float(np.nanmean(hsnr_all))
            morph.h_snp_all = self.H_HAPY_SNP_ALL

            hvals_for_morph = np.array(hvals, copy=True)
            hvals_for_morph[~det_mask_1d] = 0.0

            self.ha_gini_image = np.full_like(self.image2, np.nan, dtype=float)
            self.ha_gini_image[hmask] = hvals_for_morph
            morph.h_gini_image = self.ha_gini_image

            # -------------------------------------------------
            # Halpha metrics
            # -------------------------------------------------
            self.H_HAPY_GINI = compute_gini(hvals_for_morph, allow_negative=False)
            morph.h_gini = self.H_HAPY_GINI

            ha_morph_image = np.zeros_like(self.image2, dtype=float)
            ha_morph_image[hmask] = hvals_for_morph

            self.H_HAPY_M20, self.H_HAPY_MTOT, self.H_HAPY_M20SUM = compute_m20(
                ha_morph_image, hmask, xc=xc_r, yc=yc_r
            )
            morph.h_m20 = self.H_HAPY_M20
            morph.h_mtot = self.H_HAPY_MTOT
            morph.h_m20sum = self.H_HAPY_M20SUM

            self.H_HAPY_FLUX_SEG, self.H_HAPY_MTOT2, self.H_HAPY_RMOM, _, _ = compute_second_moment_metrics(
                ha_morph_image, hmask, xc=xc_r, yc=yc_r
            )

            morph.h_flux_seg = self.H_HAPY_FLUX_SEG
            morph.h_mtot2 = self.H_HAPY_MTOT2
            morph.h_rmom = self.H_HAPY_RMOM


            self.H_HAPY_ASYM, self.H_HAPY_ASYM_ERR, self.H_HAPY_ASYM_CENTER, self.H_HAPY_ASYM_GRID = compute_asymmetry(
                ha_morph_image, hmask, xc=xc_r, yc=yc_r, search_radius=1, step=1.0
            )
            print(f"DEBUG in photometry, H_HAPY_ASYM={self.H_HAPY_ASYM}")            
            morph.h_asym = self.H_HAPY_ASYM
            morph.h_asym_err = self.H_HAPY_ASYM_ERR
            morph.h_asym_center = self.H_HAPY_ASYM_CENTER
            morph.h_asym_grid = self.H_HAPY_ASYM_GRID

            # -------------------------------------------------
            # Validate core morphology metrics
            # -------------------------------------------------

            core_r_ok = bool(
                np.isfinite(self.R_HAPY_GINI) and
                np.isfinite(self.R_HAPY_M20) and
                np.isfinite(self.R_HAPY_ASYM)
            )

            core_h_ok = bool(
                np.isfinite(self.H_HAPY_GINI) and
                np.isfinite(self.H_HAPY_M20) and
                np.isfinite(self.H_HAPY_ASYM)
            )


            #core_r_ok = np.isfinite(self.R_HAPY_GINI) and np.isfinite(self.R_HAPY_M20) and np.isfinite(self.R_HAPY_ASYM)
            #core_h_ok = np.isfinite(self.H_HAPY_GINI) and np.isfinite(self.H_HAPY_M20) and np.isfinite(self.H_HAPY_ASYM)

            if not core_r_ok:
                self.HAPY_MORPH_FLAG |= 8

            # Halpha is considered successfully calculated even if there are no
            # detections above threshold, provided the metrics are finite.
            # but metrics are set to np.nan if there are no pixels above the threshold
            if (self.H_HAPY_NPIX > 0) and not core_h_ok:
                self.HAPY_MORPH_FLAG |= 8

            # -------------------------------------------------
            # Final OK logic
            # -------------------------------------------------
            fatal_bits = self.HAPY_MORPH_FLAG & (1 | 2 | 8 | 16)

            self.HAPY_MORPH_OK = bool(
                core_r_ok and
                (fatal_bits == 0) and
                (
                    core_h_ok or ((self.HAPY_MORPH_FLAG & 4) != 0)
                )
            )



            morph.ok = self.HAPY_MORPH_OK
            morph.flag = self.HAPY_MORPH_FLAG

            # -------------------------------------------------
            # Mirror key values back into dataclass
            # -------------------------------------------------
            morph.r_gini = self.R_HAPY_GINI
            morph.h_gini = self.H_HAPY_GINI
            morph.r_m20 = self.R_HAPY_M20
            morph.h_m20 = self.H_HAPY_M20
            morph.r_asym = self.R_HAPY_ASYM
            morph.h_asym = self.H_HAPY_ASYM
            morph.r_asym_err = self.R_HAPY_ASYM_ERR
            morph.h_asym_err = self.H_HAPY_ASYM_ERR
            morph.r_mtot = self.R_HAPY_MTOT
            morph.h_mtot = self.H_HAPY_MTOT
            morph.r_m20sum = self.R_HAPY_M20SUM
            morph.h_m20sum = self.H_HAPY_M20SUM
            morph.r_npix = self.R_HAPY_NPIX
            morph.h_npix = self.H_HAPY_NPIX
            morph.h_fillfrac = self.H_HAPY_FILLFRAC
            morph.r_snp_all = self.R_HAPY_SNP_ALL
            morph.h_snp_det = self.H_HAPY_SNP_DET
            morph.h_snp_all = self.H_HAPY_SNP_ALL

            # -------------------------------------------------
            # Backward-compatible aliases on self
            # -------------------------------------------------
            self.HAPY_MORPH_OK = morph.ok
            self.HAPY_MORPH_FLAG = morph.flag

            # -------------------------------------------------
            # Diagnostic figure
            # -------------------------------------------------
            if save_diag:
                try:
                    if self.fileid is None:
                        morph.diag_outfile = f"{self.image_name.split('.fits')[0]}-hapy-morphology-diag.png"
                    else:
                        morph.diag_outfile = f"{self.image_name.split('.fits')[0]}-{self.fileid}-hapy-morphology-diag.png"
                    morph.diag_fig = plot_hapy_morphology_diagnostic(
                        r_image=self.image,
                        ha_image=self.image2,
                        morph=morph,
                        outfile=morph.diag_outfile,
                        show=False,
                        dpi=150,
                    )
                    
                except Exception as e:
                    print("WARNING: Plotting failure should not invalidate the measurements ",e)
                    pass

        except Exception:
            self.HAPY_MORPH_FLAG |= 16
            self.HAPY_MORPH_OK = False
            morph.flag = self.HAPY_MORPH_FLAG
            morph.ok = self.HAPY_MORPH_OK
            raise

    def measure_halpha_clumps(
        self,
        hdata=None,
        error=None,
        mask=None,
        wcs=None,
        output_dir=None,
        basename=None,
        config=None,
        prefix="HCL_",
        overwrite=True,
        update_results=True,
    ):
        """
        Detect and measure individual H-alpha clumps within the central
        galaxy's R-band segmentation footprint.

        This is a thin wrapper around hapy.ellipse.clumps.analyze_halpha_clumps.
        It keeps the clump-analysis logic out of photometry.py while allowing
        run_analysis.py to trigger the measurement through EllipsePhotometry.

        Parameters
        ----------
        hdata : ndarray or None
            H-alpha image to analyze. If None, this method tries to use common
            HAPY H-alpha image attributes.

        error : ndarray or None
            Optional H-alpha uncertainty image.

        mask : ndarray or None
            Optional bad-pixel/object mask. True means masked.

        wcs : astropy.wcs.WCS or None
            Optional WCS.

        output_dir : str, Path, or None
            Directory for saved clump products.

        basename : str or None
            Base filename for saved clump products.

        config : ClumpDetectionConfig or None
            Clump detection configuration.

        prefix : str
            Prefix for summary columns stored in the HAPY results.

        overwrite : bool
            Whether to overwrite existing clump products.

        update_results : bool
            If True, add clump summary quantities to self.results if available.

        Returns
        -------
        result : ClumpAnalysisResult
            Dataclass containing the clump SourceCatalog, table, segmentation map,
            masks, and summary quantities.
        """

        if config is None:
            config = ClumpDetectionConfig()

        # ------------------------------------------------------------
        # Required existing HAPY state
        # ------------------------------------------------------------
        if not hasattr(self, "segmentation") or self.segmentation is None:
            raise RuntimeError(
                "R-band segmentation image self.segm is not available. "
                "Run detect_objects() before measure_halpha_clumps()."
            )

        if not hasattr(self, "objectIndex") or self.objectIndex is None:
            raise RuntimeError(
                "Central galaxy object index self.objectIndex is not available. "
                "Run detect_objects() before measure_halpha_clumps()."
            )

        # ------------------------------------------------------------
        # Get H-alpha image data array if not explicitly provided.
        # For the initial clump analysis, use the CS-ZP H-alpha image.
        # In EllipsePhotometry this is self.image2.
        # ------------------------------------------------------------
        if hdata is None:
            hdata = getattr(self, "image2", None)

        if hdata is None:
            raise RuntimeError(
                "No H-alpha image data array was provided. "
                "Expected self.image2 to contain the CS-ZP H-alpha image."
            )


        # ------------------------------------------------------------
        # Optional defaults from the EllipsePhotometry object
        # ------------------------------------------------------------
        if error is None:
            for attr in [
                "herror",
                "haerror",
                "halpha_error",
                "error2",
            ]:
                if hasattr(self, attr):
                    candidate = getattr(self, attr)
                    if candidate is not None:
                        error = candidate
                        break

        # if mask is None:
        #     for attr in [
        #         "mask",
        #         "object_mask",
        #         "badmask",
        #         "bad_mask",
        #     ]:
        #         if hasattr(self, attr):
        #             candidate = getattr(self, attr)
        #             if candidate is not None:
        #                 mask = candidate
        #                 break
        mask = None

        # ------------------------------------------------------------
        # Bad-pixel mask for H-alpha clump analysis.
        # Convention:
        #   True  = bad/masked pixel
        #   False = usable pixel
        # ------------------------------------------------------------
        bad_pixel_mask = None

        if hasattr(self, "boolmask2") and self.boolmask2 is not None:
            bad_pixel_mask = self.boolmask2
        elif hasattr(self, "boolmask") and self.boolmask is not None:
            bad_pixel_mask = self.boolmask

        if self.satmask is not None:
            bad_pixel_mask = (
                self.satmask if bad_pixel_mask is None else (bad_pixel_mask | self.satmask)
            )
    
        
        if wcs is None:
            for attr in [
                "wcs",
                "hwcs",
                "halpha_wcs",
                "wcs2",
            ]:
                if hasattr(self, attr):
                    candidate = getattr(self, attr)
                    if candidate is not None:
                        wcs = candidate
                        break

        if output_dir is None:
            for attr in [
                "outdir",
                "output_dir",
                "plotdir",
                "dirname",
            ]:
                if hasattr(self, attr):
                    candidate = getattr(self, attr)
                    if candidate is not None:
                        output_dir = candidate
                        break

        if basename is None:
            for attr in [
                "galname",
                "prefix",
                "basename",
                "objname",
                "name",
            ]:
                if hasattr(self, attr):
                    candidate = getattr(self, attr)
                    if candidate is not None:
                        basename = str(candidate)
                        break

        # If we cannot infer a basename, use a generic one.
        # This avoids crashing during notebook testing.
        if basename is None:
            basename = "hapy"


        # print("DEBUG EllipsePhotometry segmentation")
        # print("  self.objectIndex =", self.objectIndex)
        # print("  self.segmentation shape =", self.segmentation.shape)
        # print("  self.segmentation unique =", np.unique(self.segmentation)[:20])
        # print("  self.segmentation sum =", np.sum(self.segmentation))

        # if hasattr(self, "cat"):
        #     print("DEBUG cat")
        #     print("  cat labels first 20 =", self.cat.labels[:20])

        #     for attr in ["segment_img", "segment_image", "segm", "_segment_img"]:
        #         if hasattr(self.cat, attr):
        #             x = getattr(self.cat, attr)
        #             print(attr, type(x), getattr(x, "shape", None))
        #             if hasattr(x, "data"):
        #                 print("  unique =", np.unique(x.data)[:20])
        # ------------------------------------------------------------
        # Run the clump analysis
        # ------------------------------------------------------------

        # ------------------------------------------------------------
        # Get adopted galaxy center for clump offset measurements.
        # Prefer the standard center, but fall back to the best-fit center
        # if available. If neither is available, clump analysis still runs,
        # but offset/radius summary quantities remain NaN.
        # ------------------------------------------------------------
        xc = None
        yc = None

        if (
            hasattr(self, "xcenter")
            and hasattr(self, "ycenter")
            and self.xcenter is not None
            and self.ycenter is not None
        ):
            xc = self.xcenter
            yc = self.ycenter

        elif (
            hasattr(self, "xcenter_best")
            and hasattr(self, "ycenter_best")
            and self.xcenter_best is not None
            and self.ycenter_best is not None
        ):
            xc = self.xcenter_best
            yc = self.ycenter_best

        self.clump_xcenter = xc
        self.clump_ycenter = yc


        # ------------------------------------------------------------
        # Nuclear radius for clump analysis.
        #
        # Nuclear clumps are defined as clumps whose centroids lie within
        # one H-alpha seeing FWHM of the adopted galaxy center.
        # ------------------------------------------------------------


        # nuclear_radius_pix = None

        # if (
        #     hasattr(self, "fwhm")
        #     and self.fwhm is not None
        #     and np.isfinite(self.fwhm)
        #     and hasattr(self, "pixel_scale")
        #     and self.pixel_scale is not None
        #     and np.isfinite(self.pixel_scale)
        #     and self.pixel_scale > 0
        # ):
        #     nuclear_radius_pix = (
        #         float(config.nuclear_radius_fwhm)
        #         * float(self.fwhm)
        #         / float(self.pixel_scale)
        #     )
        
        # nuclear_radius_fwhm = 1.5
        # nuclear_radius_pix = nuclear_radius_fwhm * self.fwhm_max_arcsec / self.pixel_scale


        
        if np.isfinite(self.fwhm_max_arcsec) and self.fwhm_max_arcsec > 0:
            nuclear_radius_pix = float(config.nuclear_radius_fwhm) * self.fwhm_max_arcsec / self.pixel_scale
        else:
            nuclear_radius_pix = np.nan

        pixel_scale = self.pixel_scale

    
        
        result = analyze_halpha_clumps(
            hdata=hdata,
            rsegm=self.segmentation,
            object_index=self.cat.labels[self.objectIndex],
            error=error,
            mask=bad_pixel_mask,
            wcs=wcs,
            xcenter=xc,
            ycenter=yc,
            nuclear_radius_pix=nuclear_radius_pix,
            config=config,
            output_dir=output_dir,
            basename=basename,
            overwrite=overwrite,
        )

        # Keep full result attached to the object for interactive inspection.
        self.clumps = result
        self.clump_catalog = result.catalog
        self.clump_table = result.table
        self.clump_summary = result.summary
        self.clump_segm = result.segm
        self.clump_peak_table = getattr(result, "peak_table", None)
        self.clump_point_source_table = getattr(result, "point_source_table", None)

        # ------------------------------------------------------------
        # Add summary quantities to the HAPY result dictionary/table if present.
        # This is intentionally conservative because I do not know the exact
        # result container name in your current photometry.py.
        # ------------------------------------------------------------
        clump_columns = result.to_hapy_columns(prefix=prefix)
        self.clump_columns = clump_columns

        if update_results:
            if hasattr(self, "results") and isinstance(self.results, dict):
                self.results.update(clump_columns)

            elif hasattr(self, "photdict") and isinstance(self.photdict, dict):
                self.photdict.update(clump_columns)

            elif hasattr(self, "output") and isinstance(self.output, dict):
                self.output.update(clump_columns)

        return result

        
    def get_asymmetry(self):
        '''
        * goal is to measure the assymetry of the galaxy about its center
        * going to measure asymmetry from pixels in the segmentation image only, so

        '''
        # TODO - need to be able to handle images that are not square
        
        # for pixels in segmentation image of central object
        # (can't figure out a way to do this without looping
        # calculate delta_x and delta_y from centroid

        self.object_pixels = self.segmentation.data == self.cat.label[self.objectIndex]

        #xc = self.cat.xcentroid[self.objectIndex].value
        #yc = self.cat.ycentroid[self.objectIndex].value
        xc = self.cat.xcentroid[self.objectIndex]
        yc = self.cat.ycentroid[self.objectIndex]
        row,col = np.where(self.object_pixels)

        grid_size = 3
        sum_diff = np.zeros((grid_size,grid_size),'f')
        source_sum = np.zeros((grid_size,grid_size),'f')
        for dxc in np.arange(int(-1*(grid_size/2)),int(grid_size/2)+1):
            for dyc in np.arange(int(-1*(grid_size/2)),int(grid_size/2)+1):
                drow = np.array((row-(yc+dyc)),'i')
                dcol = np.array((col-(xc+dxc)),'i')
                row2 = np.array(((yc+dyc) -1*drow),'i')
                col2 = np.array(((xc+dxc) -1*dcol),'i')
                sum_diff[dyc,dxc] = np.sum(np.abs(self.masked_image[row,col] - self.masked_image[row2,col2]))
                # divide by the sum of the original pixel values for object
                source_sum[dyc,dxc] = np.sum(self.image[self.object_pixels])
        asym = sum_diff/source_sum
        #print(asym)
        self.asym = np.min(asym)
        self.asym_err = np.std(asym)
        r,c = np.where(asym == np.min(asym))
        self.asym_center = np.array([r+yc,c+xc])

        print('asymmetry = {:.3f}+/-{:.3f}'.format(self.asym,self.asym_err))
        
        if self.image2_flag:
            print("getting asym for image2")
            # using the same segmentation image at for r-band
            # is this the correct thing to do?  does segmentation2.data need to be > 0?
            self.object_pixels2 = (self.segmentation.data == self.cat.label[self.objectIndex]) #& (self.segmentation2.data > 0.)

            #xc = self.cat.xcentroid[self.objectIndex].value
            #yc = self.cat.ycentroid[self.objectIndex].value

            # using the r-band centroid
            xc = self.cat.xcentroid[self.objectIndex]
            yc = self.cat.ycentroid[self.objectIndex]
            row,col = np.where(self.object_pixels2)
            sum_diff = np.zeros((grid_size,grid_size),'f')
            source_sum = np.zeros((grid_size,grid_size),'f')


            # looks like I am measuring asymmetry myself here?
            # doesn't statmorph do this? - looks like I am not using it
            for dxc in np.arange(int(-1*(grid_size/2)),int(grid_size/2)+1):
                for dyc in np.arange(int(-1*(grid_size/2)),int(grid_size/2)+1):
                    drow = np.array((row-(yc+dyc)),'i')
                    dcol = np.array((col-(xc+dxc)),'i')
                    row2 = np.array(((yc+dyc) -1*drow),'i')
                    col2 = np.array(((xc+dxc) -1*dcol),'i')
                    sum_diff[dyc,dxc] = np.sum(np.abs(self.masked_image2[row,col] - self.masked_image2[row2,col2]))
                    # divide by the sum of the original pixel values for object
                    source_sum[dyc,dxc] = np.sum(self.image2[self.object_pixels2])
            asym2 = sum_diff/source_sum
            
            #print('asym2 = ',asym2,r,c)
            # measure halpha asymmetry at pixel where R-band asymmetry is minimum
            try:
                self.asym2 = asym2[r,c][0]
                #print(self.asym2)
            except IndexError:
                try:
                    r,c = np.where(asym == np.min(asym2))
                
                    self.asym2 = asym2[r,c][0]
                except IndexError:
                    self.asym2 = np.nan
                    self.asym2_err = np.nan
                    self.asym2_center = np.nan
                    return
            self.asym2_err = np.std(asym2)
            r,c = np.where(asym == np.min(asym2))
            self.asym2_center = np.array([r+yc,c+xc])
            #print('asymmetry2 = ',self.asym2)
            print('asymmetry = {:.3f}+/-{:.3f}'.format(self.asym2,self.asym2_err))

    def get_ellipse_guess(self, r=2.5):
        """
        Build the initial ellipse guess from the detection catalog for the
        selected central object.

        Parameters
        ----------
        r : float, optional
            Scale factor applied to the catalog semimajor/minor sigma values
            to define the initial aperture size. Default is 2.5.
        """
        obj = self.cat[self.objectIndex]

        print("DEBUG: obj row from phot catalog\n\t",obj)
        # Set guess center from the detected object unless the center is fixed.
        if not self.fixcenter:
            self.xcenter_guess = float(obj.xcentroid)
            self.ycenter_guess = float(obj.ycentroid)

        self.position_guess = (self.xcenter_guess, self.ycenter_guess)

        # Initial size / shape guess in pixels.
        self.sma_guess = float(obj.semimajor_sigma.value) * r
        self.b_guess = float(obj.semiminor_sigma.value) * r

        # Guard against pathological values.
        self.sma_guess = max(self.sma_guess, 1.0)
        self.b_guess = max(min(self.b_guess, self.sma_guess), 1.0)

        self.start_size = self.sma_guess
        self.eps_guess = 1.0 - self.b_guess / self.sma_guess

        # Source properties from photutils catalog.
        self.gini = float(obj.gini) if np.isfinite(obj.gini) else np.nan
        self.source_sum = float(obj.segment_flux)
        self.sky_centroid = obj.sky_centroid

        # Orientation in radians, CCW from +x axis.
        self.pa_guess = float(obj.orientation.to(u.rad).value) % np.pi

        # Initial aperture from guessed geometry.
        try:
            self.aperture_guess = EllipticalAperture(
                self.position_guess,
                self.sma_guess,
                self.b_guess,
                theta=self.pa_guess,
            )
        except ValueError as e:
            raise ValueError(
                "Invalid ellipse guess: "
                f"position={self.position_guess}, "
                f"sma={self.sma_guess}, b={self.b_guess}, pa={self.pa_guess}"
            ) from e

        # Initial EllipseGeometry for subsequent fitting.
        self.guess = EllipseGeometry(
            x0=self.xcenter_guess,
            y0=self.ycenter_guess,
            sma=self.sma_guess,
            eps=self.eps_guess,
            pa=self.pa_guess,
        )

        # Backward-compatible aliases, if other code still expects these names.
        self.position = self.position_guess
        self.sma = self.sma_guess
        self.b = self.b_guess
        self.eps = self.eps_guess
        self.theta = self.pa_guess
        self.aperture = self.aperture_guess

        # Segment-based flux diagnostics.
        self.photutils_segment_flux = np.nan
        self.photutils_segment_mag = np.nan

        if np.isfinite(self.source_sum) and self.source_sum > 0:
            self.photutils_segment_flux = self.source_sum
            self.photutils_segment_mag = self.magzp - 2.5 * np.log10(self.source_sum)
            
        
    # def get_ellipse_guess(self, r=2.5):
    #     '''
    #     this gets the guess for the ellipse geometry from the detection catalog 

    #     ?? why am I scaling by 2.5x?
    #     '''
    #     obj = self.cat[self.objectIndex]
    #     #self.xcenter = obj.xcentroid.value
    #     #self.ycenter = obj.ycentroid.value

    #     if not self.fixcenter:
    #         self.xcenter_guess = float(obj.xcentroid)
    #         self.ycenter_guess = float(obj.ycentroid)


    #     #if self.objra is not None:
    #     #    print("")            
    #     #    print(f"comparing xcenter {self.xcenter:.1f} and from ra {self.xcenter_ra:.1f}")
    #     #    print(f"comparing ycenter {self.ycenter:.1f} and from dec {self.ycenter_dec:.1f}")
    #     #    print()
    #     self.position = (self.xcenter_guess, self.ycenter_guess)
    #     #print(self.position,self.xcenter,obj.xcentroid,self.ycenter,obj.ycentroid)
    #     self.sma = obj.semimajor_sigma.value * r # pixels
    #     self.start_size = self.sma
    #     self.b = obj.semiminor_sigma.value * r
    #     self.eps = 1 - self.b/self.sma
    #     self.gini = obj.gini
    #     self.source_sum = self.cat[self.objectIndex].segment_flux
    #     self.sky_centroid = obj.sky_centroid
    #     # orientation is angle in radians, CCW relative to +x axis
    #     t = obj.orientation.value
    #     # orientation: radians CCW from +x axis (photutils-style)
    #     theta = float(obj.orientation.to(u.rad).value)
    #     self.theta = theta % np.pi
    #     try:
    #         self.aperture = EllipticalAperture(self.position, self.sma, self.b, theta=self.theta)
    #     except ValueError:
    #         print("\nTrouble in paradise...")
    #         print(self.position,self.sma,self.b,self.theta)
    #         sys.exit()
    #     # EllipseGeometry using angle in radians, CCW from +x axis
    #     self.guess = EllipseGeometry(x0=self.xcenter,y0=self.ycenter,sma=self.sma,eps = self.eps, pa = self.theta)

        
    #     self.photutils_segment_flux = np.nan
    #     self.photutils_segment_mag = np.nan

    #     if np.isfinite(self.source_sum) and (self.source_sum > 0):
    #         self.photutils_segment_flux = float(self.source_sum)
    #         self.photutils_segment_mag = self.magzp - 2.5 * np.log10(self.source_sum)

    def find_flux_center(
        self,
        method="windowed",
        box_radius=10,
        anchor_mode="peak",
        x0=None,
        y0=None,
    ):
        """
        Find a center for the selected galaxy segment using image flux.

        Parameters
        ----------
        method : {'peak', 'weighted', 'windowed'}
            Centering method passed to find_segment_center().
        box_radius : int
            Half-size of local window for method='windowed'.
        anchor_mode : {'peak', 'input'}
            For method='windowed':
              - 'peak'  : center local box on brightest pixel in the segment
              - 'input' : center local box on (x0, y0)
        x0, y0 : float, optional
            Input anchor position when anchor_mode='input'.
            If not provided, falls back to self.xcenter_guess/self.ycenter_guess.
        """
        obj = self.cat[self.objectIndex]
        label = int(obj.label)

        segdata = self.segmentation.data if hasattr(self.segmentation, "data") else self.segmentation
        mask = self.boolmask if getattr(self, "mask_flag", False) else None

        if anchor_mode == "input":
            if x0 is None:
                x0 = getattr(self, "xcenter_guess", None)
            if y0 is None:
                y0 = getattr(self, "ycenter_guess", None)

            if x0 is None or y0 is None:
                raise ValueError(
                    "anchor_mode='input' requires x0/y0 or pre-existing "
                    "self.xcenter_guess/self.ycenter_guess"
                )

        xc, yc, info = find_segment_center(
            self.image,
            segdata,
            label=label,
            mask=mask,
            method=method,
            box_radius=box_radius,
            x0=x0,
            y0=y0,
            anchor_mode=anchor_mode,
        )

        self.xcenter_flux = xc
        self.ycenter_flux = yc
        self.center_method = info["method"]
        self.center_anchor_mode = info.get("anchor_mode", anchor_mode)
        self.xpeak_flux = info.get("xpeak", np.nan)
        self.ypeak_flux = info.get("ypeak", np.nan)
        self.peak_flux_value = info.get("peak_flux", np.nan)

        if anchor_mode == "input":
            self.xcenter_flux_anchor = float(x0)
            self.ycenter_flux_anchor = float(y0)
        else:
            self.xcenter_flux_anchor = np.nan
            self.ycenter_flux_anchor = np.nan
        
        return xc, yc, info


    def choose_best_flux_center(self, box_radius=10, max_shift_pix=None):
        """
        Compute two flux-based centers and choose the best one.

        The two cases are:
          1) peak-anchored windowed center
          2) guess-anchored windowed center

        The adopted center is stored as:
          - self.xcenter_best
          - self.ycenter_best
        """
        xg = float(self.xcenter_guess)
        yg = float(self.ycenter_guess)

        # Case 1: peak-anchored center
        xc, yc, info = self.find_flux_center(
            method="windowed",
            box_radius=box_radius,
            anchor_mode="peak",
        )
        self.xcenter_flux_peak = self.xcenter_flux
        self.ycenter_flux_peak = self.ycenter_flux
        self.center_info_peak = info

        # Case 2: guess-anchored center
        xc, yc, info = self.find_flux_center(
            method="windowed",
            box_radius=box_radius,
            anchor_mode="input",
            x0=xg,
            y0=yg,
        )
        self.xcenter_flux_guess = self.xcenter_flux
        self.ycenter_flux_guess = self.ycenter_flux
        self.center_info_guess = info

        # Distances from guess center
        self.center_shift_peak = float(
            np.hypot(self.xcenter_flux_peak - xg, self.ycenter_flux_peak - yg)
        )
        self.center_shift_guess = float(
            np.hypot(self.xcenter_flux_guess - xg, self.ycenter_flux_guess - yg)
        )

        # Default preference: guess-anchored center
        self.xcenter_best = self.xcenter_flux_guess
        self.ycenter_best = self.ycenter_flux_guess
        self.center_method_best = "flux_guess_anchor"

        # If peak-anchored result is closer to the guess center, use it instead
        if self.center_shift_peak < self.center_shift_guess:
            self.xcenter_best = self.xcenter_flux_peak
            self.ycenter_best = self.ycenter_flux_peak
            self.center_method_best = "flux_peak_anchor"

        # Optional guardrail: if both are too far, fall back to guess center
        if (max_shift_pix is not None) and (
            min(self.center_shift_peak, self.center_shift_guess) > max_shift_pix
        ):
            self.xcenter_best = xg
            self.ycenter_best = yg
            self.center_method_best = "guess_fallback"
        
            
 


    def fit_central_ellipse(self,r=1,fix_center=True):
        """
        Refine center, PA, and ellipticity from the r-band light distribution.
        Fall back to the guessed geometry if the fit fails.
        """
        # self.xcenter_fit = self.xcenter_guess
        # self.ycenter_fit = self.ycenter_guess
        # self.xcenter_fit = self.xcenter_ra
        # self.ycenter_fit = self.ycenter_dec
        self.xcenter_fit = self.xcenter_best
        self.ycenter_fit = self.ycenter_best
        self.eps_fit = self.eps_guess
        self.pa_fit = self.pa_guess
        self.sma_fit = self.sma_guess
        self.ellipse_fit_ok = False
        print("at beginning of fit_central_ellipse")
        print(f"\txcenter_fit={self.xcenter_fit:.2f}\n",
                  f"\tycenter_fit={self.ycenter_fit:.2f}\n",
                  f"\teps_fit={self.eps_fit:.2f}\n",
                  f"\tpa_fit={self.pa_fit:.2f}\n",
                  f"\tsma_fit={self.sma_fit:.2f}\n",                  
                )
        # geom = EllipseGeometry(
        #     x0=self.xcenter_guess,
        #     y0=self.ycenter_guess,
        #     sma=max(self.sma_guess, 5.0),
        #     eps=np.clip(self.eps_guess, 0.0, 0.9),
        #     pa=self.pa_guess,
        # )

        #ellipse = Ellipse(self.image_for_ellipse, geometry=geom)
        # ellipse = Ellipse(self.image, geometry=geom)
        # isolist = ellipse.fit_image(
        #     sma0=max(self.sma_guess, 5.0),
        #     minsma=max(2.0, 0.5 * self.sma_guess),
        #     maxsma=max(self.sma_guess * 2.0, 20.0),
        #     fix_center=False,
        #     fix_pa=False,
        #     fix_eps=False,
        # )

        # iso = isolist.get_closest(self.sma_guess)

        # self.xcenter_fit = iso.sample.geometry.x0
        # self.ycenter_fit = iso.sample.geometry.y0
        # self.eps_fit = iso.sample.geometry.eps
        # self.pa_fit = iso.sample.geometry.pa
        # self.sma_fit = iso.sample.geometry.sma
        # self.ellipse_fit_ok = True
            
        
        try:
            geom = EllipseGeometry(
                x0=self.xcenter_fit,
                y0=self.ycenter_fit,
                sma=max(self.sma_fit, 5.0),
                eps=np.clip(self.eps_fit, 0.0, 0.9),
                pa=self.pa_guess,
            )

            #ellipse = Ellipse(self.image_for_ellipse, geometry=geom)
            
            #ellipse = Ellipse(self.image, geometry=geom)
            ellipse = Ellipse(self.masked_image, geometry=geom, threshold=self.threshold)
            isolist = ellipse.fit_image(#fix_center=fix_center)
                 sma0=max(self.sma_fit, 5.0),
                 minsma=max(2.0, 0.5 * self.sma_fit),
                 maxsma=max(self.sma_fit * 2.0, 20.0),
                 #minsma=0.5 * self.sma_fit,
                 #maxsma=self.sma_fit * 1.5,
                 fix_center=fix_center,
                 fix_pa=False,
                 fix_eps=False,
                )

            iso = isolist.get_closest(self.sma_fit)
            try:
                print(len(isolist.x0), isolist.x0, isolist.y0)
            except:
                print("THAT DIDN'T WORK!")
            #for i in iso:
            #    print(i)
            self.xcenter_fit = iso.sample.geometry.x0
            self.ycenter_fit = iso.sample.geometry.y0
            self.eps_fit = iso.sample.geometry.eps
            self.pa_fit = iso.sample.geometry.pa
            self.sma_fit = iso.sample.geometry.sma
            self.ellipse_fit_ok = True

        except Exception as e:
            print("WARNING: did not fit central ellipse.  falling back to guess ellipse.")
            self.logger.warning(f"Ellipse fit failed; using guess geometry. {e}")

        print("at end of fit_central_ellipse")
        print(f"\txcenter_fit={self.xcenter_fit:.2f}\n",
                  f"\tycenter_fit={self.ycenter_fit:.2f}\n",
                  f"\teps_fit={self.eps_fit:.2f}\n",
                  f"\tpa_fit={self.pa_fit:.2f}\n",
                  f"\tsma_fit={self.sma_fit:.2f}\n",
                  f"\tellipse_fit_ok={self.ellipse_fit_ok}\n",
                )

            
    def measure_mask_fraction_in_guess_ellipse(self):
        """
        Measure the fraction of masked pixels inside the photutils-derived
        guess ellipse.


        Returns
        -------
        total_pix : float
            Total geometric area of the guess ellipse in pixels.
        unmasked_pix : float
            Unmasked area inside the guess ellipse in pixels.
        masked_fraction : float
            Fraction of the ellipse area that is masked.
        """
        if self.mask_image is not None:
            mask = self.mask_image > 0
        else:
            warnings.warn(f"{self.tag}: No mask provided and self.mask is not set.", RuntimeWarning)
            return np.nan, np.nan, np.nan

        if not hasattr(self, "aperture") or self.aperture is None:
            warnings.warn(f"{self.tag}: Guess ellipse aperture is not defined. Run get_ellipse_guess() first.", RuntimeWarning)
            return np.nan, np.nan, np.nan
        
        # Fractional footprint of the ellipse on the image grid
        #print("DEBUG: self.aperture = ",self.aperture)
        apermask = self.aperture.to_mask(method="exact")
        footprint = apermask.to_image(mask.shape)
        #print("DEBUG: footprint = ",footprint)
        if footprint is None:
            raise ValueError("Ellipse footprint could not be projected onto image.")

        # plt.figure()
        # plt.imshow(footprint)
        # plt.colorbar()
        # plt.savefig("debug_masked_pixels.png")
        
        # Pixels contributing to the aperture
        total_pix = np.sum(footprint)


        # Mask convention: True = masked
        masked_weight = np.sum(footprint * mask.astype(float))
        unmasked_pix = total_pix - masked_weight
        #print(f"DEBUG: total_pix = {total_pix:.1f},masked_weight = {masked_weight:.1f}")
        if total_pix > 0:
            masked_fraction = masked_weight / total_pix
        else:
            masked_fraction = np.nan
        #print(f"DEBUG: unmasked_pix = {unmasked_pix:.1f},masked_fraction = {masked_fraction:.1f}")
        return total_pix, unmasked_pix, masked_fraction

    def set_guess_ellipse_mask_metrics(self, mask=None):
        """
        Compute and store mask metrics for the photutils-derived guess ellipse.
        """
        total_pix, unmasked_pix, masked_fraction = self.measure_mask_fraction_in_guess_ellipse()

        self.area_guess_ellipse_pix = total_pix
        self.area_guess_ellipse_unmasked_pix = unmasked_pix
        self.maskfrac_guess_ellipse = masked_fraction

    def draw_guess_ellipse(self):
        ''' DRAW INITIAL ELLIPSE ON R-BAND CUTOUT '''
        #
        markcolor='magenta'
        markwidth=1
        obj = self.image_frame.dc.Ellipse(self.xcenter,self.ycenter,self.sma, self.sma*(1-self.eps), rot_deg = np.degrees(self.theta), color=markcolor,linewidth=markwidth)
        self.markhltag = self.image_frame.canvas.add(obj)
        self.image_frame.fitsimage.redraw()

    def draw_guess_ellipse_mpl(self):
        ''' DRAW INITIAL ELLIPSE ON R-BAND CUTOUT '''
        #
        if self.image2_flag:
            norm = ImageNormalize(stretch=SqrtStretch())
            plt.figure()
            plt.subplot(1,2,1)
            #plt.imshow(self.masked_image, cmap='Greys', norm=norm , origin='lower')
            display_image(self.masked_image)#, cmap='Greys', norm=norm , origin='lower')        
            plt.colorbar(fraction=.08)
            self.aperture.plot(color='k', lw=1.)

            plt.subplot(1,2,2)
            #norm = ImageNormalize(stretch=SqrtStretch())
            display_image(np.log10(self.masked_image2))#, cmap='Greys', norm=norm , origin='lower')
            plt.colorbar(fraction=.08)
            self.aperture.plot(color='k', lw=1.)
            
            #plt.show()
        else:
            norm = ImageNormalize(stretch=SqrtStretch())
            plt.figure()
            #plt.imshow(self.masked_image, cmap='Greys', norm=norm , origin='lower')
            display_image(self.masked_image)#, cmap='Greys', norm=norm , origin='lower')        
            plt.colorbar(fraction=.08)
            self.aperture.plot(color='k', lw=1.)
            #plt.show()

    def fit_ellipse(self):
        ''' FIT ELLIPSE '''
        #
        # create instance of photutils.Ellipse
        # https://photutils.readthedocs.io/en/stable/isophote.html
        self.ellipse = Ellipse(self.masked_image, self.guess)
        self.isolist = self.ellipse.fit_image()#sfix_pa = True, step=.5)#, fix_eps=True, fix_center=True)
        self.table = self.isolist.to_table()

        # note - could also use photutils.morphology.data_properties
        # https://photutils.readthedocs.io/en/stable/api/photutils.morphology.data_properties.html#photutils.morphology.data_properties
        # will calculate the centroid
        
    def draw_fit_results(self):
        ''' DRAW RESULTING FIT ON R-BAND CUTOUT '''
        markcolor='cyan'
        if len(self.isolist) > 5:
            smas = np.linspace(np.min(self.isolist.sma), np.max(self.isolist.sma), 3)
            objlist = []
            for sma in smas:
                iso = self.isolist.get_closest(sma)
                obj = self.image_frame.dc.Ellipse(iso.x0,iso.y0,iso.sma, iso.sma*(1-iso.eps), rot_deg = np.degrees(iso.pa), color=markcolor,linewidth=markwidth)
                objlist.append(obj)
            self.markhltag = self.image_frame.canvas.add(self.coadd.dc.CompoundObject(*objlist))
            self.image_frame.fitsimage.redraw()
        else:
            print('problem fitting ellipse')
    def draw_fit_results_mpl(self):
        ''' draw fit results in matplotlib figure '''
        norm = ImageNormalize(stretch=SqrtStretch())
        plt.figure()
        plt.imshow(self.masked_image, cmap='Greys_r', norm=norm, origin='lower')
        apertures = []
        if len(self.isolist) > 5:
            smas = np.linspace(np.min(self.isolist.sma)+2, np.max(self.isolist.sma), 12)
            objlist = []
            for sma in smas:
                iso = self.isolist.get_closest(sma)
                #print(iso.x0,iso.y0,iso.sma, iso.sma*(1-iso.eps),  np.degrees(iso.pa))
                apertures.append(EllipticalAperture((iso.x0,iso.y0),iso.sma, iso.sma*(1-iso.eps), theta = np.degrees(iso.pa)))
            for aperture in apertures:
                aperture.plot(color='white',lw=1.5)
        plt.title(os.path.basename(self.image_name).replace('.fits',''))
        #plt.show()
        
        
        plt.close()
    def show_seg_aperture(self,plotname=None):
        ''' matplotlib plotting to show apertures   '''
        tbl1 = self.cat.to_table()
        cat = self.cat
        r=3.
        apertures = []
        for obj in cat:
            position = np.transpose((obj.xcentroid, obj.ycentroid))
            try:
                a = obj.semimajor_axis_sigma.value * r
                b = obj.semiminor_axis_sigma.value * r
            except AttributeError:
                a = obj.semimajor_sigma.value * r
                b = obj.semiminor_sigma.value * r
                
            theta = obj.orientation.to(u.rad).value
            #print(theta)
            apertures.append(EllipticalAperture(position, a, b, theta=theta))
    
        norm = ImageNormalize(stretch=SqrtStretch())
        plt.figure()
        fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(6, 8))
        ax1.imshow(self.masked_image, origin='lower', cmap='Greys_r', norm=norm)
        ax1.set_title('Data')
        #cmap = segm_deblend.make_cmap(random_state=12345)
        ax2.imshow(self.segmentation.data, origin='lower')
        ax2.set_title('Segmentation Image')
        for aperture in apertures:
            try:
                aperture.plot(axes=ax1, color='white', lw=1.5)
                aperture.plot(axes=ax2, color='white', lw=1.5)
            except ValueError: # photutils version 2.2.0
                aperture.plot(ax=ax1, color='white', lw=1.5)
                aperture.plot(ax=ax2, color='white', lw=1.5)
                
        #plt.show()
        if plotname is not None:
            plt.savefig(plotname)
            
            plt.close()

    def _build_aperture_grid(self):
        """
        Build elliptical aperture sequence up to image edge.

        Supports two modes:

        1. Default HAPY spacing (see ``seeing_log_apertures``):
           half the seeing FWHM near the center, then 10% of the radius,
           continuing to the image edge.

        2. Fixed arcsec spacing:
           apertures every fixed radial step, e.g. 10 arcsec.

        Required optional attributes for fixed mode:
            self.aperture_spacing_mode = "fixed_arcsec"
            self.aperture_spacing_arcsec = 10.0

        Returns
        -------
        apertures_a, apertures_b, area_total, allellipses
        """

        ct = max(1e-6, abs(np.cos(self.pa_fit)))
        st = max(1e-6, abs(np.sin(self.pa_fit)))

        rmax = np.min([
            (self.ximage_max - self.xcenter_fit) / ct,
            (self.yimage_max - self.ycenter_fit) / st,
            self.xcenter_fit / ct,
            self.ycenter_fit / st,
        ])

        # self.fwhm is in arcsec; the aperture spacing needs pixels.
        fwhm_pix = float(self.fwhm) / float(getattr(self, "pixel_scale", np.nan))

        if not np.isfinite(fwhm_pix) or fwhm_pix <= 0:
            pixscale = getattr(self, "pixel_scale", np.nan)

            if np.isfinite(pixscale) and pixscale > 0:
                fwhm_pix = 1.0 / pixscale
            else:
                fwhm_pix = 5.0

            print(f"WARNING: self.fwhm is invalid; using fallback fwhm_pix={fwhm_pix:.2f}")

        # --------------------------------------------------
        # Aperture spacing mode
        # --------------------------------------------------
        aperture_spacing_mode = getattr(self, "aperture_spacing_mode", "hapy")
        aperture_spacing_mode = str(aperture_spacing_mode).lower()

        if aperture_spacing_mode in ["fixed", "fixed_arcsec", "arcsec"]:
            pixscale = getattr(self, "pixel_scale", np.nan)

            if not np.isfinite(pixscale) or pixscale <= 0:
                raise ValueError(
                    "Fixed-arcsec aperture spacing requires self.pixel_scale "
                    "in arcsec/pixel."
                )

            spacing_arcsec = getattr(self, "aperture_spacing_arcsec", 10.0)
            spacing_pix = float(spacing_arcsec) / float(pixscale)

            if not np.isfinite(spacing_pix) or spacing_pix <= 0:
                raise ValueError(
                    f"Invalid aperture spacing: {spacing_arcsec} arcsec "
                    f"with pixel_scale={pixscale}"
                )

            apertures_a = np.arange(
                spacing_pix,
                rmax,
                spacing_pix,
                dtype=float,
            )

            print(
                f"Using fixed aperture spacing: {spacing_arcsec:.2f} arcsec "
                f"= {spacing_pix:.2f} pix"
            )

        else:
            apertures_a = seeing_log_apertures(fwhm_pix, rmax)

        # --------------------------------------------------
        # Fallback if grid is empty
        # --------------------------------------------------
        if len(apertures_a) == 0:
            print("WARNING: aperture grid is empty")
            print(f"  rmax = {rmax}")
            print(f"  xcenter_fit = {self.xcenter_fit}")
            print(f"  ycenter_fit = {self.ycenter_fit}")
            print(f"  ximage_max = {self.ximage_max}")
            print(f"  yimage_max = {self.yimage_max}")
            print(f"  pa_fit = {self.pa_fit}")
            print(f"  fwhm = {self.fwhm}")

            edge_dist = np.min([
                self.xcenter_fit,
                self.ycenter_fit,
                self.ximage_max - self.xcenter_fit,
                self.yimage_max - self.ycenter_fit,
            ])

            rmax_fallback = 0.9 * edge_dist

            print(f"  fallback edge_dist = {edge_dist}")
            print(f"  fallback rmax = {rmax_fallback}")

            if aperture_spacing_mode in ["fixed", "fixed_arcsec", "arcsec"]:
                pixscale = getattr(self, "pixel_scale", np.nan)
                spacing_arcsec = getattr(self, "aperture_spacing_arcsec", 10.0)
                spacing_pix = float(spacing_arcsec) / float(pixscale)
                apertures_a = np.arange(
                    spacing_pix,
                    rmax_fallback,
                    spacing_pix,
                    dtype=float,
                )
            else:
                apertures_a = seeing_log_apertures(fwhm_pix, rmax_fallback)

        if len(apertures_a) == 0:
            print("WARNING: fallback aperture grid is still empty; forcing one aperture")
            apertures_a = np.array([max(2.0, 0.5 * fwhm_pix)])

        apertures_b = (1.0 - self.eps_fit) * apertures_a
        area_total = np.pi * apertures_a * apertures_b

        allellipses = [
            EllipticalAperture(
                (self.xcenter_fit, self.ycenter_fit),
                apertures_a[i],
                apertures_b[i],
                self.theta,
            )
            for i in range(len(apertures_a))
        ]

        return apertures_a, apertures_b, area_total, allellipses

    def _build_aperture_grid_old(self):
        """
        Build elliptical aperture sequence up to image edge.
        Returns:
        apertures_a, apertures_b, area_total, allellipses
        """
        ct = max(1e-6, abs(np.cos(self.pa_fit)))
        st = max(1e-6, abs(np.sin(self.pa_fit)))

        rmax = np.min([
            (self.ximage_max - self.xcenter_fit) / ct,
            (self.yimage_max - self.ycenter_fit) / st,
            self.xcenter_fit / ct,
            self.ycenter_fit / st,
        ])

        index = np.arange(self.napertures)


        # FWHM must be in pixels for aperture spacing
        fwhm_pix = float(self.fwhm)

        if not np.isfinite(fwhm_pix) or fwhm_pix <= 0:
            pixscale = getattr(self, "pixel_scale", np.nan)

            if np.isfinite(pixscale) and pixscale > 0:
                # assume decent seeing if no measured FWHM is available
                fwhm_pix = 1.0 / pixscale
            else:
                fwhm_pix = 5.0

            print(f"WARNING: self.fwhm is invalid; using fallback fwhm_pix={fwhm_pix:.2f}")


        # Becky's list of apertures
        index = np.arange(80)        
        apertures = (index + 1) * 0.5 * fwhm_pix * (1 + (index + 1) * 0.1)
        apertures_a = apertures[apertures < rmax]

        if len(apertures_a) == 0:
            print("WARNING: aperture grid is empty")
            print(f"  rmax = {rmax}")
            print(f"  xcenter_fit = {self.xcenter_fit}")
            print(f"  ycenter_fit = {self.ycenter_fit}")
            print(f"  ximage_max = {self.ximage_max}")
            print(f"  yimage_max = {self.yimage_max}")
            print(f"  pa_fit = {self.pa_fit}")
            print(f"  fwhm = {self.fwhm}")

            # Fallback: use a circularized distance to the nearest image edge.
            # This is conservative and avoids crashing on older/nonstandard cutouts.
            edge_dist = np.min([
                self.xcenter_fit,
                self.ycenter_fit,
                self.ximage_max - self.xcenter_fit,
                self.yimage_max - self.ycenter_fit,
            ])

            rmax_fallback = 0.9 * edge_dist

            print(f"  fallback edge_dist = {edge_dist}")
            print(f"  fallback rmax = {rmax_fallback}")

            apertures_a = apertures[apertures < rmax_fallback]

        if len(apertures_a) == 0:
            print("WARNING: fallback aperture grid is still empty; forcing one aperture")
            apertures_a = np.array([max(2.0, 0.5 * self.fwhm)])

        apertures_b = (1.0 - self.eps_fit) * apertures_a
        area_total = np.pi * apertures_a * apertures_b

        allellipses = [
            EllipticalAperture(
                (self.xcenter_fit, self.ycenter_fit),
                apertures_a[i],
                apertures_b[i],
                self.theta,
            )
            for i in range(len(apertures_a))
        ]

        return apertures_a, apertures_b, area_total, allellipses

    def _build_aperture_grid_old2(self):
        """
        Build elliptical aperture sequence up to image edge.
        Returns:
        apertures_a, apertures_b, area_total, allellipses
        """
        ct = max(1e-6, abs(np.cos(self.pa_fit)))
        st = max(1e-6, abs(np.sin(self.pa_fit)))

        rmax = np.min([
            (self.ximage_max - self.xcenter_fit) / ct,
            (self.yimage_max - self.ycenter_fit) / st,
            self.xcenter_fit / ct,
            self.ycenter_fit / st,
            ])

        index = np.arange(80)
        # Becky's list of apertures
        apertures = (index + 1) * 0.5 * self.fwhm * (1 + (index + 1) * 0.1)
        apertures_a = apertures[apertures < rmax]
        apertures_b = (1.0 - self.eps_fit) * apertures_a
        area_total = np.pi * apertures_a * apertures_b

        allellipses = [
            EllipticalAperture(
                (self.xcenter_fit, self.ycenter_fit),
                apertures_a[i],
                apertures_b[i],
                self.theta,
                )
            for i in range(len(apertures_a))
            ]

        return apertures_a, apertures_b, area_total, allellipses

    def _measure_single_aperture(self, image, ap, combined_mask=None):
        """
        Measure flux and masked/unmasked area for one aperture.

        Returns:
        flux, area_total, area_unmasked
        """
        area_total = ap.area

        if combined_mask is not None:
            phot_table = aperture_photometry(image, ap, mask=combined_mask)
            area_unmasked = ap.area_overlap(image, mask=combined_mask, method="exact")
        else:
            phot_table = aperture_photometry(image, ap, method="subpixel", subpixels=5)
            area_unmasked = area_total

        flux = phot_table["aperture_sum"][0]
        return float(flux), float(area_total), float(area_unmasked)

    def get_noise_in_aper(self, flux, area):
        ''' 
        calculate the noise in an area 

        NOTE: this is using image 1 gain - should not be applied to image 2
        '''
        if self.sky_noise is not None:
            # if flux/pixel > n * sky_noise

            
            noise_source_e = np.sqrt(np.abs(flux)*self.gain)
            
            #noise_sky_e = self.sky_noise* np.sqrt(area) *self.gain
            # variance in sky = SUM_1^npix (sky_noise_per_pixel * gain)**2 = area * (skynoise * gain)**2
            # noise in sky = sqrt(area) * skynoise * gain
            noise_sky_e = self.sky_noise * np.sqrt(area) * self.gain
            
            noise_total_e = np.sqrt(noise_source_e**2 + noise_sky_e**2)
            noise_adu = noise_total_e/self.gain
        else:
            noise_adu = np.nan
        return noise_adu

    def _compute_annulus_snr(self, flux, prev_flux, area_unmasked, prev_area_unmasked, sky_noise):
        """
        Compute annulus-based SNR metrics.

        Returns:
            dF, dA, snr_total, snr_per_pixel, snr_image_units
        """
        if prev_flux is None:
            dF = flux
            dA = area_unmasked
        else:
            dF = flux - prev_flux
            dA = area_unmasked - prev_area_unmasked

        if dA <= 0 or not np.isfinite(dA):
            return dF, dA, -np.inf, -np.inf, -np.inf

        ave_sb_adu = dF / dA
        noise_per_pixel_adu = np.sqrt((sky_noise * self.gain) ** 2 + self.gain * np.abs(ave_sb_adu)) / self.gain
        snr_per_pixel = ave_sb_adu / noise_per_pixel_adu if noise_per_pixel_adu > 0 else -np.inf

        sigma_ann = self.get_noise_in_aper(dF, dA)
        snr_total = dF / sigma_ann if (sigma_ann is not None and np.isfinite(sigma_ann) and sigma_ann > 0) else -np.inf

        snr_image_units = ave_sb_adu / sky_noise if np.isfinite(sky_noise) and sky_noise > 0 else -np.inf

        return dF, dA, snr_total, snr_per_pixel, snr_image_units

    def _truncate_phot_arrays(self, n):
        """
        Truncate all photometry arrays to length n

        based on image1 snr?.
        """
        self.apertures_a = self.apertures_a[:n]
        self.apertures_b = self.apertures_b[:n]
        self.area = self.area[:n]
        self.area_total = self.area_total[:n]
        self.area_unmasked = self.area_unmasked[:n]
        self.masked_fraction = self.masked_fraction[:n]
        self.flux1 = self.flux1[:n]
        self.flux1_err = self.flux1_err[:n]
        self.allellipses = self.allellipses[:n]

        if self.image2_flag:
            self.flux2 = self.flux2[:n]
            self.flux2_err = self.flux2_err[:n]


    def measure_phot(self):
        """
        Measure elliptical aperture photometry and SNR profiles.
        """
        snr_stop = 5
        snr_consecutive = 2
        low_snr_count = 0

        prev_flux1 = None
        prev_flux2 = None
        prev_area = None
        prev_area2 = None

        self.apertures_a, self.apertures_b, self.area, self.allellipses = self._build_aperture_grid()

        naper = len(self.apertures_a)
        print(f"\nNumber of apertures = {naper}\n")

        self.area_total = np.zeros(naper, dtype=float)
        self.area_unmasked = np.zeros(naper, dtype=float)
        self.masked_fraction = np.zeros(naper, dtype=float)

        self.flux1 = np.zeros(naper, dtype=float)
        self.flux1_err = np.zeros(naper, dtype=float)

        if self.image2_flag:
            self.flux2 = np.zeros(naper, dtype=float)
            self.flux2_err = np.zeros(naper, dtype=float)
            self.area_unmasked2 = np.zeros(naper, dtype=float)
            self.masked_fraction2 = np.zeros(naper, dtype=float)
            

        self.snr_total = []
        self.snr_per_pixel = []
        self.snr_image_units = []

        self.snr_total2 = []
        self.snr_per_pixel2 = []
        self.snr_image_units2 = []
    
        combined_mask = ~np.isfinite(self.image)

        if self.mask_flag:
            combined_mask |= self.boolmask
        self.combined_mask1 = combined_mask

        
        if self.image2_flag:
            combined_mask2 = ~np.isfinite(self.image2)

            if self.mask_flag:
                combined_mask2 |= self.boolmask
            if self.satmask is not None:
                combined_mask2 |= self.satmask
                
            self.combined_mask2 = combined_mask2

        
        for i, ap in enumerate(self.allellipses):
            # --- image1 ---
            flux1, area_total, area_unmasked = self._measure_single_aperture(
                self.image,
                ap,
                combined_mask=combined_mask,
            )

            self.flux1[i] = flux1
            self.area_total[i] = area_total
            self.area_unmasked[i] = area_unmasked
            self.masked_fraction[i] = 1.0 - (area_unmasked / area_total if area_total > 0 else np.nan)

            self.flux1_err[i] = self.get_noise_in_aper(self.flux1[i], self.area_unmasked[i])

            dF, dA, snr_total, snr_per_pixel, snr_image_units = compute_annulus_snr(
                self.flux1[i],
                prev_flux1,
                self.area_unmasked[i],
                prev_area,
                self.sky_noise,
                gain=self.gain,
            )

            self.snr_total.append(snr_total)
            self.snr_per_pixel.append(snr_per_pixel)
            self.snr_image_units.append(snr_image_units)

            # --- optional stopping criterion ---
            # if snr_total < snr_stop:
            #     low_snr_count += 1
            #     if low_snr_count >= snr_consecutive:
            #         self._truncate_phot_arrays(i + 1)
            #         break
            # else:
            #     low_snr_count = 0

            # --- image2 ---
            if self.image2_flag:

                flux2,area_total2,area_unmasked2 = self._measure_single_aperture(
                    self.image2,
                    ap,
                    combined_mask=combined_mask2
                )
                self.flux2[i] = flux2

                self.area_unmasked2[i] = area_unmasked2
                self.masked_fraction2[i] = 1.0 - (area_unmasked2 / area_total2 if area_total2 > 0 else np.nan)

                
                #self.flux2_err[i] = self.get_noise_in_aper(self.flux2[i], self.area_unmasked[i])
                self.flux2_err[i] = get_noise_in_aper(self.flux2[i], self.area_unmasked2[i],self.gain2,self.sky_noise2)

                dF2, dA2, snr_total2, snr_per_pixel2, snr_image_units2 = compute_annulus_snr(
                    self.flux2[i],
                    prev_flux2,
                    self.area_unmasked2[i],
                    prev_area2,
                    self.sky_noise2 if np.isfinite(self.sky_noise2) else self.sky_noise,
                    gain=self.gain2
                )

                self.snr_total2.append(snr_total2)
                self.snr_per_pixel2.append(snr_per_pixel2)
                self.snr_image_units2.append(snr_image_units2)

                #prev_flux2 = self.flux2[i]
                prev_flux2 = self.flux2[i]
                prev_area2 = self.area_unmasked2[i]

            prev_flux1 = self.flux1[i]
            prev_area = self.area_unmasked[i]

        self.snr_total = np.array(self.snr_total)
        self.snr_per_pixel = np.array(self.snr_per_pixel)
        self.snr_image_units = np.array(self.snr_image_units)

        self.snr_total2 = np.array(self.snr_total2)
        self.snr_per_pixel2 = np.array(self.snr_per_pixel2)
        self.snr_image_units2 = np.array(self.snr_image_units2)

        if self.image2_flag:
            print(f"DEBUG: len(flux1)={len(self.flux1)}, len(flux2)={len(self.flux2)}")
        else:
            print(f"DEBUG: len(flux1)={len(self.flux1)}")

    def calc_sb(self):
        # calculate surface brightness in each aperture

        # first aperture is calculated differently
        self.sb1 = np.zeros(len(self.apertures_a),'f')
        self.sb1_err = np.zeros(len(self.apertures_a),'f')
        print(f"DEBUG: len(apertures_a)={len(self.apertures_a)}, len(flux1)={len(self.flux1)}") 
        self.sb1[0] = self.flux1[0]/self.area_unmasked[0]
        self.sb1_err[0] = self.get_noise_in_aper(self.flux1[0], self.area[0])/self.area[0]
        # outer apertures need flux from inner aperture subtracted
        for i in range(1,len(self.area)):
            annulus_area = (self.area_unmasked[i]- self.area_unmasked[i-1])

            self.sb1[i] = (self.flux1[i]- self.flux1[i-1]) / annulus_area
            #self.sb1[i] = (self.flux1[i] - self.flux1[i-1])/(self.area[i]-self.area[i-1])
            self.sb1_err[i] = self.get_noise_in_aper((self.flux1[i] - self.flux1[i-1]),(self.area[i]-self.area[i-1]))/(self.area[i]-self.area[i-1])

        # calculate SNR to follow Becky's method of cutting off analysis where SNR = 2
        self.sb1_snr = np.abs(self.sb1/self.sb1_err)
        # repeat for image 2 if it is provided
        if self.image2_flag:
            self.sb2 = np.zeros(len(self.apertures_a),'f')
            self.sb2_err = np.zeros(len(self.apertures_a),'f')
            self.sb2[0] = self.flux2[0]/self.area_unmasked2[0]
            # (flux, area, gain, sky_noise=None):
            self.sb2_err[0] = get_noise_in_aper(self.flux2[0], self.area[0],self.gain2,sky_noise=self.sky_noise2)/self.area[0]
            for i in range(1,len(self.area)):
                annulus_area = (self.area_unmasked2[i] - self.area_unmasked2[i-1])
                self.sb2[i] = (self.flux2[i] - self.flux2[i-1])/annulus_area
                
                self.sb2_err[i] = get_noise_in_aper((self.flux2[i] - self.flux2[i-1]),(self.area[i]-self.area[i-1]),self.gain2,sky_noise=self.sky_noise2)/(self.area[i]-self.area[i-1])
            self.sb2_snr = np.abs(self.sb2/self.sb2_err)

        # check if the profile peaks at the center
        self.check_profile_peak()



    def calc_annular_stats(
        self,
        which=2,
        log10=False,
        min_npix=5,
        nboot=300,
        seed=12345,
        assign_to_sb=False,
    ):
        """
        Measure direct annular pixel statistics for image1 or image2.

        This is intended for maps where cumulative flux differencing is not the
        desired statistic, e.g. depletion time maps.

        Parameters
        ----------
        which : int
            1 for self.image, 2 for self.image2.

        log10 : bool
            If True, compute statistics of log10(values). Non-positive values
            are excluded.

        min_npix : int
            Minimum number of valid pixels required in an annulus.

        nboot : int
            Number of bootstrap resamples for uncertainty on the median.
            Set to 0 to skip bootstrap errors.

        seed : int
            Random seed for bootstrap reproducibility.

        assign_to_sb : bool
            If True, copy the median profile into self.sb1 or self.sb2 and the
            bootstrap error into self.sb1_err or self.sb2_err. This is useful
            if you want existing plotting code to keep working.
        """

        if which == 1:
            image = self.image
            combined_mask = getattr(self, "combined_mask1", None)
        elif which == 2:
            if not self.image2_flag:
                raise ValueError("which=2 requested, but image2_flag is False.")
            image = self.image2
            combined_mask = getattr(self, "combined_mask2", None)
        else:
            raise ValueError("which must be 1 or 2.")

        if combined_mask is None:
            combined_mask = ~np.isfinite(image)
            if self.mask_flag:
                combined_mask |= self.boolmask

        if not hasattr(self, "apertures_a"):
            self.apertures_a, self.apertures_b, self.area, self.allellipses = (
                self._build_aperture_grid()
            )

        naper = len(self.apertures_a)

        # Use a single ellipse shape for the annular coordinate system.
        # This assumes apertures_b/apertures_a is approximately constant.
        qarr = np.asarray(self.apertures_b) / np.asarray(self.apertures_a)
        q = np.nanmedian(qarr)

        yy, xx = np.indices(image.shape)
        dx = xx - self.xcenter_fit
        dy = yy - self.ycenter_fit

        c = np.cos(self.pa_fit)
        s = np.sin(self.pa_fit)

        # Semi-major-axis coordinate in pixels.
        xrot = dx * c + dy * s
        yrot = -dx * s + dy * c
        rell = np.sqrt(xrot**2 + (yrot / q)**2)

        med = np.full(naper, np.nan, dtype=float)
        mean = np.full(naper, np.nan, dtype=float)
        p16 = np.full(naper, np.nan, dtype=float)
        p84 = np.full(naper, np.nan, dtype=float)
        booterr = np.full(naper, np.nan, dtype=float)

        n_pix_total = np.zeros(naper, dtype=int)
        n_pix_valid = np.zeros(naper, dtype=int)
        frac_valid = np.full(naper, np.nan, dtype=float)

        rng = np.random.default_rng(seed)

        for i in range(naper):
            a_in = 0.0 if i == 0 else self.apertures_a[i - 1]
            a_out = self.apertures_a[i]

            annulus = (rell > a_in) & (rell <= a_out)

            n_pix_total[i] = np.sum(annulus)

            good = annulus & ~combined_mask & np.isfinite(image)
            vals = image[good]

            if log10:
                vals = vals[vals > 0]
                vals = np.log10(vals)

            n_pix_valid[i] = len(vals)

            if n_pix_total[i] > 0:
                frac_valid[i] = n_pix_valid[i] / n_pix_total[i]

            if n_pix_valid[i] < min_npix:
                continue

            med[i] = np.nanmedian(vals)
            mean[i] = np.nanmean(vals)
            p16[i], p84[i] = np.nanpercentile(vals, [16, 84])

            if nboot and n_pix_valid[i] > 1:
                boot = np.zeros(nboot, dtype=float)
                for j in range(nboot):
                    sample = rng.choice(vals, size=n_pix_valid[i], replace=True)
                    boot[j] = np.nanmedian(sample)

                booterr[i] = 0.5 * (
                    np.nanpercentile(boot, 84) - np.nanpercentile(boot, 16)
                )

        prefix = f"ann{which}"

        setattr(self, f"{prefix}_median", med)
        setattr(self, f"{prefix}_mean", mean)
        setattr(self, f"{prefix}_p16", p16)
        setattr(self, f"{prefix}_p84", p84)
        setattr(self, f"{prefix}_booterr", booterr)
        setattr(self, f"{prefix}_n_pix_total", n_pix_total)
        setattr(self, f"{prefix}_n_pix_valid", n_pix_valid)
        setattr(self, f"{prefix}_frac_valid", frac_valid)

        if assign_to_sb:
            if which == 1:
                self.sb1 = med
                self.sb1_err = booterr
                self.sb1_snr = np.abs(self.sb1 / self.sb1_err)
            else:
                self.sb2 = med
                self.sb2_err = booterr
                self.sb2_snr = np.abs(self.sb2 / self.sb2_err)

            
    # def measure_phot_old(self):
    #     '''
    #     # alternative is to use ellipse from detect
    #     # then create apertures and measure flux

    #     # rmax is max radius to measure ellipse
    #     # could cut this off based on SNR
    #     # or could cut this off based on enclosed flux?
    #     # or could cut off based on image dimension, and do the cutting afterward
        
    #     #rmax = 2.5*self.sma
    #     '''
        
    #     '''
    #     this is how becky set the apertures
    #     a = [0]
    #     for i in range(1,500)
    #     a.append(a[i-1] + hwhm + (hwhm*i*.1))
        
    #     '''

    #     # initialize conditions to implement a stopping radius
    #     snr_stop = 5
    #     snr_consecutive = 2
    #     low_snr_count = 0

    #     prev_flux1 = None
    #     prev_area = None
    #     prev_flux2 = None
        
    #     # rmax is set according to the image dimensions
    #     # look for where the semi-major axis hits the edge of the image
    #     # could be on side (limited by x range) or on top/bottom (limited by y range)
    #     # 
    #     #print('xcenter, ycenter, theta = ',self.xcenter, self.ycenter,self.theta)
    #     rmax = np.min([(self.ximage_max - self.xcenter)/abs(np.cos(self.theta)),\
    #                    (self.yimage_max - self.ycenter)/abs(np.sin(self.theta))])
    #     ct = max(1e-6, abs(np.cos(self.theta)))
    #     st = max(1e-6, abs(np.sin(self.theta)))
    #     rmax = np.min([(self.ximage_max - self.xcenter) / ct,
    #                        (self.yimage_max - self.ycenter) / st,
    #                        self.xcenter / ct,
    #                        self.ycenter / st,
    #                        ])
    #     #print('print rmax, ximage_max, image.shape = ',rmax,self.ximage_max,self.image.shape)
    #     '''
    #     this is how becky set the apertures
    #     a = [0]
    #     for i in range(1,500):
    #     a.append(a[i-1] + hwhm + (hwhm*i*.1))
        
    #     '''

    #     # TODO - update apertures to make use of input apertures
    #     index = np.arange(80) # why do we need 80 apertures???
    #     apertures = (index+1)*.5*self.fwhm*(1+(index+1)*.1)
    #     #apertures = (index+1)*self.fwhm*(1+(index+1)*.1)
    #     # cut off apertures at edge of image
    #     self.apertures_a = apertures[apertures < rmax]
    #     print(f"\nNumber of apertures = {len(index)}\n")
    #     #print('number of apertures = ',len(self.apertures_a))
    #     #self.apertures_a = np.linspace(3,rmax,40)
    #     self.apertures_b = (1.-self.eps)*self.apertures_a
    #     self.area = np.pi*self.apertures_a*self.apertures_b # area of each ellipse


    #     self.flux1 = np.zeros(len(self.apertures_a),'f')
    #     self.flux1_err = np.zeros(len(self.apertures_a),'f')
    #     if self.image2_flag:
    #         self.flux2 = np.zeros(len(self.apertures_a),'f')
    #         self.flux2_err = np.zeros(len(self.apertures_a),'f')
    #     self.allellipses = []

    #     self.snr_total = [] # total snr in aperture
    #     self.snr_per_pixel = [] # includes poisson noise from galaxy
    #     self.snr_image_units = [] # ave/sb to sky noise
    #     self.snr_total2 = [] # total snr in aperture
    #     self.snr_per_pixel2 = [] # includes poisson noise from galaxy
    #     self.snr_image_units2 = [] # ave/sb to sky noise
        
    #     for i in range(len(self.apertures_a)):
 
    #         # EllipticalAperture takes rotation angle in radians, CCW from +x axis
    #         ap = EllipticalAperture((self.xcenter, self.ycenter),self.apertures_a[i],self.apertures_b[i],self.theta)#,ai,bi,theta) for ai,bi in zip(a,b)]
    #         self.allellipses.append(ap)

    #         if self.mask_flag:
    #             # check for nans, and add them to the mask
    #             nan_mask = ~np.isfinite(self.image)
    #             combined_mask =  self.boolmask | nan_mask
    #             self.phot_table1 = aperture_photometry(self.image, ap, mask=combined_mask)
    #             if self.image2_flag:
    #                 self.phot_table2 = aperture_photometry(self.image2, ap, mask=combined_mask)
    #         else:
    #             # subpixel is the method used by Source Extractor
    #             self.phot_table1 = aperture_photometry(self.image, ap, method = 'subpixel', subpixels=5)
    #             if self.image2_flag:
    #                 self.phot_table2 = aperture_photometry(self.image2, ap, method = 'subpixel', subpixels=5)

            
    #         self.flux1[i] = self.phot_table1['aperture_sum'][0]
    #         # calculate noise
    #         self.flux1_err[i] = self.get_noise_in_aper(self.flux1[i], self.area[i])

    #         # --- SNR-based truncation using annulus SNR (R band) ---
    #         if i == 0:
    #             dF = self.flux1[i]
    #             dA = self.area[i] 
    #         else:
    #             dF = self.flux1[i] - prev_flux1
    #             dA = self.area[i] - prev_area
            

    #         # what Becky did
    #         # median sb in annulus as signal
    #         # compared with noise_per_pixel = sqrt(sky_uncertainty**2 + median_sb)
    #         # snr_per_pixel = median_sb/noise

    #         ave_sb_adu = dF/dA
    #         noise_per_pixel_adu = np.sqrt((self.sky_noise*self.gain)**2 + self.gain*np.abs(ave_sb_adu))/self.gain # does not account properly for gain...
    #         snr_per_pixel = ave_sb_adu/noise_per_pixel_adu

    #         sigma_ann = self.get_noise_in_aper(dF, dA)
    #         snr_ann =  dF / sigma_ann if (sigma_ann is not None and np.isfinite(sigma_ann) and sigma_ann > 0) else -np.inf

    #         # testing measurements in observed units only
    #         # compare ave sb in image units to sky_noise (measured from image, also in image units)

    #         snr_image_units = ave_sb_adu/self.sky_noise
    #         #print(f"DEBUG: a(pix)={self.apertures_a[i]:5.1f},sma(arc)={(self.pixel_scale * self.apertures_a[i]):5.1f}, snr_image_units={snr_image_units:.1f},snr_per_pixel={snr_per_pixel:.1f},snr_ann={snr_ann:.1f}, dF={dF:.1f},sigma_ann={sigma_ann:.1e}, sky_noise={self.sky_noise:.1e}, dA={dA:.1f}")
    #         self.snr_total.append(snr_ann)
    #         self.snr_per_pixel.append(snr_per_pixel)
    #         self.snr_image_units.append(snr_image_units)
    #         # if snr_ann < snr_stop:
    #         # #if snr_per_pixel < snr_stop:                
    #         #     low_snr_count += 1
    #         #     if low_snr_count >= snr_consecutive:
    #         #         # truncate arrays to i (inclusive) and stop
    #         #         n = i + 1
    #         #         self.apertures_a = self.apertures_a[:n]
    #         #         self.apertures_b = self.apertures_b[:n]
    #         #         self.area = self.area[:n]
    #         #         self.flux1 = self.flux1[:n]
    #         #         self.flux1_err = self.flux1_err[:n]
    #         #         if self.image2_flag:
    #         #             self.flux2 = self.flux2[:n]
    #         #             self.flux2_err = self.flux2_err[:n]
    #         #         self.allellipses = self.allellipses[:n]
    #         #         break
    #         # else:
    #         #     low_snr_count = 0


            
    #         if self.image2_flag:
    #             self.flux2[i] = self.phot_table2['aperture_sum'][0]
    #             self.flux2_err[i] = self.get_noise_in_aper(self.flux2[i], self.area[i])
    #             if i == 0:
    #                 dF = self.flux2[i] 
    #                 dA = self.area[i] 
    #             else:
    #                 dF = self.flux2[i] - prev_flux1
    #                 dA = self.area[i] - prev_area

    #             ave_sb_adu = dF/dA
    #             noise_per_pixel_adu = np.sqrt((self.sky_noise*self.gain)**2 + self.gain*np.abs(ave_sb_adu))/self.gain # does not account properly for gain...
    #             snr_per_pixel = ave_sb_adu/noise_per_pixel_adu

    #             sigma_ann = self.get_noise_in_aper(dF, dA)
    #             snr_ann =  dF / sigma_ann if (sigma_ann is not None and np.isfinite(sigma_ann) and sigma_ann > 0) else -np.inf

    #             snr_image_units = ave_sb_adu/self.sky_noise
    #             self.snr_total2.append(snr_ann)
    #             self.snr_per_pixel2.append(snr_per_pixel)
    #             self.snr_image_units2.append(snr_image_units)
    #             prev_flux2 = self.flux2[i]

    #         prev_flux1 = self.flux1[i]
    #         prev_area = self.area[i]

    #     self.snr_total = np.array(self.snr_total)
    #     self.snr_per_pixel = np.array(self.snr_per_pixel)
    #     self.snr_image_units = np.array(self.snr_image_units)
    #     self.snr_total2 = np.array(self.snr_total2)
    #     self.snr_per_pixel2 = np.array(self.snr_per_pixel2)
    #     self.snr_image_units2 = np.array(self.snr_image_units2)
            
    #     print(f"DEBUG: len(flux1)={len(self.flux1)}, len(flux2)={len(self.flux2)}")
    def draw_phot_apertures(self,plotname=None):
        ''' matplotlib plotting to show apertures; provide a plot name to save the output figure   '''
        tbl1 = self.cat.to_table()
        cat = self.cat
        r=3.
        apertures = []
        norm = ImageNormalize(stretch=SqrtStretch())
        plt.figure()
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(8, 6))
        clipped_data = sigma_clip(self.image,sigma_lower=5,sigma_upper=5)#,grow=10)
        norm = simple_norm(clipped_data, stretch='asinh',percent=99)
        
        #display_image(self.image)
        ax1.imshow(self.image, origin='lower', cmap='Greys_r', norm=norm)
        ax1.set_title('Data')
        #cmap = segm_deblend.make_cmap(random_state=12345)
        ax2.imshow(self.segmentation.data, origin='lower')
        ax2.set_title('Segmentation Image')
        # plot a subset of apertures
        nap = len(self.allellipses)
        plotaps = np.array([0,nap//2,-1],'i')
        for i in plotaps:
            aperture = self.allellipses[i]
            try:
                aperture.plot(axes=ax1, color='c', lw=1.5)
                aperture.plot(axes=ax2, color='white', lw=1.5)
            except ValueError: # photutils version 2.2.0
                aperture.plot(ax=ax1, color='c', lw=1.5)
                aperture.plot(ax=ax2, color='white', lw=1.5)
            
        if plotname is not None:
            plt.savefig(plotname)
            plt.close()



    def check_profile_peak(self, peak_tol_pix=2.0, frac_tol=0.02):
        """
        Check whether the r-band surface-brightness profile peaks near the center.

        Parameters
        ----------
        peak_tol_pix : float
            Maximum semi-major axis (in pixels) within which the profile peak
            is still considered central.
        frac_tol : float
            Fractional tolerance: if the innermost SB is within this fraction
            of the maximum SB, do not flag as noncentral.
        """
        self.r_profile_peak_bin = -1
        self.r_profile_peak_sma = np.nan
        self.r_profile_peak_sb = np.nan
        self.r_profile_noncentral_peak = False

        if not hasattr(self, "apertures_a") or not hasattr(self, "sb1"):
            return

        a = np.asarray(self.apertures_a, dtype=float)
        sb = np.asarray(self.sb1, dtype=float)

        good = np.isfinite(a) & np.isfinite(sb)
        if np.sum(good) == 0:
            return

        a_good = a[good]
        sb_good = sb[good]

        order = np.argsort(a_good)
        a_good = a_good[order]
        sb_good = sb_good[order]

        imax = int(np.argmax(sb_good))
        amax = float(a_good[imax])
        sbmax = float(sb_good[imax])
        sb0 = float(sb_good[0])

        self.r_profile_peak_bin = imax
        self.r_profile_peak_sma = amax
        self.r_profile_peak_sb = sbmax

        # Accept if the maximum is close enough to the center
        if amax <= peak_tol_pix:
            self.r_profile_noncentral_peak = False
            return

        # Also accept if the innermost point is nearly as high as the maximum
        if np.isfinite(sb0) and np.isfinite(sbmax) and (sbmax > 0):
            close_to_central = ((sbmax - sb0) / sbmax) <= frac_tol
            if close_to_central:
                self.r_profile_noncentral_peak = False
                return

        self.r_profile_noncentral_peak = True

    def get_filter_properties(self):
        try:
            self.filter_cwavelength_A = float(self.header['FILTWCEN'])
            self.filter_width_A = float(self.header['FILTWID'])
            print(f"DEBUG: got cwave = {self.filter_cwavelength_A:.2f} in header")
        except KeyError:
            print("WARNING: no center wavelength in header FILTWCEN")
            self.filter_cwavelength_A = None
            self.filter_width_A = None

        if self.header2 is not None:
            try:
                self.filter2_cwavelength_A = self.header2['FILTWCEN']
                self.filter2_width_A = self.header2['FILTWID']
                print(f"DEBUG: got cwave2 = {self.filter2_cwavelength_A:.2f} in header")
            except KeyError:
                print("WARNING: no center wavelength in header FILTWCEN")
                self.filter2_cwavelength_A = None
                self.filter2_width_A = None
            
    def convert_units(self):
        '''
        ###########################################################
        ### SET UP INITIAL PARAMETERS TO CALCULATE CONVERSION
        ### FROM ADU/S TO PHYSICAL UNITS
        ###########################################################
        '''

        self.pixel_scale = imutils.get_pixel_scale(self.header)

        # -- make use of newly calculated filter centers and widths
        # -- should be stored in the image header and read in init
        self.get_filter_properties()

        if self.filter_cwavelength_A is not None:
            cwave = self.filter_cwavelength_A * 1.e-10 # convert A to m
            dwave = self.filter_width_A * 1.e-10 # convert A to m
        else:
            # fall back on filter dictionaries, but use with caution!
            print("WARNING: no filter information - using outdated dictionaries!")
            try:
                cwave = central_wavelength[self.header["FILTER"]] * 1.e-10
                dwave = dwavelength[self.header["FILTER"]] * 1.e-10
            except KeyError:
                cwave = 6500. * 1.e-10
                dwave = 1500. * 1.e-10
                                            
        # multiply by bandwidth of filter to convert from Jy to erg/s/cm^2
        bandwidth1 = 3.e8*dwave/cwave**2
        self.uconversion1 = 3631.*10**(self.magzp/-2.5)*1.e-23*bandwidth1

        
        if self.filter2_cwavelength_A is not None:
            cwave = self.filter2_cwavelength_A * 1.e-10 # convert A to m
            dwave = self.filter2_width_A * 1.e-10 # convert A to m
        else:
            # fall back on filter dictionaries, but use with caution!
            print("WARNING: no filter information - using outdated dictionaries!")
            try:
                cwave = central_wavelength[self.header2["FILTER"]] * 1.e-10
                dwave = dwavelength[self.header2["FILTER"]] * 1.e-10
            except KeyError:
                cwave = 6600. * 1.e-10
                dwave = 80. * 1.e-10
                
        bandwidth2 = 3.e8*dwave/(cwave)**2
        try:
            self.magzp2 = float(self.header2['PHOTZP'])
            self.uconversion2 = 3631.*10**(self.magzp2/-2.5)*1.e-23*bandwidth2
        except:
            # use 25 as default ZP if none is provided in header
            self.uconversion2 = 3631.*10**(25/-2.5)*1.e-23*bandwidth2
            print("WARNING: no PHOTZP keyword in image2 header. \nAssuming ZP=22.5")                
            self.magzp2 = 22.5
        #else:
        #    self.uconversion2 = None
            
 
        if self.image2_flag:
            fr = self.filter_ratio
            self.uconversion2b = fr * self.uconversion1 #if fr is not None else np.nan
        #if self.filter_ratio is not None:
        #    if self.image2_flag:
        #        self.uconversion2b = self.filter_ratio*self.uconversion1
        #else:
        #    self.uconversion2b = None
            
        ###########################################################
        ### CONVERT UNITS TO
        ### FLUX -> ERG/S/CM^2
        ### FLUX -> MAG
        ### SURFACE BRIGHTNESS -> ERG/S/CM^2/ARCSEC^2
        ### SURFACE BRIGHTNESS -> MAG/ARCSEC^2
        ###########################################################
        self.sky_noise_erg = self.sky_noise*self.uconversion1/self.pixel_scale**2
        self.flux1_erg = self.uconversion1*self.flux1
        self.flux1_err_erg = self.uconversion1*self.flux1_err
        self.source_sum_erg = self.uconversion1*self.source_sum
        self.source_sum_mag = self.magzp - 2.5*np.log10(self.source_sum)
        self.sb1_erg_sqarcsec = self.uconversion1*self.sb1/self.pixel_scale**2
        self.sb1_erg_sqarcsec_err = self.uconversion1*self.sb1_err/self.pixel_scale**2

        # limit mag calculations to values with positive values of flux/sb
        self.mag1 = np.full_like(self.flux1, np.nan)
        self.mag1_err = np.full_like(self.flux1, np.nan)
        good = self.flux1 > 0
        self.mag1[good] = self.magzp - 2.5*np.log10(self.flux1[good])
        self.mag1_err[good] = self.mag1[good] - (self.magzp - 2.5*np.log10(self.flux1[good] + self.flux1_err[good]))
        

        self.sb1_mag_sqarcsec = np.full_like(self.sb1, np.nan)
        self.sb1_mag_sqarcsec_err = np.full_like(self.sb1, np.nan)
        sb_arcsec = self.sb1/self.pixel_scale**2
        good = self.sb1 > 0
        self.sb1_mag_sqarcsec[good] = self.magzp - 2.5*np.log10(sb_arcsec[good])
        self.sb1_mag_sqarcsec_err[good] = self.sb1_mag_sqarcsec[good] - (self.magzp - 2.5*np.log10((self.sb1[good] + self.sb1_err[good])/self.pixel_scale**2))
        
        if self.image2_flag and (self.uconversion2 is not None):
            self.flux2_erg = self.uconversion2*self.flux2
            self.flux2_err_erg = self.uconversion2*self.flux2_err
            self.source_sum2 = self.cat2.segment_flux[self.objectIndex]
            self.source_sum2_erg = self.uconversion2*self.cat2.segment_flux[self.objectIndex]
            self.source_sum2_mag = self.magzp2 - 2.5*np.log10(self.source_sum2)
            
            # limit mag calculations to values with positive values of flux/sb
            self.mag2 = np.full_like(self.flux2, np.nan)
            self.mag2_err = np.full_like(self.flux2, np.nan)
            good = self.flux2 > 0
            self.mag2[good] = self.magzp2 - 2.5*np.log10(self.flux2[good])
            self.mag2_err[good] = self.mag2[good] - (self.magzp2 - 2.5*np.log10(self.flux2[good] + self.flux2_err[good]))
        

            self.sb2_mag_sqarcsec = np.full_like(self.sb2, np.nan)
            self.sb2_mag_sqarcsec_err = np.full_like(self.sb2, np.nan)
            sb2_arcsec = self.sb2/self.pixel_scale**2
            good = self.sb2 > 0
            self.sb2_mag_sqarcsec[good] = self.magzp2 - 2.5*np.log10(sb2_arcsec[good])
            self.sb2_mag_sqarcsec_err[good] = self.sb2_mag_sqarcsec[good] - (self.magzp2 - 2.5*np.log10((self.sb2[good] + self.sb2_err[good])/self.pixel_scale**2))

            self.sb2_erg_sqarcsec = self.uconversion2*self.sb2/self.pixel_scale**2
            self.sb2_erg_sqarcsec_err = self.uconversion2*self.sb2_err/self.pixel_scale**2
            
            
            # this next set uses the filter ratio and the filter 1 flux conversion to
            # convert narrow-band flux (filter 2) to physical units.
            #if self.uconversion2b:
            #    conversion = self.uconversion2b
            #    self.flux2_erg = conversion*self.flux2
            #    self.flux2_err_erg = conversion*self.flux2_err
            #    self.sb2_erg_sqarcsec = self.uconversion2*self.sb2/self.pixel_scale**2
            #    self.sb2_erg_sqarcsec_err = self.uconversion2*self.sb2_err/self.pixel_scale**2

                
            #self.sb2_mag_sqarcsec = self.magzp2 - 2.5*np.log10(conversion*self.sb2/self.pixel_scale**2)
                #self.sb2_mag_sqarcsec_err = self.sb2_mag_sqarcsec - (self.magzp2 - 2.5*np.log10(conversion*(self.sb2+self.sb2_err)/self.pixel_scale**2))
                
    def write_phot_tables(self):
        '''
        write out photometry for image and image2 in ascii format
        '''
        
        # radius enclosed flux
        outfile = open(self.image_name.split('.fits')[0]+'_phot.dat','w')#used to be _phot.dat, but changing it to .dat so that it can be read into code for ellipse profiles

        #outfile.write('# X_IMAGE Y_IMAGE ELLIPTICITY THETA_J2000 \n')
        #outfile.write('# %.2f %.2f %.2f %.2f \n'%(self.xcenter,self.ycenter,self.eps,self.theta))
        outfile.write('# radius flux flux_err sb sb_err sb_snr flux_erg flux_erg_err mag mag_err sb_ergsqarc sb_err_ergsqarc sb_magsqarc sb_err_magsqarc \n')
        for i in range(len(self.apertures_a)):
            s='%.2f %.3e %.3e %.3e %.3e %.3e %.3e %.3e %.3e %.3e %.3e %.3e %.3e %.3e '% \
                          (self.apertures_a[i],self.flux1[i],self.flux1_err[i],\
                           self.sb1[i], self.sb1_err[i], \
                          self.sb1_snr[i], \
                          self.flux1_erg[i], self.flux1_err_erg[i],\
                          self.mag1[i], self.mag1_err[i], \
                          self.sb1_erg_sqarcsec[i],self.sb1_erg_sqarcsec[i], \
                          self.sb1_mag_sqarcsec[i],self.sb1_mag_sqarcsec[i])
            s=s+'\n'
            outfile.write(s)
        outfile.close()

        if self.image2_flag:
            # write out photometry for h-alpha
            # radius enclosed flux
            outfile = open(self.image2_name.split('.fits')[0]+'_phot.dat','w')#used to be _phot.dat, but changing it to .dat so that it can be read into code for ellipse profiles
    
            #outfile.write('# X_IMAGE Y_IMAGE ELLIPTICITY THETA_J2000 \n')
            #outfile.write('# %.2f %.2f %.2f %.2f \n'%(self.xcenter,self.ycenter,self.eps,self.theta))
            s = '# radius flux flux_err sb sb_err sb_snr flux_erg flux_erg_err mag mag_err sb_ergsqarc sb_err_ergsqarc sb_magsqarc sb_err_magsqarc'
            if self.uconversion2b:
                s = s +' fluxb_erg fluxb_erg_err sbb_ergsqarc sbb_err_ergsqarc sbb_magsqarc sbb_err_magsqarc'
            s = s + '\n'
            outfile.write(s)
            for i in range(len(self.apertures_a)):
                s = '%.2f %.3e %.3e %.3e %.3e %.3e %.3e %.3e %.3e %.3e %.3e %.3e %.3e %.3e '% \
                              (self.apertures_a[i],self.flux2[i],self.flux2_err[i],\
                               self.sb2[i], self.sb2_err[i],self.sb2_snr[i],\
                              self.flux2_erg[i], self.flux2_err_erg[i],\
                              self.mag2[i], self.mag2_err[i], \
                              self.sb2_erg_sqarcsec[i],self.sb2_erg_sqarcsec[i], \
                              self.sb2_mag_sqarcsec[i],self.sb2_mag_sqarcsec[i])
                if self.uconversion2b:
                    s=s+' %.3e %.3e %.3e %.3e %.3e %.3e'% \
                      (self.flux2b_erg[i], self.flux2b_err_erg[i],\
                      self.sb2b_erg_sqarcsec[i],self.sb2b_erg_sqarcsec[i], \
                      self.sb2b_mag_sqarcsec[i],self.sb2b_mag_sqarcsec[i])
                s = s+'\n'
                outfile.write(s)

            outfile.close()


    def _build_phot_table(
        self,
        flux,
        flux_err,
        sb,
        sb_err,
        sb_snr,
        flux_erg,
        flux_err_erg,
        mag,
        mag_err,
        sb_erg_sqarcsec,
        sb_erg_sqarcsec_err,
        sb_mag_sqarcsec,
        sb_mag_sqarcsec_err,
        snr_total,
        snr_per_pixel,
        snr_image_units,
        area_unmasked=None,
        masked_fraction=None,
    ):
        """
        Build one photometry table (R or image2).

        Each row corresponds to one elliptical aperture ordered by increasing
        semi-major axis. Flux quantities are cumulative within the aperture.
        Surface-brightness quantities are averaged over the unmasked aperture area.
        """

        values = {
            "ap_index": np.arange(len(self.apertures_a)),
            "sma_arcsec": self.apertures_a * self.pixel_scale,
            "sma_pix": self.apertures_a,
            "area_total_pix": self.area_total,
            "area_unmasked_pix": self.area_unmasked if area_unmasked is None else area_unmasked,
            "masked_fraction": self.masked_fraction if masked_fraction is None else masked_fraction,
            "flux_cum": flux,
            "flux_cum_err": flux_err,
            "sb_avg": sb,
            "sb_avg_err": sb_err,
            "sb_avg_snr": sb_snr,
            "flux_cgs": flux_erg,
            "flux_cgs_err": flux_err_erg,
            "mag_cum": mag,
            "mag_cum_err": mag_err,
            "sb_cgs_arcsec2": sb_erg_sqarcsec,
            "sb_cgs_arcsec2_err": sb_erg_sqarcsec_err,
            "sb_mag_arcsec2": sb_mag_sqarcsec,
            "sb_mag_arcsec2_err": sb_mag_sqarcsec_err,
            "snr_total": snr_total,
            "snr_per_pixel": snr_per_pixel,
            "snr_image_units": snr_image_units,
        }

        columns = [
            Column(values[name], name=name, unit=unit, description=desc)
            for name, unit, desc in PHOT_TABLE_SCHEMA
        ]

        return Table(columns)
            


    def write_phot_fits_tables(self, prefix=None):
        """Write out photometry tables for image1 and image2 in FITS format."""

        def _outfile(image_name):
            stem = image_name.split(".fits")[0]
            if prefix is None:
                return stem + "_phot.fits"
            return stem + f"-{prefix}_phot.fits"

        # --- image1 table ---
        t1 = self._build_phot_table(
            flux=self.flux1,
            flux_err=self.flux1_err,
            sb=self.sb1,
            sb_err=self.sb1_err,
            sb_snr=self.sb1_snr,
            flux_erg=self.flux1_erg,
            flux_err_erg=self.flux1_err_erg,
            mag=self.mag1,
            mag_err=self.mag1_err,
            sb_erg_sqarcsec=self.sb1_erg_sqarcsec,
            sb_erg_sqarcsec_err=self.sb1_erg_sqarcsec_err,
            sb_mag_sqarcsec=self.sb1_mag_sqarcsec,
            sb_mag_sqarcsec_err=self.sb1_mag_sqarcsec_err,
            snr_total=self.snr_total,
            snr_per_pixel=self.snr_per_pixel,
            snr_image_units=self.snr_image_units,
        )

        t1.meta["IMAGE"] = self.image_name
        t1.meta["BAND"] = "image1"
        t1.meta["PIXELSCL"] = self.pixel_scale

        t1.write(_outfile(self.image_name), format="fits", overwrite=True)
        self.photfile = _outfile(self.image_name)
        # --- image2 table ---
        if self.image2_flag:
            t2 = self._build_phot_table(
                area_unmasked=self.area_unmasked2,
                masked_fraction=self.masked_fraction2,
                flux=self.flux2,
                flux_err=self.flux2_err,
                sb=self.sb2,
                sb_err=self.sb2_err,
                sb_snr=self.sb2_snr,
                flux_erg=self.flux2_erg,
                flux_err_erg=self.flux2_err_erg,
                mag=self.mag2,
                mag_err=self.mag2_err,
                sb_erg_sqarcsec=self.sb2_erg_sqarcsec,
                sb_erg_sqarcsec_err=self.sb2_erg_sqarcsec_err,
                sb_mag_sqarcsec=self.sb2_mag_sqarcsec,
                sb_mag_sqarcsec_err=self.sb2_mag_sqarcsec_err,
                snr_total=self.snr_total2,
                snr_per_pixel=self.snr_per_pixel2,
                snr_image_units=self.snr_image_units2,
            )

            t2.meta["IMAGE"] = self.image2_name
            t2.meta["BAND"] = "image2"
            t2.meta["PIXELSCL"] = self.pixel_scale

            t2.write(_outfile(self.image2_name), format="fits", overwrite=True)
            self.photfile2 = _outfile(self.image2_name)


    def write_phot_fits_table1_simple(self, prefix=None):
        ''' write out photometry for image and image2 in fits format '''

        if prefix is None:
             outfile = self.image_name.split('.fits')[0]+'_phot.fits'
        else:
             outfile = self.image_name.split('.fits')[0]+'-'+prefix+'_phot.fits'
        print('photometry outfile = ',outfile)

        data = [self.apertures_a*self.pixel_scale,self.apertures_a, \
             self.flux1,self.flux1_err,\
             self.sb1, self.sb1_err, \
             self.sb1_snr]
             #self.flux1_erg, self.flux1_err_erg,\
             #self.mag1, self.mag1_err, \
             #self.sb1_erg_sqarcsec,self.sb1_erg_sqarcsec_err, \
             #self.sb1_mag_sqarcsec,self.sb1_mag_sqarcsec_err]

        names = ['sma_arcsec','sma_pix','flux','flux_err',\
                 'sb', 'sb_err', \
                 'sb_snr', ]

        units = [u.arcsec,u.pixel,u.adu/u.s,u.adu/u.s, \
                 u.adu/u.s/u.pixel**2, u.adu/u.s/u.pixel**2, '']


        #self.sky_noise,self.sky_noise_erg]
        #'sky_noise_ADU_sqpix','sky_noise_erg_sqarcsec']
        #u.adu/u.s/u.pixel**2,u.erg/u.s/u.cm**2/u.arcsec**2]        
        columns = []
        for i in range(len(data)):
            columns.append(Column(data[i],name=names[i],unit=units[i]))
        
        t = Table(columns)
        t.write(outfile, format='fits', overwrite=True)
    def write_phot_fits_table2_simple(self, prefix=None):
        """ write out phot for second image only - don't want to overwrite R phot """
        if prefix is None:
             outfile = self.image_name.split('.fits')[0]+'_phot.fits'
        else:
             outfile = self.image_name.split('.fits')[0]+'-'+prefix+'_phot.fits'
        
        if self.image2_flag:
            # write out photometry for h-alpha
            # radius enclosed flux
            if prefix is None:
                outfile = self.image2_name.split('.fits')[0]+'_phot.fits'
            else:
                outfile = self.image2_name.split('.fits')[0]+'-'+prefix+'_phot.fits'
    
            data = [self.apertures_a*self.pixel_scale*3600,self.apertures_a, \
                self.flux2,self.flux2_err,\
                self.sb2, self.sb2_err, \
                self.sb2_snr]
            names = ['sma_arcsec','sma_pix','flux','flux_err',\
                'sb', 'sb_err', \
                'sb_snr']
            units = [u.arcsec,u.pixel,u.adu/u.s,u.adu/u.s, \
                 u.adu/u.s/u.pixel**2, u.adu/u.s/u.pixel**2, '']
            columns = []
            for i in range(len(data)):
                columns.append(Column(data[i],name=names[i],unit=units[i]))
            self.tab2_simple = Table(columns)
            self.tab2_simple.write(outfile, format='fits', overwrite=True)


    def draw_phot_results(self):
        ''' DRAW RESULTING FIT ON R-BAND CUTOUT, for gui '''
        markcolor='cyan'
        objlist=[]
        markwidth=1.5

        if hasattr(self, "xcenter") and hasattr(self, "ycenter"):
            xc = self.xcenter
            yc = self.ycenter

        elif hasattr(self, "xcenter_best") and hasattr(self, "ycenter_best"):
            xc = self.xcenter_best
            yc = self.ycenter_best

        else:
            print("WARNING: Could not find a center to use for the ellipse")
            return


        for sma in self.apertures_a:
            obj = self.image_frame.dc.Ellipse(xc,yc,sma, sma*(1-self.eps), rot_deg = np.degrees(self.theta), color=markcolor,linewidth=markwidth)
            objlist.append(obj)
            #print(self.xcenter,self.ycenter,sma, sma*(1-self.eps), self.theta, np.degrees(self.theta))
        self.markhltag = self.image_frame.canvas.add(self.image_frame.dc.CompoundObject(*objlist))
        self.image_frame.fitsimage.redraw()
        
    def draw_phot_results_mpl(self,show=False,ellipse_color='white'):
        ''' draw results in matplotlib figure '''
        norm = ImageNormalize(stretch=SqrtStretch())
        plt.figure()
        plt.imshow(self.masked_image, cmap='Greys_r', norm=norm, origin='lower')

        if hasattr(self, "xcenter") and hasattr(self, "ycenter"):
            xc = self.xcenter
            yc = self.ycenter

        elif hasattr(self, "xcenter_best") and hasattr(self, "ycenter_best"):
            xc = self.xcenter_best
            yc = self.ycenter_best

        else:
            print("WARNING: Could not find a center to use for the ellipse")
            return
        
        apertures = []
        for sma in self.apertures_a:
            apertures.append(EllipticalAperture((xc,yc),sma, sma*(1-self.eps), theta = self.theta))
            
        for aperture in apertures:
            aperture.plot(color=ellipse_color,lw=1.5)
        plt.title(os.path.basename(self.image_name).split('.fits')[0])
        print("Saving figure ",self.image_name.split('.fits')[0]+'_phot_apertures.png')
        plt.savefig(self.image_name.split('.fits')[0]+'_phot_apertures.png')
        if show:
            plt.show()
        else:
            plt.close()
    def plot_profiles(self):
        ''' enclosed flux and surface brightness profiles, save figure '''
        #plt.close("all")        
        plt.figure(figsize=(10,4))
        plt.subplots_adjust(wspace=.3)
        plt.subplot(2,2,1)
        #plt.plot(self.apertures_a,self.flux1,'bo')
        plt.errorbar(self.apertures_a,self.flux1,self.flux1_err,fmt='b.')
        plt.title('R-band')
        #plt.xlabel('semi-major axis (pixels)')
        plt.ylabel('Enclosed flux')
        plt.gca().set_yscale('log')
        if self.image2_flag:
            plt.subplot(2,2,2)
            plt.errorbar(self.apertures_a,self.flux2,self.flux2_err,fmt='b.')
            #plt.xlabel('semi-major axis (pixels)')
            plt.ylabel('Enclosed flux')
            plt.title('H-alpha')
            plt.gca().set_yscale('log')
        # plot surface brightness vs radius
        plt.subplot(2,2,3)
        #plt.plot(self.apertures_a,self.flux1,'bo')
        plt.errorbar(ring_radius(self.apertures_a),self.sb1,self.sb1_err,fmt='b.')
        plt.xlabel('semi-major axis (pixels)')
        plt.ylabel('Surface Brightess')
        plt.gca().set_yscale('log')
        if self.image2_flag:
            plt.subplot(2,2,4)
            plt.errorbar(ring_radius(self.apertures_a),self.sb2,self.sb2_err,fmt='b.')
            plt.xlabel('semi-major axis (pixels)')
            plt.ylabel('Surface Brightness')
            plt.gca().set_yscale('log')
        #plt.show()
        plt.savefig(self.image_name.split('.fits')[0]+'-enclosed-flux.png')
        plt.close()
    def plot_fancy_profiles(self, logx=False):
        # plot enclosed flux        
        fig = plt.figure(figsize=(10,4))
        plt.subplots_adjust(left=.15,bottom=.15,right=.95,top=.9,wspace=.3)

        labels = ['R','Halphax100']
        alphas = [1,.4,.6,.4]
        x = self.apertures_a*self.pixel_scale
        # surface brightness is the average of a ring, so plot it mid-ring
        xsb = ring_radius(self.apertures_a)*self.pixel_scale
        if self.image2_flag:
            fluxes = [self.flux1_erg,self.flux2_erg]
            flux_errs = [self.flux1_err_erg,self.flux2_err_erg]
            sbfluxes = [self.sb1_erg_sqarcsec,self.sb2_erg_sqarcsec]
            sbflux_errs = [self.sb1_erg_sqarcsec_err,self.sb2_erg_sqarcsec_err]
            
        else:
            fluxes = [self.flux1_erg]#,self.flux2_erg]
            flux_errs = [self.flux1_err_erg]#,self.flux2_err_erg]
            sbfluxes = [self.sb1_erg_sqarcsec]
            sbflux_errs = [self.sb1_erg_sqarcsec_err]

        plt.subplot(1,2,1)
        plotflag = self.snr_per_pixel > 2
        x = x[plotflag]
        for i,t in enumerate(fluxes):
            y0 = fluxes[i][plotflag]
            y1 = y0+flux_errs[i][plotflag]
            y2 = y0-flux_errs[i][plotflag]

            if (i == 1) + (i == 3):
                y0=y0*100
                y1 = y1*100
                y2 = y2*100
            #print(f"DEBUG: fancy plots flux, len(x)={len(x)}, len(y1)={len(y1)}, len(y2)={len(y2)}")
            plt.fill_between(x,y1,y2,label=labels[i],alpha=alphas[i],color=mycolors[i])
            # also plot line because you can't see the result when the error is small
            # this should fix issue #18 in Virgo github
            plt.plot(x,y0,'-',lw=2,color=mycolors[i])
            # and points
            plt.plot(x,y0, marker='o',color=mycolors[i])
        plt.xlabel('SMA (arcsec)',fontsize=16)
        plt.ylabel('Flux (erg/s/cm^2/Hz)',fontsize=16)
        plt.title(os.path.basename(self.image_name).replace('.fits',''))
        plt.gca().set_yscale('log')
        if logx:
            plt.gca().set_xscale('log')
        plt.legend(loc='lower right')

        plt.subplot(1,2,2)
        x = xsb[plotflag]

        for i,t in enumerate(sbfluxes):
            y0 = sbfluxes[i][plotflag]          
            y1 = y0+sbflux_errs[i][plotflag]
            y2 = y0-sbflux_errs[i][plotflag]

            if (i == 1) + (i == 3):
                y0=y0*100
                y1 = y1*100
                y2 = y2*100
            #print(f"DEBUG: fancy plots sb, len(x)={len(x)}, len(y1)={len(y1)}, len(y2)={len(y2)}")                
            plt.fill_between(x,y1,y2,label=labels[i],alpha=alphas[i],color=mycolors[i])
            # also plot line because you can't see the result when the error is small
            # this should fix issue #18 in Virgo github
            plt.plot(x,y0,'-',lw=2,color=mycolors[i])
            plt.plot(x,y0,marker='o',color=mycolors[i])
        plt.xlabel('SMA (arcsec)',fontsize=16)
        plt.ylabel('Surface Brightness',fontsize=16)

        plt.gca().set_yscale('log')
        if logx:
            plt.gca().set_xscale('log')        
        plt.legend(loc='upper right')
            
        plt.savefig(self.image_name.split('.fits')[0]+'_enclosed_flux_fancy.png')        
        plt.close(fig)


def run_ellipse_photometry(
    r_fits: str,
    cs_fits: str | None = None,
    mask_fits: str | None = None,
    image2_filter: str | None = None,
    filter_ratio: float | None = None,
    psf: str | None = None,
    psf_ha: str | None = None,
    objra: float | None = None,
    objdec: float | None = None,
    fixcenter: bool = False,
    run_statmorph: bool = False,
    write_prefix: str | None = None,
    logger=None,
    fileid=None,
    saturated_fits: str | None = None,
):
    """
    Headless elliptical photometry runner.
    Returns the ellipse instance so caller can inspect results.
    Writes phot tables via existing methods.
    """
    e = EllipsePhotometry(
        r_fits,
        image2=cs_fits,
        mask=mask_fits,
        use_mpl=False,
        image2_filter=image2_filter,
        filter_ratio=filter_ratio,
        psf=psf,
        psf_ha=psf_ha,
        objra=objra,
        objdec=objdec,
        fixcenter=fixcenter,
        logger=logger,
        fileid=fileid,
        saturated=saturated_fits,
    )

    e.run_for_gui(runStatmorphFlag=run_statmorph)

    # keep it simple: use your existing batch call
    #if run_statmorph:
    #    e.run_for_gui(runStatmorphFlag=True)   # (name is legacy but works)
    #else:
    #    e.run_two_image_phot()

    # If you want: allow prefixing output files without changing internal logic
    # (optional; you already have write_phot_fits_tables(prefix=...))
    if write_prefix is not None:
        e.write_phot_fits_tables(prefix=write_prefix)

    return e
