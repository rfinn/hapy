#!/usr/bin/env python

from astropy.io.fits import Header
import numpy as np

from astropy.io import fits
from astropy.stats import sigma_clipped_stats

from astropy.stats import SigmaClip
from photutils.segmentation import detect_threshold, detect_sources
from photutils.utils import circular_footprint


def reproject_image(
    infile,
    reffile,
    outname,
    overwrite=False,
    fill_value=np.nan,
    add_provenance=True,
):
    """
    Reproject infile onto the WCS/grid of reffile using flux-conserving
    adaptive reprojection.

    This is intended for calibrated science images where integrated flux
    should be preserved.
    """
    import os
    from pathlib import Path
    import numpy as np
    from astropy.io import fits
    from reproject import reproject_adaptive

    infile = Path(infile)
    reffile = Path(reffile)
    outname = Path(outname)

    if not infile.exists():
        raise FileNotFoundError(f"Input image not found: {infile}")
    if not reffile.exists():
        raise FileNotFoundError(f"Reference image not found: {reffile}")

    if outname.exists() and not overwrite:
        print(f"Reprojected image exists - not redoing it: {outname}")
        return outname

    outname.parent.mkdir(parents=True, exist_ok=True)

    tmpname = outname.with_suffix(outname.suffix + ".tmp")
    if tmpname.exists():
        tmpname.unlink()

    with fits.open(infile, memmap=False) as hin, fits.open(reffile, memmap=False) as href:
        ref_header = href[0].header.copy()

        outim, footprint = reproject_adaptive(
            hin,
            ref_header,
            conserve_flux=True,
        )

        outim = np.asarray(outim, dtype=np.float32)
        outim[footprint <= 0] = fill_value

        out_header = ref_header.copy()

        # Preserve useful calibration metadata from input image.
        for key in [
            "EXPTIME", "FILTER", "FILTER1", "FILTER2",
            "PHOTZP", "MAGZP", "PAN_FZP", "SKYMED", "SKYSTD",
            "BUNIT", "GAIN", "RDNOISE",
        ]:
            if key in hin[0].header:
                out_header[key] = hin[0].header[key]

        if add_provenance:
            out_header["REPROJ"] = (True, "Image was reprojected")
            out_header["REPRMETH"] = ("adaptive", "Reprojection method")
            out_header["R_CONSFL"] = (True, "Flux-conserving reprojection")
            out_header["REFFILE"] = (reffile.name, "Reference image for reprojection")
            out_header["SRCFILE"] = (infile.name, "Source image before reprojection")

        fits.writeto(
            tmpname,
            outim,
            out_header,
            overwrite=True,
            output_verify="silentfix",
        )

    os.replace(tmpname, outname)
    return outname
# def reproject_image(infile, reffile, outname):
#     """reproject infile to reffile image"""
    
#     if os.path.exists(outname):
#         print("reprojected image exists - not redoing it")
#         return
    
#     hinfile = fits.open(infile)
#     href = fits.open(reffile)
#     # reproject input to referece image
#     #outim,footprint = reproject_interp(hinfile,href[0].header)
#     outim,footprint = reproject_adaptive(hinfile,href[0].header, conserve_flux=True)

#     fits.writeto(outname,outim,href[0].header,overwrite=True)
#     hinfile.close()
#     href.close()

def estimate_sky_stats_photutils(
    data,
    weightimage=None,
    grow_radius=10,
    npixels=10,
    nsigma=2.0,
    clip_sigma=3.0,
    clip_maxiters=10,
):
    """
    Estimate (mean, median, std) of background using an object mask + sigma clipping.
    Returns floats. Does not modify data.
    """
    arr = np.asarray(data)

    # trivial cases
    if np.all(arr == 0):
        return 0.0, 0.0, 0.0
    if np.all(np.isnan(arr)):
        return np.nan, np.nan, 0.0

    user_mask = None
    if weightimage is not None:
        user_mask = (weightimage == 0)

    mask = get_object_mask_photutils(
        arr,
        grow_radius=grow_radius,
        npixels=npixels,
        nsigma=nsigma,
        user_mask=user_mask,
        sigma=clip_sigma,
        maxiters=clip_maxiters,
    )

    mean, median, std = sigma_clipped_stats(
        arr,
        sigma=clip_sigma,
        maxiters=clip_maxiters,
        mask=mask,
    )
    return float(mean), float(median), float(std)

def get_object_mask_photutils(
    data,
    grow_radius=10,
    npixels=10,
    weightimage=None,
    nsigma=2.0,
    sigma=3.0,
    maxiters=5,
):
    """
    Return boolean mask where True means 'exclude' (objects + bad pixels).
    weightimage: pixels with weight==0 are excluded.
    """
    data = np.asarray(data)

    base_mask = ~np.isfinite(data)
    if weightimage is not None:
        base_mask |= (np.asarray(weightimage) == 0)

    sigma_clip = SigmaClip(sigma=sigma, maxiters=maxiters)
    threshold = detect_threshold(data, nsigma=nsigma, sigma_clip=sigma_clip, mask=base_mask)

    segment_img = detect_sources(data, threshold, npixels=npixels, mask=base_mask)
    if segment_img is None:
        return base_mask

    footprint = circular_footprint(radius=grow_radius)
    obj_mask = segment_img.make_source_mask(footprint=footprint)

    return base_mask | obj_mask


def calculate_background_photutils(
    data,
    grow_radius=10,
    npixels=10,
    weightimage=None,
    nsigma=2.0,
    clip_sigma=3.0,
    clip_maxiters=5,
):
    """
    Estimate background mean/median/std using object mask + sigma clipping.
    """
    mask = get_object_mask_photutils(
        data,
        grow_radius=grow_radius,
        npixels=npixels,
        weightimage=weightimage,
        nsigma=nsigma,
        sigma=3.0,
        maxiters=clip_maxiters,
    )
    if weightimage is not None:
        goodmask = weightimage > 0
        badmask = ~goodmask
    else:
        badmask = np.zeros_like(data, 'bool')
    data = np.ma.array(data,mask=badmask)
    mean, median, std = sigma_clipped_stats(
        data,
        sigma=clip_sigma,
        maxiters=clip_maxiters,
        mask=mask,
    )
    return float(mean), float(median), float(std)


def find_saturated_pixels(data, weightimage, sky_median, sky_std, nsigma=5.0):
    """
    Return True for zero-weight pixels that still hold bright flux.

    When every exposure is flagged as saturated at a pixel, the coadd keeps the
    flux but gives it zero weight. Zero weight also marks chip gaps, seams and
    missing data, so a pixel must be nonzero and more than nsigma above the sky
    to count as saturated.
    """
    arr = np.asarray(data)

    if weightimage is None or not (np.isfinite(sky_median) and np.isfinite(sky_std)):
        return np.zeros(arr.shape, dtype=bool)

    good = np.isfinite(weightimage) & (weightimage > 0)
    with np.errstate(invalid="ignore"):
        bright = arr > (sky_median + nsigma * sky_std)

    return ~good & np.isfinite(arr) & (arr != 0) & bright


def estimate_and_subtract_sky(data, weightimage=None, subtract=True, **skycfg):
    """
    Estimate sky background using calculate_background_photutils and optionally subtract it.

    Zero-weight pixels are set to 0, except for saturated pixels (see
    find_saturated_pixels), which keep their values. They are never used to
    estimate the sky.

    Returns
    -------
    data_out : ndarray
        Sky-subtracted data (or copy of original if subtract=False).
    sky_median : float
        Estimated sky median (ADU).
    sky_std : float
        Estimated sky std (ADU/pix).
    """
    arr = np.asarray(data)

    # trivial cases
    if np.all(arr == 0):
        return arr.copy(), 0.0, 0.0
    if np.all(~np.isfinite(arr)):
        return arr.copy(), np.nan, 0.0

    mean, med, std = calculate_background_photutils(arr, weightimage=weightimage, **skycfg)

    # if med is not finite, do not subtract
    if not np.isfinite(med):
        return arr.copy(), float(med), float(std)
    if weightimage is not None:
        goodmask = np.isfinite(weightimage) & (weightimage > 0)
        goodmask |= find_saturated_pixels(arr, weightimage, med, std)
    else:
        goodmask = np.ones_like(arr,'bool')
    out = np.zeros_like(arr)
    if subtract:
        out[goodmask] = (arr[goodmask] - med)
    else:
        out[goodmask] = arr[goodmask]
        #out = arr.copy()
    return out, float(med), float(std)




def subtract_median_sky(data, getstd=False, getmedian=True, subtract=True, weightimage=None,
                        **skykw):
    """
    Backwards-compatible wrapper.
    **skykw passed to estimate_sky_stats_photutils (e.g., grow_radius, npixels, nsigma).
    """
    mean, median, std = estimate_sky_stats_photutils(data, weightimage=weightimage, **skykw)

    if subtract and np.isfinite(median):
        data = data - median  # do NOT modify input in-place unless you really want that

    if getstd:
        return data, median, std
    elif getmedian:
        return data, median
    else:
        return data

# def subtract_median_sky(data,getstd=False,getmedian=True,subtract=True,weightimage=None):
#     ''' 
#     subtract median sky from image data 

#     data: 2d array to estimate median for
#     weightimage = 2d array with zero values indicating pixels to ignore


#     '''
#     # check to see if data is all zeros
#     if np.all(data == 0):
#         median = 0
#         std = 0
#         return data,median,std
#     elif np.all(np.isnan(data)): # check to see if data is all nans
#         # return NAN values for median        
#         median = np.nan
#         std = 0
#         return data,median,std

#     if weightimage is not None:
#         image_mask = weightimage == 0 # like for mosaic
#         data = np.ma.array(data, mask=image_mask)

#     try:
#         from photutils import make_source_mask
#         mask = make_source_mask(data,nsigma=3,npixels=5,dilate_size=5)
#     except ImportError:
#         # check to see if all values in the data is zeros
#         threshold = detect_threshold(data, nsigma=3)
#         segmentation = detect_sources(data, threshold, npixels=5)        
#         #mask = segmentation.make_source_mask(data)
#         mask = segmentation.make_source_mask(size=5) # adds a dilation factor

#     #mask = make_source_mask(data,nsigma=3,npixels=5,dilate_size=5)
#     masked_data = np.ma.array(data,mask=mask)
#     #clipped_array = sigma_clip(masked_data,cenfunc=np.ma.mean)

#     # filled masked values with nans
#     nan_filled_data = masked_data.filled(np.nan)
    
#     mean,median,std = sigma_clipped_stats(nan_filled_data,sigma=3.0)# removing this ,cenfunc=np.ma.mean)
#     if subtract:
#         data -= median
#     if getstd:
#         return data,median,std
    
#     elif getmedian:
#         return data,median
    
#     else:
#         return data
    


# def subtract_median_sky(data,getstd=False,getmedian=True,subtract=True):
#     ''' subtract median sky from image data '''
#     try:
#         from photutils import make_source_mask
#         mask = make_source_mask(data,nsigma=3,npixels=5,dilate_size=5)
#         masked_data = np.ma.array(data,mask=mask)
#         #clipped_array = sigma_clip(masked_data,cenfunc=np.ma.mean)

#     except ImportError: # using a more recent version of photutils

#         from photutils.segmentation import SegmentationImage
#         from photutils.segmentation import detect_sources
#         from photutils.background import Background2D, MedianBackground

#         bkg_estimator = MedianBackground()

#         bkg = Background2D(data,(50, 50),filter_size=(3, 3), bkg_estimator=bkg_estimator)
#         threshold = 3 * bkg.background_rms
#         segmentation_image = detect_sources(data, threshold, npixels=10)
#         mask = segmentation_image.data > 0
#         mask = segmentation.make_source_mask(size=5) # adds a dilation factor        
#         masked_data = np.ma.array(data,mask=mask)
#     mean,median,std = sigma_clipped_stats(masked_data,sigma=3.0,cenfunc=np.ma.mean)
#     if subtract:
#         data -= median


#     if getstd:
#         return data,median,std
    
#     elif getmedian:
#         return data,median
    
#     else:
#         return data





def get_pixel_scale_chatgpt(wcs):
    """
    Compute pixel scale from WCS header.
    Assumes square pixels.
    """
    # cdelt in degrees, convert to arcsec
    if wcs.wcs.has_cd():
        cd = wcs.wcs.cd
        scale = np.sqrt(np.abs(cd[0,0]*cd[1,1] - cd[0,1]*cd[1,0])) * 3600.0
    else:
        scale = np.abs(wcs.wcs.cdelt[0]) * 3600.0
    return scale


#def get_pixel_scale(header):
#    hwcs = WCS(header)
#    pixelscale = None
#    try:
#        pixelscale = get_pixel_scale_chatgpt(hwcs)
#    except:
#        try:
#            pixelscale = np.abs(float(header['CD1_1']))*3600. # convert deg/pix to arcsec/pixel
#        except KeyError:
#            pixelscale = np.abs(float(header['PC1_1']))*3600. # Siena pipeline from astronometry.net
#    return pixelscale


def get_pixel_scale_from_filename(filename):
    ''' takes in image header and returns the pixel scale in arcsec  '''

    header = fits.getheader(filename)
    pscale = get_pixel_scale(header)

    return pscale

def get_pixel_scale(imheader):
    ''' takes in image header and returns the pixel scale in arcsec  '''
    from astropy.wcs import WCS
    import astropy.units as u
    
    # get pixel scale from image header
    # convert from degrees/pix to arcsec/pix
    
    ## making more general - not all images have CD1_1 keyword
    #self.pscale = abs(float(self.image_header['CD1_1'])*3600)

    # found a better way to get the pixel scale
    
    image_wcs = WCS(imheader)        
    pscalex,pscaley = image_wcs.proj_plane_pixel_scales()
    
    pscale = pscalex.to(u.arcsec).value # convert deg/pix to arcsec/pix

    return pscale

def get_image_size_deg(imagename):
    ''' takes in image and header and returns (sizex,sizey) dimensions in deg  '''
    from astropy.wcs import WCS
    from astropy.io import fits

    image, imheader = fits.getdata(imagename,header = True)
    image_wcs = WCS(imheader)

    # found a better way to get the pixel scale
    
    #image_wcs = WCS(imheader)        
    pscalex,pscaley = image_wcs.proj_plane_pixel_scales()
    


    nrow,ncol = image.shape

    sizex = ncol*pscalex
    sizey = nrow*pscaley
    #print()
    #print("in get_image_size_deg, sizex,sizey = ",sizex,sizey)
    #print()
    # return the size without the unit
    return sizex.value,sizey.value

def get_image_footprint_box_deg(imagename, buffer_deg=0.03):
    """
    Return center RA/Dec and rectangular footprint size in degrees
    based on the actual WCS footprint, padded by buffer_deg.
    """
    from astropy.io import fits
    from astropy.wcs import WCS
    import numpy as np

    image, imheader = fits.getdata(imagename, header=True)
    wcs = WCS(imheader)

    fp = wcs.calc_footprint()   # shape (4, 2), columns are RA, Dec
    ra = fp[:, 0]
    dec = fp[:, 1]

    ra_min = np.min(ra)
    ra_max = np.max(ra)
    dec_min = np.min(dec)
    dec_max = np.max(dec)

    racenter = 0.5 * (ra_min + ra_max)
    deccenter = 0.5 * (dec_min + dec_max)

    width = (ra_max - ra_min) + 2.0 * buffer_deg
    height = (dec_max - dec_min) + 2.0 * buffer_deg

    return racenter, deccenter, width, height

def get_image_center_deg(imagename):
    ''' takes in image and header and returns ra and dec of center in deg  '''
    from astropy.wcs import WCS
    from astropy.io import fits
    
    image, imheader = fits.getdata(imagename,header = True)
    image_wcs = WCS(imheader)

    nrow,ncol = image.shape


    nrow_center = nrow/2
    ncol_center = ncol/2
    pixel_coord = np.array([[nrow_center,ncol_center]])

    radec = image_wcs.wcs_pix2world(pixel_coord,1,ra_dec_order=True)
    ra,dec = radec[0]
    #print("in get_image_center_deg, ra,dec = ",ra,dec)
    return ra,dec



def get_bbox_from_mask(mask, pad=25, min_size=75):
    """
    Return xlim, ylim for a padded bounding box around True pixels in mask.
    Falls back to full image if mask is empty.
    """
    yy, xx = np.where(mask)

    ny, nx = mask.shape
    if xx.size == 0 or yy.size == 0:
        return (0, nx - 1), (0, ny - 1)

    xmin, xmax = xx.min(), xx.max()
    ymin, ymax = yy.min(), yy.max()

    # enforce minimum size
    xcen = 0.5 * (xmin + xmax)
    ycen = 0.5 * (ymin + ymax)

    half_x = max(0.5 * (xmax - xmin + 1) + pad, 0.5 * min_size)
    half_y = max(0.5 * (ymax - ymin + 1) + pad, 0.5 * min_size)

    xmin = max(0, int(np.floor(xcen - half_x)))
    xmax = min(nx - 1, int(np.ceil(xcen + half_x)))
    ymin = max(0, int(np.floor(ycen - half_y)))
    ymax = min(ny - 1, int(np.ceil(ycen + half_y)))

    return (xmin, xmax), (ymin, ymax)

def make_limits_square(xlim, ylim, image_shape):
    """
    Expand x/y limits to make a square cutout, clipped to image bounds.
    """
    ny, nx = image_shape

    xmin, xmax = xlim
    ymin, ymax = ylim

    xcen = 0.5 * (xmin + xmax)
    ycen = 0.5 * (ymin + ymax)

    size = max(xmax - xmin, ymax - ymin)

    xmin = xcen - 0.5 * size
    xmax = xcen + 0.5 * size
    ymin = ycen - 0.5 * size
    ymax = ycen + 0.5 * size

    # Shift box back inside image if needed
    if xmin < 0:
        xmax -= xmin
        xmin = 0
    if xmax > nx:
        xmin -= xmax - nx
        xmax = nx
    if ymin < 0:
        ymax -= ymin
        ymin = 0
    if ymax > ny:
        ymin -= ymax - ny
        ymax = ny

    # Final clipping
    xmin = max(0, xmin)
    xmax = min(nx, xmax)
    ymin = max(0, ymin)
    ymax = min(ny, ymax)

    return (xmin, xmax), (ymin, ymax)


def make_masked_display_image_norm(
    data,
    mask=None,
    percent=99.5,
    stretch="sqrt",
    mask_value=np.nan,
):
    """
    Make a display image and astropy visualization norm.

    This is useful for diagnostic plots where we want to normalize the
    image using only pixels inside a galaxy footprint or analysis mask.

    Parameters
    ----------
    data : array-like
        Input 2D image.

    mask : array-like or None
        Boolean mask defining pixels to include in the display normalization.
        Convention:
            True  = include pixel
            False = hide pixel / ignore for normalization

        If None, all finite pixels are used.

    percent : float
        Percentile range passed to astropy.visualization.simple_norm.

    stretch : str
        Stretch passed to simple_norm, e.g. "sqrt", "linear", "log", "asinh".

    mask_value : float
        Value assigned to pixels outside the mask. Default is np.nan.

    Returns
    -------
    display_image : ndarray
        Copy of input image with pixels outside mask set to mask_value.

    norm : astropy.visualization.ImageNormalize or None
        Normalization object from simple_norm. Returns None if normalization
        cannot be computed.
    """

    import numpy as np
    from astropy.visualization import simple_norm

    display_image = np.array(data, dtype=float, copy=True)

    if mask is None:
        usemask = np.isfinite(display_image)
    else:
        usemask = np.asarray(mask, dtype=bool)

        if usemask.shape != display_image.shape:
            raise ValueError(
                f"mask shape {usemask.shape} does not match image shape "
                f"{display_image.shape}"
            )

        usemask = usemask & np.isfinite(display_image)

    display_image[~usemask] = mask_value

    vals = display_image[np.isfinite(display_image)]

    if vals.size == 0:
        return display_image, None

    try:
        norm = simple_norm(
            display_image,
            stretch=stretch,
            percent=percent,
        )
    except Exception:
        norm = None

    return display_image, norm
