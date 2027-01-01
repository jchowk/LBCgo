import numpy as np
import os
import re
import shlex
from glob import glob

import subprocess
import shutil
from subprocess import Popen

import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.modeling import models
from astropy.stats import sigma_clipped_stats

from astropy.io import fits

# CCDproc imports
import ccdproc
from ccdproc import  ImageFileCollection,CCDData

from .lbcregister import *
from . import masks as lbcmasks
from . import detector as lbcdetector
from .headers import (HeaderCollection, chip_extension, science_files,
                      untyped_science_files, read_primary_header, read_raw_chip,
                      add_standard_obs_keywords)
from ccdproc.utils.slices import slice_from_string


# Suppress some of the WCS warnings
import warnings
from astropy.utils.exceptions import AstropyWarning,AstropyUserWarning
from .exceptions import LBCgoWarning
from .photcal import go_photcal
from .quicklook import make_quicklook



def _install_warning_filters():
    """Silence astropy's WCS/FITS chatter (AstropyWarning and
    AstropyUserWarning). LBCgo's own warnings use `LBCgoWarning`, a plain
    UserWarning, so they are not affected."""
    warnings.filterwarnings('ignore', category=AstropyWarning, append=True)
    warnings.filterwarnings('ignore', category=AstropyUserWarning, append=True)


_install_warning_filters()


# Holder: information useful for CR rejection
# lacos_im = OrderedDict()
# lacos_im['gain']=1.75
# lacos_im['readn']=12.0
# lacos_im['sigclip']=4.5
# lacos_im['sigfrac']=0.3
# lacos_im['objlim']=1.0
# lacos_im['niter']=2

# TODO Fix processing bails if first directory doesn't have files.

# TODO Do gain correction, uncertainty system?
# TODO More general MEF flat fielding?
# TODO Logging system

# TODO Saturation correction?
# TODO image weights
# TODO Check for existing _over, _zero files.



# TODO FIXPIX!
# def go_fixpix(data, chip):
    # Read bad pixel file:

    # The "fix" is to replace bad-column pixels by the median of
    # pixels +/-numAvg either side of the bad column(s).

    # xsl=xstart-numAvg
    # xel=xstart-1
    # xsr=xend+1
    # xer=xend+numAvg
    #
    # for y in range(ystart,yend,1):
    #   medLeft = np.median(data[y,xsl:xel])
    #   medRight= np.median(data[y,xsr:xer])
    #   corrVal = (medLeft+medRight)/2.0
    #   if (nx>1):
    #     data[y,xstart:xend] = corrVal
    #   else:
    #     data[y,xstart] = corrVal

    # return newdata

def check_external_dependencies():
    """Check if required external tools are available."""
    required_tools = ['sex', 'scamp', 'swarp']
    missing_tools = []
    
    for tool in required_tools:
        if find_astromatic_tool(tool) is None:
            missing_tools.append(tool)
    
    if missing_tools:
        raise RuntimeError(f"Missing required external tools: {missing_tools}")

def go_overscan(image_collection,
                lbc_chips = True,
                objects_only=True,
                image_directory='./',
                raw_directory='./raw/',
                verbose=True,
                return_files = True,
                make_masks=True,
                saturation_fraction=0.9,
                saturation_grow=1):
    """Remove overscan and trim LBC object images.

    Fits a 4th-order polynomial to each chip's overscan strip (``BIASSEC``),
    subtracts it, then trims to the science region (``TRIMSEC``). Also removes
    LBC header keywords that confuse downstream astrometric tools
    (``BIASSEC``, ``TRIMSEC``, ``DATASEC``, ``ROTANGLE``, ``PARANGLE``, and
    all duplicate keywords ending in ``A``).

    By default only processes frames with ``IMAGETYP=object``; calibration
    frames are handled internally by :func:`make_bias` and :func:`make_flatfield`.

    Parameters
    ----------
    image_collection : LBCgo.headers.HeaderCollection or ccdproc.ImageFileCollection
        Collection of raw LBC FITS files.
    lbc_chips : bool or list of int, optional
        Chips to process. If True, processes all 4 chips. Default: True
    objects_only : bool, optional
        If True, restrict to science frames: ``IMAGETYP=object``, or a blank
        IMAGETYP with a target name (see `LBCgo.headers.science_files`).
        Default: True
    image_directory : str, optional
        Output directory for overscan-corrected files. Default: './'
    raw_directory : str, optional
        Directory containing raw input files. Default: './raw/'
    verbose : bool, optional
        Print progress messages. Default: True
    return_files : bool, optional
        Return a list of output filenames. Default: True
    make_masks : bool, optional
        Also write a saturation mask sidecar ``*_over.mask.fits`` (see
        :mod:`LBCgo.masks`). Saturation must be measured here, on raw ADU,
        before overscan subtraction and flat fielding. Default: True
    saturation_fraction : float, optional
        Flag raw pixels at or above this fraction of ``SATURATE``.
        Default: 0.9
    saturation_grow : int, optional
        Grow the saturation mask by this many pixels. Default: 1

    Returns
    -------
    list of str or None
        Names of overscan-corrected, trimmed FITS files (``*_over.fits``),
        relative to ``image_directory``, or None if ``return_files=False``.
    """

    # 
    if verbose:
        print('Removing overscan bias.')

    ###### Define which chips to extract if default is chosen:
    if lbc_chips == True:
        lbc_chips = [1,2,3,4]

    # By default we're only doing this to the object files.
    # Flats and biases are corrected when producing the master calibration images.
    if objects_only == True:
        over_files = science_files(image_collection)
    else:
        over_files = image_collection.files
    over_files_out=[]

    # Loop through the files
    for filename in over_files:
        # Create the output filename.
        output_filename = filename.split('.fits')[0]+'_over.fits'

        # Set up the output HDU list
        # Capture the 0th header
        base_header = read_primary_header(os.path.join(raw_directory, filename))
        master_hdu = fits.PrimaryHDU(header=base_header)
        # Start output HDU list:
        output_hdu = fits.HDUList([master_hdu])
        sat_masks = []
        extnames = []

        # Loop through the chips
        for chip in lbc_chips:
            # Create the CCDData version of this chip
            ccd = read_raw_chip(os.path.join(raw_directory, filename), chip)

            # Flag saturation on the raw ADU, trimmed like the data
            if make_masks:
                saturate = lbcmasks.header_value(
                    'SATURATE', [ccd.header, base_header],
                    lbcmasks.DEFAULT_SATURATE)
                sat = lbcmasks.saturation_mask(ccd.data, saturate,
                                               fraction=saturation_fraction,
                                               grow=saturation_grow)
                trim = slice_from_string(ccd.header['TRIMSEC'],
                                         fits_convention=True)
                sat_masks.append(np.where(sat[trim], lbcmasks.SATURATED, 0))
                extnames.append(ccd.header.get('EXTNAME'))

            # Fit, subtract overscan
            poly_model = models.Polynomial1D(4)
            ccd = ccdproc.subtract_overscan(ccd,
                                        overscan_axis=1,
                                        model = poly_model,
                                        fits_section=ccd.header['BIASSEC'])
            # Trim the image
            ccd = ccdproc.trim_image(ccd, fits_section=ccd.header['TRIMSEC'])

            # Convert to 32 bit
            ccd.data=ccd.data.astype('float32')

            # Remove unneeded header keywords. Makes this consistent
            #   with IRAF treatment. Also take out potentially confusing
            #   LBC keywords
            temp_header = ccd.header

            bd_keywords=['TRIMSEC','BIASSEC','DATASEC','ROTANGLE','PARANGLE']
            for ky in bd_keywords:
                try:
                    temp_header.pop(ky)
                except:
                    pass


            # The LBC includes duplicate astrometric keywords that confuse SCAMP/SWARP.
            #  These all end in "A" and must be removed in order for the astrometric
            #  solution to work.
            xxx = temp_header['C*A']
            for ky in xxx.keys():
                try:
                    temp_header.pop(ky)
                except:
                    pass

            # Replace the header with the edited version
            ccd.header = temp_header

            # Append the current chip into the hdu:
            output_hdu.append(ccd.to_hdu()[0])

        # Write the data into image_directory; the returned name stays
        # relative to image_directory.
        output_path = os.path.join(image_directory, output_filename)
        output_hdu.writeto(output_path, overwrite=True)
        if make_masks:
            lbcmasks.write_sidecar(output_path, 'mask', sat_masks,
                                   extnames=extnames)

        # Keep track of what files we've written.
        over_files_out.append(output_filename)

        # Report:
        if verbose:
            print("Created {0}".format(output_filename))

    # Return the corrected filenames if requested (True is default).
    if return_files == True:
        return over_files_out


def make_bias(image_collection,
              bias_filename=None,
              lbc_chips=True,
              image_directory='./',
              raw_directory='./raw/',
              verbose=True):
    """Create a master bias frame from a collection of zero frames.

    Overscan-subtracts and trims each bias frame, then median-combines with
    3-sigma clipping. The result is written as a multi-extension FITS file
    (one extension per chip). The number of combined frames is recorded in
    each chip header as ``NCOMBINE``.

    Parameters
    ----------
    image_collection : LBCgo.headers.HeaderCollection or ccdproc.ImageFileCollection
        Collection containing raw bias frames (``IMAGETYP=zero``).
    bias_filename : str or None, optional
        Output filename for the master bias. Default: ``'zero.fits'``
    lbc_chips : bool or list of int, optional
        Chips to process. If True, processes all 4 chips. Default: True
    image_directory : str, optional
        Output directory for the master bias. Default: './'
    raw_directory : str, optional
        Directory containing raw bias frames. Default: './raw/'
    verbose : bool, optional
        Print progress messages. Default: True
    """


    # Report:
    if verbose:
        print('----- MAKE_BIAS: making master zero file. -----')

    # Pull out the bias images from our collection
    zero_files = image_collection.files_filtered(imagetyp='zero')
    # Create the output file name
    if bias_filename == None:
        zero_output_name = 'zero.fits'
    else:
        zero_output_name = bias_filename

    ###### Define which chips to extract if default is chosen:
    if lbc_chips == True:
        lbc_chips = [1,2,3,4]

    # Create 2D list
    # (from https://stackoverflow.com/questions/7745562/appending-to-2d-lists-in-python)
    zero_list = {chip: [] for chip in lbc_chips}
    num_zero_images = 0

    # Loop through the files
    for filename in zero_files:
        # Update zero counter
        num_zero_images += 1

        # This will serve to hold all of the master flats before writing
        if filename == zero_files[0]:
            # master_hdu = fits.open(raw_directory+filename)

            # Set up the output HDU list
            # Capture the 0th header
            base_header = read_primary_header(os.path.join(raw_directory, filename))
            master_hdu = fits.PrimaryHDU(header=base_header)
            # Start output HDU list:
            output_hdu = fits.HDUList([master_hdu])

        # Loop through the chips
        for chip in lbc_chips:
            # Create the CCDData version of this chip
            ccd = read_raw_chip(os.path.join(raw_directory, filename), chip)

            # Fit, subtract overscan
            poly_model = models.Polynomial1D(4)
            ccd = ccdproc.subtract_overscan(ccd,
                                        overscan_axis=1,
                                        model = poly_model,
                                        fits_section=ccd.header['BIASSEC'])

            # Trim the image
            ccd = ccdproc.trim_image(ccd,
                                     fits_section=ccd.header['TRIMSEC'])

            # Convert to 32 bit
            ccd.data=ccd.data.astype('float32')

            # Add the current image to the list
            zero_list[chip].append(ccd)

    # After looping files, chips:
    # Create master bias from subtracted images
    for chip in lbc_chips:
        master_zero = ccdproc.combine(zero_list[chip],
                                      #dtype=np.float32,
                                      method='median',sigma_clip=True,
                                      sigma_clip_high_thresh=3.,
                                      sigma_clip_low_thresh=3.)
        # Convert to 32 bit
        master_zero.data=master_zero.data.astype('float32')
        # Add to output
        output_hdu.append(master_zero.to_hdu()[0])

        # Remove unneeded header keywords. Makes this consistent
        #   with IRAF treatment.
        temp_header = output_hdu[-1].header
        del temp_header['trimsec']
        del temp_header['biassec']
        del temp_header['datasec']

        # Note how many files are combined
        temp_header['ncombine'] = num_zero_images

        # Fill chip-level master header
        output_hdu[-1].header = temp_header


    # Write the master bias
    output_hdu.writeto(os.path.join(image_directory, zero_output_name),
                       overwrite=True)
    output_hdu.close()

    # Report:
    if verbose:
        print("Created {0} master bias frame.".format(zero_output_name))

def go_bias(image_collection, bias_file=None,
            image_directory='./',
            input_directory = './',
            bias_directory='./',
            lbc_chips = True,
            verbose=True, return_files=False):
    """Apply a master bias frame to multi-extension FITS object data.

    Parameters
    ----------
    image_collection : HeaderCollection, ccdproc.ImageFileCollection or list of str
        Collection or list of filenames for the overscan-corrected object frames.
    bias_file : str or None, optional
        Filename of the master bias. Default: ``'zero.fits'``
    image_directory : str, optional
        Output directory for bias-subtracted files. Default: './'
    input_directory : str, optional
        Directory containing the input object frames. Default: './'
    bias_directory : str, optional
        Directory containing the master bias file. Default: './'
    lbc_chips : bool or list of int, optional
        Chips to process. If True, processes all 4 chips. Default: True
    verbose : bool, optional
        Print progress messages. Default: True
    return_files : bool, optional
        Return a list of output filenames. Default: False

    Returns
    -------
    list of str or None
        Names of bias-subtracted FITS files (``*_zero.fits``), relative to
        ``image_directory``, or None if ``return_files=False``.
    """


    ###### Define which chips to extract if default is chosen:
    if lbc_chips == True:
        lbc_chips = [1,2,3,4]

    # Process the input data list
    if isinstance(image_collection,(ImageFileCollection,HeaderCollection)):
        # image_collection is a HeaderCollection or CCDPROC ImageFileCollection
        image_files = image_collection.files
    elif isinstance(image_collection,list):
        # image_collection is a list of filenames.
        image_files = image_collection
    else:
        # image_collection is something else. Let's guess that this will work.
        image_files = image_collection

    # Construct the bias file name:
    if bias_file == None:
        zero_file = 'zero.fits'
    else:
        zero_file = bias_file

    # Hold a list of files that get corrected
    zero_corrected = []

    # Load bias CCDs into a list.
    # We do this here, as it's faster than repeating this for every chip of every file.
    zero_chips = {}
    zero_path = os.path.join(bias_directory, zero_file)
    for chip in lbc_chips:
         zero_chips[chip] = CCDData.read(zero_path,
                                         chip_extension(zero_path, chip),
                                         unit=u.adu)
    if verbose:
         print('Reading bias frame {0}'.format(zero_file))


    for file in image_files:
        # Set up the output HDU list
        # Capture the 0th header
        base_header = fits.getheader(os.path.join(input_directory, file))
        master_hdu = fits.PrimaryHDU(header=base_header)
        # Start output HDU list:
        output_hdu = fits.HDUList([master_hdu])

        # Loop through the chips
        for chip in lbc_chips:
            # Create the CCDData version of this chip
            image_path = os.path.join(input_directory, file)
            image = CCDData.read(image_path, chip_extension(image_path, chip),
                                 unit=u.adu)
            # Apply the flat
            image_zeroed = ccdproc.subtract_bias(image,zero_chips[chip])

            # Convert to 32 bit
            image_zeroed.data=image_zeroed.data.astype('float32')

            # Append the bias'd data into output HDU:
            output_hdu.append(image_zeroed.to_hdu()[0])

        # Create the output file name
        #   - Get rid of the overscan or zero labels and the .fits extension.
        #   - Add the _flat tag.
        output_filename = file.replace('_over','').replace('.fits','_zero.fits')

        # Write the output flat-fielded data
        output_path = os.path.join(image_directory, output_filename)
        output_hdu.writeto(output_path, overwrite=True)
        # Carry the saturation mask along to the bias-subtracted file
        lbcmasks.copy_sidecars(os.path.join(input_directory, file),
                               output_path)
        zero_corrected.append(output_filename)

        if verbose:
            print('Bias subtracted {0} to {1}.'.format(file,output_filename))

    if return_files == True:
        return zero_corrected


def flat_norm_section(shape, fraction=0.5):
    """Slices selecting the central `fraction` of an image in each axis.

    Used to normalise flats before combining. The box follows the chip
    shape, so it stays on the chip for partial readouts and small test
    images (for a trimmed 4608 x 2048 LBC chip: rows 1152:3456, columns
    512:1536). Each side is at least one pixel.
    """
    section = []
    for n in shape:
        size = max(1, int(round(n * fraction)))
        start = (n - size) // 2
        section.append(slice(start, start + size))
    return tuple(section)


def _flat_level(data):
    """Level of a flat chip: sigma-clipped mean of its central box.

    The box is `flat_norm_section`; clipping keeps cosmic rays and bad
    columns from biasing the level.
    """
    box = np.asarray(data, dtype=float)[flat_norm_section(np.shape(data))]
    return sigma_clipped_stats(box, sigma=3.0, maxiters=5)[0]


def flat_is_mosaic_normalized(flat_file):
    """True if the master flat was normalized across the mosaic
    (``FLATNORM = 'MOSAIC'`` in its primary header, as `make_flatfield`
    writes); False for older per-chip-normalized masters or unreadable
    files."""
    try:
        hdr = fits.getheader(flat_file)
    except (OSError, ValueError):
        return False
    return str(hdr.get('FLATNORM', '')).strip().upper() == 'MOSAIC'


def frames_at_one_pointing(headers, radius=10.):
    """Size of the largest group of frames taken at one telescope position.

    The median of a stack of sky flats rejects a star only if fewer than half
    of the frames have it on the same pixels, i.e. if the telescope moved by
    more than the size of a star image between them.

    Parameters
    ----------
    headers : list of astropy.io.fits.Header
        Primary headers. ``TELRA`` (hours) and ``TELDEC`` (degrees) give the
        position reached; ``OBJRA``/``OBJDEC`` are the requested field and
        leave out the dither offsets.
    radius : float, optional
        Frames closer than this (arcsec) count as one position. Default: 10

    Returns
    -------
    int or None
        The largest number of frames within ``radius`` of one of them; None
        if any frame has no readable position.
    """
    try:
        pos = SkyCoord([h['TELRA'] for h in headers],
                       [h['TELDEC'] for h in headers],
                       unit=(u.hourangle, u.deg))
    except (KeyError, ValueError, TypeError):
        return None
    sep = pos[:, np.newaxis].separation(pos[np.newaxis, :]).arcsec
    return int((sep < radius).sum(axis=1).max())


def make_flatfield(image_collection,
                   filter_name=None,
                   lbc_chips = True,
                   image_directory='./',
                   raw_directory='./raw/',
                   cosmiccorrect=False, 
                   verbose=True):
    """Create a master sky flat field for a single filter.

    Overscan-subtracts and trims each sky flat (``IMAGETYP=flat``,
    ``OBJECT=SkyFlat``), rejects frames with mean counts above 55,000 ADU as
    saturated, and median-combines with 3-sigma clipping.

    Normalization is mosaic-wide, so the master keeps the relative response
    of the chips: every chip of a flat frame is scaled by the same level, the
    sigma-clipped mean of the central box (`flat_norm_section`) of the
    reference chip (chip 2, or the first of ``lbc_chips`` without it). The
    master is then divided by one number, the same statistic on its
    reference chip, so the reference chip's central box is ~1 and the other
    chips sit at their relative sensitivity. Frames whose reference chip is
    rejected are skipped on all chips.

    An `LBCgoWarning` is given if at least half of the frames combined were
    taken at one telescope position (`frames_at_one_pointing`): the median
    then keeps their stars, which leave dark spots in the science images.

    Primary-header keywords: ``NCOMBINE`` (frames combined),
    ``FLATNORM = 'MOSAIC'``, ``FLATREF`` (reference chip), ``FLTRELn``
    (central-box level of chip n relative to the reference chip) and
    ``FLTNSAME`` (most frames at one position, if the headers give it).

    Parameters
    ----------
    image_collection : LBCgo.headers.HeaderCollection or ccdproc.ImageFileCollection
        Collection containing raw sky flat frames.
    filter_name : str or None, optional
        Filter to process. If None, uses the first filter found in the
        collection summary. Default: None
    lbc_chips : bool or list of int, optional
        Chips to process. If True, processes all 4 chips. Default: True
    image_directory : str, optional
        Output directory for the master flat. Default: './'
    raw_directory : str, optional
        Directory containing raw flat frames. Default: './raw/'
    cosmiccorrect : bool, optional
        Apply cosmic-ray cleaning to individual flats before combining.
        Default: False
    verbose : bool, optional
        Print progress messages. Default: True

    Returns
    -------
    str or None
        Path of the master flat, ``flat.<filter_name>.fits`` in
        ``image_directory``. None, with an `LBCgoWarning` giving the reason,
        if there is no usable flat: no sky flats in this filter, all
        rejected (saturated or filter mismatch) on the reference chip, or
        all rejected on some other chip (the flat would lack that chip).
    """


    # TODO Update make_flatfield to allow for _zero suffix if we've done bias subtraction.
    # TODO Update to step through all the filters in a list.
    # TODO Implement bias subtraction in flatfields.

    ###### Define which chips to extract if default is chosen:
    if lbc_chips == True:
        lbc_chips = [1,2,3,4]

    # If the filter_name variable is passed, use only that filter. Otherwise,
    # use the first in the list. That is, select the filter beforehand by in
    # image_collection or select it by passing filter_name.
    if filter_name == None:
        # Create the output file name
        filter_name = image_collection.summary['filter'][0]

    # Report:
    if verbose:
        print('----- MAKE_FLATFIELD: making flat for {0}. -----'.format(filter_name) )

    # Create output file name:
    flat_output_name = 'flat.' + filter_name + '.fits'
    #mask_output_name = 'mask.' + filter_name + '.fits' # Masks not used.

    # Pull out the flat field images from our collection
    flt_files = \
     image_collection.files_filtered(imagetyp='flat',object='SkyFlat',filter=filter_name)

    # Keyed by chip number, so that any subset (e.g. [1,2,4]) works
    flat_list = {chip: [] for chip in lbc_chips}
    num_flat_images = {chip: 0 for chip in lbc_chips}

    # Reference chip for the mosaic-wide normalization.
    ref_chip = 2 if 2 in lbc_chips else lbc_chips[0]
    # One scale factor (1/reference level) per accepted frame, shared by all
    # of that frame's chips.
    flat_scale = {chip: [] for chip in lbc_chips}

    # Frames rejected on the reference chip (saturated or filter mismatch)
    n_rejected = 0
    # Primary headers of the frames used, for their pointings
    used_headers = []

    # Loop through the files
    for filename in flt_files:
        # This will serve to hold all of the master flats before writing
        if filename == flt_files[0]:
            # Set up the output HDU list
            # Capture the 0th header
            base_header = read_primary_header(os.path.join(raw_directory, filename))
            master_hdu = fits.PrimaryHDU(header=base_header)

            # Start output HDU list:
            output_hdu = fits.HDUList([master_hdu])

            # mask_hdu = fits.HDUList([master_hdu])
            # mask_list = [[] for i in range(num_lbc_chips)]
            # num_mask_images = np.zeros(num_lbc_chips)

        # Read and screen all chips of this frame first: the scale factor
        # comes from the reference chip and is applied to every chip.
        accepted = {}
        for chip in lbc_chips:
            # Create the CCDData version of this chip
            ccd = read_raw_chip(os.path.join(raw_directory, filename), chip)
            ccd_filter = ccd.header['filter']

            # Fit, subtract overscan
            poly_model = models.Polynomial1D(4)
            ccd = ccdproc.subtract_overscan(ccd, #median=True,
                                        overscan_axis=1,
                                        model = poly_model,
                                        fits_section=ccd.header['BIASSEC'])
            # Trim the image
            ccd = ccdproc.trim_image(ccd, fits_section=ccd.header['TRIMSEC'])

            # Convert to 32 bit
            ccd.data=ccd.data.astype('float32')

            # Check for saturation, matching filters.
            # **Individual chip headers only include 8 letter filter names**
            # (NaN-safe, so that a stray NaN pixel cannot reject the frame)
            if (np.nanmean(ccd.data) <= 55000.) and \
                    (ccd_filter == filter_name[:len(ccd_filter)]):
                accepted[chip] = ccd

        # Without its reference chip a frame can't be put on the common
        # scale, so it is dropped from every chip.
        if ref_chip not in accepted:
            n_rejected += 1
            if verbose:
                print('Skipping {0}: reference chip {1} rejected '
                      '(saturated or filter mismatch).'.format(
                          filename, ref_chip))
            continue

        ref_level = _flat_level(accepted[ref_chip].data)
        if verbose:
            print('Adding {0} to {1} flatfield'.format(filename, filter_name))
        used_headers.append(
            read_primary_header(os.path.join(raw_directory, filename)))

        for chip, ccd in accepted.items():
            # Fix cosmic rays for unsaturated images:
            if cosmiccorrect:
                go_cleancosmic(ccd)

            # Add image and its (frame-wide) scale factor to the lists
            flat_list[chip].append(ccd)
            flat_scale[chip].append(1. / ref_level)
            # Cycle counter
            num_flat_images[chip] += 1

                # Now do the same for the masks
                # if num_mask_images[chip-1] <= 1:
                #     mask_list[chip-1].append(ccd)
                #     num_mask_images[chip-1] += 1

    # Check that there are some flats, for every chip
    if len(flt_files) == 0:
        warnings.warn('No master flat for {0}: no sky flats (IMAGETYP=flat, '
                      'OBJECT=SkyFlat) in this filter.'.format(filter_name),
                      LBCgoWarning)
        return None
    if sum(num_flat_images.values()) == 0:
        warnings.warn('No master flat for {0}: all {1} sky flat(s) rejected '
                      'on reference chip {2} (mean > 55000 ADU, i.e. '
                      'saturated, or filter mismatch).'.format(
                          filter_name, n_rejected, ref_chip), LBCgoWarning)
        return None
    missing = [chip for chip in lbc_chips if num_flat_images[chip] == 0]
    if missing:
        warnings.warn('No master flat for {0}: every sky flat rejected on '
                      'chip(s) {1} (mean > 55000 ADU, i.e. saturated, or '
                      'filter mismatch).'.format(
                          filter_name, ', '.join(map(str, missing))),
                      LBCgoWarning)
        return None

    # The median can't reject stars that sit on the same pixels in half of
    # the frames or more
    n_used = len(used_headers)
    n_same = frames_at_one_pointing(used_headers)
    if n_same is not None and 2 * n_same >= n_used:
        warnings.warn('Master flat for {0} may contain stars: {1} of its {2} '
                      'usable sky flat(s) were taken at one telescope '
                      'position, so the median keeps their stars, which leave '
                      'dark spots in the science images. Add flats from other '
                      'fields or nights.'.format(filter_name, n_same, n_used),
                      LBCgoWarning)

    # After looping files, chips:
    # Create master flat from overscan-subtracted images
    master_chips = {}
    for chip in lbc_chips:
        # Grab images for this chip alone
        chip_list = flat_list[chip]

        # TODO Weight the images to avoid adding too much noise. Prob weight by inverse sqrt.
        # Use ccdproc.combine to combine flat images. The scale factors are
        # the frame-wide ones, so the relative chip response survives.
        master_flat = ccdproc.combine(chip_list,
                                      scale=flat_scale[chip],
                                      method='median',
                                      sigma_clip=True,
                                      sigma_clip_high_thresh=3.,
                                      sigma_clip_low_thresh=3.)

        # Convert to 32 bit
        master_flat.data=master_flat.data.astype('float32')

        # Remove unneeded header keywords. Makes this consistent
        #   with IRAF treatment.
        del master_flat.header['trimsec']
        del master_flat.header['biassec']
        del master_flat.header['datasec']
        try:
            del master_flat.header['bzero']    # This is sometimes different than our value
        except KeyError:
            pass

        master_chips[chip] = master_flat

        # Create the ratio image
        #   **Don't calculate the masks unless directed to do so! too long...**
        # ratio = mask_list[chip - 1][0].divide(mask_list[chip - 1][1])

        # TODO: Work out whether it's worth doing any masks

        # Calculate mask for this chip.
        # if not simple_masks:
        #     print('Calculating base pixel mask for {0} chip {1}'.format(
        #                                                         filter_name,chip))
        #
        #     # Calculate mask. This is _slow_ due to the median calculation.
        #     mask_out = ccdproc.ccdmask(ratio,findbadcolumns=True)
        #     # The *1 makes it an int array.
        #     # mask_out.data = mask_out.data * np.ones(1,dtype=np.float32)
        #     mask_out.data = mask_out.data * np.ones(1)
        #     mask_hdu.append(mask_out.to_hdu()[0])
        #
        # if simple_masks:
        #     print('Creating simple pixel mask for {0} chip {1}'.format(
        #         filter_name, chip))
        #     # If not calculating full mask, for now set everything to good (0).
        #     mask_temp = ratio.copy()
        #     mask_temp.data = mask_temp.data * np.zeros(1)
        #     mask_hdu.append(mask_temp.to_hdu()[0])
        #
        # # Same basic header for the masks
        # temp_header = output_hdu[0].header
        # mask_hdu[0].header = temp_header


    # One normalization for the whole mosaic: the reference chip's central
    # box is set to ~1 and the other chips keep their relative level.
    mosaic_norm = _flat_level(master_chips[ref_chip].data)
    for chip in lbc_chips:
        master_flat = master_chips[chip]
        master_flat.data = (master_flat.data / mosaic_norm).astype('float32')
        output_hdu[0].header['FLTREL{0}'.format(chip)] = (
            round(float(_flat_level(master_flat.data)), 5),
            'Central-box level rel. to chip {0}'.format(ref_chip))
        # Append the flat for this chip to the output HDU
        output_hdu.append(master_flat.to_hdu()[0])

    # TODO Include list of flatfield images combined in output header
    # Put the combined image number in the top header, as well.
    output_hdu[0].header['ncombine'] = num_flat_images[ref_chip]
    output_hdu[0].header['FLATNORM'] = ('MOSAIC',
                                        'One normalization for all chips')
    output_hdu[0].header['FLATREF'] = (ref_chip,
                                       'Reference chip for normalization')
    if n_same is not None:
        output_hdu[0].header['FLTNSAME'] = (n_same,
                                            'Most frames at one pointing')

    # Write the master flat
    flat_path = os.path.join(image_directory, flat_output_name)
    output_hdu.writeto(flat_path, overwrite=True)

    # Write the mask
    # mask_hdu.writeto(image_directory+mask_output_name, overwrite=True)

    # Report:
    if verbose:
        print("\nCreated {0} flatfield frame {1}.\n".format(
            filter_name, flat_output_name))
        # print("Created {0} mask base {1}.\n".format(
        #     filter_name, mask_output_name))
    return flat_path


def go_flatfield(image_collection,
                 flat_file=None,
                 filter_names = None,
                 image_directory='./',
                 input_directory = './',
                 flat_directory='./',
                 lbc_chips = True,
                 cosmiccorrect=True,
                 verbose=True,
                 return_files=False,
                 make_weights=True,
                 vignette_threshold=0.5,
                 badpix_threshold=0.2,
                 badpix_box=5,
                 badpix_file=None,
                 detector_table=None):
    """Apply master flat fields to multi-extension FITS object data.

    Loops over filters, reads the corresponding master flat, and divides each
    object frame by it. Pre-flat-fielded files are moved to a ``data/``
    subdirectory of ``image_directory``. Output files carry the
    ``_flat.fits`` suffix.

    Parameters
    ----------
    image_collection : LBCgo.headers.HeaderCollection or ccdproc.ImageFileCollection
        Collection of bias-corrected (or overscan-only) object frames.
    flat_file : str or None, optional
        Override flat filename. If None, expects ``flat.<filter>.fits``
        in ``flat_directory``. Default: None
    filter_names : list of str or None, optional
        Filters to process. If None, all filters in the collection are used.
        Default: None
    image_directory : str, optional
        Output directory for flat-fielded files. Default: './'
    input_directory : str, optional
        Directory containing input object frames. Default: './'
    flat_directory : str, optional
        Directory containing master flat files. Default: './'
    lbc_chips : bool or list of int, optional
        Chips to process. If True, processes all 4 chips. Default: True
    cosmiccorrect : bool, optional
        Apply cosmic-ray cleaning before flat fielding. Default: True
    verbose : bool, optional
        Print progress messages. Default: True
    return_files : bool, optional
        Return a list of output filenames. Default: False
    make_weights : bool, optional
        Write mask and inverse-variance weight sidecars
        (``*_flat.mask.fits``, ``*_flat.weight.fits``; see
        :mod:`LBCgo.masks`). Saturation flags are taken from the input's
        ``.mask.fits`` sidecar written by :func:`go_overscan`, if present.
        Default: True
    vignette_threshold : float, optional
        Mask pixels whose median-normalized flat is below this value.
        Default: 0.5
    badpix_threshold : float, optional
        Mask pixels whose flat deviates from its local median by more than
        this fraction. Default: 0.2
    badpix_box : int, optional
        Median-filter box (pixels) used for ``badpix_threshold``. Default: 5
    badpix_file : str or None, optional
        Optional bad-pixel region file (lines of ``chip x1 x2 y1 y2``,
        1-based inclusive, trimmed coordinates). Default: None
    detector_table : str or None, optional
        Per-chip gain/read-noise table (ECSV, see :mod:`LBCgo.detector`)
        used for the weights. If None, the packaged
        ``conf/lbc_detector.ecsv`` is used. Chips without a matching row
        fall back to the ``GAIN``/``RDNOISE`` header keywords.
        Default: None

    Returns
    -------
    list of str or None
        Names of flat-fielded FITS files (``*_flat.fits``), relative to
        ``image_directory``, or None if ``return_files=False``.
    """

    # The pre-flatfield images will be put in image_directory/data/:
    datadir = os.path.join(image_directory, 'data')
    os.makedirs(datadir, exist_ok=True)

    ###### Define which chips to extract if default is chosen:
    if lbc_chips == True:
        lbc_chips = [1,2,3,4]

    # Identify the filters for which to do flats:
    if filter_names == None:
        filter_names = np.unique(image_collection.summary['filter'])

    # Check to see if the user passed a flat-field file and a list with multiple filters
    if (flat_file != None) & (np.size(filter_names) > 1):
        print('WARNING: a single flatfield file was passed, while multiple filters are present.')

    # Hold a list of files that get flattened.
    flattened_files = []

    badpix_regions = {}
    if make_weights and badpix_file is not None:
        badpix_regions = lbcmasks.read_badpix_regions(badpix_file)
    det_table = None
    if make_weights:
        det_table = lbcdetector.read_detector_table(detector_table)

    # Loop over the available filters
    for filter in filter_names:
        # Work out which flatfield file we're working with
        if flat_file == None:
            flat_filename = 'flat.'+filter+'.fits'
        else:
            flat_filename = flat_file

        # For each filter, read the flat field just once, stack into a list.
        # We do this here, as it's faster than repeating this for every chip of every file.
        flatfield_chips = {}
        flat_path = os.path.join(flat_directory, flat_filename)
        for chip in lbc_chips:
             flatfield_chips[chip] = CCDData.read(
                 flat_path, chip_extension(flat_path, chip), unit=None)
        if verbose:
             print('\nReading flatfield {0}.'.format(flat_filename))

        # Mosaic-normalized masters (FLATNORM = 'MOSAIC', from make_flatfield)
        # are divided as they are, so the relative chip response is applied.
        # Older masters were normalized per chip; dividing each chip by its
        # own median is all that can be done with them, and it leaves the
        # chips on different flux scales.
        flat_header = fits.getheader(os.path.join(flat_directory,
                                                  flat_filename))
        if str(flat_header.get('FLATNORM', '')).strip().upper() == 'MOSAIC':
            norm_values = {chip: 1.0 for chip in lbc_chips}
        else:
            warnings.warn(
                '{0} is not mosaic-normalized (no FLATNORM = MOSAIC); '
                'dividing each chip by its own median, which leaves '
                'chip-to-chip sensitivity differences uncorrected. Remake '
                'it with make_flatfield.'.format(flat_filename),
                LBCgoWarning)
            norm_values = {chip: float(np.median(flatfield_chips[chip]))
                           for chip in lbc_chips}

        # Flat-derived mask bits are the same for every image in this filter
        flat_norms = []      # per-chip median-normalized: mask thresholds
        flat_applied = []    # flat actually divided out: weights
        flat_masks = []
        if make_weights:
            for chip in lbc_chips:
                flat_applied.append(flatfield_chips[chip].data /
                                    norm_values[chip])
                flat_norm = (flatfield_chips[chip].data /
                             np.median(flatfield_chips[chip].data))
                fmask = lbcmasks.flat_mask(flat_norm,
                                           vignette_threshold=vignette_threshold,
                                           badpix_threshold=badpix_threshold,
                                           badpix_box=badpix_box)
                lbcmasks.apply_badpix_regions(fmask,
                                              badpix_regions.get(chip, []))
                flat_norms.append(flat_norm)
                flat_masks.append(fmask)

        # Select the files to be normalized with the current filter
        image_files = image_collection.files_filtered(filter=filter)

        for file in image_files:
            # Set up the output HDU list
            # Capture the 0th header
            input_path = os.path.join(input_directory, file)
            base_header = fits.getheader(input_path)
            master_hdu = fits.PrimaryHDU(header=base_header)
            # Start output HDU list:
            output_hdu = fits.HDUList([master_hdu])

            mask_arrays = []
            weight_arrays = []
            weight_headers = []
            extnames = []

            # Loop through the chips
            for idx, chip in enumerate(lbc_chips):
                # Create the CCDData version of this chip
                ext = chip_extension(input_path, chip)
                image = CCDData.read(input_path, ext, unit=None)

                # Fix cosmic rays
                if cosmiccorrect:
                    data_before = image.data.copy()
                    go_cleancosmic(image)

                # Apply the flat
                image_normed = ccdproc.flat_correct(image,
                            flatfield_chips[chip],
                            min_value=0.1,
                            norm_value=norm_values[chip])

                # Convert to 32 bit
                image_normed.data=image_normed.data.astype('float32')

                # Append the flattened data into output HDU:
                output_hdu.append(image_normed.to_hdu()[0])

                if make_weights:
                    mask = flat_masks[idx].copy()
                    sat = lbcmasks.read_sidecar(input_path, 'mask', ext)
                    if sat is not None:
                        mask |= sat.astype(np.uint8)
                    if cosmiccorrect:
                        mask[(image.data != data_before) &
                             np.isfinite(data_before)] |= lbcmasks.COSMIC
                    mask[~np.isfinite(image_normed.data)] |= lbcmasks.NONFINITE

                    gain, rdnoise, gain_source = lbcdetector.gain_rdnoise(
                        chip, [image.header, base_header], table=det_table,
                        filename=file)
                    sky = lbcmasks.sky_level(image_normed.data, mask)
                    weight = lbcmasks.inverse_variance_weight(
                        flat_applied[idx], sky, gain, rdnoise, mask)

                    whdr = fits.Header()
                    whdr['WGTTYPE'] = ('INVVAR', 'Inverse variance, 1/ADU^2')
                    whdr['SKYLEVEL'] = (sky, 'Sky level used [flat-fielded ADU]')
                    whdr['GAIN'] = (gain, 'Gain used [e-/ADU]')
                    whdr['RDNOISE'] = (rdnoise, 'Read noise used [e-]')
                    whdr['GAINSRC'] = (gain_source,
                                       'Source of GAIN/RDNOISE')

                    mask_arrays.append(mask)
                    weight_arrays.append(weight)
                    weight_headers.append(whdr)
                    extnames.append(image.header.get('EXTNAME'))

            # Create the output file name
            #   - Get rid of the overscan or zero labels and the .fits extension.
            #   - Add the _flat tag.
            output_filename = file.replace('_over','').replace('_zero','')
            output_filename = output_filename.replace('.fits','_flat.fits')

            # Write the output flat-fielded data
            output_path = os.path.join(image_directory, output_filename)
            output_hdu.writeto(output_path, overwrite=True)
            if make_weights:
                lbcmasks.write_sidecar(output_path, 'mask', mask_arrays,
                                       extnames=extnames)
                lbcmasks.write_sidecar(output_path, 'weight', weight_arrays,
                                       extnames=extnames,
                                       headers=weight_headers)

            # Append the flattened image to our final list.
            flattened_files.append(output_filename)

            # Move pre-flatfield file to data directory. An explicit
            # destination path overwrites any existing copy (as 'mv' did).
            shutil.move(input_path,
                        os.path.join(datadir, os.path.basename(file)))
            lbcmasks.move_sidecars(input_path, datadir)

            if verbose:
                print('Flattened {0} to {1}.'.format(file,output_filename))

    if return_files == True:
        return flattened_files

def go_cleancosmic(ccd, mbox=15, rbox=15, gbox=11, sigclip=5,
                 cleantype="medmask", cosmic_method='lacosmic'):
    #
    # Based on ReduceCCD, cleanCOSMIC of R. Garcia-Benito
    # (https://github.com/rgbIAA/reduceccd)
    #
    # Copyright (c) 2017, Ruben Garcia-Benito (RGB) All rights reserved.
    #
    # Redistribution and use in source and binary forms, with or without
    # modification, are permitted provided that the following conditions are
    # met:
    #
    # -Redistributions of source code must retain the above copyright notice,
    # this list of conditions and the following disclaimer.
    #
    # -Redistributions in binary form must reproduce the above copyright notice,
    # this list of conditions and the following disclaimer in the documentation
    # and/or other materials provided with the distribution.
    #
    # -Neither the name of the copyright holder nor the names of its
    # contributors may be used to endorse or promote products derived from this
    # software without specific prior written permission.

    if isinstance(ccd, CCDData):
        data=ccd.data
    else:
        data=ccd

    # Check that we've made a proper choice.
    ctype = cosmic_method.lower().strip()
    ctypes = ['lacosmic', 'median']
    if not ctype in ctypes:
        print ('>>> Cosmic ray type "%s" NOT available [%s]' % (ctype, ' | '.join(ctypes)))
        return

    # Correct for cosmic rays using one of the allowed methods
    if ctype == 'lacosmic':
        newdata, newmask = ccdproc.cosmicray_lacosmic(data,
                        sigclip=sigclip, cleantype=cleantype)
    elif ctype == 'median':
        newdata, newmask = ccdproc.cosmicray_median(data,
                        mbox=mbox, rbox=rbox, gbox=gbox)

    # Fill the old variable with the new dataset
    if isinstance(ccd, CCDData):
        ccd.data = newdata
        ccd.header['COSMIC'] = ctype.upper()
    else:
        # Not really needed, but easier to read
        ccd = data

    return ccd


def make_targetdirectories(image_collection,
                           image_directory='./',
                           object_names=None,
                           verbose=True):
    """Organise flat-fielded files into per-target and per-filter subdirectories.

    Creates ``<image_directory><object>/`` and
    ``<image_directory><object>/<filter>/`` subdirectories and moves files
    into them. Spaces in object names are stripped (``NGC 891`` →
    ``NGC891``). Existing directories are silently reused.

    Parameters
    ----------
    image_collection : LBCgo.headers.HeaderCollection or ccdproc.ImageFileCollection
        Collection of flat-fielded object frames to organise.
    image_directory : str, optional
        Root output directory under which target subdirectories are created.
        Default: './'
    object_names : list of str or None, optional
        Restrict processing to these object names. If None, all unique
        ``OBJECT`` values in the collection are used. Default: None
    verbose : bool, optional
        Print progress messages. Default: True

    Returns
    -------
    object_directories : list of str
        Paths to the per-target directories that were created or reused.
    filter_directories : list of str
        Paths to the per-filter subdirectories within each target directory.
    """

    # If we specify objects, use only those objects
    if object_names == None:
        object_names = np.unique(image_collection.summary['object'])

    # Return a list of the directories
    object_directories = []
    filter_directories = []

    # Loop through the objects
    for obj in object_names:
        # Name of the target directory to be created
        dirname = os.path.join(image_directory, obj.replace(' ',''), '')
        object_directories.append(dirname)

        # Test that the directory doesn't already exist
        if not os.path.lexists(dirname):
            os.makedirs(dirname)

            if verbose == True:
                print('Creating directory for object {0}.'.format(obj))
        else:
            if verbose == True:
                print('Directory exists for object {0}.'.format(obj))

        # Move the data for each object into its directory.
        # object_files = image_collection.files_filtered(object=obj)
        object_files = \
          image_collection.summary['file'][(image_collection.summary['object'] == obj)]
        for fl in object_files:
            src = os.path.join(image_collection.location, fl)
            shutil.move(src, dirname)
            lbcmasks.move_sidecars(src, dirname)


        # Create filter-specific directories and fill them. For now this just
        # assumes that every object has the same filter list. This is fine,
        # since we're normally going through this step on a filter-by-filter
        # basis anyway (see proc.py).

        # The following should select only the filters appropriate for this object:
        keywds = ['object','filter']
        image_collectionObj = HeaderCollection(dirname, keywords=keywds,
                            filenames=image_collection.files_filtered(
                                object=obj).tolist())


        # Now select the unique filters for this objects
        filters = image_collectionObj.values('filter',unique=True)

        # Step through each filter, creating directories and moving files.
        for filter in filters:
            filter_dirname = os.path.join(dirname, filter, '')
            filter_directories.append(filter_dirname)

            # Test that the directory doesn't already exist
            if not os.path.lexists(filter_dirname):
                os.makedirs(filter_dirname)

                if verbose == True:
                    print('Creating {1} directory for object {0}.'.format(obj,filter))
            else:
                if verbose == True:
                    print('Directory exists for {1} for object {0}.'.format(obj,filter))

            # filter_files = image_collection.files_filtered(object=obj.replace('+','\+').replace('-','\-'), filter=filter)
            filter_files = image_collection.files_filtered(object=obj,
                                                            filter=filter)
            for fltfl in filter_files:
                shutil.move(os.path.join(dirname, fltfl), filter_dirname)
                lbcmasks.move_sidecars(os.path.join(dirname, fltfl),
                                       filter_dirname)

    return object_directories, filter_directories


def go_extractchips(filter_directories,
                    lbc_chips = True,
                    image_directory='./',
                    verbose=True,
                    return_files = False):
    """Split multi-extension flat-fielded files into single-chip FITS files.

    For each ``*_flat.fits`` file found in the supplied filter directories,
    writes one output file per chip named ``<base>_<chip>.fits``, each
    containing a single image extension. The original multi-extension file
    is moved to the ``data/`` subdirectory of ``image_directory``. Output
    files are written alongside the inputs and are the direct inputs to the
    astrometric registration step.

    Parameters
    ----------
    filter_directories : str or list of str
        Directory path(s) containing ``*_flat.fits`` multi-extension files.
    lbc_chips : bool or list of int, optional
        Chips to extract. If True, extracts all 4 chips. Default: True
    image_directory : str, optional
        Root output directory; the multi-extension inputs are moved to
        ``<image_directory>/data/``. Default: './'
    verbose : bool, optional
        Print progress messages. Default: True
    return_files : bool, optional
        Return a list of output filenames. Default: False

    Returns
    -------
    list of str or None
        Paths to per-chip FITS files (e.g. ``*_1.fits`` … ``*_4.fits``),
        or None if ``return_files=False``.
    """

    ###### Define which chips to extract if default is chosen:
    if lbc_chips == True:
        lbc_chips = [1,2,3,4]

    # If user enters just a single directory:
    if np.size(filter_directories) == 1 and not isinstance(filter_directories,list):
        filter_directories = [filter_directories]

    # The pre-chip-extraction images will be put in image_directory/data/:
    datadir = os.path.join(image_directory, 'data')
    os.makedirs(datadir, exist_ok=True)

    # Header keywords
    keywds = ['object', 'filter', 'exptime', 'objra', 'objdec']

    # Create a list of files to split apart.
    input_filenames = []
    for fltdr in filter_directories:
        fls = glob(os.path.join(fltdr, '*_flat.fits'))
        for fl in fls:
            input_filenames.append(fl)

    chip_files = []
    # Loop through the files
    for filename in input_filenames:
        # Fill the 0th header with the right info
        base_header = fits.getheader(filename)
        master_hdu = fits.PrimaryHDU(header=base_header)

        # We will only house one extension in these files:
        master_hdu.header['NEXTEND'] = 1

        # Loop through the chips
        for chip in lbc_chips:
            # Create the output HDU list:
            output_hdu = fits.HDUList([master_hdu])

            # Create the output filename.
            filesuffix = '_{0}.fits'.format(chip)
            output_filename = filename.split('_flat.fits')[0] + filesuffix

            # This will serve to hold all of the master flats before writing
            # Fill the 0th header with the right info
            # base_header = fits.getheader(filename)
            #
            # master_hdu = fits.PrimaryHDU(header=base_header)
            # output_hdu = fits.HDUList([master_hdu])
            # Add to output HDU
            # output_hdu.append(ccd.to_hdu()[0])


            # Read the CCDData version of this chip
            ext = chip_extension(filename, chip)
            ccd = CCDData.read(filename, ext, unit=None)
            # Create the new HDU, with the FITS-standard observation time
            # that SExtractor/SCAMP need for the epoch (proper motions)
            chip_hdu = ccd.to_hdu()[0]
            add_standard_obs_keywords(chip_hdu.header, fallback=base_header)
            output_hdu.append(chip_hdu)

            # Write the data
            output_hdu.writeto(output_filename, overwrite=True)
            # Split the mask/weight sidecars the same way, if present
            lbcmasks.extract_sidecar_chips(filename, output_filename, ext)

            # Keep track of what files we've written.
            chip_files.append(output_filename)

            # Report:
            if verbose:
                print("Created {0}".format(output_filename))

        # Move pre-flatfield file to data directory (overwrite if present)
        dest = os.path.join(datadir, os.path.basename(filename))
        if os.path.exists(dest):
            os.remove(dest)
        shutil.move(filename, dest)
        lbcmasks.move_sidecars(filename, datadir)

    # Return the corrected filenames if requested (True is default).
    if return_files == True:
        return chip_files

# Intermediate files that go_flatfield and go_extractchips move into
# <image_directory>/data/, with their mask/weight sidecars.
_INTERMEDIATE = re.compile(r'_(over|zero|flat)(\.(mask|weight))?\.fits$')


def go_scrub(image_directory='./', verbose=True):
    """Remove the intermediate files in ``data/``.

    ``data/`` under `image_directory` holds the ``_over``, ``_zero`` and
    ``_flat`` multi-extension files (and their mask/weight sidecars) left
    by `go_flatfield` and `go_extractchips`. Only files with those names,
    directly in ``data/``, are removed, and ``data/`` itself only if it is
    then empty: ``data/`` can also be the raw directory
    (``raw_directory='./data'``) or a target directory (``OBJECT =
    'data'``), whose files are kept. A ``data`` symlink is left alone.

    Parameters
    ----------
    image_directory : str, optional
        Directory that holds ``data/``. Default: './'
    verbose : bool, optional
        Print what is removed. Default: True
    """
    datadir = os.path.join(image_directory, 'data')
    if os.path.islink(datadir) or not os.path.isdir(datadir):
        if verbose:
            print('go_scrub: no data/ directory to remove in {0}'.format(
                image_directory))
        return
    removed = 0
    for name in sorted(os.listdir(datadir)):
        path = os.path.join(datadir, name)
        if _INTERMEDIATE.search(name) and os.path.isfile(path) \
                and not os.path.islink(path):
            os.remove(path)
            removed += 1
    if not os.listdir(datadir):
        os.rmdir(datadir)
    if verbose:
        print('Removed {0} intermediate files from {1}'.format(removed,
                                                              datadir))


def partial_readouts(directory, filenames):
    """Raw frames read out as a window rather than full chips.

    A frame is a partial readout when its first image extension is smaller
    (fewer pixels) than the largest one among the frames of the same camera
    (``lbcb``/``lbcr`` file prefix) in `filenames`, e.g. the 2304 x 257
    window on chip 2 used to set sky-flat exposure times. A window is never
    larger than a full chip, so this holds however many windowed frames
    there are (the most common shape would not). Frames with fewer chips
    but full-size ones (co-pointing, a chip switched off) are not partial
    readouts. Frames whose headers cannot be read are reported as
    ``'unreadable: …'``.

    Returns
    -------
    dict
        ``{filename: reason}`` for the frames to leave out.
    """
    shapes = {}
    for name in filenames:
        try:
            hdr = fits.getheader(os.path.join(directory, name), 1)
            shapes[name] = (int(hdr['NAXIS2']), int(hdr['NAXIS1']))
        except Exception as err:
            shapes[name] = 'unreadable: {0}: {1}'.format(type(err).__name__,
                                                        err)
    out = {}
    for camera in sorted({os.path.basename(n)[:4] for n in filenames}):
        names = [n for n in filenames if os.path.basename(n)[:4] == camera]
        good = [shapes[n] for n in names if isinstance(shapes[n], tuple)]
        full = max(good, key=lambda sh: sh[0] * sh[1]) if good else None
        for n in names:
            if isinstance(shapes[n], str):
                out[n] = shapes[n]
            elif shapes[n][0] * shapes[n][1] < full[0] * full[1]:
                out[n] = 'chip shape {0[1]} x {0[0]}, full {1[1]} x {1[0]}'.format(
                    shapes[n], full)
    return out


def repeated_frames(filenames):
    """Extra copies of the same raw frame, e.g. repeat downloads.

    Two files are copies when their names agree up to ``.fits``
    (``x.fits``, ``x.fits.gz``, wget's ``x.fits.gz.1``), ignoring a
    ``' (1)'`` or ``' copy'`` added by a browser or the Finder. Only names
    are compared. The shortest name of each set is kept.

    Returns
    -------
    dict
        ``{filename: name of the copy kept}`` for the frames to leave out.
    """
    copies = {}
    for name in filenames:
        frame = re.sub(r'( ?\(\d+\)| copy( \d+)?)$', '', name.split('.fits')[0])
        copies.setdefault(frame, []).append(name)
    out = {}
    for names in copies.values():
        kept, *extra = sorted(names, key=lambda n: (len(n), n))
        out.update({name: kept for name in extra})
    return out


def lbcgo(raw_directory='./raw/',
            image_directory='./',
            lbc_chips=True,
            lbcr=True,
            lbcb=True,
            filter_names=None,
            bias_proc=False,
            do_astrometry=True,
            astrometric_catalog='GAIA-DR3',
            scamp_iterations=4,
            verbose=True, 
            clean=True,
            quicklook=True,
            keep_bad_chips=False,
            photcal=False):
    """Process a directory of LBC (Large Binocular Camera) data through the complete reduction pipeline.
    
    This function performs comprehensive data reduction for LBT LBC
    observations, including overscan subtraction, flat fielding, cosmic ray
    removal, chip extraction, astrometric calibration, and final image
    combination. The pipeline processes multi-extension FITS files from both
    LBC-Blue and LBC-Red cameras.
    
    Detailed Processing Steps:
    1. Collect and filter raw image files by camera and filter
    2. Create master bias frames (optional)
    3. Create master flat field frames per filter
    4. Remove overscan regions and trim images
    5. Apply bias correction (optional)
    6. Apply flat field correction
    7. Organize data by target and filter into subdirectories
    8. Extract individual CCD chips for astrometric processing
    9. Perform astrometric calibration using SExtractor/SCAMP (optional)
    10. Co-add registered images using SWARP (optional)
    11. Measure the photometric zero points of the mosaics (optional)
    
    Parameters
    ----------
    raw_directory : str, optional
        Path to directory containing raw LBC FITS files. Files should follow the 
        naming convention 'lbc[br].YYYYMMDD.NNNNNN.fits'. Default: './raw/'
    image_directory : str, optional
        Output directory for processed images and intermediate files. Default: './'
    lbc_chips : bool or list, optional
        CCD chips to process. If True, processes all 4 chips [1,2,3,4]. 
        Can specify subset as list (e.g., [1,3]). Default: True
    lbcr : bool, optional
        Process LBC-Red camera data. Default: True
    lbcb : bool, optional  
        Process LBC-Blue camera data. Default: True
    filter_names : list or None, optional
        List of filter names to process (e.g., ['g-SLOAN', 'r-SLOAN']). 
        If None, processes all filters found in data. Default: None
    bias_proc : bool, optional
        Apply bias frame correction. Requires bias frames in raw data. Default: False
    do_astrometry : bool, optional
        Perform astrometric calibration and image registration using SExtractor, 
        SCAMP, and SWARP. Requires external tools to be installed. Default: True
    astrometric_catalog : str, optional
        Astrometric reference catalog to use for SCAMP calibration. 
        Common options include 'GAIA-DR3', 'SDSS-R12', '2MASS', etc. Default: 'GAIA-DR3'
    scamp_iterations : int, optional
        Number of SCAMP iterations for astrometric solution refinement. 
        Minimum of 2 iterations recommended. Default: 4
    verbose : bool, optional
        Print detailed processing information and progress. Default: True
    clean : bool, optional
        Clean up intermediate files after processing. If True, removes the
        ``_over``/``_zero``/``_flat`` files from ``data/`` under
        ``image_directory``, and ``data/`` if it is then empty (see
        `go_scrub`). Default: True
    quicklook : bool, optional
        After registration (``do_astrometry=True``), write a quick-look QA
        figure and table, ``<object>.quicklook.pdf/.ecsv``, in each target
        directory (see `LBCgo.quicklook.make_quicklook`). Each run redoes
        the target's quick look over all its mosaics, so a second run for
        the other camera adds its filters. A failure here only warns.
        Default: True
    keep_bad_chips : bool, optional
        Combine chips whose astrometric solution is flagged by the QA
        (``astrometry_qa.ecsv``) instead of leaving them out of the mosaic
        with a warning (see `LBCgo.lbcregister.go_swarp`). Default: False
    photcal : bool, optional
        After registration, calibrate the mosaics against catalog stars in
        the field and write the zero points to their headers (see
        `LBCgo.photcal.go_photcal`). Needs ``do_astrometry=True`` and, for
        the catalogs, a network connection. A mosaic that can't be
        calibrated only gives a warning. Default: False
        
    Returns
    -------
    None
        Function performs file operations and creates output images in specified directories.
        Final products include flat-fielded individual chip images and (if do_astrometry=True) 
        astrometrically-calibrated combined images.
        
    Notes
    -----
    - Raw files are expected to be multi-extension FITS with 4 CCD extensions
    - SkyFlatTest images are automatically excluded from processing, as
      are other partial (windowed) readouts (`partial_readouts`)
    - External dependencies (SExtractor, SCAMP, SWARP) are required if do_astrometry=True
    - For nights with V-band observations from both cameras, run separately with 
      lbcr=False then lbcb=False to avoid inappropriate co-addition
    - Processing creates subdirectories organized by target name and filter
    - Intermediate files are moved to a 'data/' subdirectory during processing
    
    Examples
    --------
    Basic processing with astrometry:
    >>> lbcgo()
    
    Process only g-band data from LBC-Blue:
    >>> lbcgo(lbcb=True, lbcr=False, filter_names=['g-SLOAN'])
    
    Process without astrometric calibration:
    >>> lbcgo(do_astrometry=False)
    
    Custom directories and bias correction:
    >>> lbcgo(raw_directory='/data/lbc/raw/', 
    ...        image_directory='/data/lbc/reduced/',
    ...        bias_proc=True)
    """

    # Check that required external tools are available before starting
    if do_astrometry:
        check_external_dependencies()

    # It will go something like this...

    # Make sure the input directories have trailing slashes:
    if raw_directory[-1] != '/':
        raw_directory += '/'
    if image_directory[-1] != '/':
        image_directory += '/'

    ########## Collect basic image information
    # Find the raw files we'll use
    if lbcb & lbcr:
        lbc_file_base = 'lbc?.*.*.fits*'
    elif lbcb:
        lbc_file_base = 'lbcb.*.*.fits*'
    elif lbcr:
        lbc_file_base = 'lbcr.*.*.fits*'

    # What information do we want from the headers?
    keywds = ['object', 'filter', 'exptime', 'imagetyp', 
              'propid', 'lbcobnam',
              'airmass', 'HA', 
              'objra', 'objdec']

    ##### Collect the raw data list. HeaderCollection reads only the
    # keywords above, so raw frames with invalid header cards (e.g. an
    # unquoted ``PA_PNT = nan``) do not stop the scan.
    # Frames that cannot be read, or are windowed readouts, are found
    # first: an unreadable file would stop the header scan itself.
    raw_files = sorted(os.path.basename(f) for f in
                       glob(os.path.join(raw_directory, lbc_file_base)))
    skipped = partial_readouts(raw_directory, raw_files)
    unreadable = [f for f, why in skipped.items()
                  if why.startswith('unreadable')]
    ic0_all = HeaderCollection(raw_directory, keywords=keywds,
                               filenames=[f for f in raw_files
                                          if f not in unreadable])

    ### Remove sky flat test images by excluding files with lbcobnam matching 'SkyFlatTest*'
    # Get all files that do NOT match the SkyFlatTest pattern
    non_test_files = []
    for i, file in enumerate(ic0_all.files):
        # Get the lbcobnam value from the summary table
        lbcobnam_value = ic0_all.summary['lbcobnam'][i]
        if not str(lbcobnam_value).startswith('SkyFlatTest'):
            non_test_files.append(file)
    
    # Leave out unreadable frames and partial (windowed) readouts not
    # labelled SkyFlatTest (those are dropped above without a warning):
    # they have too few, too small chips for the pipeline.
    partial = {f: why for f, why in skipped.items()
               if f in non_test_files or f in unreadable}
    if partial:
        warnings.warn('Skipping {0} partial or unreadable raw frame(s): '
                      '{1}'.format(len(partial), '; '.join(
                          '{0} ({1})'.format(k, v)
                          for k, v in sorted(partial.items()))),
                      LBCgoWarning)
        non_test_files = [f for f in non_test_files if f not in partial]

    # Use each exposure once. Copies would overwrite each other's output or
    # be coadded twice. Done after the check above, so that a good copy is
    # used if another one is unreadable.
    repeats = repeated_frames(non_test_files)
    if repeats:
        warnings.warn('Skipping {0} repeated raw frame(s): {1}'.format(
                          len(repeats), '; '.join(
                              '{0} (using {1})'.format(k, v)
                              for k, v in sorted(repeats.items()))),
                      LBCgoWarning)
        non_test_files = [f for f in non_test_files if f not in repeats]

    # Create final collection with only non-SkyFlatTest files
    ic0 = HeaderCollection(raw_directory,
                           keywords=keywds, filenames=non_test_files)

    # Exit if (for some reason) no images are found in the raw_directory.
    num_images = np.size(ic0.summary['object'])
    if num_images == 0:
        print('WARNING: No images found.')
        return None

    # Science frames with a blank IMAGETYP are reduced; say so
    untyped = untyped_science_files(ic0)
    if untyped:
        warnings.warn('{0} frame(s) with a blank IMAGETYP taken as science '
                      'frames: {1}'.format(len(untyped), ', '.join(untyped)),
                      LBCgoWarning)

    ######### Create the master bias frame (if requested)
    if bias_proc == True:
        make_bias(ic0,
                  image_directory=image_directory,
                  raw_directory=raw_directory)

    ###### Define which chips to extract if default is chosen:
    if lbc_chips == True:
        lbc_chips = [1,2,3,4]

    ###### Per filter:
    #
    # Step through the filters in the ImageCollection unless user gives filter
    # list.
    #
    # For now nights with V-band filters in both LBCB and LBCR require running
    # the code with 'lbcr=False' then 'lbcb=False' to avoid coadding the two
    # images.

    # TODO: Loop B/R to avoid issues w/V-band from LBCB/LBCR?
    # TODO: Check for co-pointing files
    if filter_names == None:
        icX = HeaderCollection(raw_directory,
                        keywords=keywds,
                        filenames=science_files(ic0).tolist())
        filter_names = icX.values('filter',unique=True)

    if photcal and not do_astrometry:
        warnings.warn('photcal=True has no effect with do_astrometry=False, '
                      'which makes no mosaics', LBCgoWarning)
    mosaics = []

    # Target directories registered in this run (realpath -> path), for
    # the quick look after the filter loop
    quicklook_targets = {}

    # Loop through each of the filters
    for filter in filter_names:
        # Find the images with the filter of interest.
        if verbose == True:
            print('Processing {0} files.'.format(filter))

        # List of images in the current filter
        ic1 = HeaderCollection(raw_directory,
                        keywords=keywds,
                        filenames=(ic0.files_filtered(filter=filter)).tolist())

        # Make master flat fields.
        # Check to see if flat exists; if so, skip making the flat (time
        # consuming)
        flatname = 'flat.'+filter+'.fits'
        flatpath = os.path.join(image_directory, flatname)
        if os.path.lexists(flatpath) and not flat_is_mosaic_normalized(flatpath):
            # A master from before mosaic-wide normalization: reusing it
            # would bring back the chip-to-chip flux steps. Rebuild it.
            warnings.warn('{0} is a per-chip-normalized master flat (no '
                          'FLATNORM = MOSAIC); rebuilding it.'.format(flatpath),
                          LBCgoWarning)
            remake = True
        elif os.path.lexists(flatpath):
            # A master made for fewer chips cannot serve this run
            remake = False
            try:
                for chip in lbc_chips:
                    chip_extension(flatpath, chip)
            except ValueError as err:
                warnings.warn('{0} Rebuilding it.'.format(err), LBCgoWarning)
                remake = True
        else:
            remake = True
        if remake:
            made = make_flatfield(ic1,verbose=verbose,
                                  lbc_chips=lbc_chips,
                                  raw_directory=raw_directory,
                                  image_directory=image_directory)
            if made is None:
                # No usable flat (make_flatfield said why): skip this
                # filter rather than stop the run, and never fall back on
                # an older master of the wrong normalization (A3)
                science = science_files(ic1).tolist()
                warnings.warn('Skipping filter {0}: no master flat, so its '
                              '{1} science frame(s) are not reduced: '
                              '{2}'.format(filter, len(science),
                                           ', '.join(sorted(science))),
                              LBCgoWarning)
                continue
        else:
            print('Using existing {0}'.format(flatname))

        # Remove overscan, trim object files.
        overfiles = go_overscan(ic1,
                                lbc_chips=lbc_chips,
                                verbose=verbose,
                                raw_directory=raw_directory,
                                image_directory=image_directory)

        # Apply bias frames
        if bias_proc == True:
            # zero_files = go_bias(verbose=verbose)
            print('')

        # Image collection of object frames overscanned & bias subtracted
        ic2 = HeaderCollection(image_directory,
                    keywords=keywds,filenames=overfiles)

        # Apply the flatfields
        flatfiles = go_flatfield(ic2, return_files=True, lbc_chips=lbc_chips,
                                 image_directory=image_directory,
                                 input_directory=image_directory,
                                 flat_directory=image_directory,
                                 verbose=verbose,
                                 cosmiccorrect=False)

        # Image collection of object frames overscanned & bias subtracted + flattened
        ic3 = HeaderCollection(image_directory,
                    keywords=keywds,filenames=flatfiles)


        # Create directories for extracting individual chips.
        tgt_dirs, fltr_dirs = make_targetdirectories(ic3,
                         image_directory = image_directory,
                         verbose = verbose)

        # Extract individual chips
        go_extractchips(fltr_dirs, lbc_chips,
                        image_directory=image_directory, verbose=verbose)

        # Register and coadd the images
        if do_astrometry:
            mosaics += go_register(
                fltr_dirs,
                lbc_chips=lbc_chips,
                astrometric_catalog=astrometric_catalog,
                scamp_iterations=scamp_iterations,
                verbose=verbose,
                keep_bad_chips=keep_bad_chips) or []

            # Targets for the quick look, made once after all filters
            for tdir in tgt_dirs:
                key = os.path.realpath(tdir)
                quicklook_targets.setdefault(key, tdir)

    # Zero points, after all filters so that the bands of a target share one
    # catalog query, and before the quick look, which reports them
    if photcal and mosaics:
        go_photcal(mosaics, verbose=verbose)

    # Quick-look QA, once per target over all its mosaics (each call reads
    # every mosaic of the target); never let it stop a reduction
    if quicklook:
        for tdir in quicklook_targets.values():
            try:
                make_quicklook(tdir, verbose=verbose)
            except Exception as err:
                warnings.warn(f'quick look failed for {tdir}: '
                              f'{type(err).__name__}: {err}',
                              LBCgoWarning)

    # Let's do some clean-up.
    if clean:
        # Remove data/ (_over, _flat files).
        go_scrub(image_directory=image_directory, verbose=verbose)
    else:
        # We will eventually ...
        # Move _over, _zero, _flat files.
        print('')
