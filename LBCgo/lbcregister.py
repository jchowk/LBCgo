import os
import numpy as np
import shutil
import sys
import subprocess
from subprocess import Popen, DEVNULL
import shlex
from glob import glob
from astropy.io import fits
from .headers import HeaderCollection
import astropy.io.votable as votable
from astropy.table import Table
import LBCgo
import re
import tempfile
import warnings
from astropy.time import Time
from .exceptions import LBCgoWarning
from . import masks as lbcmasks
from .photcal import go_photcal



# Executable names differ between packagings: Debian/Ubuntu ship SExtractor
# as ``source-extractor`` and SWarp as ``SWarp``; Homebrew/conda use ``sex``
# and ``swarp``. The first name found on PATH wins.
ASTROMATIC_NAMES = {'sex': ('sex', 'source-extractor'),
                    'scamp': ('scamp',),
                    'swarp': ('swarp', 'SWarp')}


def _env_bin_dir():
    """Directory of the running Python's executables (its env's ``bin``)."""
    return os.path.dirname(os.path.abspath(sys.executable))


def find_astromatic_tool(tool):
    """Return the absolute path of an astromatic tool, or None if absent.

    The running Python's own environment (``bin`` next to
    ``sys.executable``) is searched first, then ``PATH``. Calling the
    tools by bare name used whichever came first on ``PATH``, so an
    un-activated env silently ran another env's binaries (J1619 testbed
    item 12: SWarp 2.38.0 from ``main`` instead of 2.41.5 from ``lbcgo``).

    Parameters
    ----------
    tool : {'sex', 'scamp', 'swarp'}
        Generic tool name; the alternatives in ``ASTROMATIC_NAMES`` are tried
        in order.
    """
    env_bin = _env_bin_dir()
    for name in ASTROMATIC_NAMES[tool]:
        candidate = os.path.join(env_bin, name)
        if os.path.isfile(candidate) and os.access(candidate, os.X_OK):
            return candidate
    for name in ASTROMATIC_NAMES[tool]:
        found = shutil.which(name)
        if found:
            return os.path.abspath(found)
    return None


def astromatic_version(tool):
    """Version string of an astromatic tool (from ``<tool> -v``), or None.

    `tool` is the generic name (``'sex'``, ``'scamp'``, ``'swarp'``); the
    executable is the one `find_astromatic_tool` picks, i.e. the one the
    pipeline runs.
    """
    exe = find_astromatic_tool(tool)
    if exe is None:
        return None
    try:
        out = subprocess.run([exe, '-v'], capture_output=True, text=True,
                             timeout=30)
    except Exception:
        return None
    m = re.search(r'version\s+(\S+)', out.stdout + out.stderr)
    return m.group(1) if m else None


def _launch(cmd, tool, verbose=True, cwd=None):
    """Start an astromatic tool; return the running process.

    Output goes to the terminal with `verbose`, else is discarded. A failure
    to start (missing or non-executable binary, bad argument) raises
    RuntimeError instead of being printed and swallowed, which left callers
    carrying on without the tool's products.
    """
    kwargs = {} if verbose else dict(stdout=DEVNULL, stderr=DEVNULL)
    try:
        return Popen(cmd, cwd=cwd, close_fds=True, **kwargs)
    except Exception as err:
        raise RuntimeError('{0} could not be started ({1}): {2}: {3}'.format(
            tool, cmd[0], type(err).__name__, err)) from err


# TODO: Offer an iterative treatment of SCAMP to get desired precision
# TODO: Photometric calibration / selection of filters

def go_sextractor(inputfile,
                configfile=None,
                paramfile = None,
                convfile = None,
                nnwfile = None,
                verbose=True,
                detect_thresh=5.0,
                analysis_thresh=None,
                back_size=32,
                back_filtersize=3,
                deblend_mincont=1e-4,
                use_weight=True,
                use_flags=True,
                weight_file=None,
                flag_file=None,
                subtracted_image=None):
    """Run SExtractor on a single chip image to produce a source catalog.

    Detects sources and writes a FITS_LDAC catalog (``<base>.cat``) alongside
    the input file. Default configuration files are read from the LBCgo
    package ``conf/`` directory. The defaults are tuned for alignment
    catalogs (small background mesh, aggressive deblending so stars on a
    bright galaxy are not merged into its segment).

    Parameters
    ----------
    inputfile : str
        Path to the chip FITS image to process.
    configfile : str or None, optional
        Path to a SExtractor configuration file. If None, uses the LBCgo
        default ``sextractor.lbc.conf``. Default: None
    paramfile : str or None, optional
        Path to a SExtractor output parameter file. If None, uses the LBCgo
        default ``sextractor.lbcoutput.param``. Default: None
    convfile : str or None, optional
        Path to a SExtractor convolution kernel file. If None, uses the
        LBCgo default ``default.conv``. Default: None
    nnwfile : str or None, optional
        Path to a SExtractor neural network weights file. If None, uses the
        LBCgo default ``default.nnw``. Default: None
    verbose : bool, optional
        Print the SExtractor command and progress. Default: True
    detect_thresh : float, optional
        ``DETECT_THRESH`` in sigma. Default: 5.0
    analysis_thresh : float or None, optional
        ``ANALYSIS_THRESH`` in sigma. None sets it equal to ``detect_thresh``
        (the config-file value of 1.5 would otherwise apply). Default: None
    back_size : int, optional
        ``BACK_SIZE`` background mesh in pixels (32 px = 7 arcsec). Default: 32
    back_filtersize : int, optional
        ``BACK_FILTERSIZE`` median filter size in meshes. Default: 3
    deblend_mincont : float, optional
        ``DEBLEND_MINCONT``. Stars on a bright galaxy hold well under 0.5 %
        of the galaxy segment's flux, so the SExtractor default (0.005) does
        not separate them. Default: 1e-4
    use_weight : bool, optional
        Pass the chip's ``<base>.weight.fits`` sidecar (written by
        ``go_flatfield``) as a ``MAP_WEIGHT`` image. Silently skipped when no
        weight file exists. Default: True
    use_flags : bool, optional
        Pass the chip's ``<base>.mask.fits`` sidecar as ``FLAG_IMAGE``;
        flags are then available as ``IMAFLAGS_ISO`` if requested in the
        parameter file. Skipped when no mask file exists. Default: True
    weight_file, flag_file : str or None, optional
        Explicit weight / flag images overriding the sidecar names.
    subtracted_image : str or None, optional
        Extended-target mode. A background-subtracted (e.g. ellipse-masked,
        high-passed) version of the chip image with the same pixel grid and
        WCS. SExtractor then runs on it with ``BACK_TYPE MANUAL``,
        ``BACK_VALUE 0`` so that galaxy structure is not re-estimated as
        background. The catalog is still named after ``inputfile``.
        Default: None

    Raises
    ------
    RuntimeError
        If SExtractor (``sex`` or ``source-extractor``) is not found, cannot
        be started, or exits with a non-zero status.

    Returns
    -------
    None
        Writes a FITS_LDAC catalog to ``<inputfile_base>.cat``.
        Returns None if a required configuration file is missing.
    """
    # Check if SExtractor is available (name depends on the packaging)
    sex_exe = find_astromatic_tool('sex')
    if sex_exe is None:
        raise RuntimeError("SExtractor (sex or source-extractor) is not "
                           "available. Please install it.")

    if configfile == None:
        # Use default config file from LBCgo package directories
        configfile = os.path.join(LBCgo.__path__[0], 'conf', 'sextractor.lbc.conf')
        if verbose:
            print("Using default SExtractor configuration file: {0}".format(configfile))
        

    # Use default if output.param file doesnt exist
    if paramfile == None:
        paramfile = os.path.join(LBCgo.__path__[0], 'conf', 'sextractor.lbcoutput.param')
        if verbose:
            print("Using default SExtractor parameter file: {0}".format(paramfile))
        file_exists = os.path.exists(paramfile)
        if not file_exists:
            print("Warning: SEXTRACTOR paramater file {0} "
                  "does not exist".format(paramfile))
            return None

    # Set default convolution file if not provided
    if convfile == None:
        convfile = os.path.join(LBCgo.__path__[0], 'conf', 'default.conv')
        if verbose:
            print("Using default SExtractor convolution file: {0}".format(convfile))

    # Test for convolution file
    file_exists = os.path.exists(convfile)
    if not file_exists:
        print("Warning: SEXTRACTOR convolution file {0} "
              "does not exist".format(convfile))
        return None

    # Set default neural network weights file if not provided
    if nnwfile == None:
        nnwfile = os.path.join(LBCgo.__path__[0], 'conf', 'default.nnw')
        if verbose:
            print("Using default SExtractor neural network weights file: {0}".format(nnwfile))

    # Test for NNW file
    file_exists = os.path.exists(nnwfile)
    if not file_exists:
        print("Warning: SEXTRACTOR convolution file {0} "
              "does not exist".format(nnwfile))
        return None

    # Base filename:
    filebase = inputfile.replace('.fits','')

    # Source extractor catalog suffix
    outputsuffix = '.cat'
    outputcatalog = filebase+outputsuffix

    if analysis_thresh is None:
        analysis_thresh = detect_thresh

    # Weight map (inverse variance; 0 = bad pixel) and flag image (mask)
    if weight_file is None and use_weight:
        weight_file = lbcmasks.sidecar_name(inputfile, 'weight')
    if weight_file is not None and not os.path.exists(weight_file):
        if use_weight and verbose:
            print("No weight map found for {0}; running unweighted.".format(inputfile))
        weight_file = None

    if flag_file is None and use_flags:
        flag_file = lbcmasks.sidecar_name(inputfile, 'mask')
    if flag_file is not None and not os.path.exists(flag_file):
        flag_file = None

    # Extended-target mode: background already removed from the input
    detect_image = inputfile if subtracted_image is None else subtracted_image

    # SExtractor's option parser splits on whitespace and does not honour
    # quotes, so a path containing a space (e.g. a Dropbox folder) silently
    # breaks the run. Stage symlinks in a space-free temporary directory.
    paths = {'image': detect_image, 'config': configfile, 'param': paramfile,
             'conv': convfile, 'nnw': nnwfile, 'weight': weight_file,
             'flag': flag_file, 'catalog': outputcatalog}
    needs_links = any(v is not None and ' ' in str(v) for v in paths.values())
    stage = None
    if needs_links or flag_file is not None:
        stage = tempfile.TemporaryDirectory(prefix='lbcgo_sex_')
    if needs_links:
        staged = {}
        for role, path in paths.items():
            if path is None:
                continue
            name = os.path.basename(path).replace(' ', '_')
            staged[role] = os.path.join(stage.name, name)
            if role != 'catalog':
                os.symlink(os.path.abspath(path), staged[role])
        paths = {**paths, **staged}

    # With a flag image, add the per-source mask-flag columns to a staged copy
    # of the parameter file (SExtractor fails if they are requested without a
    # FLAG_IMAGE, so they cannot live in the default file).
    if flag_file is not None:
        with open(paths['param']) as fh:
            active = [ln.split('#')[0].strip() for ln in fh]
        extra = [c for c in ('IMAFLAGS_ISO(1)', 'NIMAFLAGS_ISO(1)')
                 if c not in active]
        if extra:
            augmented = os.path.join(stage.name, 'flags.param')
            with open(paths['param']) as fh, open(augmented, 'w') as out:
                out.write(fh.read().rstrip('\n') + '\n' + '\n'.join(extra) + '\n')
            paths['param'] = augmented

    # SExtractor flags
    cmd_flags = ['-c', paths['config'],
                 '-CATALOG_NAME', paths['catalog'],
                 '-CATALOG_TYPE', 'FITS_LDAC',
                 # By default SExtractor merges <image>.head into the
                 # catalog header. That is the SCAMP solution of an earlier
                 # run, perhaps a wrong one, and the next SCAMP run would
                 # start from it: use a suffix that matches no file.
                 '-HEADER_SUFFIX', '.no_head',
                 '-PARAMETERS_NAME', paths['param'],
                 '-FILTER_NAME', paths['conv'],
                 '-STARNNW_NAME', paths['nnw'],
                 '-DETECT_THRESH', str(detect_thresh),
                 '-ANALYSIS_THRESH', str(analysis_thresh),
                 '-BACK_SIZE', str(back_size),
                 '-BACK_FILTERSIZE', str(back_filtersize),
                 '-DEBLEND_MINCONT', str(deblend_mincont)]
    if weight_file is not None:
        cmd_flags += ['-WEIGHT_TYPE', 'MAP_WEIGHT',
                      '-WEIGHT_IMAGE', paths['weight']]
    if flag_file is not None:
        cmd_flags += ['-FLAG_IMAGE', paths['flag']]
    if subtracted_image is not None:
        cmd_flags += ['-BACK_TYPE', 'MANUAL', '-BACK_VALUE', '0']

    # Put together the SExtractor command
    cmd = [sex_exe, paths['image']] + cmd_flags

    try:
        if verbose:
            print('########### SEXTRACTOR run for {0} '
                  '########### \n'.format(inputfile.replace('.cat', '')))
            print(shlex.join(cmd))
        status = _launch(cmd, 'SExtractor', verbose=verbose).wait()
        if status != 0:
            raise RuntimeError('SExtractor exited with status {0} for '
                               '{1}'.format(status, inputfile))
        # Bring the catalog out of the staging directory
        if stage is not None and os.path.exists(paths['catalog']):
            shutil.move(paths['catalog'], outputcatalog)
    finally:
        if stage is not None:
            stage.cleanup()


def scamp_iteration_settings(iteration):
    """Return the SCAMP tolerances for a 0-based iteration number.

    Every iteration uses ``MOSAIC_TYPE LOOSE``. Iteration 0 reads ``.ahead``
    files (or the image WCS) with wide tolerances; every later iteration
    reads the previous ``.head`` and uses the same, tighter tolerances.

    History (J1619+3342 LBC testbed, 2026-11-30):

    - ``FIX_FOCALPLANE`` after the first pass raised the internal rms from
      ~0.03" to 0.3-0.7" (LBCR i-band); it was dropped.
    - Tightening further in iterations 3-4 (``POSITION_MAXERR`` 0.05' and
      0.025', ``POSANGLE_MAXERR`` 1 deg, ``PIXSCALE_MAXERR`` 1.05,
      ``CROSSID_RADIUS`` 2.5") sent LBCB chip 4 (rotated 90 deg on the sky)
      to wrong pattern matches 20-380" away in g-SLOAN. Repeating
      iteration 2's tolerances fixed it (chip 4 at 0.050" vs Gaia) and left
      i and r unchanged or better.
    """
    if iteration == 0:
        return dict(mosaic_type='LOOSE', pixscale_maxerr='1.2',
                    position_maxerr='1', posangle_maxerr='5.0',
                    crossid_radius='7.5', aheader_suffix='.ahead')
    return dict(mosaic_type='LOOSE', pixscale_maxerr='1.1',
                position_maxerr='0.1', posangle_maxerr='3.0',
                crossid_radius='5.0', aheader_suffix='.head')


def go_scamp(inputfile,
             astrometric_catalog='GAIA-DR3',
             astrometric_method = 'exposure',
             num_iterations = 3,
             configfile=None,
             verbose=True):

    """Run SCAMP to compute an astrometric solution for a chip catalog.

    Matches the SExtractor FITS_LDAC catalog against an astrometric reference
    catalog and writes a ``.head`` WCS solution file. SCAMP is run iteratively
    with progressively tighter tolerance parameters to refine the solution.
    A minimum of 2 iterations is enforced.

    Parameters
    ----------
    inputfile : str
        Path to the chip FITS image or SExtractor catalog (``*.fits`` or
        ``*.cat``). The function converts ``.fits`` to ``.cat`` automatically.
    astrometric_catalog : str, optional
        Reference catalog for cross-matching. Common options: ``'GAIA-DR3'``,
        ``'GAIA-DR2'``, ``'2MASS'``, ``'USNO-B1'``. Default: ``'GAIA-DR3'``
    astrometric_method : str, optional
        Deprecated and ignored (it never had an effect). The mosaic type is
        set per iteration; for focal-plane solutions use :func:`go_scamp_joint`.
    num_iterations : int, optional
        Number of SCAMP iterations. Fewer than 2 will be raised to 2.
        Default: 3
    configfile : str or None, optional
        Path to a SCAMP configuration file. If None, uses the LBCgo default
        ``scamp.lbc.conf``. Default: None
    verbose : bool, optional
        Print SCAMP commands and progress. Default: True

    Raises
    ------
    RuntimeError
        If SCAMP is not found, cannot be started, or exits with a non-zero
        status.

    Returns
    -------
    None
        Writes a ``.head`` WCS solution file alongside the input catalog.
    """

    # Check if SCAMP is available
    if find_astromatic_tool('scamp') is None:
        raise RuntimeError("SCAMP is not available. Please install it.")

    # Make sure the input file is a SEXTRACTOR catalog:
    inputfile = inputfile.replace('.fits','.cat')
    xmlfile = inputfile.replace('.cat','.xml')

    # Make sure we have a configuration file:
    if configfile == None:
        # Use default SCAMP config file from LBCgo package directories
        configfile = os.path.join(LBCgo.__path__[0], 'conf', 'scamp.lbc.conf')
        if verbose:
            print("Using default SCAMP configuration file: {0}".format(configfile))

    # Using only a single iteration of SCAMP doesn't do well enough. Force at
    # least two iterations:
    if num_iterations < 2:
        print('WARNING: Use at least 2 SCAMP iterations. Setting num_iterations = 2...')
        num_iterations = 2

    # Perform the iterations
    for scmpiter in np.arange(num_iterations):
        it = scamp_iteration_settings(scmpiter)

        cmd_flags = ' -c '+ configfile + \
            ' -MOSAIC_TYPE '+it['mosaic_type']+ \
            ' -PIXSCALE_MAXERR '+it['pixscale_maxerr']+ \
            ' -POSANGLE_MAXERR '+it['posangle_maxerr']+ \
            ' -POSITION_MAXERR '+it['position_maxerr']+ \
            ' -ASTREF_CATALOG '+astrometric_catalog+ \
            ' -AHEADER_SUFFIX '+it['aheader_suffix']+ \
            ' -CROSSID_RADIUS '+it['crossid_radius']+\
            ' -XML_NAME '+xmlfile

        # Create the final command:
        cmd = find_astromatic_tool('scamp')+' '+inputfile+cmd_flags

        if verbose:
            print('########### SCAMP iteration {0} for {1} '
            '########### \n'.format(scmpiter+1,
            inputfile.replace('.cat','')))
            # Diagnostics
            print(cmd)
        status = _launch(shlex.split(cmd), 'SCAMP', verbose=verbose).wait()
        if status != 0:
            raise RuntimeError('SCAMP exited with status {0} (iteration '
                               '{1})'.format(status, scmpiter + 1))


    # Read XML file after last iteration
    scamp_diagnostic = (votable.parse(xmlfile)).get_first_table().array
    xy_dispersion = scamp_diagnostic['AstromSigma_Reference'].data
    astrometric_dispersion = np.sqrt(np.sum(xy_dispersion**2))

    # TODO: Do something with the astrometric dispersion


CHIP_FILE_RE = re.compile(r'^(?P<base>.*)_(?P<chip>\d+)\.fits$')


def group_chips_by_exposure(chip_files):
    """Group ``<base>_<chip>.fits`` names by exposure.

    Returns
    -------
    dict
        ``{base: [chip files sorted by chip number]}`` in order of first
        appearance; ``base`` includes the directory.
    """
    groups = {}
    for fl in chip_files:
        m = CHIP_FILE_RE.match(fl)
        if m is None:
            raise ValueError("Not a chip file (<base>_<chip>.fits): "
                             "{0}".format(fl))
        groups.setdefault(m.group('base'), []).append((int(m.group('chip')), fl))
    return {b: [f for _, f in sorted(v)] for b, v in groups.items()}


def merge_ldac(chip_catalogs, output_catalog):
    """Concatenate the LDAC extensions of several catalogs into one.

    SCAMP's focal-plane modes need one catalog per exposure with one
    (``LDAC_IMHEAD``, ``LDAC_OBJECTS``) HDU pair per chip. The pairs are
    appended in the order the catalogs are given (chip order); the primary
    HDU comes from the first catalog. ``FITSFILE``/``FITSEXT``/``FITSNEXT``
    in each ``LDAC_IMHEAD`` are renumbered to describe the merged file.

    Parameters
    ----------
    chip_catalogs : list of str
        SExtractor FITS_LDAC catalogs, one per chip.
    output_catalog : str
        Merged catalog to write (overwritten).

    Returns
    -------
    str
        ``output_catalog``
    """
    # Work on the raw FITS bytes: an astropy round trip rewrites the
    # space-padded 80-character header cards in LDAC_IMHEAD as NUL-padded,
    # which makes SCAMP fault (SIGSEGV/SIGBUS).
    blocks, n_imhead = [], 0
    for icat, cat in enumerate(chip_catalogs):
        with open(cat, 'rb') as fh:
            raw = fh.read()
        with fits.open(cat, memmap=False) as hdul:
            # The primary comes from the first catalog only; the rest are
            # (IMHEAD, OBJECTS) pairs
            for i in range(0 if icat == 0 else 1, len(hdul)):
                info = hdul.fileinfo(i)
                block = bytearray(raw[info['hdrLoc']:info['datLoc'] + info['datSpan']])
                is_imhead = hdul[i].name == 'LDAC_IMHEAD'
                n_imhead += is_imhead
                blocks.append((is_imhead, block, info['datLoc'] - info['hdrLoc'],
                               hdul[i].header['NAXIS1'] if is_imhead else 0))

    # SCAMP locates each extension through FITSEXT/FITSNEXT (and names the
    # field via FITSFILE) in its LDAC_IMHEAD. Chip catalogs all say 1 of 1;
    # renumber as SExtractor does for a native multi-extension image.
    exposure_name = os.path.basename(output_catalog).replace('.cat', '.fits')
    ext = 0
    with open(output_catalog, 'wb') as out:
        for is_imhead, block, dstart, nbytes in blocks:
            if is_imhead:
                ext += 1
                new_values = {'FITSFILE': exposure_name, 'FITSEXT': ext,
                              'FITSNEXT': n_imhead}
                for off in range(dstart, dstart + nbytes, 80):
                    key = block[off:off + 8].decode('ascii').strip()
                    if key in new_values:
                        old = fits.Card.fromstring(block[off:off + 80].decode('ascii'))
                        block[off:off + 80] = fits.Card(
                            key, new_values[key], old.comment).image.encode('ascii')
            out.write(block)
    return output_catalog


def split_head(exposure_head, chip_heads):
    """Split a multi-section SCAMP ``.head`` file into per-chip files.

    SCAMP writes one section per catalog extension, each terminated by an
    ``END`` card, in extension (chip) order.

    Parameters
    ----------
    exposure_head : str
        The ``.head`` file SCAMP wrote for a merged exposure catalog.
    chip_heads : list of str
        Output filenames, one per chip, in the same order as the merged
        catalog's extensions.

    Raises
    ------
    ValueError
        If the number of sections differs from ``len(chip_heads)``.
    """
    with open(exposure_head) as fh:
        lines = fh.read().splitlines()
    sections, current = [], []
    for ln in lines:
        current.append(ln)
        if ln.strip() == 'END':
            sections.append(current)
            current = []
    if len(sections) != len(chip_heads):
        raise ValueError("{0} has {1} header sections but {2} chips were "
                         "expected".format(exposure_head, len(sections),
                                           len(chip_heads)))
    for name, sect in zip(chip_heads, sections):
        with open(name, 'w') as out:
            out.write('\n'.join(sect) + '\n')


def read_head_sections(head_file):
    """Return one ``astropy.io.fits.Header`` per ``END``-terminated section."""
    with open(head_file) as fh:
        lines = fh.read().splitlines()
    headers, current = [], []
    for ln in lines:
        current.append(ln)
        if ln.strip() == 'END':
            headers.append(fits.Header.fromstring('\n'.join(current), sep='\n'))
            current = []
    return headers


def scamp_qa_table(xmlfile, groups, max_ref_rms=0.2, min_xy_contrast=2.0,
                   astref_catalog='GAIA-DR3', astref_epoch=None):
    """Build the astrometry QA table from a joint SCAMP run.

    Per-chip numbers come from the ``.head`` sections (``ASTIRMS``/``ASTRRMS``
    are in degrees, converted to arcsec; ``FLXSCALE``), per-exposure numbers
    from the SCAMP XML ``Fields`` table (``XY_Contrast``, reference-match
    count and rms).

    Parameters
    ----------
    xmlfile : str
        SCAMP XML written by the last iteration.
    groups : dict
        ``{exposure base: [chip files]}`` as from
        :func:`group_chips_by_exposure`; ``<base>_exp.head`` must exist.
    max_ref_rms : float, optional
        A chip is flagged when either axis' reference rms (arcsec) exceeds
        this, or is exactly 0 (no reference matches).
    min_xy_contrast : float, optional
        An exposure is flagged when SCAMP's ``XY_Contrast`` is below this.
    astref_catalog, astref_epoch : str, optional
        Recorded in the table metadata with the SCAMP version.

    Returns
    -------
    astropy.table.Table
        One row per exposure chip; ``bad`` is True where any check failed and
        ``reason`` lists the failed checks.
    """
    fields = votable.parse(xmlfile).get_first_table().to_table()
    by_cat = {os.path.basename(str(r['Catalog_Name'])): r for r in fields}

    rows, scamp_version = [], None
    for base, chips in groups.items():
        heads = read_head_sections(base + '_exp.head')
        if len(heads) != len(chips):
            raise ValueError("{0}_exp.head has {1} sections for {2} chips"
                             .format(base, len(heads), len(chips)))
        field = by_cat.get(os.path.basename(base) + '_exp.cat')
        if scamp_version is None:
            for h in heads[:1]:
                m = re.search(r'SCAMP version (\S+)', ' '.join(map(str, h['HISTORY'])))
                scamp_version = m.group(1) if m else None
        # No XY_Contrast column when SCAMP ran without pattern matching
        contrast = float(field['XY_Contrast']) if field is not None \
            and 'XY_Contrast' in fields.colnames else np.nan
        ref_ndeg = int(field['NDeg_Reference']) if field is not None else 0
        for ext, (chipfile, h) in enumerate(zip(chips, heads), start=1):
            m = CHIP_FILE_RE.match(chipfile)
            irms = [3600.*float(h.get('ASTIRMS{0}'.format(i), 0.)) for i in (1, 2)]
            rrms = [3600.*float(h.get('ASTRRMS{0}'.format(i), 0.)) for i in (1, 2)]
            reasons = []
            if max(rrms) == 0.:
                reasons.append('no_ref_match')
            elif max(rrms) > max_ref_rms:
                reasons.append('ref_rms')
            if not contrast >= min_xy_contrast:
                reasons.append('low_contrast')
            rows.append((os.path.basename(base), int(m.group('chip')), ext,
                         irms[0], irms[1], rrms[0], rrms[1],
                         float(h.get('FLXSCALE', np.nan)), ref_ndeg, contrast,
                         bool(reasons), ','.join(reasons)))
    qa = Table(rows=rows, names=['exposure', 'chip', 'ext',
                                 'int_rms_x', 'int_rms_y',
                                 'ref_rms_x', 'ref_rms_y', 'flxscale',
                                 'n_ref_dof', 'xy_contrast', 'bad', 'reason'],
               dtype=[str, int, int, float, float, float, float, float, int,
                      float, bool, str])
    for col in ('int_rms_x', 'int_rms_y', 'ref_rms_x', 'ref_rms_y'):
        qa[col].unit = 'arcsec'
    qa.meta.update(scamp_version=scamp_version, astref_catalog=astref_catalog,
                   astref_epoch=astref_epoch, max_ref_rms=max_ref_rms,
                   min_xy_contrast=min_xy_contrast)
    return qa


def wcs_from_head(chip_file, head_file=None):
    """Astropy WCS of a chip image with a SCAMP ``.head`` applied.

    The ``.head`` cards replace those of the image extension; with ``PV``
    distortion terms the ``TAN`` projection becomes ``TPV`` (what SCAMP and
    SWarp mean by TAN + PV).
    """
    from astropy.wcs import WCS, FITSFixedWarning
    if head_file is None:
        head_file = os.path.splitext(chip_file)[0] + '.head'
    with fits.open(chip_file) as hdul:
        hdr = (hdul[1] if len(hdul) > 1 else hdul[0]).header.copy()
    has_cd = False
    with open(head_file) as fh:
        for line in fh:
            key = line[:8].strip()
            if key in ('', 'END', 'COMMENT', 'HISTORY') or line[8:10] != '= ':
                continue
            card = fits.Card.fromstring(line.rstrip('\n').ljust(80))
            hdr[card.keyword] = card.value
            has_cd |= card.keyword.startswith('CD')
    if has_cd:
        for key in [k for k in hdr if k.startswith(('PC1_', 'PC2_', 'CDELT'))]:
            del hdr[key]
    if any(k.startswith('PV') for k in hdr):
        for key in ('CTYPE1', 'CTYPE2'):
            hdr[key] = str(hdr[key]).replace('-TAN', '-TPV')
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', FITSFixedWarning)
        return WCS(hdr)


def chip_astrometry_qa(chip_files, refcat_file, match_radius=0.5,
                       max_magerr=0.05, min_match_frac=0.5,
                       max_chip_rms=0.2):
    """Check each chip's SCAMP solution against the reference catalog.

    SCAMP's own statistics (``ASTIRMS``/``ASTRRMS`` in the ``.head``, the
    XML ``Fields`` table) are per exposure or per instrument, so one chip
    with a runaway solution does not show in them. Here each chip's
    SExtractor catalog (``<base>_<chip>.cat``; ``FLAGS == 0``,
    ``MAGERR_AUTO < max_magerr``) is projected through its ``.head``
    (`wcs_from_head`) and matched to the reference stars (``X_WORLD``,
    ``Y_WORLD`` of a FITS-LDAC reference catalog) within `match_radius`
    arcsec.

    Returns a Table with one row per chip: ``exposure``, ``chip``,
    ``n_cat``, ``n_match``, ``match_rms`` and median offsets ``match_dra``,
    ``match_ddec`` (arcsec; reference minus chip), and ``chip_bad`` /
    ``chip_reason``: ``few_matches`` if ``n_match`` is below
    `min_match_frac` x the median of the exposure's chips, ``match_rms`` if
    the rms exceeds `max_chip_rms`.
    """
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    ref = Table.read(refcat_file, hdu='LDAC_OBJECTS')
    refpos = SkyCoord(ref['X_WORLD'], ref['Y_WORLD'], unit='deg')
    rows = []
    for chip_file in chip_files:
        m = CHIP_FILE_RE.match(os.path.basename(chip_file))
        cat = Table.read(os.path.splitext(chip_file)[0] + '.cat',
                         hdu='LDAC_OBJECTS')
        cat = cat[(cat['FLAGS'] == 0) & (cat['MAGERR_AUTO'] < max_magerr)]
        n_match, rms, dra, ddec = 0, np.nan, np.nan, np.nan
        if len(cat):
            pos = wcs_from_head(chip_file).pixel_to_world(
                np.asarray(cat['XWIN_IMAGE']) - 1,
                np.asarray(cat['YWIN_IMAGE']) - 1)
            idx, sep, _ = pos.match_to_catalog_sky(refpos)
            ok = sep < match_radius * u.arcsec
            n_match = int(ok.sum())
            if n_match:
                rms = float(np.sqrt(np.mean(sep[ok].arcsec ** 2)))
                d_ra, d_dec = pos[ok].spherical_offsets_to(refpos[idx[ok]])
                dra = float(np.median(d_ra.to_value(u.arcsec)))
                ddec = float(np.median(d_dec.to_value(u.arcsec)))
        rows.append((m.group('base') if m else os.path.basename(chip_file),
                     int(m.group('chip')) if m else -1, len(cat), n_match,
                     rms, dra, ddec))
    qa = Table(rows=rows, names=['exposure', 'chip', 'n_cat', 'n_match',
                                 'match_rms', 'match_dra', 'match_ddec'],
               dtype=[str, int, int, int, float, float, float])
    qa['exposure'] = [os.path.basename(e) for e in qa['exposure']]
    for col in ('match_rms', 'match_dra', 'match_ddec'):
        qa[col].unit = 'arcsec'
    bad, reasons = [], []
    for row in qa:
        same = qa['exposure'] == row['exposure']
        why = []
        if row['n_match'] < min_match_frac * np.median(qa['n_match'][same]):
            why.append('few_matches')
        if not row['match_rms'] <= max_chip_rms:
            why.append('match_rms')
        bad.append(bool(why))
        reasons.append(','.join(why))
    qa['chip_bad'] = bad
    qa['chip_reason'] = reasons
    qa.meta.update(match_radius=match_radius, min_match_frac=min_match_frac,
                   max_chip_rms=max_chip_rms)
    return qa


def align_chip_to_reference(chip_file, refcat_file, max_shift=150.,
                            max_rotation=3., max_magerr=0.05,
                            min_matches=10, max_false_alarm=1e-6,
                            max_sources=1500):
    """Linear WCS of a chip from a search for its offset to the reference.

    Independent of SCAMP's pattern matching. The reference stars are put on
    the chip with its header WCS, rotated about the chip center in steps of
    0.1 deg up to `max_rotation`, and the offsets of all (detection, star)
    pairs are counted in 15-px boxes: the true offset gives a peak, chance
    pairs a flat background. The stars matched from there on (the radius
    shrinks from 15 to 4 px) give a linear WCS by least squares (CD matrix
    and CRPIX; CRVAL is kept). SCAMP adds the distortion.

    Parameters
    ----------
    chip_file : str
        Chip image ``<base>_<chip>.fits``; its ``.cat`` must exist.
    refcat_file : str
        FITS-LDAC reference catalog (`LBCgo.refcat` format).
    max_shift : float, optional
        Largest offset searched on each axis (arcsec). Default: 150
    max_rotation : float, optional
        Largest rotation searched (deg). Default: 3
    max_magerr : float, optional
        Use detections with ``MAGERR_AUTO`` below this. Default: 0.05
    min_matches : int, optional
        Fewest pairs at the peak, and in the final fit. Default: 10
    max_false_alarm : float, optional
        Largest expected number of chance peaks this high over the whole
        search (Poisson). Default: 1e-6
    max_sources : int, optional
        Use at most this many of the brightest detections, and twice as many
        of the brightest stars (the area searched is about twice the chip),
        which bounds time and memory in crowded fields. Default: 1500

    Returns
    -------
    (astropy.io.fits.Header, dict) or (None, dict)
        Cards for a SCAMP ``.ahead`` file, or None without a significant
        peak or a good fit; and ``n_peak``, ``background``, ``rotation``
        (deg), ``shift`` (px), ``n_fit``, ``fit_rms`` (arcsec).
    """
    from astropy.wcs import WCS, FITSFixedWarning
    from scipy.ndimage import uniform_filter
    from scipy.spatial import cKDTree
    from scipy.stats import poisson
    with fits.open(chip_file) as hdul:
        hdr = (hdul[1] if len(hdul) > 1 else hdul[0]).header.copy()
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', FITSFixedWarning)
        wcs = WCS(hdr)
    nx, ny = hdr['NAXIS1'], hdr['NAXIS2']
    center = np.array([nx / 2., ny / 2.])
    cat = Table.read(os.path.splitext(chip_file)[0] + '.cat',
                     hdu='LDAC_OBJECTS')
    cat = cat[(cat['FLAGS'] == 0) & (cat['MAGERR_AUTO'] < max_magerr)]
    if len(cat) > max_sources:
        cat = cat[np.argsort(cat['MAG_AUTO'])[:max_sources]]
    det = np.column_stack([cat['XWIN_IMAGE'], cat['YWIN_IMAGE']]).astype(float)
    ref = Table.read(refcat_file, hdu='LDAC_OBJECTS')
    ref.sort('MAG')
    # Tangent-plane position (deg) of each star about CRVAL; the linear WCS
    # relates it to pixels. Stars far from the field are dropped first: the
    # projection is undefined beyond 90 deg.
    ra, dec = np.radians(ref['X_WORLD']), np.radians(ref['Y_WORLD'])
    ra0, dec0 = np.radians(wcs.wcs.crval)
    cosc = (np.sin(dec0) * np.sin(dec)
            + np.cos(dec0) * np.cos(dec) * np.cos(ra - ra0))
    near = cosc > np.cos(np.radians(2.))
    ra, dec, cosc = ra[near], dec[near], cosc[near]
    plane = np.degrees(np.column_stack([
        np.cos(dec) * np.sin(ra - ra0) / cosc,
        (np.cos(dec0) * np.sin(dec)
         - np.sin(dec0) * np.cos(dec) * np.cos(ra - ra0)) / cosc]))
    cd = wcs.pixel_scale_matrix
    star = plane @ np.linalg.inv(cd).T + wcs.wcs.crpix - center
    scale = np.sqrt(abs(np.linalg.det(cd))) * 3600.
    half = 5. * np.ceil(max_shift / scale / 5.)      # px, whole 5-px bins
    # Stars that can land on the chip at any shift and rotation searched
    reach = half + np.radians(max_rotation) * np.hypot(*center)
    inside = np.all(np.abs(star) < center + reach, axis=1)
    star, plane = (v[inside][:2 * max_sources] for v in (star, plane))
    info = dict(n_peak=0, background=np.nan, rotation=np.nan,
                shift=(np.nan, np.nan), n_fit=0, fit_rms=np.nan)
    if len(det) < min_matches or len(star) < min_matches:
        return None, info

    nbin = int(2 * half / 5.)
    angles = np.linspace(-max_rotation, max_rotation,
                         2 * int(round(max_rotation / 0.1)) + 1)
    best = None
    for angle in angles:
        c, s = np.cos(np.radians(angle)), np.sin(np.radians(angle))
        off = ((det - center)[:, None]
               - (star @ np.array([[c, s], [-s, c]]))[None]).reshape(-1, 2)
        ij = np.floor((off + half) / 5.).astype(int)
        ij = ij[np.all((ij >= 0) & (ij < nbin), axis=1)]
        pairs = np.bincount(ij[:, 0] * nbin + ij[:, 1],
                            minlength=nbin**2).reshape(nbin, nbin).astype(float)
        box = 9. * uniform_filter(pairs, 3, mode='constant')
        k = np.unravel_index(box.argmax(), box.shape)
        if best is None or box[k] > best[0] + 0.5:
            best = (box[k], angle, k,
                    9. * uniform_filter(pairs, 41, mode='nearest')[k])
    npeak, angle, k, background = best
    shift = (np.array(k) + 0.5) * 5. - half
    info.update(n_peak=int(round(npeak)), background=float(background),
                rotation=float(angle), shift=tuple(shift.tolist()))
    if npeak < min_matches or poisson.sf(npeak - 1, background) \
            * nbin**2 * len(angles) > max_false_alarm:
        return None, info

    c, s = np.cos(np.radians(angle)), np.sin(np.radians(angle))
    rot = np.array([[c, -s], [s, c]])
    # Plane position of each detection for the offset and rotation found:
    # pixel = rot . (cd^-1 . plane + crpix - center) + center + shift
    found = ((det - center - shift) @ rot + center - wcs.wcs.crpix) @ cd.T
    # Collect the pairs with a polynomial of rising degree: LBC's distortion
    # over a chip is several px, so a linear fit would keep only the core
    unit = (det - center) / center
    for radius, degree in ((15., 1), (15., 2), (8., 3), (4., 3), (4., 3)):
        dist, idx = cKDTree(plane).query(
            found, distance_upper_bound=radius * scale / 3600.)
        ok = np.isfinite(dist)
        terms = np.column_stack([unit[:, 0]**i * unit[:, 1]**j
                                 for i in range(degree + 1)
                                 for j in range(degree + 1 - i)])
        if ok.sum() < max(min_matches, terms.shape[1] + 3):
            return None, info
        found = terms @ np.linalg.lstsq(terms[ok], plane[idx[ok]],
                                        rcond=None)[0]
    resid = (found[ok] - plane[idx[ok]]) * 3600.
    info.update(n_fit=int(ok.sum()),
                fit_rms=float(np.sqrt(np.mean(np.sum(resid**2, axis=1)))))
    # Linear WCS through the same pairs
    design = np.column_stack([det[ok], np.ones(ok.sum())])
    coef = np.linalg.lstsq(design, plane[idx[ok]], rcond=None)[0]
    cd_fit = coef[:2].T
    crpix = -np.linalg.solve(cd_fit, coef[2])
    # A chance alignment does not keep the pixel scale and the right angles
    gram = np.linalg.solve(cd, cd_fit)
    if np.max(np.abs(gram.T @ gram - np.eye(2))) > 0.05:
        return None, info
    out = fits.Header()
    for i in (0, 1):
        out['CTYPE{0}'.format(i + 1)] = ('RA---TAN', 'DEC--TAN')[i]
        out['CRVAL{0}'.format(i + 1)] = float(wcs.wcs.crval[i])
        out['CRPIX{0}'.format(i + 1)] = float(crpix[i])
        for j in (0, 1):
            out['CD{0}_{1}'.format(i + 1, j + 1)] = float(cd_fit[i, j])
        # No distortion: replaces PV terms the catalog header may carry
        for j in (0, 1, 2, 4, 5, 6, 7, 8, 9, 10):
            out['PV{0}_{1}'.format(i + 1, j)] = float(j == 1)
    return out, info


def _write_start_headers(exposure_base, chip_files, starts, suffix):
    """Write ``<base>_exp<suffix>`` for SCAMP's first iteration.

    One ``END``-terminated section per chip: the header in `starts`
    ({chip file: Header}), else the section of a user's ``<base>_exp.ahead``
    if there is one, else empty (SCAMP keeps the catalog's own WCS).
    """
    ahead = exposure_base + '_exp.ahead'
    given = read_head_sections(ahead) if os.path.exists(ahead) else []
    with open(exposure_base + '_exp' + suffix, 'w') as out:
        for i, chip in enumerate(chip_files):
            hdr = starts.get(chip, given[i] if i < len(given) else None)
            if hdr is not None and len(hdr):
                out.write(hdr.tostring(sep='\n', endcard=False,
                                       padding=False) + '\n')
            out.write('END     \n')


def _reject_detections(merged_catalog, extensions):
    """Set FLAGS bit 0x80 (in SCAMP's ``FLAGS_MASK``) for every detection of
    the given 1-based chip extensions of a `merge_ldac` catalog, in place.

    SCAMP then ignores these chips; the exposure keeps its four extensions,
    so it still shares the instrument (distortion) of the others.
    """
    with fits.open(merged_catalog, memmap=False) as hdul:
        targets = []
        for ext in extensions:
            hdu = hdul[2 * ext]
            dtype, offset = hdu.columns.dtype.fields['FLAGS'][:2]
            targets.append((hdul.fileinfo(2 * ext)['datLoc'] + offset,
                            hdu.header['NAXIS1'], hdu.header['NAXIS2'],
                            dtype.itemsize))
    # Raw bytes, for the reason given in merge_ldac
    with open(merged_catalog, 'r+b') as fh:
        for start, width, nrows, size in targets:
            for row in range(nrows):
                # FITS integers are big-endian: the last byte is the lowest
                pos = start + row * width + size - 1
                fh.seek(pos)
                value = fh.read(1)[0]
                fh.seek(pos)
                fh.write(bytes([value | 0x80]))


# Fewest matched stars that show a chip to be in the right place: chance
# matches (within 0.5") are at most a few per chip
MIN_OWN_MATCHES = 10


def _misplaced(chip_qa, min_own_matches=MIN_OWN_MATCHES):
    """True for chips of a `chip_astrometry_qa` table that fail and are not
    shown to be in the right place.

    ``few_matches`` alone also flags a correct chip with few stars (e.g.
    half covered by a galaxy); with at least `min_own_matches` stars at a
    good rms its solution is right.
    """
    return np.array([bool(r['chip_bad'])
                     and not (r['chip_reason'] == 'few_matches'
                              and r['n_match'] >= min_own_matches)
                     for r in chip_qa], dtype=bool)


def _better_solution(old, new, rejected=None, min_gain=0.1):
    """Is the solution with chip QA `new` better than the one with `old`?

    Yes if fewer chips fail. For a solution made without the detections of
    the `rejected` chips (boolean array), which are lost to it, no chip may
    fail that passed before, and it is also better if the rms against the
    reference stars of the chips that pass in both falls by more than the
    fraction `min_gain`, with no fewer than 95% of the matches. (Without a
    correct chip 4 the rms of J1500+4836 r fell by 5%, from the greater
    freedom of the fit alone.)
    """
    was, now = np.array(old['chip_bad']), np.array(new['chip_bad'])
    if rejected is None:
        return bool(now.sum() < was.sum())
    if np.any(now & ~was):
        return False
    if now.sum() < was.sum():
        return True
    keep = ~was & ~now & ~np.asarray(rejected)
    if not np.any(keep):
        return False

    def pooled(qa):
        n = np.array(qa['n_match'], dtype=float)[keep]
        return n.sum(), np.sqrt(
            np.sum(n * np.array(qa['match_rms'])[keep]**2) / n.sum())
    (n_old, rms_old), (n_new, rms_new) = pooled(old), pooled(new)
    return bool(n_new >= 0.95 * n_old and rms_new < (1 - min_gain) * rms_old)


def merge_chip_qa(qa, chip_qa, min_own_matches=MIN_OWN_MATCHES):
    """Add the `chip_astrometry_qa` columns to the SCAMP QA table and
    combine the flags of both into ``bad``/``reason``.

    SCAMP's ``ref_rms`` and ``low_contrast`` are one number per exposure, and
    the distortion is shared by all exposures, so one misplaced chip can
    raise them for every chip. Where some chip of the solution is misplaced
    (`_misplaced`), which explains a poor exposure-level number, these
    two flags are dropped for the chips that are shown to be good: own check
    passed, at least `min_own_matches` stars matched, and ``match_rms``
    within the table's ``max_ref_rms``. The dropped flags are kept in the
    column ``waived``. If no chip is misplaced, a poor
    exposure-level number is unexplained and flags the exposure as before.
    """
    key = {(r['exposure'], int(r['chip'])): r for r in chip_qa}
    for col in ('n_match', 'match_rms', 'match_dra', 'match_ddec'):
        qa[col] = [key[(e, int(c))][col] if (e, int(c)) in key else
                   (0 if col == 'n_match' else np.nan)
                   for e, c in zip(qa['exposure'], qa['chip'])]
        if col != 'n_match':
            qa[col].unit = 'arcsec'
    reasons = [str(r) for r in qa['reason'].filled('')] \
        if hasattr(qa['reason'], 'filled') else [str(r) for r in qa['reason']]
    explained = np.any(_misplaced(chip_qa, min_own_matches))
    max_rms = qa.meta.get('max_ref_rms', np.inf)
    waived = [''] * len(qa)
    for i, (e, c) in enumerate(zip(qa['exposure'], qa['chip'])):
        r = key.get((e, int(c)))
        if r is None:
            continue
        flags = [x for x in reasons[i].split(',') if x]
        if r['chip_bad']:
            flags.append(r['chip_reason'])
        elif explained and r['n_match'] >= min_own_matches \
                and r['match_rms'] <= max_rms:
            drop = [x for x in flags if x in ('ref_rms', 'low_contrast')]
            waived[i] = ','.join(drop)
            flags = [x for x in flags if x not in drop]
        reasons[i] = ','.join(flags)
    qa['bad'] = [bool(r) for r in reasons]
    qa['reason'] = reasons
    qa['waived'] = waived
    qa.meta.update({'chip_' + k: v for k, v in chip_qa.meta.items()})
    return qa


# Plausible observation epochs for LBC data (MJD): from 2005.0 (before LBC
# science operations began) to one day from now. Anything else means the
# epoch keyword is missing or wrong, and propagating Gaia proper motions to
# it would move stars far from their observed positions.
LBC_MIN_MJD = 53371.0


def field_epochs(chip_files):
    """``{chip file: MJD-OBS or None}`` from the chip image headers.

    Looks in the image extension (1) first, then the primary header.
    """
    epochs = {}
    for fl in chip_files:
        mjd = None
        with fits.open(fl) as hdul:
            for hdu in hdul[1:2] + hdul[0:1]:
                if 'MJD-OBS' in hdu.header:
                    try:
                        mjd = float(hdu.header['MJD-OBS'])
                    except (TypeError, ValueError):
                        mjd = None
                    break
        epochs[fl] = mjd
    return epochs


def check_field_epochs(chip_files, max_mjd=None):
    """Return the chip files whose ``MJD-OBS`` is missing or implausible.

    Plausible means ``LBC_MIN_MJD <= MJD-OBS <= max_mjd`` (default: now + 1
    day).
    """
    if max_mjd is None:
        max_mjd = Time.now().mjd + 1.0
    return [fl for fl, mjd in field_epochs(chip_files).items()
            if mjd is None or not np.isfinite(mjd)
            or not (LBC_MIN_MJD <= mjd <= max_mjd)]


def go_scamp_joint(chip_files,
                   astrometric_catalog='GAIA-DR3',
                   num_iterations=4,
                   configfile=None,
                   astref_epoch='FIELDS_AVERAGE',
                   local_refcat=True,
                   refcat_file=None,
                   qa_file='astrometry_qa.ecsv',
                   max_ref_rms=0.2,
                   min_xy_contrast=2.0,
                   verbose=True,
                   refcat_cache_dir=None,
                   sextractor_version=None,
                   recover_chips=True):
    """Solve the astrometry of all exposures in a filter directory jointly.

    Merges the four chip catalogs (``<base>_<chip>.cat``) of each exposure
    into ``<base>_exp.cat``, runs SCAMP once over all exposure catalogs
    (``STABILITY_TYPE INSTRUMENT``, ``ASTRINSTRU_KEY FILTER``: one
    distortion/focal-plane solution per filter directory), then splits the
    resulting ``.head`` into ``<base>_<chip>.head`` for SWarp and writes a QA
    table.

    Each chip is checked against the reference stars
    (`chip_astrometry_qa`). SCAMP sometimes mismatches a chip in one
    exposure; through the shared distortion this can move the chip in all
    exposures, farther in each iteration. With `recover_chips`, chips that
    fail the check are placed by an independent search
    (`align_chip_to_reference`) and the field is solved again from there. If
    chips still fail, it is solved without the detections of those that
    could not be placed, then also without the one placed with the fewest
    stars, and last without all that are still misplaced, so that they do
    not pull on the others; they stay flagged. A chip that has few
    stars but matches them well is never left out of the solution. A new
    solution is kept only if it is better (`_better_solution`). Solutions in
    which every chip passes are not touched.

    Parameters
    ----------
    chip_files : list of str
        Chip images ``<base>_<chip>.fits`` (their ``.cat`` must exist) from
        one filter directory.
    astrometric_catalog : str, optional
        SCAMP ``ASTREF_CATALOG``. Default: ``'GAIA-DR3'``
    num_iterations : int, optional
        Iterations with tightening tolerances (minimum 2). Default: 4
    configfile : str or None, optional
        SCAMP configuration; None uses ``scamp.lbc.conf``.
    local_refcat : bool, optional
        For ``astrometric_catalog='GAIA-DR3'``, query Gaia DR3 from the ESA
        archive (`LBCgo.refcat`; cached as ``refcat_gaiadr3.fits`` in the
        filter directory) and give SCAMP the result as a local file
        (``ASTREF_CATALOG FILE``). SCAMP's own VizieR client no longer works
        (VizieR's ``/viz-bin/`` interface returns 404). False passes
        `astrometric_catalog` straight to SCAMP. Default: True
    refcat_file : str or None, optional
        Ready-made FITS-LDAC reference catalog (`LBCgo.refcat` format) to use
        instead; implies ``ASTREF_CATALOG FILE``. Default: None
    refcat_cache_dir : str or None, optional
        Directory for the cached Gaia query (``refcat_gaiadr3.fits``);
        None caches it in the catalog directory. `go_register` passes the
        target directory, so the bands of a target share one query.
        Default: None
    sextractor_version : str or None, optional
        Version of the SExtractor that made the chip catalogs, recorded in
        the QA metadata (and the mosaic's ``SEXVERS``). `go_register`
        passes it when it ran SExtractor itself; None leaves it unrecorded
        (reused catalogs may come from another installation). Default: None
    recover_chips : bool, optional
        Solve again when chips fail their own check, as described above.
        Needs a local reference catalog (`local_refcat` or `refcat_file`).
        Default: True
    astref_epoch : {'FIELDS_AVERAGE', 'ORIGINAL', 'MANUAL'}, optional
        SCAMP ``ASTREFEPOCH_TYPE``: epoch to which reference-catalog proper
        motions are propagated. Default: ``'FIELDS_AVERAGE'``
    qa_file : str or None, optional
        QA table (ECSV) written into the filter directory; None to skip.
    max_ref_rms : float, optional
        Flag chips whose reference-catalog astrometric rms (arcsec, either
        axis) exceeds this. SCAMP gives one value per exposure; see
        `merge_chip_qa` for chips that are good in spite of it.
        Default: 0.2 (not yet tuned on real data)
    min_xy_contrast : float, optional
        Flag exposures whose SCAMP ``XY_Contrast`` falls below this.
        Default: 2.0 (not yet tuned on real data)
    verbose : bool, optional

    Returns
    -------
    astropy.table.Table
        The QA table (one row per exposure chip). ``recovery`` is
        ``realigned`` for chips that passed after a new start, and
        ``left_out`` for chips left out of the final solution.

    Raises
    ------
    RuntimeError
        If SCAMP is not found, cannot be started, or exits with a non-zero
        status.
    """
    scamp_exe = find_astromatic_tool('scamp')
    if scamp_exe is None:
        raise RuntimeError("SCAMP is not available. Please install it.")
    if num_iterations < 2:
        print('WARNING: Use at least 2 SCAMP iterations. Setting num_iterations = 2...')
        num_iterations = 2

    if configfile is None:
        configfile = os.path.join(LBCgo.__path__[0], 'conf', 'scamp.lbc.conf')
    groups = group_chips_by_exposure(chip_files)
    workdir = os.path.dirname(os.path.abspath(next(iter(groups.values()))[0]))

    # Proper motions are propagated to the field epochs; with a missing or
    # bogus epoch (SCAMP then uses 0.0) that would wreck the matching, so
    # fall back to the catalog's own epoch (no propagation) and say so.
    bad_epochs = check_field_epochs(chip_files)
    if bad_epochs and astref_epoch != 'ORIGINAL':
        warnings.warn(
            '{0} chip(s) have a missing or implausible MJD-OBS (e.g. {1}); '
            'not propagating reference proper motions '
            '(ASTREFEPOCH_TYPE ORIGINAL instead of {2}).'.format(
                len(bad_epochs), os.path.basename(bad_epochs[0]),
                astref_epoch), LBCgoWarning)
        astref_epoch = 'ORIGINAL'

    # One merged catalog per exposure
    exp_cats = {}
    for base, chips in groups.items():
        chip_cats = [c.replace('.fits', '.cat') for c in chips]
        missing = [c for c in chip_cats if not os.path.exists(c)]
        if missing:
            raise FileNotFoundError("Missing SExtractor catalogs: "
                                    "{0}".format(missing))
        exp_cats[base] = merge_ldac(chip_cats, base + '_exp.cat')
    if len({len(c) for c in groups.values()}) > 1:
        print("WARNING: exposures have different numbers of chips; SCAMP's "
              "the shared (INSTRUMENT) distortion assumes a common layout.")

    # SCAMP's option parser splits on spaces: run in the catalog directory
    # with relative names, and use a space-free copy of the config if needed.
    stage = None
    if ' ' in configfile:
        stage = tempfile.TemporaryDirectory(prefix='lbcgo_scamp_')
        staged = os.path.join(stage.name, os.path.basename(configfile))
        shutil.copy(configfile, staged)
        configfile = staged
    # Reference catalog: a local file (ESA Gaia archive query, or given)
    # unless the caller asks SCAMP to query a server itself.
    astref_args = ['-ASTREF_CATALOG', astrometric_catalog]
    if refcat_file is None and local_refcat and \
            astrometric_catalog.upper() == 'GAIA-DR3':
        from .refcat import build_scamp_refcat
        refcat_file = build_scamp_refcat(chip_files, workdir,
                                         cache_dir=refcat_cache_dir,
                                         verbose=verbose)
    if refcat_file is not None:
        # SCAMP's option parser splits on spaces: use a name relative to the
        # catalog directory, copying the file there if it lives elsewhere.
        if os.path.dirname(os.path.abspath(refcat_file)) != workdir:
            shutil.copy(refcat_file, workdir)
        astref_args = ['-ASTREF_CATALOG', 'FILE',
                       '-ASTREFCAT_NAME', os.path.basename(refcat_file)]

    xmlname = 'scamp.xml'
    xmlpath = os.path.join(workdir, xmlname)
    rel_cats = [os.path.relpath(os.path.abspath(c), workdir)
                for c in exp_cats.values()]
    all_chips = [c for chips in groups.values() for c in chips]

    def solve(start_suffix=None):
        """All SCAMP iterations, then the per-chip .head files for SWarp."""
        for scmpiter in range(num_iterations):
            it = scamp_iteration_settings(scmpiter)
            if scmpiter == 0 and start_suffix is not None:
                it['aheader_suffix'] = start_suffix
            cmd = ([scamp_exe] + rel_cats +
                   ['-c', configfile,
                    '-MOSAIC_TYPE', it['mosaic_type'],
                    '-PIXSCALE_MAXERR', it['pixscale_maxerr'],
                    '-POSANGLE_MAXERR', it['posangle_maxerr'],
                    '-POSITION_MAXERR', it['position_maxerr'],
                    '-CROSSID_RADIUS', it['crossid_radius'],
                    '-AHEADER_SUFFIX', it['aheader_suffix'],
                    ] + astref_args + [
                    '-ASTREFEPOCH_TYPE', astref_epoch,
                    '-STABILITY_TYPE', 'INSTRUMENT',
                    '-ASTRINSTRU_KEY', 'FILTER',
                    '-MERGEDOUTCAT_TYPE', 'NONE',
                    '-XML_NAME', xmlname])
            if verbose:
                print('########### SCAMP joint iteration {0} for {1} '
                      'exposures ###########'.format(scmpiter + 1, len(rel_cats)))
                print(shlex.join(cmd))
            proc = _launch(cmd, 'SCAMP', verbose=verbose, cwd=workdir)
            if proc.wait() != 0:
                raise RuntimeError("SCAMP exited with status {0} (iteration "
                                   "{1})".format(proc.returncode, scmpiter + 1))
        split_heads()

    def split_heads():
        for base, chips in groups.items():
            split_head(base + '_exp.head',
                       [c.replace('.fits', '.head') for c in chips])

    def check_chips():
        """Per-chip check against the reference stars (SCAMP's statistics
        are per exposure); None if it is not possible."""
        if refcat_file is None:
            return None
        try:
            return chip_astrometry_qa(all_chips, refcat_path)
        except Exception as err:   # QA must not abort a registration
            warnings.warn('Per-chip astrometric QA skipped: {0}: {1}'.format(
                type(err).__name__, err), LBCgoWarning)
            return None

    def failing(chip_qa):
        return [c for c, bad in zip(all_chips, chip_qa['chip_bad']) if bad]

    def solve_again(starts, rejected=()):
        """Solve with new starting WCSs and without the detections of the
        `rejected` chips. Returns the new chip QA if the solution is better
        than the current one (`chip_qa`); otherwise puts the current one
        back and returns None."""
        outputs = [xmlpath] + [b + '_exp.head' for b in groups]
        previous = {}
        for name in outputs:
            with open(name) as fh:
                previous[name] = fh.read()
        suffix = '.start'
        new_qa = None
        try:
            for base, chips in groups.items():
                _write_start_headers(base, chips, starts, suffix)
                drop = [i for i, c in enumerate(chips, start=1)
                        if c in rejected]
                if drop:
                    _reject_detections(exp_cats[base], drop)
            solve(start_suffix=suffix)
            new_qa = check_chips()
        except Exception as err:   # the first solution still stands
            warnings.warn('New astrometric solution failed: {0}'.format(err),
                          LBCgoWarning)
        finally:
            for base, chips in groups.items():
                if os.path.exists(base + '_exp' + suffix):
                    os.remove(base + '_exp' + suffix)
                if any(c in rejected for c in chips):
                    merge_ldac([c.replace('.fits', '.cat') for c in chips],
                               exp_cats[base])
        if new_qa is not None and _better_solution(
                chip_qa, new_qa,
                [c in rejected for c in all_chips] if rejected else None):
            return new_qa
        for name, text in previous.items():
            with open(name, 'w') as fh:
                fh.write(text)
        split_heads()
        return None

    if refcat_file is not None:
        refcat_path = os.path.join(workdir, os.path.basename(refcat_file))
    recovery = {}
    try:
        solve()
        chip_qa = check_chips()
        failed = failing(chip_qa) if chip_qa is not None else []
        if failed and recover_chips:
            print('WARNING: astrometry of {0} chip(s) does not match the '
                  'reference stars: {1}. Solving again.'.format(
                      len(failed), ', '.join(map(os.path.basename, failed))))
            starts, n_fit = {}, {}
            for c in failed:
                try:
                    hdr, info = align_chip_to_reference(c, refcat_path)
                except Exception as err:   # must not abort a registration
                    warnings.warn('Position search failed for {0}: {1}: '
                                  '{2}'.format(os.path.basename(c),
                                               type(err).__name__, err),
                                  LBCgoWarning)
                    continue
                if verbose:
                    print('{0}: {1} ({2[n_peak]} pairs at the peak, '
                          'background {2[background]:.1f}; {2[n_fit]} stars '
                          'fitted)'.format(os.path.basename(c),
                                           'not found' if hdr is None
                                           else 'position found', info))
                if hdr is not None:
                    starts[c], n_fit[c] = hdr, info['n_fit']
            first_failed, left_out, tried = failed, [], set()

            def misplaced():
                return [c for c, m in zip(all_chips, _misplaced(chip_qa))
                        if m]
            # Chips that SCAMP cannot place must not pull on the others: try
            # with all chips, without those not found, also without the one
            # found with the fewest stars (SCAMP may lose it again), and
            # without all that are still misplaced
            for n_found in (None, 0, 1, len(all_chips)):
                wrong = misplaced()
                found = sorted((c for c in wrong if c in starts),
                               key=n_fit.get)
                rejected = [] if n_found is None else \
                    [c for c in wrong
                     if c not in starts or c in found[:n_found]]
                if not failed or tuple(rejected) in tried \
                        or len(rejected) == len(all_chips) \
                        or not (starts or rejected):
                    continue
                tried.add(tuple(rejected))
                new_qa = solve_again({c: h for c, h in starts.items()
                                      if c not in rejected}, rejected)
                if new_qa is not None:
                    chip_qa, left_out = new_qa, rejected
                    failed = failing(chip_qa)
            recovery.update({c: 'realigned' for c in first_failed
                             if c in starts and c not in failed
                             and c not in left_out})
            recovery.update({c: 'left_out' for c in left_out})
            if recovery:
                print('Astrometry solved again: ' + ', '.join(
                    '{0} {1}'.format(os.path.basename(c), how)
                    for c, how in recovery.items()))
    finally:
        if stage is not None:
            stage.cleanup()

    qa = scamp_qa_table(xmlpath, groups,
                        max_ref_rms=max_ref_rms,
                        min_xy_contrast=min_xy_contrast,
                        astref_catalog=astrometric_catalog,
                        astref_epoch=astref_epoch)
    # SExtractor's version is known only when the caller made the catalogs
    # (go_register with do_sextractor); reused catalogs may come from
    # another installation. SCAMP's version is parsed from its .head.
    if sextractor_version is not None:
        qa.meta['sextractor_version'] = sextractor_version
    if refcat_file is not None:
        try:
            rhdr = fits.getheader(os.path.join(workdir,
                                               os.path.basename(refcat_file)))
            qa.meta.update(refcat_file=os.path.basename(refcat_file),
                           refcat_epoch=rhdr.get('REFEPOCH'),
                           refcat_service=rhdr.get('REFSERV'))
        except OSError:
            qa.meta.update(refcat_file=os.path.basename(refcat_file))
    if chip_qa is not None:
        # Same order: the table runs over the exposures, then their chips
        qa['recovery'] = [recovery.get(c, '') for c in all_chips]
        qa = merge_chip_qa(qa, chip_qa)
    nbad = int(np.sum(qa['bad']))
    if nbad:
        print("WARNING: {0} chip astrometric solution(s) flagged; see {1}. "
              "go_swarp leaves them out unless keep_bad_chips=True."
              .format(nbad, qa_file))
    if qa_file is not None:
        qa.write(os.path.join(workdir, qa_file), overwrite=True)
    return qa


SWARP_COMBINE_TYPES = ('CLIPPED', 'MEDIAN', 'WEIGHTED', 'AVERAGE')


def astrometry_flags(inputfiles, qa_file='astrometry_qa.ecsv'):
    """Inputs whose astrometric solution is flagged bad: {file: reason}.

    Reads `qa_file` (``astrometry_qa.ecsv`` as written by `go_scamp_joint`;
    a relative name is looked up in each input's directory) and matches its
    rows to the chip files (``<exposure>_<chip>.fits``) by exposure and
    chip. `qa_file` None: nothing is flagged. Inputs without a QA file or
    row (or a QA table without ``exposure``/``chip``/``bad``) are not
    flagged. Keys are the paths as given.
    """
    flags, tables = {}, {}
    if qa_file is None:
        return flags
    for fl in inputfiles:
        d = os.path.dirname(os.path.abspath(fl))
        if d not in tables:
            qa_path = os.path.join(d, qa_file)
            bad = {}
            qa = Table.read(qa_path) if os.path.exists(qa_path) else None
            if qa is not None and {'exposure', 'chip', 'bad'} <= \
                    set(qa.colnames):
                for r in qa:
                    if r['bad']:
                        reason = r['reason'] if 'reason' in qa.colnames else ''
                        reason = ('' if np.ma.is_masked(reason)
                                  else str(reason))
                        bad[(str(r['exposure']), int(r['chip']))] = \
                            reason or 'flagged'
            tables[d] = bad
        m = CHIP_FILE_RE.match(os.path.basename(fl))
        if m and (m.group('base'), int(m.group('chip'))) in tables[d]:
            flags[fl] = tables[d][(m.group('base'), int(m.group('chip')))]
    return flags


def mosaic_name(inputfiles):
    """Default mosaic name, ``<object>.<camera>.<filter>.mos.fits``.

    ``<object>`` is ``OBJECT`` without spaces; ``<camera>`` is ``lbcb`` or
    ``lbcr`` (`detector.lbc_channel` on each input: ``INSTRUME``/``DETECTOR``,
    else the file-name prefix; ``lbcb+lbcr`` if the inputs mix cameras,
    left out if unknown); ``<filter>`` is ``FILTER`` shortened (``g-SLOAN``
    -> ``g``, ``V-BESSEL`` -> ``V``, ``SDT_Uspec`` -> ``Uspec``).
    """
    from .detector import lbc_channel
    imhead = fits.getheader(inputfiles[0])
    filter_text = str(imhead['FILTER']).replace('-SLOAN', '').replace(
        '-BESSEL', '').replace('SDT_Uspec', 'Uspec')
    cameras = sorted({c.lower() for c in
                      (lbc_channel(fits.getheader(fl), fl) for fl in inputfiles)
                      if c is not None})
    parts = [str(imhead['OBJECT']).replace(' ', '')]
    if cameras:
        parts.append('+'.join(cameras))
    parts += [filter_text, 'mos', 'fits']
    return '.'.join(parts)


def go_swarp(inputfiles,
             output_filename = None,
             configfile = None,
             combine_type = 'CLIPPED',
             clip_sigma = 4.0,
             clip_ampfrac = 0.3,
             use_weight = True,
             use_fscale = True,
             subtract_back = True,
             back_size = 512,
             verbose = True,
             output_directory = None,
             keep_bad_chips = False,
             qa_file = 'astrometry_qa.ecsv'):
    """Resample and co-add chip images using SWarp.

    Reads SCAMP-produced ``.head`` WCS solutions, reprojects all input chip
    images onto a common astrometric grid, and co-adds them into a single
    mosaic. The output filename is derived from the ``OBJECT`` and ``FILTER``
    headers and the camera of the inputs if not specified (`mosaic_name`).

    All input files must share the same filter; a ``ValueError`` is raised
    otherwise.

    Chips whose astrometric solution is flagged bad in `qa_file`
    (``astrometry_qa.ecsv`` next to the inputs; `go_scamp_joint`) are left
    out, with one
    `LBCgoWarning` naming them and the reasons; the mosaic header
    (``ASTRNEXC`` and ``HISTORY``) and ``.mos.inputs.ecsv`` (meta
    ``excluded``) record them. If every input is flagged, no mosaic is made.

    Parameters
    ----------
    inputfiles : list of str
        Paths to chip FITS images to co-add. All must have the same filter.
    output_filename : str or None, optional
        Output mosaic filename. If None, `mosaic_name`:
        ``<object>.<camera>.<filter>.mos.fits`` (e.g.
        ``J1619+3342.lbcr.i.mos.fits``) in `output_directory`. A relative
        name is relative to the current directory. Default: None
    output_directory : str or None, optional
        Directory for the default name. None: the directory of the input
        chips (`go_register` passes the target directory,
        ``<image_directory>/<object>/``). Default: None
    configfile : str or None, optional
        Path to a SWarp configuration file. If None, uses the LBCgo default
        ``swarp.lbc.conf``. Default: None
    combine_type : {'CLIPPED', 'MEDIAN', 'WEIGHTED', 'AVERAGE'}, optional
        SWarp ``COMBINE_TYPE``. ``CLIPPED`` is the sigma-clipped weighted
        mean of Gruen et al. (2014); ``MEDIAN`` is the robust alternative.
        Default: 'CLIPPED'
    clip_sigma, clip_ampfrac : float, optional
        ``CLIP_SIGMA`` and ``CLIP_AMPFRAC`` (used by ``CLIPPED``).
        Default: 4.0, 0.3
    use_weight : bool, optional
        Use the per-chip ``<base>.weight.fits`` maps written by the mask step
        (``WEIGHT_TYPE MAP_WEIGHT``). Applied only if *every* input has a
        weight map; otherwise SWarp runs unweighted with a warning.
        Default: True
    use_fscale : bool, optional
        Scale each input by the ``FLXSCALE`` that SCAMP writes to the ``.head``
        file (``FSCALE_KEYWORD FLXSCALE``). Applied only if at least one
        ``.head`` carries it; inputs without it use ``FSCALE_DEFAULT``.
        Default: True
    subtract_back : bool, optional
        Let SWarp subtract a sky background from each input. SWarp's
        background mesh removes extended light (e.g. a large galaxy) on scales
        up to ``back_size``; set False when the sky has already been
        subtracted or for extended targets. Default: True
    back_size : int, optional
        SWarp ``BACK_SIZE`` (pixels) when ``subtract_back`` is True. The
        default, 512 (115"), tiles the 2048 x 4608 LBC chips exactly. On
        J1619+3342 i-band (testbed item 16) it kept >= 95% of the flux of
        injected exponential disks with scale length <= 5" (within 3 h) and
        left 2/3 of the large-scale sky residual of 1024. Use 1024 (or a
        masked sky model and ``subtract_back=False``) for very extended
        targets: 1024 kept 63% of an h = 40" disk within 1 h, 512 only 21%.
        Default: 512
    verbose : bool, optional
        Print the SWarp command and progress. Default: True
    keep_bad_chips : bool, optional
        Combine chips with flagged astrometry anyway. Default: False
    qa_file : str or None, optional
        Astrometric QA table (`go_scamp_joint`'s ``qa_file``): a name in
        the inputs' directory, or a path. It decides the exclusions and
        gives the header's astrometry summary. None: no QA is used.
        Default: 'astrometry_qa.ecsv'

    Raises
    ------
    RuntimeError
        If SWarp is not found, cannot be started, or exits with an error.
    ValueError
        If the input files span more than one filter, or ``combine_type``
        is not supported.

    Returns
    -------
    str or None
        Path of the mosaic; None if all chips were left out. Writes the
        mosaic and ``<name>.weight.fits`` (by default
        ``<object>.<camera>.<filter>.mos.fits`` next to the input chips, or
        in `output_directory`), plus two provenance sidecars:
        ``.mos.swarp.xml`` (SWarp's XML report) and ``.mos.inputs.ecsv``
        (one row per input chip). The mosaic header is fixed up by
        `_finalize_mosaic`: units (``BUNIT``; ``ADU/s`` when SCAMP's
        ``FLXSCALE`` is ~1/EXPTIME), ``EXPTIME``/``TEXPTIME``/``NCOMBINE``,
        an effective ``GAIN`` and conservative ``SATURATE`` for those units,
        observation dates, airmass, and LBCgo/SWarp/astrometry provenance.
        The ``.photcal.ecsv``/``.pdf`` of a mosaic that is replaced are
        removed, as its zero point goes with it.
    """

    combine_type = str(combine_type).upper()
    if combine_type not in SWARP_COMBINE_TYPES:
        raise ValueError("combine_type must be one of {0}, got {1!r}".format(
            ', '.join(SWARP_COMBINE_TYPES), combine_type))

    # Check if SWarp is available
    swarp_exe = find_astromatic_tool('swarp')
    if swarp_exe is None:
        raise RuntimeError("SWarp is not available. Please install it.")

    # Make sure we have a configuration file:
    if configfile == None:
        # Use default config file from LBCgo package directories
        configfile = os.path.join(LBCgo.__path__[0], 'conf', 'swarp.lbc.conf')
        if verbose:
            print("Using default SWARP configuration file: {0}".format(configfile))


    # A fixed input order: SWarp's output in saturated pixels (bleed trails,
    # saturated cores) depends on it, so the same inputs should always give
    # the same mosaic, whatever order the caller listed them in.
    inputfiles = sorted(inputfiles)

    # Gather some information about the input files
    keywds = ['object', 'filter', 'exptime', 'imagetyp', 'propid', 'lbcobnam',
                  'airmass', 'HA', 'objra', 'objdec']
    ic_swarp = HeaderCollection('./', keywords=keywds,
                                filenames=inputfiles)

    # Check all are the same filter (all inputs, before any are left out):
    fltrs = ic_swarp.values('filter',unique=True)
    if np.size(fltrs) != 1:
        filters_str = ', '.join(str(f) for f in fltrs)
        raise ValueError(f"All input files must have the same filter for SWARP combination. "
                        f"Found {np.size(fltrs)} different filters: {filters_str}")

    # Default name from all inputs, so leaving chips out does not rename it
    if output_filename is None:
        # <object>.<camera>.<filter>.mos.fits, next to the inputs unless an
        # output directory is given (never the current directory)
        if output_directory is None:
            output_directory = os.path.dirname(os.path.abspath(inputfiles[0]))
        output_filename = os.path.join(output_directory,
                                       mosaic_name(inputfiles))

    # Leave out chips whose astrometric solution failed the QA (A9)
    excluded = {} if keep_bad_chips else astrometry_flags(inputfiles,
                                                          qa_file)
    if excluded:
        listed = ', '.join('{0} ({1})'.format(os.path.basename(f), r)
                           for f, r in sorted(excluded.items()))
        inputfiles = [f for f in inputfiles if f not in excluded]
        if not inputfiles:
            warnings.warn(
                'No mosaic {0}: all {1} input chips have flagged astrometry '
                '({4}): {2}. keep_bad_chips=True combines '
                'them anyway.{3}'.format(
                    os.path.basename(output_filename), len(excluded), listed,
                    ' The mosaic of an earlier run is left in place.'
                    if os.path.exists(output_filename) else '',
                    os.path.basename(qa_file)),
                LBCgoWarning)
            return None
        warnings.warn(
            '{0} chip(s) with flagged astrometry left out of {1}: {2}. See '
            '{3}; keep_bad_chips=True keeps them.'.format(
                len(excluded), os.path.basename(output_filename), listed,
                os.path.basename(qa_file)),
            LBCgoWarning)
        ic_swarp = HeaderCollection('./', keywords=keywds,
                                    filenames=inputfiles)

    # Calculate mean airmass (weighted by exposure time)
    exp_airmass = np.array(ic_swarp.values('airmass'))
    exp_time = np.array(ic_swarp.values('exptime'))
    airmass = np.average(exp_airmass,weights=exp_time)

    # Rename the weight image
    # <name>.fits -> <name>.weight.fits for any name (the old
    # replace('.mos.fits', ...) returned the image name itself, so SWarp
    # wrote the weight map over the image, when the name lacked '.mos.fits')
    weight_filename = os.path.splitext(output_filename)[0] + '.weight.fits'

    # Weight maps: SWarp finds them by suffix (<base>.weight.fits) and fails
    # if only some exist, so use them only when all inputs have one.
    weight_files = [lbcmasks.sidecar_name(fl, 'weight') for fl in inputfiles]
    have_weights = use_weight and all(os.path.exists(w) for w in weight_files)
    if use_weight and not have_weights and verbose:
        print("Weight maps missing for some inputs; SWarp runs unweighted.")

    # Flux scaling from SCAMP: FLXSCALE lives in the .head side-car, which
    # SWarp merges into each input header before reading FSCALE_KEYWORD.
    head_files = [os.path.splitext(fl)[0] + '.head' for fl in inputfiles]
    have_fscale = False
    if use_fscale:
        for hf in head_files:
            if os.path.exists(hf):
                with open(hf) as fh:
                    if any(ln.startswith('FLXSCALE') for ln in fh):
                        have_fscale = True
                        break

    # SWarp's option parser splits on whitespace (no quoting), so with a
    # space anywhere in the paths, run in a space-free staging directory with
    # symlinks to inputs, side-cars and config; move the products back.
    cwd = None
    stage = None
    swarp_inputs = list(inputfiles)
    swarp_config = configfile
    swarp_out, swarp_wout = output_filename, weight_filename
    needs_stage = any(' ' in str(p) for p in
                      [configfile, output_filename, *inputfiles])
    if needs_stage:
        stage = tempfile.TemporaryDirectory(prefix='lbcgo_swarp_')
        cwd = stage.name
        swarp_inputs = []
        for i, fl in enumerate(inputfiles):
            link = os.path.join(stage.name, 'in{0:03d}.fits'.format(i))
            os.symlink(os.path.abspath(fl), link)
            for src, suffix in [(head_files[i], '.head'),
                                (weight_files[i], '.weight.fits')]:
                if os.path.exists(src):
                    os.symlink(os.path.abspath(src),
                               os.path.splitext(link)[0] + suffix)
            swarp_inputs.append(link)
        swarp_config = os.path.join(stage.name, 'swarp.conf')
        os.symlink(os.path.abspath(configfile), swarp_config)
        swarp_out = os.path.join(stage.name, 'coadd.fits')
        swarp_wout = os.path.join(stage.name, 'coadd.weight.fits')

    cmd_flags = ['-c', swarp_config,
                 '-IMAGEOUT_NAME', swarp_out,
                 '-WEIGHTOUT_NAME', swarp_wout,
                 '-HEADER_SUFFIX', '.head',
                 '-COMBINE_TYPE', combine_type,
                 '-CLIP_SIGMA', str(clip_sigma),
                 '-CLIP_AMPFRAC', str(clip_ampfrac),
                 '-CELESTIAL_TYPE', 'EQUATORIAL', '-CENTER_TYPE', 'ALL',
                 '-COMBINE_BUFSIZE', '4096',
                 '-COPY_KEYWORDS',
                 'OBJECT,OBJRA,OBJDEC,OBJEPOCH,PROPID,PI_NAME,'
                 'FILTER,SATURATE,RDNOISE,GAIN,EXPTIME,AIRMASS,TIME-OBS']
    if have_weights:
        cmd_flags += ['-WEIGHT_TYPE', 'MAP_WEIGHT',
                      '-WEIGHT_SUFFIX', '.weight.fits']
    else:
        cmd_flags += ['-WEIGHT_TYPE', 'NONE']
    if have_fscale:
        cmd_flags += ['-FSCALE_KEYWORD', 'FLXSCALE', '-FSCALE_DEFAULT', '1.0']
    else:
        cmd_flags += ['-FSCALE_KEYWORD', 'NONE', '-FSCALE_DEFAULT', '1.0']
    if subtract_back:
        cmd_flags += ['-SUBTRACT_BACK', 'Y', '-BACK_SIZE', str(int(back_size))]
    else:
        cmd_flags += ['-SUBTRACT_BACK', 'N']
    xml_final = os.path.splitext(output_filename)[0] + '.swarp.xml'
    swarp_xml = (os.path.join(stage.name, 'swarp.xml') if stage is not None
                 else xml_final)
    cmd_flags += ['-WRITE_XML', 'Y', '-XML_NAME', swarp_xml]

    # Create the final command:
    cmd = [swarp_exe] + swarp_inputs + cmd_flags

    try:
        if verbose:
            print('########### SWARP image combination '
                  '########### \n')
            print(shlex.join(cmd))
        status = _launch(cmd, 'SWarp', verbose=verbose, cwd=cwd).wait()
        if status:
            raise RuntimeError("SWarp exited with status {0}".format(status))

        # Bring the products out of the staging directory
        if stage is not None:
            for produced, final in [(swarp_out, output_filename),
                                    (swarp_wout, weight_filename)]:
                if not os.path.exists(produced):
                    raise RuntimeError("SWarp did not write {0}".format(produced))
                shutil.move(produced, final)
            if os.path.exists(swarp_xml):
                shutil.move(swarp_xml, xml_final)
    finally:
        if stage is not None:
            stage.cleanup()

    # Add airmass to header:
    fits.setval(output_filename,'AIRMASS',value=airmass)

    # Units, effective gain/saturation and provenance (needs the products)
    if os.path.exists(output_filename):
        _finalize_mosaic(output_filename, inputfiles, head_files,
                         weight_files, have_fscale=have_fscale,
                         settings=dict(combine_type=combine_type,
                                       clip_sigma=clip_sigma,
                                       clip_ampfrac=clip_ampfrac,
                                       subtract_back=subtract_back,
                                       back_size=back_size,
                                       use_weight=have_weights),
                         configfile=configfile,
                         xml_file=xml_final if os.path.exists(xml_final)
                         else None,
                         verbose=verbose, excluded=excluded,
                         qa_file=qa_file)

    # The zero point of an earlier mosaic went with its header, so its
    # photometric QA would describe something that no longer exists
    for suffix in ('.photcal.ecsv', '.photcal.pdf'):
        stale = os.path.splitext(output_filename)[0] + suffix
        if os.path.exists(stale):
            os.remove(stale)
    return output_filename


def _lbcgo_commit():
    """Short git commit of the LBCgo checkout, or None (not a git tree)."""
    try:
        out = subprocess.run(['git', '-C', LBCgo.__path__[0], 'rev-parse',
                              '--short', 'HEAD'], capture_output=True,
                             text=True, timeout=10)
        if out.returncode != 0:
            return None
        dirty = subprocess.run(['git', '-C', LBCgo.__path__[0], 'status',
                                '--porcelain', '--untracked-files=no'],
                               capture_output=True, text=True, timeout=10)
        return out.stdout.strip() + ('-dirty' if dirty.stdout.strip() else '')
    except Exception:
        return None


def _config_value(configfile, key, default=None):
    """Value of `key` in an astromatic configuration file."""
    try:
        with open(configfile) as fh:
            for line in fh:
                parts = line.split('#')[0].split()
                if len(parts) >= 2 and parts[0] == key:
                    return parts[1]
    except OSError:
        pass
    return default


def _head_value(head_file, key):
    """Value of `key` in a SCAMP .head file (first occurrence), or None."""
    if not os.path.exists(head_file):
        return None
    with open(head_file) as fh:
        for line in fh:
            if line[:8].strip() == key:
                return fits.Card.fromstring(line.rstrip('\n').ljust(80)).value
    return None


def _finalize_mosaic(output_filename, inputfiles, head_files, weight_files,
                     have_fscale=True, settings=None, configfile=None,
                     xml_file=None, verbose=True, excluded=None,
                     qa_file='astrometry_qa.ecsv'):
    """Make the SWarp mosaic header describe the data, and record inputs.

    SWarp copies ``EXPTIME``/``GAIN``/``SATURATE``/``RDNOISE`` from the
    first input, but with SCAMP's ``FLXSCALE`` (~1/EXPTIME) the co-add is in
    ADU/s. This sets, in the primary header:

    - ``BUNIT``: ``'ADU/s'`` if FLXSCALE x EXPTIME is ~1 for the inputs,
      otherwise ``'ADU'`` (scaled by FLXSCALE when it was applied);
    - ``EXPTIME`` = 1 (ADU/s) or the mean exposure (ADU); ``TEXPTIME`` =
      summed exposure of the distinct exposures; ``NCOMBINE`` = their number;
    - ``GAIN``: effective gain for these units at full coverage, the median
      input gain x TEXPTIME (ADU/s) or x NCOMBINE (ADU, mean combine), so
      SExtractor's Poisson errors are right where all exposures overlap;
    - ``SATURATE``: the lowest input ``SATURATE`` x FLXSCALE (conservative);
    - ``RDNOISE`` removed (not meaningful for a co-add);
    - ``MJD-OBS``/``DATE-OBS`` (first exposure), ``MJD-END`` (last);
    - provenance: LBCgo version and commit, SWarp settings and version,
      SCAMP astrometric QA summary and reference catalog (from
      ``astrometry_qa.ecsv`` next to the inputs, if present).

    - ``ASTRNEXC`` and one ``HISTORY`` line per chip left out for flagged
      astrometry (`excluded`, {file: reason}).

    Writes ``<mosaic>.inputs.ecsv``: one row per input chip; meta
    ``excluded`` lists the chips left out ({file: reason}).
    """
    from astropy.time import Time as _Time
    settings = settings or {}
    rows = []
    for fl, hf, wf in zip(inputfiles, head_files, weight_files):
        with fits.open(fl) as hdul:
            hdr = hdul[1].header.copy() if len(hdul) > 1 else hdul[0].header.copy()
            for k, v in hdul[0].header.items():
                if k not in hdr and k not in ('', 'COMMENT', 'HISTORY'):
                    hdr[k] = v
        gain = None
        if os.path.exists(wf):
            with fits.open(wf) as whdul:
                for h in whdul:
                    if 'GAIN' in h.header:
                        gain = float(h.header['GAIN'])
                        break
        if gain is None:
            gain = float(hdr.get('GAIN', np.nan))
        fscale = _head_value(hf, 'FLXSCALE') if have_fscale else None
        base = os.path.basename(fl)
        m = CHIP_FILE_RE.match(base)
        rows.append(dict(
            file=base,
            exposure=m.group('base') if m else base,
            chip=int(m.group('chip')) if m else -1,
            exptime=float(hdr.get('EXPTIME', np.nan)),
            flxscale=float(fscale) if fscale is not None else 1.0,
            mjd_obs=float(hdr.get('MJD-OBS', hdr.get('MJD_OBS', np.nan))),
            airmass=float(hdr.get('AIRMASS', np.nan)),
            gain=gain,
            saturate=float(hdr.get('SATURATE', np.nan))))
    tab = Table(rows=rows)
    tab.meta['mosaic'] = os.path.basename(output_filename)
    excluded = {os.path.basename(f): r for f, r in (excluded or {}).items()}
    tab.meta['excluded'] = excluded
    tab.write(os.path.splitext(output_filename)[0] + '.inputs.ecsv',
              overwrite=True)

    exps = np.unique(tab['exposure'], return_index=True)[1]
    texp = float(np.nansum(tab['exptime'][exps]))
    if not np.isfinite(texp):
        texp = 0.0
    nexp = len(exps)
    per_second = have_fscale and \
        0.5 < np.nanmedian(tab['flxscale'] * tab['exptime']) < 2.0
    gain = (float(np.nanmedian(tab['gain'])) if np.any(np.isfinite(tab['gain']))
            else np.nan)
    mjd = tab['mjd_obs'][np.isfinite(tab['mjd_obs'])]

    with fits.open(output_filename, mode='update') as hdul:
        h = hdul[0].header
        # Unknown gain: drop the copied (wrong-unit) value rather than keep it
        if 'GAIN' in h:
            del h['GAIN']
        if per_second:
            h['BUNIT'] = ('ADU/s', 'FLXSCALE (SCAMP) ~ 1/EXPTIME applied')
            h['EXPTIME'] = (1.0, '[s] data are per second; see TEXPTIME')
            if np.isfinite(gain):
                h['GAIN'] = (gain * texp, '[e-/(ADU/s)] median gain x TEXPTIME')
        else:
            h['BUNIT'] = ('ADU', 'FLXSCALE applied' if have_fscale
                          else 'no flux scaling')
            h['EXPTIME'] = (float(np.nanmean(tab['exptime'][exps])),
                            '[s] mean exposure of the inputs')
            if np.isfinite(gain):
                h['GAIN'] = (gain * nexp, '[e-/ADU] median gain x NCOMBINE')
        h['TEXPTIME'] = (texp, '[s] summed exposure of the inputs')
        h['NCOMBINE'] = (nexp, 'Number of exposures combined')
        h['NINPUT'] = (len(tab), 'Number of input chip images')
        sat = tab['saturate'] * tab['flxscale']
        if np.any(np.isfinite(sat)):
            h['SATURATE'] = (float(np.nanmin(sat)),
                             'Lowest input SATURATE x FLXSCALE (approx.)')
        if 'RDNOISE' in h:
            del h['RDNOISE']
        if len(mjd):
            h['MJD-OBS'] = (float(mjd.min()), 'Start of first exposure')
            h['DATE-OBS'] = (_Time(mjd.min(), format='mjd').isot,
                             'Start of first exposure')
            h['MJD-END'] = (float(mjd.max()), 'Start of last exposure')
        # Provenance
        h['LBCGOVER'] = (getattr(LBCgo, '__version__', 'unknown'),
                         'LBCgo version')
        commit = _lbcgo_commit()
        if commit:
            h['LBCGOCOM'] = (commit, 'LBCgo git commit')
        h['SWCOMBIN'] = (settings.get('combine_type', ''), 'SWarp COMBINE_TYPE')
        if settings.get('combine_type') == 'CLIPPED':
            h['SWCLIPSG'] = (settings.get('clip_sigma'), 'SWarp CLIP_SIGMA')
            h['SWCLIPAF'] = (settings.get('clip_ampfrac'), 'SWarp CLIP_AMPFRAC')
        h['SWSUBBCK'] = (bool(settings.get('subtract_back')),
                         'SWarp SUBTRACT_BACK')
        if settings.get('subtract_back'):
            h['SWBACKSZ'] = (int(settings.get('back_size')),
                             '[pix] SWarp BACK_SIZE')
            h['SWBACKFS'] = (int(_config_value(configfile, 'BACK_FILTERSIZE',
                                               3)),
                             '[meshes] SWarp BACK_FILTERSIZE')
        h['SWRESAMP'] = (_config_value(configfile, 'RESAMPLING_TYPE', ''),
                         'SWarp RESAMPLING_TYPE')
        h['SWWEIGHT'] = (bool(settings.get('use_weight')),
                         'Weight maps used (MAP_WEIGHT)')
        h['SWFSCALE'] = (bool(have_fscale), 'FLXSCALE from SCAMP applied')
        if xml_file:
            with open(xml_file, errors='replace') as fh:
                m = re.search(r'name="Version"[^>]*value="([^"]+)"', fh.read())
            if m:
                h['SWVERS'] = (m.group(1), 'SWarp version')
        h['ASTRNEXC'] = (len(excluded),
                         'Chips left out for flagged astrometry')
        qa_path = (None if qa_file is None else os.path.join(
            os.path.dirname(os.path.abspath(inputfiles[0])), qa_file))
        if qa_path is not None and os.path.exists(qa_path):
            qa = Table.read(qa_path)
            h['ASTRRMS1'] = (float(np.nanmedian(qa['ref_rms_x'])),
                             '[arcsec] median SCAMP rms vs ref., axis 1')
            h['ASTRRMS2'] = (float(np.nanmedian(qa['ref_rms_y'])),
                             '[arcsec] median SCAMP rms vs ref., axis 2')
            h['ASTRNBAD'] = (int(np.sum(qa['bad'])),
                             'Chip solutions flagged by SCAMP/chip QA')
            if 'match_rms' in qa.colnames and np.any(np.isfinite(qa['match_rms'])):
                h['ASTCHRMS'] = (float(np.nanmax(qa['match_rms'])),
                                 '[arcsec] worst per-chip rms vs ref. stars')
                h['ASTCHMIN'] = (int(np.min(qa['n_match'])),
                                 'Fewest ref. stars matched on a chip')
            for key, meta, comment in [
                    ('ASTREFCT', 'astref_catalog', 'Astrometric reference'),
                    ('ASTREFEP', 'refcat_epoch', '[yr] epoch of ref. positions'),
                    ('ASTREFSV', 'refcat_service', 'Gaia service queried'),
                    ('SCAMPVER', 'scamp_version', 'SCAMP version'),
                    ('SEXVERS', 'sextractor_version',
                     'SExtractor version (catalogs)')]:
                if qa.meta.get(meta) is not None:
                    h[key] = (qa.meta[meta], comment)
        for f, r in sorted(excluded.items()):
            h.add_history('LBCgo: left out {0}: astrometry {1}'.format(f, r))
        h.add_history('LBCgo: header units/provenance set by _finalize_mosaic; '
                      'inputs in {0}'.format(os.path.basename(
                          os.path.splitext(output_filename)[0] + '.inputs.ecsv')))
    if verbose:
        print('Mosaic {0}: BUNIT {1}, TEXPTIME {2:.1f} s, NCOMBINE {3}'.format(
            os.path.basename(output_filename),
            'ADU/s' if per_second else 'ADU', texp, nexp))

# def go_imagequality(inputfile,
#                 configfile=None,
#                 paramfile = None,
#                 convfile = 'default.conv',
#                 nnwfile = 'default.nnw',
#                 verbose=True, clean=True):
#     """
#     """
#

def go_register(filter_directories,
                lbc_chips = True,
                do_sextractor=True,
                do_scamp=True,
                do_swarp=True,
                astrometric_catalog='GAIA-DR3',
                scamp_iterations = 4,
                sextractor_args = None,
                scamp_joint = True,
                scamp_args = None,
                swarp_args = None,
                verbose=True,
                keep_bad_chips=False,
                photcal=False,
                photcal_args=None):
    """Perform astrometric registration and image combination for LBC chip-extracted data.
    
    This function coordinates the complete astrometric processing pipeline for LBC data
    that has been processed through flat fielding and chip extraction. It sequentially
    runs source extraction (SExtractor), astrometric calibration (SCAMP), and image
    combination (SWARP) on individual CCD chip images to produce final registered
    and co-added mosaics.
    
    Processing Steps:
    1. Source extraction on individual chip images using SExtractor
    2. Astrometric solution calculation using SCAMP with iterative refinement
    3. Image resampling and combination using SWARP to create final mosaics
    4. Photometric zero points of the mosaics (optional)
    
    Parameters
    ----------
    filter_directories : str or list of str
        Directory path(s) containing chip-extracted FITS files. Each directory should
        contain individual chip images (e.g., 'object_1.fits', 'object_2.fits', etc.)
        from the chip extraction step.
    lbc_chips : bool or list of int, optional
        CCD chips to process. If True, processes all 4 chips [1,2,3,4].
        Can specify subset as list (e.g., [1,3]). Default: True
    do_sextractor : bool, optional
        Run SExtractor for source detection on each chip image. Creates catalogs
        needed for astrometric calibration. Default: True
    do_scamp : bool, optional
        Run SCAMP for astrometric calibration. Calculates WCS solutions using
        reference catalog cross-matching. Default: True
    do_swarp : bool, optional
        Run SWARP for image resampling and combination. Creates final co-added
        mosaics with corrected astrometry. Default: True
    astrometric_catalog : str, optional
        Reference catalog for astrometric calibration. Common options include
        'GAIA-DR3', 'GAIA-DR2', '2MASS', 'USNO-B1', etc. Default: 'GAIA-DR3'
    scamp_iterations : int, optional
        Number of SCAMP iterations for astrometric solution refinement.
        More iterations improve precision but increase processing time.
        Minimum of 2 recommended. Default: 4
    sextractor_args : dict or None, optional
        Extra keyword arguments passed to :func:`go_sextractor` (e.g.
        ``dict(detect_thresh=3, back_size=64, use_weight=False)``).
        Default: None
    scamp_joint : bool, optional
        Solve all exposures of a filter directory with one SCAMP run
        (:func:`go_scamp_joint`; focal-plane and distortion shared across
        exposures, writes ``astrometry_qa.ecsv``). False restores the legacy
        independent per-chip solutions (:func:`go_scamp`). Default: True
    scamp_args : dict or None, optional
        Extra keyword arguments for :func:`go_scamp_joint` (e.g.
        ``dict(max_ref_rms=0.1)``). Default: None
    swarp_args : dict or None, optional
        Extra keyword arguments for :func:`go_swarp` (e.g.
        ``dict(combine_type='MEDIAN', subtract_back=False)``). Default: None
    verbose : bool, optional
        Print detailed processing information and command outputs. Default: True
    keep_bad_chips : bool, optional
        Passed to `go_swarp`: combine chips whose astrometry is flagged in
        ``astrometry_qa.ecsv`` instead of leaving them out (with a
        warning). Default: False
    photcal : bool, optional
        Calibrate the mosaics made here against catalog stars, once all are
        done, and write the zero points to their headers
        (:func:`~LBCgo.photcal.go_photcal`; queries Gaia, Pan-STARRS1 and
        SDSS). Needs ``do_swarp=True``; call ``go_photcal`` for existing
        mosaics. Default: False
    photcal_args : dict or None, optional
        Extra keyword arguments for ``go_photcal`` (e.g.
        ``dict(system='JKC')``). Default: None
        
    Returns
    -------
    list of str
        Paths of the mosaics made. Working files (catalogs, SCAMP ``.head`` files, check plots,
        ``astrometry_qa.ecsv``) stay in each filter directory. The mosaic,
        ``<object>.<camera>.<filter>.mos.fits``, its weight map and its
        provenance sidecars go to the target directory, the parent of the
        filter directory (``<image_directory>/<object>/``), unless
        `swarp_args` gives ``output_filename`` or ``output_directory``.
        
    Notes
    -----
    - Input directories should contain chip-extracted FITS files from go_extractchips()
    - Requires external tools: SExtractor, SCAMP, and SWARP from astromatic.net
    - Creates intermediate files (.cat, .xml, .head) during processing
    - Final mosaics are named by object, camera and filter (e.g.
      'M31/M31.lbcb.g.mos.fits')
    - Processing is done per filter directory to maintain filter separation
    - SCAMP uses iterative refinement with progressively tighter tolerances
    
    Examples
    --------
    Basic astrometric processing for all chips:
    >>> go_register(['M31/g-SLOAN/', 'M31/r-SLOAN/'])
    
    Process only specific chips with custom catalog:
    >>> go_register(['NGC4321/V/'], lbc_chips=[1,2], 
    ...              astrometric_catalog='2MASS')
    
    Source extraction and astrometry only (no final combination):
    >>> go_register(['target/filter/'], do_swarp=False)
    
    High-precision astrometry with more iterations:
    >>> go_register(['science/'], scamp_iterations=5)
    """

    # TODO: Add the sextractor, scamp, swarp parameters for input.

    ###### Define which chips to extract if default is chosen:
    if lbc_chips == True:
        lbc_chips = [1,2,3,4]

    # If user enters just a single directory:
    if np.size(filter_directories) == 1 and not isinstance(filter_directories,list):
        filter_directories = [filter_directories]

    for j in np.arange(np.size(filter_directories)):
        # Make sure the input directories have trailing slashes:
        drctry = filter_directories[j]
        if filter_directories[j][-1] != '/':
            filter_directories[j] += '/'

    if photcal and not do_swarp:
        warnings.warn('photcal=True has no effect with do_swarp=False; use '
                      'LBCgo.photcal.go_photcal for existing mosaics',
                      LBCgoWarning)

    # Loop through each of the filter directories:
    mosaics = []
    for fltdr in filter_directories:
        input_filenames = []
        # Target directory (<object>/) = parent of the filter directory;
        # absolute, so that '.' or 'g/' give the right parent
        target_directory = os.path.dirname(os.path.abspath(fltdr))

        # Only include the chips we want in the final image:
        for chp in lbc_chips:
            fls = glob(fltdr + '*_'+str(chp)+'.fits')
            for fl in fls:
                input_filenames.append(fl)

        # go_sextractor = find sources (per chip)
        sex_version = astromatic_version('sex') if do_sextractor else None
        if do_sextractor:
            for filename in input_filenames:
                go_sextractor(filename, verbose=verbose,
                              **(sextractor_args or {}))

        # go_scamp_joint = one solution for all exposures in this directory;
        # go_scamp = legacy independent solution for each chip
        if do_scamp and scamp_joint and input_filenames:
            # One Gaia query per target (<object>/), shared by its bands;
            # the SExtractor version only if the catalogs were made here
            joint_args = dict(refcat_cache_dir=target_directory,
                sextractor_version=sex_version)
            joint_args.update(scamp_args or {})
            go_scamp_joint(input_filenames,
                           astrometric_catalog=astrometric_catalog,
                           num_iterations=scamp_iterations,
                           verbose=verbose,
                           **joint_args)
        elif do_scamp:
            # The joint QA of an earlier run describes solutions about to
            # be replaced: remove it, so later SWarp runs don't use it
            stale_qa = os.path.join(fltdr, 'astrometry_qa.ecsv')
            if os.path.exists(stale_qa):
                os.remove(stale_qa)
                if verbose:
                    print('Removed {0} (from a joint SCAMP run; no QA for '
                          'the legacy solutions)'.format(stale_qa))
            for filename in input_filenames:
                go_scamp(filename,
                         astrometric_catalog=astrometric_catalog,
                         num_iterations=scamp_iterations,
                         verbose=verbose)

        # Stitch together the images
        # go_swarp = reproject and coadd images
        if do_swarp:
            # Products in the target directory (<object>/), working files
            # in the filter directory
            # The QA of the joint solution made here (its qa_file, if
            # scamp_args renamed it); none for the legacy solutions
            if do_scamp and not scamp_joint:
                qa_used = None
            else:
                qa_used = (scamp_args or {}).get('qa_file',
                                                 'astrometry_qa.ecsv')
            swarp_kw = dict(output_directory=target_directory,
                            keep_bad_chips=keep_bad_chips, qa_file=qa_used)
            swarp_kw.update(swarp_args or {})
            mosaic = go_swarp(input_filenames,
                              verbose=verbose,
                              **swarp_kw)
            if mosaic is not None:
                mosaics.append(mosaic)

    # After the loop, so that the bands of a target share one query
    if photcal and mosaics:
        go_photcal(mosaics, **{'verbose': verbose, **(photcal_args or {})})
    return mosaics
