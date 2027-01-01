Pipeline Overview
=================

LBCgo reduces LBC multi-extension FITS files through a sequence of stages,
controlled by the top-level function :func:`~LBCgo.lbcproc.lbcgo`. Each stage
can also be called independently via the lower-level functions in
:mod:`LBCgo.lbcproc` and :mod:`LBCgo.lbcregister`.

Stage 1: Overscan subtraction and trimming
------------------------------------------

:func:`~LBCgo.lbcproc.go_overscan`

A fourth-order polynomial is fit to the overscan strip (defined by the
``BIASSEC`` header keyword) and subtracted from each row. The science region
is then trimmed to ``TRIMSEC``. Output files carry the ``_over.fits`` suffix.

Several LBC header keywords that confuse downstream astrometric tools are
removed at this stage: ``BIASSEC``, ``TRIMSEC``, ``DATASEC``, ``ROTANGLE``,
``PARANGLE``, and all duplicate astrometric keywords ending in ``A``
(introduced by the LBC readout electronics).

Stage 2: Master bias (optional)
--------------------------------

:func:`~LBCgo.lbcproc.make_bias` / :func:`~LBCgo.lbcproc.go_bias`

Bias frames (``IMAGETYP=zero``) are median-combined with 3σ sigma clipping to
produce ``zero.fits``. Bias subtraction is disabled by default
(``bias_proc=False``) because the LBC overscan provides a reliable per-image
bias level. Enable with ``bias_proc=True`` if your data require it.

Stage 3: Master flat field
---------------------------

:func:`~LBCgo.lbcproc.make_flatfield` / :func:`~LBCgo.lbcproc.go_flatfield`

Sky flat frames (``IMAGETYP=flat``, ``OBJECT=SkyFlat``) are overscan-subtracted
and median-combined per filter. Frames with a mean pixel value above 55,000 ADU
are rejected as saturated before combination. The combined flat is normalised
and applied to science frames. Output flat-fielded files carry the ``_flat.fits``
suffix.

A filter with no usable flat (no sky flats, or all of them rejected as
saturated, on the reference chip or on any one chip) is skipped: one warning
gives the reason and another names the science frames left unreduced; the
other filters are still processed. An older master flat of that filter
without ``FLATNORM = 'MOSAIC'`` is not used in its place.

The median removes stars from the flats only if the telescope moved between
them. If half or more of the flats combined were taken at one position
(``TELRA``/``TELDEC`` within 10 arcsec), a warning says that stars may remain in
the master flat; they leave dark spots in the science images. Adding flats from
other fields or nights removes them. ``FLTNSAME`` in the master's header gives
the largest number of flats at one position.

Stage 4: Target directory organisation
---------------------------------------

:func:`~LBCgo.lbcproc.make_targetdirectories`

Flat-fielded science files are moved into subdirectories organised by
``OBJECT`` header keyword and filter, e.g. ``NGC891/g-SLOAN/``. Object names
with spaces are compressed (``NGC 891`` → ``NGC891``).

Stage 5: Chip extraction
------------------------

:func:`~LBCgo.lbcproc.go_extractchips`

Each multi-extension FITS file is split into per-chip single-extension files
named ``<base>_1.fits`` through ``<base>_4.fits``. These are the inputs to the
astrometric pipeline. Chips can be subsetted via ``lbc_chips``.

Pixel masks and weight maps
---------------------------

:mod:`LBCgo.masks`

Alongside each processed image the pipeline writes two *sidecar* files with
the same HDU layout (empty primary, one extension per chip):

- ``<image>.mask.fits``: uint8 bitmask, 0 = good. Bits: ``SATURATED`` (1),
  ``BADPIX`` (2), ``VIGNETTED`` (4), ``NONFINITE`` (8), ``COSMIC`` (16).
- ``<image>.weight.fits``: float32 inverse variance in 1/ADU², 0 where the
  mask is non-zero.

Saturation is flagged in :func:`~LBCgo.lbcproc.go_overscan` on the raw ADU
(``>= 0.9 * SATURATE``, grown by one pixel), because it cannot be recovered
after overscan subtraction and flat fielding. :func:`~LBCgo.lbcproc.go_flatfield`
adds bad pixels (flat deviating by more than 20 % from its local 5×5 median, or
listed in an optional ``badpix_file``), vignetting (median-normalised flat
below 0.5), non-finite values and, if cosmic-ray cleaning is on, replaced
pixels. It then computes the weight from the normalised flat *f*, the sky
level *S* of the flat-fielded chip, the gain *g* and the read noise *RN*::

    w = f**2 / (S*f/g + (RN/g)**2)

Gain and read noise come from the per-chip table ``conf/lbc_detector.ecsv``
(see :mod:`LBCgo.detector`) when it has a row for the channel, chip and date,
and otherwise from the ``GAIN``/``RDNOISE`` header keywords. The packaged table
holds the published LBC-Blue values (Giallongo et al. 2008, A&A 482, 349,
Table 1); LBC-Red has no rows yet and uses header values. Replace or extend it
with measured values (:func:`~LBCgo.detector.measure_gain_rdnoise_files`
measures them from two flats and two biases). Each weight extension records the values used and their
source in ``GAIN``, ``RDNOISE`` and ``GAINSRC``.

:func:`~LBCgo.lbcproc.make_targetdirectories` and
:func:`~LBCgo.lbcproc.go_extractchips` carry the sidecars along, so each chip
file ``<base>_<n>.fits`` has ``<base>_<n>.mask.fits`` and
``<base>_<n>.weight.fits`` next to it. The ``.weight.fits`` suffix is the
SExtractor/SWarp default for ``MAP_WEIGHT`` images. Set ``make_masks=False``
(``go_overscan``) or ``make_weights=False`` (``go_flatfield``) to skip them.

Stage 6: Astrometric registration (optional)
---------------------------------------------

:func:`~LBCgo.lbcregister.go_register`

Controlled by ``do_astrometry=True`` (the default). Requires SExtractor, SCAMP,
and SWarp to be installed.

**SExtractor** (:func:`~LBCgo.lbcregister.go_sextractor`): Detects sources and
writes a FITS_LDAC catalog (``*.cat``) for each chip image.

**SCAMP** (:func:`~LBCgo.lbcregister.go_scamp`): Matches the catalog against
an astrometric reference (default: GAIA-DR3) and writes a ``.head`` file
containing the WCS solution. SCAMP is run iteratively (default 3 iterations)
with progressively tighter tolerance parameters to improve the astrometric fit.

**SWarp** (:func:`~LBCgo.lbcregister.go_swarp`): Resamples each chip image
onto a common grid and co-adds them into a final mosaic,
``<object>.<camera>.<filter>.mos.fits`` with a companion weight map;
:func:`~LBCgo.lbcregister.go_register` writes it to the target directory
(``<target>/``), one level above the chips. By default it uses
the per-chip weight maps, the SCAMP ``FLXSCALE`` flux scaling and a
sigma-clipped weighted mean (``combine_type='CLIPPED'``); the background mesh is
512 px (115"), which tiles the LBC chips and keeps nearly all the light of
galaxies with exponential scale lengths up to ~5". For very extended targets use
``back_size=1024`` or ``subtract_back=False``, e.g.
``go_register(swarp_args=dict(back_size=1024))``. Inputs are co-added in sorted
order, so the same inputs always give the same mosaic.

Chips whose astrometric solution fails the QA (``bad`` in
``astrometry_qa.ecsv``, written by the joint SCAMP step) are left out of the
mosaic, with one warning naming each chip and the reason. The mosaic header
records the number (``ASTRNEXC``) and the chips (``HISTORY``), as does
``.mos.inputs.ecsv`` (meta ``excluded``). If every chip is flagged, no mosaic
is made. ``keep_bad_chips=True`` (in :func:`~LBCgo.lbcproc.lbcgo`,
:func:`~LBCgo.lbcregister.go_register` or
:func:`~LBCgo.lbcregister.go_swarp`) combines them anyway. After a per-chip
SCAMP run (``scamp_joint=False``) there is no QA: the QA file of an earlier
joint run is removed and no chips are left out.

Stage 7: Photometric zero points (optional)
-------------------------------------------

:func:`~LBCgo.photcal.go_photcal`

Off by default; turn it on with ``photcal=True`` in
:func:`~LBCgo.lbcproc.lbcgo` or :func:`~LBCgo.lbcregister.go_register`, or call
``go_photcal`` on finished mosaics. It needs a network connection the first
time a field is calibrated.

Each mosaic is calibrated against stars in the field from Gaia, Pan-STARRS1 and
SDSS. The Sloan filters and ``SDT_Uspec`` are put on the SDSS system, the Bessel
filters on Johnson-Kron-Cousins (Vega); an AB zero point is given for all. The
zero point, its error and the color term go into the header (``PHOT*``
keywords; the pixels are not changed). Next to the mosaic are written
``.mos.photcal.ecsv``, the fit to each catalog, and ``.mos.photcal.pdf``, the
residuals. The bands of a target share one query, kept in the target directory
(``photref_*.ecsv``).

A mosaic that can't be calibrated gives a warning and stays as it was; the
reduction goes on. Making a mosaic again removes its zero point.
:doc:`photometry` explains how to judge a zero point and how to use it.

Known limitations
-----------------

- **V-BESSEL shared between cameras**: The V-BESSEL filter is available in both
  LBC-Blue and LBC-Red. If both cameras observed in V-BESSEL on the same night,
  run the pipeline separately with ``lbcr=False`` and ``lbcb=False`` to prevent
  inappropriate co-addition.

- **Unmatched flat fields**: Science frames in a filter without sky flats are
  skipped with a warning; a user-supplied master flat is not yet supported.
  Flats in a filter without science frames are ignored.

- **Partial-readout test images**: Windowed frames not labelled
  ``SkyFlatTest`` are skipped with a warning.

- **Astrometric fit quality**: Chips flagged in ``astrometry_qa.ecsv`` are left
  out of the mosaic (see above); the QA thresholds are still being tuned, so
  check the warning and the SCAMP check plots.

- **Extended objects**: Background estimation and astrometric fitting can be
  unreliable for fields dominated by large extended sources (e.g., nearby galaxies).

Credits
-------

LBCgo is built on code originally developed by David Sands and subsequently
extended in scripts made available by Ben Weiner
(`bjweiner/LBC-reduction <https://github.com/bjweiner/LBC-reduction>`_).
It makes extensive use of the astropy-affiliated package
`ccdproc <https://ccdproc.readthedocs.io>`_ and the
`Astromatic <http://astromatic.iap.fr>`_ tools by Emmanuel Bertin.
