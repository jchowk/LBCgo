Photometry of a mosaic
======================

This tutorial takes two finished mosaics, calibrates them against stars in the
field, and ends with a table of magnitudes and errors. It uses the *g* and *r*
mosaics of the field J1717+2814 (LBT, May 2011). The code blocks form one
session, to be run in order; the output shown is from these mosaics.

You need

- mosaics written by :func:`~LBCgo.lbcregister.go_swarp` (in ADU/s) with their
  ``.weight.fits`` maps in the same directory;
- SExtractor;
- a network connection, the first time a field is calibrated.

If you only want zero points in the headers, one call does it for all mosaics
of a target::

    from LBCgo import go_photcal

    go_photcal('J1717+2814/')

as does ``photcal=True`` in :func:`~LBCgo.lbcproc.lbcgo`, for new reductions.
For each mosaic it also writes the fits (``.mos.photcal.ecsv``) and a figure of
the residuals (``.mos.photcal.pdf``). Look at them as described under
`Is the zero point good?`_. The steps below do the same by hand, and then use
the result.

The zero point
--------------

:mod:`LBCgo.photcal` finds the zero point and the color term in ::

    m = -2.5 log10(F) + PHOTZP + PHOTCTRM * (color - PHOTCOL0)

where

- *F* is the flux [ADU/s] in an aperture **12" in diameter**, less the local
  sky. You can measure in a smaller aperture, but must then correct the flux
  to 12" (see `Measure sources`_).
- *color* is the color of the source in the standard system, e.g. *g*\ −\ *r*,
  and ``PHOTCOL0`` a fixed pivot color. A source of that color has no color
  correction.

The zero point includes the atmospheric extinction and the flux scale of that
one mosaic, so it can't be used for another. Galactic extinction is not
corrected.

Calibrate the mosaics
---------------------

::

    from astropy import units as u
    from LBCgo import photcal, photref

    mosaics = {'g': 'J1717+2814.lbcb.g.mos.fits',
               'r': 'J1717+2814.lbcr.r.mos.fits'}

    # Reference stars; the margin allows for the offset between the mosaics
    center, radius = photref.mosaic_footprint(mosaics['g'],
                                              margin=3 * u.arcmin)
    references = photref.reference_catalogs(center, radius, 'SDSS',
                                            cache_dir='.')

    results = {}
    for band, mosaic in mosaics.items():
        results[band] = photcal.calibrate_mosaic(mosaic,
                                                 references=references)

``reference_catalogs`` queries Gaia, Pan-STARRS1 and SDSS, which can take a
few minutes, and keeps the answers in ``cache_dir`` (``photref_*.ecsv``,
``refcat_gaiadr3.fits``) for later runs. ``'SDSS'`` is the magnitude system of
the Sloan filters; use ``'JKC'`` (Johnson-Kron-Cousins) for the Bessel ones.
For a single mosaic, ``photcal.calibrate_mosaic(mosaic)`` does all of this.

``calibrate_mosaic`` fits the zero point to each catalog. The mosaics are
only read. For *g* it prints:

.. code-block:: text

    J1717+2814.lbcb.g.mos.fits: g zero point 28.155 +- 0.010 (SDSS), 28.155 (AB)
        catalog     adopted  n     zp   e_zp_stat   c     e_c    rms   provisional
    --------------- ------- --- ------- --------- ------ ------ ------ -----------
      Gaia DR4 GSPC    True 382 28.1551    0.0009 0.0632 0.0044 0.0208       False
    Pan-STARRS1 DR2   False 582 28.1682    0.0007 0.0764 0.0027 0.0172       False
          SDSS DR17   False 588 28.1609    0.0010 0.0598 0.0036 0.0228       False
      pattern across the field: rms 0.002 (noise 0.002), -0.004 to +0.002 mag, 391 stars of Gaia DR4 GSPC

The first catalog in the list with a sound fit is adopted: Gaia synthetic
photometry (GSPC), then Pan-STARRS1, then SDSS. For *u*, SDSS comes first.

``calibrate_mosaic`` returns ``None``, with a warning, if fewer than 10 stars
are usable.

Is the zero point good?
-----------------------

Look at these before using it:

``provisional``
    True if there were fewer than 30 stars, if the color term could not be
    fitted, or if *u* or *U* rests on Gaia alone. Treat such a zero point as
    a first estimate.
Agreement of the catalogs
    In the table above the zero points span 0.013 mag. The rms difference of
    the others from the one adopted, ``e_reference``, is part of the error. In
    the Bessel filters, Pan-STARRS1 is itself tied to Gaia, so agreement of
    those two proves little.
``rms``
    The star-to-star scatter, including the errors of the catalog: 0.01–0.05
    mag in the fields tried so far.
``illumination``
    A smooth pattern of the residuals across the field. It is measured with
    the adopted catalog if that has at least 100 stars, else with the largest
    catalog that does. It is reported, and included in the error, but **not
    removed** from the mosaic. ``noise`` is the rms expected from the scatter
    of the stars alone. See `If there is a pattern across the field`_.

::

    for band, r in results.items():
        print(f"{band}: ZP {r['zp']:.3f} +- {r['e_zp']:.3f}, "
              f"color term {r['c']:+.3f} +- {r['e_c']:.3f}, "
              f"{r['n']} stars, rms {r['rms']:.3f}, "
              f"provisional: {r['provisional']}")
        print(f"   catalogs differ by {r['e_reference']:.3f}, "
              f"pattern across the field {r['illumination']['rms']:.3f}")

.. code-block:: text

    g: ZP 28.155 +- 0.010, color term +0.063 +- 0.004, 382 stars, rms 0.021, provisional: False
       catalogs differ by 0.010, pattern across the field 0.002
    r: ZP 27.904 +- 0.006, color term +0.022 +- 0.004, 268 stars, rms 0.015, provisional: False
       catalogs differ by 0.006, pattern across the field 0.001

The stars of the fit are in ``results[band]['stars']``. Plot their residuals
against color and magnitude::

    import matplotlib.pyplot as plt

    stars = results['g']['stars']
    used = stars['used']
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.5), sharey=True,
                             layout='constrained')
    for ax, column, label in zip(axes, ('color', 'mag'),
                                 ('g - r [mag]', 'g [mag]')):
        ax.plot(stars[column][~used], stars['resid'][~used], 'x',
                color='0.55', ms=5, label='clipped')
        ax.plot(stars[column][used], stars['resid'][used], 'o',
                color='#257de0', ms=4, alpha=0.6, mew=0, label='used')
        ax.axhline(0, color='0.3', lw=1)
        ax.set_xlabel(label)
    axes[0].set_ylabel('catalog - LBC [mag]')
    axes[0].set_ylim(-0.2, 0.2)
    axes[0].legend()
    fig.savefig('zeropoint_residuals.png', dpi=150, transparent=False)

.. figure:: images/zeropoint_residuals.png
   :alt: Residuals of the g zero point against color and magnitude

   Residuals of the *g* zero point (Gaia DR4 GSPC).

The points should scatter about zero without a trend. A curve in the left
panel means that a linear color term is not enough. A drift at the bright end
of the right panel suggests saturation; at the faint end, a problem with the
sky or with the catalog. Here the faintest stars (*g* > 19.5) are 0.01
mag brighter in the Gaia catalog than in the mosaic; leaving them out changes
the zero point by 0.002 mag.

If there is a pattern across the field
--------------------------------------

What to do depends on its size and on the use:

- **About 0.01 mag or less, or no larger than its noise:** nothing. It is in
  ``PHOTZPER``.
- **Larger, but only one source matters,** or colors near one position: use the
  residuals of the stars near it to adjust the zero point there.
- **Larger, with sources across the field:** correct the magnitudes with the
  fitted surface. Its terms are in ``illumination`` and in
  ``.mos.photcal.ecsv``; add the surface (catalog − LBC) to the magnitudes, and
  don't use it beyond the stars it was fitted to.
- **The same pattern in several fields of a filter:** the flat is the likely
  cause, and the place to correct it. LBCgo can't do that yet.

Write it to the header
----------------------

::

    for band, mosaic in mosaics.items():
        photcal.write_photometry(mosaic, results[band])

This **changes the header of the mosaic** (not the pixels) and replaces any
earlier calibration. Keep a copy if you want the old values. The main keywords:

==============================  ==============================================
``PHOTZP``, ``PHOTZPER``        zero point and its error, with systematics
``PHOTZPAB``                    the same, for AB magnitudes
``PHOTCTRM``, ``PHOTCTER``      color term and its error
``PHOTCOL``, ``PHOTCOL0``       color it applies to (``g-r``) and pivot
``PHOTSYS``                     system of ``PHOTZP``: SDSS or JKC
``PHOTAPER``                    12, the aperture of *F* [arcsec]
``PHOTREF``, ``PHOTNSTR``       catalog adopted and number of stars
``PHOTPROV``                    T if provisional
==============================  ==============================================

Measure sources
---------------

:func:`~LBCgo.photcal.mosaic_photometry` runs SExtractor and returns fluxes in
nine circular apertures, ``photcal.APERTURES`` (diameters of 1.5" to 12"). A
threshold of 1.5 sigma goes deeper than the default of 5, which is meant for
bright stars. ::

    import numpy as np
    from astropy.coordinates import SkyCoord

    cats = {band: photcal.mosaic_photometry(mosaic, detect_thresh=1.5)
            for band, mosaic in mosaics.items()}

    # Pair the g and r detections: mutual nearest neighbors within 0.5"
    pos = {band: SkyCoord(c['ALPHA_J2000'], c['DELTA_J2000'], unit='deg')
           for band, c in cats.items()}
    i, sep, _ = pos['g'].match_to_catalog_sky(pos['r'])
    back, _, _ = pos['r'].match_to_catalog_sky(pos['g'])
    pair = (sep < 0.5 * u.arcsec) & (back[i] == np.arange(len(i)))
    cat = {'g': cats['g'][pair], 'r': cats['r'][i[pair]]}
    print(len(cats['g']), len(cats['r']), pair.sum())

.. code-block:: text

    23050 20592 14668

A small aperture has less sky noise but misses light. For **stars**, the
growth curve measured during the calibration gives the correction to 12"
(negative: it makes the star brighter)::

    k = list(photcal.APERTURES).index(2.0)       # 2" diameter
    m0, flux = {}, {}
    for band, c in cat.items():
        flux[band] = np.array(c['FLUX_APER'][:, k], dtype=float)
        flux[band][flux[band] <= 0] = np.nan
        apcor = results[band]['apcor']['growth'][k]
        print(f'{band}: aperture correction {apcor:.3f}')
        m0[band] = (-2.5 * np.log10(flux[band]) + apcor
                    + results[band]['zp'])

.. code-block:: text

    g: aperture correction -0.107
    r: aperture correction -0.101

An aperture of about three times the FWHM of the seeing is a good choice for
bright stars. The FWHM is ``results[band]['fwhm']``, in arcsec:
0.66" in *g* and 0.61" in *r* here.

.. warning::

   This correction is for point sources only. A galaxy loses more light than a
   star. For its total flux, use an aperture that holds all of it, without a
   correction; for its colors, use the same aperture in images of the same
   seeing.

Magnitudes with color terms
---------------------------

``m0`` is the magnitude of a source of the pivot color. The color term needs
the true color, which depends on both magnitudes. As *g* and *r* use the same
color and pivot, it has an exact solution::

    c_g, c_r = results['g']['c'], results['r']['c']
    pivot = results['g']['color0']
    color = pivot + (m0['g'] - m0['r'] - pivot) / (1 - (c_g - c_r))
    mag = {'g': m0['g'] + c_g * (color - pivot),
           'r': m0['r'] + c_r * (color - pivot)}

For bands with different colors (e.g. *r* with *g*\ −\ *r* and *i* with
*r*\ −\ *i*), start with ``m0``, compute the colors, apply the color terms,
and repeat a few times until nothing changes.

The color terms come from stars with 0.2 < *g*\ −\ *r* < 1.3. Outside that
range, and for galaxies or quasars, with their different spectra, they are an
extrapolation. If you have one band only, use an assumed color, and add
\|\ ``PHOTCTRM``\ \| times its uncertainty to the error; or give ``m0`` and
say that it is in the natural system of the filter.

**AB magnitudes:** use ``PHOTZPAB`` (``results[band]['zp_ab']``) instead of
``PHOTZP``, with the same color term. The color itself stays in the standard
system of ``PHOTSYS``. SDSS *g* and *r* are taken as AB already. In the Bessel
filters ``PHOTZP`` gives Vega magnitudes, and AB differs by −0.13 (*B*) to
+0.77 (*U*); those offsets are good to about 0.04 mag, which ``PHOTZPER``
does not include.

Errors
------

Two parts matter: noise, which differs from source to source, and the
zero-point error, which all sources share.

SExtractor's ``FLUXERR_APER`` is **too small in a mosaic**. Resampling
correlates neighboring pixels, and the sky is not perfectly flat; SExtractor
allows for neither. To measure the real noise, put apertures on empty sky::

    from astropy.io import fits
    from astropy.stats import mad_std
    from scipy.spatial import cKDTree

    def empty_aperture_noise(mosaic, cat, diameter, n=1000, seed=1):
        """Rms flux [ADU/s] of sky-subtracted apertures on empty sky."""
        image = fits.getdata(mosaic)
        weight = fits.getdata(mosaic.replace('.fits', '.weight.fits'))
        full = weight > 0.8 * np.median(weight[weight > 0])
        scale = cat.meta['PIXSCALE']
        half = 40                                # sky box: 81 x 81 pixels
        yy, xx = np.mgrid[-half:half + 1, -half:half + 1]
        disk = np.hypot(xx, yy) <= diameter / 2 / scale

        # Random places in the well-exposed area, > 5" from any source
        rng = np.random.default_rng(seed)
        y = rng.integers(half, image.shape[0] - half, 50 * n)
        x = rng.integers(half, image.shape[1] - half, 50 * n)
        sources = np.column_stack([cat['XWIN_IMAGE'], cat['YWIN_IMAGE']]) - 1
        distance, _ = cKDTree(sources).query(np.column_stack([x, y]))
        empty = np.nonzero(full[y, x] & (distance * scale > 5))[0][:n]

        sums = []
        for j in empty:
            box = image[y[j] - half:y[j] + half + 1,
                        x[j] - half:x[j] + half + 1]
            sums.append((box[disk] - np.median(box[~disk])).sum())
        return mad_std(sums)

    noise_factor = {}
    for band, mosaic in mosaics.items():
        sigma = empty_aperture_noise(mosaic, cats[band], photcal.APERTURES[k])
        c = cats[band]
        faint = (c['FLUX_APER'][:, k] > 0) & (
            c['FLUX_APER'][:, k] < 8 * c['FLUXERR_APER'][:, k])
        noise_factor[band] = sigma / np.median(c['FLUXERR_APER'][faint, k])
        depth = (-2.5 * np.log10(5 * sigma) + results[band]['zp']
                 + results[band]['apcor']['growth'][k])
        print(f'{band}: noise {noise_factor[band]:.2f} x FLUXERR, '
              f'5 sigma depth {depth:.1f}')

.. code-block:: text

    g: noise 1.37 x FLUXERR, 5 sigma depth 25.3
    r: noise 1.44 x FLUXERR, 5 sigma depth 25.0

The depth is for point sources in the 2" aperture. The factor grows with the
aperture: here to about 1.9 at 4" and 2.5 at 6".
Measure it for the aperture you use; it is good to about 10%. The errors are then::

    err = {}
    for band, c in cat.items():
        err[band] = (1.0857 * noise_factor[band] * c['FLUXERR_APER'][:, k]
                     / flux[band])

These neglect the error of the color term, which matters far from the pivot
color: ``PHOTCTER`` times (color − ``PHOTCOL0``), plus \|\ ``PHOTCTRM``\ \|
times the error of the color.

``PHOTZPER`` is not in ``err``. Quote it separately, as a systematic error, or
add it in quadrature when you compare with other data. Don't let it shrink by
averaging sources.

Check against another catalog
-----------------------------

The zero points came from Gaia, so SDSS is an independent test of the whole
chain: aperture correction, color terms and zero points. ::

    sdss = references['SDSS']
    j, s = photcal.match_reference(sdss, cat['g'])

    # Unsaturated, round stars in both bands
    good = (photcal.good_stars(cat['g'], allow_blend=True)
            & photcal.good_stars(cat['r'], allow_blend=True))[s]
    j, s = j[good], s[good]
    for band in 'gr':
        d = mag[band][s] - sdss[band][j]
        for lo, hi in ((17, 19), (19, 20), (20, 21)):
            b = (sdss[band][j] > lo) & (sdss[band][j] < hi) & np.isfinite(d)
            print(f'{band} {lo}-{hi}: LBC - SDSS {np.median(d[b]):+.3f}, '
                  f'scatter {mad_std(d[b]):.3f}, {b.sum()} stars')

.. code-block:: text

    g 17-19: LBC - SDSS -0.003, scatter 0.021, 111 stars
    g 19-20: LBC - SDSS -0.006, scatter 0.026, 98 stars
    g 20-21: LBC - SDSS -0.007, scatter 0.029, 108 stars
    r 17-19: LBC - SDSS -0.007, scatter 0.017, 168 stars
    r 19-20: LBC - SDSS -0.012, scatter 0.022, 116 stars
    r 20-21: LBC - SDSS -0.019, scatter 0.041, 127 stars

The offsets of the bright stars should be comparable to ``PHOTZPER``, as here.
Before blaming the mosaic for a trend with magnitude, compare with a second
catalog: the −0.019 of the faintest *r* stars is not seen against
``references['PS1']`` (−0.006). SDSS errors there are about 0.03 mag, against
0.004 for the noise of the mosaic.

Save the catalog
----------------

::

    from astropy.table import Table

    out = Table({'ra': cat['g']['ALPHA_J2000'], 'dec': cat['g']['DELTA_J2000'],
                 'g': mag['g'], 'e_g': err['g'],
                 'r': mag['r'], 'e_r': err['r'],
                 'clean': photcal.good_stars(cat['g'])
                          & photcal.good_stars(cat['r'])})
    for name in ('g', 'e_g', 'r', 'e_r'):
        out[name].format = '.3f'
    out.meta['comments'] = ['SDSS system; point sources only; '
                            'errors exclude the zero-point error']
    out.write('J1717+2814.gr.ecsv', overwrite=True)

``clean`` marks round, unsaturated sources without neighbors. It is not a
star/galaxy separation, and it drops elongated galaxies. For stars saturated
in a long exposure, use a shorter one.

Variations
----------

**From the header alone.** In a later session you don't need ``results``: with
the 12" flux (``FLUX_APER[:, -1]``) no aperture correction is needed::

    h = fits.getheader(mosaics['g'])
    f12 = np.array(cats['g']['FLUX_APER'][:, -1], dtype=float)
    f12[f12 <= 0] = np.nan
    g0 = -2.5 * np.log10(f12) + h['PHOTZP']      # at the pivot color

The large aperture is noisy: use it for bright sources.

**Surface brightness.** For a sky-subtracted image, with *I* in ADU/s per pixel
and a pixel scale *p* in arcsec, ::

    p = cats['g'].meta['PIXSCALE']
    image = fits.getdata(mosaics['g'])
    with np.errstate(invalid='ignore', divide='ignore'):
        mu = -2.5 * np.log10(image / p**2) + h['PHOTZP']     # mag/arcsec^2

Mosaics are sky-subtracted by default, with a mesh that can remove light from
very extended objects (see :doc:`pipeline`).

**Another magnitude system.** ``SDT_Uspec`` is calibrated to SDSS *u* by
default. For Johnson *U*, use ``calibrate_mosaic(mosaic, system='JKC')``. The
Sloan filters have the SDSS system only, the Bessel filters (but *U*) JKC only.

**Few stars.** If the color term can't be fitted, give one measured on another
field with the same filter: ``calibrate_mosaic(mosaic, color_term=0.063,
e_color_term=0.005)``, or ``go_photcal(mosaics, color_terms={'g-SLOAN': (0.063,
0.005)})``.

**Your own reference stars.** :func:`~LBCgo.photcal.measure_zeropoint` takes
any table with ``ra``, ``dec`` and a column per band, e.g. ``g`` and ``r``.

If something goes wrong
-----------------------

"... synthetic photometry not used"
    The ESA Gaia archive did not answer. If both DR4 and DR3 fail, the other
    catalogs are used, except in the Bessel filters, which need Gaia. Try again
    later.
"no zero point"
    Fewer than 10 usable stars. ``write_photometry`` then writes nothing, and
    an earlier zero point stays in the header. In deep exposures, most catalog
    stars are saturated; calibrate a mosaic of short exposures and tie the deep
    one to it with stars in common.
The catalogs disagree by more than about 0.03 mag
    Plot the residuals for each catalog, and check that the mosaic has the
    ``FILTER`` you think it has.
