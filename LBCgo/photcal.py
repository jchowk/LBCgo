"""Photometric zero points of LBCgo mosaics from stars in the field.

For a mosaic in ADU/s, finds the zero point and color term in

    m = -2.5 log10(F) + ZP + c (color - color0)

where F is the flux within a 12" diameter aperture (`APERTURE_TOTAL`) in the
units of the mosaic. ZP includes the extinction at the airmass of the mosaic
and its SCAMP flux scale, so every mosaic needs its own.

`calibrate_mosaic` queries the reference catalogs (`LBCgo.photref`), fits
each, and adopts one; `write_photometry` puts the result in the header.
`measure_zeropoint` is the fit to one table of reference stars, which may be
your own. The pipeline does not call this module yet: see
``docs/planning/photcal_design.md``.

Magnitude systems: the zero point (``PHOTZP``) is in the system of the
reference magnitudes, SDSS or Johnson-Kron-Cousins (JKC, Vega-based). The AB
zero point (``PHOTZPAB``) follows from it with a constant per band
(`AB_OFFSETS`), because AB and Vega magnitudes in one passband differ by a
constant whatever the star's color.
"""

import os
import subprocess
import tempfile
import warnings
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.stats import sigma_clipped_stats
from astropy.table import Table
from astropy.time import Time
from astropy.wcs import WCS, FITSFixedWarning
from astropy.wcs.utils import proj_plane_pixel_scales
from scipy import ndimage

from .exceptions import LBCgoWarning
from . import photref
from .refcat import MAS_TO_DEG

__all__ = ['band_info', 'mosaic_photometry', 'good_stars', 'match_reference',
           'aperture_correction', 'fit_zeropoint', 'fit_illumination',
           'measure_zeropoint', 'calibrate_mosaic', 'write_photometry']

# Aperture diameters [arcsec] of the curve of growth; the last is the
# aperture that zero points refer to.
APERTURES = np.array([1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0])
APERTURE_TOTAL = APERTURES[-1]

# LBC FILTER -> system -> (band, color, pivot color). The first system is the
# default. SDT_Uspec is closest to SDSS u: its color term in u-g is ~0.01.
_U_SDSS = ('u', ('u', 'g'), 1.4)
_U_JKC = ('U', ('U', 'B'), 0.5)
FILTERS = {
    'SDT_Uspec': {'SDSS': _U_SDSS, 'JKC': _U_JKC},
    'U-BESSEL': {'JKC': _U_JKC, 'SDSS': _U_SDSS},
    'B-BESSEL': {'JKC': ('B', ('B', 'V'), 0.8)},
    'V-BESSEL': {'JKC': ('V', ('B', 'V'), 0.8)},
    'R-BESSEL': {'JKC': ('R', ('V', 'R'), 0.5)},
    'I-BESSEL': {'JKC': ('I', ('V', 'I'), 1.0)},
    'g-SLOAN': {'SDSS': ('g', ('g', 'r'), 0.6)},
    'r-SLOAN': {'SDSS': ('r', ('g', 'r'), 0.6)},
    'i-SLOAN': {'SDSS': ('i', ('r', 'i'), 0.2)},
    'z-SLOAN': {'SDSS': ('z', ('i', 'z'), 0.1)},
}

# m_AB - m_standard. JKC: Willmer (2018, ApJS 236, 47), Table 3, Bessell &
# Murphy (2012) passbands. Blanton & Roweis (2007, AJ 133, 734), Table 1, give
# 0.79, -0.09, 0.02, 0.21, 0.45: other passbands and Vega spectrum, so take
# the JKC values as good to ~0.04 mag. SDSS: DR17 flux calibration page.
AB_OFFSETS = {
    'JKC': {'U': 0.768, 'B': -0.134, 'V': -0.017, 'R': 0.168, 'I': 0.408},
    'SDSS': {'u': -0.04, 'g': 0.0, 'r': 0.0, 'i': 0.0, 'z': 0.02},
}
SYSTEM_NAMES = {'JKC': 'JKC (Landolt)', 'SDSS': 'SDSS'}

MIN_STARS = 10            # fewer: no zero point
MIN_STARS_COLOR = 30      # fewer: color term not fitted, result provisional
MAX_E_COLOR_TERM = 0.05   # a fitted color term less certain than this is
                          # not used (too narrow a range of colors)
MIN_STARS_SURFACE = 100   # needed to measure the illumination pattern
# Error of a color term that is neither fitted nor given with an error: LBC
# color terms measured so far lie between -0.17 and +0.09
DEFAULT_E_COLOR_TERM = 0.1
MAX_E_REFERENCE = 0.05    # [mag] reference stars with larger errors, in the
                          # band or either band of the color, are not used
# Error [mag] for position-dependent structure when it can't be measured:
# the rms of the pattern in uncorrected mosaics (NGC 891) is 0.011-0.017
DEFAULT_STRUCTURE = 0.015
# Error [mag] of a reference catalog when no independent one can be compared:
# GSPC, PS1 and SDSS differ by ~0.01 in g, r, i and ~0.03 in u (J1717+2814)
DEFAULT_REFERENCE = {'u': 0.03, 'U': 0.03}
DEFAULT_REFERENCE_OTHER = 0.01

_SEX_PARAMS = ['NUMBER', 'ALPHA_J2000', 'DELTA_J2000', 'XWIN_IMAGE',
               'YWIN_IMAGE', 'FLUX_APER({0})', 'FLUXERR_APER({0})',
               'FLUX_MAX', 'FWHM_IMAGE', 'ELONGATION', 'CLASS_STAR', 'FLAGS']


def _floats(values):
    """Float array with masked values as NaN."""
    return np.array(np.ma.filled(np.ma.asarray(values, dtype=float), np.nan))


def _mad(x):
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def band_info(filter_name, system=None):
    """Standard band of an LBC filter.

    Parameters
    ----------
    filter_name : str
        ``FILTER`` header value. LBC headers truncate it to 8 characters
        (``SDT_Uspe``), which is accepted.
    system : {'SDSS', 'JKC'} or None, optional
        Magnitude system. None: SDSS for the Sloan filters and SDT_Uspec,
        JKC for the Bessel filters.

    Returns
    -------
    dict
        ``filter`` (full name), ``system``, ``band``, ``color`` (pair of
        bands) and ``color0`` (pivot color).
    """
    name = str(filter_name).strip()
    full = [f for f in FILTERS if name == f or
            (len(name) >= 8 and f.startswith(name))]
    if not full:
        raise ValueError(f'no standard band is defined for filter {name!r}')
    systems = FILTERS[full[0]]
    system = system or next(iter(systems))
    if system not in systems:
        raise ValueError(f'{full[0]} cannot be calibrated to {system}; '
                         f'available: {", ".join(systems)}')
    band, color, color0 = systems[system]
    return dict(filter=full[0], system=system, band=band, color=color,
                color0=color0)


# ---------------------------------------------------------------------------
# Photometry
# ---------------------------------------------------------------------------

def _core_flags(weight, x, y, half, frac=0.6, block=16):
    """2 where the weight is zero within `half` pixels of (x, y) (0-based), 1
    where it is below `frac` of the local level, else 0.

    LBCgo gives saturated input pixels zero weight, so a star saturated in
    every exposure has a hole in its core in the mosaic, which SATURATE does
    not reveal; one saturated in some exposures has a low-weight core. `frac`
    is below 2/3, so that a bad pixel in one of three exposures doesn't cost
    the star.
    """
    ny, nx = weight.shape
    nyb, nxb = ny // block, nx // block
    level = np.median(weight[:nyb * block, :nxb * block].reshape(
        nyb, block, nxb, block), axis=(1, 3))
    # Largest nearby block, so that a star's own hole doesn't lower the level
    level = ndimage.maximum_filter(level, size=5)
    out = np.zeros(len(x), dtype=int)
    for k, (xc, yc) in enumerate(zip(np.rint(x).astype(int),
                                     np.rint(y).astype(int))):
        box = weight[max(yc - half, 0):yc + half + 1,
                     max(xc - half, 0):xc + half + 1]
        if box.size == 0 or box.min() <= 0:
            out[k] = 2
        elif box.min() < frac * level[min(yc // block, nyb - 1),
                                      min(xc // block, nxb - 1)]:
            out[k] = 1
    return out


def mosaic_photometry(mosaic, weight=None, detect_thresh=5.0):
    """Aperture photometry of a mosaic with SExtractor.

    Parameters
    ----------
    mosaic : str or Path
        Mosaic written by `go_swarp`. Only read.
    weight : str or Path or None, optional
        Weight map. Default: ``<mosaic>.weight.fits``, if it exists.
    detect_thresh : float, optional
        Detection threshold in sigma. Default: 5

    Returns
    -------
    astropy.table.Table
        One row per source: fluxes in the `APERTURES` (``FLUX_APER``,
        ``FLUXERR_APER``; local background) and ``CORE_FLAG`` (`_core_flags`).
        Meta: ``PIXSCALE`` [arcsec], ``NAXIS1``, ``NAXIS2`` and header values
        of the mosaic.
    """
    from .lbcregister import find_astromatic_tool

    mosaic = Path(mosaic)
    if weight is None:
        weight = Path(os.path.splitext(str(mosaic))[0] + '.weight.fits')
        if not weight.exists():
            warnings.warn(f'{mosaic.name}: no weight map; stars with saturated '
                          'cores cannot be recognized', LBCgoWarning)
            weight = None
    sex = find_astromatic_tool('sex')
    if sex is None:
        raise RuntimeError('SExtractor not found')
    header = fits.getheader(mosaic)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', FITSFixedWarning)
        pixscale = 3600 * float(np.mean(
            proj_plane_pixel_scales(WCS(header).celestial)))
    conf = Path(__file__).resolve().parent / 'conf'

    # SExtractor splits its arguments at spaces, so everything is linked into
    # a temporary directory and named without a path
    with tempfile.TemporaryDirectory(prefix='lbcgo_phot_') as tmp:
        tmp = Path(tmp)
        (tmp / 'image.fits').symlink_to(mosaic.resolve())
        for name in ('default.conv', 'default.nnw'):
            (tmp / name).symlink_to(conf / name)
        (tmp / 'phot.param').write_text(
            '\n'.join(_SEX_PARAMS).format(len(APERTURES)) + '\n')
        (tmp / 'phot.conf').write_text('')
        options = {
            'c': 'phot.conf', 'CATALOG_NAME': 'phot.cat',
            'CATALOG_TYPE': 'FITS_1.0', 'PARAMETERS_NAME': 'phot.param',
            'FILTER_NAME': 'default.conv', 'STARNNW_NAME': 'default.nnw',
            'DETECT_THRESH': detect_thresh, 'ANALYSIS_THRESH': detect_thresh,
            'DETECT_MINAREA': 5, 'DEBLEND_MINCONT': 0.001,
            'PHOT_APERTURES': ','.join(f'{d / pixscale:.3f}'
                                       for d in APERTURES),
            'BACK_SIZE': 128, 'BACK_FILTERSIZE': 3,
            'BACKPHOTO_TYPE': 'LOCAL', 'BACKPHOTO_THICK': 32,
            'SATUR_LEVEL': header.get('SATURATE', 1e30),
            'GAIN': header.get('GAIN', 0.0),
            'PIXEL_SCALE': pixscale, 'SEEING_FWHM': 1.0,
            'MAG_ZEROPOINT': 0.0, 'CHECKIMAGE_TYPE': 'NONE',
            'VERBOSE_TYPE': 'QUIET'}
        if weight is not None:
            (tmp / 'weight.fits').symlink_to(Path(weight).resolve())
            options.update(WEIGHT_TYPE='MAP_WEIGHT',
                           WEIGHT_IMAGE='weight.fits')
        cmd = [sex, 'image.fits']
        for key, value in options.items():
            cmd += ['-' + key, str(value)]
        run = subprocess.run(cmd, cwd=tmp, capture_output=True, text=True)
        if run.returncode != 0:
            raise RuntimeError(f'SExtractor failed on {mosaic}:\n'
                               + run.stderr[-1000:])
        with fits.open(tmp / 'phot.cat') as hdul:
            cat = Table(hdul[1].data)

    if weight is not None:
        cat['CORE_FLAG'] = _core_flags(
            fits.getdata(weight).astype(np.float32),
            cat['XWIN_IMAGE'] - 1, cat['YWIN_IMAGE'] - 1,
            half=int(np.ceil(1.0 / pixscale)))
    else:
        cat['CORE_FLAG'] = 0
    cat.meta.clear()
    cat.meta.update(MOSAIC=mosaic.name, PIXSCALE=pixscale)
    for key in ('NAXIS1', 'NAXIS2', 'FILTER', 'BUNIT', 'AIRMASS', 'MJD-OBS',
                'SATURATE', 'GAIN'):
        cat.meta[key] = header.get(key)
    return cat


def good_stars(cat, allow_blend=False, sat_frac=0.7):
    """Mask of clean, unsaturated, round sources of a `mosaic_photometry`
    catalog. `allow_blend` accepts SExtractor's neighbor and blend flags (1
    and 2), for stars known to be isolated from a deeper catalog."""
    saturate = cat.meta.get('SATURATE') or np.inf
    flags = cat['FLAGS'] & ~3 if allow_blend else cat['FLAGS']
    return np.asarray((flags == 0) & (cat['CORE_FLAG'] == 0) &
                      (cat['FLUX_MAX'] < sat_frac * saturate) &
                      (cat['ELONGATION'] < 1.3) &
                      (cat['FLUX_APER'] > 0).all(axis=1))


def match_reference(ref, cat, radius=0.6):
    """Match reference stars to the nearest source within `radius` arcsec.

    With ``pmra``/``pmdec`` columns (mas/yr), positions are first moved from
    ``ref.meta['EPOCH']`` (Julian year: 2017.5 for Gaia DR4, 2016.0 for DR3)
    to the ``MJD-OBS`` of the mosaic. A source matched by two reference
    stars is dropped. Returns (indices into `ref`, indices into `cat`).
    """
    ra, dec = _floats(ref['ra']), _floats(ref['dec'])
    mjd = cat.meta.get('MJD-OBS')
    if 'pmra' in ref.colnames and mjd is None:
        warnings.warn(f'{cat.meta.get("MOSAIC", "mosaic")}: no MJD-OBS; proper '
                      'motions of the reference stars are not applied',
                      LBCgoWarning)
    if 'pmra' in ref.colnames and mjd is not None:
        if 'EPOCH' not in ref.meta:
            raise ValueError("reference stars have proper motions but no "
                             "meta['EPOCH']")
        dt = Time(mjd, format='mjd').jyear - float(ref.meta['EPOCH'])
        ra = ra + (np.nan_to_num(_floats(ref['pmra'])) * dt * MAS_TO_DEG /
                   np.cos(np.radians(dec)))
        dec = dec + np.nan_to_num(_floats(ref['pmdec'])) * dt * MAS_TO_DEG
    if len(ref) == 0 or len(cat) == 0:
        return np.zeros(0, int), np.zeros(0, int)
    idx, sep, _ = SkyCoord(ra, dec, unit='deg').match_to_catalog_sky(
        SkyCoord(cat['ALPHA_J2000'], cat['DELTA_J2000'], unit='deg'))
    near = np.nonzero(sep < radius * u.arcsec)[0]
    unique = np.bincount(idx[near], minlength=len(cat))[idx[near]] == 1
    return near[unique], idx[near][unique]


def aperture_correction(cat, stars, aperture):
    """Magnitude to ADD to aperture magnitudes to reach `APERTURE_TOTAL`.

    Negative: the larger aperture holds more flux, so the star is brighter.

    Parameters
    ----------
    cat : Table
        From `mosaic_photometry`.
    stars : array of bool
        Clean, isolated point sources to use; those with S/N > 200 in the
        aperture are taken, or the 10 best if there are fewer.
    aperture : int
        Index into `APERTURES` of the aperture to correct.

    Returns
    -------
    dict
        ``value``, ``error`` (of the median), ``n``, and ``growth``, the
        correction for each of the `APERTURES`.
    """
    flux = _floats(cat['FLUX_APER'])[stars]
    snr = flux[:, aperture] / _floats(cat['FLUXERR_APER'])[stars][:, aperture]
    bright = snr > 200
    if bright.sum() < 10:
        bright = np.zeros(len(snr), bool)
        bright[np.argsort(snr)[-10:]] = True
    if bright.sum() < 3:
        raise ValueError('too few stars for an aperture correction')
    dm = -2.5 * np.log10(flux[bright][:, -1:] / flux[bright])
    _, median, std = sigma_clipped_stats(dm, sigma=3, axis=0)
    n = int(bright.sum())
    return dict(value=float(median[aperture]), n=n, growth=median,
                error=float(1.25 * std[aperture] / np.sqrt(n)))


# ---------------------------------------------------------------------------
# Fits
# ---------------------------------------------------------------------------

def fit_zeropoint(dm, color, err, color0=0.0, color_term=None, clip=3.0,
                  nboot=300, seed=0, e_color=0.0, cov=0.0):
    """Clipped weighted fit of dm = ZP + c (color - color0).

    Parameters
    ----------
    dm : array
        Reference minus instrumental magnitude.
    color, err : array
        Color of the star; error of `dm` (floored at 0.01 mag).
    color0 : float, optional
        Pivot color.
    color_term : float or None, optional
        Fix c to this value. None: fit it.
    clip : float, optional
        Clip at this many robust standard deviations. Default: 3
    e_color, cov : array or float, optional
        Error of `color`, and its covariance with `dm`. The band calibrated
        is usually also in the color, so its catalog error moves both, which
        would bias c toward +1 or -1. Their expected contribution is taken
        out of the sums of the fit (BCES; Akritas & Bershady 1996, ApJ 470,
        706), which needs no model of the intrinsic scatter.

    Returns
    -------
    dict
        ``zp``, ``e_zp``, ``c``, ``e_c`` (errors from `nboot` bootstrap
        samples; ``e_c`` is 0 if c is fixed), ``rms`` (robust), ``n``,
        ``keep`` and ``resid``.
    """
    dm, x = np.asarray(dm, float), np.asarray(color, float) - color0
    w = 1 / np.clip(np.asarray(err, float), 0.01, None)
    fixed = color_term is not None
    A = np.ones((len(dm), 1)) if fixed else np.column_stack(
        [np.ones(len(dm)), x])
    y = dm - color_term * x if fixed else dm
    finite = np.isfinite(dm) & np.isfinite(x) & np.isfinite(w)

    var_x = np.broadcast_to(np.square(e_color), x.shape)
    cov = np.broadcast_to(cov, x.shape)

    def solve(i):
        W = w[i]**2
        if fixed:
            return np.array([np.average(y[i], weights=W)])
        xm, ym = np.average(x[i], weights=W), np.average(y[i], weights=W)
        sxx = np.average((x[i] - xm)**2, weights=W)
        sxy = np.average((x[i] - xm) * (y[i] - ym), weights=W)
        # Floor: if the spread in color is all noise, c is undetermined, which
        # must give a large bootstrap error, not a division by zero
        true_sxx = max(sxx - np.average(var_x[i], weights=W), 0.05 * sxx,
                       1e-12)
        c = (sxy - np.average(cov[i], weights=W)) / true_sxx
        return np.array([ym - c * xm, c])

    if finite.sum() < 3:
        raise ValueError('too few stars for a zero point')
    keep = finite.copy()
    for _ in range(20):
        coeff = solve(np.nonzero(keep)[0])
        resid = y - A @ coeff
        sigma = _mad(resid[keep])
        new = finite & (np.abs(resid) < clip * max(sigma, 0.005))
        if new.sum() < 3 or np.array_equal(new, keep):
            break
        keep = new
    rng = np.random.default_rng(seed)
    used = np.nonzero(keep)[0]
    boot = np.array([solve(rng.choice(used, used.size))
                     for _ in range(nboot)]).std(axis=0)
    return dict(zp=float(coeff[0]), e_zp=float(boot[0]),
                c=float(color_term if fixed else coeff[1]),
                e_c=0.0 if fixed else float(boot[1]),
                rms=float(sigma), n=int(keep.sum()), keep=keep, resid=resid)


def fit_illumination(resid, x, y, clip=3.0):
    """Quadratic surface through zero-point residuals, for diagnosis.

    `x`, `y` in arcmin from the mosaic center. The surface has zero mean over
    the stars. Returns a dict: ``rms`` of the surface over the stars,
    ``range`` (2-98%), ``scatter`` of the stars about it, and ``coeffs`` and
    ``means`` of the terms x, y, x^2, xy, y^2.
    """
    P = np.column_stack([x, y, x**2, x * y, y**2])
    keep = np.isfinite(resid)
    for _ in range(10):
        means = P[keep].mean(axis=0)
        A = np.column_stack([np.ones(len(P)), P - means])
        b = np.linalg.lstsq(A[keep], resid[keep], rcond=None)[0]
        left = resid - A @ b
        sigma = _mad(left[keep])
        new = np.isfinite(resid) & (np.abs(left) < clip * max(sigma, 0.005))
        if np.array_equal(new, keep):
            break
        keep = new
    surface = ((P - means) @ b[1:])[keep]
    lo, hi = np.percentile(surface, [2, 98])
    return dict(rms=float(surface.std()), range=(float(lo), float(hi)),
                scatter=float(sigma), coeffs=b[1:], means=means)


def measure_zeropoint(mosaic, reference, system=None, color_term=None,
                      e_color_term=None, catalog=None):
    """Zero point of a mosaic from reference stars.

    Parameters
    ----------
    mosaic : str or Path
        Mosaic written by `go_swarp`. Only read.
    reference : Table
        Isolated, non-variable stars: ``ra``, ``dec`` [deg], one column per
        band (e.g. ``g``, ``r``) in the system asked for, optionally
        ``e_<band>`` and ``pmra``/``pmdec`` (then meta ``EPOCH``, see
        `match_reference`). Meta ``NAME`` is recorded as ``PHOTREF``.
    system : {'SDSS', 'JKC'} or None, optional
        System of the reference magnitudes. Default: see `band_info`.
    color_term, e_color_term : float, optional
        Color term to use when it can't be fitted, i.e. with fewer than
        `MIN_STARS_COLOR` stars, or an error above `MAX_E_COLOR_TERM`
        because their colors are too similar. None: 0, and the zero point is
        marked provisional. Without an error, `DEFAULT_E_COLOR_TERM` is
        assumed.
    catalog : Table or None, optional
        `mosaic_photometry` of the mosaic, if already made.

    Returns
    -------
    dict or None
        The `band_info`; ``zp``, ``e_zp`` (total: fit, aperture correction,
        color term if not fitted, and structure across the field), ``e_zp_stat``
        (bootstrap only), ``c``, ``e_c``, ``rms``, ``n``; ``ab_offset`` and
        ``zp_ab``; ``provisional``; ``apcor`` (`aperture_correction`),
        ``aperture`` [arcsec] and ``fwhm`` [arcsec]; ``illumination``
        (`fit_illumination`, or None); ``stars``, the table of stars.
        None, with a warning, if fewer than `MIN_STARS` stars are usable.
    """
    cat = mosaic_photometry(mosaic) if catalog is None else catalog
    name = cat.meta['MOSAIC']
    info = band_info(cat.meta['FILTER'], system)
    band, (c1, c2), color0 = info['band'], info['color'], info['color0']
    missing = [b for b in dict.fromkeys((band, c1, c2))
               if b not in reference.colnames]
    if missing:
        raise ValueError(f'{name}: the reference stars have no column '
                         f'{", ".join(missing)}; {info["filter"]} in the '
                         f'{info["system"]} system needs {band} and the color '
                         f'{c1}-{c2}')
    if color_term is not None and e_color_term is None:
        warnings.warn(f'{name}: color_term given without e_color_term; '
                      f'{DEFAULT_E_COLOR_TERM} is assumed if it is used',
                      LBCgoWarning)
    if color_term is None or e_color_term is None:
        e_color_term = DEFAULT_E_COLOR_TERM

    ri, ci = match_reference(reference, cat)
    R, C = reference[ri], cat[ci]
    mag = _floats(R[band])
    color = _floats(R[c1]) - _floats(R[c2])
    e_mag, e_c1, e_c2 = (
        _floats(R[f'e_{b}']) if f'e_{b}' in R.colnames else np.zeros(len(R))
        for b in (band, c1, c2))
    use = (good_stars(C, allow_blend=True) & np.isfinite(mag) &
           np.isfinite(color) & (e_mag < MAX_E_REFERENCE) &
           (e_c1 < MAX_E_REFERENCE) & (e_c2 < MAX_E_REFERENCE))

    def too_few(n):
        warnings.warn(f'{name}: only {n} usable reference star(s) from '
                      f'{reference.meta.get("NAME", "the table given")} '
                      f'(at least {MIN_STARS} needed); no zero point',
                      LBCgoWarning)

    if use.sum() < MIN_STARS:
        return too_few(int(use.sum()))

    # Measure in the aperture nearest 3 x FWHM, corrected to the total one
    fwhm = float(np.median(C['FWHM_IMAGE'][use])) * cat.meta['PIXSCALE']
    aper = int(np.argmin(np.abs(APERTURES - 3 * fwhm)))
    flux = _floats(C['FLUX_APER'])[:, aper]
    e_inst = 1.0857 * _floats(C['FLUXERR_APER'])[:, aper] / flux
    use &= e_inst < 0.02
    if use.sum() < MIN_STARS:
        return too_few(int(use.sum()))
    apcor = aperture_correction(C, use, aper)
    m_inst = -2.5 * np.log10(flux[use]) + apcor['value']

    dm, color, err = mag[use] - m_inst, color[use], np.hypot(e_inst, e_mag)[use]
    # Catalog errors of the color, and their covariance with dm, as the band
    # calibrated is usually also in the color. Assumes independent bands.
    e_color = np.hypot(e_c1, e_c2)[use]
    cov = ((int(band == c1) - int(band == c2)) * e_mag**2)[use]
    free = use.sum() >= MIN_STARS_COLOR
    if free:
        fit = fit_zeropoint(dm, color, err, color0, e_color=e_color, cov=cov)
        free = fit['e_c'] < MAX_E_COLOR_TERM
    if not free:
        fit = fit_zeropoint(dm, color, err, color0, color_term or 0.0)
    if fit['n'] < MIN_STARS:
        return too_few(fit['n'])
    keep = fit['keep']

    # A wrong fixed color term shifts ZP by c times the mean color offset
    e_fixed = 0.0
    if not free:
        fit['e_c'] = float(e_color_term)
        e_fixed = abs(np.mean(color[keep]) - color0) * fit['e_c']

    x = (_floats(C['XWIN_IMAGE'])[use] - cat.meta['NAXIS1'] / 2)
    y = (_floats(C['YWIN_IMAGE'])[use] - cat.meta['NAXIS2'] / 2)
    x, y = (v * cat.meta['PIXSCALE'] / 60 for v in (x, y))
    # From all stars: clipping about one zero point would cut the pattern
    illumination = (fit_illumination(fit['resid'], x, y)
                    if use.sum() >= MIN_STARS_SURFACE else None)
    structure = illumination['rms'] if illumination else DEFAULT_STRUCTURE

    stars = Table(dict(ra=_floats(R['ra'])[use], dec=_floats(R['dec'])[use],
                       x=x, y=y, mag=mag[use], color=color, m_inst=m_inst,
                       err=err, resid=fit['resid'], used=keep))
    offset = AB_OFFSETS[info['system']][band]
    return dict(info, mosaic=name, zp=fit['zp'], e_zp_stat=fit['e_zp'],
                e_zp=float(np.sqrt(fit['e_zp']**2 + apcor['error']**2 +
                                   e_fixed**2 + structure**2)),
                c=fit['c'], e_c=fit['e_c'], rms=fit['rms'], n=fit['n'],
                ab_offset=offset, zp_ab=fit['zp'] + offset,
                provisional=bool(fit['n'] < MIN_STARS_COLOR or
                                 (not free and color_term is None)),
                apcor=apcor, aperture=float(APERTURES[aper]), fwhm=fwhm,
                illumination=illumination, stars=stars,
                reference=str(reference.meta.get('NAME', 'unknown')))


def calibrate_mosaic(mosaic, system=None, color_term=None, e_color_term=None,
                     references=None, cache_dir=None, verbose=True):
    """Zero point of a mosaic from the best reference catalog of its field.

    Fits every catalog and adopts the first, in the order GSPC, PS1, SDSS
    (SDSS first for u), whose zero point is not provisional; failing that,
    the one with most stars. The others are the check: their rms difference
    from the adopted zero point goes into its error.

    Parameters
    ----------
    mosaic : str or Path
        Mosaic written by `go_swarp`. Only read; see `write_photometry`.
    system, color_term, e_color_term
        See `measure_zeropoint`.
    references : dict or None, optional
        Reference tables by catalog name, as from
        `photref.reference_catalogs`. Default: query them.
    cache_dir : str or Path or None, optional
        Where to keep the catalogs. Default: the directory of the mosaic.
    verbose : bool, optional

    Returns
    -------
    dict or None
        The adopted `measure_zeropoint` result, plus ``references``, a Table
        with a row per catalog, and ``e_reference``, the error [mag] due to
        the choice of catalog (included in ``e_zp``). A u or U zero point
        from GSPC alone is provisional. None if no catalog gives one.
    """
    mosaic = Path(mosaic)
    info = band_info(fits.getheader(mosaic)['FILTER'], system)
    band = info['band']
    if references is None:
        center, radius = photref.mosaic_footprint(mosaic)
        references = photref.reference_catalogs(
            center, radius, info['system'], verbose=verbose,
            cache_dir=mosaic.parent if cache_dir is None else cache_dir)
    order = ['SDSS', 'GSPC', 'PS1'] if band == 'u' else ['GSPC', 'PS1', 'SDSS']
    order = [n for n in order if n in references] + \
        [n for n in references if n not in order]
    order = [n for n in order
             if {band, *info['color']} <= set(references[n].colnames)]
    if not order:
        warnings.warn(f'{mosaic.name}: no reference catalog; no zero point',
                      LBCgoWarning)
        return None

    cat = mosaic_photometry(mosaic)
    results = {}
    for name in order:
        res = measure_zeropoint(mosaic, references[name], info['system'],
                                color_term, e_color_term, catalog=cat)
        if res is not None:
            results[name] = res
    if not results:
        return None
    firm = [n for n in results if not results[n]['provisional']]
    adopted = firm[0] if firm else max(results, key=lambda n: results[n]['n'])
    out = results[adopted]

    # PS1 in the JKC system is fitted to GSPC, so the two are one reference
    def source(name):
        return 'GSPC' if name == 'PS1' and info['system'] == 'JKC' else name

    diff = [results[n]['zp'] - out['zp'] for n in firm
            if source(n) != source(adopted)]
    out['e_reference'] = float(
        np.sqrt(np.mean(np.square(diff))) if diff else
        DEFAULT_REFERENCE.get(band, DEFAULT_REFERENCE_OTHER))
    out['e_zp'] = float(np.hypot(out['e_zp'], out['e_reference']))
    if band in 'uU' and adopted == 'GSPC' and not diff:
        out['provisional'] = True

    table = Table(rows=[dict(
        catalog=r['reference'], adopted=n == adopted, n=r['n'], zp=r['zp'],
        e_zp_stat=r['e_zp_stat'], c=r['c'], e_c=r['e_c'], rms=r['rms'],
        provisional=r['provisional']) for n, r in results.items()])
    for column in ('zp', 'e_zp_stat', 'c', 'e_c', 'rms'):
        table[column].format = '.4f'
    out['references'] = table
    if verbose:
        print(f'{mosaic.name}: {band} zero point {out["zp"]:.3f} +- '
              f'{out["e_zp"]:.3f} ({info["system"]}), {out["zp_ab"]:.3f} (AB)'
              + ('  PROVISIONAL' if out['provisional'] else ''))
        table.pprint(max_width=-1)
    return out


def write_photometry(mosaic, result):
    """Write a zero point into the header of a mosaic.

    `result` is from `calibrate_mosaic` or `measure_zeropoint`.

    Replaces the keywords of an earlier calibration; the pixels are not
    changed. If `result` is None (no zero point), nothing is written, with a
    warning that says whether an earlier zero point remains.
    """
    if result is None:
        old = fits.getheader(mosaic).get('PHOTZP')
        warnings.warn(f'{Path(mosaic).name}: no zero point to write; ' + (
            'the header has none' if old is None else
            f'the earlier PHOTZP = {old} stays in the header'), LBCgoWarning)
        return
    r = result
    cards = [
        ('PHOTZP', round(r['zp'], 4), 'm=-2.5log(F)+ZP+CTRM*(col-COL0)'),
        ('PHOTZPER', round(r['e_zp'], 4), '[mag] error of PHOTZP, with systematics'),
        ('PHOTZPAB', round(r['zp_ab'], 4), 'as PHOTZP, for AB magnitudes'),
        ('PHOTABOF', r['ab_offset'], '[mag] PHOTZPAB - PHOTZP'),
        ('PHOTCTRM', round(r['c'], 4), 'color term'),
        ('PHOTCTER', round(r['e_c'], 4), 'error of the color term'),
        ('PHOTCOL', '-'.join(r['color']), 'color, in the PHOTSYS system'),
        ('PHOTCOL0', r['color0'], '[mag] pivot color'),
        ('PHOTBAND', r['band'], 'standard band'),
        ('PHOTSYS', SYSTEM_NAMES[r['system']], 'system of PHOTZP and PHOTCOL'),
        ('PHOTAPER', float(APERTURE_TOTAL), '[arcsec] aperture diameter of F'),
        ('PHOTREF', r['reference'], 'reference stars'),
        ('PHOTPROV', r['provisional'], 'T = provisional zero point'),
        ('PHOTNSTR', r['n'], 'number of reference stars'),
        ('PHOTRMS', round(r['rms'], 4), '[mag] star-to-star rms'),
    ]
    with fits.open(mosaic, mode='update') as hdul:
        header = hdul[0].header
        for key, value, comment in cards:
            header[key] = (value, comment)
