"""Photometric reference stars for `LBCgo.photcal`.

Three catalogs, each as a table with ``ra``, ``dec`` [deg], one column per
band with its error (``g``, ``e_g``) and ``ok`` (usable star):

- `query_gspc`: Gaia synthetic photometry (GSPC; Gaia Collaboration,
  Montegriffo et al. 2023), in SDSS u, g, r, i, z and Johnson-Kron-Cousins
  U, B, V, R, I. DR4 reaches ~1 mag fainter than DR3, so it overlaps better
  with the unsaturated stars of LBC exposures; DR3 is the fallback.
- `query_ps1`: Pan-STARRS1 DR2 mean PSF magnitudes (MAST).
- `query_sdss`: SDSS DR17 PSF magnitudes (SkyServer); empty where SDSS did
  not observe.

`reference_catalogs` queries them, brings them to one magnitude system, and
keeps isolated stars, with Gaia positions and proper motions.

Only the ESA archive is known to serve the GSPC table: the TAP mirrors used
by `LBCgo.refcat` do not list it (2026-12). It fails intermittently, hence
the retries and the cache.
"""

import time
import warnings
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import ascii as astropy_ascii
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS, FITSFixedWarning

from .exceptions import LBCgoWarning
from .refcat import (CACHE_MAX_GROWTH, GAIA_EPOCH, cache_covers,
                     enclosing_cone, query_gaia_dr3)

__all__ = ['mosaic_footprint', 'query_gspc', 'query_ps1', 'query_sdss',
           'ps1_to_sdss', 'ps1_to_jkc', 'isolated_stars',
           'reference_catalogs']

SDSS_BANDS, JKC_BANDS, PS1_BANDS = 'ugriz', 'UBVRI', 'griz'

SDSS_URL = ('https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/'
            'SqlSearch')
PS1_URL = 'https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv'
PS1_MAXROWS = 100000
# The ESA archive cuts anonymous synchronous results at this many rows
GAIA_SYNC_ROWS = 2000
RETRY_WAITS = (2, 4, 8, 16)      # s between attempts (web services: 3)

# Brightest usable magnitudes (saturation)
SDSS_BRIGHT, PS1_BRIGHT = 14.5, 15.0
# g-r of the stars used: the linear color terms and the PS1 transformations
# hold for normal F-K stars, not for M dwarfs
GR_RANGE = (0.2, 1.3)

# Tonry et al. (2012, ApJ 750, 99), Table 6: m_PS1 - m_SDSS =
# A0 + A1 x + A2 x^2, x = (g-r)_SDSS
TONRY = {'g': (-0.011, -0.125, -0.015), 'r': (0.001, -0.006, -0.002),
         'i': (0.004, -0.014, 0.001), 'z': (-0.013, 0.040, -0.001)}
# JKC band -> PS1 band it is fitted to, and PS1 color (and range) of the
# quadratic. I needs r-i: g-r levels off for red stars, which left errors up
# to 0.07 mag at V-I > 1.75 and a wrong I color term (NGC 891).
PS1_JKC = {'B': ('g', 'gr', GR_RANGE), 'V': ('r', 'gr', GR_RANGE),
           'R': ('r', 'ri', (0.05, 0.9)), 'I': ('i', 'ri', (0.05, 0.9))}


def _floats(values):
    return np.array(np.ma.filled(np.ma.asarray(values, dtype=float), np.nan))


def mosaic_footprint(mosaic, margin=1 * u.arcmin):
    """Center (SkyCoord) and radius (Quantity) of a cone holding a mosaic."""
    header = fits.getheader(mosaic)
    nx, ny = header['NAXIS1'], header['NAXIS2']
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', FITSFixedWarning)
        wcs = WCS(header).celestial
    center = wcs.pixel_to_world((nx - 1) / 2, (ny - 1) / 2).icrs
    corners = wcs.pixel_to_world([0, nx - 1, 0, nx - 1],
                                 [0, 0, ny - 1, ny - 1]).icrs
    return center, (center.separation(corners).max() + margin).to(u.deg)


# ---------------------------------------------------------------------------
# Queries
# ---------------------------------------------------------------------------

def _cached(name, run, center, radius, cache_dir, verbose,
            cache_slack=0 * u.deg):
    """``run(center, radius)``, kept in ``<cache_dir>/<name>.ecsv``.

    The cache is used if its cone holds the one asked for, less `cache_slack`
    (part of a margin already in `radius`). If not, a cone
    holding both is queried (when that isn't much larger), so that the bands
    of a target don't replace each other's cache.
    """
    if cache_dir is None:
        return run(center, radius)
    cache = Path(cache_dir) / f'{name}.ecsv'
    if cache.exists():
        old = Table.read(cache)
        if cache_covers(old.meta, center, radius - cache_slack):
            return old
        try:
            r0 = float(old.meta['RADIUS'])
            c, r = enclosing_cone(SkyCoord(old.meta['CEN_RA'],
                                           old.meta['CEN_DEC'], unit='deg'),
                                  r0, center, radius)
            if r.to_value(u.deg) <= CACHE_MAX_GROWTH * max(
                    r0, radius.to_value(u.deg)):
                center, radius = c, r
        except (KeyError, TypeError, ValueError):
            pass        # cone not recorded
    if verbose:
        print(f'Querying {name} within {radius.to_value(u.deg):.3f} deg of '
              f'{center.to_string("hmsdms", precision=1)}')
    table = run(center, radius)
    table.meta.update(CEN_RA=float(center.ra.deg),
                      CEN_DEC=float(center.dec.deg),
                      RADIUS=float(radius.to_value(u.deg)))
    table.write(cache, overwrite=True)
    return table


def _gaia_sync(adql):
    import pyvo
    result = pyvo.dal.TAPService(
        'https://gea.esac.esa.int/tap-server/tap').run_sync(adql)
    table = Table(result.to_table(), masked=True)
    if len(table) >= GAIA_SYNC_ROWS or \
            str(getattr(result, 'query_status', 'OK')).upper() == 'OVERFLOW':
        raise RuntimeError('synchronous result truncated')
    return table


def _gaia_async(adql):
    from astroquery.gaia import Gaia
    return Table(Gaia.launch_job_async(adql).get_results(), masked=True)


def _gaia_query(adql):
    """Run a query at the ESA archive, which often fails for a while (HTTP
    500, 503): alternate its asynchronous and synchronous services."""
    errors = []
    for wait in RETRY_WAITS + (None,):
        for service in (_gaia_async, _gaia_sync):
            try:
                return service(adql)
            except Exception as err:
                errors.append(f'{type(err).__name__}: {str(err).strip()[:80]}')
        if wait is not None:
            time.sleep(wait)
    raise RuntimeError('the ESA Gaia archive did not answer: ' +
                       '; '.join(dict.fromkeys(errors)))


def query_gspc(center, radius, release='DR4', cache_dir=None, verbose=True,
               cache_slack=0 * u.deg):
    """Gaia synthetic photometry (GSPC) in SDSS and JKC bands.

    Magnitudes without the catalog's quality flag are NaN; ``ok`` excludes
    variables. `release`: 'DR4' or 'DR3'.
    """
    columns = {f'{b.lower()}_{s}': b for s, bands in
               (('sdss', SDSS_BANDS), ('jkc', JKC_BANDS)) for b in bands}
    schema = f'gaia{release.lower()}'

    def run(center, radius):
        select = ', '.join(f's.{c}_{q}' for c in columns
                           for q in ('mag', 'flag', 'flux', 'flux_error'))
        t = _gaia_query(
            f'SELECT g.ra, g.dec, g.phot_variable_flag, {select} '
            f'FROM {schema}.gaia_source AS g '
            f'JOIN {schema}.synthetic_photometry_gspc AS s USING (source_id) '
            f'WHERE 1 = CONTAINS(POINT(g.ra, g.dec), CIRCLE('
            f'{center.ra.deg:.7f}, {center.dec.deg:.7f}, '
            f'{radius.to_value(u.deg):.7f}))')
        out = Table(dict(ra=_floats(t['ra']), dec=_floats(t['dec'])))
        for c, band in columns.items():
            good = np.ma.filled(t[f'{c}_flag'], 0) == 1
            out[band] = np.where(good, _floats(t[f'{c}_mag']), np.nan)
            out[f'e_{band}'] = 1.0857 * (_floats(t[f'{c}_flux_error']) /
                                         _floats(t[f'{c}_flux']))
        variable = np.ma.filled(np.ma.asarray(t['phot_variable_flag']), '')
        out['ok'] = np.array([str(v) != 'VARIABLE' for v in variable], bool)
        out.meta['NAME'] = f'Gaia {release} GSPC'
        return out

    return _cached(f'photref_gspc_{release.lower()}', run, center, radius,
                   cache_dir, verbose, cache_slack)


def _get_csv(url, params):
    """CSV answer of a web service as a Table; None if it has no rows."""
    import requests
    for wait in RETRY_WAITS[:3] + (None,):
        try:
            answer = requests.get(url, params=params, timeout=120)
            answer.raise_for_status()
            break
        except requests.RequestException:       # often a passing HTTP 500
            if wait is None:
                raise
            time.sleep(wait)
    lines = [line for line in answer.text.splitlines()
             if line.strip() and not line.startswith('#')]
    if len(lines) < 2:
        return None
    return astropy_ascii.read(lines, format='csv')


def _empty(bands):
    names = ['ra', 'dec'] + [p + b for b in bands for p in ('', 'e_')]
    return Table({n: np.zeros(0) for n in names} | {'ok': np.zeros(0, bool)})


def query_ps1(center, radius, cache_dir=None, verbose=True,
              cache_slack=0 * u.deg):
    """Pan-STARRS1 DR2 mean PSF magnitudes, in the PS1 system (g, r, i, z).

    ``ok``: unsaturated and point-like (PSF - Kron magnitude in i between
    -0.2 and 0; stars lie near -0.09).
    """
    def run(center, radius):
        columns = ['raMean', 'decMean', 'iMeanKronMag'] + [
            f'{b}MeanPSFMag{s}' for b in PS1_BANDS for s in ('', 'Err')]
        t = _get_csv(PS1_URL, {
            'ra': center.ra.deg, 'dec': center.dec.deg,
            'radius': radius.to_value(u.deg), 'nDetections.gt': 4,
            'columns': '[' + ','.join(columns) + ']',
            'pagesize': PS1_MAXROWS})
        if t is None:
            out = _empty(PS1_BANDS)
        else:
            if len(t) >= PS1_MAXROWS:
                raise RuntimeError(f'PS1 result truncated at {len(t)} rows')
            for c in columns[2:]:           # missing: -999
                v = _floats(t[c])
                t[c] = np.where(v < -900, np.nan, v)
            out = Table(dict(ra=_floats(t['raMean']),
                             dec=_floats(t['decMean'])))
            for b in PS1_BANDS:
                out[b] = t[f'{b}MeanPSFMag']
                out[f'e_{b}'] = t[f'{b}MeanPSFMagErr']
            extended = _floats(out['i']) - _floats(t['iMeanKronMag'])
            out['ok'] = ((extended > -0.2) & (extended < 0) &
                         (np.fmin.reduce([out[b] for b in 'gri']) >
                          PS1_BRIGHT))
        out.meta['NAME'] = 'Pan-STARRS1 DR2'
        return out

    return _cached('photref_ps1', run, center, radius, cache_dir, verbose,
                   cache_slack)


def query_sdss(center, radius, cache_dir=None, verbose=True,
               cache_slack=0 * u.deg):
    """SDSS DR17 PSF magnitudes of stars (u, g, r, i, z), as published.

    ``ok``: ``clean`` photometry, not saturated. Empty outside SDSS.
    """
    def run(center, radius):
        mags = ', '.join(f's.psfMag_{b}, s.psfMagErr_{b}' for b in SDSS_BANDS)
        t = _get_csv(SDSS_URL, {'format': 'csv', 'cmd': (
            f'SELECT s.ra, s.dec, s.clean, {mags} FROM fGetNearbyObjEq('
            f'{center.ra.deg:.6f}, {center.dec.deg:.6f}, '
            f'{radius.to_value(u.arcmin):.4f}) n '
            'JOIN Star s ON s.objID = n.objID WHERE s.psfMag_r < 22')})
        if t is None:
            out = _empty(SDSS_BANDS)
        else:
            out = Table(dict(ra=_floats(t['ra']), dec=_floats(t['dec'])))
            for b in SDSS_BANDS:
                m, e = (_floats(t[f'psfMag{s}_{b}']) for s in ('', 'Err'))
                bad = (m < 0) | (e < 0)     # missing: -9999
                out[b] = np.where(bad, np.nan, m)
                out[f'e_{b}'] = np.where(bad, np.nan, e)
            out['ok'] = (np.asarray(t['clean']) == 1) & (
                np.asarray(out['r']) > SDSS_BRIGHT)
        out.meta['NAME'] = 'SDSS DR17'
        return out

    return _cached('photref_sdss', run, center, radius, cache_dir, verbose,
                   cache_slack)


# ---------------------------------------------------------------------------
# One magnitude system
# ---------------------------------------------------------------------------

def ps1_to_sdss(ps1):
    """PS1 magnitudes on the SDSS system (Tonry et al. 2012, Table 6)."""
    out = ps1.copy()
    x = _floats(ps1['g']) - _floats(ps1['r'])
    for _ in range(10):         # the relations are in terms of SDSS g-r
        for b, a in TONRY.items():
            out[b] = _floats(ps1[b]) - (a[0] + a[1] * x + a[2] * x**2)
        x = _floats(out['g']) - _floats(out['r'])
    return out


def ps1_to_jkc(ps1, gspc, min_stars=30):
    """JKC B, V, R, I of PS1 stars, from a relation fitted in the field.

    Quadratics in a PS1 color (`PS1_JKC`) are fitted to the stars also in
    `gspc`, so the result extends GSPC to fainter stars but is not
    independent of it. Stars outside the color range fitted get NaN.
    """
    out = ps1.copy()
    idx, sep, _ = SkyCoord(gspc['ra'], gspc['dec'], unit='deg'
                           ).match_to_catalog_sky(
        SkyCoord(ps1['ra'], ps1['dec'], unit='deg'))
    pair = (sep < 0.6 * u.arcsec) & np.asarray(gspc['ok']) & \
        np.asarray(ps1['ok'])[idx]
    for band, (b, (c1, c2), (lo, hi)) in PS1_JKC.items():
        color = _floats(ps1[c1]) - _floats(ps1[c2])
        color[~((color > lo) & (color < hi))] = np.nan
        x = color[idx]
        dm = _floats(gspc[band]) - _floats(ps1[b])[idx]
        usable = pair & np.isfinite(dm) & np.isfinite(x)
        keep = usable
        for _ in range(10):
            if keep.sum() < min_stars:
                raise ValueError(f'only {keep.sum()} stars in common to '
                                 f'transform PS1 to {band}')
            coeff = np.polyfit(x[keep], dm[keep], 2)
            resid = dm - np.polyval(coeff, x)
            rms = 1.4826 * np.median(np.abs(resid[keep] -
                                            np.median(resid[keep])))
            new = usable & (np.abs(resid) < 3 * max(rms, 0.005))
            if np.array_equal(new, keep):
                break
            keep = new
        out[band] = _floats(ps1[b]) + np.polyval(coeff, color)
        out[f'e_{band}'] = _floats(ps1[f'e_{b}'])
    return out


def isolated_stars(table, gaia, radius=6.0, dmag=3.0, ruwe_max=1.4):
    """The usable stars of a reference catalog, with Gaia astrometry.

    Keeps ``ok`` rows with exactly one Gaia source within 1" (RUWE below
    `ruwe_max`), and no other within `radius` arcsec that is less than `dmag`
    mag fainter. Positions and proper motions become those of Gaia DR3, with
    meta ``EPOCH``.
    """
    table = table[np.asarray(table['ok'], bool)]
    if len(table) == 0:
        return table
    stars = SkyCoord(_floats(table['ra']), _floats(table['dec']), unit='deg')
    sources = SkyCoord(_floats(gaia['ra']), _floats(gaia['dec']), unit='deg')
    gmag = _floats(gaia['phot_g_mean_mag'])
    i, j, sep, _ = sources.search_around_sky(stars, radius * u.arcsec)
    own = sep.arcsec < 1.0
    n_own = np.bincount(i[own], minlength=len(table))
    match = np.full(len(table), -1)
    match[i[own]] = j[own]
    other = ~own & (match[i] >= 0)
    bright = gmag[j[other]] < gmag[match[i[other]]] + dmag
    n_blend = np.bincount(i[other][bright], minlength=len(table))
    keep = (n_own == 1) & (n_blend == 0)
    keep[keep] = _floats(gaia['ruwe'])[match[keep]] < ruwe_max
    out = table[keep]
    for c in ('ra', 'dec', 'pmra', 'pmdec'):
        out[c] = _floats(gaia[c])[match[keep]]
    out.meta['EPOCH'] = GAIA_EPOCH
    return out


def reference_catalogs(center, radius, system='SDSS', cache_dir=None,
                       verbose=True, cache_slack=0 * u.deg):
    """Reference stars of a field in one magnitude system.

    Parameters
    ----------
    center : SkyCoord
    radius : Quantity
        Cone, e.g. from `mosaic_footprint`.
    system : {'SDSS', 'JKC'}
    cache_dir : str or Path or None, optional
        Directory for the query results (``photref_*.ecsv``, and the
        ``refcat_gaiadr3.fits`` that `go_register` also uses); None: no cache.
    verbose : bool, optional
    cache_slack : Quantity, optional
        Use a cached catalog if its cone holds the one asked for less this
        much, i.e. part of a margin already in `radius`. Default: 0

    Returns
    -------
    dict
        ``{'GSPC': Table, 'PS1': Table, 'SDSS': Table}``, less those that
        could not be had (with a warning) or are empty. In the JKC system
        there is no SDSS, and PS1 is tied to GSPC.
    """
    if system not in ('SDSS', 'JKC'):
        raise ValueError(f"system must be 'SDSS' or 'JKC', not {system!r}")
    args = dict(center=center, radius=radius, cache_dir=cache_dir,
                verbose=verbose, cache_slack=cache_slack)

    def attempt(what, function, *a, **k):
        try:
            return function(*a, **k)
        except Exception as err:
            warnings.warn(f'{what}: {type(err).__name__}: {err}',
                          LBCgoWarning)
            return None

    # Without Gaia, blends can't be recognized
    gaia = query_gaia_dr3(
        center, radius, verbose=verbose, cache_slack=cache_slack,
        cache_file=None if cache_dir is None
        else str(Path(cache_dir) / 'refcat_gaiadr3.fits'))

    found = {}
    for release in ('DR4', 'DR3'):
        gspc = attempt(f'Gaia {release} synthetic photometry not used',
                       query_gspc, release=release, **args)
        if gspc is not None and len(gspc):
            found['GSPC'] = gspc
            break
    ps1 = attempt('Pan-STARRS1 not used', query_ps1, **args)
    if ps1 is not None and len(ps1):
        if system == 'SDSS':
            found['PS1'] = ps1_to_sdss(ps1)
        elif 'GSPC' in found:
            ps1 = attempt('Pan-STARRS1 not used', ps1_to_jkc, ps1,
                          found['GSPC'])
            if ps1 is not None:
                found['PS1'] = ps1
    if system == 'SDSS':
        sdss = attempt('SDSS not used', query_sdss, **args)
        if sdss is not None and len(sdss):
            found['SDSS'] = sdss

    out = {}
    for name, table in found.items():
        gr = _floats(table['g']) - _floats(table['r'])
        table = isolated_stars(
            table[(gr > GR_RANGE[0]) & (gr < GR_RANGE[1])], gaia)
        if len(table):
            out[name] = table
            if verbose:
                print(f'  {table.meta["NAME"]}: {len(table)} usable stars')
    return out
