"""Gaia DR3 astrometric reference catalog for SCAMP.

SCAMP's built-in catalog client queries VizieR's ``/viz-bin/`` interface,
which no longer answers (HTTP 404 as of 2026-11). This module queries Gaia
DR3 itself with an ADQL cone: the ESA Gaia archive (``astroquery.gaia``)
first, then TAP mirrors (GAVO Heidelberg, IRSA, NOIRLab) if it is down. It
caches the result next to the data and writes it as a FITS-LDAC reference
catalog that SCAMP reads with ``ASTREF_CATALOG FILE``.

SCAMP (2.15.0) ignores the proper-motion and ``OBSDATE`` columns of a FILE
reference catalog: setting ``OBSDATE`` to 1916 or multiplying the proper
motions by 100 left the solution unchanged to every printed digit (J1619+3342
i-band, 2026-11-30). So the positions are propagated here, linearly from
J2016.0 to one reference epoch, by default the mean epoch of the fields
(``MJD-OBS`` of the chips). For fields spread over Δt years the residual
error is at most |pm| × Δt / 2.

Plan: ``docs/planning/registration_migration_plan.md`` section 6.3.1.
"""

import os
import warnings

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
from .exceptions import LBCgoWarning
from astropy.wcs import WCS

__all__ = ['GAIA_EPOCH', 'footprint_from_chips', 'cache_covers',
           'query_gaia_dr3',
           'select_reference_stars', 'propagate_to_epoch',
           'mean_field_epoch', 'write_scamp_refcat', 'build_scamp_refcat']

GAIA_EPOCH = 2016.0
MAS_TO_DEG = 1.0 / 3.6e6

GAIA_COLUMNS = ['source_id', 'ra', 'dec', 'ra_error', 'dec_error',
                'pmra', 'pmdec', 'pmra_error', 'pmdec_error', 'parallax',
                'phot_g_mean_mag', 'phot_g_mean_flux_over_error', 'ruwe',
                'astrometric_params_solved']


def footprint_from_chips(chip_files, margin=1.0 * u.arcmin):
    """Center and radius of a cone covering all chips (with `margin`).

    Uses the corners of each chip's image extension (extension 1 if present,
    else the primary) and its header WCS.
    """
    corners = []
    for fl in chip_files:
        with fits.open(fl) as hdul:
            hdu = hdul[1] if len(hdul) > 1 else hdul[0]
            ny, nx = hdu.data.shape
            wcs = WCS(hdu.header)
        x = np.array([0, nx - 1, nx - 1, 0], dtype=float)
        y = np.array([0, 0, ny - 1, ny - 1], dtype=float)
        corners.append(wcs.pixel_to_world(x, y))
    allc = SkyCoord([c for cs in corners for c in cs])
    # Mean direction on the unit sphere (safe across RA = 0)
    xyz = allc.cartesian.xyz.value.mean(axis=1)
    center = SkyCoord(x=xyz[0], y=xyz[1], z=xyz[2],
                      representation_type='cartesian',
                      frame='icrs').represent_as('spherical')
    center = SkyCoord(center.lon, center.lat, frame='icrs')
    radius = allc.separation(center).max() + margin
    return center, radius.to(u.deg)


# Gaia DR3 services, tried in order. 'ESA' is the Gaia archive through
# astroquery.gaia; the others are TAP mirrors (pyvo) with the same column
# names: name -> (TAP URL, table).
GAIA_TAP_MIRRORS = {
    'GAVO': ('https://dc.zah.uni-heidelberg.de/tap', 'gaia.dr3lite'),
    'IRSA': ('https://irsa.ipac.caltech.edu/TAP', 'gaia_dr3_source'),
    'NOIRLab': ('https://datalab.noirlab.edu/tap', 'gaia_dr3.gaia_source'),
}
GAIA_SERVICES = ('ESA', 'GAVO', 'IRSA', 'NOIRLab')
MAXREC = 2000000


def _cone_adql(table, center, radius):
    return ("SELECT {cols} FROM {table} WHERE 1 = CONTAINS("
            "POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.7f}, {dec:.7f}, "
            "{rad:.7f}))").format(cols=', '.join(GAIA_COLUMNS), table=table,
                                  ra=center.ra.deg, dec=center.dec.deg,
                                  rad=u.Quantity(radius, u.deg).value)


def _query_service(service, center, radius):
    """Run the cone query on one service; return an astropy Table."""
    if service == 'ESA':
        from astroquery.gaia import Gaia
        job = Gaia.launch_job_async(_cone_adql('gaiadr3.gaia_source',
                                               center, radius))
        return Table(job.get_results(), masked=True)
    import pyvo
    url, table = GAIA_TAP_MIRRORS[service]
    result = pyvo.dal.TAPService(url).run_sync(
        _cone_adql(table, center, radius), maxrec=MAXREC)
    # A truncated result would silently drop reference stars
    if str(getattr(result, 'query_status', 'OK')).upper() == 'OVERFLOW':
        raise RuntimeError('{0} result truncated at {1} rows'.format(
            service, len(result)))
    return Table(result.to_table(), masked=True)


def cache_covers(meta, center, radius):
    """True if the cone recorded in a cached catalog's `meta` (``CEN_RA``,
    ``CEN_DEC``, ``RADIUS`` in deg) contains the cone (`center`, `radius`).
    False if the cone is not recorded."""
    try:
        c0 = SkyCoord(float(meta['CEN_RA']), float(meta['CEN_DEC']),
                      unit='deg')
        r0 = float(meta['RADIUS'])
    except (KeyError, TypeError, ValueError):
        return False
    need = center.separation(c0).deg + u.Quantity(radius, u.deg).value
    return need <= r0 + 1e-9


# A cached cone and a new one are merged into their enclosing cone only if
# that is at most this many times the larger of the two (same target).
CACHE_MAX_GROWTH = 1.5


def enclosing_cone(center1, radius1, center2, radius2):
    """Smallest cone containing both cones (centers SkyCoord, radii in deg
    or angle Quantities); returns (center, radius in deg)."""
    r1 = u.Quantity(radius1, u.deg).to_value(u.deg)
    r2 = u.Quantity(radius2, u.deg).to_value(u.deg)
    d = center1.separation(center2).deg
    if d + r2 <= r1:
        return center1, r1 * u.deg
    if d + r1 <= r2:
        return center2, r2 * u.deg
    radius = 0.5 * (d + r1 + r2)
    center = center1.directional_offset_by(
        center1.position_angle(center2), (radius - r1) * u.deg)
    return SkyCoord(center.ra, center.dec, frame='icrs'), radius * u.deg


def query_gaia_dr3(center, radius, cache_file=None, services=GAIA_SERVICES,
                   cache_slack=0.0 * u.deg, verbose=True):
    """Gaia DR3 sources within `radius` of `center` (ADQL cone).

    Tries each of `services` in turn ('ESA' = the ESA Gaia archive, then the
    TAP mirrors in `GAIA_TAP_MIRRORS`) and uses the first that answers;
    the service is recorded as ``SERVICE`` in the table meta. If
    `cache_file` exists and its cone (``CEN_RA``, ``CEN_DEC``, ``RADIUS``
    in its meta) contains the requested one, it is read instead of
    querying; otherwise (no cache, a cache for a smaller or different area,
    or one without the cone recorded) the query is run and the result
    written to `cache_file`. `cache_slack` shrinks the cone that the cache
    must contain (e.g. part of a safety margin already added to `radius`).

    A cache that does not cover the field is replaced by a new query. If
    the cached and requested cones overlap closely (their enclosing cone is
    at most `CACHE_MAX_GROWTH` times the larger of the two), the enclosing
    cone is queried, so a cache shared by the bands of one target only
    grows instead of alternating between their footprints; otherwise only
    the requested cone is queried.
    """
    if cache_file is not None and os.path.exists(cache_file):
        cached = Table.read(cache_file)
        if cache_covers(cached.meta, center,
                        u.Quantity(radius, u.deg) - u.Quantity(cache_slack, u.deg)):
            if verbose:
                print('Reading cached Gaia DR3 catalog {0}'.format(cache_file))
            return cached
        try:
            r_cached = float(cached.meta['RADIUS'])
            c_union, r_union = enclosing_cone(
                SkyCoord(float(cached.meta['CEN_RA']),
                         float(cached.meta['CEN_DEC']), unit='deg'),
                r_cached, center, radius)
            larger = max(r_cached, u.Quantity(radius, u.deg).to_value(u.deg))
            if r_union.to_value(u.deg) <= CACHE_MAX_GROWTH * larger:
                center, radius = c_union, r_union
        except (KeyError, TypeError, ValueError):
            pass   # cone not recorded: query the requested one only
        if verbose:
            print('Cached Gaia DR3 catalog {0} does not cover this field; '
                  'querying again'.format(cache_file))

    rad = u.Quantity(radius, u.deg).value
    errors = []
    for service in services:
        if verbose:
            print('Querying Gaia DR3 ({0}) within {1:.3f} deg of {2}'.format(
                service, rad, center.to_string('hmsdms')))
        try:
            table = _query_service(service, center, radius)
        except Exception as err:   # service down, maintenance page, ...
            errors.append('{0}: {1}: {2}'.format(service, type(err).__name__,
                                                 str(err)[:200]))
            if verbose:
                print('  failed ({0}); trying the next service'.format(
                    type(err).__name__))
            continue
        table.meta.update({'QUERY': 'Gaia DR3 cone', 'SERVICE': service,
                           'CEN_RA': center.ra.deg,
                           'CEN_DEC': center.dec.deg, 'RADIUS': rad})
        if verbose:
            print('  {0} Gaia DR3 sources from {1}'.format(len(table),
                                                          service))
        if cache_file is not None:
            table.write(cache_file, overwrite=True)
        return table
    raise RuntimeError('No Gaia DR3 service answered:\n  ' +
                       '\n  '.join(errors))


def select_reference_stars(table, ruwe_max=1.4, solved=(31, 95),
                           gmag_range=(None, None)):
    """Apply the reference-star cuts of plan section 6.3.1.

    Keeps 5- and 6-parameter solutions (``astrometric_params_solved`` in
    `solved`: these have proper motions) with ``ruwe < ruwe_max`` and finite
    astrometry, optionally within `gmag_range` in G.
    """
    def filled(col, fill=np.nan):
        c = table[col]
        return np.asarray(c.filled(fill) if hasattr(c, 'filled') else c,
                          dtype=float)

    keep = np.isin(filled('astrometric_params_solved', -1), solved)
    keep &= filled('ruwe') < ruwe_max
    for col in ('ra', 'dec', 'pmra', 'pmdec', 'ra_error', 'dec_error',
                'pmra_error', 'pmdec_error', 'phot_g_mean_mag'):
        keep &= np.isfinite(filled(col))
    gmin, gmax = gmag_range
    g = filled('phot_g_mean_mag')
    if gmin is not None:
        keep &= g >= gmin
    if gmax is not None:
        keep &= g <= gmax
    return table[keep]


def propagate_to_epoch(table, epoch, from_epoch=GAIA_EPOCH):
    """Copy of `table` with positions moved linearly to `epoch` (Julian yr).

    ``ra += pmra * dt / cos(dec)``, ``dec += pmdec * dt`` (Gaia ``pmra``
    includes cos(dec)); ``ra_error``/``dec_error`` (mas) gain the
    proper-motion errors times ``|dt|`` in quadrature. Linear motion is
    accurate to well under a mas for |dt| of a few decades at the proper
    motions of field stars.
    """
    out = table.copy()
    dt = float(epoch) - float(from_epoch)

    def col(name):
        c = table[name]
        return np.asarray(c.filled(np.nan) if hasattr(c, 'filled') else c,
                          dtype=float)

    dec = col('dec')
    out['dec'] = dec + col('pmdec') * dt * MAS_TO_DEG
    out['ra'] = (col('ra') + col('pmra') * dt * MAS_TO_DEG /
                 np.cos(np.deg2rad(dec))) % 360.0
    out['ra_error'] = np.hypot(col('ra_error'), col('pmra_error') * dt)
    out['dec_error'] = np.hypot(col('dec_error'), col('pmdec_error') * dt)
    out.meta['EPOCH'] = float(epoch)
    return out


def mean_field_epoch(chip_files):
    """Mean epoch (Julian yr) of the chips' ``MJD-OBS`` and the largest
    distance of a field from it (yr); (None, None) if any epoch is missing
    or implausible (see `LBCgo.lbcregister.check_field_epochs`)."""
    from .lbcregister import check_field_epochs, field_epochs
    if check_field_epochs(chip_files):
        return None, None
    years = Time(np.array(list(field_epochs(chip_files).values())),
                 format='mjd').jyear
    mean = float(np.mean(years))
    return mean, float(np.max(np.abs(years - mean)))


def _ldac_imhead(cards):
    """LDAC_IMHEAD HDU holding `cards` (80-character card images).

    The string is exactly 80 x N characters, so no padding is written (an
    astropy round trip pads with NULs, which crashes SCAMP).
    """
    text = ''.join(c.ljust(80)[:80] for c in cards) + 'END'.ljust(80)
    col = fits.Column(name='Field Header Card', format='%dA' % len(text),
                      array=np.array([text]))
    return fits.BinTableHDU.from_columns([col], name='LDAC_IMHEAD')


def write_scamp_refcat(table, filename, epoch=GAIA_EPOCH):
    """Write Gaia sources as a FITS-LDAC reference catalog for SCAMP.

    Column names are SCAMP's ``ASTREF*_KEYS`` defaults: ``X_WORLD``,
    ``Y_WORLD`` and ``ERRA/ERRB/ERRTHETA_WORLD`` in degrees,
    ``PMALPHA_J2000``/``PMDELTA_J2000`` (+ ``ERR``) in mas/yr (Gaia's
    pmra includes cos(dec)), ``MAG``/``MAGERR`` (Gaia G) and ``OBSDATE``
    (epoch of the positions, Julian year; informational, since SCAMP does
    not use it) and ``FLAGS`` (0).
    """
    def col(name):
        c = table[name]
        return np.asarray(c.filled(np.nan) if hasattr(c, 'filled') else c,
                          dtype=float)

    n = len(table)
    era = col('ra_error') * MAS_TO_DEG
    edec = col('dec_error') * MAS_TO_DEG
    foe = col('phot_g_mean_flux_over_error')
    with np.errstate(divide='ignore', invalid='ignore'):
        magerr = np.where(foe > 0, 2.5 / np.log(10) / foe, 0.01)
    columns = [
        fits.Column(name='X_WORLD', format='D', unit='deg', array=col('ra')),
        fits.Column(name='Y_WORLD', format='D', unit='deg', array=col('dec')),
        fits.Column(name='ERRA_WORLD', format='E', unit='deg',
                    array=np.maximum(era, edec)),
        fits.Column(name='ERRB_WORLD', format='E', unit='deg',
                    array=np.minimum(era, edec)),
        fits.Column(name='ERRTHETA_WORLD', format='E', unit='deg',
                    array=np.where(era >= edec, 90.0, 0.0)),
        fits.Column(name='PMALPHA_J2000', format='E', unit='mas/yr',
                    array=col('pmra')),
        fits.Column(name='PMDELTA_J2000', format='E', unit='mas/yr',
                    array=col('pmdec')),
        fits.Column(name='PMALPHAERR_J2000', format='E', unit='mas/yr',
                    array=col('pmra_error')),
        fits.Column(name='PMDELTAERR_J2000', format='E', unit='mas/yr',
                    array=col('pmdec_error')),
        fits.Column(name='MAG', format='E', unit='mag',
                    array=col('phot_g_mean_mag')),
        fits.Column(name='MAGERR', format='E', unit='mag', array=magerr),
        fits.Column(name='OBSDATE', format='D', unit='yr',
                    array=np.full(n, float(epoch))),
        fits.Column(name='FLAGS', format='I', array=np.zeros(n, np.int16)),
    ]
    objects = fits.BinTableHDU.from_columns(columns, name='LDAC_OBJECTS')
    imhead = _ldac_imhead([
        fits.Card('COMMENT', 'Gaia DR3 reference catalog written by LBCgo').image,
        fits.Card('EPOCH', float(epoch), 'Epoch of positions (Julian yr)').image,
    ])
    primary = fits.PrimaryHDU()
    primary.header['REFEPOCH'] = (float(epoch), '[yr] epoch of the positions')
    primary.header['REFSERV'] = (str(table.meta.get('SERVICE', 'unknown')),
                                 'Gaia DR3 service queried')
    primary.header['NREF'] = (n, 'Number of reference stars')
    fits.HDUList([primary, imhead, objects]).writeto(filename, overwrite=True)
    _space_pad_imhead(filename)
    return filename


def _space_pad_imhead(filename):
    """Turn the NULs astropy writes for trailing blanks in the LDAC_IMHEAD
    cards back into spaces (NUL-padded cards crash SCAMP)."""
    with fits.open(filename) as hdul:
        info = hdul.fileinfo(1)
        nbytes = hdul[1].header['NAXIS1'] * hdul[1].header['NAXIS2']
    with open(filename, 'r+b') as fh:
        fh.seek(info['datLoc'])
        block = fh.read(nbytes)
        fh.seek(info['datLoc'])
        fh.write(block.replace(b'\x00', b' '))


def build_scamp_refcat(chip_files, directory, basename='refcat_gaiadr3',
                       margin=1.0 * u.arcmin, ruwe_max=1.4,
                       gmag_range=(None, None), epoch='auto', cache_dir=None,
                       verbose=True):
    """Query (or reuse) Gaia DR3 for the chips' footprint and write the
    SCAMP reference catalog ``<directory>/<basename>.ldac``.

    Positions are propagated to `epoch` (Julian yr): ``'auto'`` (default) is
    the mean ``MJD-OBS`` of the chips, falling back to J2016.0 with a
    warning if any epoch is missing or implausible; None keeps J2016.0.
    The raw query result is cached as ``<cache_dir>/<basename>.fits``
    (`cache_dir` defaults to `directory`; `go_register` uses the target
    directory, so all bands of a target share one query); delete it to
    re-query. The LDAC catalog stays in `directory`, since its epoch is that
    of these chips. Returns the path of the LDAC catalog.
    """
    center, radius = footprint_from_chips(chip_files, margin=margin)
    cache = os.path.join(cache_dir if cache_dir is not None else directory,
                         basename + '.fits')
    # Reuse a cached catalog if it covers the chips with at least half the
    # safety margin (a re-run with one exposure fewer shifts the cone by a
    # few arcsec but needs no new stars).
    table = query_gaia_dr3(center, radius, cache_file=cache,
                           cache_slack=0.5 * u.Quantity(margin, u.deg),
                           verbose=verbose)
    refs = select_reference_stars(table, ruwe_max=ruwe_max,
                                  gmag_range=gmag_range)
    if verbose:
        print('  {0} of {1} sources kept as reference stars (RUWE < {2}, '
              '5/6-parameter solutions)'.format(len(refs), len(table),
                                                ruwe_max))
    if len(refs) == 0:
        raise RuntimeError('No Gaia DR3 reference stars in the footprint.')

    if epoch == 'auto':
        epoch, spread = mean_field_epoch(chip_files)
        if epoch is None:
            warnings.warn('Missing or implausible MJD-OBS in the chips: '
                          'reference positions left at J{0:.1f} (no '
                          'proper-motion propagation).'.format(GAIA_EPOCH),
                          LBCgoWarning)
        elif verbose:
            pm = np.hypot(np.asarray(refs['pmra'], float),
                          np.asarray(refs['pmdec'], float))
            print('  Propagating to J{0:.3f} (fields within {1:.2f} yr; '
                  'residual <= {2:.0f} mas for the median star, {3:.0f} '
                  'mas for the 99th percentile)'.format(
                      epoch, spread, np.median(pm) * spread,
                      np.percentile(pm, 99) * spread))
    if epoch is not None:
        refs = propagate_to_epoch(refs, epoch)
    return write_scamp_refcat(refs, os.path.join(directory,
                                                 basename + '.ldac'),
                              epoch=GAIA_EPOCH if epoch is None else epoch)
