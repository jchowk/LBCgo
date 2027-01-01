"""
Tests for photref.py (photometric reference catalogs) and for the choice of
catalog in photcal.calibrate_mosaic. Offline: the web services are replaced
by functions that return answers in the format of the real ones.

A live test of all services runs only with LBCGO_NETWORK_TESTS=1.
"""

import os

import numpy as np
import pytest
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import MaskedColumn, Table

from LBCgo import photcal, photref
from LBCgo.exceptions import LBCgoWarning
from test_photcal import CTERM, ZP, closure, make_mosaic, needs_sex

CENTER, RADIUS = SkyCoord(259.27, 28.265, unit='deg'), 0.1 * u.deg


class _Answer:
    def __init__(self, text):
        self.text = text

    def raise_for_status(self):
        pass


@pytest.fixture
def web(monkeypatch):
    """Make requests.get return web['text']; web['calls'] lists the calls."""
    import requests
    state = dict(text='', calls=[])

    def get(url, params=None, timeout=None):
        state['calls'].append((url, params))
        return _Answer(state['text'])

    monkeypatch.setattr(requests, 'get', get)
    return state


# ---------------------------------------------------------------------------
# Queries
# ---------------------------------------------------------------------------

SDSS_COLS = 'ra,dec,clean,' + ','.join(
    f'psfMag_{b},psfMagErr_{b}' for b in 'ugriz')


def test_query_sdss(web):
    web['text'] = (f'#Table1\n{SDSS_COLS}\n'
                   '259.2,28.2,1,19,.03,18,.01,17.5,.01,17.3,.01,17.2,.02\n'
                   '259.3,28.3,0,19,.03,18,.01,17.5,.01,17.3,.01,17.2,.02\n'
                   '259.3,28.2,1,16,.03,15,.01,14.0,.01,13.9,.01,13.8,.02\n'
                   '259.1,28.2,1,-9999,-9999,18,.01,17.5,.01,17.3,.01,17,.1\n')
    t = photref.query_sdss(CENTER, RADIUS)
    assert list(t['ok']) == [True, False, False, True]   # unclean, saturated
    assert t['g'][0] == 18 and t['e_u'][0] == 0.03
    assert np.isnan(t['u'][3]) and np.isnan(t['e_u'][3])
    assert '6.0000' in web['calls'][0][1]['cmd']         # radius in arcmin


def test_query_sdss_outside_survey(web):
    web['text'] = f'#Table1\n{SDSS_COLS}\n'
    t = photref.query_sdss(CENTER, RADIUS)
    assert len(t) == 0 and 'e_z' in t.colnames


def _ps1_text(rows):
    cols = 'raMean,decMean,iMeanKronMag,' + ','.join(
        f'{b}MeanPSFMag,{b}MeanPSFMagErr' for b in 'griz')
    return cols + '\r\n' + ''.join(
        ','.join(map(str, r)) + '\r\n' for r in rows)


def test_query_ps1(web):
    good = [18.0, .01, 17.5, .01, 17.3, .01, 17.2, .01]
    web['text'] = _ps1_text([
        [259.2, 28.2, 17.39] + good,
        [259.2, 28.3, 16.80] + good,                      # extended
        [259.3, 28.2, 17.39, -999, -999] + good[2:],      # no g
        [259.3, 28.3, 14.49, 15.5, .01, 14.8, .01, 14.4, .01, 14.2, .01]])
    t = photref.query_ps1(CENTER, RADIUS)
    assert list(t['ok']) == [True, False, True, False]
    assert np.isnan(t['g'][2])


def test_web_query_retries(web, monkeypatch):
    import requests
    waits = []
    monkeypatch.setattr(photref.time, 'sleep', waits.append)
    web['text'] = f'#Table1\n{SDSS_COLS}\n'
    good = requests.get

    def flaky(*a, **k):
        if len(waits) < 2:
            raise requests.HTTPError('500')
        return good(*a, **k)

    monkeypatch.setattr(requests, 'get', flaky)
    assert len(photref.query_sdss(CENTER, RADIUS)) == 0 and len(waits) == 2

    def dead(*a, **k):
        raise requests.HTTPError('500')

    monkeypatch.setattr(requests, 'get', dead)
    with pytest.raises(requests.HTTPError):
        photref.query_sdss(CENTER, RADIUS)


def test_query_ps1_truncated(web, monkeypatch):
    monkeypatch.setattr(photref, 'PS1_MAXROWS', 2)
    web['text'] = _ps1_text([[259.2, 28.2] + [17.0] * 9] * 2)
    with pytest.raises(RuntimeError, match='truncated'):
        photref.query_ps1(CENTER, RADIUS)


def _gspc_answer(n=3):
    t = Table(dict(ra=np.full(n, 259.2), dec=28.2 + 0.01 * np.arange(n)))
    t['phot_variable_flag'] = MaskedColumn(
        ['VARIABLE'] + ['NOT_AVAILABLE'] * (n - 1))
    for s, bands in (('sdss', 'ugriz'), ('jkc', 'ubvri')):
        for b in bands:
            t[f'{b}_{s}_mag'] = 17.0 if s == 'sdss' else 16.5
            t[f'{b}_{s}_flag'] = [1] * (n - 1) + [0]
            t[f'{b}_{s}_flux'], t[f'{b}_{s}_flux_error'] = 1.0, 0.01
    return t


def test_query_gspc(monkeypatch):
    queries = []
    monkeypatch.setattr(photref, '_gaia_query',
                        lambda q: queries.append(q) or _gspc_answer())
    t = photref.query_gspc(CENTER, RADIUS, 'DR3')
    assert 'gaiadr3.synthetic_photometry_gspc' in queries[0]
    assert t.meta['NAME'] == 'Gaia DR3 GSPC'
    assert list(t['ok']) == [False, True, True]          # variable
    assert (t['r'][1], t['R'][1]) == (17.0, 16.5)        # two systems
    assert np.isnan(t['g'][2])                           # flagged
    assert t['e_g'][0] == pytest.approx(0.010857)


def test_gaia_query_retries(monkeypatch):
    calls = []

    def flaky(q):
        calls.append(q)
        if len(calls) < 4:
            raise OSError('503')
        return 'answer'

    monkeypatch.setattr(photref, '_gaia_async', flaky)
    monkeypatch.setattr(photref, '_gaia_sync', flaky)
    monkeypatch.setattr(photref.time, 'sleep', lambda s: None)
    assert photref._gaia_query('q') == 'answer' and len(calls) == 4

    def dead(q):
        raise OSError('503')

    monkeypatch.setattr(photref, '_gaia_async', dead)
    monkeypatch.setattr(photref, '_gaia_sync', dead)
    with pytest.raises(RuntimeError, match='did not answer.*503'):
        photref._gaia_query('q')


def test_gaia_sync_refuses_truncated_result(monkeypatch):
    import pyvo

    class Service:
        def __init__(self, url):
            pass

        def run_sync(self, q):
            class Result:
                def to_table(self):
                    return Table(dict(a=np.zeros(photref.GAIA_SYNC_ROWS)))
            return Result()

    monkeypatch.setattr(pyvo.dal, 'TAPService', Service)
    with pytest.raises(RuntimeError, match='truncated'):
        photref._gaia_sync('q')


def test_cache(web, tmp_path):
    web['text'] = _ps1_text([[259.2, 28.2, 17.39, 18.0, .01, 17.5, .01, 17.3,
                              .01, 17.2, .01]])
    def query(center, radius):
        return photref.query_ps1(center, radius, tmp_path, verbose=False)
    first = query(CENTER, RADIUS)
    again = query(CENTER, RADIUS * 0.9)                  # inside: cached
    assert len(web['calls']) == 1 and again['g'][0] == first['g'][0]
    assert again.meta['NAME'] == first.meta['NAME'] and again['ok'][0]
    shifted = CENTER.directional_offset_by(0 * u.deg, 0.02 * u.deg)
    query(shifted, RADIUS)                               # not covered
    assert len(web['calls']) == 2
    query(CENTER, RADIUS)                    # the new cache holds both cones
    query(shifted, RADIUS)
    assert len(web['calls']) == 2


# ---------------------------------------------------------------------------
# Transformations and star selection
# ---------------------------------------------------------------------------

def test_ps1_to_sdss_inverts_tonry():
    gr = np.linspace(0.2, 1.3, 20)
    sdss = dict(g=18 + gr, r=np.full(20, 18.0), i=np.full(20, 17.8),
                z=np.full(20, 17.7))
    ps1 = Table({b: m + a[0] + a[1] * gr + a[2] * gr**2 for (b, m), a in
                 zip(sdss.items(), (photref.TONRY[b] for b in 'griz'))})
    out = photref.ps1_to_sdss(ps1)
    for b in 'griz':
        assert np.allclose(out[b], sdss[b], atol=1e-6)


def _ps1_and_gspc(n=200, seed=1):
    rng = np.random.default_rng(seed)
    ra, dec = 259 + rng.uniform(0, .3, n), 28 + rng.uniform(0, .3, n)
    gr, r = rng.uniform(0.25, 1.25, n), rng.uniform(16, 19, n)
    ps1 = Table(dict(ra=ra, dec=dec, g=r + gr, r=r, i=r - 0.3 * gr - 0.1 * gr**2,
                     z=r,
                     ok=np.ones(n, bool)))
    for b in 'griz':
        ps1[f'e_{b}'] = 0.01
    gspc = Table(dict(ra=ra, dec=dec, ok=np.ones(n, bool)))
    truth = dict(B=ps1['g'] + 0.1 + gr - 0.4 * gr**2, V=r + 0.45 * gr,
                 R=r - 0.2 - 0.3 * (r - ps1['i']),
                 I=ps1['i'] - 0.4 - 0.2 * (r - ps1['i']))
    for b, m in truth.items():
        gspc[b] = m + rng.normal(0, 0.01, n)
    return ps1, gspc, truth


def test_ps1_to_jkc():
    ps1, gspc, truth = _ps1_and_gspc()
    gspc['B'][:10] += 0.5                                # outliers
    gspc['V'][20:] = np.nan
    gspc['V'][20:120] = truth['V'][20:120]
    out = photref.ps1_to_jkc(ps1, gspc)
    for b, m in truth.items():      # quadratic fit to 100-200 stars, 0.01 mag
        ok = np.isfinite(out[b])        # NaN outside the colors fitted
        assert ok.sum() > 150 and np.max(np.abs(out[b] - m)[ok]) < 0.01
    with pytest.raises(ValueError, match='only 20 stars'):
        photref.ps1_to_jkc(ps1, gspc[:20])


def _gaia(rows):
    names = ('ra', 'dec', 'phot_g_mean_mag', 'ruwe', 'pmra', 'pmdec')
    return Table(rows=rows, names=names)


def test_isolated_stars():
    sec = 1 / 3600
    dec = 28.0 + 0.01 * np.arange(6)
    table = Table(dict(ra=np.full(6, 259.0), dec=dec,
                       ok=[True] * 5 + [False]))
    gaia = _gaia(
        [(259.0, d + 0.1 * sec, 17.0, 1.0, 5.0, -3.0) for d in dec] +
        [(259.0, dec[1] + 4 * sec, 19.0, 1.0, 0, 0),     # neighbor, 2 mag
         (259.0, dec[2] + 4 * sec, 20.5, 1.0, 0, 0),     # too faint to matter
         (259.0, dec[3] + 0.6 * sec, 18.0, 1.0, 0, 0)])  # two within 1"
    gaia['ruwe'][4] = 2.0
    out = photref.isolated_stars(table, gaia)
    assert np.allclose(out['dec'], dec[[0, 2]] + 0.1 * sec, atol=1e-9)
    assert list(out['pmra']) == [5.0, 5.0]
    assert out.meta['EPOCH'] == 2016.0


def _field(monkeypatch, gspc_error=(), sdss_rows=True):
    """Replace all queries by 200 consistent stars; `gspc_error`: releases
    that fail."""
    ps1, gspc, _ = _ps1_and_gspc()
    for b in 'gr':
        gspc[b] = ps1[b]
    gaia = _gaia([(a, d, 17.0, 1.0, 0.0, 0.0) for a, d in
                  zip(ps1['ra'], ps1['dec'])])

    def query_gspc(center, radius, release, **k):
        if release in gspc_error:
            raise RuntimeError('archive down')
        t = gspc.copy()
        t.meta['NAME'] = f'Gaia {release} GSPC'
        return t

    def named(t, name):
        t = t.copy()
        t.meta['NAME'] = name
        return lambda *a, **k: t

    monkeypatch.setattr(photref, 'query_gaia_dr3', lambda *a, **k: gaia)
    monkeypatch.setattr(photref, 'query_gspc', query_gspc)
    monkeypatch.setattr(photref, 'query_ps1', named(ps1, 'PS1'))
    monkeypatch.setattr(photref, 'query_sdss', named(
        ps1 if sdss_rows else ps1[:0], 'SDSS'))


def test_reference_catalogs(monkeypatch):
    _field(monkeypatch)
    refs = photref.reference_catalogs(CENTER, RADIUS, 'SDSS', verbose=False)
    assert list(refs) == ['GSPC', 'PS1', 'SDSS']
    assert refs['GSPC'].meta['NAME'] == 'Gaia DR4 GSPC'
    refs = photref.reference_catalogs(CENTER, RADIUS, 'JKC', verbose=False)
    assert list(refs) == ['GSPC', 'PS1'] and 'B' in refs['PS1'].colnames


def test_reference_catalogs_fallback(monkeypatch):
    _field(monkeypatch, gspc_error=('DR4',), sdss_rows=False)
    with pytest.warns(LBCgoWarning, match='DR4.*archive down'):
        refs = photref.reference_catalogs(CENTER, RADIUS, verbose=False)
    assert refs['GSPC'].meta['NAME'] == 'Gaia DR3 GSPC'
    assert 'SDSS' not in refs
    _field(monkeypatch, gspc_error=('DR4', 'DR3'))
    with pytest.warns(LBCgoWarning):        # PS1 -> JKC needs GSPC
        assert photref.reference_catalogs(CENTER, RADIUS, 'JKC',
                                          verbose=False) == {}


# ---------------------------------------------------------------------------
# calibrate_mosaic
# ---------------------------------------------------------------------------

def _references(ref, offsets):
    out = {}
    for name, dm in offsets.items():
        t = ref.copy()
        for b in 'gr':
            t[b] = t[b] + dm
        t.meta['NAME'] = name
        out[name] = t
    return out


@needs_sex
def test_calibrate_mosaic_adopts_first_and_adds_spread(tmp_path):
    path, ref = make_mosaic(tmp_path)
    refs = _references(ref, {'SDSS': 0.04, 'PS1': 0.03, 'GSPC': 0.0})
    r = photcal.calibrate_mosaic(path, references=refs, verbose=False)
    assert r['reference'] == 'GSPC' and not r['provisional']
    # rms of 0.03 and 0.04
    assert r['e_reference'] == pytest.approx(0.0354, abs=0.001)
    assert r['e_zp'] > r['e_reference']
    assert list(r['references']['adopted']) == [True, False, False]
    photcal.write_photometry(path, r)
    assert abs(closure(path, ref)) < 0.01


@needs_sex
def test_calibrate_mosaic_skips_provisional_reference(tmp_path):
    """Too few GSPC stars for a color term: PS1 is adopted."""
    path, ref = make_mosaic(tmp_path)
    refs = _references(ref, {'GSPC': 0.0, 'PS1': 0.0})
    refs['GSPC'] = refs['GSPC'][ref['true'] > 17.5][:20]
    r = photcal.calibrate_mosaic(path, references=refs, verbose=False)
    assert r['reference'] == 'PS1' and not r['provisional']
    assert r['c'] == pytest.approx(CTERM, abs=4 * r['e_c'])
    # The provisional fit doesn't count as a check
    assert r['e_reference'] == photcal.DEFAULT_REFERENCE_OTHER


@needs_sex
def test_pattern_from_larger_catalog(tmp_path):
    """The adopted catalog has too few stars for the pattern across the
    field: the largest one measures it, and the error includes it."""
    path, ref = make_mosaic(tmp_path, tilt=0.10)
    refs = _references(ref, {'GSPC': 0.0, 'PS1': 0.0, 'SDSS': 0.0})
    good = np.nonzero(ref['true'] > 17.5)[0]
    refs['GSPC'] = refs['GSPC'][good[:60]]
    refs['SDSS'] = refs['SDSS'][good[:130]]
    r = photcal.calibrate_mosaic(path, references=refs, verbose=False)
    pattern = r['illumination']
    assert r['reference'] == 'GSPC' and r['n'] <= 60
    assert pattern['reference'] == 'PS1' and pattern['n'] > 130
    assert pattern['rms'] == pytest.approx(0.029, abs=0.005)
    assert len(r['pattern_stars']) == pattern['n']
    e2 = (r['e_zp_stat']**2 + r['apcor']['error']**2 + pattern['rms']**2 +
          r['e_reference']**2)
    assert r['e_zp'] == pytest.approx(np.sqrt(e2), rel=1e-6)

    # The surface can be rebuilt from the table written by go_photcal
    meta = Table.read(photcal._write_table(path, r)).meta['pattern']
    s = r['pattern_stars']
    terms = np.column_stack([s['x'], s['y'], s['x']**2, s['x'] * s['y'],
                             s['y']**2])
    surface = (terms - meta['means']) @ np.array(meta['coeffs'])
    # Too bright on the left (tilt < 0 there): catalog - LBC > 0
    slope = np.polyfit(s['x'], surface, 1)[0]
    half = 1500 * 0.225 / 60 / 2
    assert slope == pytest.approx(-0.05 / half, rel=0.25)

    # No catalog large enough: the default stays
    del refs['PS1'], refs['SDSS']
    r = photcal.calibrate_mosaic(path, references=refs, verbose=False)
    assert r['illumination'] is None and r['e_zp'] > photcal.DEFAULT_STRUCTURE
    assert Table.read(photcal._write_table(path, r)).meta['pattern'] is None


@needs_sex
def test_calibrate_mosaic_u_band(tmp_path):
    """u: SDSS first; provisional from GSPC alone."""
    path, ref = make_mosaic(tmp_path, filter_name='SDT_Uspe')
    ref['u'], ref['e_u'] = ref['g'], ref['e_g']
    ref['g'] = ref['u'] - ref['true_color'] - 0.8        # pivot 1.4, not 0.6
    refs = _references(ref, {'GSPC': 0.0, 'SDSS': 0.0})
    r = photcal.calibrate_mosaic(path, references=refs, verbose=False)
    assert r['reference'] == 'SDSS' and not r['provisional']
    assert r['zp'] == pytest.approx(ZP, abs=0.01)
    assert r['zp_ab'] == pytest.approx(r['zp'] - 0.04)
    r = photcal.calibrate_mosaic(path, references={'GSPC': refs['GSPC']},
                                 verbose=False)
    assert r['provisional'] and r['e_reference'] == 0.03


def test_calibrate_mosaic_without_references(tmp_path):
    path, _ = make_mosaic(tmp_path)
    with pytest.warns(LBCgoWarning, match='no reference catalog'):
        assert photcal.calibrate_mosaic(path, references={},
                                        verbose=False) is None


def test_mosaic_footprint_covers_corners(tmp_path):
    path, _ = make_mosaic(tmp_path)
    center, radius = photref.mosaic_footprint(path)
    # 1500 px of 0.225": half diagonal 3.98', plus 1' margin
    assert radius.to_value(u.arcmin) == pytest.approx(4.98, abs=0.01)
    assert center.separation(CENTER).arcsec < 1


# ---------------------------------------------------------------------------
# Live services
# ---------------------------------------------------------------------------

@pytest.mark.skipif(not os.environ.get('LBCGO_NETWORK_TESTS'),
                    reason='set LBCGO_NETWORK_TESTS=1 to query the services')
def test_live_services():
    refs = photref.reference_catalogs(CENTER, RADIUS, 'SDSS', verbose=False)
    assert set(refs) == {'GSPC', 'PS1', 'SDSS'}
    a, b = refs['SDSS'], refs['PS1']
    i, sep, _ = SkyCoord(a['ra'], a['dec'], unit='deg').match_to_catalog_sky(
        SkyCoord(b['ra'], b['dec'], unit='deg'))
    d = (a['r'] - b['r'][i])[(sep < 0.5 * u.arcsec) & (a['r'] < 19)]
    assert len(d) > 20 and abs(np.median(d)) < 0.03
