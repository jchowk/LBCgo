"""
Tests for photcal.go_photcal and its use in go_register, lbcgo and the quick
look. Offline: photref.reference_catalogs is replaced by planted stars.
"""

import sys
from unittest.mock import patch

import numpy as np
import pytest
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table

from LBCgo import lbcproc, lbcregister, photcal, photref
from LBCgo import quicklook as ql
from LBCgo.exceptions import LBCgoWarning
from test_photcal import ZP, closure, make_mosaic, needs_sex
from test_photref import _ps1_text, web     # noqa: F401 (fixture)
from test_quicklook import lbcgo_stubbed    # noqa: F401 (fixture)


def small_mosaic(path, ra=259.27, filter_name='g-SLOAN', **cards):
    """Header-only stand-in with the footprint of a real mosaic (25')."""
    h = fits.Header()
    h['CTYPE1'], h['CTYPE2'] = 'RA---TAN', 'DEC--TAN'
    h['CRVAL1'], h['CRVAL2'] = ra, 28.265
    h['CRPIX1'] = h['CRPIX2'] = 5.5
    h['CD1_1'], h['CD2_2'] = -25 / 600, 25 / 600
    h['CD1_2'] = h['CD2_1'] = 0.0
    h['FILTER'] = filter_name
    h.update(cards)
    fits.writeto(path, np.ones((10, 10), np.float32), h)
    return path


@pytest.fixture
def stub(monkeypatch):
    """Replace the queries and the fit; returns the calls of each."""
    calls = dict(query=[], fit=[])

    def query(center, radius, system, **kw):
        calls['query'].append(dict(center=center, radius=radius,
                                   system=system, **kw))
        return {'GSPC': f'{system} stars'}

    def fit(mosaic, system, color_term=None, e_color_term=None,
            references=None, verbose=True):
        calls['fit'].append(dict(mosaic=mosaic.name, system=system,
                                 term=(color_term, e_color_term),
                                 references=references))
        return dict(zp=27.0)

    monkeypatch.setattr(photref, 'reference_catalogs', query)
    monkeypatch.setattr(photcal, 'calibrate_mosaic', fit)
    return calls


# ------------------------------------------------------------- go_photcal

@needs_sex
def test_go_photcal_writes_header_and_sidecars(tmp_path, monkeypatch):
    pytest.importorskip('matplotlib')
    directory = tmp_path / 'with space'
    directory.mkdir()
    path, ref = make_mosaic(directory)
    monkeypatch.setattr(photref, 'reference_catalogs',
                        lambda *a, **k: {'GSPC': ref})
    pixels = fits.getdata(path).copy()

    # write=False: nothing is touched
    before = path.read_bytes()
    files = sorted(directory.iterdir())
    out = photcal.go_photcal(path, write=False, verbose=False)
    assert out[str(path)]['zp'] == pytest.approx(ZP, abs=0.015)
    assert path.read_bytes() == before
    assert sorted(directory.iterdir()) == files

    out = photcal.go_photcal(path, verbose=False)[str(path)]
    assert abs(closure(path, ref)) < 0.01
    np.testing.assert_array_equal(fits.getdata(path), pixels)
    t = Table.read(directory / 'T.lbcb.g.mos.photcal.ecsv')
    assert len(t) == 1 and t['adopted'][0]
    assert t.meta['zp'] == fits.getval(path, 'PHOTZP')
    assert t.meta['apcor'] == pytest.approx(out['apcor']['value'], abs=1e-4)
    assert t.meta['apcor'] < 0
    pdf = directory / 'T.lbcb.g.mos.photcal.pdf'
    assert pdf.read_bytes().startswith(b'%PDF')


@needs_sex
def test_go_photcal_without_matplotlib(tmp_path, monkeypatch):
    path, ref = make_mosaic(tmp_path)
    monkeypatch.setattr(photref, 'reference_catalogs',
                        lambda *a, **k: {'GSPC': ref})
    monkeypatch.setitem(sys.modules, 'matplotlib', None)
    with pytest.warns(LBCgoWarning, match='matplotlib is not installed'):
        photcal.go_photcal([path], verbose=False)
    assert 'PHOTZP' in fits.getheader(path)
    assert (tmp_path / 'T.lbcb.g.mos.photcal.ecsv').exists()
    assert not (tmp_path / 'T.lbcb.g.mos.photcal.pdf').exists()


def test_go_photcal_one_query_per_field_and_system(tmp_path, stub):
    """Bands of a target share a query whose cone holds them all; another
    field and another system get their own."""
    a, b = tmp_path / 'A', tmp_path / 'B'
    a.mkdir(), b.mkdir()
    small_mosaic(a / 'A.g.mos.fits')
    small_mosaic(a / 'A.r.mos.fits', ra=259.30, filter_name='r-SLOAN')
    small_mosaic(a / 'A.V.mos.fits', filter_name='V-BESSEL')
    small_mosaic(b / 'B.g.mos.fits', ra=100.0)
    fits.writeto(a / 'A.g.mos.weight.fits', np.ones((10, 10)))   # not one
    out = photcal.go_photcal([a, b], write=False, verbose=False)
    assert len(out) == 4 and all(out.values())
    assert sorted((q['system'], q['cache_dir'].name)
                  for q in stub['query']) == [
        ('JKC', 'A'), ('SDSS', 'A'), ('SDSS', 'B')]
    for q in stub['query']:
        for path in q['cache_dir'].glob('*.mos.fits'):
            c, r = photref.mosaic_footprint(path)
            assert q['center'].separation(c) + r <= (
                q['radius'] - q['cache_slack'] + 1e-6 * u.deg)
    assert {f['mosaic']: f['references']['GSPC'] for f in stub['fit']} == {
        'A.g.mos.fits': 'SDSS stars', 'A.r.mos.fits': 'SDSS stars',
        'A.V.mos.fits': 'JKC stars', 'B.g.mos.fits': 'SDSS stars'}


def test_go_photcal_system_and_color_terms(tmp_path, stub):
    """`system` applies where there is a choice; the truncated FILTER of a
    mosaic finds the color term of the full name."""
    small_mosaic(tmp_path / 'T.U.mos.fits', filter_name='SDT_Uspe')
    small_mosaic(tmp_path / 'T.g.mos.fits')
    photcal.go_photcal(tmp_path, system='JKC', write=False, verbose=False,
                       color_terms={'SDT_Uspec': (0.05, 0.02)})
    got = {f['mosaic']: (f['system'], f['term']) for f in stub['fit']}
    assert got == {'T.U.mos.fits': ('JKC', (0.05, 0.02)),
                   'T.g.mos.fits': ('SDSS', (None, None))}
    with pytest.raises(ValueError, match='system must be'):
        photcal.go_photcal(tmp_path, system='AB')


def test_go_photcal_goes_on_after_failures(tmp_path, stub, monkeypatch):
    """A filter without a band, a missing file and a failed fit each warn;
    the other mosaics are calibrated."""
    small_mosaic(tmp_path / 'T.Y.mos.fits', filter_name='Y-FAN')
    small_mosaic(tmp_path / 'T.g.mos.fits')
    small_mosaic(tmp_path / 'T.r.mos.fits', filter_name='r-SLOAN')
    fit = photcal.calibrate_mosaic

    def sometimes(mosaic, *a, **k):
        if '.g.' in mosaic.name:
            raise RuntimeError('SExtractor broke')
        return fit(mosaic, *a, **k)
    monkeypatch.setattr(photcal, 'calibrate_mosaic', sometimes)
    names = ['T.Y.mos.fits', 'gone.mos.fits', 'T.g.mos.fits', 'T.r.mos.fits']
    with pytest.warns(LBCgoWarning) as record:
        out = photcal.go_photcal([tmp_path / n for n in names], write=False,
                                 verbose=False)
    text = '\n'.join(str(r.message) for r in record)
    for part in ("T.Y.mos.fits: no zero point: ValueError: no standard band",
                 'gone.mos.fits: no zero point: FileNotFoundError',
                 'T.g.mos.fits: no zero point: RuntimeError: SExtractor broke'):
        assert part in text
    assert [out[str(tmp_path / n)] is None for n in names] == [
        True, True, True, False]


def test_go_photcal_failed_query_is_not_repeated(tmp_path, monkeypatch):
    for band in 'gr':
        small_mosaic(tmp_path / f'T.{band}.mos.fits',
                     filter_name=f'{band}-SLOAN')
    calls = []

    def down(*a, **k):
        calls.append(1)
        raise RuntimeError('no Gaia')
    monkeypatch.setattr(photref, 'reference_catalogs', down)
    with pytest.warns(LBCgoWarning) as record:
        out = photcal.go_photcal(tmp_path, verbose=False)
    assert len(calls) == 1 and list(out.values()) == [None, None]
    text = [str(r.message) for r in record]
    assert any('T.g.mos.fits' in t and 'no Gaia' in t for t in text)
    assert any('T.r.mos.fits' in t for t in text)
    assert 'PHOTZP' not in fits.getheader(tmp_path / 'T.g.mos.fits')


def test_cache_slack(web, tmp_path):        # noqa: F811
    """A second footprint offset by less than the margin uses the cache."""
    web['text'] = _ps1_text([])
    center, radius = SkyCoord(259.27, 28.265, unit='deg'), 0.3 * u.deg
    near = center.directional_offset_by(0 * u.deg, 1.5 * u.arcmin)
    kw = dict(cache_dir=tmp_path, verbose=False)
    photref.query_ps1(center, radius, **kw)
    photref.query_ps1(near, radius, cache_slack=2 * u.arcmin, **kw)
    assert len(web['calls']) == 1
    photref.query_ps1(near, radius, cache_slack=1 * u.arcmin, **kw)
    assert len(web['calls']) == 2


# ------------------------------------------------- go_register and go_swarp

def test_go_register_calibrates_after_all_filters(tmp_path):
    dirs = [tmp_path / 'T' / f for f in ('g-SLOAN', 'r-SLOAN', 'i-SLOAN')]
    for d in dirs:
        d.mkdir(parents=True)
    made = ['g.mos.fits', 'r.mos.fits', None]       # i: all chips flagged
    kw = dict(do_sextractor=False, do_scamp=False, verbose=False)
    with patch('LBCgo.lbcregister.go_swarp', side_effect=made * 2) as swarp, \
            patch('LBCgo.lbcregister.go_photcal') as cal:
        out = lbcregister.go_register([str(d) for d in dirs], **kw)
        assert out == made[:2] and not cal.called       # off by default
        cal.side_effect = lambda *a, **k: swarp.call_count == 6 or 1 / 0
        lbcregister.go_register([str(d) for d in dirs], photcal=True,
                                photcal_args=dict(system='JKC'), **kw)
    cal.assert_called_once_with(made[:2], verbose=False, system='JKC')


def test_go_register_photcal_without_swarp_warns(tmp_path):
    with patch('LBCgo.lbcregister.go_photcal') as cal, \
            pytest.warns(LBCgoWarning, match='no effect with do_swarp=False'):
        lbcregister.go_register([str(tmp_path)], do_sextractor=False,
                                do_scamp=False, do_swarp=False, photcal=True,
                                verbose=False)
    assert not cal.called


def test_go_swarp_returns_mosaic_and_drops_stale_photcal(tmp_path):
    from test_register import _fake_swarp, _mosaic_inputs
    files = _mosaic_inputs(tmp_path)
    mosaic = tmp_path / 'out.mos.fits'
    stale = [tmp_path / f'out.mos.photcal.{s}' for s in ('ecsv', 'pdf')]
    other = tmp_path / 'other.mos.photcal.ecsv'
    for f in stale + [other]:
        f.write_text('old')
    with patch('shutil.which', return_value='/usr/bin/swarp'), \
            patch('LBCgo.lbcregister.Popen', side_effect=_fake_swarp):
        out = lbcregister.go_swarp(
            [str(f) for f in files], output_filename=str(mosaic),
            configfile=str(tmp_path / 'swarp.conf'), verbose=False)
    assert out == str(mosaic) and mosaic.exists()
    assert not any(f.exists() for f in stale) and other.exists()


# ------------------------------------------------------------------ lbcgo

def test_lbcgo_photcal_once_before_quicklook(lbcgo_stubbed,  # noqa: F811
                                             monkeypatch):
    run, _ = lbcgo_stubbed
    order = []
    monkeypatch.setattr(lbcproc, 'go_register',
                        lambda dirs, **k: [d + 'm.fits' for d in dirs])
    monkeypatch.setattr(lbcproc, 'go_photcal',
                        lambda m, verbose: order.append(list(m)))
    monkeypatch.setattr(lbcproc, 'make_quicklook',
                        lambda *a, **k: order.append('quicklook'))
    run()
    assert order == ['quicklook']           # off by default
    order.clear()
    run(photcal=True)
    assert len(order) == 2 and order[1] == 'quicklook'
    assert len(order[0]) == 2               # both filters in one call


def test_lbcgo_photcal_without_astrometry_warns(lbcgo_stubbed):  # noqa: F811
    run, _ = lbcgo_stubbed
    with pytest.warns(LBCgoWarning, match='no effect with do_astrometry'):
        run(photcal=True, do_astrometry=False)


# ------------------------------------------------------------- quick look

def test_quicklook_reports_zero_point(tmp_path):
    rng = np.random.default_rng(1)
    for band, cards in (('g', dict(PHOTZP=28.155, PHOTZPER=0.01,
                                   PHOTZPAB=28.155, PHOTSYS='SDSS',
                                   PHOTPROV=True)), ('r', {})):
        (tmp_path / f'{band}-SLOAN').mkdir()
        path = small_mosaic(tmp_path / f'T.{band}.mos.fits',
                            filter_name=f'{band}-SLOAN', **cards)
        header = fits.getheader(path)
        fits.writeto(path, rng.normal(0, 1, (512, 512)).astype(np.float32),
                     header, overwrite=True)
    out = ql.make_quicklook(tmp_path, verbose=False)
    t = Table.read(out['table'])
    assert t['zp'][0] == 28.155 and t['e_zp'][0] == 0.01
    assert t['zp_system'][0] == 'SDSS' and t['zp_provisional'][0]
    assert np.isnan(t['zp'][1]) and not t['zp_provisional'][1]
    row = ql.summarize_filter(tmp_path / 'g-SLOAN')['row']
    assert 'ZP 28.155 ± 0.010 SDSS (provisional)' in ql._title(row)
    row = ql.summarize_filter(tmp_path / 'r-SLOAN')['row']
    assert 'ZP' not in ql._title(row)
