"""
Tests for LBCgo.refcat: Gaia DR3 reference catalogs for SCAMP.

No network: the archive query is never called (cache files and synthetic
tables only).
"""

import numpy as np
import pytest
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table, MaskedColumn


def _gaia_table(n=5):
    t = Table()
    t['source_id'] = np.arange(n, dtype=np.int64)
    t['ra'] = 244.8 + 0.01 * np.arange(n)
    t['dec'] = 33.7 + 0.01 * np.arange(n)
    t['ra_error'] = np.full(n, 0.10)      # mas
    t['dec_error'] = np.full(n, 0.05)     # mas
    t['pmra'] = np.linspace(-20, 20, n)   # mas/yr
    t['pmdec'] = np.linspace(5, -5, n)
    t['pmra_error'] = np.full(n, 0.1)
    t['pmdec_error'] = np.full(n, 0.1)
    t['parallax'] = np.full(n, 1.0)
    t['phot_g_mean_mag'] = np.linspace(16, 20, n)
    t['phot_g_mean_flux_over_error'] = np.full(n, 1000.)
    t['ruwe'] = np.full(n, 1.0)
    t['astrometric_params_solved'] = np.full(n, 31, dtype=np.int16)
    return t


def test_select_reference_stars_cuts():
    from LBCgo.refcat import select_reference_stars
    t = _gaia_table(6)
    t['ruwe'][1] = 2.0                         # bad RUWE
    t['astrometric_params_solved'][2] = 3      # 2-parameter: no PM
    t['pmra'] = MaskedColumn(t['pmra'], mask=[0, 0, 0, 1, 0, 0])  # no PM
    t['astrometric_params_solved'][4] = 95     # 6-parameter: kept
    out = select_reference_stars(t)
    assert list(out['source_id']) == [0, 4, 5]
    out = select_reference_stars(t, gmag_range=(None, 19.5))
    assert list(out['source_id']) == [0, 4]


def test_write_scamp_refcat_columns_and_units(tmp_path):
    from LBCgo.refcat import write_scamp_refcat, GAIA_EPOCH
    t = _gaia_table()
    path = write_scamp_refcat(t, str(tmp_path / 'ref.ldac'))
    with fits.open(path) as hdul:
        assert [h.name for h in hdul[1:]] == ['LDAC_IMHEAD', 'LDAC_OBJECTS']
        # IMHEAD: whole 80-character cards, no NUL padding (SCAMP crashes)
        raw = hdul['LDAC_IMHEAD'].data.tobytes()
        assert len(raw) % 80 == 0 and b'\x00' not in raw
        d = hdul['LDAC_OBJECTS'].data
        np.testing.assert_allclose(d['X_WORLD'], t['ra'])
        np.testing.assert_allclose(d['Y_WORLD'], t['dec'])
        # mas -> deg; ERRA is the larger axis
        np.testing.assert_allclose(d['ERRA_WORLD'], 0.10 / 3.6e6, rtol=1e-6)
        np.testing.assert_allclose(d['ERRB_WORLD'], 0.05 / 3.6e6, rtol=1e-6)
        # proper motions stay in mas/yr
        np.testing.assert_allclose(d['PMALPHA_J2000'], t['pmra'], rtol=1e-6)
        np.testing.assert_allclose(d['PMDELTA_J2000'], t['pmdec'], rtol=1e-6)
        assert np.all(d['OBSDATE'] == GAIA_EPOCH)
        np.testing.assert_allclose(d['MAGERR'], 1.0857 / 1000., rtol=1e-3)


def _chip_with_wcs(path, ra, dec, nx=200, ny=400, scale=0.224):
    hdr = fits.Header()
    hdr['CTYPE1'], hdr['CTYPE2'] = 'RA---TAN', 'DEC--TAN'
    hdr['CRVAL1'], hdr['CRVAL2'] = ra, dec
    hdr['CRPIX1'], hdr['CRPIX2'] = nx / 2, ny / 2
    hdr['CD1_1'], hdr['CD2_2'] = -scale / 3600, scale / 3600
    fits.HDUList([fits.PrimaryHDU(),
                  fits.ImageHDU(np.zeros((ny, nx), 'f4'), hdr)]).writeto(path)
    return str(path)


def test_footprint_covers_all_chips(tmp_path):
    from LBCgo.refcat import footprint_from_chips
    a = _chip_with_wcs(tmp_path / 'a_1.fits', 244.80, 33.70)
    b = _chip_with_wcs(tmp_path / 'b_1.fits', 244.86, 33.75)
    center, radius = footprint_from_chips([a, b], margin=0 * u.arcmin)
    # Every chip center lies inside, and the cone is not absurdly large
    for ra, dec in [(244.80, 33.70), (244.86, 33.75)]:
        assert SkyCoord(ra, dec, unit='deg').separation(center) < radius
    assert radius < 0.1 * u.deg


def test_query_reads_cache_without_network(tmp_path, monkeypatch):
    from LBCgo import refcat
    cache = tmp_path / 'refcat_gaiadr3.fits'
    _gaia_table().write(cache)

    def boom(*a, **k):
        raise AssertionError('network query attempted')
    monkeypatch.setattr('astroquery.gaia.Gaia.launch_job_async', boom)
    t = refcat.query_gaia_dr3(SkyCoord(244.8, 33.7, unit='deg'),
                              0.1 * u.deg, cache_file=str(cache),
                              verbose=False)
    assert len(t) == 5


def test_build_scamp_refcat_from_cache(tmp_path):
    from LBCgo.refcat import build_scamp_refcat
    chip = _chip_with_wcs(tmp_path / 'a_1.fits', 244.8, 33.7)
    _gaia_table().write(tmp_path / 'refcat_gaiadr3.fits')
    path = build_scamp_refcat([chip], str(tmp_path), verbose=False)
    assert path.endswith('refcat_gaiadr3.ldac')
    assert len(fits.getdata(path, 'LDAC_OBJECTS')) == 5


def test_query_falls_back_to_next_service(tmp_path, monkeypatch):
    """A service that fails (e.g. ESA's DR4 maintenance page) is skipped;
    the first one that answers is used and recorded."""
    from LBCgo import refcat
    calls = []

    def fake(service, center, radius):
        calls.append(service)
        if service == 'ESA':
            raise RuntimeError('archive unavailable')
        return _gaia_table(3)
    monkeypatch.setattr(refcat, '_query_service', fake)
    cache = tmp_path / 'cache.fits'
    t = refcat.query_gaia_dr3(SkyCoord(244.8, 33.7, unit='deg'),
                              0.1 * u.deg, cache_file=str(cache),
                              verbose=False)
    assert calls == ['ESA', 'GAVO']
    assert t.meta['SERVICE'] == 'GAVO' and len(t) == 3
    assert Table.read(cache).meta['SERVICE'] == 'GAVO'


def test_query_raises_when_all_services_fail(monkeypatch):
    from LBCgo import refcat

    def fake(service, center, radius):
        raise RuntimeError('down')
    monkeypatch.setattr(refcat, '_query_service', fake)
    with pytest.raises(RuntimeError, match='No Gaia DR3 service answered'):
        refcat.query_gaia_dr3(SkyCoord(244.8, 33.7, unit='deg'),
                              0.1 * u.deg, verbose=False)


# ---------------------------------------------------------------------------
# Proper-motion propagation (SCAMP ignores PM/OBSDATE in FILE catalogs)
# ---------------------------------------------------------------------------

def test_propagate_to_epoch_matches_space_motion():
    """Linear propagation agrees with astropy's apply_space_motion to < 0.1
    mas over 3 yr, and errors grow by pm_error * dt in quadrature."""
    from astropy.time import Time
    from LBCgo.refcat import propagate_to_epoch
    t = _gaia_table(5)
    t['pmra'] = [50., -30., 0., 10., 200.]
    t['pmdec'] = [-40., 20., 0., 5., -150.]
    out = propagate_to_epoch(t, 2013.0)
    c = SkyCoord(ra=t['ra'] * u.deg, dec=t['dec'] * u.deg,
                 pm_ra_cosdec=t['pmra'] * u.mas / u.yr,
                 pm_dec=t['pmdec'] * u.mas / u.yr,
                 distance=1 * u.kpc, obstime=Time(2016.0, format='jyear'))
    ref = c.apply_space_motion(new_obstime=Time(2013.0, format='jyear'))
    sep = SkyCoord(out['ra'] * u.deg, out['dec'] * u.deg).separation(ref)
    assert sep.to(u.mas).max() < 0.1 * u.mas
    np.testing.assert_allclose(out['ra_error'], np.hypot(0.10, 0.1 * 3.0))
    assert out.meta['EPOCH'] == 2013.0


def test_build_scamp_refcat_propagates_to_mean_field_epoch(tmp_path):
    from LBCgo.refcat import build_scamp_refcat
    from astropy.time import Time
    a = _chip_with_wcs(tmp_path / 'a_1.fits', 244.8, 33.7)
    b = _chip_with_wcs(tmp_path / 'b_1.fits', 244.8, 33.7)
    for f, year in [(a, 2013.0), (b, 2015.0)]:
        with fits.open(f, mode='update') as h:
            h[1].header['MJD-OBS'] = Time(year, format='jyear').mjd
    t = _gaia_table()
    t.write(tmp_path / 'refcat_gaiadr3.fits')
    path = build_scamp_refcat([a, b], str(tmp_path), verbose=False)
    d = fits.getdata(path, 'LDAC_OBJECTS')
    assert d['OBSDATE'][0] == pytest.approx(2014.0, abs=1e-6)
    ddec = (d['Y_WORLD'] - t['dec']) * 3.6e6          # mas
    np.testing.assert_allclose(ddec, t['pmdec'] * (2014.0 - 2016.0),
                               atol=1e-3)
    assert np.all(d['FLAGS'] == 0)


def test_build_scamp_refcat_bad_epoch_keeps_gaia_epoch(tmp_path):
    from astropy.utils.exceptions import AstropyUserWarning
    from LBCgo.refcat import build_scamp_refcat, GAIA_EPOCH
    a = _chip_with_wcs(tmp_path / 'a_1.fits', 244.8, 33.7)   # no MJD-OBS
    t = _gaia_table()
    t.write(tmp_path / 'refcat_gaiadr3.fits')
    with pytest.warns(AstropyUserWarning, match='no proper-motion'):
        path = build_scamp_refcat([a], str(tmp_path), verbose=False)
    d = fits.getdata(path, 'LDAC_OBJECTS')
    assert np.all(d['OBSDATE'] == GAIA_EPOCH)
    np.testing.assert_allclose(d['Y_WORLD'], t['dec'])
