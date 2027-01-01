"""
Tests for photcal.py: zero points of mosaics.

The main test is closure: stars of known magnitude are planted in a mosaic,
and the zero point written to its header, applied to the TRUE 12" fluxes, must
give the magnitudes back. Agreement between reference catalogs can't catch a
wrong aperture correction, as the NGC 891 prototype showed; closure does.

Synthetic mosaic: 1500 x 1500 px of 0.225", ADU/s, ~250 Moffat stars (beta 3,
so that ~10% of the light lies outside the measuring aperture) on a jittered
grid.
"""

import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
from astropy.wcs import WCS

from LBCgo import photcal
from LBCgo.exceptions import LBCgoWarning
from LBCgo.lbcregister import find_astromatic_tool

needs_sex = pytest.mark.skipif(find_astromatic_tool('sex') is None,
                               reason='SExtractor not installed')

PIX = 0.225
N = 1500
ZP, CTERM = 27.9, 0.06
TEXP, GAIN, NOISE = 600.0, 2.0, 0.02      # s, e-/ADU, sky rms [ADU/s/px]
MJD = 55685.4
SATURATE = 1500.0                         # ADU/s


def _moffat_fraction(diameter, fwhm, beta=3.0):
    alpha = fwhm / 2 / np.sqrt(2**(1 / beta) - 1)
    return 1 - (1 + (diameter / 2 / alpha)**2)**(1 - beta)


def _wcs():
    w = WCS(naxis=2)
    w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    w.wcs.crval = [259.27, 28.265]
    w.wcs.crpix = [N / 2, N / 2]
    w.wcs.cdelt = [-PIX / 3600, PIX / 3600]
    return w


def make_mosaic(directory, seed=1, fwhm=0.9, tilt=0.0, zp=ZP,
                filter_name='g-SLOAN', name='T.lbcb.g.mos.fits', spacing=90):
    """Write a mosaic and weight map; return (path, reference table).

    `tilt`: illumination error [mag] from the left to the right edge. The
    reference holds true SDSS magnitudes with 0.01 mag errors, and
    ``flux12``, the true 12" flux. Stars peaking above SATURATE get the
    zero-weight core LBCgo gives saturated stars.
    """
    rng = np.random.default_rng(seed)
    g = np.arange(60, N - 60, spacing)
    x, y = (v.ravel() + rng.uniform(-12, 12, g.size**2)
            for v in np.meshgrid(g, g))
    mag = rng.uniform(16.0, 20.5, x.size)
    color = rng.uniform(0.2, 1.3, x.size)
    # A star of magnitude m has 12" flux F: m = -2.5 log F + ZP + c (color-0.6)
    flux12 = 10**(-0.4 * (mag - zp - CTERM * (color - 0.6)))
    seen = flux12 * 10**(-0.4 * tilt * (x / N - 0.5))

    beta, h = 3.0, 60
    alpha = fwhm / PIX / 2 / np.sqrt(2**(1 / beta) - 1)
    image = np.zeros((N, N))
    weight = np.full((N, N), 1 / NOISE**2, dtype=np.float32)
    total = seen / _moffat_fraction(12.0, fwhm)
    for xc, yc, f in zip(x, y, total):
        i, j = int(xc), int(yc)
        ys, xs = np.mgrid[max(j - h, 0):min(j + h, N),
                          max(i - h, 0):min(i + h, N)]
        r2 = ((xs - xc)**2 + (ys - yc)**2) / alpha**2
        image[ys[:, 0].min():ys[:, 0].max() + 1,
              xs[0].min():xs[0].max() + 1] += (
            f * (beta - 1) / (np.pi * alpha**2) * (1 + r2)**-beta)
    # Poisson noise of the stars, in ADU/s
    noise = np.sqrt(NOISE**2 + image / (GAIN * TEXP))
    saturated = image > SATURATE
    image = image + rng.normal(0, 1, image.shape) * noise
    image[saturated] = 0
    weight[saturated] = 0

    header = _wcs().to_header()
    header['FILTER'] = filter_name
    header['BUNIT'] = 'ADU/s'
    header['GAIN'] = GAIN * TEXP
    header['SATURATE'] = 2 * SATURATE
    header['MJD-OBS'] = MJD
    path = directory / name
    fits.writeto(path, image.astype(np.float32), header, overwrite=True)
    fits.writeto(str(path).replace('.fits', '.weight.fits'), weight, header,
                 overwrite=True)

    ra, dec = _wcs().all_pix2world(x, y, 0)
    e = 0.01
    ref = Table(dict(ra=ra, dec=dec, g=mag + rng.normal(0, e, x.size),
                     e_g=np.full(x.size, e), true=mag, true_color=color,
                     flux12=flux12))
    ref['r'] = ref['true'] - color + rng.normal(0, e, x.size)
    ref.meta['NAME'] = 'synthetic'
    return path, ref


def closure(path, ref):
    """Median of header calibration applied to true 12" fluxes minus truth."""
    h = fits.getheader(path)
    m = (-2.5 * np.log10(ref['flux12']) + h['PHOTZP'] +
         h['PHOTCTRM'] * (ref['true_color'] - h['PHOTCOL0']))
    return float(np.median(m - ref['true']))


# ---------------------------------------------------------------------------
# Filters and systems
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('name, system, full, expected', [
    ('g-SLOAN', None, 'g-SLOAN', ('SDSS', 'g')),
    ('V-BESSEL', None, 'V-BESSEL', ('JKC', 'V')),
    ('SDT_Uspec', None, 'SDT_Uspec', ('SDSS', 'u')),
    ('SDT_Uspe', None, 'SDT_Uspec', ('SDSS', 'u')),     # truncated by LBC
    ('SDT_Uspe', 'JKC', 'SDT_Uspec', ('JKC', 'U')),
    (' i-SLOAN ', None, 'i-SLOAN', ('SDSS', 'i')),
])
def test_band_info(name, system, full, expected):
    info = photcal.band_info(name, system)
    assert info['filter'] == full
    assert (info['system'], info['band']) == expected
    assert info['band'] in photcal.AB_OFFSETS[info['system']]


@pytest.mark.parametrize('name, system', [('Y-FAN', None), ('g', None),
                                          ('g-SLOAN', 'JKC')])
def test_band_info_undefined(name, system):
    with pytest.raises(ValueError):
        photcal.band_info(name, system)


# ---------------------------------------------------------------------------
# Fits
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('seed', range(5))
def test_fit_zeropoint_recovers_truth(seed):
    """With 10% outliers; tolerance 4 x the reported errors."""
    rng = np.random.default_rng(seed)
    color, err = rng.uniform(0.2, 1.3, 200), np.full(200, 0.02)
    dm = ZP + CTERM * (color - 0.6) + rng.normal(0, 0.02, 200)
    dm[:20] += rng.uniform(0.2, 1.0, 20)
    fit = photcal.fit_zeropoint(dm, color, err, 0.6)
    assert abs(fit['zp'] - ZP) < 4 * fit['e_zp']
    assert abs(fit['c'] - CTERM) < 4 * fit['e_c']
    assert not fit['keep'][:20].any()
    # Expected error of the mean of 180 stars: 0.0015
    assert 0.001 < fit['e_zp'] < 0.0025


def test_fit_zeropoint_fixed_color_term():
    color = np.linspace(0.2, 1.3, 50)
    dm = ZP + CTERM * (color - 0.6)
    fit = photcal.fit_zeropoint(dm, color, np.full(50, 0.02), 0.6, CTERM)
    assert fit['zp'] == pytest.approx(ZP, abs=1e-6)
    assert (fit['c'], fit['e_c']) == (CTERM, 0.0)


def test_fit_zeropoint_ignores_nan():
    color = np.linspace(0.2, 1.3, 50)
    dm = ZP + CTERM * (color - 0.6)
    dm[3], color[7] = np.nan, np.nan
    fit = photcal.fit_zeropoint(dm, color, np.full(50, 0.02), 0.6)
    assert fit['zp'] == pytest.approx(ZP, abs=1e-6) and fit['n'] == 48


@pytest.mark.parametrize('first', [True, False])
def test_fit_zeropoint_color_term_is_not_biased_by_catalog_errors(first):
    """Catalog errors of 0.04 mag over a narrow color range. The band
    calibrated is the first or the second of the color, which biases a plain
    fit by +0.1 or -0.1. Mean of 40 realizations."""
    e, n, plain, corrected, quoted = 0.04, 300, [], [], []
    for seed in range(40):
        rng = np.random.default_rng(seed)
        color = rng.uniform(0.3, 0.9, n)
        e1, e2 = rng.normal(0, e, (2, n))
        # Plus intrinsic scatter, which the fit isn't told about
        dm = (ZP + CTERM * (color - 0.6) + (e1 if first else e2) +
              rng.normal(0, 0.02, n))
        seen, err = color + e1 - e2, np.full(n, e)
        plain.append(photcal.fit_zeropoint(dm, seen, err, 0.6, nboot=2)['c'])
        fit = photcal.fit_zeropoint(
            dm, seen, err, 0.6, e_color=np.full(n, np.sqrt(2) * e),
            cov=np.full(n, e**2 if first else -e**2))
        corrected.append(fit['c'])
        quoted.append(fit['e_c'])
    error = np.std(corrected) / np.sqrt(40)
    assert abs(np.mean(plain) - CTERM) > 10 * error
    assert abs(np.mean(corrected) - CTERM) < 4 * error
    assert np.mean(quoted) == pytest.approx(np.std(corrected), rel=0.4)


def test_fit_zeropoint_color_spread_all_noise():
    """Stars of one color: no color term can be had, and e_c must say so."""
    rng = np.random.default_rng(1)
    color = 0.6 + rng.normal(0, 0.03, 100)
    dm = ZP + rng.normal(0, 0.02, 100)
    fit = photcal.fit_zeropoint(dm, color, np.full(100, 0.02), 0.6,
                                e_color=np.full(100, 0.03))
    assert np.isfinite(fit['c']) and fit['e_c'] > 0.2


def test_core_flag_tolerates_one_exposure_of_three():
    weight = np.full((320, 320), 3.0)
    weight[100, 100] = 2.0                  # one of three exposures lost
    weight[200, 200] = 1.0                  # two lost
    weight[260, 260] = 0.0
    xy = np.array([100, 200, 260, 50])
    assert list(photcal._core_flags(weight, xy, xy, 4)) == [0, 1, 2, 0]


def test_fit_illumination():
    rng = np.random.default_rng(2)
    x, y = rng.uniform(-12, 12, (2, 400))
    truth = 0.003 * x + 0.0004 * (y**2 - 48)
    fit = photcal.fit_illumination(truth + rng.normal(0, 0.02, 400), x, y)
    # Each term has an error of ~0.001 mag rms over the field
    assert fit['rms'] == pytest.approx(truth.std(), abs=0.004)
    assert fit['scatter'] == pytest.approx(0.02, rel=0.15)
    # 5 terms, 400 stars
    assert fit['noise'] == pytest.approx(0.02 * np.sqrt(5 / 400), rel=0.15)
    flat = [photcal.fit_illumination(rng.normal(0, 0.02, 400), x, y)['rms']
            for _ in range(200)]
    assert np.sqrt(np.mean(np.square(flat))) == pytest.approx(fit['noise'],
                                                              rel=0.2)


# ---------------------------------------------------------------------------
# Matching and aperture correction
# ---------------------------------------------------------------------------

def _catalog(ra, dec):
    cat = Table({'ALPHA_J2000': np.atleast_1d(ra).astype(float),
                 'DELTA_J2000': np.atleast_1d(dec).astype(float)})
    cat.meta['MJD-OBS'] = Time(2011.0, format='jyear').mjd
    return cat


def test_match_reference_uses_catalog_epoch():
    """300 mas/yr over 6.5 yr (DR4 epoch 2017.5 to 2011.0) is 1.95"."""
    dec0 = 28.0
    ref = Table(dict(ra=[100.0], dec=[dec0], pmra=[300.0], pmdec=[0.0]))
    cat = _catalog(100.0 - 1.95 / 3600 / np.cos(np.radians(dec0)), dec0)
    ref.meta['EPOCH'] = 2017.5
    assert len(photcal.match_reference(ref, cat, radius=0.1)[0]) == 1
    ref.meta['EPOCH'] = 2016.0          # the DR3 epoch: wrong by 0.45"
    assert len(photcal.match_reference(ref, cat, radius=0.1)[0]) == 0
    del ref.meta['EPOCH']
    with pytest.raises(ValueError, match='EPOCH'):
        photcal.match_reference(ref, cat)


def test_match_reference_without_date_warns():
    ref = Table(dict(ra=[10.0], dec=[20.0], pmra=[100.0], pmdec=[0.0]))
    ref.meta['EPOCH'] = 2016.0
    cat = _catalog([10.0], [20.0])
    cat.meta.pop('MJD-OBS', None)
    with pytest.warns(LBCgoWarning, match='no MJD-OBS'):
        ri, _ = photcal.match_reference(ref, cat)
    assert list(ri) == [0]


def test_match_reference_drops_ambiguous():
    ref = Table(dict(ra=[100.0, 100.0, 101.0],
                     dec=[0.0, 0.2 / 3600, 0.0]))
    ri, ci = photcal.match_reference(ref, _catalog([100.0, 101.0], [0., 0.]))
    assert list(ri) == [2] and list(ci) == [1]


def test_aperture_correction_is_to_be_added():
    growth = np.linspace(0.6, 1.0, len(photcal.APERTURES))
    flux = np.outer(np.linspace(100, 200, 20), growth)
    cat = Table(dict(FLUX_APER=flux, FLUXERR_APER=flux / 500))
    ap = photcal.aperture_correction(cat, np.ones(20, bool), 0)
    assert ap['value'] == pytest.approx(-2.5 * np.log10(1 / 0.6))
    assert ap['value'] < 0
    assert ap['growth'][-1] == 0


# ---------------------------------------------------------------------------
# Whole mosaic
# ---------------------------------------------------------------------------

@needs_sex
@pytest.mark.parametrize('seed, fwhm', [(1, 0.7), (2, 0.9), (3, 1.2),
                                        (4, 1.6)])
def test_closure(tmp_path, seed, fwhm):
    """The header gives planted magnitudes back, whatever the seeing.

    Tolerance 0.01 mag: ~0.001 statistical, the rest for the light of the
    PSF wings in the local background annulus.
    """
    path, ref = make_mosaic(tmp_path, seed, fwhm)
    result = photcal.measure_zeropoint(path, ref)
    photcal.write_photometry(path, result)
    assert abs(closure(path, ref)) < 0.01
    assert result['c'] == pytest.approx(CTERM, abs=4 * result['e_c'])
    assert result['fwhm'] == pytest.approx(fwhm, rel=0.15)
    assert not result['provisional'] and result['n'] > 100


@needs_sex
def test_closure_catches_wrong_aperture_correction(tmp_path, monkeypatch):
    """The error of the NGC 891 prototype must fail the closure test."""
    path, ref = make_mosaic(tmp_path)
    right = photcal.aperture_correction

    def wrong_sign(*args):
        ap = right(*args)
        return dict(ap, value=-ap['value'])

    monkeypatch.setattr(photcal, 'aperture_correction', wrong_sign)
    photcal.write_photometry(path, photcal.measure_zeropoint(path, ref))
    assert abs(closure(path, ref)) > 0.05


@needs_sex
def test_saturated_stars_are_flagged(tmp_path):
    """Stars with zero-weight cores must not be used, though their flux is
    below SATURATE."""
    path, ref = make_mosaic(tmp_path, seed=5, fwhm=0.7, zp=ZP + 1)
    cat = photcal.mosaic_photometry(path)
    weight = fits.getdata(str(path).replace('.fits', '.weight.fits'))
    x, y = _wcs().all_world2pix(ref['ra'], ref['dec'], 0)
    hole = weight[np.rint(y).astype(int), np.rint(x).astype(int)] == 0
    assert hole.sum() > 5
    ri, ci = photcal.match_reference(ref, cat, radius=1.0)
    assert not photcal.good_stars(cat[ci], allow_blend=True)[hole[ri]].any()
    assert (cat['FLUX_MAX'][ci][hole[ri]] < cat.meta['SATURATE']).all()
    photcal.write_photometry(path, photcal.measure_zeropoint(path, ref,
                                                             catalog=cat))
    assert abs(closure(path, ref)) < 0.01


@needs_sex
def test_illumination_is_measured_not_corrected(tmp_path):
    path, ref = make_mosaic(tmp_path, tilt=0.10)
    before = fits.getdata(path).copy()
    result = photcal.measure_zeropoint(path, ref)
    photcal.write_photometry(path, result)
    # A linear tilt of 0.10 mag: rms 0.10 / sqrt(12) = 0.029
    assert result['illumination']['rms'] == pytest.approx(0.029, abs=0.005)
    assert result['e_zp'] > 0.02 > 5 * result['e_zp_stat']
    assert np.array_equal(before, fits.getdata(path))


@needs_sex
def test_few_stars(tmp_path):
    """Under 30: fixed color term, provisional. Under 10: no zero point."""
    path, ref = make_mosaic(tmp_path)
    cat = photcal.mosaic_photometry(path)
    ref = ref[(ref['true'] > 17.5) & (ref['true'] < 19)]
    r = photcal.measure_zeropoint(path, ref[:20], color_term=CTERM,
                                  e_color_term=0.02, catalog=cat)
    assert r['c'] == CTERM and r['e_c'] == 0.02 and r['provisional']
    assert r['illumination'] is None and r['e_zp'] > 0.015
    assert r['zp'] == pytest.approx(ZP, abs=0.02)
    with pytest.warns(LBCgoWarning, match='only 8 usable'):
        assert photcal.measure_zeropoint(path, ref[:8], catalog=cat) is None


@needs_sex
def test_similar_colors_without_color_term_is_provisional(tmp_path):
    """Colors within 0.01 mag (their errors) say nothing about c."""
    path, ref = make_mosaic(tmp_path)
    ref['r'] = ref['g'] - 0.6 + np.random.default_rng(1).normal(
        0, 0.01, len(ref))
    r = photcal.measure_zeropoint(path, ref)
    assert r['n'] >= photcal.MIN_STARS_COLOR
    assert r['c'] == 0 and r['provisional']


@needs_sex
def test_narrow_color_range_is_fitted_if_well_measured(tmp_path):
    """Many stars over 0.4 mag, as r-i in the i band."""
    path, ref = make_mosaic(tmp_path)
    r = photcal.measure_zeropoint(
        path, ref[np.abs(ref['true_color'] - 0.6) < 0.2])
    assert r['n'] >= photcal.MIN_STARS_COLOR and not r['provisional']
    assert r['c'] == pytest.approx(CTERM, abs=4 * r['e_c'])


@needs_sex
def test_unknown_color_term_has_an_error(tmp_path):
    """Red stars only, no color term: the zero point is off by c times their
    mean distance from the pivot color, which its error must cover."""
    path, ref = make_mosaic(tmp_path)
    cat = photcal.mosaic_photometry(path)
    red = ref[(ref['true_color'] > 0.95) & (ref['true'] > 17)][:25]
    r = photcal.measure_zeropoint(path, red, catalog=cat)
    assert r['provisional'] and r['c'] == 0
    assert r['e_c'] == photcal.DEFAULT_E_COLOR_TERM
    assert abs(r['zp'] - ZP) > 0.02 and abs(r['zp'] - ZP) < 2 * r['e_zp']
    with pytest.warns(LBCgoWarning, match='without e_color_term'):
        r = photcal.measure_zeropoint(path, red, color_term=CTERM,
                                      catalog=cat)
    assert (r['c'], r['e_c']) == (CTERM, photcal.DEFAULT_E_COLOR_TERM)


@needs_sex
def test_errors_of_both_bands_count(tmp_path):
    path, ref = make_mosaic(tmp_path)
    cat = photcal.mosaic_photometry(path)
    ref['e_r'] = 0.01
    n = photcal.measure_zeropoint(path, ref, catalog=cat)['n']
    ref['e_r'][::2] = 0.15
    assert photcal.measure_zeropoint(path, ref, catalog=cat)['n'] < 0.7 * n


@needs_sex
def test_missing_band_is_named(tmp_path):
    path, ref = make_mosaic(tmp_path)
    ref.remove_column('r')
    with pytest.raises(ValueError, match='no column r; g-SLOAN in the SDSS'):
        photcal.measure_zeropoint(path, ref)


def test_write_photometry_without_result_keeps_header(tmp_path):
    path, _ = make_mosaic(tmp_path)
    with pytest.warns(LBCgoWarning, match='the header has none'):
        photcal.write_photometry(path, None)
    fits.setval(path, 'PHOTZP', value=27.5)
    with pytest.warns(LBCgoWarning, match='earlier PHOTZP = 27.5 stays'):
        photcal.write_photometry(path, None)
    assert fits.getval(path, 'PHOTZP') == 27.5


@needs_sex
def test_no_weight_map_warns(tmp_path):
    path, _ = make_mosaic(tmp_path)
    (tmp_path / 'T.lbcb.g.mos.weight.fits').unlink()
    with pytest.warns(LBCgoWarning, match='no weight map'):
        cat = photcal.mosaic_photometry(path)
    assert (cat['CORE_FLAG'] == 0).all()


@needs_sex
def test_header_keywords(tmp_path):
    """Path with a space; both zero points; a second run replaces cards."""
    directory = tmp_path / 'with space'
    directory.mkdir()
    path, ref = make_mosaic(directory, filter_name='V-BESSEL')
    ref['V'], ref['e_V'] = ref['g'], ref['e_g']
    ref['B'] = ref['V'] + ref['true_color'] + 0.2      # pivot 0.8, not 0.6
    result = photcal.measure_zeropoint(path, ref)
    photcal.write_photometry(path, result)
    n_cards = len(fits.getheader(path))
    photcal.write_photometry(path, result)
    h = fits.getheader(path)
    assert len(h) == n_cards
    assert h['PHOTSYS'] == 'JKC (Landolt)'
    assert (h['PHOTBAND'], h['PHOTCOL'], h['PHOTCOL0']) == ('V', 'B-V', 0.8)
    assert h['PHOTZP'] == pytest.approx(ZP, abs=0.01)
    assert h['PHOTZPAB'] == pytest.approx(h['PHOTZP'] + h['PHOTABOF'],
                                          abs=1e-4)
    assert h['PHOTABOF'] == photcal.AB_OFFSETS['JKC']['V']
    assert h['PHOTREF'] == 'synthetic' and h['PHOTPROV'] is False
    assert h['PHOTAPER'] == 12.0
