"""
Tests for LBCgo.quicklook (per-target quick-look QA) and its hook in
lbcproc.lbcgo(). Synthetic mosaics with a known sky step, synthetic LDAC
catalogs with a known FWHM; no astromatic tools are run.
"""

import sys
import warnings

import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table

from LBCgo import quicklook as ql
from LBCgo.exceptions import LBCgoWarning

from conftest import write_lbc_file

PIX = 0.25 / 3600            # synthetic mosaic pixel scale [deg]


def _mosaic(path, data, weight=None, **cards):
    """Write a TAN mosaic (and weight) the way go_swarp names them."""
    h = fits.Header()
    h.update(CTYPE1='RA---TAN', CTYPE2='DEC--TAN', CRVAL1=150.0, CRVAL2=30.0,
             CRPIX1=data.shape[1] / 2, CRPIX2=data.shape[0] / 2,
             CD1_1=-PIX, CD1_2=0.0, CD2_1=0.0, CD2_2=PIX, **cards)
    fits.writeto(path, data.astype(np.float32), h, overwrite=True)
    if weight is not None:
        fits.writeto(str(path).replace('.fits', '.weight.fits'),
                     weight.astype(np.float32), overwrite=True)


def _tan_header(scale_arcsec, shape=(64, 64)):
    """TAN header with a given pixel scale [arcsec]."""
    d = scale_arcsec / 3600
    h = fits.Header()
    h.update(NAXIS=2, NAXIS1=shape[1], NAXIS2=shape[0],
             CTYPE1='RA---TAN', CTYPE2='DEC--TAN', CRVAL1=150.0, CRVAL2=30.0,
             CRPIX1=shape[1] / 2, CRPIX2=shape[0] / 2,
             CD1_1=-d, CD1_2=0.0, CD2_1=0.0, CD2_2=d)
    return h


def _imhead_hdu(header):
    """LDAC_IMHEAD as SExtractor writes it: one row of 80-char cards."""
    cards = [str(c) for c in header.cards] + ['END'.ljust(80)]
    col = fits.Column(name='Field Header Card', format=f'{80 * len(cards)}A',
                      dim=f'(80, {len(cards)})', array=np.array([cards]))
    return fits.BinTableHDU.from_columns([col], name='LDAC_IMHEAD')


def _ldac(path, fwhm_pix, n=20, seed=0, native_scale=None):
    """Minimal SExtractor LDAC catalog: n stars of one FWHM + junk rows.

    With ``native_scale`` [arcsec], LDAC_IMHEAD carries a TAN WCS of that
    scale (as SExtractor copies the chip header); otherwise it is empty.
    """
    rng = np.random.default_rng(seed)
    stars = Table({'FLAGS': np.zeros(n, int),
                   'MAGERR_AUTO': np.full(n, 0.01),
                   'FWHM_IMAGE': fwhm_pix * (1 + 0.01 * rng.standard_normal(n)),
                   'FLUX_RADIUS': np.full(n, 0.5 * fwhm_pix)})
    # flagged, faint and extended sources that the selection must drop
    junk = Table({'FLAGS': [4, 0, 0], 'MAGERR_AUTO': [0.01, 0.2, 0.01],
                  'FWHM_IMAGE': [30.0, 30.0, 3 * fwhm_pix],
                  'FLUX_RADIUS': [0.5 * fwhm_pix, 0.5 * fwhm_pix,
                                  1.5 * fwhm_pix]})
    t = Table(np.concatenate([stars.as_array(), junk.as_array()]))
    imhead = (_imhead_hdu(_tan_header(native_scale)) if native_scale
              else fits.BinTableHDU(name='LDAC_IMHEAD'))
    hdul = fits.HDUList([fits.PrimaryHDU(), imhead,
                         fits.BinTableHDU(t, name='LDAC_OBJECTS')])
    hdul.writeto(path, overwrite=True)


def _sky(shape=(1024, 1024), step=0.3, seed=1):
    """Unit-noise sky with +step in the top-right quadrant."""
    rng = np.random.default_rng(seed)
    img = rng.standard_normal(shape)
    img[shape[0] // 2:, shape[1] // 2:] += step
    return img


# --------------------------------------------------------------- sky_cells

def test_sky_cells_recovers_step_and_noise():
    cells, sigma = ql.sky_cells(_sky())
    assert cells.shape == (8, 8)
    assert sigma == pytest.approx(1.0, rel=0.02)
    # 3/4 of the cells sit at 0, the stepped quadrant at +0.3 sigma; each
    # cell median of ~16k pixels has an error of ~0.01
    assert np.mean(cells[4:, 4:]) == pytest.approx(0.3, abs=0.02)
    assert np.abs(np.mean(cells[:4, :])) < 0.02


def test_sky_cells_masks_sources():
    img = _sky(step=0.0)
    yy, xx = np.mgrid[:img.shape[0], :img.shape[1]]
    # bright compact sources in the middle of one cell each
    for y, x in [(64, 64), (64, 320), (448, 704), (832, 192)]:
        img += 500 * np.exp(-((yy - y) ** 2 + (xx - x) ** 2) / (2 * 2.0 ** 2))
    cells, _ = ql.sky_cells(img)
    assert np.nanmax(np.abs(cells)) < 0.05


def test_sky_cells_uses_weight():
    img = _sky(step=0.0)
    w = np.ones_like(img)
    w[:, :256] = 0          # uncovered
    w[:, 256:384] = 0.3     # shallow edge: below 0.7 x median
    cells, _ = ql.sky_cells(img, w)
    assert np.all(np.isnan(cells[:, :3]))
    assert np.all(np.isfinite(cells[:, 3:]))


def test_sky_cells_too_small_raises():
    with pytest.raises(ValueError, match='smaller than one'):
        ql.sky_cells(np.ones((50, 50)))


# ----------------------------------------------------- catalogs and QA file

def test_exposure_seeing_uses_native_scale(tmp_path):
    """Seeing comes from each catalog's chip WCS, not the fallback scale."""
    for exp, fwhm in [('lbcb.20230101.000001', 4.0),
                      ('lbcb.20230101.000002', 6.0)]:
        for chip in (1, 2):
            _ldac(tmp_path / f'{exp}_{chip}.cat', fwhm, seed=chip,
                  native_scale=0.25)
    with warnings.catch_warnings():
        warnings.simplefilter('error', LBCgoWarning)
        t = ql.exposure_seeing(tmp_path, pixel_scale=0.5)
    assert list(t['exposure']) == ['lbcb.20230101.000001',
                                   'lbcb.20230101.000002']
    np.testing.assert_allclose(t['fwhm'], [1.0, 1.5], rtol=0.01)
    assert list(t['nchip']) == [2, 2]
    assert list(t['nstar']) == [40, 40]


def test_catalog_pixel_scale_from_chip_image(tmp_path):
    """Without a usable LDAC_IMHEAD, the chip image next to it is used."""
    _ldac(tmp_path / 'lbcb.20230101.000001_1.cat', 4.0)
    fits.HDUList([fits.PrimaryHDU(),
                  fits.ImageHDU(np.zeros((64, 64), np.float32),
                                header=_tan_header(0.2))]).writeto(
        tmp_path / 'lbcb.20230101.000001_1.fits')
    assert ql._catalog_pixel_scale(
        tmp_path / 'lbcb.20230101.000001_1.cat') == pytest.approx(0.2)
    t = ql.exposure_seeing(tmp_path)
    np.testing.assert_allclose(t['fwhm'], [0.8], rtol=0.01)


def test_exposure_seeing_fallback_scale(tmp_path):
    """No WCS anywhere: fallback scale with a warning, or skip without one."""
    _ldac(tmp_path / 'lbcb.20230101.000001_1.cat', 4.0)
    assert ql._catalog_pixel_scale(
        tmp_path / 'lbcb.20230101.000001_1.cat') is None
    with pytest.warns(LBCgoWarning, match='no image WCS'):
        t = ql.exposure_seeing(tmp_path, pixel_scale=0.25)
    np.testing.assert_allclose(t['fwhm'], [1.0], rtol=0.01)
    assert len(ql.exposure_seeing(tmp_path)) == 0


def test_exposure_seeing_no_catalogs(tmp_path):
    assert len(ql.exposure_seeing(tmp_path, 0.25)) == 0


def test_astrometry_summary(tmp_path):
    assert ql.astrometry_summary(tmp_path)['n_chips'] == 0
    qa = Table({'chip': [1, 2, 3], 'bad': [False, True, False],
                'match_rms': [0.03, 0.30, 0.05]})
    qa.write(tmp_path / 'astrometry_qa.ecsv')
    s = ql.astrometry_summary(tmp_path)
    assert (s['n_chips'], s['n_bad']) == (3, 1)
    assert s['rms_median'] == pytest.approx(0.05)
    assert s['rms_max'] == pytest.approx(0.30)


def test_find_mosaic_ignores_weight(tmp_path):
    _mosaic(tmp_path / 'T.g.mos.fits', np.zeros((8, 8)), np.ones((8, 8)))
    assert ql.find_mosaic(tmp_path).name == 'T.g.mos.fits'
    assert ql.find_mosaic(tmp_path / 'nothing') is None


def test_find_mosaic_in_target_directory_by_filter(tmp_path):
    """Mosaics in the target directory are matched to a filter directory
    by their FILTER header; one left in the filter directory by an older
    run is still found."""
    g = tmp_path / 'g-SLOAN'
    r = tmp_path / 'r-SLOAN'
    i = tmp_path / 'i-SLOAN'
    for d in (g, r, i):
        d.mkdir()
    _mosaic(tmp_path / 'T.lbcb.g.mos.fits', np.zeros((8, 8)), np.ones((8, 8)),
            FILTER='g-SLOAN')
    _mosaic(tmp_path / 'T.lbcr.r.mos.fits', np.zeros((8, 8)), np.ones((8, 8)),
            FILTER='r-SLOAN')
    _mosaic(i / 'T.i.mos.fits', np.zeros((8, 8)), np.ones((8, 8)),
            FILTER='i-SLOAN')
    assert ql.find_mosaic(g).name == 'T.lbcb.g.mos.fits'
    assert ql.find_mosaic(r).name == 'T.lbcr.r.mos.fits'
    assert ql.find_mosaic(i) == i / 'T.i.mos.fits'
    z = tmp_path / 'z-SLOAN'
    z.mkdir()
    assert ql.find_mosaic(z) is None


def test_find_mosaic_relative_path(tmp_path, monkeypatch):
    """find_mosaic('.') from inside the filter directory still looks in
    its parent, the target directory."""
    g = tmp_path / 'g-SLOAN'
    g.mkdir()
    _mosaic(tmp_path / 'T.lbcb.g.mos.fits', np.zeros((8, 8)), np.ones((8, 8)),
            FILTER='g-SLOAN')
    monkeypatch.chdir(g)
    assert ql.find_mosaic('.').name == 'T.lbcb.g.mos.fits'


# ---------------------------------------------------------- make_quicklook

@pytest.fixture
def target(tmp_path):
    """Target dir with i and g mosaics (filled) and an r dir without one.
    The mosaics sit in the target directory, as go_register writes them."""
    tdir = tmp_path / 'TGT'
    for k, band in enumerate(['i-SLOAN', 'g-SLOAN']):
        d = tdir / band
        d.mkdir(parents=True)
        _mosaic(tdir / f'TGT.lbcb.{band[0]}.mos.fits', _sky(seed=k),
                np.ones((1024, 1024)), NCOMBINE=2, SWBACKSZ=512, FILTER=band)
        for exp in ('lbcb.20230101.000001', 'lbcb.20230101.000002'):
            _ldac(d / f'{exp}_1.cat', 4.0, native_scale=0.2)
        Table({'chip': [1, 1], 'bad': [False, False],
               'match_rms': [0.04, 0.06]}).write(d / 'astrometry_qa.ecsv')
    (tdir / 'r-SLOAN').mkdir()
    return tdir


def test_make_quicklook_writes_table_and_figure(target):
    pytest.importorskip('matplotlib')
    out = ql.make_quicklook(target, verbose=False)
    assert out['figure'] == target / 'TGT.quicklook.pdf'
    assert out['figure'].stat().st_size > 0
    t = Table.read(out['table'])
    assert t.meta['target'] == 'TGT'
    # blue to red, r skipped (no mosaic)
    assert list(t['filter']) == ['g-SLOAN', 'i-SLOAN']
    assert list(t['ncombine']) == [2, 2]
    assert list(t['back_size']) == [512, 512]
    np.testing.assert_allclose(t['pixel_scale'], 0.25, rtol=1e-6)
    # 4-pix FWHM on 0.2"/pix chips; the mosaic's 0.25"/pix must not enter
    np.testing.assert_allclose(t['fwhm_median'], 0.8, rtol=0.01)
    assert list(t['n_chips_bad']) == [0, 0]
    np.testing.assert_allclose(t['astrom_rms_max'], 0.06)
    np.testing.assert_allclose(t['sky_sigma'], 1.0, rtol=0.02)
    # the 0.3-sigma quadrant step: cell rms ~ 0.3 * sqrt(3)/4 = 0.13
    np.testing.assert_allclose(t['sky_cell_rms'], 0.13, atol=0.02)


def test_quicklook_figure_is_opaque(target, tmp_path):
    """Also with savefig.transparent set in the user's matplotlibrc."""
    mpl = pytest.importorskip('matplotlib')
    from matplotlib.image import imread
    results = [r for r in (ql.summarize_filter(d) for d in
                           sorted(target.iterdir()) if d.is_dir()) if r]
    png = tmp_path / 'quicklook.png'
    with mpl.rc_context({'savefig.transparent': True}):
        ql._plot('X', results, png)
    image = imread(png)
    assert image.shape[2] == 3 or np.all(image[..., 3] == 1)


def test_make_quicklook_output_directory(target, tmp_path):
    pytest.importorskip('matplotlib')
    outdir = tmp_path / 'qa'
    outdir.mkdir()
    out = ql.make_quicklook(target, output_directory=outdir, verbose=False)
    assert out['table'].parent == outdir and out['figure'].parent == outdir


def test_make_quicklook_without_matplotlib(target, monkeypatch):
    monkeypatch.setitem(sys.modules, 'matplotlib', None)
    with pytest.warns(LBCgoWarning, match='matplotlib not installed'):
        out = ql.make_quicklook(target, verbose=False)
    assert 'figure' not in out
    assert out['table'].exists()
    assert not (target / 'TGT.quicklook.pdf').exists()


def test_make_quicklook_no_mosaics(tmp_path):
    (tmp_path / 'EMPTY' / 'g-SLOAN').mkdir(parents=True)
    with pytest.warns(LBCgoWarning, match='no mosaics'):
        assert ql.make_quicklook(tmp_path / 'EMPTY', verbose=False) is None


# ------------------------------------------------------- hook in lbcgo()

def _raw_target(raw_dir):
    """One LBCB target observed in two filters, with flats for each."""
    for k, band in enumerate(['g-SLOAN', 'SDT_Uspec']):
        write_lbc_file(raw_dir, f'lbcb.20230101.00000{k}.fits',
                       imagetyp='object', filter_name=band,
                       object_name='NGC891', lbcobnam='NGC891')
        for i in range(3):
            write_lbc_file(raw_dir, f'lbcb.20230101.0002{k}{i}.fits',
                           imagetyp='flat', filter_name=band,
                           object_name='SkyFlat', lbcobnam='SkyFlat',
                           pixel_value=20000.0 * (1 + 0.1 * i))


@pytest.fixture
def lbcgo_stubbed(raw_dir, work_dir, monkeypatch):
    """lbcgo with astrometry stubbed out; returns (run, calls)."""
    from LBCgo import lbcproc
    _raw_target(raw_dir)
    calls = []
    monkeypatch.setattr(lbcproc, 'check_external_dependencies', lambda: None)
    monkeypatch.setattr(lbcproc, 'go_register', lambda *a, **k: None)
    monkeypatch.setattr(lbcproc, 'make_quicklook',
                        lambda tdir, verbose=True: calls.append(tdir))

    def run(**kw):
        lbcproc.lbcgo(raw_directory=str(raw_dir),
                      image_directory=str(work_dir), clean=False,
                      verbose=False, **kw)
    return run, calls


def test_lbcgo_runs_quicklook_once_per_target(lbcgo_stubbed, work_dir):
    """Two filters of one target: one quick look, after both registered."""
    run, calls = lbcgo_stubbed
    run()
    assert len(calls) == 1
    assert ql.Path(calls[0]).resolve() == (work_dir / 'NGC891').resolve()


@pytest.mark.parametrize('kw', [dict(quicklook=False),
                                dict(do_astrometry=False)])
def test_lbcgo_quicklook_off(lbcgo_stubbed, kw):
    run, calls = lbcgo_stubbed
    run(**kw)
    assert calls == []


def test_lbcgo_passes_keep_bad_chips(lbcgo_stubbed, monkeypatch):
    from LBCgo import lbcproc
    run, _ = lbcgo_stubbed
    seen = []
    monkeypatch.setattr(lbcproc, 'go_register',
                        lambda *a, **k: seen.append(k['keep_bad_chips']))
    run()
    run(keep_bad_chips=True)
    assert seen and seen[0] is False and seen[-1] is True


def test_lbcgo_quicklook_failure_only_warns(lbcgo_stubbed, monkeypatch):
    from LBCgo import lbcproc
    run, _ = lbcgo_stubbed

    def boom(tdir, verbose=True):
        raise RuntimeError('no luck')
    monkeypatch.setattr(lbcproc, 'make_quicklook', boom)
    with pytest.warns(LBCgoWarning, match='quick look failed.*no luck'):
        run()


def test_find_mosaic_by_inputs_and_truncated_filter(tmp_path):
    """The .mos.inputs.ecsv sidecar ties a mosaic to the directory of its
    chips; without it, an 8-character FILTER (LBC chip headers truncate
    SDT_Uspec to SDT_Uspe) still matches."""
    u = tmp_path / 'SDT_Uspec'
    g = tmp_path / 'g-SLOAN'
    for d in (u, g):
        d.mkdir()
    _mosaic(tmp_path / 'T.lbcb.Uspec.mos.fits', np.zeros((8, 8)),
            np.ones((8, 8)), FILTER='SDT_Uspe')
    assert ql.find_mosaic(u).name == 'T.lbcb.Uspec.mos.fits'
    # A mosaic whose inputs sidecar points at g's chips belongs to g, even
    # with a misleading FILTER
    (g / 'lbcb.20230101.000001_1.fits').write_bytes(b'')
    _mosaic(tmp_path / 'T.lbcb.g.mos.fits', np.zeros((8, 8)), np.ones((8, 8)),
            FILTER='other')
    Table({'file': ['lbcb.20230101.000001_1.fits']}).write(
        tmp_path / 'T.lbcb.g.mos.inputs.ecsv')
    assert ql.find_mosaic(g).name == 'T.lbcb.g.mos.fits'
    assert ql.find_mosaic(u).name == 'T.lbcb.Uspec.mos.fits'
