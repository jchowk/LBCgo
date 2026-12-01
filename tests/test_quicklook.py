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


def _ldac(path, fwhm_pix, n=20, seed=0):
    """Minimal SExtractor LDAC catalog: n stars of one FWHM + junk rows."""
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
    hdul = fits.HDUList([fits.PrimaryHDU(),
                         fits.BinTableHDU(name='LDAC_IMHEAD'),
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

def test_exposure_seeing(tmp_path):
    for exp, fwhm in [('lbcb.20230101.000001', 4.0),
                      ('lbcb.20230101.000002', 6.0)]:
        for chip in (1, 2):
            _ldac(tmp_path / f'{exp}_{chip}.cat', fwhm, seed=chip)
    t = ql.exposure_seeing(tmp_path, 0.25)
    assert list(t['exposure']) == ['lbcb.20230101.000001',
                                   'lbcb.20230101.000002']
    np.testing.assert_allclose(t['fwhm'], [1.0, 1.5], rtol=0.01)
    assert list(t['nchip']) == [2, 2]
    assert list(t['nstar']) == [40, 40]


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


# ---------------------------------------------------------- make_quicklook

@pytest.fixture
def target(tmp_path):
    """Target dir with i and g mosaics (filled) and an r dir without one."""
    tdir = tmp_path / 'TGT'
    for k, band in enumerate(['i-SLOAN', 'g-SLOAN']):
        d = tdir / band
        d.mkdir(parents=True)
        _mosaic(d / f'TGT.{band[0]}.mos.fits', _sky(seed=k),
                np.ones((1024, 1024)), NCOMBINE=2, SWBACKSZ=512)
        for exp in ('lbcb.20230101.000001', 'lbcb.20230101.000002'):
            _ldac(d / f'{exp}_1.cat', 4.0)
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
    np.testing.assert_allclose(t['fwhm_median'], 1.0, rtol=0.01)
    assert list(t['n_chips_bad']) == [0, 0]
    np.testing.assert_allclose(t['astrom_rms_max'], 0.06)
    np.testing.assert_allclose(t['sky_sigma'], 1.0, rtol=0.02)
    # the 0.3-sigma quadrant step: cell rms ~ 0.3 * sqrt(3)/4 = 0.13
    np.testing.assert_allclose(t['sky_cell_rms'], 0.13, atol=0.02)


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
    write_lbc_file(raw_dir, 'lbcb.20230101.000001.fits', imagetyp='object',
                   filter_name='g-SLOAN', object_name='NGC891',
                   lbcobnam='NGC891')
    for i in range(3):
        write_lbc_file(raw_dir, f'lbcb.20230101.00020{i}.fits',
                       imagetyp='flat', filter_name='g-SLOAN',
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


def test_lbcgo_runs_quicklook_per_target(lbcgo_stubbed, work_dir):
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


def test_lbcgo_quicklook_failure_only_warns(lbcgo_stubbed, monkeypatch):
    from LBCgo import lbcproc
    run, _ = lbcgo_stubbed

    def boom(tdir, verbose=True):
        raise RuntimeError('no luck')
    monkeypatch.setattr(lbcproc, 'make_quicklook', boom)
    with pytest.warns(LBCgoWarning, match='quick look failed.*no luck'):
        run()
