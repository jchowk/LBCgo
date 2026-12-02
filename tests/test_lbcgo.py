"""
Tests for the options of the top-level lbcproc.lbcgo() driver (no
astrometry): channel selection, filter selection, exclusion of SkyFlatTest
frames, bias processing and an empty raw directory.

End-to-end placement of outputs is covered in test_directories.py, sidecars
in test_masks.py/test_directories.py, clean=True in test_scrub.py and
unparsable header cards in test_headers.py.
"""

import numpy as np
import pytest
from astropy.io import fits

from conftest import N_CHIPS, write_lbc_file


def _object(raw_dir, name, filter_name, object_name='NGC891', **kw):
    return write_lbc_file(raw_dir, name, imagetyp='object',
                          filter_name=filter_name, object_name=object_name,
                          lbcobnam=object_name, **kw)


def _flats(raw_dir, prefix, filter_name, n=3, lbcobnam='SkyFlat', start=0):
    """`n` sky flats named <prefix>.20230101.0002<start+i>.fits."""
    return [write_lbc_file(raw_dir, f'{prefix}.20230101.0002{start + i:02d}.fits',
                           imagetyp='flat', filter_name=filter_name,
                           object_name='SkyFlat', lbcobnam=lbcobnam,
                           pixel_value=20000.0 * (1 + 0.1 * i))
            for i in range(n)]


def _run(raw_dir, out_dir, **kw):
    from LBCgo import lbcproc
    out_dir.mkdir(exist_ok=True)
    return lbcproc.lbcgo(raw_directory=str(raw_dir),
                         image_directory=str(out_dir),
                         do_astrometry=False, clean=False, verbose=False, **kw)


def _chip_files(out_dir, obj, filter_name):
    return sorted(p.name for p in (out_dir / obj / filter_name).glob(
        '*_[1-4].fits'))


@pytest.fixture
def two_channel_raw(raw_dir):
    """LBCB g-SLOAN and LBCR r-SLOAN, each one object + three flats."""
    _object(raw_dir, 'lbcb.20230101.000001.fits', 'g-SLOAN')
    _flats(raw_dir, 'lbcb', 'g-SLOAN')
    _object(raw_dir, 'lbcr.20230101.000001.fits', 'r-SLOAN')
    _flats(raw_dir, 'lbcr', 'r-SLOAN')
    return raw_dir


@pytest.mark.parametrize('use, skip', [('lbcb', 'lbcr'), ('lbcr', 'lbcb')])
def test_lbcgo_channel_selection(two_channel_raw, work_dir, use, skip):
    """lbcb=False / lbcr=False: only the other channel's frames are read."""
    filters = {'lbcb': 'g-SLOAN', 'lbcr': 'r-SLOAN'}
    out = work_dir / 'out'
    _run(two_channel_raw, out, **{skip: False})

    assert (out / f'flat.{filters[use]}.fits').is_file()
    assert not (out / f'flat.{filters[skip]}.fits').exists()
    assert _chip_files(out, 'NGC891', filters[use]) == \
        [f'{use}.20230101.000001_{c}.fits' for c in range(1, N_CHIPS + 1)]
    assert not (out / 'NGC891' / filters[skip]).exists()


def test_lbcgo_both_channels_by_default(two_channel_raw, work_dir):
    out = work_dir / 'out'
    _run(two_channel_raw, out)
    for use, filter_name in (('lbcb', 'g-SLOAN'), ('lbcr', 'r-SLOAN')):
        assert (out / f'flat.{filter_name}.fits').is_file()
        assert len(_chip_files(out, 'NGC891', filter_name)) == N_CHIPS


@pytest.fixture
def two_filter_raw(raw_dir):
    """One LBCB camera, two filters and two targets, flats for both."""
    _object(raw_dir, 'lbcb.20230101.000001.fits', 'g-SLOAN')
    _object(raw_dir, 'lbcb.20230101.000002.fits', 'V-BESSEL',
            object_name='J1419+4207')
    _flats(raw_dir, 'lbcb', 'g-SLOAN')
    _flats(raw_dir, 'lbcb', 'V-BESSEL', start=10)
    return raw_dir


def test_lbcgo_processes_every_object_filter(two_filter_raw, work_dir):
    """filter_names=None: each filter with object frames gets its own flat,
    and each target lands in its own <object>/<filter>/."""
    out = work_dir / 'out'
    _run(two_filter_raw, out)
    for filter_name in ('g-SLOAN', 'V-BESSEL'):
        with fits.open(out / f'flat.{filter_name}.fits') as hdul:
            assert hdul[0].header['NCOMBINE'] == 3
            assert hdul[0].header['FILTER'] == filter_name
    assert len(_chip_files(out, 'NGC891', 'g-SLOAN')) == N_CHIPS
    assert len(_chip_files(out, 'J1419+4207', 'V-BESSEL')) == N_CHIPS
    assert not (out / 'NGC891' / 'V-BESSEL').exists()
    assert not (out / 'J1419+4207' / 'g-SLOAN').exists()


def test_lbcgo_filter_names_restricts_filters(two_filter_raw, work_dir):
    out = work_dir / 'out'
    _run(two_filter_raw, out, filter_names=['V-BESSEL'])
    assert (out / 'flat.V-BESSEL.fits').is_file()
    assert not (out / 'flat.g-SLOAN.fits').exists()
    assert len(_chip_files(out, 'J1419+4207', 'V-BESSEL')) == N_CHIPS
    assert not (out / 'NGC891').exists()


def test_lbcgo_excludes_skyflattest_frames(raw_dir, work_dir):
    """Flats whose LBCOBNAM starts with 'SkyFlatTest' are not combined."""
    _object(raw_dir, 'lbcb.20230101.000001.fits', 'g-SLOAN')
    _flats(raw_dir, 'lbcb', 'g-SLOAN', n=3)
    _flats(raw_dir, 'lbcb', 'g-SLOAN', n=2, lbcobnam='SkyFlatTest',
           start=10)
    out = work_dir / 'out'
    _run(raw_dir, out)
    with fits.open(out / 'flat.g-SLOAN.fits') as hdul:
        assert hdul[0].header['NCOMBINE'] == 3


@pytest.mark.parametrize('kw', [{}, {'lbcr': False}],
                         ids=['empty', 'only-other-channel'])
def test_lbcgo_no_images_returns_none(raw_dir, work_dir, kw):
    """No raw frames of the requested channel(s): no error, nothing written."""
    if kw:
        _object(raw_dir, 'lbcr.20230101.000001.fits', 'r-SLOAN')
    out = work_dir / 'out'
    assert _run(raw_dir, out, **kw) is None
    assert list(out.iterdir()) == []


@pytest.fixture
def raw_with_bias(raw_dir):
    _object(raw_dir, 'lbcb.20230101.000001.fits', 'g-SLOAN')
    _flats(raw_dir, 'lbcb', 'g-SLOAN')
    for i in range(1, 4):
        write_lbc_file(raw_dir, f'lbcb.20230101.00010{i}.fits',
                       imagetyp='zero', object_name='Bias', lbcobnam='Bias',
                       pixel_value=500.0)
    return raw_dir


def test_lbcgo_bias_proc_writes_master_bias(raw_with_bias, work_dir):
    out = work_dir / 'out'
    _run(raw_with_bias, out, bias_proc=True)
    with fits.open(out / 'zero.fits') as hdul:
        assert len(hdul) == N_CHIPS + 1
        assert hdul[1].header['NCOMBINE'] == 3


@pytest.mark.xfail(strict=True, reason='lbcgo(bias_proc=True) makes '
                   'zero.fits but does not yet apply it to the object frames')
def test_lbcgo_bias_proc_subtracts_bias(raw_with_bias, work_dir):
    """The master bias (~450 ADU after overscan) is removed from the
    objects: the final chips of a run with bias_proc=True are ~450 ADU
    (divided by a flat normalized to ~1) below those of a run without."""
    _run(raw_with_bias, work_dir / 'plain')
    _run(raw_with_bias, work_dir / 'bias', bias_proc=True)
    name = 'NGC891/g-SLOAN/lbcb.20230101.000001_1.fits'
    plain = fits.getdata(work_dir / 'plain' / name)
    biased = fits.getdata(work_dir / 'bias' / name)
    assert np.median(plain - biased) == pytest.approx(450.0, abs=10.0)


def test_lbcgo_rebuilds_per_chip_normalized_flat(two_channel_raw, work_dir):
    """An existing flat.<filter>.fits from before mosaic-wide normalization
    (no FLATNORM) is rebuilt, with a visible LBCgoWarning, not reused."""
    import warnings
    from LBCgo.exceptions import LBCgoWarning
    out = work_dir / 'out'
    _run(two_channel_raw, out, lbcr=False)
    flat = out / 'flat.g-SLOAN.fits'
    with fits.open(flat, mode='update') as hdul:      # make it "legacy"
        del hdul[0].header['FLATNORM']
    # Second run in the same directory (fresh raw-derived products)
    for p in (out / 'NGC891').rglob('*.fits'):
        p.unlink()
    from LBCgo.lbcproc import _install_warning_filters
    with warnings.catch_warnings(record=True) as caught:
        warnings.resetwarnings()          # a user session's filters
        _install_warning_filters()
        _run(two_channel_raw, out, lbcr=False)
    assert fits.getheader(flat)['FLATNORM'] == 'MOSAIC'
    assert any(issubclass(w.category, LBCgoWarning) and
               'rebuilding' in str(w.message) for w in caught)


def test_flat_is_mosaic_normalized(tmp_path):
    from LBCgo.lbcproc import flat_is_mosaic_normalized
    f = tmp_path / 'flat.fits'
    fits.PrimaryHDU().writeto(f)
    assert not flat_is_mosaic_normalized(f)
    fits.setval(f, 'FLATNORM', value='MOSAIC')
    assert flat_is_mosaic_normalized(f)
    assert not flat_is_mosaic_normalized(tmp_path / 'missing.fits')


def _windowed_flat(raw_dir, name, lbcobnam='SkyFlat'):
    """A one-extension windowed readout (as the sky-flat exposure tests,
    a strip of chip 2), labelled like a normal sky flat."""
    p = write_lbc_file(raw_dir, name, imagetyp='flat', filter_name='g-SLOAN',
                       object_name='SkyFlat', lbcobnam=lbcobnam, n_chips=1,
                       ny=12, pixel_value=20000.0)
    return p


def test_partial_readouts_by_shape(raw_dir):
    from LBCgo.lbcproc import partial_readouts
    _object(raw_dir, 'lbcb.20230101.000001.fits', 'g-SLOAN')
    _flats(raw_dir, 'lbcb', 'g-SLOAN')
    _windowed_flat(raw_dir, 'lbcb.20230101.000300.fits')
    # A co-pointing style file: one chip, but full size -> not partial
    write_lbc_file(raw_dir, 'lbcb.20230101.000301.fits', n_chips=1)
    # LBCR frames are compared among themselves
    _object(raw_dir, 'lbcr.20230101.000001.fits', 'r-SLOAN', nx=120)
    (raw_dir / 'lbcb.20230101.000302.fits').write_bytes(b'not fits')
    names = sorted(p.name for p in raw_dir.iterdir())
    out = partial_readouts(str(raw_dir), names)
    assert sorted(out) == ['lbcb.20230101.000300.fits',
                           'lbcb.20230101.000302.fits']
    assert 'chip shape 100 x 12, full 100 x 50' in out['lbcb.20230101.000300.fits']
    assert out['lbcb.20230101.000302.fits'].startswith('unreadable')


def test_lbcgo_skips_unlabelled_partial_readout(raw_dir, work_dir):
    """A windowed flat not labelled SkyFlatTest is left out with a warning;
    before, make_flatfield tried to read chips it does not have."""
    from LBCgo.exceptions import LBCgoWarning
    _object(raw_dir, 'lbcb.20230101.000001.fits', 'g-SLOAN')
    _flats(raw_dir, 'lbcb', 'g-SLOAN')
    _windowed_flat(raw_dir, 'lbcb.20230101.000300.fits')
    out = work_dir / 'out'
    with pytest.warns(LBCgoWarning, match='partial.*000300'):
        _run(raw_dir, out)
    with fits.open(out / 'flat.g-SLOAN.fits') as hdul:
        assert hdul[0].header['NCOMBINE'] == 3


def test_partial_readouts_when_windows_outnumber_full_frames(raw_dir):
    """The full shape is the largest, not the most common: one science
    frame and one flat among five windows keep their place."""
    from LBCgo.lbcproc import partial_readouts
    _object(raw_dir, 'lbcb.20230101.000001.fits', 'g-SLOAN')
    _flats(raw_dir, 'lbcb', 'g-SLOAN', n=1)
    for k in range(5):
        _windowed_flat(raw_dir, f'lbcb.20230101.00030{k}.fits')
    names = sorted(p.name for p in raw_dir.iterdir())
    out = partial_readouts(str(raw_dir), names)
    assert sorted(out) == [f'lbcb.20230101.00030{k}.fits' for k in range(5)]


def test_lbcgo_skips_unreadable_raw_file(raw_dir, work_dir):
    """A corrupt file in the raw directory is reported and skipped; it
    used to stop the header scan."""
    from LBCgo.exceptions import LBCgoWarning
    _object(raw_dir, 'lbcb.20230101.000001.fits', 'g-SLOAN')
    _flats(raw_dir, 'lbcb', 'g-SLOAN')
    (raw_dir / 'lbcb.20230101.000999.fits').write_bytes(b'not a FITS file')
    out = work_dir / 'out'
    with pytest.warns(LBCgoWarning, match='000999.fits \\(unreadable'):
        _run(raw_dir, out)
    assert (out / 'flat.g-SLOAN.fits').is_file()
    assert len(_chip_files(out, 'NGC891', 'g-SLOAN')) == N_CHIPS


def test_lbcgo_skyflattest_windows_skipped_silently(raw_dir, work_dir):
    """Labelled SkyFlatTest windows are expected: no warning for them."""
    import warnings as _w
    from LBCgo.exceptions import LBCgoWarning
    _object(raw_dir, 'lbcb.20230101.000001.fits', 'g-SLOAN')
    _flats(raw_dir, 'lbcb', 'g-SLOAN')
    _windowed_flat(raw_dir, 'lbcb.20230101.000300.fits',
                   lbcobnam='SkyFlatTest_1')
    with _w.catch_warnings(record=True) as caught:
        _w.simplefilter('always')
        _run(raw_dir, work_dir / 'out')
    assert not [c for c in caught if issubclass(c.category, LBCgoWarning)
                and 'partial' in str(c.message)]


# ---------------------------------------------------------------------------
# A3: a filter without a usable flat is skipped, not the end of the run
# ---------------------------------------------------------------------------

@pytest.fixture
def saturated_r_raw(raw_dir):
    """g-SLOAN with good flats; r-SLOAN whose flats are all saturated."""
    _object(raw_dir, 'lbcb.20230101.000001.fits', 'g-SLOAN')
    _flats(raw_dir, 'lbcb', 'g-SLOAN')
    _object(raw_dir, 'lbcb.20230101.000002.fits', 'r-SLOAN')
    for i in range(3):
        write_lbc_file(raw_dir, f'lbcb.20230101.00031{i}.fits',
                       imagetyp='flat', filter_name='r-SLOAN',
                       object_name='SkyFlat', lbcobnam='SkyFlat',
                       pixel_value=60000.0)
    return raw_dir


def _lbcgo_warnings(caught):
    from LBCgo.exceptions import LBCgoWarning
    return [str(c.message) for c in caught
            if issubclass(c.category, LBCgoWarning)]


@pytest.mark.parametrize('order', [None, ['r-SLOAN', 'g-SLOAN']])
def test_lbcgo_skips_filter_with_saturated_flats(saturated_r_raw, work_dir,
                                                  order):
    """All r flats saturated: r is skipped with a warning naming its science
    frames, and g is still reduced, whichever filter comes first."""
    import warnings as _w
    out = work_dir / 'out'
    with _w.catch_warnings(record=True) as caught:
        _w.simplefilter('always')
        _run(saturated_r_raw, out, filter_names=order)
    msgs = _lbcgo_warnings(caught)
    assert any('No master flat for r-SLOAN' in m and 'saturated' in m
               for m in msgs)
    assert any('Skipping filter r-SLOAN' in m and
               'lbcb.20230101.000002.fits' in m for m in msgs)
    assert len(_chip_files(out, 'NGC891', 'g-SLOAN')) == N_CHIPS
    assert not (out / 'NGC891' / 'r-SLOAN').exists()
    assert not (out / 'flat.r-SLOAN.fits').exists()


def test_lbcgo_skips_filter_without_flats(raw_dir, work_dir):
    """Object frames in a filter with no sky flats at all: skipped too."""
    import warnings as _w
    _object(raw_dir, 'lbcb.20230101.000001.fits', 'g-SLOAN')
    _flats(raw_dir, 'lbcb', 'g-SLOAN')
    _object(raw_dir, 'lbcb.20230101.000002.fits', 'i-SLOAN')
    out = work_dir / 'out'
    with _w.catch_warnings(record=True) as caught:
        _w.simplefilter('always')
        _run(raw_dir, out)
    msgs = _lbcgo_warnings(caught)
    assert any('no sky flats' in m and 'i-SLOAN' in m for m in msgs)
    assert any('Skipping filter i-SLOAN' in m for m in msgs)
    assert len(_chip_files(out, 'NGC891', 'g-SLOAN')) == N_CHIPS


def test_lbcgo_failed_rebuild_does_not_reuse_old_flat(saturated_r_raw,
                                                      work_dir):
    """A per-chip-normalized flat.r-SLOAN.fits is rebuilt; when the rebuild
    finds no usable flats, the filter is skipped, not reduced with the old
    master."""
    from conftest import write_master_flat
    out = work_dir / 'out'
    out.mkdir()
    write_master_flat(out, filter_name='r-SLOAN')       # no FLATNORM
    with pytest.warns(Warning):
        _run(saturated_r_raw, out)
    assert not (out / 'NGC891' / 'r-SLOAN').exists()
    assert len(_chip_files(out, 'NGC891', 'g-SLOAN')) == N_CHIPS
