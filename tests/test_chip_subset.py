"""
Reductions with a subset of the chips, and frames with a blank IMAGETYP.

Both occur in the 2011-05-04 data: LBCR chip 3 was off-line (its extension
is present, filled with a constant), and IMAGETYP is blank for one target.
Files made from a subset hold only those chips, so the extension number is
not the chip number.
"""

import numpy as np
import pytest
from astropy.io import fits

from conftest import write_lbc_file

from LBCgo import lbcproc
from LBCgo.exceptions import LBCgoWarning
from LBCgo.headers import HeaderCollection, chip_extension, science_files

# Science levels, distinct per chip, so that a swapped chip is noticed
LEVEL = {1: 1000., 2: 2000., 3: 3000., 4: 4000.}


def _write(raw_dir, name, scale=1., dead=(), imagetyp='object',
           object_name='NGC891'):
    path = write_lbc_file(raw_dir, name, imagetyp=imagetyp,
                          object_name=object_name, lbcobnam=object_name)
    with fits.open(path, mode='update') as hdul:
        for chip in range(1, 5):
            data = hdul[chip].data
            if chip in dead:
                data[:] = 2.            # as LBCR chip 3 in 2011-05
            else:
                data[:, :80] += LEVEL[chip] * scale - 5000.
            hdul[chip].header['EXTNAME'] = f'LBCCHIP{chip}'
    return path


def _raw(raw_dir, imagetyp='object', dead=()):
    """One science frame (flat field x LEVEL) and three flats of 20000 ADU."""
    _write(raw_dir, 'lbcr.20110504.000001.fits', imagetyp=imagetyp, dead=dead)
    for i in range(3):
        write_lbc_file(raw_dir, f'lbcr.20110504.00020{i}.fits',
                       imagetyp='flat', object_name='SkyFlat',
                       lbcobnam='SkyFlat', pixel_value=20000. * (1 + 0.1 * i))


def _run(raw_dir, out, **kw):
    out.mkdir(exist_ok=True)
    lbcproc.lbcgo(raw_directory=str(raw_dir), image_directory=str(out),
                  do_astrometry=False, clean=False, verbose=False, **kw)
    return {int(p.stem[-1]): p for p in
            (out / 'NGC891' / 'g-SLOAN').glob('*_[1-4].fits')}


@pytest.mark.parametrize('chips', [[1, 2, 4], [1, 3, 4], [2, 3], [4]])
def test_lbcgo_chip_subset(raw_dir, work_dir, chips):
    """Each per-chip file holds its own chip, with its own sidecars."""
    _raw(raw_dir, dead={3} - set(chips))
    files = _run(raw_dir, work_dir / 'out', lbc_chips=chips)
    assert sorted(files) == chips
    for chip, path in files.items():
        with fits.open(path) as hdul:
            # The synthetic flat has the same level on every chip; the
            # overscan (50) is removed from science and flat alike
            assert np.median(hdul[1].data) == pytest.approx(LEVEL[chip] - 50,
                                                            rel=0.02)
        for kind in ('mask', 'weight'):
            assert path.with_suffix(f'.{kind}.fits').is_file()


def test_bias_chip_subset(raw_dir, work_dir, three_bias_files):
    """Master bias and its subtraction with chips [1, 2, 4]."""
    chips = [1, 2, 4]
    _write(raw_dir, 'lbcb.20230101.000001.fits')
    keys = ['object', 'filter', 'imagetyp']
    ic = HeaderCollection(str(raw_dir), keywords=keys)
    kw = dict(lbc_chips=chips, image_directory=str(work_dir), verbose=False)
    lbcproc.make_bias(ic, raw_directory=str(raw_dir), **kw)
    over = lbcproc.go_overscan(ic, raw_directory=str(raw_dir), **kw)
    zeroed, = lbcproc.go_bias(over, input_directory=str(work_dir),
                              bias_directory=str(work_dir),
                              return_files=True, **kw)
    for ext, chip in enumerate(chips, start=1):
        # science - 50 (overscan) - (500 - 50) (bias above its overscan)
        assert np.median(fits.getdata(work_dir / zeroed, ext)) == \
            pytest.approx(LEVEL[chip] - 500, rel=0.03)


def test_flat_of_fewer_chips_is_rebuilt(raw_dir, work_dir):
    """An existing master flat without a requested chip is remade."""
    _raw(raw_dir)
    out = work_dir / 'out'
    _run(raw_dir, out, lbc_chips=[1, 2, 4])
    with pytest.warns(LBCgoWarning, match='does not contain chip 3'):
        files = _run(raw_dir, out)
    assert sorted(files) == [1, 2, 3, 4]


def test_flat_of_more_chips_is_reused(raw_dir, work_dir):
    _raw(raw_dir)
    out = work_dir / 'out'
    _run(raw_dir, out)
    before = (out / 'flat.g-SLOAN.fits').stat().st_mtime_ns
    files = _run(raw_dir, out, lbc_chips=[1, 2, 4])
    assert (out / 'flat.g-SLOAN.fits').stat().st_mtime_ns == before
    assert np.median(fits.getdata(files[4], 1)) == pytest.approx(
        LEVEL[4] - 50, rel=0.02)


@pytest.mark.parametrize('filter_names', [None, ['g-SLOAN']])
def test_blank_imagetyp_is_reduced_with_warning(raw_dir, work_dir,
                                                filter_names):
    _raw(raw_dir, imagetyp='')
    with pytest.warns(LBCgoWarning, match='1 frame.*blank IMAGETYP'):
        files = _run(raw_dir, work_dir / 'out', filter_names=filter_names)
    assert sorted(files) == [1, 2, 3, 4]


def test_science_files_leaves_out_untyped_calibrations(raw_dir):
    names = {'a.fits': ('object', 'NGC891'), 'b.fits': ('', 'J1717+2814'),
             'c.fits': ('', 'SkyFlat'), 'd.fits': ('', ''),
             'e.fits': ('flat', 'SkyFlat'), 'f.fits': ('zero', 'Bias')}
    for name, (typ, obj) in names.items():
        write_lbc_file(raw_dir, name, imagetyp=typ, object_name=obj)
    ic = HeaderCollection(str(raw_dir), keywords=['object', 'imagetyp'])
    assert science_files(ic).tolist() == ['a.fits', 'b.fits']


def test_chip_extension(tmp_path):
    def write(names):
        fits.HDUList([fits.PrimaryHDU()] + [
            fits.ImageHDU(np.zeros((2, 2)), name=n) for n in names]).writeto(
                tmp_path / 'x.fits', overwrite=True)
        return tmp_path / 'x.fits'
    assert chip_extension(write(['LBCCHIP1', 'LBCCHIP2', 'LBCCHIP4']), 4) == 3
    with pytest.raises(ValueError, match='does not contain chip 3'):
        chip_extension(tmp_path / 'x.fits', 3)
    assert chip_extension(write(['', '', '', '']), 4) == 4   # unnamed
