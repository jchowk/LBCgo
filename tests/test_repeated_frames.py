"""Raw directories holding more than one copy of an exposure."""

import gzip
import shutil

import pytest
from astropy.io import fits

from conftest import write_lbc_file

from LBCgo import lbcproc
from LBCgo.exceptions import LBCgoWarning

SCIENCE = 'lbcb.20230101.000001.fits'


def _raw(raw_dir):
    write_lbc_file(raw_dir, SCIENCE, imagetyp='object', object_name='NGC891',
                   lbcobnam='NGC891')
    for i in range(3):
        write_lbc_file(raw_dir, f'lbcb.20230101.00020{i}.fits',
                       imagetyp='flat', object_name='SkyFlat',
                       lbcobnam='SkyFlat', pixel_value=20000. * (1 + 0.1 * i))


def _gzip(src, dst):
    with open(src, 'rb') as fin, gzip.open(dst, 'wb') as fout:
        shutil.copyfileobj(fin, fout)


def _run(raw_dir, out):
    out.mkdir()
    lbcproc.lbcgo(raw_directory=str(raw_dir), image_directory=str(out),
                  do_astrometry=False, clean=False, verbose=False)
    return sorted(p.name for p in
                  (out / 'NGC891' / 'g-SLOAN').glob('*_[1-4].fits'))


ONE_EXPOSURE = [f'lbcb.20230101.000001_{c}.fits' for c in range(1, 5)]


def test_repeated_frames_names():
    a, b = 'lbcr.20110504.105112', 'lbcr.20110504.105206'
    names = [f'{a}.fits.gz.1', f'{a}.fits.gz', f'{a}.fits.gz.2',
             f'{b} (1).fits.gz', f'{b} copy.fits.gz', f'{b}.fits.gz',
             'lbcb.20110504.105112.fits.gz']       # other camera: not a copy
    assert lbcproc.repeated_frames(names) == {
        f'{a}.fits.gz.1': f'{a}.fits.gz', f'{a}.fits.gz.2': f'{a}.fits.gz',
        f'{b} (1).fits.gz': f'{b}.fits.gz',
        f'{b} copy.fits.gz': f'{b}.fits.gz'}
    assert lbcproc.repeated_frames([f'{a}.fits.gz.1', f'{b}.fits']) == {}


@pytest.mark.parametrize('copy', ['{0}.gz', '{0}.gz.1', '{0}.1',
                                  'lbcb.20230101.000001 (1).fits'])
def test_repeated_science_frame_is_used_once(raw_dir, work_dir, copy):
    _raw(raw_dir)
    name = copy.format(SCIENCE)
    (_gzip if '.gz' in name else shutil.copy)(raw_dir / SCIENCE, raw_dir / name)
    with pytest.warns(LBCgoWarning, match='Skipping 1 repeated raw frame'):
        assert _run(raw_dir, work_dir / 'out') == ONE_EXPOSURE


def test_repeated_flat_is_combined_once(raw_dir, work_dir):
    _raw(raw_dir)
    flat = raw_dir / 'lbcb.20230101.000200.fits'
    _gzip(flat, f'{flat}.gz.1')
    with pytest.warns(LBCgoWarning, match='repeated raw frame'):
        _run(raw_dir, work_dir / 'out')
    assert fits.getheader(work_dir / 'out' /
                          'flat.g-SLOAN.fits')['NCOMBINE'] == 3


def test_good_copy_is_used_if_the_first_is_unreadable(raw_dir, work_dir):
    _raw(raw_dir)
    _gzip(raw_dir / SCIENCE, raw_dir / f'{SCIENCE}.gz.1')
    (raw_dir / SCIENCE).write_bytes(b'')           # failed download
    with pytest.warns(LBCgoWarning, match='unreadable'):
        assert _run(raw_dir, work_dir / 'out') == ONE_EXPOSURE
