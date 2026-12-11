"""
Raw LBC frames store uint16 data (BITPIX 16, BZERO 32768) with BLANK = 0.
astropy turns the stored value 0, a physical 32768 ADU, into NaN unless
the file is read with ``ignore_blank=True``. Before the fix, those NaNs
made `make_flatfield` reject every flat that contained one (on the NGC 891
2014-11 data, every B-BESSEL flat on chips 1 and 4), and they reached the
science chips.
"""

import numpy as np
import pytest
from astropy.io import fits
from astropy.nddata import CCDData
import astropy.units as u

from conftest import LBC_KEYWORDS, make_lbc_hdu, NX_SCIENCE

BLANK_ADU = 32768
# Science pixels set to exactly 32768 ADU, (row, col) in 0-indexed numpy order
PLANTED = [(5, 10), (20, 40), (33, 77)]


def write_raw_blank_file(directory, filename, pixel_value=32000.0, **kwargs):
    """Write a synthetic LBC frame the way real raw frames are stored:
    uint16 chips (astropy writes BITPIX 16 + BZERO 32768) with BLANK = 0, and
    a few science pixels at exactly 32768 ADU."""
    hdul = make_lbc_hdu(pixel_value=pixel_value, **kwargs)
    out = [hdul[0]]
    for hdu in hdul[1:]:
        data = np.clip(np.round(hdu.data), 0, 65535).astype(np.uint16)
        for (y, x) in PLANTED:
            data[y, x] = BLANK_ADU
        hdr = hdu.header.copy()
        for key in ('BZERO', 'BSCALE', 'BITPIX'):
            hdr.remove(key, ignore_missing=True)
        new = fits.ImageHDU(data=data, header=hdr)
        new.header['BLANK'] = 0
        out.append(new)
    path = directory / filename
    fits.HDUList(out).writeto(path, overwrite=True)
    return path


def test_fixture_reproduces_astropy_blank_nans(raw_dir):
    """Sanity check of the fixture: a plain read gives NaN at 32768 ADU."""
    path = write_raw_blank_file(raw_dir, 'lbcb.20141120.000001.fits')
    with fits.open(path) as hdul:
        assert hdul[1].header['BLANK'] == 0
        assert hdul[1].header['BZERO'] == 32768
    data = CCDData.read(path, 1, unit=u.adu).data
    assert np.isnan(data).sum() == len(PLANTED)


def test_read_raw_chip_keeps_32768(raw_dir):
    """read_raw_chip returns the planted pixels as 32768 ADU, with no NaN,
    and drops BLANK from the header."""
    from LBCgo.headers import read_raw_chip
    path = write_raw_blank_file(raw_dir, 'lbcb.20141120.000001.fits')
    ccd = read_raw_chip(str(path), 2)
    assert not np.isnan(ccd.data).any()
    for (y, x) in PLANTED:
        assert ccd.data[y, x] == BLANK_ADU
    assert 'BLANK' not in ccd.header
    assert ccd.unit == u.adu


def test_make_flatfield_keeps_frames_with_32768_pixels(work_dir, raw_dir):
    """Flats with 32768-ADU pixels are combined, not rejected, and the master
    has no NaN (before the fix: no flat at all, make_flatfield returned None)."""
    from LBCgo.lbcproc import make_flatfield
    from LBCgo.headers import HeaderCollection
    for i in range(1, 4):
        write_raw_blank_file(raw_dir, f'lbcb.20141120.00010{i}.fits',
                             imagetyp='flat', filter_name='B-BESSEL',
                             object_name='SkyFlat', lbcobnam='SkyFlat')
    ic = HeaderCollection(str(raw_dir), keywords=LBC_KEYWORDS)
    result = make_flatfield(ic, filter_name='B-BESSEL',
                            image_directory=str(work_dir) + '/',
                            raw_directory=str(raw_dir) + '/', verbose=False)
    assert result is not None
    with fits.open(work_dir / 'flat.B-BESSEL.fits') as hdul:
        assert hdul[0].header['NCOMBINE'] == 3
        for hdu in hdul[1:]:
            assert not np.isnan(hdu.data).any()


def test_go_overscan_output_has_no_nan(work_dir, raw_dir):
    """Science frames keep their 32768-ADU pixels through go_overscan."""
    from LBCgo.lbcproc import go_overscan
    from LBCgo.headers import HeaderCollection
    write_raw_blank_file(raw_dir, 'lbcb.20141120.000201.fits',
                         imagetyp='object', filter_name='B-BESSEL')
    ic = HeaderCollection(str(raw_dir), keywords=LBC_KEYWORDS)
    files = go_overscan(ic, image_directory=str(work_dir) + '/',
                        raw_directory=str(raw_dir) + '/', verbose=False,
                        return_files=True)
    assert len(files) == 1
    with fits.open(work_dir / files[0]) as hdul:
        for hdu in hdul[1:]:
            assert not np.isnan(hdu.data).any()
            # Planted pixels (all in the science region) are 32768 ADU minus
            # the ~50 ADU overscan level of the synthetic frames
            for (y, x) in PLANTED:
                assert x < NX_SCIENCE
                assert abs(hdu.data[y, x] - (BLANK_ADU - 50.)) < 15.
