"""
Tests for go_extractchips() in lbcproc.py.

go_extractchips() reads *_flat.fits MEF files and writes one single-chip
file per chip: *_1.fits, *_2.fits, *_3.fits, *_4.fits.
The input flat files are moved to a data/ subdirectory.
"""

import pytest
import numpy as np
from pathlib import Path
from astropy.io import fits

from conftest import N_CHIPS, NX_SCIENCE, write_lbc_file


# ---------------------------------------------------------------------------
# Fixture: a filter subdirectory containing one flat-fielded MEF file
# ---------------------------------------------------------------------------

@pytest.fixture
def filter_dir(tmp_path):
    """Isolated filter directory — avoids sharing state with work_dir."""
    d = tmp_path / 'NGC891' / 'g-SLOAN'
    d.mkdir(parents=True)
    return d


@pytest.fixture
def flat_file(filter_dir):
    """One synthetic flat-fielded MEF file in filter_dir.

    Uses NX_SCIENCE columns (no overscan) to simulate post-flatfield data.
    """
    return write_lbc_file(filter_dir, 'lbcb.20230101.000001_flat.fits',
                          imagetyp='object', filter_name='g-SLOAN',
                          object_name='NGC891', nx=NX_SCIENCE)


def test_extractchips_writes_one_file_per_chip(filter_dir, flat_file):
    """*_1.fits ... *_4.fits, each primary + 1 chip with NEXTEND = 1, and
    each holding the data of its own source extension; return_files=True
    lists them."""
    from LBCgo.lbcproc import go_extractchips
    with fits.open(flat_file) as src:
        source = {chip: src[chip].data.copy()
                  for chip in range(1, N_CHIPS + 1)}
    # Chips must differ, or a swapped order would go unnoticed
    assert not np.allclose(source[1], source[2])

    files = go_extractchips([str(filter_dir) + '/'],
                            verbose=False, return_files=True)
    assert isinstance(files, list) and len(files) == N_CHIPS
    assert sorted(p.name for p in filter_dir.glob('*_[1-4].fits')) == \
        [f'lbcb.20230101.000001_{chip}.fits' for chip in range(1, N_CHIPS + 1)]
    for f in files:
        assert Path(f).exists(), f
    for chip in range(1, N_CHIPS + 1):
        with fits.open(filter_dir / f'lbcb.20230101.000001_{chip}.fits') as out:
            assert len(out) == 2, chip
            assert out[0].header['NEXTEND'] == 1, chip
            np.testing.assert_array_equal(out[1].data, source[chip])


# ---------------------------------------------------------------------------
# Input file moved to data/
# ---------------------------------------------------------------------------

def test_extractchips_moves_flat_to_data_dir(filter_dir, flat_file):
    """The input *_flat.fits must be moved to a data/ directory."""
    from LBCgo.lbcproc import go_extractchips
    go_extractchips([str(filter_dir) + '/'], verbose=False)

    # File should no longer be in filter_dir
    assert not flat_file.exists(), \
        f"{flat_file.name} should have been moved out of filter_dir"

    # It should exist somewhere under a data/ directory
    found = list(Path('.').rglob('data/lbcb.20230101.000001_flat.fits'))
    assert len(found) > 0, \
        "Moved flat file not found under any data/ directory"


# ---------------------------------------------------------------------------
# Subset chips
# ---------------------------------------------------------------------------

def test_extractchips_subset_chips(filter_dir, flat_file):
    """lbc_chips=[1,3] must produce only *_1.fits and *_3.fits."""
    from LBCgo.lbcproc import go_extractchips
    go_extractchips([str(filter_dir) + '/'], lbc_chips=[1, 3], verbose=False)

    assert (filter_dir / 'lbcb.20230101.000001_1.fits').exists()
    assert (filter_dir / 'lbcb.20230101.000001_3.fits').exists()
    assert not (filter_dir / 'lbcb.20230101.000001_2.fits').exists()
    assert not (filter_dir / 'lbcb.20230101.000001_4.fits').exists()


# ---------------------------------------------------------------------------
# Single-string input
# ---------------------------------------------------------------------------

def test_extractchips_single_dir_as_string(filter_dir, flat_file):
    """Passing a single string (not a list) must work without error."""
    from LBCgo.lbcproc import go_extractchips
    # Pass string, not list
    go_extractchips(str(filter_dir) + '/', verbose=False)
    assert (filter_dir / 'lbcb.20230101.000001_1.fits').exists()


def test_extractchips_writes_standard_obs_keywords(filter_dir):
    """Chip images carry MJD-OBS/DATE-OBS copied from LBC's MJD_OBS/DATE_OBS
    (in the primary header), so SCAMP gets the observation epoch."""
    from LBCgo.lbcproc import go_extractchips
    p = write_lbc_file(filter_dir, 'lbcb.20230101.000002_flat.fits',
                       imagetyp='object', filter_name='g-SLOAN',
                       object_name='NGC891', nx=NX_SCIENCE)
    with fits.open(p, mode='update') as hdul:
        hdul[0].header['MJD_OBS'] = 59945.25
        hdul[0].header['DATE_OBS'] = '2023-01-01T06:00:00.000'
    chips = go_extractchips([str(filter_dir) + '/'], verbose=False,
                            return_files=True)
    assert chips
    for chip_file in chips:
        hdr = fits.getheader(chip_file, 1)
        assert hdr['MJD-OBS'] == 59945.25
        assert hdr['DATE-OBS'] == '2023-01-01T06:00:00.000'
