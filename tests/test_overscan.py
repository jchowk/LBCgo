"""
Tests for go_overscan() in lbcproc.py.

Synthetic LBC data: NX=100 cols, NY=50 rows per chip.
  BIASSEC = [81:100,1:50]  →  20 overscan columns
  TRIMSEC = [1:80,1:50]    →  80 science columns
After trim: output shape = (50, 80).
"""

from pathlib import Path

from astropy.io import fits

from conftest import NX_SCIENCE, NY, N_CHIPS


def test_overscan_output_files(overscan_files):
    """return_files=True gives the *_over.fits names, which exist."""
    assert isinstance(overscan_files, list) and len(overscan_files) > 0
    for f in overscan_files:
        assert f.endswith('_over.fits'), f
        assert Path(f).exists(), f


def test_overscan_output_structure(overscan_files):
    """Primary + 4 chips (default lbc_chips=True), each trimmed to the
    science region and stored as 32-bit float."""
    with fits.open(overscan_files[0]) as hdul:
        assert len(hdul) == N_CHIPS + 1
        for ext in range(1, len(hdul)):
            assert hdul[ext].data.shape == (NY, NX_SCIENCE), ext
            dt = hdul[ext].data.dtype
            assert dt.kind == 'f' and dt.itemsize == 4, (ext, dt)


def test_overscan_removes_header_keywords(overscan_files):
    """Section keywords, ROTANGLE and the duplicate C*A astrometric keywords
    (e.g. CTYPE1A, which confuse SCAMP/SWarp) are removed from every chip."""
    with fits.open(overscan_files[0]) as hdul:
        for ext in range(1, len(hdul)):
            hdr = hdul[ext].header
            for key in ('BIASSEC', 'TRIMSEC', 'DATASEC', 'ROTANGLE'):
                assert key not in hdr, (ext, key)
            cstar_a = [k for k in hdr.keys()
                       if len(k) > 2 and k.startswith('C') and k.endswith('A')]
            assert cstar_a == [], (ext, cstar_a)


def test_overscan_subset_chips(ic_with_flats, work_dir, raw_dir):
    """lbc_chips=[1,3] → only 2 science extensions in output."""
    from LBCgo.lbcproc import go_overscan
    files = go_overscan(ic_with_flats,
                        lbc_chips=[1, 3],
                        image_directory=str(work_dir) + '/',
                        raw_directory=str(raw_dir) + '/',
                        verbose=False,
                        return_files=True)
    assert len(files) > 0
    with fits.open(work_dir / files[0]) as hdul:
        assert len(hdul) == 3, \
            f"Expected 3 HDUs (primary + chips 1,3), got {len(hdul)}"


def test_overscan_objects_only_skips_flats(ic_with_flats, work_dir, raw_dir):
    """objects_only=True (default) must skip flat frames.

    Fixture has 1 object + 3 flats.  Only the object should be overscan'd.
    """
    from LBCgo.lbcproc import go_overscan
    files = go_overscan(ic_with_flats,
                        objects_only=True,
                        image_directory=str(work_dir) + '/',
                        raw_directory=str(raw_dir) + '/',
                        verbose=False,
                        return_files=True)
    assert len(files) == 1, \
        f"Expected 1 overscan'd object file, got {len(files)}"
