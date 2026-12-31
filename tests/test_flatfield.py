"""
Tests for make_flatfield() and go_flatfield() in lbcproc.py.

make_flatfield(): median-combines sky-flat frames per filter, writes flat.{filter}.fits.
go_flatfield():   divides object frames by the master flat.
"""

import pytest
import numpy as np
from pathlib import Path
from astropy.io import fits
from ccdproc import ImageFileCollection

from conftest import (N_CHIPS, NX_SCIENCE, LBC_KEYWORDS, write_lbc_file,
                      write_master_flat)


# ---------------------------------------------------------------------------
# make_flatfield: output file creation
# ---------------------------------------------------------------------------

def test_make_flat_creates_output_file(ic_with_flats, work_dir, raw_dir):
    """make_flatfield() must write flat.g-SLOAN.fits."""
    from LBCgo.lbcproc import make_flatfield
    make_flatfield(ic_with_flats,
                   filter_name='g-SLOAN',
                   image_directory=str(work_dir) + '/',
                   raw_directory=str(raw_dir) + '/',
                   verbose=False)
    assert (work_dir / 'flat.g-SLOAN.fits').exists()


def test_make_flat_filename_uses_filter(work_dir, raw_dir, three_flat_files):
    """Output filename must embed the filter name."""
    from LBCgo.lbcproc import make_flatfield
    # Write r-SLOAN flats
    for i in range(1, 3):
        write_lbc_file(raw_dir, f'lbcr.20230101.00030{i}.fits',
                       imagetyp='flat', filter_name='r-SLOAN',
                       object_name='SkyFlat', lbcobnam='SkyFlat',
                       pixel_value=18000.0)
    ic = ImageFileCollection(str(raw_dir), keywords=LBC_KEYWORDS)
    make_flatfield(ic, filter_name='r-SLOAN',
                   image_directory=str(work_dir) + '/',
                   raw_directory=str(raw_dir) + '/',
                   verbose=False)
    assert (work_dir / 'flat.r-SLOAN.fits').exists()
    assert not (work_dir / 'flat.g-SLOAN.fits').exists()


# ---------------------------------------------------------------------------
# make_flatfield: no flat frames → return None
# ---------------------------------------------------------------------------

def test_make_flat_no_matching_flats_returns_none(ic_with_flats, work_dir,
                                                   raw_dir):
    """Requesting a filter with no flat frames must return None."""
    from LBCgo.lbcproc import make_flatfield
    result = make_flatfield(ic_with_flats,
                            filter_name='i-SLOAN',   # not in fixture
                            image_directory=str(work_dir) + '/',
                            raw_directory=str(raw_dir) + '/',
                            verbose=False)
    assert result is None


# ---------------------------------------------------------------------------
# make_flatfield: saturation rejection
# ---------------------------------------------------------------------------

def test_make_flat_skips_saturated_frames(work_dir, raw_dir):
    """Flat frames with per-chip average > 55000 ADU must be excluded.

    We write 2 unsaturated flats + 1 saturated flat.
    NCOMBINE in primary header should be < 3 (= 2 unsaturated frames used,
    one per chip so NCOMBINE reflects chip 0 count = 2).
    """
    from LBCgo.lbcproc import make_flatfield

    # 2 good flats
    for i in range(1, 3):
        write_lbc_file(raw_dir, f'lbcb.20230101.00040{i}.fits',
                       imagetyp='flat', filter_name='g-SLOAN',
                       object_name='SkyFlat', lbcobnam='SkyFlat',
                       pixel_value=20000.0)
    # 1 saturated flat
    write_lbc_file(raw_dir, 'lbcb.20230101.000403.fits',
                   imagetyp='flat', filter_name='g-SLOAN',
                   object_name='SkyFlat', lbcobnam='SkyFlat',
                   pixel_value=60000.0)

    ic = ImageFileCollection(str(raw_dir), keywords=LBC_KEYWORDS)
    make_flatfield(ic, filter_name='g-SLOAN',
                   image_directory=str(work_dir) + '/',
                   raw_directory=str(raw_dir) + '/',
                   verbose=False)

    hdul = fits.open(work_dir / 'flat.g-SLOAN.fits')
    ncombine = hdul[0].header.get('NCOMBINE', None)
    hdul.close()

    assert ncombine is not None, "NCOMBINE missing from primary header"
    assert ncombine < 3, \
        f"Expected NCOMBINE < 3 (saturated frame excluded), got {ncombine}"


# ---------------------------------------------------------------------------
# make_flatfield: normalization box follows the chip shape (Stage A4)
# ---------------------------------------------------------------------------

def test_flat_norm_section_full_chip():
    """Central half of a trimmed LBC chip (4608 rows x 2048 columns)."""
    from LBCgo.lbcproc import flat_norm_section
    rows, cols = flat_norm_section((4608, 2048))
    assert (rows.start, rows.stop) == (1152, 3456)
    assert (cols.start, cols.stop) == (512, 1536)


@pytest.mark.parametrize('shape', [(50, 80), (51, 79), (3, 2), (1, 1)])
def test_flat_norm_section_small_shapes(shape):
    """Non-empty, on the chip, and centred for any shape."""
    from LBCgo.lbcproc import flat_norm_section
    section = flat_norm_section(shape)
    box = np.zeros(shape)[section]
    assert box.size > 0
    for sl, n in zip(section, shape):
        assert 0 <= sl.start < sl.stop <= n
        # Centred to within one pixel
        assert abs(sl.start - (n - sl.stop)) <= 1


def test_make_flat_normalizes_frames_of_different_level(work_dir, raw_dir):
    """Flats at 10k, 20k and 40k ADU combine to a master normalized to 1
    over the central box, with the pixel pattern preserved.

    With the old hard-coded box the section was empty on these chips, so the
    scale factors (and the master flat) were NaN.
    """
    from LBCgo.headers import HeaderCollection
    from LBCgo.lbcproc import make_flatfield, flat_norm_section

    rng = np.random.default_rng(3)
    ny, nx = 50, 80
    # Smooth illumination pattern, asymmetric so that the central box and
    # the whole chip have different means (~1 %)
    pattern = (0.9 + 0.2 * (np.arange(nx) / (nx - 1))**2)[None, :] \
        * np.ones((ny, 1))
    pattern /= pattern[flat_norm_section(pattern.shape)].mean()
    noise = 1e-3   # fractional, per pixel
    for i, level in enumerate([10000., 20000., 40000.], start=1):
        p = write_lbc_file(raw_dir, f'lbcb.20230101.00050{i}.fits',
                           imagetyp='flat', filter_name='g-SLOAN',
                           object_name='SkyFlat', lbcobnam='SkyFlat',
                           pixel_value=level)
        with fits.open(p, mode='update') as hdul:
            for chip in range(1, N_CHIPS + 1):
                data = hdul[chip].data
                data[:, :nx] = level * pattern * \
                    (1 + noise * rng.standard_normal((ny, nx)))
                data[:, nx:] = 0.0    # flat overscan

    ic = HeaderCollection(str(raw_dir), keywords=LBC_KEYWORDS)
    make_flatfield(ic, filter_name='g-SLOAN',
                   image_directory=str(work_dir) + '/',
                   raw_directory=str(raw_dir) + '/', verbose=False)

    with fits.open(work_dir / 'flat.g-SLOAN.fits') as hdul:
        assert hdul[0].header['NCOMBINE'] == 3
        for chip in range(1, N_CHIPS + 1):
            master = hdul[chip].data.astype(float)
            assert np.all(np.isfinite(master))
            # Median of 3 frames: per-pixel error ~ 1.25 * noise; the box
            # mean of 1/x adds a bias of order noise**2.
            assert np.abs(master - pattern).max() < 6 * 1.25 * noise
            box = master[flat_norm_section(master.shape)]
            assert box.mean() == pytest.approx(1.0, abs=1e-3)


# ---------------------------------------------------------------------------
# make_flatfield: header keywords
# ---------------------------------------------------------------------------

def test_make_flat_removes_bzero(ic_with_flats, work_dir, raw_dir):
    """BZERO must be absent from chip headers in the master flat."""
    from LBCgo.lbcproc import make_flatfield
    make_flatfield(ic_with_flats, filter_name='g-SLOAN',
                   image_directory=str(work_dir) + '/',
                   raw_directory=str(raw_dir) + '/',
                   verbose=False)
    hdul = fits.open(work_dir / 'flat.g-SLOAN.fits')
    for ext in range(1, len(hdul)):
        assert 'BZERO' not in hdul[ext].header, \
            f"Ext {ext}: BZERO should be removed from master flat"
    hdul.close()


def test_make_flat_ncombine_in_primary_header(ic_with_flats, work_dir,
                                               raw_dir):
    """NCOMBINE must be set in the primary (ext 0) header."""
    from LBCgo.lbcproc import make_flatfield
    make_flatfield(ic_with_flats, filter_name='g-SLOAN',
                   image_directory=str(work_dir) + '/',
                   raw_directory=str(raw_dir) + '/',
                   verbose=False)
    hdul = fits.open(work_dir / 'flat.g-SLOAN.fits')
    assert 'NCOMBINE' in hdul[0].header, \
        "NCOMBINE missing from primary header of master flat"
    assert hdul[0].header['NCOMBINE'] == 3
    hdul.close()


# ---------------------------------------------------------------------------
# make_flatfield: data type and extensions
# ---------------------------------------------------------------------------

def test_make_flat_float32(ic_with_flats, work_dir, raw_dir):
    """Master flat chip data must be 32-bit float."""
    from LBCgo.lbcproc import make_flatfield
    make_flatfield(ic_with_flats, filter_name='g-SLOAN',
                   image_directory=str(work_dir) + '/',
                   raw_directory=str(raw_dir) + '/',
                   verbose=False)
    hdul = fits.open(work_dir / 'flat.g-SLOAN.fits')
    for ext in range(1, len(hdul)):
        dt = hdul[ext].data.dtype
        assert dt.kind == 'f' and dt.itemsize == 4, \
            f"Ext {ext}: expected 32-bit float, got {dt}"
    hdul.close()


def test_make_flat_four_chip_extensions(ic_with_flats, work_dir, raw_dir):
    """Master flat must have primary + 4 chip extensions."""
    from LBCgo.lbcproc import make_flatfield
    make_flatfield(ic_with_flats, filter_name='g-SLOAN',
                   image_directory=str(work_dir) + '/',
                   raw_directory=str(raw_dir) + '/',
                   verbose=False)
    hdul = fits.open(work_dir / 'flat.g-SLOAN.fits')
    assert len(hdul) == N_CHIPS + 1, \
        f"Expected {N_CHIPS + 1} HDUs, got {len(hdul)}"
    hdul.close()


# ---------------------------------------------------------------------------
# go_flatfield: output filename
# ---------------------------------------------------------------------------
# NOTE: These tests use write_master_flat() to build the master flat directly
# rather than calling make_flatfield(), so that the expected flat is exact.

def test_go_flat_output_filename(overscan_files):
    """go_flatfield() output must be named *_flat.fits."""
    from LBCgo.lbcproc import go_flatfield

    over_dir = str(Path(overscan_files[0]).parent) + '/'
    write_master_flat(over_dir, filter_name='g-SLOAN')

    ic_over = ImageFileCollection(over_dir, keywords=LBC_KEYWORDS,
                                  filenames=[Path(f).name
                                             for f in overscan_files])
    flat_files = go_flatfield(ic_over,
                              flat_directory=over_dir,
                              image_directory=over_dir,
                              input_directory=over_dir,
                              cosmiccorrect=False,
                              verbose=False,
                              return_files=True)

    assert flat_files is not None and len(flat_files) > 0
    for f in flat_files:
        assert '_flat.fits' in f, f"Expected *_flat.fits, got {f}"


def test_go_flat_returns_filelist(overscan_files):
    """go_flatfield() with return_files=True returns existing paths."""
    from LBCgo.lbcproc import go_flatfield

    over_dir = str(Path(overscan_files[0]).parent) + '/'
    write_master_flat(over_dir, filter_name='g-SLOAN')

    ic_over = ImageFileCollection(over_dir, keywords=LBC_KEYWORDS,
                                  filenames=[Path(f).name
                                             for f in overscan_files])
    flat_files = go_flatfield(ic_over,
                              flat_directory=over_dir,
                              image_directory=over_dir,
                              input_directory=over_dir,
                              cosmiccorrect=False,
                              verbose=False,
                              return_files=True)

    assert isinstance(flat_files, list)
    for f in flat_files:
        assert Path(over_dir + f).exists(), f"Expected {f} to exist"


def test_go_flat_moves_input_to_data_dir(overscan_files):
    """go_flatfield() must move the input _over.fits file to data/."""
    from LBCgo.lbcproc import go_flatfield

    over_dir = str(Path(overscan_files[0]).parent) + '/'
    write_master_flat(over_dir, filter_name='g-SLOAN')

    over_name = Path(overscan_files[0]).name
    ic_over = ImageFileCollection(over_dir, keywords=LBC_KEYWORDS,
                                  filenames=[over_name])
    go_flatfield(ic_over,
                 flat_directory=over_dir,
                 image_directory=over_dir,
                 input_directory=over_dir,
                 cosmiccorrect=False,
                 verbose=False)

    # Original overscan file should no longer be in over_dir
    assert not Path(over_dir + over_name).exists(), \
        f"{over_name} should have been moved to data/"


# ---------------------------------------------------------------------------
# Mosaic-wide flat normalization: the relative response of the chips is kept
# in the master flat and divided out of the science frames.
# ---------------------------------------------------------------------------

# Relative sensitivity of chips 1-4 (QE x 1/gain), similar to LBCB g-SLOAN
CHIP_RATIO = np.array([0.86, 1.00, 0.94, 0.95])
OVERSCAN = 50.0


def _write_scaled_frames(raw_dir, names, levels, imagetyp, object_name,
                         lbcobnam, ratio=CHIP_RATIO, noise=1e-3, seed=7):
    """Raw frames whose chip k has signal level * ratio[k] (+ overscan).

    A pixel-scale pattern common to all chips is included so that the flat
    has structure as well as a chip-to-chip level.
    """
    rng = np.random.default_rng(seed)
    ny, nx = 50, 80
    pattern = (0.95 + 0.1 * (np.arange(nx) / (nx - 1)))[None, :] \
        * np.ones((ny, 1))
    paths = []
    for name, level in zip(names, levels):
        p = write_lbc_file(raw_dir, name, imagetyp=imagetyp,
                           filter_name='g-SLOAN', object_name=object_name,
                           lbcobnam=lbcobnam, pixel_value=level)
        with fits.open(p, mode='update') as hdul:
            for chip in range(1, N_CHIPS + 1):
                data = hdul[chip].data
                signal = level * ratio[chip - 1] * pattern
                data[:, :nx] = OVERSCAN + signal * \
                    (1 + noise * rng.standard_normal((ny, nx)))
                data[:, nx:] = OVERSCAN
        paths.append(p)
    return paths, pattern


def _make_mosaic_flat(work_dir, raw_dir, ratio=CHIP_RATIO, levels=None):
    from LBCgo.headers import HeaderCollection
    from LBCgo.lbcproc import make_flatfield
    levels = levels or [10000., 20000., 30000.]
    names = [f'lbcb.20230101.00060{i}.fits' for i in range(1, len(levels) + 1)]
    _, pattern = _write_scaled_frames(raw_dir, names, levels, 'flat',
                                      'SkyFlat', 'SkyFlat', ratio=ratio)
    ic = HeaderCollection(str(raw_dir), keywords=LBC_KEYWORDS)
    make_flatfield(ic, filter_name='g-SLOAN',
                   image_directory=str(work_dir) + '/',
                   raw_directory=str(raw_dir) + '/', verbose=False)
    return work_dir / 'flat.g-SLOAN.fits', pattern


def test_make_flat_keeps_relative_chip_response(work_dir, raw_dir):
    """Master flat chips sit at their relative sensitivity, chip 2 at ~1."""
    from LBCgo.lbcproc import flat_norm_section
    flat_path, pattern = _make_mosaic_flat(work_dir, raw_dir)
    box = flat_norm_section(pattern.shape)
    with fits.open(flat_path) as hdul:
        hdr = hdul[0].header
        assert hdr['FLATNORM'] == 'MOSAIC'
        assert hdr['FLATREF'] == 2
        assert hdr['NCOMBINE'] == 3
        for chip in range(1, N_CHIPS + 1):
            level = hdul[chip].data[box].mean() / pattern[box].mean()
            assert level == pytest.approx(CHIP_RATIO[chip - 1], abs=2e-3)
            assert hdr[f'FLTREL{chip}'] == pytest.approx(
                CHIP_RATIO[chip - 1], abs=2e-3)


def test_make_flat_skips_frame_with_saturated_reference_chip(work_dir,
                                                             raw_dir):
    """A frame whose reference chip (2) is saturated is dropped everywhere,
    so the remaining chips are not put on an unknown scale."""
    from LBCgo.headers import HeaderCollection
    from LBCgo.lbcproc import make_flatfield
    _write_scaled_frames(raw_dir,
                         [f'lbcb.20230101.00070{i}.fits' for i in (1, 2)],
                         [20000., 25000.], 'flat', 'SkyFlat', 'SkyFlat')
    # Third frame: chip 2 saturated, the other chips fine
    _write_scaled_frames(raw_dir, ['lbcb.20230101.000703.fits'], [40000.],
                         'flat', 'SkyFlat', 'SkyFlat',
                         ratio=np.array([0.86, 1.5, 0.94, 0.95]))
    ic = HeaderCollection(str(raw_dir), keywords=LBC_KEYWORDS)
    make_flatfield(ic, filter_name='g-SLOAN',
                   image_directory=str(work_dir) + '/',
                   raw_directory=str(raw_dir) + '/', verbose=False)
    with fits.open(work_dir / 'flat.g-SLOAN.fits') as hdul:
        assert hdul[0].header['NCOMBINE'] == 2
        for chip in range(1, N_CHIPS + 1):
            assert hdul[0].header[f'FLTREL{chip}'] == pytest.approx(
                CHIP_RATIO[chip - 1], abs=2e-3)


def _flatten_science(work_dir, raw_dir, sky=1500.):
    """Raw flats + science frames -> go_overscan -> go_flatfield."""
    from LBCgo.headers import HeaderCollection
    from LBCgo.lbcproc import go_overscan, go_flatfield
    _make_mosaic_flat(work_dir, raw_dir)
    _write_scaled_frames(raw_dir, ['lbcb.20230101.000801.fits'], [sky],
                         'object', 'NGC891', 'NGC891', seed=11)
    ic = HeaderCollection(str(raw_dir), keywords=LBC_KEYWORDS)
    over = go_overscan(ic, image_directory=str(work_dir) + '/',
                       raw_directory=str(raw_dir) + '/', verbose=False,
                       return_files=True)
    ic_over = HeaderCollection(str(work_dir), keywords=LBC_KEYWORDS,
                               filenames=[Path(f).name for f in over])
    flat_files = go_flatfield(ic_over, flat_directory=str(work_dir) + '/',
                              image_directory=str(work_dir) + '/',
                              input_directory=str(work_dir) + '/',
                              cosmiccorrect=False, verbose=False,
                              return_files=True)
    return work_dir / flat_files[0]


def test_go_flat_uniform_sky_across_chips(work_dir, raw_dir):
    """A uniform sky seen through chips of different sensitivity comes out
    at the same level on every chip (to the noise), i.e. one flux scale."""
    sky = 1500.
    out = _flatten_science(work_dir, raw_dir, sky=sky)
    with fits.open(out) as hdul:
        levels = np.array([np.median(hdul[c].data)
                           for c in range(1, N_CHIPS + 1)])
    # Common scale: all chips equal; chip 2 (the reference) at the sky level
    # times the pattern normalization, so compare to chip 2.
    assert levels / levels[1] == pytest.approx(np.ones(N_CHIPS), abs=3e-3)


def test_go_flat_weights_use_applied_flat(work_dir, raw_dir):
    """Weights follow the flat that was divided out: on a chip with
    sensitivity r, var(flattened) = (S r/g + (rn/g)^2) / r^2."""
    from LBCgo import masks as lbcmasks
    out = _flatten_science(work_dir, raw_dir, sky=1500.)
    with fits.open(lbcmasks.sidecar_name(str(out), 'weight')) as whdul, \
            fits.open(out) as hdul:
        for chip in range(1, N_CHIPS + 1):
            whdr = whdul[chip].header
            g, rn, s = whdr['GAIN'], whdr['RDNOISE'], whdr['SKYLEVEL']
            flat = fits.getdata(work_dir / 'flat.g-SLOAN.fits', chip)
            expected = lbcmasks.inverse_variance_weight(flat, s, g, rn)
            w = whdul[chip].data
            good = w > 0
            assert np.allclose(w[good], expected[good], rtol=1e-5)


def test_go_flat_legacy_flat_warns_and_normalizes_per_chip(overscan_files):
    """A master flat without FLATNORM = MOSAIC (made before the fix) is
    still usable, with a warning, using the old per-chip normalization."""
    from LBCgo.exceptions import LBCgoWarning
    from LBCgo.lbcproc import go_flatfield

    over_dir = str(Path(overscan_files[0]).parent) + '/'
    write_master_flat(over_dir, filter_name='g-SLOAN')
    ic_over = ImageFileCollection(over_dir, keywords=LBC_KEYWORDS,
                                  filenames=[Path(f).name
                                             for f in overscan_files])
    with pytest.warns(LBCgoWarning, match='not mosaic-normalized'):
        flat_files = go_flatfield(ic_over, flat_directory=over_dir,
                                  image_directory=over_dir,
                                  input_directory=over_dir,
                                  cosmiccorrect=False, verbose=False,
                                  return_files=True)
    assert flat_files


# ---------------------------------------------------------------------------
# LBCgo's warnings must survive lbcproc's import-time warning filters
# (lbcproc ignores every AstropyUserWarning). pytest.warns resets the
# filters, so these use warnings.catch_warnings, which keeps them.
# ---------------------------------------------------------------------------

def test_legacy_flat_warning_visible_under_lbcproc_filters(overscan_files):
    import warnings
    from astropy.utils.exceptions import AstropyUserWarning
    from LBCgo.exceptions import LBCgoWarning
    from LBCgo.lbcproc import go_flatfield       # installs its filters

    over_dir = str(Path(overscan_files[0]).parent) + '/'
    write_master_flat(over_dir, filter_name='g-SLOAN')   # no FLATNORM
    ic_over = ImageFileCollection(over_dir, keywords=LBC_KEYWORDS,
                                  filenames=[Path(f).name
                                             for f in overscan_files])
    from LBCgo.lbcproc import _install_warning_filters
    with warnings.catch_warnings(record=True) as caught:
        # Exactly the filters of a user session: Python's defaults (none
        # match these classes) plus lbcproc's. An AstropyUserWarning is
        # dropped...
        warnings.resetwarnings()
        _install_warning_filters()
        warnings.warn('astropy chatter', AstropyUserWarning)
        go_flatfield(ic_over, flat_directory=over_dir,
                     image_directory=over_dir, input_directory=over_dir,
                     cosmiccorrect=False, verbose=False)
    assert not any(issubclass(w.category, AstropyUserWarning)
                   for w in caught)
    # ...but LBCgo's own warning gets through
    assert any(issubclass(w.category, LBCgoWarning) and
               'not mosaic-normalized' in str(w.message) for w in caught)


# ---------------------------------------------------------------------------
# make_flatfield: why there is no flat (A3); the path when there is one
# ---------------------------------------------------------------------------

def _g_flats(raw_dir, values):
    return [write_lbc_file(raw_dir, f'lbcb.20230101.00050{i}.fits',
                           imagetyp='flat', filter_name='g-SLOAN',
                           object_name='SkyFlat', lbcobnam='SkyFlat',
                           pixel_value=v) for i, v in enumerate(values)]


def _make_g(raw_dir, work_dir):
    from LBCgo.lbcproc import make_flatfield
    ic = ImageFileCollection(str(raw_dir), keywords=LBC_KEYWORDS)
    return make_flatfield(ic, filter_name='g-SLOAN',
                          image_directory=str(work_dir) + '/',
                          raw_directory=str(raw_dir) + '/', verbose=False)


def test_make_flat_returns_path(work_dir, raw_dir):
    _g_flats(raw_dir, [20000.0, 21000.0])
    path = _make_g(raw_dir, work_dir)
    assert Path(path) == work_dir / 'flat.g-SLOAN.fits' and Path(path).exists()


def test_make_flat_all_saturated_warns(work_dir, raw_dir):
    from LBCgo.exceptions import LBCgoWarning
    _g_flats(raw_dir, [60000.0, 61000.0])
    with pytest.warns(LBCgoWarning, match=r'all 2 sky flat\(s\) rejected.*'
                                          r'saturated'):
        assert _make_g(raw_dir, work_dir) is None
    assert not (work_dir / 'flat.g-SLOAN.fits').exists()


def test_make_flat_chip_saturated_in_every_frame(work_dir, raw_dir):
    """Chip 3 saturated in every frame (reference chip 2 fine): no flat,
    since it would have no chip 3, with a warning naming the chip."""
    from LBCgo.exceptions import LBCgoWarning
    for f in _g_flats(raw_dir, [20000.0, 21000.0]):
        with fits.open(f, mode='update') as h:
            h[3].data[:, :NX_SCIENCE] = 62000.0
    with pytest.warns(LBCgoWarning, match=r'chip\(s\) 3'):
        assert _make_g(raw_dir, work_dir) is None
    assert not (work_dir / 'flat.g-SLOAN.fits').exists()


# ---------------------------------------------------------------------------
# make_flatfield: stars survive the median if the flats weren't dithered
# ---------------------------------------------------------------------------

def _pointed_flats(raw_dir, pointings, values=None):
    """Flats at the given (TELRA, TELDEC), each with a star. The star's
    column follows the pointing, as on the sky."""
    files = _g_flats(raw_dir, values or [20000.0] * len(pointings))
    columns = {p: 10 + 12 * i for i, p in enumerate(sorted(set(pointings)))}
    for f, (ra, dec) in zip(files, pointings):
        with fits.open(f, mode='update') as h:
            h[0].header['TELRA'], h[0].header['TELDEC'] = ra, dec
            # The requested field is the same for every dither position
            h[0].header['OBJRA'], h[0].header['OBJDEC'] = P0
            x = columns[ra, dec]
            h[2].data[20:23, x:x + 3] *= 1.5
    return files


P0 = ('19:40:00.000', '+27:00:00.00')
P1 = ('19:40:04.300', '+27:00:44.20')       # dithered by ~70"
P2 = ('19:39:59.100', '+26:59:30.20')
P3 = ('17:30:00.000', '+36:00:00.00')


def _star_warnings(record):
    return [str(w.message) for w in record if 'may contain stars'
            in str(w.message)]


@pytest.mark.parametrize('pointings, n_same', [
    ([P0, P0, P1], 2),              # 2 of 3 (2011-05-04 g and r)
    ([P0, P0, P1, P2], 2),          # exactly half
    ([P0], 1),                      # a single flat
    ([P0, P1], 1),                  # the median of two is their mean
])
def test_make_flat_warns_if_stars_survive(work_dir, raw_dir, pointings,
                                          n_same):
    from LBCgo.exceptions import LBCgoWarning
    _pointed_flats(raw_dir, pointings)
    with pytest.warns(LBCgoWarning, match='{0} of its {1} usable'.format(
            n_same, len(pointings))):
        path = _make_g(raw_dir, work_dir)
    with fits.open(path) as h:
        assert h[0].header['FLTNSAME'] == n_same
        assert np.nanmax(h[2].data[20:23]) > 1.1   # star left in


@pytest.mark.parametrize('pointings', [[P0, P1, P2], [P0, P0, P1, P2, P3]])
def test_make_flat_no_warning_if_dithered(work_dir, raw_dir, recwarn,
                                          pointings):
    """Same OBJRA/OBJDEC throughout: only the telescope position counts."""
    _pointed_flats(raw_dir, pointings)
    path = _make_g(raw_dir, work_dir)
    assert _star_warnings(recwarn) == []
    with fits.open(path) as h:
        assert np.nanmax(h[2].data[20:23]) < 1.1   # star rejected


def test_make_flat_pointing_check_ignores_rejected_flats(work_dir, raw_dir):
    """Only the frames combined count: here the dithered ones saturate."""
    from LBCgo.exceptions import LBCgoWarning
    _pointed_flats(raw_dir, [P0, P0, P1, P2, P3],
                   values=[20000.0, 21000.0, 60000.0, 61000.0, 62000.0])
    with pytest.warns(LBCgoWarning, match='2 of its 2 usable'):
        _make_g(raw_dir, work_dir)


def test_make_flat_without_pointings(work_dir, raw_dir, recwarn):
    """No TELRA/TELDEC: nothing to compare, so no warning or keyword."""
    _g_flats(raw_dir, [20000.0, 21000.0])
    path = _make_g(raw_dir, work_dir)
    assert _star_warnings(recwarn) == []
    assert 'FLTNSAME' not in fits.getheader(path)


def test_frames_at_one_pointing_radius():
    from LBCgo.lbcproc import frames_at_one_pointing
    h = [fits.Header({'TELRA': '10:00:00.0', 'TELDEC': d})
         for d in ('+20:00:00', '+20:00:06', '+20:00:30')]
    assert frames_at_one_pointing(h) == 2
    assert frames_at_one_pointing(h, radius=3.) == 1
    assert frames_at_one_pointing(h, radius=60.) == 3
