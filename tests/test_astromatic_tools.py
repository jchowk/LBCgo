"""
Integration tests that run the real astromatic tools (SExtractor, SCAMP,
SWarp) on a synthetic star field with a known WCS.

The tests in test_register.py mock the tool calls and check the commands
LBCgo builds. These check that the installed tools accept those commands and
that the results are right. Each test is skipped when a tool it needs is not
installed; the SCAMP test also needs a SCAMP that knows ``ASTREFEPOCH_TYPE``
(which ``go_scamp_joint`` passes); Ubuntu's SCAMP 2.10 does not.

Field: two 768 x 768 chips side by side (64 px gap) at 0.225"/px, two
exposures dithered by ~25", 560 Gaussian stars (FWHM 4 px, mag 17-22.5) on a
1000 ADU sky: ~120 stars per chip. The registration test adds a third chip,
"chip 4", above the pair and rotated by 90 deg on the sky as LBC's chip 4 is
(its CD matrix is [[0, +s], [+s, 0]] against [[-s, 0], [0, +s]] for chips
1-3), covered by extra stars drawn from a separate generator so that the
original 560 are unchanged. With 512 x 512 chips (~50 stars each),
SCAMP's first (LOOSE, chip-by-chip) match locked onto a false solution in
one field in eight; at this size 12 of 12 fields solved. The reference
catalog for SCAMP is a local FITS_LDAC file holding the true star positions,
so no network access is needed.
"""

import re
import subprocess
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS

from LBCgo import masks
from LBCgo.lbcregister import find_astromatic_tool

SEX = find_astromatic_tool('sex')
SCAMP = find_astromatic_tool('scamp')
SWARP = find_astromatic_tool('swarp')


def _scamp_knows_lbcgo_options():
    if SCAMP is None:
        return False
    out = subprocess.run([SCAMP, '-dd'], capture_output=True, text=True)
    return 'ASTREFEPOCH_TYPE' in out.stdout


needs_sex = pytest.mark.skipif(SEX is None, reason='SExtractor not installed')
needs_swarp = pytest.mark.skipif(SWARP is None, reason='SWarp not installed')
needs_scamp = pytest.mark.skipif(
    not _scamp_knows_lbcgo_options(),
    reason='SCAMP not installed, or too old for ASTREFEPOCH_TYPE')

# ---------------------------------------------------------------------------
# Synthetic field
# ---------------------------------------------------------------------------

PIXSCALE = 0.225 / 3600.0            # deg/px
NX = NY = 768
CHIP_X0 = {1: 0, 2: NX + 64}         # chip origin in focal-plane pixels
FP_CENTER = ((CHIP_X0[2] + NX) / 2.0, NY / 2.0)
# Chip 4: above chips 1-2 (64 px gap), centred on the focal plane, rotated
# 90 deg on the sky. Its pixel x runs north, pixel y runs west, matching
# real LBC chip-4 headers (CD1_2 = CD2_1 = +scale, CD1_1 = CD2_2 = 0).
CHIP4_GAP = 64
CHIP4_CD = [[0.0, PIXSCALE], [PIXSCALE, 0.0]]
# 1-based CRPIX putting the focal-plane centre at the right offset:
# eta = s (x + 1 - CRPIX1) spans [NY/2 + gap, NY/2 + gap + NX] px north,
# xi = s (y + 1 - CRPIX2) spans [-NY/2, +NY/2] px.
CHIP4_CRPIX = [1.0 - (NY / 2.0 + CHIP4_GAP), NY / 2.0 + 1.0]
RA0, DEC0 = 150.0, 30.0
SIGMA_PX = 4.0 / 2.3548              # FWHM 4 px (0.9")
SKY, GAIN, RDNOISE = 1000.0, 2.0, 10.0
ZEROPOINT = 30.0                     # mag of 1 ADU
# Exposure pointings (arcsec from RA0, DEC0) and the pointing error written
# into the raw header WCS (arcsec), which SCAMP has to remove.
DITHERS = [(0.0, 0.0), (20.0, 15.0)]
POINTING_ERRORS = [(3.0, -2.0), (-2.0, 4.0)]
OBJECT, FILTER = 'NGC891', 'g-SLOAN'


def _stars(seed=1, n=560, chip4=False):
    """Table of true star positions (deg) and magnitudes.

    With `chip4`, stars at the same surface density are added over chip 4
    (and the dither margin) from a separate generator; the first `n` stars
    are the same either way.
    """
    rng = np.random.default_rng(seed)
    half_ra = 0.5 * (CHIP_X0[2] + NX + 200) * PIXSCALE / np.cos(np.radians(DEC0))
    half_dec = 0.5 * (NY + 200) * PIXSCALE
    ra = RA0 + 10.0 / 3600 / np.cos(np.radians(DEC0)) + \
        rng.uniform(-half_ra, half_ra, n)
    dec = DEC0 + 7.5 / 3600 + rng.uniform(-half_dec, half_dec, n)
    mag = rng.uniform(17.0, 22.5, n)
    if chip4:
        rng4 = np.random.default_rng(seed + 1000)
        # Chip 4 box (+100 px margin), north of the box above
        h_ra4 = 0.5 * (NY + 200) * PIXSCALE / np.cos(np.radians(DEC0))
        dec_lo = DEC0 + 7.5 / 3600 + half_dec
        dec_hi = DEC0 + (NY / 2.0 + CHIP4_GAP + NX + 100) * PIXSCALE + 15.0 / 3600
        area = (2 * h_ra4 * np.cos(np.radians(DEC0))) * (dec_hi - dec_lo)
        density = n / ((2 * half_ra * np.cos(np.radians(DEC0))) * (2 * half_dec))
        n4 = int(round(density * area))
        ra = np.concatenate([ra, RA0 + 10.0 / 3600 / np.cos(np.radians(DEC0))
                             + rng4.uniform(-h_ra4, h_ra4, n4)])
        dec = np.concatenate([dec, rng4.uniform(dec_lo, dec_hi, n4)])
        mag = np.concatenate([mag, rng4.uniform(17.0, 22.5, n4)])
    return ra, dec, mag


def _pointing(exposure, error=False):
    dx, dy = DITHERS[exposure]
    if error:
        ex, ey = POINTING_ERRORS[exposure]
        dx, dy = dx + ex, dy + ey
    return (RA0 + dx / 3600 / np.cos(np.radians(DEC0)), DEC0 + dy / 3600)


def _chip_wcs(exposure, chip, error=False):
    """TAN WCS of a chip, true or with the exposure's pointing error."""
    w = WCS(naxis=2)
    w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    w.wcs.crval = _pointing(exposure, error)
    if chip == 4:
        w.wcs.crpix = CHIP4_CRPIX
        w.wcs.cd = CHIP4_CD
    else:
        w.wcs.crpix = [FP_CENTER[0] - CHIP_X0[chip] + 1.0, FP_CENTER[1] + 1.0]
        w.wcs.cd = [[-PIXSCALE, 0.0], [0.0, PIXSCALE]]
    return w


def _cd_header(wcs):
    """WCS cards with a CD matrix, as in LBC chip headers. (astropy writes
    PC/CDELT, and wcslib ignores the CD of a SCAMP .head merged onto
    those.)"""
    hdr = fits.Header()
    for i in (1, 2):
        hdr[f'CTYPE{i}'] = wcs.wcs.ctype[i - 1]
        hdr[f'CRVAL{i}'] = wcs.wcs.crval[i - 1]
        hdr[f'CRPIX{i}'] = wcs.wcs.crpix[i - 1]
        for j in (1, 2):
            hdr[f'CD{i}_{j}'] = wcs.wcs.cd[i - 1, j - 1]
    return hdr


def _render(wcs, stars, rng):
    """Sky + stars + Gaussian noise; returns (image, true x, true y) with
    0-based pixel positions of every star."""
    ra, dec, mag = stars
    x, y = wcs.all_world2pix(ra, dec, 0)
    image = np.full((NY, NX), SKY)
    flux = 10 ** (-0.4 * (mag - ZEROPOINT))
    half = 10
    for xi, yi, fi in zip(x, y, flux):
        if not (-half < xi < NX + half and -half < yi < NY + half):
            continue
        x0, y0 = int(round(xi)), int(round(yi))
        ys = slice(max(y0 - half, 0), min(y0 + half + 1, NY))
        xs = slice(max(x0 - half, 0), min(x0 + half + 1, NX))
        if ys.start >= ys.stop or xs.start >= xs.stop:
            continue
        yy, xx = np.mgrid[ys, xs]
        image[ys, xs] += fi / (2 * np.pi * SIGMA_PX**2) * np.exp(
            -((xx - xi)**2 + (yy - yi)**2) / (2 * SIGMA_PX**2))
    noise = np.sqrt(image / GAIN + (RDNOISE / GAIN)**2)
    image += rng.normal(0.0, 1.0, image.shape) * noise
    return image.astype(np.float32), x, y


def _write_chip(directory, exposure, chip, stars, error=False, seed=0):
    """Write <base>_<chip>.fits as go_extractchips does (primary + 1 chip),
    with weight and mask sidecars; return its path."""
    rng = np.random.default_rng(100 * seed + 10 * exposure + chip)
    data, _, _ = _render(_chip_wcs(exposure, chip), stars, rng)

    primary = fits.Header()
    primary['OBJECT'] = OBJECT
    primary['FILTER'] = FILTER
    primary['EXPTIME'] = 300.0
    primary['AIRMASS'] = 1.1 + 0.1 * exposure
    primary['MJD-OBS'] = 60000.0 + 0.01 * exposure
    primary['DATE-OBS'] = '2023-02-25T00:00:00'
    primary['NEXTEND'] = 1
    hdr = _cd_header(_chip_wcs(exposure, chip, error=error))
    hdr['FILTER'] = FILTER
    hdr['EXPTIME'] = 300.0
    hdr['GAIN'] = GAIN
    hdr['RDNOISE'] = RDNOISE
    hdr['SATURATE'] = 60000.0
    hdr['EXTNAME'] = f'chip{chip}'

    path = Path(directory) / f'lbcb.20230225.00000{exposure + 1}_{chip}.fits'
    fits.HDUList([fits.PrimaryHDU(header=primary),
                  fits.ImageHDU(data=data, header=hdr)]).writeto(path)
    var = SKY / GAIN + (RDNOISE / GAIN)**2
    masks.write_sidecar(str(path), 'weight',
                        [np.full((NY, NX), 1.0 / var, np.float32)])
    masks.write_sidecar(str(path), 'mask', [np.zeros((NY, NX), np.uint8)])
    return path


def _write_refcat(path, stars):
    """FITS_LDAC reference catalog in the layout SCAMP reads for
    ``ASTREF_CATALOG FILE`` (default ASTREF*_KEYS)."""
    ra, dec, mag = stars
    n = len(ra)
    imhead = fits.Header()
    imhead['NAXIS'] = 0
    cards = imhead.tostring(endcard=True)
    ncards = len(cards) // 80
    hdu_imhead = fits.BinTableHDU.from_columns(
        [fits.Column(name='Field Header Card', format=f'{len(cards)}A',
                     dim=f'(80, {ncards})',
                     array=np.array([[cards[i:i + 80]
                                      for i in range(0, len(cards), 80)]]))],
        name='LDAC_IMHEAD')
    err = np.full(n, 0.01 / 3600)
    hdu_obj = fits.BinTableHDU.from_columns([
        fits.Column(name='X_WORLD', format='D', unit='deg', array=ra),
        fits.Column(name='Y_WORLD', format='D', unit='deg', array=dec),
        fits.Column(name='ERRA_WORLD', format='E', unit='deg', array=err),
        fits.Column(name='ERRB_WORLD', format='E', unit='deg', array=err),
        fits.Column(name='ERRTHETA_WORLD', format='E', unit='deg',
                    array=np.zeros(n)),
        fits.Column(name='MAG', format='E', unit='mag', array=mag),
        fits.Column(name='MAGERR', format='E', unit='mag',
                    array=np.full(n, 0.01)),
        fits.Column(name='OBSDATE', format='D', unit='yr',
                    array=np.full(n, 2023.15))], name='LDAC_OBJECTS')
    fits.HDUList([fits.PrimaryHDU(), hdu_imhead, hdu_obj]).writeto(path)
    return path


def _interior(x, y, margin=15):
    return (x > margin) & (x < NX - 1 - margin) & \
        (y > margin) & (y < NY - 1 - margin)


def _sky_sep_arcsec(ra1, dec1, ra2, dec2):
    dra = (ra1 - ra2) * np.cos(np.radians(DEC0))
    return 3600 * np.hypot(dra, dec1 - dec2)


def _isolated(stars, radius=5.0):
    """True for stars with no other star within `radius` arcsec (blends
    shift centroids by far more than the noise)."""
    ra, dec, _ = stars
    return np.array([np.sum(_sky_sep_arcsec(ra, dec, r, d) < radius) == 1
                     for r, d in zip(ra, dec)])


# ---------------------------------------------------------------------------
# SExtractor
# ---------------------------------------------------------------------------

@needs_sex
def test_sextractor_catalog_of_synthetic_stars(tmp_path):
    """go_sextractor (with weight and flag sidecars): every isolated star
    brighter than mag 21 is found, centroids and sky positions match the
    truth, and the flag columns report a flagged region.

    Tolerances: over 8 random fields, isolated mag < 19 stars (S/N > 150)
    had XWIN rms <= 0.016 px (max 0.045 px) and sky error <= 0.014".
    """
    from LBCgo.lbcregister import go_sextractor
    stars = _stars()
    ra, dec, mag = stars
    path = _write_chip(tmp_path, 0, 1, stars)
    x, y = _chip_wcs(0, 1).all_world2pix(ra, dec, 0)
    isolated = _isolated(stars)
    bright = _interior(x, y) & isolated & (mag < 19.0)

    # Flag a 13x13 box around one bright star
    flagged = np.flatnonzero(bright & _interior(x, y, 40))[0]
    mask = np.zeros((NY, NX), np.uint8)
    yc, xc = int(round(y[flagged])), int(round(x[flagged]))
    mask[yc - 6:yc + 7, xc - 6:xc + 7] = masks.BADPIX
    masks.write_sidecar(str(path), 'mask', [mask])

    go_sextractor(str(path), verbose=False)
    with fits.open(str(path).replace('.fits', '.cat')) as cat:
        assert [h.name for h in cat[1:]] == ['LDAC_IMHEAD', 'LDAC_OBJECTS']
        obj = cat['LDAC_OBJECTS'].data
    assert 'IMAFLAGS_ISO' in obj.columns.names

    # Nearest detection (XWIN is 1-based) to every true star
    det_x, det_y = obj['XWIN_IMAGE'] - 1, obj['YWIN_IMAGE'] - 1
    d = np.hypot(det_x[None, :] - x[:, None], det_y[None, :] - y[:, None])
    idx, dist = d.argmin(axis=1), d.min(axis=1)

    found = _interior(x, y) & isolated & (mag < 21.0)
    assert found.sum() > 20
    assert np.all(dist[found] < 1.0), 'isolated star not detected'
    assert bright.sum() >= 10
    assert np.sqrt(np.mean(dist[bright]**2)) < 0.03
    assert np.max(dist[bright]) < 0.1
    sep = _sky_sep_arcsec(obj['ALPHA_J2000'][idx[bright]],
                          obj['DELTA_J2000'][idx[bright]],
                          ra[bright], dec[bright])
    assert np.max(sep) < 0.03
    # Hardly any detections that are not stars
    assert np.sum(d.min(axis=0) > 2.0) <= 3
    # Flag column: set for the flagged star only
    flags = obj['IMAFLAGS_ISO'][idx[bright]]
    assert flags[np.flatnonzero(bright) == flagged][0] & masks.BADPIX
    assert np.sum(flags != 0) == 1


# ---------------------------------------------------------------------------
# SWarp
# ---------------------------------------------------------------------------

@needs_sex
def test_sextractor_ignores_head_of_earlier_run(tmp_path):
    """A .head left by an earlier SCAMP run does not get into the catalog
    header, where the next SCAMP run would start from it."""
    from LBCgo.lbcregister import go_sextractor
    chip = Path(_write_chip(tmp_path, 0, 1, _stars()))
    chip.with_suffix('.head').write_text(
        'CRPIX1  = 9999.0\nPV1_1   = 1.5\nEND\n')
    go_sextractor(str(chip), verbose=False)
    with fits.open(chip.with_suffix('.cat')) as hdul:
        cards = hdul['LDAC_IMHEAD'].data.tobytes().decode('ascii')
    hdr = fits.Header.fromstring(cards)
    assert 'PV1_1' not in hdr
    assert hdr['CRPIX1'] == fits.getheader(chip, 1)['CRPIX1']


def _measure(image, px, py, half=4, radius=8):
    """Centre of mass in a (2 half + 1)^2 box and flux within `radius` px,
    at 0-based pixel positions (px, py) on a background-subtracted image."""
    cx, cy, flux = [], [], []
    for xi, yi in zip(px, py):
        x0, y0 = int(round(xi)), int(round(yi))
        yy, xx = np.mgrid[y0 - half:y0 + half + 1, x0 - half:x0 + half + 1]
        box = image[yy, xx]
        cx.append((box * xx).sum() / box.sum())
        cy.append((box * yy).sum() / box.sum())
        r = radius + 1
        yy, xx = np.mgrid[y0 - r:y0 + r + 1, x0 - r:x0 + r + 1]
        flux.append(image[yy, xx][np.hypot(xx - xi, yy - yi) <= radius].sum())
    return np.array(cx), np.array(cy), np.array(flux)


def _mosaic_stars(mosaic, weight, stars, mag_limit=19.0, margin=20):
    """Pixel positions in the mosaic of the isolated stars brighter than
    `mag_limit` whose whole measuring box has weight > 0 (a star cut by the
    edge of the coverage or by a chip gap loses flux and shifts)."""
    ra, dec, mag = stars
    with fits.open(mosaic) as hdul:
        image, hdr = hdul[0].data.astype(float), hdul[0].header
    with fits.open(weight) as hdul:
        wmap = hdul[0].data
    px, py = WCS(hdr).all_world2pix(ra, dec, 0)
    ny, nx = image.shape
    sel = (px > margin) & (px < nx - 1 - margin) & \
        (py > margin) & (py < ny - 1 - margin) & _isolated(stars) & \
        (mag < mag_limit)
    r = margin // 2
    sel[sel] = [np.all(wmap[int(round(y)) - r:int(round(y)) + r + 1,
                            int(round(x)) - r:int(round(x)) + r + 1] > 0)
                for x, y in zip(px[sel], py[sel])]
    return image, hdr, px[sel], py[sel], sel


@needs_swarp
def test_swarp_coadd_places_stars(tmp_path):
    """go_swarp on two dithered exposures (true WCS, weight maps): stars sit
    at their true positions in the mosaic, with their flux, on a
    background-subtracted sky."""
    from LBCgo.lbcregister import go_swarp
    stars = _stars()
    files = [str(_write_chip(tmp_path, e, c, stars))
             for e in range(2) for c in (1, 2)]
    go_swarp(files, output_filename='coadd.mos.fits', verbose=False)

    image, hdr, px, py, sel = _mosaic_stars(
        tmp_path / 'coadd.mos.fits', tmp_path / 'coadd.mos.weight.fits',
        stars)
    assert hdr['FILTER'] == FILTER
    assert hdr['AIRMASS'] == pytest.approx(1.15)   # exposure-time weighted
    assert abs(np.median(image[image != 0])) < 3.0
    # The mosaic spans both chips and the dither
    assert image.shape[1] > CHIP_X0[2] + NX

    assert sel.sum() >= 10
    cx, cy, flux = _measure(image, px, py)
    assert np.max(np.hypot(cx - px, cy - py)) < 0.1
    true_flux = 10 ** (-0.4 * (stars[2][sel] - ZEROPOINT))
    np.testing.assert_allclose(flux / true_flux, 1.0, atol=0.03)


# ---------------------------------------------------------------------------
# SExtractor -> SCAMP -> SWarp through go_register
# ---------------------------------------------------------------------------

@needs_sex
@needs_scamp
@needs_swarp
@pytest.mark.filterwarnings('ignore:Removed redundant SIP')
def test_register_recovers_true_wcs(tmp_path):
    """go_register on chips 1, 2 and the rotated chip 4, whose header WCS
    is off by a few arcsec: the SCAMP solution puts every star within 0.15"
    of its true position (rms < 0.05" per chip), chip 4 keeps its 90 deg
    rotation, the QA table flags nothing, and the mosaic has the stars
    within 0.15" of where they are.

    The bounds are there to catch a lost or runaway chip (arcsec errors),
    not to pin the precision. Over fields seed = 1-8 with SCAMP 2.15:
    LOOSE x4 gives per-chip rms 0.003-0.037", worst star <= 0.121",
    mosaic <= 0.111"; the old LOOSE -> FIX_FOCALPLANE schedule gives rms
    0.003-0.025", worst star <= 0.121", mosaic <= 0.069". The synthetic
    focal plane is rigid and undistorted, which favors FIX_FOCALPLANE; on
    real LBC data (J1619+3342 g/r/i) FIX_FOCALPLANE lost whole chips.
    """
    import LBCgo
    from LBCgo.lbcregister import go_register
    stars = _stars(chip4=True)
    ra, dec, mag = stars
    fdir = tmp_path / OBJECT / FILTER
    fdir.mkdir(parents=True)
    files = {(e, c): _write_chip(fdir, e, c, stars, error=True)
             for e in range(2) for c in (1, 2, 4)}

    refcat = _write_refcat(tmp_path / 'refcat.ldac', stars)
    conf = Path(LBCgo.__path__[0]) / 'conf' / 'scamp.lbc.conf'
    local_conf = tmp_path / 'scamp.local.conf'
    # The packaged config with the local reference catalog
    text = re.sub(r'^ASTREF_CATALOG\s+\S+', 'ASTREF_CATALOG FILE',
                  conf.read_text(), flags=re.M)
    local_conf.write_text(text + f'\nASTREFCAT_NAME {refcat}\n')

    # Before: the header WCS is off by the pointing error
    w_raw = _chip_wcs(0, 1, error=True)
    x, y = _chip_wcs(0, 1).all_world2pix(ra, dec, 0)
    r0, d0 = w_raw.all_pix2world(x, y, 0)
    assert np.median(_sky_sep_arcsec(r0, d0, ra, dec)) > 2.0

    go_register([str(fdir)], lbc_chips=[1, 2, 4], astrometric_catalog='FILE',
                scamp_args={'configfile': str(local_conf)}, verbose=False)

    qa = Table.read(fdir / 'astrometry_qa.ecsv')
    assert len(qa) == 6 and not np.any(qa['bad'])

    for (e, c), path in files.items():
        head = Path(str(path).replace('.fits', '.head'))
        assert head.is_file()
        # Solution cards only (SCAMP 2.10 writes a non-ASCII COMMENT)
        cards = [ln for ln in head.read_text(errors='replace').splitlines()
                 if not ln.startswith(('COMMENT', 'HISTORY'))]
        hdr = fits.getheader(path, 1)
        hdr.update(fits.Header.fromstring('\n'.join(cards), sep='\n'))
        w = WCS(hdr)
        x, y = _chip_wcs(e, c).all_world2pix(ra, dec, 0)
        sel = _interior(x, y, 20)
        rs, ds = w.all_pix2world(x[sel], y[sel], 0)
        sep = _sky_sep_arcsec(rs, ds, ra[sel], dec[sel])
        assert np.sqrt(np.mean(sep**2)) < 0.05, (e, c)
        assert np.max(sep) < 0.15, (e, c)
        if c == 4:
            # Still rotated by 90 deg: the CD matrix is off-diagonal
            assert abs(hdr['CD1_2']) > 100 * abs(hdr['CD1_1']), (e, c)
            assert abs(hdr['CD2_1']) > 100 * abs(hdr['CD2_2']), (e, c)

    image, _, px, py, sel = _mosaic_stars(
        # products in the target directory, camera in the name
        fdir.parent / f'{OBJECT}.lbcb.g.mos.fits',
        fdir.parent / f'{OBJECT}.lbcb.g.mos.weight.fits', stars)
    assert sel.sum() >= 10
    cx, cy, _ = _measure(image, px, py)
    assert np.max(np.hypot(cx - px, cy - py)) * 0.225 < 0.15
