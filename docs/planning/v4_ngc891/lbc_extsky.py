"""Prototype of LBCgo Stage C ("extended-target mode", astromatic_path_plan §5).

For each exposure (the four chips of one LBC frame) this fits ONE smooth sky
model across the focal plane -- a 2-D polynomial (order <= 2) in tangent-plane
coordinates shared by all chips, plus one additive offset per chip -- to the
pixels outside (a) a user ellipse around the galaxy and (b) an iterative
source mask.  It writes

  * sky-subtracted chips (the SWarp input, run with SUBTRACT_BACK N), and
  * "detection" images = sky-subtracted chip minus a median-filtered version
    of itself (box ~ 5-6 FWHM), so that stars on the galaxy body are found by
    SExtractor run with BACK_TYPE MANUAL (go_sextractor(subtracted_image=...)).

Only numpy/scipy/astropy are used (no sep/photutils), so it runs in the lbcgo
environment as is.  The math is done on block-averaged images (default 16x16
pixels = 3.6") for speed; the model itself is evaluated at full resolution.
"""
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from astropy.coordinates import SkyCoord
from astropy.stats import sigma_clipped_stats
import astropy.units as u
from scipy import ndimage
import warnings

warnings.simplefilter('ignore', FITSFixedWarning)


# ---------------------------------------------------------------------------
# Geometry helpers
# ---------------------------------------------------------------------------
def tangent_offsets(ra, dec, ra0, dec0):
    """Gnomonic (xi, eta) offsets in degrees of (ra, dec) from (ra0, dec0)."""
    ra, dec, ra0, dec0 = map(np.radians, (ra, dec, ra0, dec0))
    cosc = (np.sin(dec0) * np.sin(dec) +
            np.cos(dec0) * np.cos(dec) * np.cos(ra - ra0))
    xi = np.cos(dec) * np.sin(ra - ra0) / cosc
    eta = (np.cos(dec0) * np.sin(dec) -
           np.sin(dec0) * np.cos(dec) * np.cos(ra - ra0)) / cosc
    return np.degrees(xi), np.degrees(eta)


def ellipse_mask(ra, dec, center, a_arcmin, b_arcmin, pa_deg):
    """True inside the ellipse (semi-axes a, b in arcmin; PA east of north)."""
    xi, eta = tangent_offsets(ra, dec, center.ra.deg, center.dec.deg)
    xi, eta = xi * 60., eta * 60.                 # arcmin; xi increases to E
    pa = np.radians(pa_deg)
    # Major axis along PA (from N through E)
    u_maj = xi * np.sin(pa) + eta * np.cos(pa)
    u_min = xi * np.cos(pa) - eta * np.sin(pa)
    return (u_maj / a_arcmin) ** 2 + (u_min / b_arcmin) ** 2 <= 1.0


def block_reduce(arr, f, func=np.nanmean):
    """Block-reduce a 2-D array by integer factor f (trims the edge)."""
    ny, nx = (arr.shape[0] // f) * f, (arr.shape[1] // f) * f
    a = arr[:ny, :nx].reshape(ny // f, f, nx // f, f)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        return func(func(a, axis=3), axis=1)


def read_chip(f):
    """Data (float32) and header of the image HDU of an LBCgo chip file
    (primary + one image extension; the WCS lives in the extension)."""
    with fits.open(f) as hl:
        hdu = hl[1] if len(hl) > 1 else hl[0]
        return hdu.data.astype(np.float32), hdu.header.copy()


def write_chip(template, out, data, extra_cards=()):
    """Write `data` with the HDU structure and headers of chip `template`."""
    with fits.open(template) as hl:
        hl = fits.HDUList([h.copy() for h in hl])
    hdu = hl[1] if len(hl) > 1 else hl[0]
    hdu.data = data.astype(np.float32)
    for k, v, c in extra_cards:
        hdu.header[k] = (v, c)
    hl.writeto(out, overwrite=True)


# ---------------------------------------------------------------------------
# Masks
# ---------------------------------------------------------------------------
def source_mask_binned(img_b, good_b, nsig=1.5, grow=2, niter=2):
    """Iterative source mask on a binned image.

    Threshold at `nsig` x (clipped rms of the binned image) above a
    clipped median, keep connected regions, dilate by `grow` binned pixels;
    repeat with the rms re-estimated from the unmasked pixels.
    """
    mask = ~good_b
    for _ in range(niter):
        _, med, rms = sigma_clipped_stats(img_b[~mask], sigma=3.0, maxiters=10)
        det = (img_b - med > nsig * rms) & good_b
        # Remove single-pixel noise peaks; keep anything >= 2 binned pixels
        lab, n = ndimage.label(det)
        if n:
            sizes = ndimage.sum(det, lab, index=np.arange(1, n + 1))
            det = np.isin(lab, np.nonzero(sizes >= 2)[0] + 1)
        det = ndimage.binary_dilation(det, iterations=grow)
        mask = det | ~good_b
    return mask


# ---------------------------------------------------------------------------
# Focal-plane sky model
# ---------------------------------------------------------------------------
def _poly_terms(x, y, order):
    """Polynomial terms x^i y^j, 1 <= i+j <= order (no constant term)."""
    return [x ** i * y ** (k - i) for k in range(1, order + 1)
            for i in range(k + 1)]


def fit_exposure_sky(chip_files, galaxy=None, order=2, binning=16,
                     nsig_src=1.5, grow=2, clip=3.0, verbose=True):
    """Fit one focal-plane sky model to the chips of one exposure.

    Parameters
    ----------
    chip_files : list of Path
        The chip images of ONE exposure (LBCgo ``<base>_<n>.fits``) with
        ``<base>_<n>.weight.fits`` sidecars if available.
    galaxy : dict or None
        ``dict(center=SkyCoord, a=arcmin, b=arcmin, pa=deg)``; masked.
    order : int
        Polynomial order (0 = per-chip constants only).

    Returns
    -------
    dict with per-chip ``model`` callables' coefficients, offsets, masked
    fractions and residual statistics.
    """
    chips = []
    ra0 = dec0 = None
    for f in chip_files:
        data, hdr = read_chip(f)
        wfile = Path(str(f).replace('.fits', '.weight.fits'))
        good = np.isfinite(data)
        if wfile.exists():
            good &= fits.getdata(wfile) > 0
        w = WCS(hdr)
        if ra0 is None:
            # Tangent point: pointing centre of the frame (any fixed point works)
            ra0 = float(hdr.get('CRVAL1')); dec0 = float(hdr.get('CRVAL2'))
        # Binned image and pixel-centre coordinates
        d = np.where(good, data, np.nan)
        img_b = block_reduce(d, binning)
        good_b = np.isfinite(img_b) & (block_reduce(good.astype(float), binning) > 0.9)
        ny_b, nx_b = img_b.shape
        yy, xx = np.mgrid[0:ny_b, 0:nx_b]
        xc = xx * binning + (binning - 1) / 2.
        yc = yy * binning + (binning - 1) / 2.
        ra, dec = w.all_pix2world(xc, yc, 0)
        gmask = np.zeros_like(good_b)
        if galaxy is not None:
            gmask = ellipse_mask(ra, dec, galaxy['center'], galaxy['a'],
                                 galaxy['b'], galaxy['pa'])
        # Source mask computed with the galaxy region excluded from stats
        smask = source_mask_binned(img_b, good_b & ~gmask, nsig=nsig_src,
                                   grow=grow)
        use = good_b & ~gmask & ~smask
        xi, eta = tangent_offsets(ra, dec, ra0, dec0)
        chips.append(dict(file=f, hdr=hdr, wcs=w, shape=data.shape,
                          img_b=img_b, use=use, gmask=gmask & good_b,
                          xi=xi, eta=eta, good_b=good_b))

    # Normalise focal-plane coords to ~[-1, 1] (LBC field ~ 0.2 deg half-size)
    scale = 0.2
    nchip = len(chips)
    rows_A, rows_b, rows_c = [], [], []
    for ic, c in enumerate(chips):
        m = c['use']
        x, y = c['xi'][m] / scale, c['eta'][m] / scale
        offs = np.zeros((m.sum(), nchip)); offs[:, ic] = 1.0
        terms = np.array(_poly_terms(x, y, order)).T if order > 0 else np.zeros((m.sum(), 0))
        rows_A.append(np.hstack([offs, terms]))
        rows_b.append(c['img_b'][m])
        rows_c.append(np.full(m.sum(), ic))
    A = np.vstack(rows_A); b = np.concatenate(rows_b); cid = np.concatenate(rows_c)

    # Iterative sigma-clipped linear least squares
    keep = np.ones(b.size, bool)
    for _ in range(10):
        coef, *_ = np.linalg.lstsq(A[keep], b[keep], rcond=None)
        res = b - A @ coef
        _, _, rms = sigma_clipped_stats(res[keep], sigma=3.0)
        new = np.abs(res) < clip * rms
        if np.array_equal(new, keep):
            break
        keep = new

    out = dict(coef=coef, order=order, scale=scale, ra0=ra0, dec0=dec0,
               nchip=nchip, chips=[], resid_rms_binned=rms, binning=binning,
               _internal=chips)     # binned images/masks, for mesh_correction
    for ic, c in enumerate(chips):
        sel = (cid == ic) & keep
        out['chips'].append(dict(
            file=c['file'], offset=coef[ic],
            frac_galaxy=c['gmask'].sum() / c['good_b'].sum(),
            frac_used=c['use'].sum() / c['good_b'].sum(),
            resid_median=np.median(res[sel]) if sel.any() else np.nan,
            npix_fit=int(sel.sum())))
    if verbose:
        print('  sky fit: order {0}, binned resid rms {1:.2f}'.format(order, rms))
        for cc in out['chips']:
            print('    {0}: offset {1:9.2f}  galaxy-masked {2:5.1%}  used {3:5.1%}'
                  .format(Path(cc['file']).name, cc['offset'], cc['frac_galaxy'],
                          cc['frac_used']))
    return out


def evaluate_sky(fit, chip_index, wcs, shape, step=32):
    """Evaluate the fitted sky on a chip at full resolution.

    The model is smooth, so it is computed on a coarse grid (every `step`
    pixels) and bilinearly interpolated.
    """
    ny, nx = shape
    ys = np.arange(0, ny + step, step).clip(max=ny - 1)
    xs = np.arange(0, nx + step, step).clip(max=nx - 1)
    xg, yg = np.meshgrid(xs, ys)
    ra, dec = wcs.all_pix2world(xg, yg, 0)
    xi, eta = tangent_offsets(ra, dec, fit['ra0'], fit['dec0'])
    x, y = xi / fit['scale'], eta / fit['scale']
    model = np.full(xg.shape, fit['coef'][chip_index])
    if fit['order'] > 0:
        for t, cf in zip(_poly_terms(x, y, fit['order']), fit['coef'][fit['nchip']:]):
            model = model + cf * t
    # Bilinear interpolation onto the full grid
    yi = np.interp(np.arange(ny), ys, np.arange(ys.size))
    xi_ = np.interp(np.arange(nx), xs, np.arange(xs.size))
    Y, X = np.meshgrid(yi, xi_, indexing='ij')
    return ndimage.map_coordinates(model, [Y, X], order=1).astype(np.float32)


def detection_image(skysub, good, box=31, binning=4):
    """Sky-subtracted chip minus a median-filtered (box px) version of itself.

    The median filter is run on a `binning`x block-median image for speed
    (box/binning binned pixels), then expanded back.  Point sources on the
    galaxy body survive; smooth galaxy light is removed.
    """
    d = np.where(good, skysub, np.nan)
    b = block_reduce(d, binning, func=np.nanmedian)
    b = np.where(np.isfinite(b), b, np.nanmedian(b))
    k = max(3, int(round(box / binning)) | 1)
    smooth_b = ndimage.median_filter(b, size=k, mode='nearest')
    # Expand back to full size (bilinear)
    ny, nx = skysub.shape
    zy = (np.arange(ny) - (binning - 1) / 2.) / binning
    zx = (np.arange(nx) - (binning - 1) / 2.) / binning
    Y, X = np.meshgrid(zy, zx, indexing='ij')
    smooth = ndimage.map_coordinates(smooth_b, [Y, X], order=1, mode='nearest')
    return (skysub - smooth).astype(np.float32)


def model_binned(fit, ic):
    """The fitted focal-plane model on chip `ic`'s binned grid."""
    c = fit['_internal'][ic]
    x, y = c['xi'] / fit['scale'], c['eta'] / fit['scale']
    m = np.full(x.shape, fit['coef'][ic])
    if fit['order'] > 0:
        for t, cf in zip(_poly_terms(x, y, fit['order']), fit['coef'][fit['nchip']:]):
            m = m + cf * t
    return m


def mesh_correction(fit, ic, shape, cell=16, min_used=0.3, filt=3):
    """Masked-mesh correction to add to the focal-plane sky model.

    Residuals (binned image - model) are median-combined in cells of `cell`
    binned pixels (cell*binning full pixels; 16*16 = 256 px = 58") using only
    pixels kept by the sky fit (no galaxy ellipse, no sources).  Cells with
    fewer than `min_used` usable pixels -- in practice the galaxy ellipse --
    are set to 0, i.e. there the sky is the smooth focal-plane model alone and
    is NOT interpolated from the galaxy's surroundings.  The cell grid is
    median filtered (`filt` cells) and bilinearly expanded to full size.
    """
    c = fit['_internal'][ic]
    res = np.where(c['use'], c['img_b'] - model_binned(fit, ic), np.nan)
    ny_b, nx_b = res.shape
    ncy, ncx = int(np.ceil(ny_b / cell)), int(np.ceil(nx_b / cell))
    grid = np.zeros((ncy, ncx))
    for j in range(ncy):
        for i in range(ncx):
            blk = res[j * cell:(j + 1) * cell, i * cell:(i + 1) * cell]
            ok = np.isfinite(blk)
            if ok.mean() >= min_used:
                grid[j, i] = sigma_clipped_stats(blk[ok], sigma=3.0)[1]
    # Galaxy cells: keep at 0 through the filter (median of 0s and neighbours)
    grid = ndimage.median_filter(grid, size=filt, mode='nearest')
    ny, nx = shape
    full_bin = cell * fit['binning']
    zy = (np.arange(ny) - (full_bin - 1) / 2.) / full_bin
    zx = (np.arange(nx) - (full_bin - 1) / 2.) / full_bin
    Y, X = np.meshgrid(zy, zx, indexing='ij')
    return ndimage.map_coordinates(grid, [Y, X], order=1, mode='nearest').astype(np.float32)
