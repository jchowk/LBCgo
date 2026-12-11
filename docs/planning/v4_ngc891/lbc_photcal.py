"""Prototype photometric calibration of LBCgo coadds (candidate LBCgo module).

Zero points for coadds in ADU/s (LBCgo/SWarp output, ``BUNIT = ADU/s``):

    m_ref - m_inst = ZP + c * (colour - colour0),   m_inst = -2.5 log10(F [ADU/s])

so that m = -2.5 log10(F) + ZP + c * (colour - colour0) for a star of the
given standard colour.  ZP includes the atmospheric extinction at the
coadd's airmass and the SCAMP flux normalisation of that coadd.

References (Gaia through the ESA archive TAP; Landolt through VizieR's
plain ASU interface on a mirror; PS1 through the MAST catalogs API):

* Gaia DR3 synthetic photometry, GSPC (Montegriffo et al. 2023):
  Johnson-Kron-Cousins U, B, V, R, I standardised to Landolt, G < 17.65.
* Landolt (2009, AJ 137, 4186) UBVRI standards, via TAPVizieR.
* Pan-STARRS1 DR2 mean PSF magnitudes (MAST), transformed to JKC with a
  relation fitted to the GSPC stars of the same field (`fit_ps1_to_jkc`).

Photometry is SExtractor on the coadd with its weight map, local background
(``BACKPHOTO_TYPE LOCAL``), and the coadd's ``SATURATE``/``GAIN``; an aperture
correction from a curve of growth of bright isolated stars brings the
reference aperture to a large ("total") aperture.
"""
import os
import shutil
import subprocess
import tempfile
import warnings
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.table import Table
from astropy.coordinates import SkyCoord
from astropy.stats import sigma_clipped_stats
from astropy.wcs import WCS
import astropy.units as u

PIXSCALE = 0.225          # arcsec/pixel of the LBCgo coadds
# Aperture diameters (arcsec) for the curve of growth
APER_ARCSEC = np.array([1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 15.0])

# LBC filter -> (standard band, colour used for the colour term)
BANDS = {'SDT_Uspec': ('U', ('U', 'B')), 'Uspec': ('U', ('U', 'B')),
         'B-BESSEL': ('B', ('B', 'V')), 'B': ('B', ('B', 'V')),
         'V-BESSEL': ('V', ('B', 'V')), 'V': ('V', ('B', 'V')),
         'R-BESSEL': ('R', ('V', 'R')),
         'I-BESSEL': ('I', ('V', 'I')), 'I': ('I', ('V', 'I'))}


# ---------------------------------------------------------------------------
# Reference catalogues
# ---------------------------------------------------------------------------
def _gaia_query(q, tries=3):
    """ESA Gaia archive query: async with retries (transient HTTP 500s),
    then a synchronous attempt (fine below its 2000-row limit)."""
    import time
    from astroquery.gaia import Gaia
    last = None
    for k in range(tries):
        try:
            return Table(Gaia.launch_job_async(q).get_results())
        except Exception as err:
            last = err
            time.sleep(5 * (k + 1))
    try:
        return Table(Gaia.launch_job(q).get_results())
    except Exception:
        raise RuntimeError(f'Gaia query failed: {last}')


def query_gspc(center, radius, cache=None):
    """Gaia DR3 GSPC JKC photometry + astrometric quality in a cone."""
    if cache is not None and Path(cache).exists():
        return Table.read(cache)
    from astroquery.gaia import Gaia
    q = f"""SELECT g.source_id, g.ra, g.dec, g.pmra, g.pmdec, g.ref_epoch,
        g.phot_g_mean_mag, g.bp_rp, g.ruwe, g.phot_variable_flag,
        s.u_jkc_mag, s.u_jkc_flag, s.u_jkc_flux_error, s.u_jkc_flux,
        s.b_jkc_mag, s.b_jkc_flag, s.b_jkc_flux_error, s.b_jkc_flux,
        s.v_jkc_mag, s.v_jkc_flag, s.v_jkc_flux_error, s.v_jkc_flux,
        s.r_jkc_mag, s.r_jkc_flag, s.i_jkc_mag, s.i_jkc_flag,
        s.i_jkc_flux_error, s.i_jkc_flux
      FROM gaiadr3.gaia_source AS g
      JOIN gaiadr3.synthetic_photometry_gspc AS s USING (source_id)
      WHERE 1 = CONTAINS(POINT(g.ra, g.dec),
                         CIRCLE({center.ra.deg}, {center.dec.deg}, {radius.to_value(u.deg)}))"""
    t = _gaia_query(q)
    for b in 'UBVRI':
        t[b] = np.ma.filled(t[f'{b.lower()}_jkc_mag'].astype(float), np.nan)
        ok = np.ma.filled(t[f'{b.lower()}_jkc_flag'], 0) == 1
        t[b][~ok] = np.nan
        if f'{b.lower()}_jkc_flux' in t.colnames:
            t[f'e_{b}'] = 1.0857 * np.ma.filled(
                t[f'{b.lower()}_jkc_flux_error'] / t[f'{b.lower()}_jkc_flux'], np.nan)
    if cache is not None:
        t.write(cache, overwrite=True)
    return t


def query_gaia_all(center, radius, gmax=21.0, cache=None):
    """All Gaia DR3 sources (for the isolation test of reference stars)."""
    if cache is not None and Path(cache).exists():
        return Table.read(cache)
    from astroquery.gaia import Gaia
    q = f"""SELECT ra, dec, phot_g_mean_mag FROM gaiadr3.gaia_source
      WHERE phot_g_mean_mag < {gmax} AND 1 = CONTAINS(POINT(ra, dec),
            CIRCLE({center.ra.deg}, {center.dec.deg}, {radius.to_value(u.deg)}))"""
    t = _gaia_query(q)
    if cache is not None:
        t.write(cache, overwrite=True)
    return t


VIZIER_MIRRORS = ['https://vizier.cfa.harvard.edu', 'https://vizier.cds.unistra.fr',
                  'https://vizier.iucaa.in']


def query_vizier_asu(source, center, radius, timeout=150):
    """Cone query of a VizieR table through the plain ASU (TSV) interface,
    trying several mirrors (astroquery.vizier's endpoint and TAPVizieR were
    unreachable when this was written).  Returns an astropy Table of strings
    and numbers (all columns, ``-out.all``)."""
    import requests
    from astropy.io import ascii
    from urllib.parse import urlencode
    # '-out.all' must be sent without a value ('-out.all=' gives the default columns)
    query = urlencode({'-source': source, '-c': f'{center.ra.deg:.6f}{center.dec.deg:+.6f}',
                       '-c.rm': f'{radius.to_value(u.arcmin):.3f}',
                       '-out.max': 'unlimited'}) + '&-out.all'
    last = None
    for m in VIZIER_MIRRORS:
        try:
            r = requests.get(m + '/viz-bin/asu-tsv?' + query, timeout=timeout)
            r.raise_for_status()
            lines = [ln for ln in r.text.splitlines() if ln.strip() and not ln.startswith('#')]
            if len(lines) < 4:
                raise RuntimeError('no rows returned')
            # column names, units, dashes, then data (tab separated)
            return ascii.read([lines[0]] + lines[3:], format='tab', fast_reader=False)
        except Exception as err:          # try the next mirror
            last = err
    raise RuntimeError(f'VizieR query of {source} failed on all mirrors: {last}')


def query_landolt(center, radius, cache=None):
    """Landolt (2009, AJ 137, 4186) UBVRI standards in a cone, as U, B, V, I."""
    if cache is not None and Path(cache).exists():
        return Table.read(cache)
    t = query_vizier_asu('J/AJ/137/4186/stars', center, radius)
    c = SkyCoord([f'{a} {d}' for a, d in zip(t['RAJ2000'], t['DEJ2000'])],
                 unit=(u.hourangle, u.deg))

    def col(name):
        return np.array([float(v) if str(v).strip() not in ('', '--') else np.nan
                         for v in np.ma.filled(t[name].astype(str), '')])
    out = Table({'name': [str(n).strip() for n in t['Name']], 'ra': c.ra.deg, 'dec': c.dec.deg})
    V = col('Vmag')
    out['V'] = V
    out['B'] = V + col('B-V')
    out['U'] = out['B'] + col('U-B')
    out['I'] = V - col('V-I')
    out['e_V'] = col('e_Vmag')
    out['e_B'] = np.hypot(out['e_V'], col('e_B-V'))
    out['e_U'] = np.hypot(out['e_B'], col('e_U-B'))
    out['e_I'] = np.hypot(out['e_V'], col('e_V-I'))
    out['Nobs'] = col('Nobs')
    out['use'] = np.isfinite(V)
    if cache is not None:
        out.write(cache, overwrite=True)
    return out


def query_ps1(center, radius, cache=None, timeout=300):
    """Pan-STARRS1 DR2 mean PSF photometry from the MAST catalogs API."""
    if cache is not None and Path(cache).exists():
        return Table.read(cache)
    import io, requests
    from astropy.io import ascii
    cols = ['objID', 'raMean', 'decMean', 'nDetections', 'qualityFlag',
            'gMeanPSFMag', 'gMeanPSFMagErr', 'rMeanPSFMag', 'rMeanPSFMagErr',
            'iMeanPSFMag', 'iMeanPSFMagErr', 'zMeanPSFMag', 'zMeanPSFMagErr',
            'iMeanKronMag']
    params = {'ra': center.ra.deg, 'dec': center.dec.deg,
              'radius': radius.to_value(u.deg), 'nDetections.gt': 4,
              'columns': '[' + ','.join(cols) + ']', 'pagesize': 100000}
    r = requests.get('https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv',
                     params=params, timeout=timeout)
    r.raise_for_status()
    t = ascii.read(r.text, format='csv')
    for c in t.colnames:
        if 'Mag' in c:
            v = np.array(t[c], float)
            v[v < -900] = np.nan
            t[c] = v
    t = Table(t)
    if cache is not None:
        t.write(cache, overwrite=True)
    return t


# ---------------------------------------------------------------------------
# Photometry of a coadd
# ---------------------------------------------------------------------------
SEX_PARAMS = ['NUMBER', 'ALPHA_J2000', 'DELTA_J2000', 'XWIN_IMAGE', 'YWIN_IMAGE',
              f'FLUX_APER({len(APER_ARCSEC)})', f'FLUXERR_APER({len(APER_ARCSEC)})',
              'FLUX_AUTO', 'FLUXERR_AUTO', 'FLUX_MAX', 'BACKGROUND', 'FWHM_IMAGE',
              'ELONGATION', 'CLASS_STAR', 'FLAGS', 'IMAFLAGS_ISO', 'NIMAFLAGS_ISO']


def weight_flag_image(weight_file, out, frac=0.7, block=16):
    """uint8 flag image: 1 where the weight is zero (LBCgo masks saturated
    and bad input pixels, so saturated stars have zero-weight cores in the
    coadd), 2 where it is below `frac` of the local weight level (some inputs
    masked: e.g. saturated in some exposures only)."""
    from scipy import ndimage
    w = fits.getdata(weight_file).astype(np.float32)
    ny, nx = w.shape
    # local weight level: max of 16x16-block medians over 5x5 blocks, expanded
    nyb, nxb = ny // block, nx // block
    wb = np.median(w[:nyb * block, :nxb * block].reshape(nyb, block, nxb, block), axis=(1, 3))
    wb = ndimage.maximum_filter(wb, size=5)
    lev = np.repeat(np.repeat(wb, block, axis=0), block, axis=1)
    lev = np.pad(lev, ((0, ny - lev.shape[0]), (0, nx - lev.shape[1])), mode='edge')
    flag = np.zeros(w.shape, np.uint8)
    flag[w < frac * lev] = 2
    flag[w <= 0] = 1
    fits.writeto(out, flag, overwrite=True)


def sextractor_photometry(mosaic, weight=None, workdir=None, detect_thresh=5.0,
                          sex_exe=None, verbose=False):
    """Run SExtractor on an LBCgo coadd; return the catalogue as a Table.

    Saturation flag: ``SATUR_LEVEL`` = the coadd's ``SATURATE`` (LBCgo's
    conservative value in the coadd's units), so ``FLAGS & 4`` marks
    saturated stars.  Paths are staged in a space-free temp dir, since
    SExtractor splits its arguments at spaces.
    """
    mosaic = Path(mosaic)
    weight = Path(weight) if weight else Path(str(mosaic).replace('.fits', '.weight.fits'))
    hdr = fits.getheader(mosaic)
    if sex_exe is None:
        sex_exe = shutil.which('source-extractor') or shutil.which('sex')
        envbin = Path(os.sys.executable).parent
        for n in ('source-extractor', 'sex'):
            if (envbin / n).exists():
                sex_exe = str(envbin / n)
                break
    conf_dir = None
    try:
        import LBCgo
        conf_dir = Path(LBCgo.__path__[0]) / 'conf'
    except ImportError:
        pass
    with tempfile.TemporaryDirectory(prefix='lbcphot_') as tmp:
        tmp = Path(tmp)
        (tmp / 'img.fits').symlink_to(mosaic.resolve())
        if weight.exists():
            (tmp / 'wht.fits').symlink_to(weight.resolve())
        params = SEX_PARAMS if weight.exists() else SEX_PARAMS[:-2]
        if weight.exists():
            weight_flag_image(weight, tmp / 'flag.fits')
        (tmp / 'phot.param').write_text('\n'.join(params) + '\n')
        apers = ','.join(f'{d / PIXSCALE:.2f}' for d in APER_ARCSEC)
        cmd = [sex_exe, 'img.fits', '-CATALOG_NAME', 'cat.fits',
               '-CATALOG_TYPE', 'FITS_1.0', '-PARAMETERS_NAME', 'phot.param',
               '-DETECT_THRESH', str(detect_thresh), '-ANALYSIS_THRESH', str(detect_thresh),
               '-DETECT_MINAREA', '5', '-PHOT_APERTURES', apers,
               '-BACK_SIZE', '128', '-BACK_FILTERSIZE', '3',
               '-BACKPHOTO_TYPE', 'LOCAL', '-BACKPHOTO_THICK', '32',
               '-SATUR_LEVEL', str(hdr.get('SATURATE', 1e30)),
               '-GAIN', str(hdr.get('GAIN', 0.0)),
               '-PIXEL_SCALE', str(PIXSCALE), '-SEEING_FWHM', '1.0',
               '-MAG_ZEROPOINT', '0.0', '-DEBLEND_MINCONT', '0.001',
               '-CHECKIMAGE_TYPE', 'NONE', '-VERBOSE_TYPE', 'QUIET']
        if conf_dir is not None:
            cmd += ['-FILTER_NAME', str(conf_dir / 'default.conv'),
                    '-STARNNW_NAME', str(conf_dir / 'default.nnw')]
        if weight.exists():
            cmd += ['-WEIGHT_TYPE', 'MAP_WEIGHT', '-WEIGHT_IMAGE', 'wht.fits',
                    '-FLAG_IMAGE', 'flag.fits', '-FLAG_TYPE', 'OR']
        if verbose:
            print(' '.join(cmd))
        subprocess.run(cmd, cwd=tmp, check=True)
        cat = Table.read(tmp / 'cat.fits', hdu=2)
        if weight.exists():
            # Weight flag in the stellar core only (+-1" box): saturated cores
            # are zero-weight holes; flagged pixels in the far isophote
            # (chip gaps, dither edges) do not matter for aperture photometry
            flag = fits.getdata(tmp / 'flag.fits')
            ny, nx = flag.shape
            h = int(round(1.0 / PIXSCALE))
            xc = np.clip(np.round(np.asarray(cat['XWIN_IMAGE']) - 1).astype(int), 0, nx - 1)
            yc = np.clip(np.round(np.asarray(cat['YWIN_IMAGE']) - 1).astype(int), 0, ny - 1)
            core = np.zeros(len(cat), np.uint8)
            for k, (x, y) in enumerate(zip(xc, yc)):
                core[k] = flag[max(y - h, 0):y + h + 1, max(x - h, 0):x + h + 1].max()
            cat['CORE_WFLAG'] = core
    cat.meta['MOSAIC'] = mosaic.name
    for k in ('FILTER', 'AIRMASS', 'MJD-OBS', 'SATURATE', 'GAIN', 'TEXPTIME', 'BUNIT'):
        cat.meta[k] = hdr.get(k)
    return cat


# ---------------------------------------------------------------------------
# Matching, star selection, aperture correction
# ---------------------------------------------------------------------------
def match(ref, cat, radius=0.6 * u.arcsec, ra='ra', dec='dec', epoch_mjd=None):
    """Nearest-neighbour match of reference stars to catalogue sources.

    Gaia positions are moved to the observation epoch when proper motions
    are present.  Returns (ref_index, cat_index, separation).
    """
    rra, rdec = np.asarray(ref[ra], float), np.asarray(ref[dec], float)
    if epoch_mjd is not None and 'pmra' in ref.colnames:
        dt = (epoch_mjd - 57388.5) / 365.25          # years from J2016.0
        pmra = np.nan_to_num(np.asarray(np.ma.filled(ref['pmra'], 0.0), float))
        pmde = np.nan_to_num(np.asarray(np.ma.filled(ref['pmdec'], 0.0), float))
        rdec = rdec + pmde * dt / 3.6e6
        rra = rra + pmra * dt / 3.6e6 / np.cos(np.radians(rdec))
    rc = SkyCoord(rra, rdec, unit='deg')
    cc = SkyCoord(cat['ALPHA_J2000'], cat['DELTA_J2000'], unit='deg')
    idx, sep, _ = rc.match_to_catalog_sky(cc)
    ok = sep < radius
    return np.nonzero(ok)[0], idx[ok], sep[ok]


def isolated(ref_ra, ref_dec, all_ra, all_dec, all_g, ref_g, radius=6.0, dmag=3.0):
    """True for reference stars with no Gaia neighbour within `radius` arcsec
    that is fainter by less than `dmag` (or brighter)."""
    rc = SkyCoord(ref_ra, ref_dec, unit='deg')
    ac = SkyCoord(all_ra, all_dec, unit='deg')
    i1, i2, sep, _ = ac.search_around_sky(rc, radius * u.arcsec)
    bad = np.zeros(len(rc), bool)
    for a, b, s in zip(i1, i2, sep):
        if s.arcsec < 0.3:          # itself
            continue
        if all_g[b] < ref_g[a] + dmag:
            bad[a] = True
    return ~bad


def good_star_mask(cat, sat_frac=0.7, allow_blend=False):
    """Clean, unsaturated, point-like detections.

    Requires full weight in the stellar core (``CORE_WFLAG == 0``; LBCgo gives
    saturated input pixels zero weight), ``FLUX_MAX`` below `sat_frac` x
    ``SATURATE``, and SExtractor ``FLAGS == 0`` -- or, with `allow_blend`
    (for stars already known to be isolated, e.g. from Gaia), only the
    neighbour/blend bits 1 and 2."""
    sat = cat.meta.get('SATURATE') or np.inf
    core = cat['CORE_WFLAG'] == 0 if 'CORE_WFLAG' in cat.colnames else True
    fl = (cat['FLAGS'] & ~3) == 0 if allow_blend else cat['FLAGS'] == 0
    return (fl & core & (cat['FLUX_MAX'] < sat_frac * sat) &
            (cat['ELONGATION'] < 1.3) & (cat['FLUX_APER'][:, -1] > 0))


def aperture_correction(cat, sel, i_ref, i_tot, nmin=10):
    """Median magnitude difference between aperture `i_ref` and the large
    aperture `i_tot` for bright, clean, isolated stars `sel` (curve of
    growth).  Returns (apcor_mag, scatter, n, growth curve)."""
    f = cat['FLUX_APER'][sel]
    snr = f[:, i_ref] / cat['FLUXERR_APER'][sel][:, i_ref]
    bright = snr > 200
    if bright.sum() < nmin:
        bright = snr > np.sort(snr)[-nmin] if len(snr) >= nmin else np.ones(len(snr), bool)
    f = f[bright]
    dm = -2.5 * np.log10(f[:, i_ref] / f[:, i_tot])
    mean, med, std = sigma_clipped_stats(dm, sigma=3)
    growth = np.array([sigma_clipped_stats(-2.5 * np.log10(f[:, k] / f[:, i_tot]), sigma=3)[1]
                       for k in range(f.shape[1])])
    return med, std, int(bright.sum()), growth


# ---------------------------------------------------------------------------
# Zero point fit
# ---------------------------------------------------------------------------
def fit_zeropoint(dm, colour, err=None, colour0=0.0, colour_term=None, clip=3.0,
                  niter=10):
    """Robust fit of dm = m_ref - m_inst = ZP + c (colour - colour0).

    `colour_term` fixes c (e.g. from the standard field); otherwise it is fit.
    Uncertainties: bootstrap over stars.  Returns a dict.
    """
    dm, colour = np.asarray(dm, float), np.asarray(colour, float)
    w = np.ones_like(dm) if err is None else 1.0 / np.clip(np.asarray(err, float), 0.01, None) ** 2
    ok = np.isfinite(dm) & np.isfinite(colour) & np.isfinite(w)
    x = colour - colour0

    def solve(m):
        if colour_term is None:
            A = np.vstack([np.ones(m.sum()), x[m]]).T
            sw = np.sqrt(w[m])
            p, *_ = np.linalg.lstsq(A * sw[:, None], dm[m] * sw, rcond=None)
            return p
        return np.array([np.average(dm[m] - colour_term * x[m], weights=w[m]), colour_term])

    if ok.sum() < 5:
        nan = np.nan
        return dict(zp=nan, c=nan if colour_term is None else colour_term, e_zp=nan,
                    e_c=nan, rms=nan, n=int(ok.sum()), n_in=int(ok.sum()),
                    keep=ok, resid=np.full_like(dm, nan), colour0=colour0)
    keep = ok.copy()
    for _ in range(niter):
        p = solve(keep)
        res = dm - (p[0] + p[1] * x)
        mad = 1.4826 * np.median(np.abs(res[keep] - np.median(res[keep])))
        new = ok & (np.abs(res) < clip * max(mad, 0.005))
        if np.array_equal(new, keep):
            break
        keep = new
    rng = np.random.default_rng(0)
    idx = np.nonzero(keep)[0]
    boots = []
    for _ in range(300):
        m = np.zeros_like(keep)
        m[rng.choice(idx, idx.size, replace=True)] = True
        boots.append(solve(m))
    boots = np.array(boots)
    return dict(zp=p[0], c=p[1], e_zp=boots[:, 0].std(), e_c=boots[:, 1].std() if colour_term is None else 0.0,
                rms=mad, n=int(keep.sum()), n_in=int(ok.sum()), keep=keep, resid=res,
                colour0=colour0)
