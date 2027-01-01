"""Photometric zero points for the NGC 891 and SA98 LBC coadds.

For every coadd: SExtractor photometry (lbc_photcal), aperture correction
from a curve of growth, match to Gaia DR3 GSPC (JKC, Landolt system), and a
robust fit of  m_ref - m_inst = ZP + c (colour - colour0).

Two zero points are reported per coadd:
  ZP       : for the coadd as it is (pixel values in the coadd's "ADU/s",
             which include SCAMP's per-exposure FLXSCALE normalisation);
  ZP_rate  : for the count rate actually detected (ADU/s of a single
             exposure, averaged over the inputs):
             ZP_rate = ZP + 2.5 log10 < 1 / (FLXSCALE * EXPTIME) >.
ZP_rate must agree between coadds of the same data (def vs ext_bigmesh) and,
after extinction, between the SA98 and NGC 891 fields.

Colour terms: free in SA98 (standard field, wide colour range); for NGC 891
both free and fixed to the SA98 value.  For NGC 891, Pan-STARRS1 stars
(transformed to JKC with a relation fitted to the GSPC stars of the same
field) extend the reference to fainter, unsaturated stars in B, V, I.

Outputs (ngc891/qa/photcal/): zeropoints.ecsv, zp_<coadd>.pdf, ps1_to_jkc.ecsv.

Usage:  python 08_zeropoints.py <LBCgo checkout>
"""
import sys
from pathlib import Path

import numpy as np
from astropy.table import Table, vstack
from astropy.coordinates import SkyCoord
from astropy.io import fits
import astropy.units as u
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import BASE_DIR, WORK_DIR as RED, FINAL_DIR, PHOTCAL_DIR as OUT, PHOTCAL_CACHE as CACHE, add_lbcgo
OUT.mkdir(parents=True, exist_ok=True)
CACHE.mkdir(parents=True, exist_ok=True)
add_lbcgo(sys.argv)
import lbc_photcal as pc

plt.rcParams.update({'font.family': 'sans-serif',
                     'font.sans-serif': ['Geneva', 'Helvetica', 'Lucida Grande'],
                     'mathtext.fontset': 'cm', 'xtick.direction': 'in',
                     'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
                     'xtick.minor.visible': True, 'ytick.minor.visible': True,
                     'xtick.labelsize': 'large', 'ytick.labelsize': 'large',
                     'xtick.major.size': 6, 'ytick.major.size': 6,
                     'xtick.minor.size': 3, 'ytick.minor.size': 3,
                     'errorbar.capsize': 0, 'pdf.fonttype': 42})

FIELDS = {
    'SA98': dict(center=SkyCoord(103.0, -0.3228, unit='deg'),
                 coadds=sorted((RED / 'SA98').glob('SA98.*.mos.fits'))),
    'NGC891': dict(center=SkyCoord(35.6375, 42.3733, unit='deg'),
                   coadds=sorted(FINAL_DIR.glob('NGC891.*.mos.fits'))),
}
RADIUS = 0.30 * u.deg
COLOUR0 = {('U', 'B'): 0.5, ('B', 'V'): 0.8, ('V', 'I'): 1.0}   # pivot colours
LBC_FILTER = {'SDT_Uspe': 'SDT_Uspec'}                           # 8-char header names


def coadd_rate_factor(mosaic):
    """2.5 log10 < 1/(FLXSCALE*EXPTIME) > over the coadd's exposures."""
    t = Table.read(str(mosaic).replace('.mos.fits', '.mos.inputs.ecsv'))
    _, first = np.unique(t['exposure'], return_index=True)
    ft = np.asarray(t['flxscale'])[first] * np.asarray(t['exptime'])[first]
    return 2.5 * np.log10(np.mean(1.0 / ft)), ft


def reference_table(field, center):
    """GSPC stars of the field with the quality cuts and isolation flag."""
    g = pc.query_gspc(center, RADIUS, cache=CACHE / f'gspc_{field}.ecsv')
    allg = pc.query_gaia_all(center, RADIUS, cache=CACHE / f'gaia_all_{field}.ecsv')
    iso = pc.isolated(g['ra'], g['dec'], allg['ra'], allg['dec'],
                      np.asarray(allg['phot_g_mean_mag']), np.asarray(g['phot_g_mean_mag']))
    good = (np.ma.filled(g['ruwe'], 99) < 1.4) & iso & \
           (np.ma.filled(g['phot_variable_flag'].astype(str), '') != 'VARIABLE')
    g['use'] = good
    return g


def photometry(mosaic):
    """Cached SExtractor catalogue of a coadd."""
    cf = CACHE / mosaic.name.replace('.fits', '.phot.fits')
    if cf.exists() and cf.stat().st_mtime > mosaic.stat().st_mtime:
        return Table.read(cf)
    cat = pc.sextractor_photometry(mosaic)
    cat.write(cf, overwrite=True)
    return cat


def instrumental(cat, sel_ref):
    """Aperture-corrected instrumental magnitudes; returns (m_inst, err, info)."""
    good = pc.good_star_mask(cat)
    if (good & sel_ref).sum() < 10:
        # No usable reference stars (all saturated): bright, clean point sources
        snr = cat['FLUX_APER'][:, 4] / cat['FLUXERR_APER'][:, 4]
        sel_ref = (cat['CLASS_STAR'] > 0.9) & (snr > 100)
    fwhm = np.median(cat['FWHM_IMAGE'][good & sel_ref]) * pc.PIXSCALE
    i_ref = int(np.argmin(np.abs(pc.APER_ARCSEC - 3.0 * fwhm)))
    i_tot = int(np.nonzero(pc.APER_ARCSEC == 12.0)[0][0])
    apc, apc_rms, n_apc, growth = pc.aperture_correction(cat, good & sel_ref, i_ref, i_tot)
    f = cat['FLUX_APER'][:, i_ref]
    ef = cat['FLUXERR_APER'][:, i_ref]
    with np.errstate(invalid='ignore', divide='ignore'):
        # apc = m(D_ref) - m(12") > 0, so the 12" (total) magnitude is m(D_ref) - apc.
        # (Before 2026-12-12 this was "+ apc", which made every ZP too small by 2*apc.)
        m = -2.5 * np.log10(f) - apc
        em = 1.0857 * ef / f
    return m, em, dict(fwhm=fwhm, d_ref=pc.APER_ARCSEC[i_ref], apcor=apc,
                       apcor_rms=apc_rms, n_apcor=n_apc, growth=growth)


def ps1_to_jkc(ps1, ref, field):
    """Fit X_JKC - ps1band = poly2(g-r) on GSPC stars (B<-g, V<-r, I<-i) and
    return a Table of JKC B, V, I for all PS1 stars."""
    gi, gj, _ = pc.match(ref, Table({'ALPHA_J2000': ps1['raMean'], 'DELTA_J2000': ps1['decMean']}))
    gg, pp = ref[gi], ps1[gj]
    grr = np.asarray(pp['gMeanPSFMag'] - pp['rMeanPSFMag'], float)
    gr_all = np.asarray(ps1['gMeanPSFMag'] - ps1['rMeanPSFMag'], float)
    out = Table({'gr': gr_all})
    for band, pband in (('B', 'g'), ('V', 'r'), ('I', 'i')):
        y = np.asarray(gg[band], float) - np.asarray(pp[f'{pband}MeanPSFMag'], float)
        ok = gg['use'] & np.isfinite(y) & np.isfinite(grr) & \
             (np.asarray(pp['rMeanPSFMag']) > 14.0) & (grr > 0.3) & (grr < 1.2)
        coef = np.polyfit(grr[ok], y[ok], 2)
        for _ in range(5):
            res = y - np.polyval(coef, grr)
            sig = 1.4826 * np.median(np.abs(res[ok] - np.median(res[ok])))
            ok &= np.abs(res) < 3 * sig
            coef = np.polyfit(grr[ok], y[ok], 2)
        ps1_transforms.append((field, band, pband, *coef, sig, int(ok.sum())))
        print(f'  PS1->JKC {band} = {pband} + {coef[2]:+.3f} {coef[1]:+.3f}(g-r) {coef[0]:+.3f}(g-r)^2 '
              f'rms {sig:.3f} N={ok.sum()}')
        out[band] = np.asarray(ps1[f'{pband}MeanPSFMag'], float) + np.polyval(coef, gr_all)
    return out


def plot_fit(ax_c, ax_m, colour, mref, dm, fit, label, col='k'):
    k = fit['keep']
    ax_c.plot(colour[~k], dm[~k], 'x', color='0.7', ms=3)
    ax_c.plot(colour[k], dm[k], 'o', color=col, ms=3, alpha=0.6, label=label)
    if k.sum() == 0 or not np.isfinite(fit['zp']):
        return
    xx = np.linspace(np.nanmin(colour), np.nanmax(colour), 10)
    ax_c.plot(xx, fit['zp'] + fit['c'] * (xx - fit['colour0']), '-', color=col)
    ax_m.plot(mref[~k], dm[~k], 'x', color='0.7', ms=3)
    ax_m.plot(mref[k], dm[k], 'o', color=col, ms=3, alpha=0.6)


rows = []
colour_terms = {}           # band -> c from SA98 (GSPC)
ps1_transforms = []
if not FIELDS['SA98']['coadds'] and (OUT / 'zeropoints.ecsv').exists():
    # SA98 coadds not present (regenerate with 01 + 07): keep the earlier SA98
    # results and their colour terms
    prev = Table.read(OUT / 'zeropoints.ecsv')
    # Tables written before the aperture-correction sign fix (2026-12-12) have
    # zp and zp_rate too small by 2*apcor.  apcor is a constant per coadd, so
    # the fix is an exact shift; colour terms and rms are unchanged.
    if not prev.meta.get('apcor_sign_fixed', False):
        sa = prev['field'] == 'SA98'
        for c in ('zp', 'zp_rate'):
            prev[c][sa] = prev[c][sa] + 2 * prev['apcor'][sa]
        print('Corrected reused SA98 zp/zp_rate by +2*apcor (aperture-correction sign fix)')
    for r in prev[prev['field'] == 'SA98']:
        rows.append(tuple(r[c] for c in prev.colnames))
        if r['method'] == 'gspc_free':
            colour_terms[r['band']] = (float(r['c']), float(r['e_c']))
    print('SA98 coadds not found: reusing SA98 rows and colour terms from zeropoints.ecsv')
for field in ('SA98', 'NGC891'):
    F = FIELDS[field]
    if not F['coadds']:
        continue
    ref = reference_table(field, F['center'])
    ps1 = None
    if field == 'NGC891':
        ps1 = pc.query_ps1(F['center'], RADIUS, cache=CACHE / f'ps1_{field}.ecsv')
        ps1_jkc = ps1_to_jkc(ps1, ref, field)      # JKC B, V, I for every PS1 star
    for mos in F['coadds']:
        hdr = fits.getheader(mos)
        filt = LBC_FILTER.get(hdr['FILTER'].strip(), hdr['FILTER'].strip())
        band, (c1, c2) = pc.BANDS[filt]
        variant = mos.name.split('.')[-3] if field == 'NGC891' else 'def'
        cat = photometry(mos)
        ri, ci, _ = pc.match(ref, cat, epoch_mjd=hdr['MJD-OBS'])
        R, C = ref[ri], cat[ci]
        sel_ref = np.zeros(len(cat), bool); sel_ref[ci[R['use']]] = True
        m_inst, e_inst, info = instrumental(cat, sel_ref)
        mi, ei = m_inst[ci], e_inst[ci]
        colour = np.asarray(R[c1] - R[c2], float)
        mref = np.asarray(R[band], float)
        eref = np.asarray(R[f'e_{band}'], float)
        use = (R['use'] & pc.good_star_mask(C, allow_blend=True) & np.isfinite(mref) & np.isfinite(colour)
               & np.isfinite(mi) & (ei < 0.02) & (eref < 0.03))
        dm = mref - mi
        c0 = COLOUR0[(c1, c2)]
        rate_fac, ft = coadd_rate_factor(mos)
        fits_done = {}
        fit = pc.fit_zeropoint(dm[use], colour[use], err=np.hypot(ei[use], eref[use]),
                               colour0=c0)
        fits_done['gspc_free'] = fit

        # Landolt (2009) standards in SA98: independent check of GSPC
        if field == 'SA98':
            lan = pc.query_landolt(F['center'], 15 * u.arcmin, cache=CACHE / 'landolt_sa98.ecsv')
            li, lj, _ = pc.match(lan, cat, radius=1.0 * u.arcsec)
            L_, CL = lan[li], cat[lj]
            col_l = np.asarray(L_[c1] - L_[c2], float)
            mref_l = np.asarray(L_[band], float)
            ml, el = m_inst[lj], e_inst[lj]
            use_l = pc.good_star_mask(CL, allow_blend=True) & np.isfinite(mref_l) & np.isfinite(col_l) & np.isfinite(ml)
            fits_done['landolt_free'] = pc.fit_zeropoint((mref_l - ml)[use_l], col_l[use_l], colour0=c0)
            fits_done['landolt_fixc'] = pc.fit_zeropoint((mref_l - ml)[use_l], col_l[use_l], colour0=c0,
                                                         colour_term=fit['c'])
            print(f'    Landolt: {len(lan)} stars, {len(li)} matched, {use_l.sum()} clean & unsaturated')
        if field == 'SA98':
            colour_terms[band] = (fit['c'], fit['e_c'])
        elif band in colour_terms:
            fits_done['gspc_fixc'] = pc.fit_zeropoint(dm[use], colour[use],
                                                      err=np.hypot(ei[use], eref[use]),
                                                      colour0=c0, colour_term=colour_terms[band][0])

        # Pan-STARRS1 stars transformed to JKC (NGC 891, B/V/I): fainter references
        ps1_res = None
        if ps1 is not None and band in 'BVI' and band in colour_terms:
            pband = {'B': 'g', 'V': 'r', 'I': 'i'}[band]
            pi, pj, _ = pc.match(Table({'ra': ps1['raMean'], 'dec': ps1['decMean']}), cat)
            P, Cp, J = ps1[pi], cat[pj], ps1_jkc[pi]
            mref_p = np.asarray(J[band], float)
            col_p = np.asarray(J[c1] - J[c2], float)
            gr = np.asarray(J['gr'], float)
            mi_p, ei_p = m_inst[pj], e_inst[pj]
            use_p = (pc.good_star_mask(Cp) & np.isfinite(mref_p) & np.isfinite(col_p) &
                     np.isfinite(mi_p) & (ei_p < 0.02) &
                     (np.asarray(P[f'{pband}MeanPSFMagErr'], float) < 0.02) &
                     (np.asarray(P['rMeanPSFMag']) > 15.0) & (gr > 0.3) & (gr < 1.2) &
                     (np.asarray(Cp['CLASS_STAR']) > 0.8))
            ps1_res = (col_p, mref_p, mref_p - mi_p, use_p)
            if use_p.sum() > 10:
                fits_done['ps1_fixc'] = pc.fit_zeropoint((mref_p - mi_p)[use_p], col_p[use_p],
                                                         colour0=c0, colour_term=colour_terms[band][0])

        for name, f_ in fits_done.items():
            rows.append((field, mos.name, variant, filt, band, f'{c1}-{c2}', name,
                         float(hdr['AIRMASS']), f_['n'], f_['zp'], f_['e_zp'], f_['c'],
                         f_['e_c'], f_['rms'], f_['zp'] + rate_fac, rate_fac,
                         info['fwhm'], info['d_ref'], info['apcor'], info['apcor_rms']))
            print(f"{field:6s} {mos.name:42s} {name:9s} N={f_['n']:4d} ZP={f_['zp']:.3f}±{f_['e_zp']:.3f} "
                  f"c={f_['c']:+.3f}±{f_['e_c']:.3f} rms={f_['rms']:.3f} ZP_rate={f_['zp'] + rate_fac:.3f} "
                  f"FWHM={info['fwhm']:.2f}\" apcor={info['apcor']:+.3f}")

        # Figure: residual vs colour and vs magnitude (+ curve of growth)
        fig, axs = plt.subplots(1, 4, figsize=(20, 4.3))
        plot_fit(axs[0], axs[1], colour[use], mref[use], dm[use], fits_done['gspc_free'], 'Gaia GSPC')
        if ps1_res is not None and 'ps1_fixc' in fits_done:
            col_p, mref_p, dm_p, use_p = ps1_res
            plot_fit(axs[0], axs[1], col_p[use_p], mref_p[use_p], dm_p[use_p],
                     fits_done['ps1_fixc'], 'PS1 → JKC', col='C1')
        f0 = fits_done.get('ps1_fixc', fits_done['gspc_free'])
        if not np.isfinite(f0['zp']):
            f0 = fits_done.get('gspc_fixc', f0)
        for ax in axs[:2]:
            if np.isfinite(f0['zp']):
                ax.set_ylim(f0['zp'] - 0.3, f0['zp'] + 0.3)
            ax.set_ylabel(f'{band}$_{{\\rm ref}}$ − m$_{{\\rm inst}}$')
        axs[0].set_xlabel(f'{c1} − {c2}'); axs[1].set_xlabel(band)
        axs[0].legend(fontsize=9, frameon=False)
        # Residual map across the coadd (best fit: PS1 if present, else GSPC)
        if ps1_res is not None and 'ps1_fixc' in fits_done:
            kk = fits_done['ps1_fixc']['keep']; rr = fits_done['ps1_fixc']['resid'][kk]
            xs = np.asarray(Cp['XWIN_IMAGE'])[use_p][kk]; ys = np.asarray(Cp['YWIN_IMAGE'])[use_p][kk]
        else:
            kk = fits_done['gspc_free']['keep']; rr = fits_done['gspc_free']['resid'][kk]
            xs = np.asarray(C['XWIN_IMAGE'])[use][kk]; ys = np.asarray(C['YWIN_IMAGE'])[use][kk]
        if len(rr):
            sc = axs[3].scatter(xs * pc.PIXSCALE / 60, ys * pc.PIXSCALE / 60, c=rr, s=8,
                                cmap='RdBu_r', vmin=-0.1, vmax=0.1)
            fig.colorbar(sc, ax=axs[3], label='residual [mag]')
            axs[3].set_aspect('equal'); axs[3].set_xlabel('x [arcmin]'); axs[3].set_ylabel('y [arcmin]')
            # residual in a 3x3 grid, for the table
            gx = np.clip((3 * xs / np.max(xs + 1)).astype(int), 0, 2)
            gy = np.clip((3 * ys / np.max(ys + 1)).astype(int), 0, 2)
            grid = np.array([[np.median(rr[(gx == i) & (gy == j)]) if ((gx == i) & (gy == j)).sum() > 5 else np.nan
                              for i in range(3)] for j in range(3)])
            spatial_rms = np.nanstd(grid)
            print(f'    residual 3x3 grid (mag; rows = y bins):\n' +
                  '\n'.join('      ' + ' '.join(f'{v:+.3f}' for v in row) for row in grid[::-1]) +
                  f'\n    spatial rms of grid medians {spatial_rms:.3f}')
        else:
            spatial_rms = np.nan
        axs[2].plot(pc.APER_ARCSEC, info['growth'], 'o-k')
        axs[2].axvline(info['d_ref'], color='C0', ls=':')
        axs[2].set_xlabel('aperture diameter [arcsec]')
        axs[2].set_ylabel('m(D) − m(12")')
        fig.suptitle(f'{mos.name}: ZP = {f0["zp"]:.3f} ± {f0["e_zp"]:.3f}, '
                     f'c = {f0["c"]:+.3f} (colour0 {c0}), X = {hdr["AIRMASS"]:.3f}')
        fig.tight_layout()
        fig.savefig(OUT / f'zp_{mos.name.replace(".mos.fits", "")}.pdf', dpi=300)
        plt.close(fig)

res = Table(rows=rows, names=['field', 'coadd', 'variant', 'filter', 'band', 'colour',
                              'method', 'airmass', 'n', 'zp', 'e_zp', 'c', 'e_c', 'rms',
                              'zp_rate', 'rate_factor', 'fwhm_arcsec', 'aper_ref_arcsec',
                              'apcor', 'apcor_rms'])
for c in ('zp', 'e_zp', 'c', 'e_c', 'rms', 'zp_rate', 'rate_factor', 'apcor', 'apcor_rms'):
    res[c].format = '.4f'
res.meta['definition'] = ('m = -2.5 log10(F [coadd units, ADU/s]) + zp + c*(colour - colour0); '
                          'F = flux in a 12" diameter aperture (aperture-corrected); '
                          'zp_rate: same for the count rate detected per exposure')
res.meta['apcor_sign_fixed'] = True     # m_tot = m(D_ref) - apcor (fixed 2026-12-12)
res.meta['colour0'] = {f'{a}-{b}': v for (a, b), v in COLOUR0.items()}
res.write(OUT / 'zeropoints.ecsv', overwrite=True)
Table(rows=ps1_transforms, names=['field', 'band', 'ps1_band', 'a2', 'a1', 'a0', 'rms', 'n']).write(
    OUT / 'ps1_to_jkc.ecsv', overwrite=True)
