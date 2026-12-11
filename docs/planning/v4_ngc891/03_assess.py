"""Stage 3: assess astrometry and sky subtraction of the NGC 891 variants.

Writes to ngc891/qa/:
  astrometry_summary.ecsv     per filter/variant/chip: matches, rms, flags
  gaia_on_galaxy.ecsv         recovery of Gaia stars projected on the galaxy
  wcs_differences.ecsv        chip-2 WCS differences between variants (mas)
  profiles_<filter>.pdf       minor/major-axis profiles from each mosaic
  sky_<filter>.ecsv           sky level/rms in galaxy-free regions + annuli
  mosaics_<filter>.png        cutouts around the galaxy at a sky-level stretch
"""
import sys, warnings
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.table import Table, vstack
from astropy.wcs import WCS, FITSFixedWarning
from astropy.coordinates import SkyCoord
from astropy.stats import sigma_clipped_stats
import astropy.units as u
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

warnings.simplefilter('ignore', FITSFixedWarning)
warnings.simplefilter('ignore', UserWarning)

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import BASE_DIR, QA_DIR as QA, WORK_DIR as RED, WORK_OBJ as OBJ, WORK_MOS, add_lbcgo
QA.mkdir(exist_ok=True)
_args = add_lbcgo(sys.argv)
from LBCgo.lbcregister import wcs_from_head
import lbc_extsky as xs

# User's matplotlib style
plt.rcParams.update({'font.family': 'sans-serif',
                     'font.sans-serif': ['Geneva', 'Helvetica', 'Lucida Grande'],
                     'mathtext.fontset': 'cm', 'xtick.direction': 'in',
                     'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
                     'xtick.minor.visible': True, 'ytick.minor.visible': True,
                     'xtick.labelsize': 'large', 'ytick.labelsize': 'large',
                     'xtick.major.size': 6, 'ytick.major.size': 6,
                     'xtick.minor.size': 3, 'ytick.minor.size': 3,
                     'errorbar.capsize': 0, 'pdf.fonttype': 42})

FILTERS = _args or ['I-BESSEL', 'V-BESSEL', 'SDT_Uspec', 'B-BESSEL']
VARIANTS = ['def', 'leg', 'ext']
CAMERA = {'I-BESSEL': 'lbcr', 'V-BESSEL': 'lbcr', 'SDT_Uspec': 'lbcb', 'B-BESSEL': 'lbcb'}
CEN = SkyCoord('02h22m33.41s', '+42d20m56.9s')
PA = 22.9
BODY = dict(center=CEN, a=6.75, b=1.25, pa=PA)      # D25 ellipse
OUTER = dict(center=CEN, a=8.5, b=2.5, pa=PA)       # sky-fit mask


def galaxy_coords(ra, dec):
    """(major, minor) offsets in arcsec from the galaxy centre."""
    xi, eta = xs.tangent_offsets(ra, dec, CEN.ra.deg, CEN.dec.deg)
    xi, eta = xi * 3600., eta * 3600.
    p = np.radians(PA)
    return xi * np.sin(p) + eta * np.cos(p), xi * np.cos(p) - eta * np.sin(p)


def inside(ra, dec, e):
    return xs.ellipse_mask(ra, dec, e['center'], e['a'], e['b'], e['pa'])


# ---------------------------------------------------------------------------
# 1. Astrometry QA tables
# ---------------------------------------------------------------------------
rows = []
for flt in FILTERS:
    for var in VARIANTS:
        f = OBJ / f'{flt}.{var}' / 'astrometry_qa.ecsv'
        if not f.exists():
            continue
        q = Table.read(f)
        for chip in range(1, 5):
            s = q[q['chip'] == chip]
            rms_ref = np.hypot(s['ref_rms_x'], s['ref_rms_y']) if 'ref_rms_x' in s.colnames else np.nan
            rows.append((flt, var, chip, len(s),
                         np.median(s['n_cat']) if 'n_cat' in s.colnames else -1,
                         np.median(s['n_match']) if 'n_match' in s.colnames else -1,
                         1e3 * np.median(s['match_rms']) if 'match_rms' in s.colnames else np.nan,
                         1e3 * np.median(rms_ref),
                         1e3 * np.median(s['match_dra']) if 'match_dra' in s.colnames else np.nan,
                         1e3 * np.median(s['match_ddec']) if 'match_ddec' in s.colnames else np.nan,
                         int(np.sum(s['bad'])),
                         ';'.join(sorted(set(r for r in s['reason'] if r)))))
astq = Table(rows=rows, names=['filter', 'variant', 'chip', 'n_exp', 'n_cat_med',
                               'n_match_med', 'match_rms_mas', 'scamp_ref_rms_mas',
                               'dra_mas', 'ddec_mas', 'n_bad', 'reasons'])
for c in ('match_rms_mas', 'scamp_ref_rms_mas', 'dra_mas', 'ddec_mas'):
    astq[c].format = '.1f'
astq.write(QA / 'astrometry_summary.ecsv', overwrite=True)
astq.pprint(max_lines=-1, max_width=-1)

# ---------------------------------------------------------------------------
# 2. Gaia stars on the galaxy: are they detected, and do they match?
# ---------------------------------------------------------------------------
ref = Table.read(OBJ / 'I-BESSEL.def' / 'refcat_gaiadr3.ldac', hdu='LDAC_OBJECTS')  # epoch-propagated SCAMP refcat
magcol = [c for c in ref.colnames if c.upper().startswith('MAG')][:1]
refpos = SkyCoord(ref['X_WORLD'], ref['Y_WORLD'], unit='deg')
rows = []
for flt in FILTERS:
    for var in VARIANTS:
        wd = OBJ / f'{flt}.{var}'
        for chipf in sorted(wd.glob('*_2.fits')):
            head = chipf.with_suffix('.head')
            catf = chipf.with_suffix('.cat')
            if not (head.exists() and catf.exists()):
                continue
            w = wcs_from_head(str(chipf))
            ny, nx = 4608, 2048
            x, y = w.world_to_pixel(refpos)
            on = (x > 20) & (x < nx - 20) & (y > 20) & (y < ny - 20)
            ra, dec = ref['X_WORLD'], ref['Y_WORLD']
            reg_body = on & inside(ra, dec, BODY)
            reg_off = on & ~inside(ra, dec, OUTER)
            cat = Table.read(catf, hdu='LDAC_OBJECTS')
            pos = w.pixel_to_world(np.asarray(cat['XWIN_IMAGE']) - 1,
                                   np.asarray(cat['YWIN_IMAGE']) - 1)
            clean = (cat['FLAGS'] == 0) & (cat['MAGERR_AUTO'] < 0.05)
            for name, sel in (('body', reg_body), ('off', reg_off)):
                if sel.sum() == 0:
                    continue
                _, sep_all, _ = refpos[sel].match_to_catalog_sky(pos)
                _, sep_cln, _ = refpos[sel].match_to_catalog_sky(pos[clean])
                rows.append((flt, var, chipf.name.rsplit('_', 1)[0], name, int(sel.sum()),
                             int((sep_all < 0.5 * u.arcsec).sum()),
                             int((sep_cln < 0.5 * u.arcsec).sum()),
                             len(cat), int(clean.sum())))
gaia = Table(rows=rows, names=['filter', 'variant', 'exposure', 'region', 'n_gaia',
                               'n_det', 'n_det_clean', 'n_cat_chip2', 'n_clean_chip2'])
gaia.write(QA / 'gaia_on_galaxy.ecsv', overwrite=True)
# Summary: fractions per filter/variant/region
print('\nGaia stars on chip 2 recovered within 0.5" (median over exposures)')
for flt in FILTERS:
    for var in VARIANTS:
        for reg in ('body', 'off'):
            s = gaia[(gaia['filter'] == flt) & (gaia['variant'] == var) & (gaia['region'] == reg)]
            if len(s):
                print(f'  {flt:10s} {var:4s} {reg:5s} n_gaia={int(np.median(s["n_gaia"])):4d} '
                      f'any={np.median(s["n_det"] / s["n_gaia"]):.2f} '
                      f'clean={np.median(s["n_det_clean"] / s["n_gaia"]):.2f} '
                      f'n_cat={int(np.median(s["n_cat_chip2"]))}')

# ---------------------------------------------------------------------------
# 3. WCS differences between variants (all chips)
# ---------------------------------------------------------------------------
rows = []
yy, xx = np.mgrid[0:4608:256, 0:2048:256]
for flt in FILTERS:
    d0 = OBJ / f'{flt}.def'
    for var in ('leg', 'ext'):
        dv = OBJ / f'{flt}.{var}'
        for h0 in sorted(d0.glob('*_[1-4].head')):
            hv = dv / h0.name
            if not hv.exists():
                continue
            chipf = d0 / h0.name.replace('.head', '.fits')
            p0 = wcs_from_head(str(chipf), str(h0)).pixel_to_world(xx, yy)
            pv = wcs_from_head(str(chipf), str(hv)).pixel_to_world(xx, yy)
            sep = p0.separation(pv).to_value(u.mas)
            rows.append((flt, var, h0.name.rsplit('_', 1)[0], int(h0.stem[-1]),
                         np.sqrt(np.mean(sep ** 2)), sep.max()))
wcsd = Table(rows=rows, names=['filter', 'variant_vs_def', 'exposure', 'chip',
                               'rms_mas', 'max_mas'])
wcsd['rms_mas'].format = wcsd['max_mas'].format = '.1f'
wcsd.write(QA / 'wcs_differences.ecsv', overwrite=True)
print('\nWCS differences vs def (median over exposures; mas)')
for flt in FILTERS:
    for var in ('leg', 'ext'):
        for chip in range(1, 5):
            s = wcsd[(wcsd['filter'] == flt) & (wcsd['variant_vs_def'] == var) & (wcsd['chip'] == chip)]
            if len(s):
                print(f'  {flt:10s} {var} chip{chip}: rms {np.median(s["rms_mas"]):6.1f} '
                      f'max {np.max(s["max_mas"]):6.1f}')

# ---------------------------------------------------------------------------
# 4. Sky and profiles from the mosaics
# ---------------------------------------------------------------------------
MOS = WORK_MOS
MVARS = [('def', 'SWarp BACK_SIZE 512 (LBCgo default)'),
         ('def1024', 'SWarp BACK_SIZE 1024'),
         ('leg', 'legacy SExtractor + BACK_SIZE 512'),
         ('ext', 'focal-plane sky model, no SWarp bkg'),
         ('ext_big', 'focal-plane model, 10x4 arcmin mask'),
         ('ext_o1', 'focal-plane model, order 1'),
         ('ext_mesh', 'focal-plane model + masked mesh'),
         ('ext_bigmesh', '10x4 arcmin mask + masked mesh')]
colors = {'def': 'C0', 'def1024': 'C1', 'leg': 'C2', 'ext': 'C3',
          'ext_big': 'C4', 'ext_o1': 'C5', 'ext_mesh': 'C6',
          'ext_bigmesh': 'k'}
for flt in FILTERS:
    cam = CAMERA[flt]
    profs, skyrows, cutouts = {}, [], {}
    for mv, label in MVARS:
        f = MOS / f'NGC891.{cam}.{flt}.{mv}.mos.fits'
        if not f.exists():
            continue
        with fits.open(f) as hl:
            data = hl[0].data.astype(np.float32); hdr = hl[0].header
        wt = fits.getdata(str(f).replace('.fits', '.weight.fits'))
        w = WCS(hdr)
        # Work on a 4x block-median image (0.9"/pix) for speed
        b = 4
        db = xs.block_reduce(np.where(wt > 0, data, np.nan), b, func=np.nanmedian)
        ny, nx = db.shape
        yy, xx = np.mgrid[0:ny, 0:nx]
        ra, dec = w.all_pix2world(xx * b + (b - 1) / 2., yy * b + (b - 1) / 2., 0)
        maj, mnr = galaxy_coords(ra, dec)
        good = np.isfinite(db)
        # Minor-axis profile: |major| < 150" ; major-axis: |minor| < 8"
        edges = np.arange(0, 606, 6.)
        def prof(sel_ax, ax_vals):
            out = []
            for lo, hi in zip(edges[:-1], edges[1:]):
                s = good & sel_ax & (np.abs(ax_vals) >= lo) & (np.abs(ax_vals) < hi)
                out.append(sigma_clipped_stats(db[s], sigma=2.5)[1] if s.sum() > 20 else np.nan)
            return np.array(out)
        profs[mv] = (prof(np.abs(maj) < 150, mnr), prof(np.abs(mnr) < 8, maj))
        # Sky statistics in elliptical annuli (in units of the OUTER ellipse)
        r_ell = np.sqrt((maj / (OUTER['a'] * 60)) ** 2 + (mnr / (OUTER['b'] * 60)) ** 2)
        for lo, hi in ((1.0, 1.25), (1.25, 1.5), (1.5, 2.0), (2.0, 3.0)):
            s = good & (r_ell >= lo) & (r_ell < hi)
            m_, med, rms = sigma_clipped_stats(db[s], sigma=2.5)
            skyrows.append((mv, f'ann_{lo}-{hi}', med, rms / np.sqrt(s.sum()), rms, int(s.sum())))
        s = good & (r_ell > 3)
        m_, med, rms = sigma_clipped_stats(db[s], sigma=2.5)
        skyrows.append((mv, 'far', med, rms / np.sqrt(s.sum()), rms, int(s.sum())))
        # Cutout around the galaxy (20' box)
        cx, cy = w.all_world2pix(CEN.ra.deg, CEN.dec.deg, 0)
        half = int(10 * 60 / 0.225 / b)
        cx, cy = int(cx / b), int(cy / b)
        cutouts[mv] = (db[max(cy - half, 0):cy + half, max(cx - half, 0):cx + half], rms)
    if not profs:
        continue
    sky = Table(rows=skyrows, names=['mosaic', 'region', 'median', 'err_mean', 'rms_binned', 'npix'])
    for c in ('median', 'err_mean', 'rms_binned'):
        sky[c].format = '.4g'
    sky.write(QA / f'sky_{flt}.ecsv', overwrite=True)
    print(f'\nSky in elliptical annuli, {flt} (ADU/s; 4x4-binned pixels)')
    sky.pprint(max_lines=-1)

    # Profiles table (median surface brightness per 6" bin; ADU/s/pix) and a
    # local zero: each mosaic's median in the 2-3x sky-mask annulus
    rc = 0.5 * (edges[:-1] + edges[1:])
    ptab = Table({'r_arcsec': rc})
    for mv in profs:
        ptab[f'{mv}_minor'] = profs[mv][0]
        ptab[f'{mv}_major'] = profs[mv][1]
        ptab.meta[f'{mv}_zero_ann2-3'] = float(sky[(sky['mosaic'] == mv) &
                                              (sky['region'] == 'ann_2.0-3.0')]['median'][0])
        ptab.meta[f'{mv}_rms_far'] = float(sky[(sky['mosaic'] == mv) &
                                           (sky['region'] == 'far')]['rms_binned'][0])
    ptab.write(QA / f'profiles_{flt}.ecsv', overwrite=True)

    # Profiles figure
    fig, axs = plt.subplots(2, 2, figsize=(11, 8), sharex='col')
    for mv, label in MVARS:
        if mv not in profs:
            continue
        for j in range(2):
            axs[0, j].semilogy(rc, profs[mv][j], color=colors[mv], label=label)
            axs[1, j].plot(rc, profs[mv][j], color=colors[mv])
    rmsref = sky[sky['region'] == 'far']['rms_binned'][0]
    for j, t in enumerate(['minor axis (|major| < 150")', 'major axis (|minor| < 8")']):
        axs[0, j].set_title(t)
        axs[1, j].axhline(0, color='k', lw=0.5)
        axs[1, j].set_ylim(-3 * rmsref, 8 * rmsref)
        axs[1, j].set_xlabel('distance from centre [arcsec]')
    axs[0, 0].set_ylabel('surface brightness [ADU s$^{-1}$ pix$^{-1}$]')
    axs[1, 0].set_ylabel('zoom near sky')
    for j, a_ in enumerate((OUTER['b'] * 60, OUTER['a'] * 60)):
        for ax in axs[:, j]:
            ax.axvline(a_, color='gray', ls=':')
    axs[0, 1].set_ylim(bottom=1e-2)
    axs[0, 0].set_xlim(0, 420)
    handles = [plt.Line2D([], [], color=colors[mv]) for mv, _ in MVARS if mv in profs]
    labels = [lab for mv, lab in MVARS if mv in profs]
    axs[0, 1].legend(handles, labels, fontsize=9, frameon=False)
    fig.suptitle(f'NGC 891 {flt}')
    fig.tight_layout()
    fig.savefig(QA / f'profiles_{flt}.pdf', dpi=300)
    fig.savefig(QA / f'profiles_{flt}.png', dpi=110, transparent=False, facecolor='w')
    plt.close(fig)

    # Cutouts figure (stretch around sky)
    fig, axs = plt.subplots(1, len(cutouts), figsize=(4.2 * len(cutouts), 4.6))
    for ax, (mv, (img, rms)) in zip(np.atleast_1d(axs), cutouts.items()):
        ax.imshow(img, origin='lower', cmap='RdGy_r', vmin=-4 * rms, vmax=4 * rms)
        ax.set_title(mv); ax.set_xticks([]); ax.set_yticks([])
    fig.suptitle(f'NGC 891 {flt}: 20\' cutouts, stretch $\\pm 4\\sigma_{{sky}}$ (red = positive)')
    fig.tight_layout()
    fig.savefig(QA / f'mosaics_{flt}.png', dpi=80, transparent=False, facecolor='w')
    plt.close(fig)
