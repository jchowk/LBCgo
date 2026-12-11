"""Stage 2: astrometric registration + coaddition of NGC 891 under several
treatments of the galaxy, all from the same flattened chips (stage 1).

Variants (one working directory each, <obj>/<filter>.<variant>/, holding
symlinks to the stage-1 chips and their weight/mask sidecars, so catalogs and
.head files never collide):

  def : LBCgo defaults (SExtractor BACK_SIZE 32, DEBLEND_MINCONT 1e-4;
        joint SCAMP; SWarp BACK_SIZE 512).  Also coadded with SWarp
        BACK_SIZE 1024 from the same .head files ("def1024").
  leg : "legacy" SExtractor settings (BACK_SIZE 256, DEBLEND_MINCONT 0.005),
        i.e. what the galaxy does to the astrometry if detection is not tuned.
  ext : prototype Stage C: per-exposure focal-plane sky model with the galaxy
        ellipse masked (lbc_extsky.py); SExtractor on a median-filter-flattened
        detection image (BACK_TYPE MANUAL); SWarp with SUBTRACT_BACK N.

Usage:  python 02_register_variants.py <LBCgo checkout> [filter ...]
"""
import sys, os, json, shutil
from pathlib import Path
from collections import defaultdict

import numpy as np
from astropy.io import fits
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS
import astropy.units as u

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import WORK_DIR as BASE_DIR, WORK_OBJ, WORK_MOS, add_lbcgo
_args = add_lbcgo(sys.argv)
from LBCgo import lbcregister as reg
import lbc_extsky as xs

OBJ_DIR = WORK_OBJ
MOS_DIR = WORK_MOS
FILTERS = _args or ['I-BESSEL', 'V-BESSEL', 'SDT_Uspec', 'B-BESSEL']
VARIANTS = os.environ.get('VARIANTS', 'def,leg,ext').split(',')

# NGC 891 ellipse to mask for the sky fit (D25 = 13.5' x 2.5', PA 22.9 deg;
# the semi-axes are enlarged to cover the thick disk / extraplanar light)
GALAXY = dict(center=SkyCoord('02h22m33.41s', '+42d20m56.9s'),
              a=8.5, b=2.5, pa=22.9)

CAMERA = {'I-BESSEL': 'lbcr', 'V-BESSEL': 'lbcr',
          'SDT_Uspec': 'lbcb', 'B-BESSEL': 'lbcb'}


def link_chips(src, dst, with_images=True):
    """Symlink chip images (optional) and weight/mask sidecars into dst."""
    dst.mkdir(exist_ok=True)
    chips = sorted(p for p in src.glob('*_[1-4].fits'))
    for p in chips:
        names = [p.name.replace('.fits', s) for s in ('.weight.fits', '.mask.fits')]
        if with_images:
            names.append(p.name)
        for n in names:
            if (src / n).exists() and not (dst / n).exists():
                (dst / n).symlink_to(src / n)
    return [dst / p.name for p in chips]


def mosaic(chips, name, **kw):
    MOS_DIR.mkdir(exist_ok=True)
    reg.go_swarp([str(c) for c in chips], output_filename=str(MOS_DIR / name),
                 verbose=False, **kw)


for flt in FILTERS:
    src = OBJ_DIR / flt
    if not src.exists():
        print('No directory for', flt); continue
    cam = CAMERA[flt]
    print('=' * 20, flt)

    # ---------------- def / leg: same chips, different SExtractor settings
    sex_settings = {'def': {}, 'leg': dict(back_size=256, deblend_mincont=0.005)}
    for var in ('def', 'leg'):
        if var not in VARIANTS:
            continue
        wd = OBJ_DIR / f'{flt}.{var}'
        chips = link_chips(src, wd)
        reg.go_register(str(wd), sextractor_args=sex_settings[var],
                        scamp_args=dict(refcat_cache_dir=str(OBJ_DIR)),
                        do_swarp=False, verbose=False)
        mosaic(chips, f'NGC891.{cam}.{flt}.{var}.mos.fits',
               qa_file=str(wd / 'astrometry_qa.ecsv'))
        if var == 'def':
            mosaic(chips, f'NGC891.{cam}.{flt}.def1024.mos.fits', back_size=1024,
                   qa_file=str(wd / 'astrometry_qa.ecsv'))

    # ---------------- ext: focal-plane sky model + flattened detection image
    if 'ext' in VARIANTS:
        wd = OBJ_DIR / f'{flt}.ext'
        link_chips(src, wd, with_images=False)
        (wd / 'det').mkdir(exist_ok=True)
        groups = defaultdict(list)
        for p in sorted(src.glob('*_[1-4].fits')):
            groups[p.name.rsplit('_', 1)[0]].append(p)
        report = {}
        for base, files in groups.items():
            print(' sky model for', base)
            fit = xs.fit_exposure_sky(files, galaxy=GALAXY, order=2)
            report[base] = dict(resid_rms=float(fit['resid_rms_binned']),
                                chips=[{k: (float(v) if k != 'file' else Path(v).name)
                                        for k, v in c.items()} for c in fit['chips']])
            for ic, f in enumerate(files):
                data, hdr = xs.read_chip(f)
                sky = xs.evaluate_sky(fit, ic, WCS(hdr), data.shape)
                sub = data - sky
                xs.write_chip(f, wd / f.name, sub, extra_cards=[
                    ('SKYMODEL', 'poly2-focalplane+offset', 'lbc_extsky sky model'),
                    ('SKYOFFS', float(fit['coef'][ic]), 'chip offset of sky model')])
                wf = Path(str(f).replace('.fits', '.weight.fits'))
                good = (xs.read_chip(wf)[0] > 0) if wf.exists() else np.isfinite(sub)
                det = xs.detection_image(sub, good, box=31)
                xs.write_chip(f, wd / 'det' / f.name, det)
        (wd / 'skyfit.json').write_text(json.dumps(report, indent=1))
        chips = sorted(wd.glob('*_[1-4].fits'))
        sex_version = reg.astromatic_version('sex')
        for c in chips:
            reg.go_sextractor(str(c), subtracted_image=str(wd / 'det' / c.name),
                              verbose=False)
        reg.go_scamp_joint([str(c) for c in chips], refcat_cache_dir=str(OBJ_DIR),
                           sextractor_version=sex_version, verbose=False)
        mosaic(chips, f'NGC891.{cam}.{flt}.ext.mos.fits', subtract_back=False,
               qa_file=str(wd / 'astrometry_qa.ecsv'))
