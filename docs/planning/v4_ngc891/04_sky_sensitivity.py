"""Stage 4: sensitivity of the NGC 891 coadd to the sky-model choices.

Re-uses the astrometry (.head) of the 'ext' variant, so only the sky model
and the coadd change.  Configurations (name: description):
  ext_big  : galaxy mask 10' x 4' (semi-axes) instead of 8.5' x 2.5'
  ext_o1   : focal-plane polynomial of order 1 instead of 2
  ext_mesh : order 2 + masked 256-px mesh on the residuals (0 in galaxy cells)
  ext_bigmesh : 10' x 4' mask + order 2 + masked mesh (recommended)
Select with the environment variable CONFIGS=name1,name2 (default: all).

Usage: python 04_sky_sensitivity.py <LBCgo checkout> [filter ...]
"""
import sys
from pathlib import Path
from collections import defaultdict

import numpy as np
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import WORK_DIR as BASE_DIR, WORK_OBJ, WORK_MOS, add_lbcgo
_args = add_lbcgo(sys.argv)
from LBCgo import lbcregister as reg
import lbc_extsky as xs

OBJ_DIR = WORK_OBJ
MOS_DIR = WORK_MOS
FILTERS = _args or ['SDT_Uspec', 'B-BESSEL', 'V-BESSEL', 'I-BESSEL']
CAMERA = {'I-BESSEL': 'lbcr', 'V-BESSEL': 'lbcr', 'SDT_Uspec': 'lbcb', 'B-BESSEL': 'lbcb'}
CEN = SkyCoord('02h22m33.41s', '+42d20m56.9s')
CONFIGS = {
    'ext_big': dict(galaxy=dict(center=CEN, a=10.0, b=4.0, pa=22.9), order=2, mesh=False),
    'ext_o1': dict(galaxy=dict(center=CEN, a=8.5, b=2.5, pa=22.9), order=1, mesh=False),
    'ext_mesh': dict(galaxy=dict(center=CEN, a=8.5, b=2.5, pa=22.9), order=2, mesh=True),
    # Recommended combination (final science coadd)
    'ext_bigmesh': dict(galaxy=dict(center=CEN, a=10.0, b=4.0, pa=22.9), order=2, mesh=True),
}
import os
if os.environ.get('CONFIGS'):
    CONFIGS = {k: CONFIGS[k] for k in os.environ['CONFIGS'].split(',')}

for flt in FILTERS:
    src, ext = OBJ_DIR / flt, OBJ_DIR / f'{flt}.ext'
    if not (ext / 'astrometry_qa.ecsv').exists():
        print('no ext astrometry for', flt); continue
    groups = defaultdict(list)
    for p in sorted(src.glob('*_[1-4].fits')):
        groups[p.name.rsplit('_', 1)[0]].append(p)
    for name, cfg in CONFIGS.items():
        print('=' * 10, flt, name)
        wd = OBJ_DIR / f'{flt}.{name}'
        wd.mkdir(exist_ok=True)
        for base, files in groups.items():
            fit = xs.fit_exposure_sky(files, galaxy=cfg['galaxy'], order=cfg['order'],
                                      verbose=False)
            for ic, f in enumerate(files):
                data, hdr = xs.read_chip(f)
                sky = xs.evaluate_sky(fit, ic, WCS(hdr), data.shape)
                if cfg['mesh']:
                    sky = sky + xs.mesh_correction(fit, ic, data.shape)
                xs.write_chip(f, wd / f.name, data - sky)
                # Weight/mask sidecars and the ext astrometry, by matching names
                for suf in ('.weight.fits', '.mask.fits', '.head'):
                    s = (src if suf != '.head' else ext) / f.name.replace('.fits', suf)
                    d = wd / s.name
                    if s.exists() and not d.exists():
                        d.symlink_to(s)
        chips = sorted(wd.glob('*_[1-4].fits'))
        reg.go_swarp([str(c) for c in chips], subtract_back=False, verbose=False,
                     output_filename=str(MOS_DIR / f'NGC891.{CAMERA[flt]}.{flt}.{name}.mos.fits'),
                     qa_file=str(ext / 'astrometry_qa.ecsv'))
