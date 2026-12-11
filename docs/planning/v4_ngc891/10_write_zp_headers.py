"""Write the adopted photometric zero points (qa/photcal/adopted_zeropoints.ecsv)
into the primary headers of the NGC 891 coadds.  Only header cards are
added/updated; the image data are not touched.

Keywords:
  PHOTZP   zero point: m = -2.5 log10(F) + PHOTZP + PHOTCTRM*(colour - PHOTCOL0)
  PHOTZPER uncertainty of PHOTZP (mag)
  PHOTCTRM colour term;  PHOTCTER its uncertainty
  PHOTCOL  colour of the colour term (e.g. 'B-V');  PHOTCOL0 pivot colour
  PHOTSYS  photometric system;  PHOTBAND standard band
  PHOTAPER aperture diameter (arcsec) the flux F refers to
  PHOTREF  reference catalogue / method;  PHOTPROV  T if provisional
  PHOTNSTR number of calibration stars;  PHOTRMS  star-to-star rms (mag)
"""
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.table import Table

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import FINAL_DIR as MOS, PHOTCAL_DIR
adopted = Table.read(PHOTCAL_DIR / 'adopted_zeropoints.ecsv')

REF = {'PS1->JKC in-field': 'PS1 DR2->JKC (fit to Gaia DR3 GSPC)',
       'SA98 transfer (provisional)': 'SA98 GSPC+Landolt09, B-band transfer'}

for r in adopted:
    path = MOS / r['coadd']
    with fits.open(path, mode='update') as hl:
        h = hl[0].header
        cards = [
            ('PHOTZP', round(float(r['zp']), 4), 'mag; m=-2.5log(F)+ZP+CTRM*(col-COL0)'),
            ('PHOTZPER', round(float(r['e_zp']), 4), 'mag; uncertainty of PHOTZP (incl. systematic)'),
            ('PHOTCTRM', round(float(r['c']), 4), 'colour term'),
            ('PHOTCTER', round(float(r['e_c']), 4), 'uncertainty of colour term'),
            ('PHOTCOL', str(r['colour']), 'colour of the colour term'),
            ('PHOTCOL0', float(r['colour0']), 'pivot colour'),
            ('PHOTBAND', str(r['band']), 'standard band'),
            ('PHOTSYS', 'JKC (Landolt)', 'Johnson-Kron-Cousins, Landolt system'),
            ('PHOTAPER', 12.0, 'arcsec; aperture diameter F refers to (total)'),
            ('PHOTREF', REF[str(r['method'])], 'zero-point reference'),
            ('PHOTPROV', bool(r['provisional']), 'T = provisional zero point'),
            ('PHOTNSTR', int(r['n_stars']), 'number of calibration stars'),
            ('PHOTRMS', round(float(r['rms']), 4) if np.isfinite(r['rms']) else -1.0,
             'mag; star-to-star rms (-1 = n/a)'),
        ]
        for k, v, c in cards:
            h[k] = (v, c)
        h['HISTORY'] = 'Photometric ZP added 2026-12-11 (ngc891/scripts/08-10_*.py); airmass-specific.'
        hl.flush()
    print(f"{r['coadd']}: PHOTZP={r['zp']:.3f} +- {r['e_zp']:.3f}"
          + ('  (provisional)' if r['provisional'] else ''))
