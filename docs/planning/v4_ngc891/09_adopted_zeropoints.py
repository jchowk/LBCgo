"""Adopted zero points for the NGC 891 coadds (from qa/photcal/zeropoints.ecsv).

B, V, I : in-field Pan-STARRS1 -> JKC calibration with the SA98 colour term
          (consistent with the GSPC stars of the same coadd to <= 0.007 mag).
          Error = statistical (+) 0.015 mag systematic (chip-to-chip /
          position-dependent structure seen in the residual maps, 1-2 %).
U       : no unsaturated in-field reference (GSPC U stars saturate in 200 s;
          PS1 has no u).  Transferred from SA98 with the offset measured in B
          (same camera and shutter, same airmass pair) plus extra extinction:
            ZP_rate(U, NGC891) = ZP_rate(U, SA98) + [ZP_rate(B, NGC891)
                                 - ZP_rate(B, SA98)] + (k_U - k_B) dX
          with k_U - k_B = 0.25 +- 0.10 mag/airmass (assumed, typical of a
          high site); SA98 U = mean of GSPC and Landolt, which differ by 0.07.
          PROVISIONAL, error ~0.1 mag.
"""
from pathlib import Path
import numpy as np
from astropy.table import Table

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import BASE_DIR, PHOTCAL_DIR as QA
zp = Table.read(QA / 'zeropoints.ecsv')
SYS = 0.015


def row(field, filt, method, variant='def'):
    s = zp[(zp['field'] == field) & (zp['filter'] == filt) & (zp['method'] == method) &
           (zp['variant'] == variant)]
    return s[0] if len(s) else None


out = []
for variant in ('def', 'ext_bigmesh'):
    for filt, band, col in (('B-BESSEL', 'B', 'B-V'), ('V-BESSEL', 'V', 'B-V'), ('I-BESSEL', 'I', 'V-I')):
        r = row('NGC891', filt, 'ps1_fixc', variant)
        g = row('NGC891', filt, 'gspc_fixc', variant)
        out.append((f'NGC891.{"lbcb" if band == "B" else "lbcr"}.{filt}.{variant}.mos.fits', band, col,
                    r['zp'], np.hypot(r['e_zp'], SYS), r['c'], r['e_c'], {'B-V': 0.8, 'V-I': 1.0}[col],
                    r['zp_rate'], r['n'], r['rms'],
                    (g['zp'] - r['zp']) if g is not None and np.isfinite(g['zp']) else np.nan,
                    'PS1->JKC in-field', False))

# --- U by transfer from SA98 -------------------------------------------------
sa_b = row('SA98', 'B-BESSEL', 'gspc_free')
sa_ug = row('SA98', 'SDT_Uspec', 'gspc_free')
sa_ul = row('SA98', 'SDT_Uspec', 'landolt_free')
d_b = row('NGC891', 'B-BESSEL', 'ps1_fixc')['zp_rate'] - sa_b['zp_rate']
X_sa = sa_ug['airmass']
cU = 0.5 * (sa_ug['c'] + sa_ul['c'])
sa_u_rate = 0.5 * (sa_ug['zp_rate'] + sa_ul['zp_rate'])
for variant in ('def', 'ext_bigmesh'):
    r = row('NGC891', 'SDT_Uspec', 'gspc_free', variant)       # for airmass and rate factor
    dX = X_sa - r['airmass']
    zp_rate = sa_u_rate + d_b + 0.25 * dX
    err = np.sqrt((0.5 * abs(sa_ug['zp_rate'] - sa_ul['zp_rate'])) ** 2 + (0.10 * dX) ** 2 +
                  0.04 ** 2 + SYS ** 2)    # GSPC/Landolt half-difference, k, B transfer/grey-vs-shutter
    out.append((f'NGC891.lbcb.SDT_Uspec.{variant}.mos.fits', 'U', 'U-B', zp_rate - r['rate_factor'], err,
                cU, 0.5 * abs(sa_ug['c'] - sa_ul['c']), 0.5, zp_rate, 0, np.nan, np.nan,
                'SA98 transfer (provisional)', True))
    print(f'U {variant}: SA98 U rate {sa_u_rate:.3f} (GSPC {sa_ug["zp_rate"]:.3f}, Landolt {sa_ul["zp_rate"]:.3f}); '
          f'B offset NGC891-SA98 {d_b:+.3f}; dX {dX:.3f}; ZP_rate {zp_rate:.3f} +- {err:.3f}')

res = Table(rows=out, names=['coadd', 'band', 'colour', 'zp', 'e_zp', 'c', 'e_c', 'colour0',
                             'zp_rate', 'n_stars', 'rms', 'gspc_minus_ps1', 'method', 'provisional'])
for c in ('zp', 'e_zp', 'c', 'e_c', 'zp_rate', 'rms', 'gspc_minus_ps1'):
    res[c].format = '.3f'
res.meta['definition'] = ('m_std = -2.5 log10(F) + zp + c * (colour - colour0); F in the coadd units '
                          '(ADU/s) within a 12" diameter aperture (= aperture-corrected total); '
                          'standard system: Johnson-Kron-Cousins (Landolt) via Gaia DR3 GSPC')
res.meta['airmass_note'] = 'zp applies at the coadd airmass (header AIRMASS); extinction is included'
res.write(QA / 'adopted_zeropoints.ecsv', overwrite=True)
res.pprint(max_width=-1)

# Implied SA98 -> NGC 891 offsets (diagnostic of the transfer)
print('\nSA98 -> NGC891 rate-ZP offsets (in-field minus SA98), dX = %.3f' % (X_sa - row('NGC891', 'B-BESSEL', 'ps1_fixc')['airmass']))
for filt in ('B-BESSEL', 'V-BESSEL', 'I-BESSEL'):
    d = row('NGC891', filt, 'ps1_fixc')['zp_rate'] - row('SA98', filt, 'gspc_free')['zp_rate']
    dX = X_sa - row('NGC891', filt, 'ps1_fixc')['airmass']
    print(f'  {filt}: {d:+.3f} mag  -> implied k = {d / dX:.2f} mag/airmass')
