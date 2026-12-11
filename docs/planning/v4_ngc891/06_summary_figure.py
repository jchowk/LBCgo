"""Summary figure: NGC 891 minor-axis profiles in U, B, V, I for the SWarp
mesh backgrounds (512, 1024) and the focal-plane sky model (+ masked mesh),
each relative to its own median in the 2-3x sky-mask annulus; plus the
I/B ratio of the profiles as a test of whether light at large radii is
galaxy light (smooth colour) or sky systematics."""
from pathlib import Path
import numpy as np
from astropy.table import Table
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import BASE_DIR, QA_DIR as QA
plt.rcParams.update({'font.family': 'sans-serif',
                     'font.sans-serif': ['Geneva', 'Helvetica', 'Lucida Grande'],
                     'mathtext.fontset': 'cm', 'xtick.direction': 'in',
                     'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
                     'xtick.minor.visible': True, 'ytick.minor.visible': True,
                     'xtick.labelsize': 'large', 'ytick.labelsize': 'large',
                     'xtick.major.size': 6, 'ytick.major.size': 6,
                     'xtick.minor.size': 3, 'ytick.minor.size': 3,
                     'errorbar.capsize': 0, 'pdf.fonttype': 42})
FILTERS = ['SDT_Uspec', 'B-BESSEL', 'V-BESSEL', 'I-BESSEL']
SHOW = [('def', 'SWarp mesh 512 (default)', 'C0'),
        ('def1024', 'SWarp mesh 1024', 'C1'),
        ('ext', 'focal-plane model', 'C3'),
        ('ext_mesh', 'focal-plane model + masked mesh', 'C6'),
        ('ext_bigmesh', '10x4 arcmin mask + masked mesh', 'k')]

fig, axs = plt.subplots(2, 3, figsize=(14, 8.5))
P = {}
for ax, flt in zip(axs.flat[[0, 1, 3, 4]], FILTERS):
    t = Table.read(QA / f'profiles_{flt}.ecsv')
    P[flt] = t
    rms = t.meta['def_rms_far']
    for mv, lab, c in SHOW:
        y = t[f'{mv}_minor'] - t.meta[f'{mv}_zero_ann2-3']
        ax.plot(t['r_arcsec'], y / rms, color=c, label=lab)
    ax.axhline(0, color='k', lw=0.5)
    ax.axvline(150, color='gray', ls=':')
    ax.set_xlim(0, 420); ax.set_ylim(-1, 4)
    ax.set_title(f'{flt}: minor axis, |major| < 150"')
    ax.set_xlabel('distance from mid-plane [arcsec]')
    ax.set_ylabel(r'(SB $-$ annulus level) / $\sigma_{\rm sky}$ (0.9" pix)')
axs[0, 0].legend(fontsize=10, frameon=False)

# I/B and V/B colour-ratio profiles for the focal-plane variants
ax = axs[0, 2]
for mv, lab, c in SHOW:
    for num, ls in (('I-BESSEL', '-'), ('V-BESSEL', '--')):
        n = P[num][f'{mv}_minor'] - P[num].meta[f'{mv}_zero_ann2-3']
        d = P['B-BESSEL'][f'{mv}_minor'] - P['B-BESSEL'].meta[f'{mv}_zero_ann2-3']
        ok = d > 3 * P['B-BESSEL'].meta[f'{mv}_rms_far'] / np.sqrt(200)
        ax.semilogy(P[num]['r_arcsec'][ok], (n / d)[ok], color=c, ls=ls)
ax.set_xlim(0, 420); ax.set_ylim(0.3, 30)
ax.set_xlabel('distance from mid-plane [arcsec]')
ax.set_ylabel('count-rate ratio to B (solid I/B, dashed V/B)')
ax.set_title('colour test of the outer light')
axs[1, 2].axis('off')
fig.tight_layout()
fig.savefig(QA / 'summary_minor_axis.pdf', dpi=300)
fig.savefig(QA / 'summary_minor_axis.png', dpi=110, facecolor='w')

# Print ratios at a few radii
for mv, *_ in SHOW:
    out = []
    for r0 in (30, 90, 150, 210, 270):
        i = np.argmin(np.abs(P['B-BESSEL']['r_arcsec'] - r0))
        vals = {f: P[f][f'{mv}_minor'][i] - P[f].meta[f'{mv}_zero_ann2-3'] for f in FILTERS}
        out.append(f'r={r0}": I/B={vals["I-BESSEL"] / vals["B-BESSEL"]:.2f} '
                   f'V/B={vals["V-BESSEL"] / vals["B-BESSEL"]:.2f} U/B={vals["SDT_Uspec"] / vals["B-BESSEL"]:.2f}')
    print(mv, ' | '.join(out))
