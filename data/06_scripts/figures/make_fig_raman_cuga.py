"""Appendix figure: HSE06 powder Raman spectra of CH and CA CuGaSe2 and CuGaS2 (same style as fig_raman):
backscattering average over q with the long-range field, eps_inf = 1.3 x HSE06, FWHM 4 cm-1, 300 K, per atom,
CH and CA on a common scale per compound. Data: cuga/<comp>_<CH|Au>_nac.dat from dyn_powder.py (cgs/qe_files_Ga/*.dyn).
usage (from manuscript/figures/): python3 cuga/make_fig_raman_cuga.py"""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
D = 'cuga/'
plt.rcParams.update({'font.size': 9, 'font.family': 'serif', 'mathtext.fontset': 'cm'})
EXP = {'CuGaS2': 312}            # measured CH A1 (Romero et al. 2011); CuGaSe2: see the text
fig, axs = plt.subplots(2, 1, figsize=(3.4, 4.4))
for ax, comp, lab, xr in ((axs[0], 'CuGaSe2', r'CuGaSe$_2$', (40, 280)), (axs[1], 'CuGaS2', r'CuGaS$_2$', (60, 400))):
    ch = np.loadtxt(D+comp+'_CH_nac.dat'); ca = np.loadtxt(D+comp+'_Au_nac.dat')
    s = max(ch[:, 1].max(), ca[:, 1].max())
    ax.plot(ch[:, 0], ch[:, 1]/s, color='#c0392b', lw=1.2, label='CH')
    ax.plot(ca[:, 0], ca[:, 1]/s, color='#1f5fbf', lw=1.2, label='CA')
    if comp in EXP: ax.axvline(EXP[comp], color='#c0392b', ls=':', lw=0.9)
    fch, fca = ch[np.argmax(ch[:, 1]), 0], ca[np.argmax(ca[:, 1]), 0]
    for spec, f1, c in ((ch, fch, '#c0392b'), (ca, fca, '#1f5fbf')):
        y1 = np.interp(f1, spec[:, 0], spec[:, 1])/s
        ax.plot(f1, y1, 'o', ms=7, mfc='white', mec='k', mew=1.1, zorder=6, clip_on=False)
        ax.plot(f1, y1, 'o', ms=2.8, mfc=c, mec='none', zorder=7, clip_on=False)
    ax.text(0.03, 0.9, lab, transform=ax.transAxes)
    ax.text(0.03, 0.83, f'HSE06: {fch:.0f} / {fca:.0f}' + r' cm$^{-1}$', transform=ax.transAxes, fontsize=7.5, va='top')
    ax.set_xlim(*xr); ax.set_ylim(0, 1.08); ax.set_ylabel('Intensity (arb. units)')
    ax.plot([], [], 'o', ms=6, mfc='white', mec='k', mew=1.0, label='$A_1$')
    ax.legend(frameon=False, loc='upper left', bbox_to_anchor=(0.0, 0.74), handlelength=1.5, fontsize=8)
    print(comp, 'A1 CH/CA', fch, fca, 'diff', round(fca - fch, 1), 'peak ratio CA/CH', round(ca[:, 1].max()/ch[:, 1].max(), 3))
axs[1].set_xlabel(r'Raman shift (cm$^{-1}$)')
fig.tight_layout(); fig.savefig('fig_raman_cuga.pdf'); fig.savefig('fig_raman_cuga.png', dpi=200)
