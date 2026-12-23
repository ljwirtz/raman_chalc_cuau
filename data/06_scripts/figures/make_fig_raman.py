"""Fig.: HSE06 polycrystalline Raman spectra of CH and CA CuInSe2 and CuInS2 (per atom, same scale),
orientation average over the phonon wave vector WITH the long-range field (powder_nac/*_nac.dat, made by
powder_nac/make_powder_data.py; FWHM 4 cm-1, 300 K, per atom). The TO-only version (previous figure) used
qe_style_raman_files/*.spec.dat; powder_nac/*_to.dat reproduces it. Experimental A1 positions from Alvarez-Garcia et al., PRB 71, 054303 (2005)."""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
D = 'powder_nac/'
plt.rcParams.update({'font.size': 9, 'font.family': 'serif', 'mathtext.fontset': 'cm'})
A1 = {'CuInSe2_CH': 173.4, 'CuInSe2_Au': 185.4, 'CuInS2_CH': 291.7, 'CuInS2_Au': 309.9}   # HSE06 A1 (Tables II, III)
fig, axs = plt.subplots(2, 1, figsize=(3.4, 4.4))
for ax, comp, lab, xr, exp in ((axs[0], 'CuInSe2', r'CuInSe$_2$', (40, 250), (173, 183)), (axs[1], 'CuInS2', r'CuInS$_2$', (50, 360), (290, 305))):
    ch = np.loadtxt(D+comp+'_CH_nac.dat'); ca = np.loadtxt(D+comp+'_Au_nac.dat')
    s = max(ch[:, 1].max(), ca[:, 1].max())
    ax.plot(ch[:, 0], ch[:, 1]/s, color='#c0392b', lw=1.2, label='CH')
    ax.plot(ca[:, 0], ca[:, 1]/s, color='#1f5fbf', lw=1.2, label='CA')
    for x, c in zip(exp, ('#c0392b', '#1f5fbf')): ax.axvline(x, color=c, ls=':', lw=0.9)
    # the zone-folded, anion-only A1 modes (same marker as in the dispersion figure, fig_disp_overlay)
    for spec, f1, c in ((ch, A1[comp+'_CH'], '#c0392b'), (ca, A1[comp+'_Au'], '#1f5fbf')):
        y1 = np.interp(f1, spec[:, 0], spec[:, 1])/s
        ax.plot(f1, y1, 'o', ms=7, mfc='white', mec='k', mew=1.1, zorder=6, clip_on=False)
        ax.plot(f1, y1, 'o', ms=2.8, mfc=c, mec='none', zorder=7, clip_on=False)
    fch, fca = A1[comp+'_CH'], A1[comp+'_Au']   # HSE06 A1 frequencies (the spectra peak there to within the 0.25 cm-1 grid)
    ax.text(0.03, 0.9, lab, transform=ax.transAxes)
    ax.text(0.03, 0.72 if comp == 'CuInSe2' else 0.62, f'HSE06: {fch:.0f} / {fca:.0f}' + r' cm$^{-1}$' + f'\nexp.: {exp[0]} / {exp[1]}' + r' cm$^{-1}$', transform=ax.transAxes, fontsize=7.5, va='top')
    ax.set_xlim(*xr); ax.set_ylim(0, 1.08); ax.set_ylabel('Intensity (arb. units)')
    ax.plot([], [], 'o', ms=6, mfc='white', mec='k', mew=1.0, label='$A_1$')
    if comp == 'CuInSe2': ax.legend(frameon=False, loc='upper right', handlelength=1.5)
    else: ax.legend(frameon=False, loc='upper left', bbox_to_anchor=(0.30, 1.02), handlelength=1.5)   # A1 peaks sit at the right edge
axs[1].set_xlabel(r'Raman shift (cm$^{-1}$)')
fig.tight_layout(); fig.savefig('fig_raman.pdf'); fig.savefig('fig_raman.png', dpi=200)
