"""Powder Raman spectra for Fig. fig_raman: backscattering orientation average over q WITH the long-range field
(non-analytic term; polar modes TO, LO or mixed), HSE06 data of the interactive viewer, per atom.
Also the TO-only average, to check against qe_style_raman_files/*.spec.dat. Writes <comp>_<CH|Au>_{nac,to}.dat."""
import sys, numpy as np
src = open(__file__.replace('make_powder_data.py', 'powder_lib.py')).read().split('res = {}')[0]
g = {}; sys.argv = ['x', sys.argv[1]]; exec(src, g)
xs = np.arange(0, 420.01, 0.25)
for mat, comp in (('SE', 'CuInSe2'), ('S', 'CuInS2')):
    for kind, tag in (('CH', 'CH'), ('CA', 'Au')):
        nat = g['DATA'][mat][0][kind]['N'] // 3
        for mode, nq in (('nac', 1200), ('to', 20)):
            y = g['spec'](g['lines'](mat, kind, mode == 'nac', nq=nq), xs) / nat
            np.savetxt(f'{comp}_{tag}_{mode}.dat', np.column_stack([xs, y]), fmt='%.4f %.8e')
        print(comp, kind, 'done', flush=True)
