"""Test figure: A1 frequency vs mixing parameter x (masses, force constants, Raman tensors all interpolated linearly
CuInX2 -> CuGaX2, as in Sec. 4 of the viewer; TO, no long-range field). Data from explorer/alloy_explorer.html."""
import re, json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 9, 'font.family': 'serif', 'mathtext.fontset': 'cm'})
s = open('../../../explorer/alloy_explorer.html').read()
D = json.loads(re.search(r'const ALLOY = (\{.*?\});\n', s).group(1))
RY, AMU = 109737.31568, 911.44424310865
def a1(d, x):
    n = d['N']; ty = d['types']; mm = (1-x)*np.array(d['mZ']) + x*np.array(d['mC'])
    m = np.repeat([mm[t] for t in ty], 3)
    F = (1-x)*np.array(d['Z']['F']) + x*np.array(d['C']['F']); R = (1-x)*np.array(d['Z']['R']) + x*np.array(d['C']['R'])
    ev, V = np.linalg.eigh(F/np.sqrt(np.outer(m, m))/AMU*RY*RY/1e4)
    best = (0, 0)
    for q in range(3, n):
        u = V[:, q]/np.sqrt(m); A = (u[:, None]*R).sum(0)
        a = (A[0]+A[4]+A[8])/3; b = 0.5*((A[0]-A[4])**2+(A[4]-A[8])**2+(A[8]-A[0])**2+6*(A[1]**2+A[2]**2+A[5]**2))
        I = 45*a*a + 7*b
        if I > best[1]: best = (100*np.sqrt(max(ev[q], 0)), I)
    return best[0]
xs = np.linspace(0, 1, 51)
fig, axs = plt.subplots(1, 2, figsize=(6.8, 2.8))
for ax, X, lab in zip(axs, ('Se', 'S'), (r'CuIn$_{1-x}$Ga$_x$Se$_2$', r'CuIn$_{1-x}$Ga$_x$S$_2$')):
    for k, c in (('CH', '#c0392b'), ('CA', '#1f5fbf')):
        f = [a1(D[X][k], x) for x in xs]; ax.plot(xs, f, color=c, lw=1.5, label=k + ' (HSE06, interpolated)')
        print(X, k, round(f[0], 1), round(f[25], 1), round(f[-1], 1))
    if X == 'Se':
        ax.plot(xs, 173.8 - xs + 11.9*xs**2, 'k--', lw=1, label='measured, films (Xu 2006)')
        ax.plot([0, .3, .5, .7, 1], 173.8 - np.array([0, .3, .5, .7, 1]) + 11.9*np.array([0, .3, .5, .7, 1])**2, 'ko', ms=3)
    ax.set_xlabel('$x$'); ax.set_title(lab, fontsize=9); ax.set_xlim(0, 1)
axs[0].set_ylabel(r'$A_1$ frequency (cm$^{-1}$)'); axs[0].legend(frameon=False, fontsize=7)
fig.tight_layout(); fig.savefig('a1_vs_x.png', dpi=200); fig.savefig('a1_vs_x.pdf')
