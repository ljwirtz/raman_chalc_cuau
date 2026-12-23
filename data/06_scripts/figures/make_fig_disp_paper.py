"""Phonon-dispersion figures of the paper, from matdyn.x runs with the experimental eps_inf
(calcs/chalcphons/qe_fc_files/eps_exp, short-range IFCs corrected with scripts/swap_eps.py).

  fig_disp_zb.pdf : ZnSe and ZnS (primitive cell); red circles mark the anion-only modes at X_z and W,
                    the parents of the CA and CH A1 Raman lines.
  fig_disp_se.pdf : CH and CA CuInSe2 and ZnSe computed in the same cells (2 x 2 panels)
  fig_disp_s.pdf  : the same for CuInS2 / ZnS
"""
import sys, re, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
D = (sys.argv[1] if len(sys.argv) > 1 else 'qe_fc_files') + '/eps_exp'
BOHR = 0.529177210903
plt.rcParams.update({'font.size': 8, 'font.family': 'serif', 'mathtext.fontset': 'cm', 'axes.linewidth': 0.6,
                     'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'xtick.direction': 'in', 'ytick.direction': 'in'})
COL = {'CH': '#c0392b', 'CA': '#1f5fbf', 'par': 'k'}   # same as fig_realspace / fig_bz and the web viewer
YMAX = {'Se': 270, 'S': 370}

def read_freq(fn):
    t = open(fn).read(); nb = int(re.search(r'nbnd=\s*(\d+)', t).group(1)); nk = int(re.search(r'nks=\s*(\d+)', t).group(1))
    v = np.array(t.split('/', 1)[1].split(), float).reshape(nk, 4+nb)
    return v[:, :3], v[:, 4:]

def read_path(inp):
    lab, npts = [], []
    for l in open(inp).read().split('/', 1)[1].splitlines()[2:]:
        if '!' in l: lab.append(l.split('!')[1].strip()); npts.append(int(l.split()[3]))
    return lab, npts

def load(name, tag):
    q, f = read_freq(f'{D}/{name}.{tag}.epsexp.freq')
    lab, npts = read_path(f'{D}/matdyn_{name}.{tag}.epsexp.in')
    alat = float(open(f'{D}/{name}.fc').readline().split()[3])
    k = q*2*np.pi/(alat*BOHR)
    idx, i = [], 0
    for n in npts:
        idx.append(i); i += n if n > 0 else 1
    step = np.r_[0, np.linalg.norm(np.diff(k, axis=0), axis=1)]
    for j, n in zip(idx, npts):
        if n == 0 and j+1 < len(step): step[j+1] = 0.0
    # matdyn's eigen_similarity can permute band indices at a vertex (seen at Gamma in the supercells), which
    # would draw spurious vertical lines; re-match the band order across each vertex by frequency
    from scipy.optimize import linear_sum_assignment
    f = f.copy()
    for j in idx[1:-1]:
        if j+1 >= len(f): continue
        _, perm = linear_sum_assignment(np.abs(f[j][:, None] - f[j+1][None, :]))
        f[j+1:] = f[j+1:][:, perm]
    # where a line starts anew: path breaks (weight 0) and LO-TO jumps at an interior Gamma, where the
    # non-analytic term differs between the two directions of approach (ends are left unconnected)
    cuts = [idx[j]+1 for j, n in enumerate(npts) if n == 0 and idx[j]+1 < len(f)]
    x = np.cumsum(step); idx = list(idx)
    # LO-TO splitting: at an interior Gamma, matdyn gives the limit for the incoming direction only. Insert a
    # second Gamma point carrying the limit for the outgoing direction (linear extrapolation of the next two points,
    # exact for acoustic branches) and start a new line there. Branches without splitting have the same value on
    # both sides and look continuous; split branches end at Gamma at two different frequencies, unconnected.
    # Done for every interior Gamma (also in the cubic parents, where nothing jumps) so that compound and parent
    # arrays stay aligned for the overlay.
    for jj in range(len(idx)-2, 0, -1):
        j = idx[jj]
        if lab[jj] != 'GAMMA' or j+2 >= len(f): continue
        g = f[j].copy(); ext = 2*f[j+1] - f[j+2]
        jump = np.abs(g - ext) > 0.5
        g[jump] = ext[jump]
        f = np.insert(f, j+1, g, axis=0); x = np.insert(x, j+1, x[j]); q = np.insert(q, j+1, q[j], axis=0)
        cuts = [c+1 if c > j else c for c in cuts] + [j+1]
        idx = [i+1 if i > j else i for i in idx]
    return dict(x=x, f=f, q=q, lab=lab, npts=npts, idx=idx, cuts=sorted(cuts))   # q: Cartesian, 2pi/alat

def kept(d, step=2):
    """indices of the q points stored for the web viewer (every second point, plus vertices and the points after them)"""
    return sorted(set(list(range(0, len(d['x']), step)) + list(d['idx']) + [i+1 for i in d['idx'] if i+1 < len(d['x'])] + [len(d['x'])-1]))

def pretty(l):
    return r'$\Gamma$' if l == 'GAMMA' else f'${l}$'

def ticks(ax, d):
    xs, ls = [], []
    for j, l in enumerate(d['lab']):
        xv = d['x'][d['idx'][j]]
        if xs and abs(xs[-1]-xv) < 1e-9: ls[-1] = ls[-1] + '|' + pretty(l)
        else: xs.append(xv); ls.append(pretty(l))
    for xv in xs[1:-1]: ax.axvline(xv, color='0.6', lw=0.4)
    ax.set_xticks(xs); ax.set_xticklabels(ls); ax.set_xlim(xs[0], xs[-1])
    for i, t in enumerate(ax.get_xticklabels()):
        if i+1 < len(xs) and xs[i+1]-xs[i] < 0.08*(xs[-1]-xs[0]): t.set_horizontalalignment('right')
        if i > 0 and xs[i]-xs[i-1] < 0.08*(xs[-1]-xs[0]): t.set_horizontalalignment('left')

def segments(d):
    return np.split(np.arange(len(d['x'])), d['cuts'])

def bands(ax, d, color, lw=0.8):
    for s in segments(d): ax.plot(d['x'][s], d['f'][s], color=color, lw=lw)

def anion_only(name, tag, iq):
    """frequency of the mode at q index iq in which the cations do not move (from the .modes file)"""
    blk = open(f'{D}/{name}.{tag}.epsexp.modes').read().split(' q = ')[1:][iq]
    best = None
    for m in re.finditer(r'freq \(\s*\d+\) =.*?=\s*([-\d.]+) \[cm-1\]\n(.*?)\n(.*?)\n', blk):
        c = np.sum(np.array(m.group(2).strip('() ').split(), float)**2)
        if best is None or c < best[1]: best = (float(m.group(1)), c)
    assert best[1] < 1e-3
    return best[0]

# ---------------- main text: ZnSe and ZnS ----------------
fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.6), gridspec_kw=dict(wspace=0.22))
for ax, X, p in zip(axes, ('Se', 'S'), 'ab'):
    d = load(f'Zn{X}_prim', 'GXUKGLWX'); bands(ax, d, 'k')
    ticks(ax, d)
    iX = d['idx'][d['lab'].index('X')]; iW = d['idx'][d['lab'].index('W')]
    fX = anion_only(f'Zn{X}_prim', 'GXUKGLWX', iX); fW = anion_only(f'Zn{X}_prim', 'GXUKGLWX', iW)
    kind = 'LA' if X == 'Se' else 'LO'
    xs = {l: d['x'][d['idx'][j]] for j, l in reversed(list(enumerate(d['lab'])))}     # first occurrence wins
    xX, xW, xL, xK = d['x'][iX], d['x'][iW], xs['L'], xs['K']
    if X == 'Se':   # free space between the acoustic and the optical branches
        pos = {'X': (xK + 0.72*(d['x'][d['idx'][d['lab'].index('K')+1]]-xK), 122, 'center'), 'W': (0.5*(xL+xW), 122, 'center')}
    else:           # gap between acoustic and optical branches of ZnS
        pos = {'X': (xX, 245, 'center'), 'W': (xW, 245, 'center')}
    for key, xv, fv, txt in (('X', xX, fX, f'CA $A_1$\n$X_z$ ({kind})'), ('W', xW, fW, 'CH $A_1$\n$W$')):
        mc = COL['CA'] if key == 'X' else COL['CH']          # parent of the CA (X_z) or CH (W) A1 line
        ax.plot(xv, fv, 'o', ms=7, mfc='none', mec=mc, mew=1.3, zorder=5)
        tx, ty, ha = pos[key]
        ax.annotate(txt, (xv, fv), xytext=(tx, ty), textcoords='data', fontsize=7, color=mc, ha=ha, va='center',
                    linespacing=1.1, arrowprops=dict(arrowstyle='-', color=mc, lw=0.7, shrinkA=1, shrinkB=4.5))
    print(f'Zn{X}: anion-only X_z {fX:.2f}, W {fW:.2f} cm-1; LO(Gamma) {d["f"][0].max():.1f}')
    ax.set_ylim(0, YMAX[X]); ax.set_ylabel(r'Frequency (cm$^{-1}$)')
    ax.set_title(f'({p}) Zn{X}', fontsize=8.5, pad=3)
fig.savefig('fig_disp_zb.pdf', bbox_inches='tight'); fig.savefig('fig_disp_zb.png', dpi=200, bbox_inches='tight')

A1_REF = {'CuInSe2_CH': 173.4, 'CuInSe2_Au': 185.4, 'CuInS2_CH': 291.7, 'CuInS2_Au': 309.9}   # HSE06 Raman (Tables II, III)
A1 = {}
def a1_gamma(name, tag):
    """frequency at Gamma of the anion-only mode closest to the A1 Raman line (checked: cations at rest)"""
    blk = open(f'{D}/{name}.{tag}.epsexp.modes').read().split(' q = ')[1:][0]
    nat = 8 if name.endswith('CH') else 4; best = None
    for m in re.finditer(r'freq \(\s*\d+\) =.*?=\s*([-\d.]+) \[cm-1\]\n((?:.*\n){%d})' % nat, blk):
        rows = [np.array(l.strip('() ').split(), float) for l in m.group(2).strip('\n').split('\n')]
        cat = sum(np.sum(v**2) for v in rows[:nat//2]); f = float(m.group(1))
        if cat < 1e-3 and (best is None or abs(f - A1_REF[name]) < abs(best - A1_REF[name])): best = f
    assert best is not None and abs(best - A1_REF[name]) < 1.0, (name, best)
    return best

# ---------------- appendix: CH and CA compounds with the parent in grey (one figure) ----------------
# column widths proportional to the k-path lengths (1/A), so that CH and CA share one k scale
_LEN = [load(f'CuInSe2_{cell}', tag)['x'][-1] - load(f'CuInSe2_{cell}', tag)['x'][0] for cell, tag in (('CH', 'GXPNGM'), ('Au', 'GXMGZ'))]
fig, axes = plt.subplots(2, 2, figsize=(7.0, 5.0), gridspec_kw=dict(width_ratios=_LEN, wspace=0.08, hspace=0.32))
for r, (X, tern) in enumerate((('Se', 'CuInSe$_2$'), ('S', 'CuInS$_2$'))):
    for c, (cell, tag, ph) in enumerate((('CH', 'GXPNGM', 'CH'), ('Au', 'GXMGZ', 'CA'))):
        ax = axes[r, c]; T = load(f'CuIn{X}2_{cell}', tag); P = load(f'Zn{X}_{cell}', tag)
        assert len(T['x']) == len(P['x'])
        for s_ in segments(T): ax.plot(T['x'][s_], P['f'][s_], color='0.75', lw=0.6, zorder=1)   # parent on the ternary's x
        bands(ax, T, COL[ph]); ticks(ax, T)
        # the dominant Raman line: the anion-only A1 mode at Gamma (zone-folded X_z in CA, W in CH)
        fA1 = a1_gamma(f'CuIn{X}2_{cell}', tag); A1[f'CuIn{X}2_{cell}'] = fA1
        for j, l in enumerate(T['lab']):
            if l != 'GAMMA': continue
            xg = T['x'][T['idx'][j]]
            ax.plot(xg, fA1, 'o', ms=8, mfc='white', mec='k', mew=1.2, zorder=6, clip_on=False)
            ax.plot(xg, fA1, 'o', ms=3.2, mfc=COL[ph], mec='none', zorder=7, clip_on=False)
        x0 = T['x'][0]; span = T['x'][-1] - x0
        ax.annotate(r'$A_1$ ' + f'{fA1:.1f}', (x0, fA1), xytext=(x0 + 0.05*span, fA1 - 0.07*YMAX[X]), fontsize=7,
                    ha='left', va='center', bbox=dict(fc='white', ec='none', pad=0.4, alpha=0.9), zorder=8,
                    arrowprops=dict(arrowstyle='-', color='k', lw=0.6, shrinkA=0, shrinkB=4))
        ax.set_ylim(0, YMAX[X]); ax.set_title('(%s) %s %s' % ('abcd'[2*r+c], ph, tern), fontsize=8.5, pad=3)
        if c == 0: ax.set_ylabel(r'Frequency (cm$^{-1}$)')
        else: ax.set_yticklabels([])
fig.savefig('fig_disp_overlay.pdf', bbox_inches='tight'); fig.savefig('fig_disp_overlay.png', dpi=200, bbox_inches='tight')

# ---------------- data for the web viewer (explorer/supercell_viewer.html) ----------------
if len(sys.argv) > 2:
    import json
    out = {}
    def pack(d, step=2):
        keep = kept(d, step)
        brk = d['cuts']
        xs, ls = [], []
        for j, l in enumerate(d['lab']):
            xv = float(d['x'][d['idx'][j]]); pl = 'Γ' if l == 'GAMMA' else l
            if xs and abs(xs[-1]-xv) < 1e-9: ls[-1] += '|' + pl
            else: xs.append(round(xv, 4)); ls.append(pl)
        return dict(x=[round(float(d['x'][i]), 4) for i in keep], f=[[round(float(v), 1) for v in d['f'][i]] for i in keep],
                    brk=[keep.index(b) for b in brk], tx=xs, tl=ls)
    for X in ('Se', 'S'):
        out[f'Zn{X}_prim'] = pack(load(f'Zn{X}_prim', 'GXUKGLWX'))
        for cell, tag in (('CH', 'GXPNGM'), ('Au', 'GXMGZ')):
            out[f'CuIn{X}2_{cell}'] = pack(load(f'CuIn{X}2_{cell}', tag)); out[f'Zn{X}_{cell}'] = pack(load(f'Zn{X}_{cell}', tag))
    out['A1'] = {k: round(v, 1) for k, v in A1.items()}
    json.dump(out, open(sys.argv[2], 'w'), separators=(',', ':'), ensure_ascii=False)
    print('wrote', sys.argv[2], os.path.getsize(sys.argv[2]) if False else '')
print('ok')
