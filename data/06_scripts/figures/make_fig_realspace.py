"""Fig. realspace: construction of the CA and CH cells from the ZB parent.

Three panels, same a0 x a0 x 2a0 block of ideal (u = 1/4) crystal, same scale:
 (a) ZnSe ZB with the fcc primitive cell a1,a2,a3 (QE ibrav=2), Eq. (fcc),
 (b) CuInSe2 CA with c_i = rows of M_CA applied to a_j, Eq. (CAnative),
 (c) CuInSe2 CH with c_i = rows of M_CH, Eq. (CHnative): shaded primitive (body-centred
     tetragonal) cell, plus the conventional a0 x a0 x 2a0 chalcopyrite cell (dashed).
Coordinates in units of a0, parent cubic frame, as in Sec. II of main.tex.
Drawn with an explicit orthographic projection on 2D axes (exact common scale, depth-sorted).
Checks: M @ A reproduces Eqs. (CAnative)/(CHnative); spglib gives space groups 216/115/122.
Previous version (matplotlib 3D axes, no CH shading): safety_v1/.
"""
import itertools, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Polygon, FancyArrowPatch

plt.rcParams.update({'font.size': 9, 'font.family': 'serif', 'mathtext.fontset': 'cm'})

A = 0.5*np.array([[-1, 0, 1], [0, 1, 1], [-1, 1, 0]])          # ZB primitive (rows), Eq. (fcc)
M_CA = np.array([[-1, 1, 0], [0, 0, 1], [1, 1, -1]])
M_CH = np.array([[1, 1, -2], [0, 2, -1], [2, 0, -1]])
C_CA, C_CH = M_CA @ A, M_CH @ A
assert np.allclose(C_CA, [[.5, .5, 0], [-.5, .5, 0], [0, 0, 1]])
assert np.allclose(C_CH, [[.5, -.5, 1], [.5, .5, 1], [-.5, -.5, 1]])

COL = {'Zn': '#8c8c8c', 'Cu': '#b5651d', 'In': '#2a9d8f', 'Se': '#c49a1c'}
RAD = {'Zn': 0.050, 'Cu': 0.050, 'In': 0.060, 'Se': 0.056}     # drawing radii (units of a0)
CELLCOL = {'ZB': '#2e8b3e', 'CA': '#1f5fbf', 'CH': '#c0392b'}
H = 2.0                                                         # block height (units of a0)
ORIGIN = {'ZB': np.array([1., 0, 0]), 'CA': np.array([.5, 0, 0]), 'CH': np.array([.5, .5, 0])}
VECS = {'ZB': A, 'CA': C_CA, 'CH': C_CH}

# ---------------- projection ----------------
ELEV, AZIM = np.radians(14), np.radians(-62)
EX = np.array([-np.sin(AZIM), np.cos(AZIM), 0])                                        # screen x
EY = np.array([-np.cos(AZIM)*np.sin(ELEV), -np.sin(AZIM)*np.sin(ELEV), np.cos(ELEV)])  # screen y
ED = np.array([np.cos(AZIM)*np.cos(ELEV), np.sin(AZIM)*np.cos(ELEV), np.sin(ELEV)])    # towards viewer
proj = lambda p: np.array([np.dot(p, EX), np.dot(p, EY)])
depth = lambda p: float(np.dot(p, ED))
Z = lambda p, bias=0.0: 100 + 40*depth(p) + bias                # zorder from depth

# ---------------- structure ----------------
def cation(p, phase):
    if phase == 'ZB':
        return 'Zn'
    if phase == 'CA':                                       # Cu at integer z, In at half-integer z
        return 'Cu' if round(2*p[2]) % 2 == 0 else 'In'
    ix, iy, iz = (round(2*p[0]) % 2, round(2*p[1]) % 2, round(2*p[2]) % 4)
    table = {(0, 0, 0): 'Cu', (1, 1, 0): 'In', (1, 0, 1): 'Cu', (0, 1, 1): 'In',
             (0, 0, 2): 'In', (1, 1, 2): 'Cu', (1, 0, 3): 'In', (0, 1, 3): 'Cu'}
    return table[(ix, iy, iz)]

FCC = np.array([[0, 0, 0], [.5, .5, 0], [.5, 0, .5], [0, .5, .5]])

def sites(phase, h=H, eps=1e-6):
    cat, an = [], []
    for n in itertools.product(range(-1, 3), range(-1, 3), range(-1, int(h) + 2)):
        for b in FCC:
            p = b + n
            if np.all(p > -eps) and p[0] < 1+eps and p[1] < 1+eps and p[2] < h+eps:
                cat.append(p)
            q = p + .25
            if np.all(q > -eps) and q[0] < 1+eps and q[1] < 1+eps and q[2] < h+eps:
                an.append(q)
    cat = np.unique(np.round(cat, 6), axis=0); an = np.unique(np.round(an, 6), axis=0)
    return [(p, cation(p, phase)) for p in cat] + [(q, 'Se') for q in an]

def spg_check():
    import spglib
    for phase, n_expect, sg in (('ZB', 2, 216), ('CA', 4, 115), ('CH', 8, 122)):
        lat = VECS[phase]; inv = np.linalg.inv(lat)
        pos, typ = [], []
        for n in itertools.product(range(-3, 4), repeat=3):
            for b in FCC:
                for p, sp in ((b + n, None), (b + n + .25, 'Se')):
                    f = np.round(p @ inv, 6) % 1.0
                    if not any(np.allclose(f, g) for g in pos):
                        pos.append(f); typ.append(sp or cation(p, phase))
        num = [{'Zn': 30, 'Cu': 29, 'In': 49, 'Se': 34}[t] for t in typ]
        assert len(pos) == n_expect, (phase, len(pos))
        got = spglib.get_symmetry_dataset((lat, pos, num)).number
        assert got == sg, (phase, got)
        print(f'{phase}: {len(pos)} atoms, space group {got}')

def corners(o, V):
    return {(i, j, k): o + i*V[0] + j*V[1] + k*V[2] for i, j, k in itertools.product((0, 1), repeat=3)}

def edges(o, V):
    c = corners(o, V); E = []
    for (i, j, k), p in c.items():
        for d in range(3):
            if (i, j, k)[d] == 0:
                t = [i, j, k]; t[d] = 1; E.append((p, c[tuple(t)]))
    return E

def faces(o, V):
    F = []
    for a, b, c in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        for s in (0, 1):
            p = o + s*V[c]
            F.append([p, p + V[a], p + V[a] + V[b], p + V[b]])
    return F

# ---------------- drawing ----------------
def line3(ax, p, q, bias=0.0, trim=(0.0, 0.0), **kw):
    P, Q = proj(p), proj(q)
    d = Q - P; L = np.linalg.norm(d)
    if L > sum(trim):                                        # stop bonds at the atom outlines
        P, Q = P + d/L*trim[0], Q - d/L*trim[1]
    ax.plot([P[0], Q[0]], [P[1], Q[1]], zorder=Z((p + q)/2, bias), solid_capstyle='round', **kw)

def draw(ax, phase):
    S = sites(phase)
    cat = [(p, s) for p, s in S if s != 'Se']; an = [p for p, s in S if s == 'Se']
    dnn = np.sqrt(3)/4
    for q in an:                                            # bonds
        for p, sp in cat:
            if abs(np.linalg.norm(p - q) - dnn) < 1e-4:
                line3(ax, p, q, bias=-1.0, trim=(RAD[sp]*0.9, RAD['Se']*0.9), color='0.55', lw=0.9)
    grey = dict(color='0.72', lw=0.6, ls=(0, (2, 2)))
    for p, q in edges(np.zeros(3), np.diag([1, 1, H])):     # the a0 x a0 x 2a0 block
        line3(ax, p, q, bias=-30, **grey)
    mid = [np.array(v, float) for v in ((0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1))]
    for k in range(4):
        line3(ax, mid[k], mid[(k + 1) % 4], bias=-30, **grey)
    for p, s in S:                                          # atoms
        ax.add_patch(Circle(proj(p), RAD[s], fc=COL[s], ec='k', lw=0.5, zorder=Z(p, 0.5)))
    col, o, V = CELLCOL[phase], ORIGIN[phase], VECS[phase]
    if phase == 'CH':                                       # conventional cell, dashed
        for p, q in edges(np.zeros(3), np.diag([1, 1, 2])):
            line3(ax, p, q, bias=2, color=col, lw=0.9, ls=(0, (4, 2.5)), alpha=0.9)
    for F in faces(o, V):                                   # shaded primitive cell
        ax.add_patch(Polygon([proj(p) for p in F], closed=True, fc=col, alpha=0.07, ec='none', zorder=50))
    for p, q in edges(o, V):
        line3(ax, p, q, bias=2, color=col, lw=1.5)
    lab = 'a' if phase == 'ZB' else 'c'
    off = {'ZB': [(-.10, .06), (.11, .02), (-.03, -.10)],
           'CA': [(.10, -.05), (-.08, -.07), (-.10, .04)],
           'CH': [(.11, -.02), (.11, .03), (-.11, .04)]}[phase]
    for i, v in enumerate(V):
        P, Q = proj(o), proj(o + v)
        ax.add_patch(FancyArrowPatch(P, Q, arrowstyle='-|>', mutation_scale=9, color=col, lw=1.8,
                                     shrinkA=0, shrinkB=2, zorder=400))
        ax.text(Q[0] + off[i][0], Q[1] + off[i][1], rf'$\mathbf{{{lab}}}_{i+1}$', color=col, fontsize=10,
                ha='center', va='center', zorder=500,
                bbox=dict(boxstyle='round,pad=0.06', fc='white', ec='none', alpha=0.85))

def extent(phase):
    pts = [proj(p) for p, _ in sites(phase)]
    pts += [proj(p) for p in corners(ORIGIN[phase], VECS[phase]).values()]
    pts = np.array(pts); r = 0.08
    return pts.min(0) - r, pts.max(0) + r

TITLES = {'ZB': '(a) ZB ZnSe, $F\\bar43m$, 2 atoms',
          'CA': '(b) CA CuInSe$_2$, $P\\bar4m2$, 4 atoms',
          'CH': '(c) CH CuInSe$_2$, $I\\bar42d$, 8 atoms'}
REL = {'ZB': r'$\mathbf{a}_1=\frac{a_0}{2}(\bar1,0,1)$' '\n' r'$\mathbf{a}_2=\frac{a_0}{2}(0,1,1)$' '\n' r'$\mathbf{a}_3=\frac{a_0}{2}(\bar1,1,0)$',
       'CA': r'$\mathbf{c}_1=-\mathbf{a}_1+\mathbf{a}_2$' '\n' r'$\mathbf{c}_2=\mathbf{a}_3$' '\n' r'$\mathbf{c}_3=\mathbf{a}_1+\mathbf{a}_2-\mathbf{a}_3$',
       'CH': r'$\mathbf{c}_1=\mathbf{a}_1+\mathbf{a}_2-2\mathbf{a}_3$' '\n' r'$\mathbf{c}_2=2\mathbf{a}_2-\mathbf{a}_3$' '\n' r'$\mathbf{c}_3=2\mathbf{a}_1-\mathbf{a}_3$'}

if __name__ == '__main__':
    spg_check()
    phases = ('ZB', 'CA', 'CH')
    ext = {ph: extent(ph) for ph in phases}
    widths = [ext[ph][1][0] - ext[ph][0][0] for ph in phases]
    ylo = min(ext[ph][0][1] for ph in phases); yhi = max(ext[ph][1][1] for ph in phases)
    # same drawing scale as fig_xw_modes (1.307 in per a0 there, included at 0.82 textwidth for a 7.0 in figure);
    # include this figure at width = 0.82*W/7.0 textwidth so that the a0 x a0 x 2a0 blocks come out the same size
    gap, scale = 0.45, 2.536/(2*np.cos(ELEV))                # inches; inches per a0
    W = 0.1 + 2*gap + sum(widths)*scale
    hplot = (yhi - ylo)*scale
    top, bottom = 0.26, 0.62                                 # inches for the top title and the relations
    Hfig = hplot + top + bottom
    fig = plt.figure(figsize=(W, Hfig))
    x0 = 0.05; xs = {}
    for ph, w in zip(phases, widths):
        lo, hi = ext[ph]
        ax = fig.add_axes([x0/W, bottom/Hfig, w*scale/W, hplot/Hfig])
        ax.set_xlim(lo[0], hi[0]); ax.set_ylim(ylo, yhi); ax.set_aspect('equal'); ax.set_axis_off()
        draw(ax, ph)
        xc = (x0 + w*scale/2)/W
        ytop = (bottom + (hi[1] - ylo)*scale + 0.06)/Hfig     # title just above this panel's drawing
        fig.text(xc, ytop, TITLES[ph], ha='center', va='bottom', fontsize=9); xs[ph] = (x0/W, (x0 + w*scale)/W, ytop)
        fig.text(xc, (bottom - 0.04)/Hfig, REL[ph], ha='center', va='top', fontsize=8.5,
                 color=CELLCOL[ph], linespacing=1.4)
        x0 += w*scale + gap
    # species legend over panels (a) and (b), at the height of the title of (c)
    xa, xb, yc = xs['ZB'][0], xs['CA'][1], xs['CH'][2]
    lx = fig.add_axes([xa, yc - 0.02/Hfig, xb - xa, 0.22/Hfig]); lx.set_axis_off()
    for i, s_ in enumerate(('Zn', 'Cu', 'In', 'Se')):
        lx.scatter(0.20 + 0.18*i, 0.5, s=60, c=COL[s_], edgecolors='k', linewidths=0.5)
        lx.text(0.225 + 0.18*i, 0.5, s_, va='center')
    lx.set_xlim(0, 1); lx.set_ylim(0, 1)
    fig.savefig('fig_realspace.pdf'); fig.savefig('fig_realspace.png', dpi=220)
    print(f'figure {W:.2f} x {Hfig:.2f} in, scale {scale:.2f} in/a0')
