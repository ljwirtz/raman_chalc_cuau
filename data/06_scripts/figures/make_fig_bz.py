"""Fig. BZ: first Brillouin zones and standard k-paths of ZB, CA and CH, drawn in the common
parent cubic frame (units 2pi/a0), with the CA and CH zones nested inside the ZB zone.

* k-paths and point labels: SeeK-path (Hinuma et al., Comput. Mater. Sci. 128, 140 (2017)),
  run on the idealized structures of Fig. realspace (u = 1/4, eta = 1); SeeK-path's rigid
  rotation is undone so that all points are in the parent cubic frame.
* Each CA/CH point is tagged with the ZB point it coincides with modulo the supercell
  reciprocal lattice (its "ZB origin"); the arrows are the supercell reciprocal vectors that
  fold ZB points onto Gamma (X_z for CA; X_z, W, W' for CH).
Same projection as make_fig_realspace.py, so real- and reciprocal-space figures share orientation.
"""
import itertools, numpy as np, matplotlib, seekpath
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, FancyArrowPatch
from scipy.spatial import Voronoi
import make_fig_realspace as RS

plt.rcParams.update({'font.size': 9, 'font.family': 'serif', 'mathtext.fontset': 'cm'})
ELEV, AZIM = np.radians(18), np.radians(32)          # view from the +kx,+ky octant (paths face the reader)
EX = np.array([-np.sin(AZIM), np.cos(AZIM), 0])
EY = np.array([-np.cos(AZIM)*np.sin(ELEV), -np.sin(AZIM)*np.sin(ELEV), np.cos(ELEV)])
ED = np.array([np.cos(AZIM)*np.cos(ELEV), np.sin(AZIM)*np.cos(ELEV), np.sin(ELEV)])
proj = lambda p: np.array([np.dot(p, EX), np.dot(p, EY)])
COL = RS.CELLCOL
GREY = '0.55'

def structure(ph):
    lat = RS.VECS[ph]; inv = np.linalg.inv(lat); pos, typ = [], []
    for n in itertools.product(range(-3, 4), repeat=3):
        for b in RS.FCC:
            for p, sp in ((b + n, None), (b + n + .25, 'Se')):
                f = np.round(p @ inv, 6) % 1.0
                if not any(np.allclose(f, g) for g in pos):
                    pos.append(f); typ.append(sp or RS.cation(p, ph))
    return lat, pos, [{'Zn': 30, 'Cu': 29, 'In': 49, 'Se': 34}[t] for t in typ]

def seek(ph):
    res = seekpath.get_path(structure(ph), with_time_reversal=True)
    B = np.linalg.inv(np.array(res['primitive_lattice'])).T          # rows, units 2pi/a0
    rot = np.array(res['rotation_matrix'])                           # std = rot @ input
    pts = {k: rot.T @ (np.array(f) @ B) for k, f in res['point_coords'].items()}
    return res, pts

def bz(Brec):
    """Wigner-Seitz cell of the reciprocal lattice with rows Brec: list of face polygons."""
    G = np.array([i*Brec[0] + j*Brec[1] + k*Brec[2] for i, j, k in itertools.product(range(-2, 3), repeat=3)])
    vor = Voronoi(G); i0 = int(np.argmin(np.linalg.norm(G, axis=1)))
    faces = []
    for (p, q), rv in zip(vor.ridge_points, vor.ridge_vertices):
        if i0 in (p, q) and -1 not in rv:
            V = vor.vertices[rv]; n = G[q if p == i0 else p]           # outward normal
            c = V.mean(0); u = V[0] - c; u /= np.linalg.norm(u); w = np.cross(n/np.linalg.norm(n), u)
            ang = np.arctan2((V - c) @ w, (V - c) @ u)
            faces.append((V[np.argsort(ang)], n/np.linalg.norm(n)))
    return faces

def draw_bz(ax, faces, color, lw, fill_alpha, z0, back_alpha=0.45):
    edges = {}
    for V, n in faces:
        front = np.dot(n, ED) > 1e-9
        if fill_alpha > 0:
            ax.add_patch(Polygon([proj(v) for v in V], closed=True, fc=color, alpha=fill_alpha, ec='none', zorder=z0))
        for a, b in zip(V, np.roll(V, -1, axis=0)):
            key = tuple(sorted((tuple(np.round(a, 6)), tuple(np.round(b, 6)))))
            edges[key] = edges.get(key, False) or front
    for (a, b), front in edges.items():
        P, Q = proj(np.array(a)), proj(np.array(b))
        ax.plot([P[0], Q[0]], [P[1], Q[1]], color=color, lw=lw if front else lw*0.8,
                ls='-' if front else (0, (3, 2)), alpha=1 if front else back_alpha, zorder=z0 + (3 if front else 1),
                solid_capstyle='round')

TEX = {'GAMMA': r'\Gamma', 'S_0': r'S_0', 'W_2': r'W_2'}
def tex(l): return TEX.get(l, l)

def draw_path(ax, res, pts, color, labels, z=60, fs=8.5):
    for a, b in res['path']:
        P, Q = proj(pts[a]), proj(pts[b])
        ax.plot([P[0], Q[0]], [P[1], Q[1]], color=color, lw=2.2, zorder=z, solid_capstyle='round')
    used = {l for seg in res['path'] for l in seg}
    for l in used:
        P = proj(pts[l])
        ax.plot(*P, 'o', ms=3.6, mfc='white', mec=color, mew=1.2, zorder=z + 2)
        txt, dx, dy, ha = labels.get(l, (rf'${tex(l)}$', 0.06, 0.05, 'left'))
        ax.text(P[0] + dx, P[1] + dy, txt, color=color, fontsize=fs, ha=ha, va='center', zorder=z + 5,
                bbox=dict(boxstyle='round,pad=0.05', fc='white', ec='none', alpha=0.75))

def gvec(ax, k, txt, dx, dy, ha='left', fs=8.5):
    P, Q = proj(np.zeros(3)), proj(np.array(k, float))
    ax.add_patch(FancyArrowPatch(Q, P, arrowstyle='-|>', mutation_scale=8, color='0.25', lw=0.9,
                                 ls=(0, (2.5, 1.5)), shrinkA=2, shrinkB=3, zorder=40))
    ax.plot(*Q, 'o', ms=4.2, mfc='0.25', mec='0.25', zorder=70)
    ax.text(Q[0] + dx, Q[1] + dy, txt, fontsize=fs, color='0.2', ha=ha, va='center', zorder=75,
            bbox=dict(boxstyle='round,pad=0.05', fc='white', ec='none', alpha=0.75))

def axes_triad(ax, origin):
    for v, l in ((np.eye(3)[0], r'$k_x$'), (np.eye(3)[1], r'$k_y$'), (np.eye(3)[2], r'$k_z$')):
        P, Q = proj(origin), proj(origin + 0.28*v)
        ax.add_patch(FancyArrowPatch(P, Q, arrowstyle='-|>', mutation_scale=6, color='0.45', lw=0.7, zorder=5))
        ax.text(*(Q + 0.06*(Q - P)/np.linalg.norm(Q - P) + np.array([0, 0])), l, fontsize=7.5, color='0.4',
                ha='center', va='center')

def path_string(path):
    """SeeK-path segment list -> 'G-X-M-G|...' with breaks where segments do not connect."""
    runs = [[path[0][0], path[0][1]]]
    for a, b in path[1:]:
        if a == runs[-1][-1]: runs[-1].append(b)
        else: runs.append([a, b])
    body = r'\,|\,'.join(r'\!-\!'.join(tex(l) for l in r) for r in runs)
    return '$' + body + '$'

if __name__ == '__main__':
    B_ZB = np.linalg.inv(RS.A).T
    B = {ph: np.linalg.inv(RS.VECS[ph]).T for ph in ('ZB', 'CA', 'CH')}
    F_ZB = bz(B_ZB)
    S = {ph: seek(ph) for ph in ('ZB', 'CA', 'CH')}
    for ph in S:
        print(ph, S[ph][0]['bravais_lattice_extended'], ' path:', ' '.join(f'{a}-{b}' for a, b in S[ph][0]['path']))
        for l, k in S[ph][1].items():
            print(f'   {l:6s}', np.round(k, 4))

    # label texts: (text, dx, dy, ha) -- dx, dy in projected units of 2pi/a0
    LZB = {'GAMMA': (r'$\Gamma$', -0.07, -0.07, 'right'), 'X': (r'$X$', 0.07, 0.0, 'left'),
           'U': (r'$U$', 0.07, 0.03, 'left'), 'K': (r'$K$', 0.07, -0.02, 'left'),
           'L': (r'$L$', 0.06, 0.06, 'left'), 'W': (r'$W$', 0.07, -0.03, 'left')}
    LCA = {'GAMMA': (r'$\Gamma$', -0.07, -0.07, 'right'),
           'Z': (r'$Z$ ($\frac{1}{2}X_z$)', -0.07, 0.06, 'right'),
           'X': (r'$X$ ($\Sigma$)', 0.03, 0.08, 'left'),
           'M': (r'$M\equiv X_y$', 0.08, -0.02, 'left'),
           'A': (r'$A\equiv W$', 0.08, 0.05, 'left'),
           'R': (r'$R\equiv L$', -0.07, 0.07, 'right')}
    LCH = {'GAMMA': (r'$\Gamma$', -0.07, -0.07, 'right'),
           'M': (r'$M\equiv X_{x,y}$', -0.05, 0.05, 'right'),
           'X': (r'$X\equiv L$', 0.07, -0.06, 'left'),
           'P': (r'$P$', 0.07, 0.04, 'left'), 'N': (r'$N$', 0.06, -0.06, 'left'),
           'S': (r'$S$', -0.05, -0.05, 'right'), 'S_0': (r'$S_0$', 0.06, -0.05, 'left'),
           'R': (r'$R$', 0.06, -0.05, 'left'), 'G': (r'$G$', 0.05, 0.04, 'left')}

    corners = np.array([proj(v) for V, _ in F_ZB for v in V])
    import sys
    LAYOUT = sys.argv[1] if len(sys.argv) > 1 else 'row'      # 'row' | 'parent' (ZB centred, raised) | 'stack' (old)
    OUT = sys.argv[2] if len(sys.argv) > 2 else 'fig_bz'
    tt, pb = 0.24, 0.30                                 # title band, path-string band (inches)
    W = 7.0
    if LAYOUT == 'stack':
        lo, hi = corners.min(0) - [0.12, 0.10], corners.max(0) + [0.40, 0.10]
        r = (hi[1] - lo[1])/(hi[0] - lo[0])
        wl, gap = 2.25, 0.25
        wr = W - wl - gap - 0.1
        hl, hr = wl*r, wr*r
        Hf = max(2*(hl + tt + pb), hr + tt + pb) + 0.05
        boxes = {'ZB': (0.05, Hf - tt - hl, wl, hl), 'CA': (0.05, Hf - 2*tt - pb - 2*hl, wl, hl),
                 'CH': (0.05 + wl + gap, Hf - tt - hr - (Hf - hr - tt - pb)/2 + 0.0, wr, hr)}
        BIG = {'CH'}
    else:
        lo, hi = corners.min(0) - [0.16, 0.06], corners.max(0) + [0.36, 0.06]
        r = (hi[1] - lo[1])/(hi[0] - lo[0])
        gap = 0.04; w = (W - 2*gap - 0.04)/3; h = w*r
        order = ('ZB', 'CA', 'CH') if LAYOUT == 'row' else ('CA', 'ZB', 'CH')
        lift = 0.0 if LAYOUT == 'row' else 0.42*h
        Hf = h + tt + pb + lift + 0.02
        boxes = {}
        for i, ph in enumerate(order):
            boxes[ph] = (0.02 + i*(w + gap), pb + (lift if ph == 'ZB' else 0.0), w, h)
        BIG = set()
    if LAYOUT != 'stack':   # same scale as ZB: CH labels around Gamma need more room
        LCH.update({'GAMMA': (r'$\Gamma$', 0.02, -0.11, 'center'), 'N': (r'$N$', -0.07, 0.03, 'right'),
                    'S_0': (r'$S_0$', -0.06, -0.06, 'right'), 'R': (r'$R$', 0.0, -0.11, 'center'),
                    'X': (r'$X\equiv L$', 0.08, -0.05, 'left'), 'P': (r'$P$', 0.08, 0.03, 'left')})
    fig = plt.figure(figsize=(W, Hf))
    letter = {'stack': {'ZB': 'a', 'CA': 'b', 'CH': 'c'}, 'row': {'ZB': 'a', 'CA': 'b', 'CH': 'c'},
              'parent': {'CA': 'b', 'ZB': 'a', 'CH': 'c'}}[LAYOUT]
    if LAYOUT == 'stack':
        titles = {'ZB': f"(a) ZB ({S['ZB'][0]['bravais_lattice_extended']})",
                  'CA': f"(b) CA ({S['CA'][0]['bravais_lattice_extended']}) inside the ZB zone",
                  'CH': f"(c) CH ({S['CH'][0]['bravais_lattice_extended']}) inside the ZB zone, enlarged"}
    else:
        titles = {ph: f"({letter[ph]}) {ph} ({S[ph][0]['bravais_lattice_extended']})" + ('' if ph == 'ZB' else ' in the ZB zone')
                  for ph in ('ZB', 'CA', 'CH')}
    for ph in ('ZB', 'CA', 'CH'):
        x, y, w, h = boxes[ph]
        ax = fig.add_axes([x/W, y/Hf, w/W, h/Hf])
        ax.set_xlim(lo[0], hi[0]); ax.set_ylim(lo[1], hi[1]); ax.set_aspect('equal'); ax.set_axis_off()
        res, pts = S[ph]
        big = ph in BIG
        fs = 9.5 if big else (8 if LAYOUT == 'stack' else 7.2)
        if ph == 'ZB':
            draw_bz(ax, F_ZB, COL['ZB'], 1.0, 0.06, 10)
            draw_path(ax, res, pts, COL['ZB'], LZB, fs=fs)
            for k, t, dx, ha in (((0, 0, 1), r'$X_z$', 0.05, 'left'), ((1, 0, .5), r"$W'$", -0.05, 'right'),
                                 ((0, 1, .5), r'$W_2\!=\!W$', 0.05, 'left')):
                P = proj(np.array(k, float))      # ZB points that fold to Gamma in CA/CH
                ax.plot(*P, 'o', ms=4, mfc='0.25', mec='0.25', zorder=70)
                ax.text(P[0] + dx, P[1], t, fontsize=fs, color='0.2', ha=ha, va='center', zorder=75)
        else:
            draw_bz(ax, F_ZB, GREY, 0.7, 0.0, 10, back_alpha=0.35)
            draw_bz(ax, bz(B[ph]), COL[ph], 1.1 if big else 1.0, 0.08, 20)
            draw_path(ax, res, pts, COL[ph], LCA if ph == 'CA' else LCH, fs=fs)
            gvec(ax, (0, 0, 1), r'$X_z\!\to\!\Gamma$', 0.06, 0.0, fs=fs)
            if ph == 'CH':
                gvec(ax, (0, 1, .5), r'$W\!\to\!\Gamma$', 0.06, 0.0, fs=fs)
                gvec(ax, (1, 0, .5), r"$W'\!\to\!\Gamma$", -0.06, 0.0, 'right', fs=fs)
        axes_triad(ax, np.array([-0.35, 1.0, -0.9]) if (ph != 'CH' or LAYOUT != 'stack') else np.array([0.9, -0.75, -0.95]))
        fig.text((x + w/2)/W, (y + h + 0.04)/Hf, titles[ph], ha='center', va='bottom', fontsize=9 if LAYOUT == 'stack' else 8.5)
        fig.text((x + w/2)/W, (y - 0.04)/Hf, path_string(res['path']), ha='center', va='top',
                 fontsize=9 if big else 7.5, color=COL[ph])
    fig.savefig(OUT + '.pdf'); fig.savefig(OUT + '.png', dpi=220)
    print(f'figure {W} x {Hf:.2f} in')
