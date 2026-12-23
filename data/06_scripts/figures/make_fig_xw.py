"""Figures on the zone-boundary origin of the dominant A1 Raman lines (HSE06 .dyn files, CuInSe2 / ZnSe).

fig_xw_modes : displacement patterns of CuInSe2 in the a0 x a0 x 2a0 block of fig_realspace (same projection and
   colours): (a) CA A1 (= ZnSe X_z mode), (b) CH A2 from X_z (Raman silent), (c) CH A1 (= ZnSe W mode).
   (A five-panel version with the ZnSe parent modes is make_fig_xw.before_3panel.py.)
fig_xw_bonds : the anion tetrahedron (2 Cu + 2 In) in CA and CH and the first-order change of the Cu-Se and In-Se
   bond lengths for an anion displacement along z (CA: X_z pattern, A1), along z in CH (X_z pattern, A2) and along x
   in CH (W pattern, A1).

Atom positions: the relaxed HSE06 cells, drawn in units of the conventional cell (x/a, y/a, z/(c/2) for CH,
z/c for CA), i.e. without the tetragonal distortion, so that all panels share the ideal block of fig_realspace.
usage (from ZnSe_ZB_WZ_shear/): python3 manuscript/figures/make_fig_xw.py
"""
import sys, itertools, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch

sys.argv = ['x', 'qe_style_raman_files', '/dev/null']
exec(open('explorer/tools/extract_hse.py').read().split("cells = {")[0])
BOHR = 0.529177210903
plt.rcParams.update({'font.size': 9, 'font.family': 'serif', 'mathtext.fontset': 'cm'})
COL = {'Zn': '#8c8c8c', 'Cu': '#b5651d', 'In': '#2a9d8f', 'Se': '#c49a1c'}
RAD = {'Zn': 0.050, 'Cu': 0.050, 'In': 0.060, 'Se': 0.056}
CELLCOL = {'ZB': '#2e8b3e', 'CA': '#1f5fbf', 'CH': '#c0392b'}
ARR = '#111111'
H = 2.0
ELEV, AZIM = np.radians(14), np.radians(-62)
EX = np.array([-np.sin(AZIM), np.cos(AZIM), 0])
EY = np.array([-np.cos(AZIM)*np.sin(ELEV), -np.sin(AZIM)*np.sin(ELEV), np.cos(ELEV)])
ED = np.array([np.cos(AZIM)*np.cos(ELEV), np.sin(AZIM)*np.cos(ELEV), np.sin(ELEV)])
proj = lambda p: np.array([p @ EX, p @ EY])
depth = lambda p: float(p @ ED)
Zo = lambda p, b=0.0: 100 + 40*depth(p) + b

def triad(fig, rect, L=.36):
    """cubic axes x, y, z in the projection of the panels"""
    t = fig.add_axes(rect); t.set_xlim(-.5, .5); t.set_ylim(-.5, .5); t.set_aspect('equal'); t.axis('off')
    o = np.array([-.12, -.22])
    for e, lab in ((np.array([1., 0, 0]), 'x'), (np.array([0, 1., 0]), 'y'), (np.array([0, 0, 1.]), 'z')):
        d = proj(e); d = d/np.linalg.norm(d)*L
        t.add_patch(FancyArrowPatch(o, o + d, arrowstyle='-|>', mutation_scale=7, lw=.9, color='#444444', shrinkA=0, shrinkB=0))
        t.text(*(o + d*1.25), f'${lab}$', ha='center', va='center', fontsize=8, color='#444444')


def modes(d):
    m = np.repeat([d['mass'][t] for t in d['ty']], 3)
    Dm = asr(d['F'])/np.sqrt(np.outer(m, m))/AMU_RY*AI_RY**2/1e4
    ev, V = np.linalg.eigh(Dm)
    return 100*np.sqrt(np.clip(ev, 0, None)), V, m


def activity(d, v, m):
    u = v/(np.sqrt(m)*AMU_RY); A = (u[:, None]*d['R']).sum(0); return AI_K*ramanB(A, A)


def cell(name):
    """lattice, positions (cubic frame, Angstrom), species, conventional (a, a, c) of a .dyn file"""
    d = parse(f'qe_style_raman_files/{name}.dyn')
    L = d['A']*d['alat']*BOHR; P = d['pos']*d['alat']*BOHR
    R = np.eye(3)
    if name.endswith('_Au'):                     # CA axes are rotated by 45 deg about z
        s = 1/np.sqrt(2); R = np.array([[s, -s, 0], [s, s, 0], [0, 0, 1]])
        conv = np.array([np.sqrt(2)*L[0][0], np.sqrt(2)*L[0][0], L[2][2]])
    else:
        conv = np.array([2*L[0][0], 2*L[0][0], 2*L[0][2]])
    sp = [d['names'][t] for t in d['ty']]
    return d, L @ R.T, P @ R.T, sp, conv, R


def block(name, v, m, R, scale):
    """atoms of the block with displacements (block units); v: mass-weighted eigenvector"""
    d, L, P, sp, conv, _ = cell(name)
    unit = conv*np.array([1, 1, .5]) if name.endswith('_CH') else conv
    u = (v/np.sqrt(m)).reshape(-1, 3) @ R.T
    o = P[0]          # origin: atom 0, Cu in the ternary files (the ZnSe files list the atoms on the same sites)
    at = []
    for a in range(len(sp)):
        for n in itertools.product(range(-4, 5), repeat=3):
            r = (P[a] - o + np.array(n) @ L)/unit
            if np.all(r > -1e-3) and r[0] < 1+1e-3 and r[1] < 1+1e-3 and r[2] < H+1e-3:
                at.append((r, sp[a], u[a]/unit))
    umax = max(np.linalg.norm(x[2]) for x in at)
    return [(r, s, du/umax*scale) for r, s, du in at]


def draw_block(ax, atoms, colour_sites=None):
    for x in (0, 1):
        for y in (0, 1):
            ax.plot(*zip(proj(np.array([x, y, 0.])), proj(np.array([x, y, H]))), ':', lw=.6, c='#aaaaaa', zorder=1)
    for z in (0, 1, 2):
        sq = [np.array(p + (z,), float) for p in ((0, 0), (1, 0), (1, 1), (0, 1), (0, 0))]
        ax.plot(*zip(*[proj(p) for p in sq]), ':', lw=.6, c='#aaaaaa', zorder=1)
    pos = [a[0] for a in atoms]
    for i, j in itertools.combinations(range(len(atoms)), 2):
        if (atoms[i][1] == 'Se') != (atoms[j][1] == 'Se') and np.linalg.norm(pos[i] - pos[j]) < .5:
            mid = (pos[i] + pos[j])/2
            ax.plot(*zip(proj(pos[i]), proj(pos[j])), '-', c='#8a8a8a', lw=1.1, zorder=Zo(mid, -1))
    for r, s, du in atoms:
        c = COL[s] if not (colour_sites and s == 'Zn') else COL[colour_sites(r)]
        ax.add_patch(Circle(proj(r), RAD[s], fc=COL[s], ec=c if colour_sites and s == 'Zn' else 'k',
                            lw=2.0 if colour_sites and s == 'Zn' else .7, zorder=Zo(r)))
        if np.linalg.norm(du) > 0.02:
            ax.add_patch(FancyArrowPatch(proj(r), proj(r + du), arrowstyle='-|>', mutation_scale=7, lw=1.3,
                                         color=ARR, zorder=Zo(r, .5) + 30, shrinkA=0, shrinkB=0))
    ax.set_aspect('equal'); ax.axis('off')
    c = np.array([proj(np.array(p, float)) for p in itertools.product((0, 1), (0, 1), (0, H))])
    ax.set_xlim(c[:, 0].min() - .12, c[:, 0].max() + .12); ax.set_ylim(c[:, 1].min() - .1, c[:, 1].max() + .1)


# ---------------- modes ----------------
dZa, *_ , RZa = cell('ZnSe_Au'); dCa, *_, RCa = cell('CuInSe2_Au')
dZh, *_, RZh = cell('ZnSe_CH'); dCh, *_, RCh = cell('CuInSe2_CH')
for d in (dZa, dZh): d['names'] = ['Zn', 'Se']
fZa, VZa, mZa = modes(dZa); fCa, VCa, mCa = modes(dCa); fZh, VZh, mZh = modes(dZh); fCh, VCh, mCh = modes(dCh)
actCa = [activity(dCa, VCa[:, q], mCa) for q in range(len(fCa))]; actCh = [activity(dCh, VCh[:, q], mCh) for q in range(len(fCh))]
iCa = int(np.argmax(actCa)); iCh = int(np.argmax(actCh))
# parents: the ZnSe modes with the largest overlap (W: projection onto the degenerate pair)
iZa = int(np.argmax(np.abs(VZa.T @ VCa[:, iCa])))
pW = [q for q in range(len(fZh)) if abs(fZh[q] - fZh[int(np.argmax(np.abs(VZh.T @ VCh[:, iCh])))]) < .05]
vW = VZh[:, pW] @ (VZh[:, pW].T @ VCh[:, iCh]); ovW = np.linalg.norm(vW)**2; vW /= np.linalg.norm(vW)
an = [a for a in range(8) if dCh['ty'][a] == 2]
anion_only = lambda V, q, ty: sum(V[3*a:3*a+3, q] @ V[3*a:3*a+3, q] for a in range(len(ty)) if ty[a] == (2 if max(ty) == 2 else 1))
iXz_Z = [q for q in range(3, 24) if anion_only(VZh, q, dZh['ty']) > .98 and abs(fZh[q] - fZa[iZa]) < 1][0]   # X_z in the CH cell
iA2 = int(np.argmax(np.abs(VCh.T @ VZh[:, iXz_Z])))                                                            # CH mode from X_z
print(f'CA: ZnSe X_z {fZa[iZa]:.1f} -> CuInSe2 A1 {fCa[iCa]:.1f}, overlap {(VZa[:, iZa] @ VCa[:, iCa])**2:.3f}')
print(f'CH: ZnSe W {fZh[pW[0]]:.1f} (x{len(pW)}) -> CuInSe2 A1 {fCh[iCh]:.1f}, overlap with the W pair {ovW:.3f}')
print(f'CH: ZnSe X_z {fZh[iXz_Z]:.1f} -> CuInSe2 {fCh[iA2]:.1f}, overlap {(VZh[:, iXz_Z] @ VCh[:, iA2])**2:.3f}, '
      f'Raman {actCh[iA2]/max(actCh):.1e} of A1')

# CA / CH site of a Zn atom in the parent panels (ring colour): the cation species at the same place in the ternary
def ternary_sites(tern, R):
    d = parse(f'qe_style_raman_files/{tern}.dyn')
    n = 3*d['nat']; at = block(tern, np.ones(n), np.ones(n), R, 0.0)
    return [(r, s) for r, s, _ in at if s != 'Se']

def site_lookup(tern, R):
    S = ternary_sites(tern, R)
    return lambda r: min(S, key=lambda x: np.linalg.norm(x[0] - r))[1]

SC = 0.20
panels = [
    (block('CuInSe2_Au', VCa[:, iCa], mCa, RCa, SC), rf'(a) CA, $A_1$ ($X_z$), {fCa[iCa]:.1f} cm$^{{-1}}$', 'CA'),
    (block('CuInSe2_CH', VCh[:, iA2], mCh, RCh, SC), rf'(b) CH, $A_2$ ($X_z$), {fCh[iA2]:.1f} cm$^{{-1}}$', 'CH'),
    (block('CuInSe2_CH', VCh[:, iCh], mCh, RCh, SC), rf'(c) CH, $A_1$ ($W$), {fCh[iCh]:.1f} cm$^{{-1}}$', 'CH'),
]
fig, axs = plt.subplots(1, 3, figsize=(7.0, 3.75))
for ax, (atoms, title, ph) in zip(axs, panels):
    draw_block(ax, atoms, None); ax.set_title(title, fontsize=9, color=CELLCOL[ph])
h = [plt.Line2D([], [], ls='', marker='o', ms=7, mfc=COL[s], mec='k', mew=.7, label=s) for s in ('Cu', 'In', 'Se')]
fig.legend(handles=h, loc='lower center', ncol=3, frameon=False, fontsize=9, handletextpad=.2, columnspacing=1.5)
plt.subplots_adjust(left=.01, right=.99, top=.93, bottom=.07, wspace=.04)
triad(fig, [0.905, 0.0, 0.09, 0.16])
for ext in ('pdf', 'png'): fig.savefig(f'manuscript/figures/fig_xw_modes.{ext}', dpi=200)
print('wrote fig_xw_modes')

# ---------------- bond-length picture ----------------
BA = '#8a8a8a'
B_SHORT, B_LONG = '#4d4d4d', '#c4c4c4'          # bond colour: compressed darker, elongated lighter
def pair(ax, p, u, out, L=.068, g=.012, ms=8):
    """two arrowheads along the unit vector u at p: pointing apart (longer) or toward each other (shorter)"""
    for sg in (1, -1):
        a, b = (p + sg*g*u, p + sg*L*u) if out else (p + sg*L*u, p + sg*g*u)
        ax.add_patch(FancyArrowPatch(a, b, arrowstyle='-|>', mutation_scale=ms, lw=1.2, color=B_LONG if out else B_SHORT, shrinkA=0, shrinkB=0, zorder=500))
def bond_arrows(ax, a, b, dd):
    """bond-length change of the bond a-b (projected), drawn beside the bond at 55 % from the anion"""
    u = (b - a)/np.linalg.norm(b - a); n = np.array([-u[1], u[0]])
    pair(ax, a + .55*(b - a) + .065*n, u, dd > 0)

def tetra(ax, cu_dirs, disp, title, col):
    """anion at the centre, four cations at (+-1,+-1,+-1)/4 (even parity); cu_dirs: the two Cu neighbours"""
    nbs = [np.array(v)/4 for v in ((1, 1, 1), (-1, -1, 1), (1, -1, -1), (-1, 1, -1))]
    c0 = np.zeros(3); d = np.array(disp, float)
    items = []
    for v in nbs:
        s = 'Cu' if any(np.allclose(v, np.array(w)/4) for w in cu_dirs) else 'In'
        dd = -(v/np.linalg.norm(v)) @ d                     # change of the bond length (anion moves by d)
        items.append((v, s, dd))
    for v, s, dd in sorted(items, key=lambda x: depth(x[0])):
        ax.plot(*zip(proj(c0), proj(v)), '-', c=B_SHORT if dd < 0 else B_LONG, lw=1.8, zorder=Zo(v/2, -1))
        ax.add_patch(Circle(proj(v), 0.95*RAD[s], fc=COL[s], ec='k', lw=.7, zorder=Zo(v)))
        bond_arrows(ax, proj(c0), proj(v), dd)
    ax.add_patch(Circle(proj(c0), 0.95*RAD['Se'], fc=COL['Se'], ec='k', lw=.7, zorder=Zo(c0)))
    ax.add_patch(FancyArrowPatch(proj(c0), proj(c0 + d), arrowstyle='-|>', mutation_scale=10, lw=1.8, color=ARR,
                                 zorder=Zo(c0) + 80, shrinkA=0, shrinkB=0))
    cu = sum(x[2] for x in items if x[1] == 'Cu'); inn = sum(x[2] for x in items if x[1] == 'In')
    ax.set_title(title, fontsize=8, color=col, linespacing=1.15)
    msg = ('one Cu–Se and one In–Se\nshorter, the other two longer' if abs(cu) < 1e-9 and abs(inn) < 1e-9 else
           f'both Cu–Se {"shorter" if cu < 0 else "longer"},\nboth In–Se {"shorter" if inn < 0 else "longer"}')
    ax.text(0.5, -0.02, msg,
            transform=ax.transAxes, ha='center', va='top', fontsize=7.2)
    ax.set_aspect('equal'); ax.axis('off'); ax.set_xlim(-.42, .42); ax.set_ylim(-.40, .33)
    return cu, inn

# CA: Cu layer above this anion (z > 0); CH: the Cu pair on one side along x (as for the anion at (1/4,1/4,1/8))
CA_CU = [(1, 1, 1), (-1, -1, 1)]
CH_CU = [(-1, -1, 1), (-1, 1, -1)]
# one-column layout (3.4 in): (a) and (b) side by side, (c) centred below
FW, FH, PW, PH = 3.4, 3.95, 1.42, 1.24                        # figure and panel size (in)
fig = plt.figure(figsize=(FW, FH))
Y2 = 0.38 + PH + 0.60
axs = [fig.add_axes([x/FW, y/FH, PW/FW, PH/FH]) for x, y in ((FW/2 - PW - .12, Y2), (FW/2 + .12, Y2), ((FW - PW)/2, 0.38))]
# key: arrowheads beside a bond
kx = fig.add_axes([0.02, 0.06, 0.26, 0.20]); kx.set_xlim(0, 1); kx.set_ylim(0, 1); kx.axis('off')
for y, out, t in ((.72, False, 'bond shorter'), (.32, True, 'bond longer')):
    kx.plot([.04, .36], [y - .13, y - .13], '-', c=B_LONG if out else B_SHORT, lw=1.8)
    pair(kx, np.array([.20, y]), np.array([1., 0]), out, L=.15, g=.025)
    kx.text(.42, y - .06, t, fontsize=7.2, va='center')
triad(fig, [0.74, 0.04, 0.24, 0.21])
r1 = tetra(axs[0], CA_CU, (0, 0, .16), '(a) CA, along $z$\n($X_z$ pattern): $A_1$', CELLCOL['CA'])
r2 = tetra(axs[1], CH_CU, (0, 0, .16), '(b) CH, along $z$\n($X_z$ pattern): $A_2$', CELLCOL['CH'])
r3 = tetra(axs[2], CH_CU, (-.16, 0, 0), '(c) CH, along $x$\n($W$ pattern): $A_1$', CELLCOL['CH'])
print('sum of Cu / In bond-length changes:', [np.round(r, 3) for r in (r1, r2, r3)])
for ext in ('pdf', 'png'): fig.savefig(f'manuscript/figures/fig_xw_bonds.{ext}', dpi=200)
print('wrote fig_xw_bonds')
