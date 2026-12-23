"""Write matdyn input files (same flags as the sample matdyn.in) for all .fc files.
Paths (SeeK-path / HPKOT labels): CH (tI2, c>a): G-X-P-N-G-M; CA (tP1): G-X-M-G-Z;
primitive ZB (cF2): G-X-U|K-G-L-W-X. Coordinates are taken from SeeK-path in Cartesian form
and converted to crystal coordinates of each file's own reciprocal lattice."""
import sys, os, numpy as np, seekpath
D = sys.argv[1]
PATH = {'CH': ['GAMMA', 'X', 'P', 'N', 'GAMMA', 'M'], 'Au': ['GAMMA', 'X', 'M', 'GAMMA', 'Z'],
        'prim': ['GAMMA', 'X', 'U', '|', 'K', 'GAMMA', 'L', 'W', 'X']}
NPT = 100
def read_fc(fn):
    L = open(fn).read().splitlines(); h = L[0].split(); ntyp, nat, ibrav, alat = int(h[0]), int(h[1]), int(h[2]), float(h[3])
    assert ibrav == 0
    A = np.array([list(map(float, L[1+i].split())) for i in range(3)])*alat
    i = 4+ntyp; ty, pos = [], []
    for k in range(nat):
        s = L[i+k].split(); ty.append(int(s[1])); pos.append(list(map(float, s[2:5])))
    return alat, A, ty, np.array(pos)*alat
summary = []
# ZnS/ZnSe in the CH and CA cells are exactly cubic, so SeeK-path would return fcc labels for them.
# The tetragonal points used here (G, X, P, N, M for tI2; G, X, M, Z for tP1) have crystal coordinates
# that do not depend on c/a, so the parent supercells get the coordinates of the CuInX2 file of the same cell.
def order(f):
    return (0 if f.startswith('Cu') else 1, f)
for fn in sorted((f for f in os.listdir(D) if f.endswith('.fc')), key=order):
    name = fn[:-3]; cell = name.split('_')[1]
    src = fn if (fn.startswith('Cu') or cell == 'prim') else 'CuIn' + name.split('_')[0][2:] + '2_' + cell + '.fc'
    alat, A, ty, pos = read_fc(os.path.join(D, src))
    frac = pos @ np.linalg.inv(A)
    r = seekpath.get_path((A, frac, ty), with_time_reversal=True)
    Bs = 2*np.pi*np.linalg.inv(r['primitive_lattice']).T          # std reciprocal (rows)
    rot = np.array(r['rotation_matrix'])                          # std = rot @ input
    lab = []
    for p in PATH[cell]:
        if p == '|': lab.append('|'); continue
        kc = rot.T @ (np.array(r['point_coords'][p]) @ Bs)        # Cartesian, input frame
        c = A @ kc/(2*np.pi)                                     # crystal coords of the file's reciprocal lattice
        lab.append((p, c))
    if src != fn:   # check: same cell orientation, lattice vectors parallel
        A2 = read_fc(os.path.join(D, fn))[1]
        assert np.allclose(A2/np.linalg.norm(A2, axis=1)[:, None], A/np.linalg.norm(A, axis=1)[:, None], atol=0.01), fn
    pts = []
    for i, x in enumerate(lab):
        if x == '|': continue
        nxt = lab[i+1] if i+1 < len(lab) else None
        pts.append((x[0], x[1], 0 if (nxt is None or nxt == '|') else NPT))
    tag = ''.join('G' if p[0] == 'GAMMA' else p[0] for p in pts)
    out = f'{name}.{tag}'
    s = (f" &input\n    asr='simple',\n    flfrc='{fn}', flfrq='{out}.freq', q_in_band_form=.true.,\n"
         f"    fleig='{out}.eig', flvec='{out}.modes', q_in_cryst_coord=.true.,\n    eigen_similarity=.true.\n /\n{len(pts)}\n")
    for p, c, n in pts:
        s += f"  {c[0]:14.10f} {c[1]:14.10f} {c[2]:14.10f}  {n:3d}   ! {p}\n"
    open(os.path.join(D, f'matdyn_{out}.in'), 'w').write(s)
    summary.append(f"{fn:18s} {r['bravais_lattice_extended']:5s} (from {src:16s}) {'-'.join('G' if p[0]=='GAMMA' else p[0] for p in pts)}  -> matdyn_{out}.in")
print('\n'.join(summary))
