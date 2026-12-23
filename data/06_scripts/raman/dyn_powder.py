"""Powder Raman spectra straight from a QE-style .dyn file (Gamma dynamical matrix, eps_inf, Born charges,
Raman tensors dchi/du), with the same conventions as powder_nac/powder_lib.py: backscattering average over the
direction of q, e_i and e_s perpendicular to q (parallel + crossed), with (nac) or without (to) the non-analytic term,
Bose factor at 300 K, Lorentzians of 4 cm-1 FWHM, per atom.

usage: dyn_powder.py file.dyn out_prefix [eps_scale]   writes out_prefix_{nac,to}.dat and prints the Gamma modes"""
import sys, re, numpy as np
BOHR = 0.529177210903; AMU_RY = 911.44424310865; RY_CM = 109737.31568; KT = 0.695034800*300

def parse(fn):
    L = open(fn).read().splitlines()
    h = L[2].split(); ntyp, nat, ibrav = int(h[0]), int(h[1]), int(h[2]); cd = list(map(float, h[3:9]))
    i = 3
    if ibrav == 0: A = np.array([list(map(float, L[4+k].split())) for k in range(3)]); i = 7
    elif ibrav == 6: A = np.diag([1.0, 1.0, cd[2]])
    else: raise SystemExit('ibrav %d' % ibrav)
    names, mass = [], []
    for k in range(ntyp):
        m = re.match(r"\s*\d+\s+'(\w+)\s*'\s+(\S+)", L[i+k]); names.append(m.group(1)); mass.append(float(m.group(2))/AMU_RY)
    i += ntyp; ty = []
    for k in range(nat): ty.append(int(L[i+k].split()[1]) - 1)
    F = np.zeros((3*nat, 3*nat))
    j = next(k for k, l in enumerate(L) if 'Dynamical  Matrix in cartesian axes' in l) + 4
    for _ in range(nat*nat):
        a, b = map(int, L[j].split())
        for r in range(3):
            v = list(map(float, L[j+1+r].split())); F[3*(a-1)+r, 3*(b-1):3*b] = v[0::2]
        j += 4
    j = next(k for k, l in enumerate(L) if 'Dielectric Tensor' in l) + 2
    eps = np.array([list(map(float, L[j+r].split())) for r in range(3)])
    j = next(k for k, l in enumerate(L) if 'Effective Charges E-U' in l) + 1
    Z = np.zeros((nat, 3, 3))
    while 'Raman tensor' not in L[j]:
        m = re.match(r"\s*atom #\s+(\d+)", L[j])
        if m:
            a = int(m.group(1)) - 1; Z[a] = [list(map(float, L[j+1+r].split())) for r in range(3)]; j += 4
        else: j += 1
    R = np.zeros((3*nat, 3, 3))
    j = next(k for k, l in enumerate(L) if 'Raman tensor (A^2)' in l) + 1
    while j < len(L) and 'Diagonalizing' not in L[j]:
        m = re.match(r"\s*atom #\s+(\d+)\s+pol\.\s+(\d+)", L[j])
        if m:
            a, p = int(m.group(1))-1, int(m.group(2))-1
            R[3*a+p] = [list(map(float, L[j+1+r].split())) for r in range(3)]; j += 4
        else: j += 1
    vol = abs(np.linalg.det(cd[0]*A))             # bohr^3
    return dict(nat=nat, names=names, m=np.repeat([mass[t] for t in ty], 3), ty=ty, F=F, eps=eps, Z=Z, R=R, vol=vol)

def asr(F):
    n = F.shape[0]; N = n//3; F = F.copy()
    for a in range(N):
        for x in range(3):
            for y in range(3): F[3*a+x, 3*a+y] -= sum(F[3*a+x, 3*b+y] for b in range(N))
    return 0.5*(F+F.T)

def fib(n):
    ga = np.pi*(3 - np.sqrt(5)); out = []
    for i in range(n):
        z = (i + 0.5)/n*2 - 1; r = np.sqrt(1 - z*z); out.append(np.array([r*np.cos(i*ga), r*np.sin(i*ga), z]))
    return out
def perp(q):
    t = np.array([0, 0, 1.]) if abs(q[2]) < 0.9 else np.array([1., 0, 0])
    a = np.cross(q, t); a /= np.linalg.norm(a); return a, np.cross(q, a)

def lines(d, nac, nq):
    n = 3*d['nat']; m = d['m']; F = asr(d['F'])
    out = []
    for q in fib(nq):
        Fn = F + (8*np.pi/d['vol']/(q@d['eps']@q))*np.outer(*(2*[np.einsum('a,sab->sb', q, d['Z']).ravel()])) if nac else F
        w2, V = np.linalg.eigh(Fn/np.sqrt(np.outer(m, m))/AMU_RY*RY_CM**2)
        a, b = perp(q)
        for k in range(3, n):
            f = np.sqrt(max(w2[k], 0)); A = np.einsum('c,cij->ij', V[:, k]/np.sqrt(m), d['R'])
            I = 0.5*sum((e1 @ A @ e2)**2 for e1 in (a, b) for e2 in (a, b))
            out.append((f, I/(1 - np.exp(-f/KT))/f/nq))
    return np.array(out)

def spec(L, xs, fwhm=4.0):
    g = fwhm/2; return sum(I*g*g/((xs - f)**2 + g*g) for f, I in L)

if __name__ == '__main__':
    fn, pre = sys.argv[1], sys.argv[2]; sc = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
    d = parse(fn); d['eps'] = d['eps']*sc
    xs = np.arange(0, 420.01, 0.25)
    for mode, nq in (('nac', 1200), ('to', 20)):
        y = spec(lines(d, mode == 'nac', nq), xs)/d['nat']
        np.savetxt(f'{pre}_{mode}.dat', np.column_stack([xs, y]), fmt='%.4f %.8e')
    print(pre, 'eps', np.round(np.diag(d['eps']), 3))
