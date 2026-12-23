"""Powder Raman spectra of CuInSe2 and CuInS2 (CH, CA; HSE06 data of the explorer):
'to'  = no long-range field (polar modes at TO frequencies, q-independent),
'nac' = backscattering average over q with the non-analytic term (LO, TO and mixed modes).
Both use the same polarization average (e_i, e_s perpendicular to q, parallel + crossed), so non-polar lines are identical."""
import json, re, sys
import numpy as np
html = open(sys.argv[1], encoding='utf-8').read()
DATA = {m: (json.loads(re.search(r'const HSD_%s = (\{.*?\});\n' % m, html).group(1)),
            json.loads(re.search(r'const GEO_HS_%s = (\{.*?\});\n' % m, html).group(1))) for m in ('SE', 'S')}
RY_CM = 109737.31568; AMU = 911.44424310865; KT = 0.695034800 * 300

def fib(n):
    ga = np.pi * (3 - np.sqrt(5)); out = []
    for i in range(n):
        z = (i + 0.5) / n * 2 - 1; r = np.sqrt(1 - z * z); out.append(np.array([r*np.cos(i*ga), r*np.sin(i*ga), z]))
    return out
def perp(q):
    t = np.array([0, 0, 1.]) if abs(q[2]) < 0.9 else np.array([1., 0, 0])
    a = np.cross(q, t); a /= np.linalg.norm(a); return a, np.cross(q, a)

def lines(mat, kind, nac, nq=600):
    HSD, GEO = DATA[mat]; D = HSD[kind]; n = D['N']; N = n // 3; E = D['C']
    m = np.repeat([D['mC'][t] for t in D['types']], 3)
    F = np.array(E['F']); R = np.array(E['R']).reshape(n, 3, 3); Zs = np.array(E['Zs']); eps = np.array(E['eps'])
    om_b = abs(np.linalg.det(np.array(GEO[kind]['LC']))) / 0.529177210903**3
    out = []
    for q in fib(nq):
        Fn = F + (8*np.pi/om_b/(q@eps@q)) * np.outer(*(2*[np.einsum('a,sab->sb', q, Zs).ravel()])) if nac else F
        w2, V = np.linalg.eigh(Fn / np.sqrt(np.outer(m, m)) / AMU * RY_CM**2)
        a, b = perp(q)
        for k in range(3, n):
            f = np.sqrt(max(w2[k], 0)); A = np.einsum('c,cij->ij', V[:, k] / np.sqrt(m), R)
            I = 0.5 * sum((e1 @ A @ e2)**2 for e1 in (a, b) for e2 in (a, b))
            out.append((f, I / (1 - np.exp(-f / KT)) / f / nq))
    return np.array(out)

def spec(L, xs, fwhm=4.0):
    g = fwhm / 2; return sum(I * g*g / ((xs - f)**2 + g*g) for f, I in L)

res = {}
for mat, xmax in (('SE', 260), ('S', 360)):
    xs = np.arange(30, xmax + 0.01, 0.25); res[f'{mat}_xs'] = xs
    for kind in ('CH', 'CA'):
        for mode in ('to', 'nac'):
            L = lines(mat, kind, mode == 'nac', nq=600 if mode == 'nac' else 30)
            res[f'{mat}_{kind}_{mode}'] = spec(L, xs); res[f'{mat}_{kind}_{mode}_lines'] = L
        print(mat, kind, 'done', flush=True)
np.savez('powder_to_vs_nac.npz', **res)
