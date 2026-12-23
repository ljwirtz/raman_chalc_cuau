"""Extract force constants, dchi/du, masses and positions from the HSE .dyn files
(ZnSe and CuInSe2 in the CH and CA cells) for the explorer's HSE engine, and validate."""
import re, json, sys, numpy as np
D = sys.argv[1]           # qe_style_raman_files directory
OUT = sys.argv[2]
BOHR = 0.529177210903
AMU_RY = 911.44424310865
AI_RY, AI_K, AI_TCM = 109737.31568, 8.3073e5, 8.065610*0.08621738*300

def parse(fn):
    L = open(fn).read().splitlines()
    h = L[2].split(); ntyp, nat, ibrav = int(h[0]), int(h[1]), int(h[2]); cd = list(map(float, h[3:9]))
    i = 3
    if ibrav == 0:
        A = np.array([list(map(float, L[4+k].split())) for k in range(3)]); i = 7
    elif ibrav == 6:
        A = np.diag([1.0, 1.0, cd[2]])
    else: raise SystemExit('ibrav %d' % ibrav)
    names, mass = [], []
    for k in range(ntyp):
        m = re.match(r"\s*\d+\s+'(\w+)\s*'\s+(\S+)", L[i+k]); names.append(m.group(1)); mass.append(float(m.group(2))/AMU_RY)
    i += ntyp
    ty, pos = [], []
    for k in range(nat):
        s = L[i+k].split(); ty.append(int(s[1])-1); pos.append(list(map(float, s[2:5])))
    F = np.zeros((3*nat, 3*nat))
    j = next(k for k, l in enumerate(L) if 'Dynamical  Matrix in cartesian axes' in l) + 4
    for _ in range(nat*nat):
        a, b = map(int, L[j].split()); 
        for r in range(3):
            v = list(map(float, L[j+1+r].split())); F[3*(a-1)+r, 3*(b-1):3*b] = v[0::2]
        j += 4
    R = np.zeros((3*nat, 9))
    j = next(k for k, l in enumerate(L) if 'Raman tensor (A^2)' in l) + 1
    while j < len(L) and 'Diagonalizing' not in L[j]:
        m = re.match(r"\s*atom #\s+(\d+)\s+pol\.\s+(\d+)", L[j])
        if m:
            a, p = int(m.group(1))-1, int(m.group(2))-1
            R[3*a+p] = [float(x) for r in range(3) for x in L[j+1+r].split()]; j += 4
        else: j += 1
    return dict(alat=cd[0], A=A, names=names, mass=mass, ty=ty, pos=np.array(pos), F=F, R=R, nat=nat)

def asr(F):                        # simple ASR: fix the self term so every row sums to zero, then symmetrize
    n = F.shape[0]; N = n//3; F = F.copy()
    for a in range(N):
        for x in range(3):
            for y in range(3):
                F[3*a+x, 3*a+y] -= sum(F[3*a+x, 3*b+y] for b in range(N))
    return 0.5*(F+F.T)

def ramanB(A, B):
    a1, a2 = (A[0]+A[4]+A[8])/3, (B[0]+B[4]+B[8])/3
    b = 0.5*((A[0]-A[4])*(B[0]-B[4])+(A[4]-A[8])*(B[4]-B[8])+(A[8]-A[0])*(B[8]-B[0])+6*(A[1]*B[1]+A[2]*B[2]+A[5]*B[5]))
    return 45*a1*a2+7*b

def evaluate(d, ty, masses):       # same conventions as evaluateAI in the page
    n = 3*d['nat']; m = np.repeat([masses[t] for t in ty], 3)
    Dm = asr(d['F'])/np.sqrt(np.outer(m, m))/AMU_RY*AI_RY**2/1e4
    ev, V = np.linalg.eigh(Dm)
    out = []
    for q in range(3, n):
        f = 100*np.sqrt(max(ev[q], 0)); u = V[:, q]/(np.sqrt(m)*AMU_RY)
        A = (u[:, None]*d['R']).sum(0); bose = AI_TCM/((1-np.exp(-f/AI_TCM))*f)
        out.append((f, AI_K*ramanB(A, A)*bose, AI_K*ramanB(A, A)))
    return out

cells = {'CH': ('ZnSe_CH', 'CuInSe2_CH'), 'CA': ('ZnSe_Au', 'CuInSe2_Au')}
HSD, GEO = {}, {}
for k, (zf, cf) in cells.items():
    Z, C = parse(f'{D}/{zf}.dyn'), parse(f'{D}/{cf}.dyn')
    assert Z['nat'] == C['nat']
    # site types of the 3-species picture [Cu site, In site, Se] from the CuInSe2 file; ZnSe atoms must sit on the same sites
    tyC = C['ty']; tyZ = Z['ty']
    for a in range(C['nat']):
        assert (tyC[a] == 2) == (tyZ[a] == 1), (k, a)
    rel = np.abs(Z['pos']*Z['alat'] - C['pos']*C['alat']).max()*BOHR
    print(f'{k}: {C["nat"]} atoms, max position change ZnSe->CuInSe2 = {rel:.3f} A; ASR row-sum max |sum| Z={np.abs(Z["F"].reshape(-1,C["nat"],3).sum(1)).max():.2e} C={np.abs(C["F"].reshape(-1,C["nat"],3).sum(1)).max():.2e}')
    mZ = [Z['mass'][0], Z['mass'][0], Z['mass'][1]]; mC = C['mass']
    HSD[k] = dict(N=3*C['nat'], types=tyC, mZ=[round(x, 4) for x in mZ], mC=[round(x, 4) for x in mC],
                  Z=dict(F=np.round(asr(Z['F']), 10).tolist(), R=np.round(Z['R'], 6).tolist()),
                  C=dict(F=np.round(asr(C['F']), 10).tolist(), R=np.round(C['R'], 6).tolist()))
    def geo(d):
        L = d['A']*d['alat']*BOHR; P = d['pos']*d['alat']*BOHR
        if k == 'CH': box = [2*L[0][0], 2*L[0][0], 2*L[0][2]]
        else: box = [L[0][0], L[1][1], L[2][2]]
        return np.round(L, 5).tolist(), np.round(P, 5).tolist(), [round(b, 5) for b in box]
    LZ, PZ, BZ = geo(Z); LC, PC, BC = geo(C)
    GEO[k] = dict(LZ=LZ, posZ=PZ, boxZ=BZ, LC=LC, posC=PC, boxC=BC, ty=tyC, o=[0, 0, 0])
    # validation: CuInSe2 end vs dynmat.x .frequs (frequencies, Raman activity ratios), ZnSe end too
    for tag, d, ty, ms, fq in (('CuInSe2', C, tyC, mC, cf), ('ZnSe', Z, tyC, mZ, zf)):
        lv = evaluate(d, ty, ms)
        ref = np.loadtxt(f'{D}/{fq}.frequs')[3:]
        df = max(abs(a[0]-b) for a, b in zip(lv, ref[:, 1]))
        act = np.array([x[2] for x in lv]); ra = ref[:, 4]
        mask = ra > 1e-3*ra.max()
        ratio = act[mask]/ra[mask]
        print(f'   {tag:8s} max |df| vs dynmat.x = {df:.4f} cm-1; activity/dynmat.x ratio spread = {ratio.std()/ratio.mean():.2e} (n={mask.sum()})')
json.dump(dict(HSD=HSD, GEO=GEO), open(OUT, 'w'), separators=(',', ':'))
print('wrote', OUT)
