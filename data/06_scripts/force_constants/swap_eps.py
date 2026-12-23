"""Replace eps_inf in a QE force-constant file *consistently*.

The real-space IFCs C_SR(R) in a q2r-type .fc file are short-range: the dipole-dipole part D_dip(q; Z*, eps)
was subtracted with the eps in the file, and matdyn adds it back with the eps it reads. Changing only eps
therefore changes the frequencies everywhere. Here the short-range part is corrected so that the full
dynamical matrices on the q grid of the file stay exactly as computed:

    C_SR_new(m) = C_SR_old(m) + 1/N sum_q [D_dip(q; eps_old) - D_dip(q; eps_new)] exp(+2 pi i q.m)

D_dip on the grid is computed with matdyn.x itself (fldyn) from copies of the file with all short-range IFCs
set to zero, so the conventions are matdyn's. Gamma is evaluated in a separate one-point run so that no
non-analytic term is added. Check: the full matrices of old and new file agree on the whole grid.

usage: swap_eps.py in.fc out.fc exx eyy ezz
"""
import sys, os, re, subprocess, tempfile, numpy as np
MATDYN = 'matdyn.x'   # Quantum ESPRESSO, in the PATH

def read_fc(fn):
    L = open(fn).read().split('\n')
    ntyp, nat = map(int, L[0].split()[:2]); ibrav = int(L[0].split()[2])
    i = 1 + (3 if ibrav == 0 else 0) + ntyp + nat
    assert L[i].split()[0] == 'T'
    eps_line = i + 1; i += 4 + nat*4                       # eps (3 lines) + Z* blocks (header + 3 lines each)
    nr = list(map(int, L[i].split())); assert len(nr) == 3
    head = L[:i+1]; N = nr[0]*nr[1]*nr[2]
    C = np.zeros((3, 3, nat, nat, nr[0], nr[1], nr[2])); j = i + 1
    while j < len(L) and L[j].strip():
        a, b, na, nb = map(int, L[j].split())
        for k in range(N):
            s = L[j+1+k].split(); m = [int(x)-1 for x in s[:3]]
            C[a-1, b-1, na-1, nb-1, m[0], m[1], m[2]] = float(s[3])
        j += 1 + N
    return dict(head=head, eps_line=eps_line, nat=nat, nr=nr, C=C)

def write_fc(d, fn, C, eps=None):
    head = list(d['head'])
    if eps is not None:
        for k in range(3):
            row = ['0.000000000000']*3; row[k] = '%.12f' % eps[k]
            head[d['eps_line']+k] = '  ' + '  '.join('%20s' % x for x in row)
    out = head[:]; nat = d['nat']; nr = d['nr']
    for a in range(3):
        for b in range(3):
            for na in range(nat):
                for nb in range(nat):
                    out.append('%4d%4d%4d%4d' % (a+1, b+1, na+1, nb+1))
                    for m3 in range(nr[2]):
                        for m2 in range(nr[1]):
                            for m1 in range(nr[0]):
                                out.append('%4d%4d%4d %19.11E' % (m1+1, m2+1, m3+1, C[a, b, na, nb, m1, m2, m3]))
    open(fn, 'w').write('\n'.join(out) + '\n')

def read_eps(d):
    return [float(d['head'][d['eps_line']+k].split()[k]) for k in range(3)]

def run_matdyn(fc, qs, wd, tag, nat):
    """full (non-mass-weighted) dynamical matrices at crystal q points, via fldyn; one point per run at Gamma"""
    out = {}
    groups = [[q] for q in qs if not any(q)] + [[q for q in qs if any(q)]]
    for gi, grp in enumerate(groups):
        if not grp: continue
        fd = f'{tag}_{gi}.dyn'
        inp = (f" &input\n  asr='no', flfrc='{os.path.basename(fc)}', flfrq='{tag}_{gi}.freq', fldyn='{fd}',\n"
               f"  flvec='{tag}_{gi}.modes', q_in_cryst_coord=.true.\n /\n{len(grp)}\n" +
               ''.join('%16.12f %16.12f %16.12f\n' % tuple(q) for q in grp))
        r = subprocess.run([MATDYN], input=inp, capture_output=True, text=True, cwd=wd)
        assert r.returncode == 0, r.stdout[-2000:]
        t = open(os.path.join(wd, fd)).read()
        blocks = t.split('Dynamical  Matrix in cartesian axes')[1:]
        assert len(blocks) == len(grp), (len(blocks), len(grp))
        for q, blk in zip(grp, blocks):
            lines = [l for l in blk.split('\n') if l.strip()][1:1+4*nat*nat]     # skip eps/Z* written at Gamma
            D = np.zeros((3*nat, 3*nat), complex)
            for p in range(nat*nat):
                na, nb = map(int, lines[4*p].split()[:2])
                for r_ in range(3):
                    v = list(map(float, lines[4*p+1+r_].split()[:6]))
                    D[3*(na-1)+r_, 3*(nb-1):3*nb] = np.array(v[0::2]) + 1j*np.array(v[1::2])
            out[tuple(q)] = D
    return out

def main(fin, fout, eps_new):
    d = read_fc(fin); nat, nr, C = d['nat'], d['nr'], d['C']; eps_old = read_eps(d)
    qs = [(i/nr[0], j/nr[1], k/nr[2]) for i in range(nr[0]) for j in range(nr[1]) for k in range(nr[2])]
    wd = tempfile.mkdtemp(prefix='swapeps_')
    Z = np.zeros_like(C)
    write_fc(d, os.path.join(wd, 'zero_old.fc'), Z, eps_old)
    write_fc(d, os.path.join(wd, 'zero_new.fc'), Z, eps_new)
    Do = run_matdyn(os.path.join(wd, 'zero_old.fc'), qs, wd, 'zo', nat)
    Dn = run_matdyn(os.path.join(wd, 'zero_new.fc'), qs, wd, 'zn', nat)
    dC = np.zeros_like(C, dtype=complex); N = len(qs)
    m = np.array(np.meshgrid(*[np.arange(n) for n in nr], indexing='ij'))          # (3, nr1, nr2, nr3)
    for q in qs:
        dD = (Do[q] - Dn[q]).reshape(nat, 3, nat, 3).transpose(1, 3, 0, 2)          # (a, b, na, nb)
        ph = np.exp(2j*np.pi*np.tensordot(np.array(q), m, axes=1))                  # (nr1, nr2, nr3)
        dC += dD[..., None, None, None]*ph/N
    print(f'  imaginary part of the correction: {np.abs(dC.imag).max():.2e} (max real part {np.abs(dC.real).max():.2e})')
    Cn = C + dC.real
    write_fc(d, fout, Cn, eps_new)
    # check: full matrices of old and new file on the grid
    write_fc(d, os.path.join(wd, 'old.fc'), C)                                       # same content as fin
    Fo = run_matdyn(os.path.join(wd, 'old.fc'), qs, wd, 'fo', nat)
    os.system(f'cp {fout} {wd}/new.fc')
    Fn = run_matdyn(os.path.join(wd, 'new.fc'), qs, wd, 'fn', nat)
    dev = max(np.abs(Fo[q]-Fn[q]).max() for q in qs); ref = max(np.abs(Fo[q]).max() for q in qs)
    print(f'  {os.path.basename(fin)}: eps {eps_old} -> {eps_new}; grid {nr}; max |D_new - D_old| on grid = {dev:.2e} (max |D| {ref:.2e})')
    assert dev < 1e-6*ref

if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], [float(x) for x in sys.argv[3:6]])
