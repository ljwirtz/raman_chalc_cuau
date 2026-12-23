"""Copies of the .fc files with the HSE06 eps_inf replaced by the experimental tensor used in the earlier
.dyn files (ZnSe 5.75, ZnS 5.1, CuInSe2 8.6/8.6/8.7, CuInS2 6.64/6.64/6.59; CH values also for CA).
Born charges and force constants unchanged. Also writes matdyn inputs (outputs tagged .epsexp)."""
import os, re, sys
D = sys.argv[1]; O = os.path.join(D, 'eps_exp')
EPS = {'ZnSe': (5.75, 5.75, 5.75), 'ZnS': (5.1, 5.1, 5.1), 'CuInSe2': (8.6, 8.6, 8.7), 'CuInS2': (6.64, 6.64, 6.59)}
for fn in sorted(f for f in os.listdir(D) if f.endswith('.fc')):
    L = open(os.path.join(D, fn)).read().split('\n'); ntyp, nat = map(int, L[0].split()[:2])
    i = 4 + ntyp + nat                       # line with ' T'
    assert L[i].split() == ['T'] or L[i].split()[0] == 'T', (fn, L[i])
    e = EPS[fn.split('_')[0]]; old = [L[i+1+k].split()[k] for k in range(3)]
    for k in range(3):
        row = ['0.000000000000']*3; row[k] = '%.12f' % e[k]; L[i+1+k] = '  ' + '  '.join('%20s' % x for x in row)
    open(os.path.join(O, fn), 'w').write('\n'.join(L))
    print(f'{fn:16s} eps_inf HSE06 {"/".join("%.3f" % float(x) for x in old)} -> {"/".join(str(x) for x in e)}')
for fn in sorted(f for f in os.listdir(D) if f.startswith('matdyn_') and f.endswith('.in') and f.count('.') == 2):
    s = open(os.path.join(D, fn)).read()
    tag = fn[len('matdyn_'):-3]
    s = s.replace(f"'{tag}.", f"'{tag}.epsexp.")
    open(os.path.join(O, f'matdyn_{tag}.epsexp.in'), 'w').write(s)
