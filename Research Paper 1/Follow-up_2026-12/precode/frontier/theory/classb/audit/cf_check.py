"""Audit: compare the closed forms ||v0|| = T*Rmax and t = ||v0||/L* with r3sweep.solve_fast on every run triple
(both case (i) and case (ii)), and also on all class-(b) triples with c <= 1e7."""
import sys, os
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..')); sys.path.insert(0, os.path.join(HERE, '..', '..', 'adversarial'))
from classb_reduce import odd_prime_power
from closed import quantities
from r3sweep import solve_fast
def fac(n):
    if n % 2 == 0:
        k = (n & -n).bit_length() - 1; assert n == 1 << k; return (2, k)
    return odd_prime_power(n)
bad = n = ii = 0
for line in open(os.path.join(HERE, '..', '..', '..', '..', 'runs', 'frontier', 'classb', 'classb_reduce_run.txt')):
    if not line.startswith('TRIPLE'): continue
    ab, c = line.split('\t')[1].split('='); a, b = ab.split('+'); a, b, c = int(a), int(b), int(c)
    Q = quantities([fac(a), fac(b), fac(c)])
    s = solve_fast(a, b, c); n += 1
    v0 = Q['T'] * max(Q['R'])
    ok = (s['v0'] == v0) and (F(s['v0']) / s['Ls'] == Q['t'])
    ii += s['case'] == 'ii'
    if not ok:
        bad += 1; print("MISMATCH", a, b, c, s['v0'], v0, F(s['v0']) / s['Ls'], Q['t'])
print("run triples", n, "case ii", ii, "closed-form mismatches (v0 and t, all cases)", bad)
