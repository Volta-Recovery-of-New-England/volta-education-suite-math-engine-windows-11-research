"""Adversarial self-test of classb_reduce.py: with a SMALLER delta' (so real triples pass the necessary conditions),
every class-(b) triple with c <= X whose A'' bound is >= 1 + delta' must be among the triples the reduction enumerates.
Usage: selftest.py DELTA X"""
import sys, os, math, subprocess
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'adversarial')); sys.path.insert(0, HERE)
from fam2b import hits_for_y, small_primes, factor
from closed import quantities, bound
d = F(sys.argv[1]); X = int(float(sys.argv[2]))
want = set(); n = 0
for p in small_primes(math.isqrt(X)):
    p = int(p)
    if p == 2: continue
    y = p * p
    while y <= X:
        for k, x, e, trip in hits_for_y(y, X, X.bit_length()):
            n += 1
            if bound(quantities([tuple(factor(z)[0]) for z in trip])) >= 1 + d:
                want.add(tuple(trip))
        y *= p
env = dict(os.environ, CLASSB_DELTA=str(d))
out = subprocess.run([sys.executable, os.path.join(HERE, 'classb_reduce.py'), 'run'], env=env, capture_output=True, text=True).stdout
got = set()
for line in out.splitlines():
    if line.startswith('TRIPLE'):
        ab, c = line.split('\t')[1].split('=')
        a, b = ab.split('+'); got.add((int(a), int(b), int(c)))
    elif not line.startswith('TRIPLE'):
        print(line)
print(f"SELFTEST delta'={d} X={X}: class-(b) triples scanned {n}, with A''-bound >= 1+delta' {len(want)}, "
      f"enumerated by reduction {len(got)}, missed {sorted(want - got)}")
print("PASS" if want <= got else "FAIL")
