"""Audit: recompute the A'' bound max(1, min(1/t+c, 1+ct)) EXACTLY for every TRIPLE line of the run (no solver)."""
import sys, os
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..')); sys.path.insert(0, os.path.join(HERE, '..', '..', 'adversarial'))
from classb_reduce import odd_prime_power
from closed import quantities, bound
D = F(115, 704)
def fac(n):
    if n % 2 == 0:
        k = (n & -n).bit_length() - 1
        assert n == 1 << k; return (2, k)
    r = odd_prime_power(n); assert r; return r
mx, n, cls = F(0), 0, {}
for line in open(os.path.join(HERE, '..', '..', '..', '..', 'runs', 'frontier', 'classb', 'classb_reduce_run.txt')):
    if not line.startswith('TRIPLE'): continue
    ab, c = line.split('\t')[1].split('='); a, b = ab.split('+'); a, b, c = int(a), int(b), int(c)
    assert a + b == c
    mem = [fac(a), fac(b), fac(c)]
    bd = bound(quantities(mem)); n += 1
    if bd > mx: mx, arg = bd, (a, b, c)
    cls[line.split('\t')[2]] = max(cls.get(line.split('\t')[2], F(0)), bd)
print("triples", n, "max exact A''-bound", mx, float(mx), "at", arg, " < 819/704:", mx < 1 + D)
print({k: round(float(v), 6) for k, v in cls.items()})
