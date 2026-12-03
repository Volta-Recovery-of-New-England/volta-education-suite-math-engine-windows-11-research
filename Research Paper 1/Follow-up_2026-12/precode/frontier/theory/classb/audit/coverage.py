"""Audit: brute-force all class-(b) triples with largest member <= X, compute closed-form terms, and check that every
triple satisfying the WEAK necessary conditions (N1, N2- for all y, N2+ for some y) at delta lies in a job cell of
classb_reduce (prime q with exponent h in [qlo,qhi], k in [klo,khi]).  Usage: coverage.py DELTA X"""
import sys, os, math, importlib
from fractions import Fraction as F
d = sys.argv[1]; X = int(float(sys.argv[2]))
os.environ['CLASSB_DELTA'] = d
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..')); sys.path.insert(0, os.path.join(HERE, '..', '..', 'adversarial'))
import classb_reduce as cr
from closed import quantities
from flint import fmpz
D = F(d); GAM = D / (1 - D); TAU = 1 / (F(1, 2) + D)
cr.B1(); cr.B2(); cr.B3()
cells = {}
for tag, h, qlo, qhi, klo, khi in cr.JOBS:
    cells.setdefault(h, []).append((qlo, qhi, klo, khi, tag))
def covered(q, h, k):
    return [t for (a, b, c, e, t) in cells.get(h, []) if a <= q <= b and c <= k <= e]
def opp(x):
    return cr.odd_prime_power(x)
# all odd prime powers q^h, h>=2, <= X
r = math.isqrt(X)
ps = cr.primes_in(3, r)
n = weak = strong = 0; miss = []
seen = set()
for q in ps:
    y = q * q; h = 2
    while y <= X:
        k = 1
        while (1 << k) <= 2 * X:
            T = 1 << k
            for x, trip in ((y + T, (y, T, y + T)), (y - T, (y - T, T, y)), (T - y, (T - y, y, T))):
                if x < 3 or max(trip) > X: continue
                pp = opp(x)
                if pp is None or pp[0] == q: continue
                exps = (k, h, pp[1])
                if sum(z == 1 for z in exps) > 1: continue
                key = tuple(sorted(trip))
                if key in seen: continue
                seen.add(key); n += 1
                mem = [(2, k), (q, h), pp]
                Q = quantities(mem)
                terms, c = Q['terms'], Q['c']
                Rs = sorted(Q['R'], reverse=True)
                w = Rs[1] >= GAM * Rs[0] and min(terms) >= 2 * D and min(terms) <= TAU
                s = c >= D and D / c <= Q['t'] <= 1 / (1 + D - c)
                weak += w; strong += s
                if w:
                    cov = covered(q, h, k) + covered(pp[0], pp[1], k)
                    if not cov:
                        miss.append((key, mem, float(Q['t']), float(c)))
            k += 1
        y *= q; h += 1
print(f"delta={d} X={X}: class-(b) triples {n}, weak-necessary {weak}, strong {strong}, NOT COVERED {len(miss)}")
for m in miss[:30]: print("MISS", m)
