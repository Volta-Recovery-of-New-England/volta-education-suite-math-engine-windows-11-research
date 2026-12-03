"""class (b) up to X via fam2b enumeration, closed forms only: how many satisfy N1, N2, both; max A'' bound."""
import sys, os, math
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'adversarial'))
from fam2b import hits_for_y, small_primes, factor
from closed import quantities, N1, N2, bound, DELTA
X = int(sys.argv[1]); kmax = X.bit_length()
n = n1 = n2 = both = 0; best = (0,)
for p in small_primes(math.isqrt(X)):
    p = int(p)
    if p == 2: continue
    y = p * p
    while y <= X:
        for k, x, e, trip in hits_for_y(y, X, kmax):
            mem = [tuple(factor(z)[0]) for z in trip]
            q = quantities(mem); n += 1
            a1, a2 = N1(q), N2(q); n1 += a1; n2 += a2; both += a1 and a2
            b = bound(q)
            if a1 and a2: print("BOTH", trip, float(q['t']), float(q['c']), float(b))
            if b > best[0]: best = (b, trip, float(q['t']), float(q['c']))
        y *= p
print(f"X={X} n={n} N1={n1} N2={n2} both={both} max_bound={float(best[0])} {best}")
