import sys, os, math
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'adversarial'))
from fam2b import hits_for_y, small_primes, factor
from closed import quantities, N1, N2, bound
X = int(sys.argv[1]); kmax = X.bit_length()
for p in small_primes(math.isqrt(X)):
    p = int(p)
    if p == 2: continue
    y = p * p
    while y <= X:
        for k, x, e, trip in hits_for_y(y, X, kmax):
            mem = [tuple(factor(z)[0]) for z in trip]
            q = quantities(mem)
            if N1(q): print(trip, mem, [str(r) for r in q['R']], "t=%.3f c=%.3f bound=%.4f" % (q['t'], q['c'], bound(q)))
        y *= p
