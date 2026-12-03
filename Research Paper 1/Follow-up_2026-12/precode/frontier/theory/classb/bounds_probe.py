"""Probe: per-branch maximal largest member allowed by the class-(b) reduction inequalities (exact rationals)."""
import math
from fractions import Fraction as F
D = F(115, 704); G = F(115, 589)
def lcm(*a):
    r = 1
    for x in a: r = r * x // math.gcd(r, x)
    return r
def iroot_le(X, n):  # largest integer m >= 0 with m^n <= X (X Fraction)
    if X < 1: return 0
    m = int(float(X) ** (1.0 / n)) + 2
    while F(m) ** n > X: m -= 1
    return m
# B3a
best = (0,)
for e in range(2, 61):
    for f in range(2, 61):
        for k in range(2, 400):
            Kb = lcm(k, e, f) ** 2 * lcm(e, f)
            Rm = F(2) / (k * G)
            Nb = Kb * Rm ** 3 / D
            if 3 > e * Rm or 3 > f * Rm: continue        # p <= e Rmax, s <= f Rmax
            if 2 ** k > Nb or 3 ** e > Nb or 3 ** f > Nb: continue
            if Nb > best[0]: best = (Nb, k, e, f)
print("B3a max N bound", float(best[0]), best[1:])
# B3b(i): 2^k among the two largest; R_p >= R_s >= max(G R_p, 2/k)
best = (0,); cnt = 0
for k in range(2, 260):
    for e in range(2, int((k + 1) / math.log2(3)) + 1):
        for f in range(2, int((k + 1) / math.log2(3)) + 1):
            if e == 2 and f == 2: continue
            Kb = lcm(k, e, f) ** 2 * lcm(e, f)
            pm = iroot_le(4 * Kb / (e * e * k * D), e - 2) if e >= 3 else None
            sm = iroot_le(4 * Kb / (G * G * f * f * k * D), f - 2) if f >= 3 else None
            if pm is None: pm = int(2 * F(sm, f) / G)
            if sm is None: sm = int(2 * F(pm, e))
            if pm < 3 or sm < 3: continue
            Rp = F(pm, e)
            if 2 ** k > 2 * Kb * Rp * Rp / (k * D): continue
            cnt += 1
            if 2 ** (k + 1) > best[0]: best = (2 ** (k + 1), k, e, f, pm, sm)
print("B3b(i) feasible (k,e,f)", cnt, "max largest member <=", best[0], "=2^%d" % (best[1] + 1), best[1:])
