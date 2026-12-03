"""Audit: re-derive the hard-coded loop caps of classb_reduce.py over larger boxes (delta = 115/704).
Log-space prefilter with a 1e-6 relative margin; exact Fraction test only near the threshold."""
import sys, os, math
from fractions import Fraction as F
from mpmath import mp, mpf, log
mp.dps = 50
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..')); sys.path.insert(0, os.path.join(HERE, '..', '..', 'adversarial'))
import classb_reduce as cr
from classb_reduce import lcm, Kb, iroot, iroot_lt
D = F(115, 704); GAM = D / (1 - D); TAU = 1 / (F(1, 2) + D)
d, g = float(D), float(GAM)
P = lambda *a: print(*a, flush=True)
# B1-A box 1000 (log prefilter)
feas = []
for k in range(2, 1000):
    for e in range(3, 1000):
        L = lcm(k, e)
        if k * math.log(2) > math.log(30 / d) + 2 * math.log(L) - math.log(k) + 1e-6: continue
        if e * math.log(3) > math.log(15 / d) + 2 * math.log(L) + 1e-6: continue
        if 2 ** k <= F(30) / D * L ** 2 / k and 3 ** e <= F(15) / D * L ** 2: feas.append((k, e))
P("B1-A box1000: kmax", max(k for k, e in feas), "emax", max(e for k, e in feas), "n", len(feas))
bad = []
for k in range(2, 41):
    eu = int((k + 1) / cr.LOG23) + 1
    for e in range(eu + 1, eu + 40):
        den = 1 - 1 / (e * GAM * 3 ** (e - 1))
        if F(3) ** e <= F(2 ** k) / den: bad.append((k, e))
P("B1-B e-range violations", bad)
cB = (1 + GAM) / (GAM ** 2 * D)
P("B1-B kB last true (k<3000)", max(k for k in range(2, 3000) if F(2) ** k <= (k * cB) ** 3 * 4))
P("B1-B e=2: pB2", max(p for p in range(3, 10000) if p * p <= 2 ** 12 + F(p) / (2 * GAM)))
P("B2a Ecap", max(E for E in range(2, 3000) if 3 ** E <= 8 * F(E ** 4) / D))
c3 = (2 / GAM) ** 3 / D
P("B2b Ecap2", max(E for E in range(2, 3000) if 3 ** E <= F(E ** 4) * c3 + 2))
rows = []
for e in range(2, 400):
    for f in range(e + 1, int(3 * e / g) + 5):
        lb = f * math.log(e / (g * f)) + math.log(1 + 2 / 3 ** min(e, 600))
        if lb < (f - e) * math.log(3) - 1e-6: continue
        brel = F(e) ** f / (GAM * f) ** f * (1 + F(2, 3 ** e))
        pm = iroot(brel, f - e)
        if e >= 4:
            pm = min(pm, iroot(F(lcm(e, f) ** 2) / (D * e ** 3), e - 3))
        if pm >= 3: rows.append((e, f, pm))
P("B2c box e<400: rows", len(rows), "max e", max(r[0] for r in rows), "max f/e*gamma", max(r[1] * g / r[0] for r in rows), "max p", max(r[2] for r in rows))
L3 = log(3, 2); dm, gm = mpf(115) / 704, mpf(115) / 589
P("B3b(i) kc (mp, exact log2 3)", max(k for k in range(2, 1500) if mpf(2) ** (k - 2) <= (2 * k * ((k + 1) / L3) ** 6 / (9 * dm * gm ** 2)) ** 3),
  " code float predicate:", max(k for k in range(2, 1500) if F(2) ** (k - 2) <= (2 * k * F((k + 1) / cr.LOG23) ** 6 / (9 * D * GAM ** 2)) ** 3))
rows = []
for e in range(2, 300):
    for f in range(e + 1, int(4 * e / g) + 5):
        if math.log(2) + f * math.log(e / (g * f)) < (f - e) * math.log(3) - 1e-6: continue
        X = 2 * F(e) ** f / (GAM * f) ** f
        pm = iroot_lt(X, f - e)
        if pm < 3: continue
        if e >= 4:
            kx = int(e * math.log2(pm)) + 2
            pm = min(pm, iroot(F(max(Kb(k, e, f) for k in range(2, kx + 1))) / (D * e ** 3), e - 3))
        if pm >= 3: rows.append((e, f, pm))
P("B3b(ii) box e<300: rows", len(rows), "max e", max(r[0] for r in rows), "max f", max(r[1] for r in rows), "max p", max(r[2] for r in rows))
# B3a analytic: X = max(k,e,f) with 2^X <= Kb r^3/delta <= X^8 (1/gamma)^3/delta
P("B3a analytic: last X with 2^X <= X^8/(gamma^3 delta):", max(X for X in range(2, 500) if F(2) ** X <= F(X) ** 8 / (GAM ** 3 * D)))
