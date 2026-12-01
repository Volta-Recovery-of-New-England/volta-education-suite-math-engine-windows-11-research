import glob, re, sys
import os
from fractions import Fraction as F
from math import gcd
from sympy import factorint
RUNS = os.environ.get("RUNS", os.path.join(os.path.dirname(os.path.abspath(__file__)), "runs"))
def fi(n): return {int(p): int(v) for p, v in factorint(n).items()} if n > 1 else {}
def coef(n, p): return n * fi(n).get(p, 0) // p
def g(n):
    r = 0
    for p, v in fi(n).items(): r = gcd(r, n * v // p)
    return r
def S(n): return sum((F(v, p) for p, v in fi(n).items()), F(0))
def lm(a, b):
    c = a + b; R = 1
    for p in fi(a*b*c): R *= p
    ga, gb, gc = g(a), g(b), g(c)
    delta = gcd(gcd(c*ga*gb, b*ga*gc), a*gb*gc) // gcd(gcd(ga, gb), gc)
    nu = F(R*delta, a*b*c)
    sigma = min(S(a*b), F(c, b)*S(a*c), F(c, a)*S(b*c))
    q = nu*c/(R*sigma)
    return -((-q.numerator)//q.denominator), delta
def new(a, b):
    c = a + b; P = sorted(fi(a*b*c))
    lin = [coef(a,p)+coef(b,p)-coef(c,p) for p in P]
    w = [a*coef(b,p)-b*coef(a,p) for p in P]
    g1 = 0
    for v in lin: g1 = gcd(g1, v)
    D = 0
    for i in range(len(P)):
        for j in range(i+1, len(P)): D = gcd(D, lin[i]*w[j]-lin[j]*w[i])
    dexact = D // g1
    # min_t sum |w_p - t lin_p| : convex piecewise linear, minimum at a breakpoint
    cands = [F(w[i], lin[i]) for i in range(len(P)) if lin[i] != 0] or [F(0)]
    L1 = min(sum(abs(F(w[i]) - t*lin[i]) for i in range(len(P))) for t in cands)
    q = F(dexact)/L1
    return -((-q.numerator)//q.denominator), dexact, L1
cert = re.compile(r"(\d+) \+ (\d+) = \d+.*?(?:certified minimal norm|CERTIFIED minimal norm) (\d+)")
certs = {}
for f in glob.glob(os.path.join(RUNS, "r10_6*.out")):
    for line in open(f, encoding="utf-8"):
        m = cert.search(line)
        if m: certs[(int(m[1]), int(m[2]))] = int(m[3])
brk = [(17,7065501679,5224,5243),(1,1665412890624,3301,17375),(1000,34869634163,7070,7071),(343,220947265625,1411,1425),
       (1331,69898898125,912,913),(169,456774975721568,14850,18651),(125,11174240024064,29634,37334),(1,17903468100000,13612,13616),
       (16,1521909221859,7723,7750),(1331,2884423828125,1342,1367)]
viol = 0; better = 0
for (a, b), n in sorted(certs.items(), key=lambda kv: kv[0][0]+kv[0][1]):
    l0, d0 = lm(a, b); l1, d1, _ = new(a, b)
    if l1 > n: viol += 1; print("VIOLATION", a, b, n, l1)
    if l1 > l0: better += 1
    print(f"{a}+{b}: min {n}  LM {l0}  new {l1}  Delta {d0} exact {d1}")
print("certified:", len(certs), "violations:", viol, "strictly better:", better)
print("--- brackets ---")
for a, b, lo, hi in brk:
    l0, d0 = lm(a, b); l1, d1, L1 = new(a, b)
    print(f"{a}+{b}: old [{lo},{hi}]  LM {l0}  new LB {l1}  Delta {d0} exact {d1}")
