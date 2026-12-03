"""Numerical test of the refined case-(ii) bound (A''):
   in case (ii), M <= L* + s1*s2/(s1+s2), s1 >= s2 the two largest |v0_l| (sup-norm coordinates of v0).
Enumerates every coprime a<b, a+b=c<=X with omega(abc)=3, solves exactly (r3sweep.solve_fast) and checks.
Usage: check_A2.py X"""
import sys, os, math
from fractions import Fraction as F
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'adversarial'))
from r3sweep import solve_fast, data  # noqa

def v0vec(lin, w):
    cr = [lin[1]*w[2]-lin[2]*w[1], lin[2]*w[0]-lin[0]*w[2], lin[0]*w[1]-lin[1]*w[0]]
    g = 0
    for x in cr: g = math.gcd(g, x)
    return [abs(x // g) for x in cr]

X = int(sys.argv[1])
om = np.zeros(X + 1, dtype=np.int8)
for p in range(2, X + 1):
    if om[p] == 0:
        om[p::p] += 1
n = ii = viol = 0; worst = None; tight = 0
for c in range(3, X + 1):
    for a in range(1, (c + 1) // 2):
        b = c - a
        if om[a] + om[b] + om[c] != 3 or math.gcd(a, b) != 1:
            continue
        s = solve_fast(a, b, c)
        if s is None: continue
        n += 1
        if s['case'] != 'ii': continue
        ii += 1
        ps, lin, w = data(a, b, c)
        v = sorted(v0vec(lin, w), reverse=True)
        bound = s['Ls'] + F(v[0] * v[1], v[0] + v[1])
        slack = bound - s['M']
        if slack < 0: viol += 1; print("VIOL", a, b, c, s['M'], s['Ls'], v, flush=True)
        if slack == 0: tight += 1
        rel = F(s['M'] - s['Ls'], 1) / (F(v[0]*v[1], v[0]+v[1]))
        if worst is None or rel > worst[0]: worst = (rel, a, b, c, s['M'], s['Ls'], v, s['ratio'])
print(f"X={X} triples={n} caseii={ii} viol={viol} tight={tight} worst_rel={float(worst[0]) if worst else None} {worst}")
