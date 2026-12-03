"""Stress test of (A'') on random generic planes: lin primitive integer, w integer with w.v0 = 0 for the plane's
v0 not forced -- any w not parallel to lin.  Exact M by brute force over a box (independent of solve_fast).
(A''): if ||v0|| < M then M <= L* + s1 s2/(s1+s2).  Usage: stress_A2.py NTRIALS SEED MAXC"""
import sys, os, math, random, itertools
from fractions import Fraction as F
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'adversarial'))
from r3sweep import L1_of, basis, lagrange, line_min_W  # noqa

def run(n, seed, C):
    rnd = random.Random(seed); ii = viol = done = 0; worst = 0
    while done < n:
        lin = [rnd.randint(-C, C) for _ in range(3)]
        w = [rnd.randint(-C, C) for _ in range(3)]
        g = math.gcd(math.gcd(*lin[:2]), lin[2])
        if g == 0: continue
        lin = [x // g for x in lin]
        cr = [lin[1]*w[2]-lin[2]*w[1], lin[2]*w[0]-lin[0]*w[2], lin[0]*w[1]-lin[1]*w[0]]
        if not any(cr): continue
        gg = 0
        for x in cr: gg = math.gcd(gg, x)
        v0 = [x // gg for x in cr]           # primitive direction of plane-kernel of W
        nv0 = max(map(abs, v0))
        L1 = L1_of(lin, w)
        b1, b2 = lagrange(*basis(lin))
        Wf = lambda x: sum(p * q for p, q in zip(w, x))
        D = abs(math.gcd(Wf(b1), Wf(b2)))
        Ls = F(D) / L1
        # exact M: brute force over box of radius R = bound from A' (M <= L* + ||v0||/2 <= R)
        R = int(Ls + F(nv0, 2)) + 1
        M = None
        for x in itertools.product(range(-R, R + 1), repeat=3):
            if sum(a * b for a, b in zip(lin, x)) == 0 and Wf(x) != 0:
                m = max(map(abs, x))
                if M is None or m < M: M = m
        done += 1
        if not (nv0 < M): continue
        ii += 1
        s = sorted(map(abs, v0), reverse=True)
        bnd = Ls + F(s[0] * s[1], s[0] + s[1])
        if M > bnd: viol += 1; print("VIOL", lin, w, M, Ls, v0, flush=True)
        if s[0]*s[1]: worst = max(worst, (M - Ls) / F(s[0]*s[1], s[0]+s[1]))
    print(f"trials={done} caseii={ii} viol={viol} max (M-L*)/(s1s2/(s1+s2))={float(worst):.4f}")

run(int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]))
