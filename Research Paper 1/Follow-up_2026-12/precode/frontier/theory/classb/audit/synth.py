"""Audit (synthetic superset test at the REAL delta = 115/704).
Tuples (2^k, p^e, s^f), p != s odd primes, k >= 2, DROPPING a+b=c; keep only what B1-A / B3a / B3b(i) / B3b(ii) use:
  largest member < 2 * middle member, at most one exponent 1, e != f (B3) or f = 1 with R_p <= 1 (B1-A).
Keep tuples satisfying N1, N2- (all y), N2+ (some y) with the TRUE K (closed.quantities); assert each lies in a job cell
(p,e,k) or (s,f,k) of classb_reduce.  Float prefilter uses Kb >= K (so it can only keep more)."""
import sys, os, math
import numpy as np
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..')); sys.path.insert(0, os.path.join(HERE, '..', '..', 'adversarial'))
import classb_reduce as cr
from closed import quantities
D = F(115, 704); GAM = D / (1 - D); TAU = 1 / (F(1, 2) + D)
d, g, tau = float(D), float(GAM), float(TAU)
cr.B1(); cr.B2(); cr.B3()
cells = {}
for tag, h, qlo, qhi, klo, khi in cr.JOBS:
    cells.setdefault(h, []).append((qlo, qhi, klo, khi))
cov = lambda q, h, k: any(a <= q <= b and c <= k <= e for a, b, c, e in cells.get(h, []))
B2, B3 = 10 ** 10, 10 ** 16
ps = cr.primes_in(3, 10 ** 5)
pw = []                                   # (value, prime, exp)
for p in ps:
    y, e = p * p, 2
    while y <= (B2 if e == 2 else B3):
        pw.append((y, p, e)); y *= p; e += 1
for p in ps:
    if p <= 2000: pw.append((p, p, 1))
V = np.array([float(v) for v, _, _ in pw]); PR = np.array([p for _, p, _ in pw]); EX = np.array([e for _, _, e in pw])
R = PR / EX
print("prime powers", len(pw), flush=True)
kept = miss = 0; MISS = []
KMAX = 54
for k in range(2, KMAX + 1):
    T2 = float(2 ** k); R1 = 2.0 / k
    for i, (y, p, e) in enumerate(pw):
        Rp = p / e
        if e == 1:
            continue                                   # take the odd member with exponent >= 2 as "p"
        sel = (PR != p) & (EX != e)
        if not sel.any(): continue
        # B1-A only allowed with f = 1 if Rp <= 1 ; B3 needs f >= 2
        sel &= (EX >= 2) | (Rp <= 1.0)
        Vs, Rs, Es, Ps = V[sel], R[sel], EX[sel], PR[sel]
        A = np.stack([np.full_like(Vs, T2), np.full_like(Vs, float(y)), Vs])
        As = np.sort(A, axis=0)
        ok = As[2] < 2 * As[1]
        if not ok.any(): continue
        Rm = np.maximum(np.maximum(R1, Rp), Rs); S = R1 + Rp + Rs
        R2 = S - Rm - np.minimum(np.minimum(R1, Rp), Rs)
        ok &= R2 >= g * Rm * (1 - 1e-12)
        if not ok.any(): continue
        idx = np.nonzero(ok)[0]
        for j in idx:
            f = int(Es[j]); s = int(Ps[j])
            K = float(cr.Kb(k, e, f))
            t1 = K * Rm[j] * R1 * (S[j] - R1) / T2
            t2 = K * Rm[j] * Rp * (S[j] - Rp) / y
            t3 = K * Rm[j] * Rs[j] * (S[j] - Rs[j]) / Vs[j]
            if min(t1, t2, t3) < 2 * d * (1 - 1e-9): continue
            Q = quantities([(2, k), (p, e), (s, f)])
            if not (min(Q['terms']) >= 2 * D and min(Q['terms']) <= TAU): continue
            Rr = sorted(Q['R'], reverse=True)
            if Rr[1] < GAM * Rr[0]: continue
            kept += 1
            if not (cov(p, e, k) or cov(s, f, k)):
                miss += 1; MISS.append((k, p, e, s, f))
    print(f"k={k} kept so far {kept} missed {miss}", flush=True)
print("SYNTH kept", kept, "MISSED", miss, MISS[:50], flush=True)
