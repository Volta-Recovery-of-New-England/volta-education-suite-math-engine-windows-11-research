"""R10.6 theory: exact minimal norm M for triples with omega(abc) = 3 (rank-2 additive lattice), no search budget.

For r = 3, Lambda = ker(lin) in Z^3 has rank 2, Lambda_0 = Z v0, and Lambda = Z u + Z v0 with W(u) = Delta.
Every x in Lambda is k u + j v0; ||x||_inf >= |k| L* (slice bound), so
    M = min_{k >= 1, k L* <= best} min_{j in Z} max_i |k u_i + j v0_i|,
and for fixed k the inner function is convex piecewise linear in j, so its integer minimum is at floor/ceil of a
breakpoint (zeros and pairwise crossings), evaluated exactly. lambda_1(Lambda) = min(M, ||v0||).
Also computed (diagnostic, floating point, never used to decide a theorem check):
  t0 = the generic worst-offset bound: least t with  t * len_{v0}( K cap {W = Delta/t} ) >= 1,
       i.e. the best bound obtainable from (K, W, v0) without knowing where the coset u + Z v0 sits.
  Theorem A' bound L* + ||v0||/2 >= t0 always.
Families generated (all coprime triples with omega(abc) = 3 and c <= X):
  (1) a = 1: {b, c} = {P-1, P} or {P, P+1} with P a prime power and the neighbour having exactly 2 prime factors;
  (2) a, b, c all prime powers (> 1): one of them is a power of 2.
"""
import sys, time, csv
from fractions import Fraction as F
from math import gcd, floor, ceil
import numpy as np


def sieve(N):
    spf = np.zeros(N + 1, dtype=np.int32)
    for p in range(2, int(N ** 0.5) + 1):
        if spf[p] == 0:
            blk = spf[p * p::p]
            blk[blk == 0] = p
    idx = np.nonzero(spf == 0)[0]
    spf[idx] = idx
    return spf


def factor(n, spf):
    f = {}
    while n > 1:
        p = int(spf[n]); e = 0
        while n % p == 0:
            n //= p; e += 1
        f[p] = e
    return f


def eg(x, y):
    if y == 0:
        return (x, 1, 0)
    g, s, t = eg(y, x % y)
    return (g, t, s - (x // y) * t)


FAST = True


def nrm(x):
    return max(abs(t) for t in x)


def best_mult(x, y):
    """integer m minimising ||x - m y||_inf (exact: convex piecewise linear in m, check floor/ceil of breakpoints)."""
    cands = set()
    d = len(x)
    for i in range(d):
        if y[i]:
            cands.add((x[i], y[i]))
        for j in range(i + 1, d):
            for sg in (1, -1):
                den = y[i] - sg * y[j]
                if den:
                    cands.add((x[i] - sg * x[j], den))
    best = None
    for num, den in cands:
        if den < 0:
            num, den = -num, -den
        fl = num // den
        for m in (fl, fl + 1):
            v = nrm([p - m * q for p, q in zip(x, y)])
            if best is None or v < best[0]:
                best = (v, m)
    return best[1]


def gauss_M(u, v0):
    """Generalised (any-norm) Gauss reduction of the basis (u, v0) of Lambda; returns (M, slice of the minimiser).
    Kaib-Schnorr: a basis with ||b1|| <= ||b2|| <= ||b2 +- b1|| realises lambda_1, lambda_2 for every norm.
    By Theorem A: M = lambda_1 if b1 is not parallel to v0 (W(b1) != 0), else M = lambda_2 = ||b2||."""
    b1, b2 = list(u), list(v0)
    if nrm(b1) > nrm(b2):
        b1, b2 = b2, b1
    while True:
        m = best_mult(b2, b1)
        b2 = [p - m * q for p, q in zip(b2, b1)]
        if nrm(b2) < nrm(b1):
            b1, b2 = b2, b1
            continue
        break
    assert nrm(b1) <= nrm(b2) <= min(nrm([p + q for p, q in zip(b2, b1)]), nrm([p - q for p, q in zip(b2, b1)]))
    par = lambda x: x[0] * v0[1] - x[1] * v0[0] == 0 and x[0] * v0[2] - x[2] * v0[0] == 0 and x[1] * v0[2] - x[2] * v0[1] == 0
    return (nrm(b1), None) if not par(b1) else (nrm(b2), None)


def analyse(a, b, fa, fb, fc):
    c = a + b
    side = {**{p: 'a' for p in fa}, **{p: 'b' for p in fb}, **{p: 'c' for p in fc}}
    P = sorted(side)
    assert len(P) == 3
    cp = lambda n, f, p: n * f.get(p, 0) // p
    lin = [cp(a, fa, p) + cp(b, fb, p) - cp(c, fc, p) for p in P]
    w = [a * cp(b, fb, p) - b * cp(a, fa, p) for p in P]
    l1, l2, l3 = lin
    g, s, t = eg(abs(l1), abs(l2)); s *= (1 if l1 >= 0 else -1); t *= (1 if l2 >= 0 else -1)
    k1 = [l2 // g, -l1 // g, 0]
    h = gcd(g, abs(l3))
    k2 = [-(l3 // h) * s, -(l3 // h) * t, g // h]
    assert sum(x * y for x, y in zip(lin, k1)) == 0 and sum(x * y for x, y in zip(lin, k2)) == 0
    W = lambda x: sum(p * q for p, q in zip(w, x))
    W1, W2 = W(k1), W(k2)
    D, s1, s2 = eg(abs(W1), abs(W2)); s1 *= (1 if W1 >= 0 else -1); s2 *= (1 if W2 >= 0 else -1)
    u = [s1 * x + s2 * y for x, y in zip(k1, k2)]
    v0 = [(W2 // D) * x - (W1 // D) * y for x, y in zip(k1, k2)]
    assert W(u) == D and W(v0) == 0
    # L1 = max W over K = cube cap P: vertices of the hexagon/parallelogram have two coordinates = +-1
    verts = []
    for i in range(3):
        for j in range(3):
            if i < j:
                kk = 3 - i - j
                for si in (1, -1):
                    for sj in (1, -1):
                        x = [None] * 3; x[i] = F(si); x[j] = F(sj)
                        x[kk] = -(lin[i] * x[i] + lin[j] * x[j]) / F(lin[kk]) if lin[kk] else None
                        if x[kk] is not None and abs(x[kk]) <= 1:
                            verts.append(x)
    L1 = max(W(x) for x in verts)
    zs = max(verts, key=W)
    Ls = F(D) / L1
    nv0 = max(map(abs, v0))
    if FAST:
        M, kbest = gauss_M(u, v0)
        best = M
    # exact M (slow reference method)
    best = best if FAST else None; kbest = kbest if FAST else None
    k = 1
    while not FAST and (best is None or k * Ls <= best):
        cands = set()
        for i in range(3):
            if v0[i]:
                cands.add(F(-k * u[i], v0[i]))
            for j in range(i + 1, 3):
                for sg in (1, -1):
                    den = v0[i] - sg * v0[j]
                    if den:
                        cands.add(F(-k * (u[i] - sg * u[j]), den))
        for q in cands:
            for jj in (q.numerator // q.denominator, -((-q.numerator) // q.denominator)):
                nrm = max(abs(k * u[i] + jj * v0[i]) for i in range(3))
                if best is None or nrm < best:
                    best, kbest = nrm, k
        k += 1
        if k > 10**6:
            raise RuntimeError("k loop")
    M = best
    lam1 = min(M, nv0)
    # generic worst-offset bound t0 (float diagnostic)
    zf = [float(x) for x in zs]; vf = [float(x) for x in v0]; Lf = float(Ls)

    def seglen(sv):  # length in v0-units of {y = sv z* + tau v0 : |y_i| <= 1}
        lo, hi = -1e300, 1e300
        for i in range(3):
            if vf[i] == 0:
                if abs(sv * zf[i]) > 1 + 1e-12:
                    return 0.0
                continue
            a1 = (-1 - sv * zf[i]) / vf[i]; a2 = (1 - sv * zf[i]) / vf[i]
            lo = max(lo, min(a1, a2)); hi = min(hi, max(a1, a2))
        return max(0.0, hi - lo)
    lo_t, hi_t = Lf, Lf + nv0 / 2 + 1
    for _ in range(80):
        mid = (lo_t + hi_t) / 2
        if mid * seglen(Lf / mid) >= 1:
            hi_t = mid
        else:
            lo_t = mid
    t0 = hi_t
    case = 'i' if nv0 > M or (nv0 == M and False) else ('i' if M == lam1 and nv0 >= M else 'ii')
    # case (i): some shortest vector has W != 0  <=>  M <= ||v0||  (then lambda1 = M)
    case = 'i' if M <= nv0 else 'ii'
    return dict(a=a, b=b, c=c, P=P, M=M, k=kbest, Lstar=Ls, v0=nv0, lam1=lam1, t0=t0, case=case,
                ratio=M / max(float(Ls), lam1), Aprime_ok=(M <= Ls + F(nv0, 2)), nverts=len(verts))


def gen(X, spf):
    n = np.arange(len(spf))
    p = np.maximum(spf.astype(np.int64), 1)
    m = n.copy()
    m[0] = 0
    # n is a prime power iff dividing out spf repeatedly gives 1
    rem = n.copy()
    for _ in range(40):
        msk = (rem > 1) & (rem % p == 0)
        rem[msk] //= p[msk]
    ppw = (rem == 1) & (n >= 2)
    seen = set()
    pp = np.nonzero(ppw[: X + 2])[0]
    # family (1): a = 1
    for P in pp:
        P = int(P)
        for (b, c) in ((P - 1, P), (P, P + 1)):
            if b < 2 or c > X:
                continue
            fb, fc = factor(b, spf), factor(c, spf)
            if len(fb) + len(fc) == 3 and (1, b) not in seen:
                seen.add((1, b)); yield 1, b, {}, fb, fc
    # family (2): all prime powers, one a power of 2
    k = 1
    while 2 ** k <= X:
        T = 2 ** k
        # T + Q = c
        Q = pp[(pp % 2 == 1) & (pp + T <= X)]
        okc = ppw[Q + T]
        for q in Q[okc]:
            q = int(q); a, b = min(T, q), max(T, q)
            if (a, b) not in seen:
                seen.add((a, b)); yield a, b, factor(a, spf), factor(b, spf), factor(a + b, spf)
        # a + b = T, a, b odd prime powers
        A = pp[(pp % 2 == 1) & (2 * pp < T)]
        okb = ppw[T - A]
        for a in A[okb]:
            a = int(a); b = T - a
            if gcd(a, b) == 1 and (a, b) not in seen:
                fa, fb = factor(a, spf), factor(b, spf)
                if len(fa) == 1 and len(fb) == 1:
                    seen.add((a, b)); yield a, b, fa, fb, {2: k}
        k += 1


if __name__ == "__main__":
    X = int(sys.argv[1]); out = sys.argv[2]
    if len(sys.argv) > 3 and sys.argv[3] == "slow":
        FAST = False
    t0 = time.time()
    spf = sieve(X + 2)
    cols = ["a", "b", "c", "M", "k", "Lstar", "v0", "lam1", "case", "ratio", "t0", "t0_ratio", "Aprime_ok", "nverts"]
    n = 0; bad = 0
    with open(out, "w", newline="") as fo:
        fo.write("\t".join(cols) + "\n")
        for a, b, fa, fb, fc in gen(X, spf):
            R = analyse(a, b, fa, fb, fc)
            n += 1
            if not R["Aprime_ok"]:
                bad += 1; print("A' VIOLATION", a, b, R)
            mx = max(float(R["Lstar"]), R["lam1"])
            fo.write("\t".join(map(str, [a, b, R["c"], R["M"], R["k"], f"{float(R['Lstar']):.6f}", R["v0"], R["lam1"],
                                         R["case"], f"{R['ratio']:.6f}", f"{R['t0']:.6f}", f"{R['t0'] / mx:.6f}",
                                         R["Aprime_ok"], R["nverts"]])) + "\n")
    print(f"X={X}: {n} triples, {bad} A' violations, {time.time() - t0:.0f}s")
