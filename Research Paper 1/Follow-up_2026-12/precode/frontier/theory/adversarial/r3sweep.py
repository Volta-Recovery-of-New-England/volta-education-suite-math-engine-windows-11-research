"""Exact M, L*, lambda_1, ||v0|| for omega(abc) = 3 abc triples, by a layer/line method (independent of fam1.py and of
the main pipeline), and sweeps of families (1) and (2) for the ratio M / max(L*, lambda_1) (Theorem S: < 3/2).

Data (Pasten derivations): c_p(n) = n v_p(n) / p, lin_p = c_p(a) + c_p(b) - c_p(c), w_p = a c_p(b) - b c_p(a),
Lambda = {x in Z^3 : lin.x = 0}, W = w.x. Both are scaled to primitive integer vectors (M, L*, lambda_1 do not change).
 - L1 = max of W on {lin.x = 0} cap [-1,1]^3, by exact vertex enumeration;
 - Lambda basis by LLL; Delta = gcd of W on the basis; v0 = (lin x w)/gcd spans Lambda_0 = Lambda cap ker W;
 - layer k (W = k Delta) is the line u_k + Z v0; its minimum sup norm is a 1-D convex piecewise-linear problem,
   solved exactly at the breakpoints; layer k has norm >= k L*, so layers stop once k L* >= best. M = best.
 - lambda_1 = min(M, ||v0||) (Theorem A').
Usage: r3sweep.py check | r3sweep.py fam1 XMAX SHARD NSHARDS | r3sweep.py fam2 XMAX SHARD NSHARDS"""
import sys, math, itertools
from fractions import Fraction as F
from flint import fmpz, fmpz_mat


def factor(n):
    return [(int(p), int(e)) for p, e in fmpz(n).factor()]


def is_prime_power(n):
    if n < 2:
        return None
    f = factor(n)
    return f[0] if len(f) == 1 else None


def data(a, b, c):
    fa, fb, fc = factor(a) if a > 1 else [], factor(b), factor(c)
    ps = sorted({p for p, _ in fa + fb + fc})
    if len(ps) != 3:
        return None
    v = lambda fac, p: dict(fac).get(p, 0)
    cp = lambda n, fac, p: F(n * v(fac, p), p)
    lin = [cp(a, fa, p) + cp(b, fb, p) - cp(c, fc, p) for p in ps]
    w = [a * cp(b, fb, p) - b * cp(a, fa, p) for p in ps]
    return ps, prim(lin), prim(w)


def prim(v):
    den = 1
    for t in v:
        den = math.lcm(den, F(t).denominator)
    iv = [int(t * den) for t in v]
    g = 0
    for t in iv:
        g = math.gcd(g, t)
    return [t // g for t in iv]


def L1_of(lin, w):
    best = F(0)
    for i in range(3):
        if lin[i] == 0:
            continue
        o = [j for j in range(3) if j != i]
        for s in itertools.product((-1, 1), repeat=2):
            xi = F(-(lin[o[0]] * s[0] + lin[o[1]] * s[1]), lin[i])
            if abs(xi) <= 1:
                x = [0, 0, 0]; x[o[0]], x[o[1]], x[i] = s[0], s[1], xi
                best = max(best, abs(sum(wk * xk for wk, xk in zip(w, x))))
    return best


def basis(lin):
    K = 10 ** 30
    L = fmpz_mat([[int(i == j) for j in range(3)] + [K * lin[i]] for i in range(3)]).lll()
    B = [[int(L[i, j]) for j in range(3)] for i in range(3) if int(L[i, 3]) == 0]
    assert len(B) == 2
    return B


def egcd(x, y):
    if y == 0:
        return (abs(x), (1 if x >= 0 else -1), 0)
    g, s, t = egcd(y, x % y)
    return g, t, s - (x // y) * t


def line_min(u, v):
    """min over integer j of max_i |u_i + j v_i| (v != 0): convex in j; check floor/ceil of every breakpoint."""
    cands = set()
    for i in range(3):
        if v[i]:
            for sgn in (1, -1):
                for k in range(3):
                    if v[k] and k != i:
                        # |u_i + j v_i| = |u_k + j v_k|  at  j = -(u_i -+ u_k)/(v_i -+ v_k)
                        den = v[i] - sgn * v[k]
                        if den:
                            q = F(-(u[i] - sgn * u[k]), den)
                            cands.update((math.floor(q), math.ceil(q)))
            q = F(-u[i], v[i]); cands.update((math.floor(q), math.ceil(q)))
    return min(max(abs(u[i] + j * v[i]) for i in range(3)) for j in cands)


def solve(a, b, c, layer_cap=10 ** 6):
    d = data(a, b, c)
    if d is None:
        return None
    ps, lin, w = d
    L1 = L1_of(lin, w)
    (b1, b2) = basis(lin)
    W1 = sum(x * y for x, y in zip(w, b1)); W2 = sum(x * y for x, y in zip(w, b2))
    D, s, t = egcd(W1, W2)
    u = [s * x + t * y for x, y in zip(b1, b2)]           # W(u) = D
    cr = [lin[1] * w[2] - lin[2] * w[1], lin[2] * w[0] - lin[0] * w[2], lin[0] * w[1] - lin[1] * w[0]]
    g = 0
    for x in cr:
        g = math.gcd(g, x)
    v0 = [x // g for x in cr]
    nv0 = max(abs(x) for x in v0)
    Ls = F(D) / L1
    best = None; k = 1
    while best is None or k * Ls < best:
        if k > layer_cap:
            return dict(capped=True, Ls=Ls, ps=ps)
        m = line_min([k * x for x in u], v0)
        if best is None or m < best:
            best = m
        k += 1
    M = best
    lam = min(M, nv0)
    return dict(M=M, Ls=Ls, v0=nv0, lam1=lam, ratio=F(M) / max(Ls, lam), case='ii' if nv0 < M else 'i',
                ps=ps, lin=lin, w=w)


def lagrange(b1, b2):
    """Euclidean Lagrange-Gauss reduction of a rank-2 integer basis (exact)."""
    n = lambda x: sum(t * t for t in x)
    dt = lambda x, y: sum(p * q for p, q in zip(x, y))
    if n(b1) > n(b2):
        b1, b2 = b2, b1
    while True:
        m = round(F(dt(b1, b2), n(b1)))
        b2 = [p - m * q for p, q in zip(b2, b1)]
        if n(b2) >= n(b1):
            return b1, b2
        b1, b2 = b2, b1


def line_min_W(u, v, w):
    """min over integer k of ||u + k v||_sup restricted to W(u + k v) != 0 (convexity: integer minimiser is among
    floor/ceil of the breakpoints; excluding one point, the minimum is at a neighbour)."""
    cands = set()
    for i in range(3):
        if v[i]:
            for k2 in range(3):
                for sgn in (1, -1):
                    den = v[i] - sgn * v[k2]
                    if k2 != i and den:
                        q = F(-(u[i] - sgn * u[k2]), den); cands.update((math.floor(q), math.ceil(q)))
            q = F(-u[i], v[i]); cands.update((math.floor(q), math.ceil(q)))
    cands = {c + d for c in cands for d in (-1, 0, 1)}
    best = None
    for k in cands:
        x = [p + k * q for p, q in zip(u, v)]
        if sum(a * b for a, b in zip(w, x)) != 0:
            m = max(abs(t) for t in x)
            best = m if best is None else min(best, m)
    return best


def solve_fast(a, b, c):
    """M by Lagrange reduction: with b1, b2 Lagrange-reduced, every x with ||x||_sup <= ||b2||_2 has
    ||x||_2 <= sqrt3 ||b2||_2 and its b2-coefficient j satisfies |j| (sqrt3/2) ||b2||_2 <= ||x||_2, so |j| <= 2;
    and M <= min(||b1||_sup if W(b1) != 0, ||b2||_sup) <= ||b2||_2 (W(b1) = 0 forces W(b2) != 0)."""
    d = data(a, b, c)
    if d is None:
        return None
    ps, lin, w = d
    L1 = L1_of(lin, w)
    b1, b2 = lagrange(*basis(lin))
    Wf = lambda x: sum(p * q for p, q in zip(w, x))
    D = math.gcd(Wf(b1), Wf(b2))
    cr = [lin[1] * w[2] - lin[2] * w[1], lin[2] * w[0] - lin[0] * w[2], lin[0] * w[1] - lin[1] * w[0]]
    g = 0
    for x in cr:
        g = math.gcd(g, x)
    nv0 = max(abs(x // g) for x in cr)
    vals = [line_min_W([j * t for t in b2], b1, w) for j in (0, 1, 2)]
    M = min(v for v in vals if v is not None)
    Ls = F(D) / L1
    lam = min(M, nv0)
    return dict(M=M, Ls=Ls, v0=nv0, lam1=lam, ratio=F(M) / max(Ls, lam), case='ii' if nv0 < M else 'i', ps=ps)


def sieve(n):
    s = bytearray([1]) * (n + 1); s[:2] = b"\0\0"
    for i in range(2, int(n ** .5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return s


def prime_powers(n, s):
    out = []
    for p in range(2, n + 1):
        if s[p]:
            q = p
            while q <= n:
                out.append(q); q *= p
    return sorted(out)


STATS = {'ii': 0, 'gt1': 0}


def emit(tag, a, b, c, top):
    r = solve_fast(a, b, c)
    if r is None:
        return 0
    if r.get('capped'):
        print(f"CAPPED\t{tag}\t{a}+{b}={c}", flush=True); return 1
    top.append((r['ratio'], a, b, c, r))
    if len(top) > 4000:
        top.sort(key=lambda t: -t[0]); del top[200:]
    STATS['ii'] += r['case'] == 'ii'
    if r['ratio'] > 1:
        STATS['gt1'] += 1
        print(f"GT1\t{float(r['ratio']):.6f}\t{tag}\t{a}+{b}={c}\tM={r['M']} L*={float(r['Ls']):.4f} "
              f"v0={r['v0']} case {r['case']}", flush=True)
    return 1


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "check":
        import fam1
        n = bad = 0
        for P in prime_powers(20000, sieve(20000)):
            for (bb, cc) in ((P - 1, P), (P, P + 1)):
                if bb < 2:
                    continue
                r1 = fam1.fam1(bb, cc); r2 = solve(1, bb, cc)
                if r1 is None or r2 is None or r1.get('capped') or r2.get('capped'):
                    continue
                n += 1
                if (r1['M'], r1['Ls'], r1['v0']) != (r2['M'], r2['Ls'], r2['v0']):
                    bad += 1; print("MISMATCH", bb, cc, r1, r2)
        print("family 1 vs fam1.py:", n, "triples, mismatches", bad)
        import csv
        va = r"C:\Dev\group1-lab\precode\runs\frontier\q101\va_now.tsv"
        n = bad = 0
        for row in csv.DictReader(open(va), delimiter="\t"):
            if row['r'] == '3':
                a, b = int(row['a']), int(row['b'])
                r = solve(a, b, a + b); n += 1
                ok = r and not r.get('capped') and r['M'] == int(row['M']) and abs(float(r['Ls']) - float(row['Lstar'])) < 1e-5
                if not ok:
                    bad += 1; print("MISMATCH vs pipeline", row['a'], row['b'], row['M'], row['Lstar'], r and r.get('M'))
        print("all r = 3 pipeline rows:", n, "mismatches", bad)
        print("1+2047:", solve(1, 2047, 2048)['ratio'], " Prop G-like sanity 2+7=9:", solve(2, 7, 9))
        sys.exit()
    if mode == "fam1pp":                    # family (1) with P = s^g, g >= 2 (g = 1 has ratio 1 by Prop. F1)
        # usage: fam1pp G2_SMAX G3_SMAX LOG10_PMAX SHARD NSHARDS
        s2, s3, lp, shard, ns = int(float(sys.argv[2])), int(float(sys.argv[3])), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
        Pmax = 10 ** lp
        sv = sieve(max(s2, s3, 10 ** 6))
        top = []; cnt = 0; idx = 0
        for sp in range(2, len(sv)):
            if not sv[sp]:
                continue
            g = 2
            while sp ** g <= Pmax:
                if (g == 2 and sp > s2) or (g == 3 and sp > s3) or (g >= 4 and sp > 10 ** 6):
                    g += 1; continue
                idx += 1
                if idx % ns == shard:
                    P = sp ** g
                    for (bb, cc) in ((P - 1, P), (P, P + 1)):
                        if math.gcd(bb, cc) == 1:
                            other = cc if bb == P else bb
                            if len(factor(other)) == 2:
                                cnt += emit(f"1pp s={sp} g={g}", 1, bb, cc, top)
                g += 1
        top.sort(key=lambda t: -t[0])
        print(f"DONE mode=fam1pp s2<={s2} s3<={s3} P<=1e{lp} shard={shard}/{ns} triples={cnt} case_ii={STATS['ii']} "
              f"ratio_gt_1={STATS['gt1']}", flush=True)
        for ratio, a, b, c, r in top[:40]:
            print(f"TOP\t{float(ratio):.6f}\t{a}+{b}={c}\tM={r['M']} L*={float(r['Ls']):.4f} v0={r['v0']} case {r['case']}")
        sys.exit()
    X, shard, ns = int(float(sys.argv[2])), int(sys.argv[3]), int(sys.argv[4])
    s = sieve(X + 1)
    pp = prime_powers(X + 1, s)
    top = []; cnt = 0
    if mode == "fam1":                      # 1 + b = c, one of b, c a prime power, the other with omega = 2
        for idx, P in enumerate(pp):
            if idx % ns != shard:
                continue
            for (bb, cc) in ((P - 1, P), (P, P + 1)):
                if bb >= 2 and math.gcd(bb, cc) == 1:
                    other = cc if bb == P else bb
                    if len(factor(other)) == 2:
                        cnt += emit("1", 1, bb, cc, top)
    elif mode == "fam2":                    # p^al + q^be = s^ga: one of the three is a power of 2
        pows2 = [1 << k for k in range(1, X.bit_length() + 1) if (1 << k) <= X]
        for idx, P in enumerate(pp):
            if idx % ns != shard or P % 2 == 0:
                continue
            for T in pows2:
                if T < P:                    # 2^k + (P - 2^k) = P  and  (P - 2^k) odd prime power
                    o = P - T
                    if o > 1 and o % 2 and is_prime_power(o) and o != 1:
                        a, b = sorted((T, o)); cnt += emit("2", a, b, P, top)
                elif T > P:                  # P + (T - P) = T
                    o = T - P
                    if o > 1 and is_prime_power(o) and math.gcd(o, P) == 1 and o > P:
                        cnt += emit("2", P, o, T, top)
    top.sort(key=lambda t: -t[0])
    print(f"DONE mode={mode} X={X} shard={shard}/{ns} triples={cnt} case_ii={STATS['ii']} ratio_gt_1={STATS['gt1']}", flush=True)
    for ratio, a, b, c, r in top[:40]:
        print(f"TOP\t{float(ratio):.6f}\t{a}+{b}={c}\tM={r['M']} L*={float(r['Ls']):.4f} v0={r['v0']} case {r['case']}")
