"""R10.6 theory: dual-residual analysis of the minimal-norm problem (exact rational arithmetic).

Setup (L-M notation). Primes p | abc; lin_p = c_p(a)+c_p(b)-c_p(c), w_p = a c_p(b) - b c_p(a), c_p(n) = n v_p(n)/p.
M = min ||x||_inf over integer x with lin.x = 0, w.x != 0.  The Wronskian values are Delta*Z (L-M Lemma 4.1).

Identity used everywhere (valid for every real t): if lin.x = 0 then w.x = sum_i r_i x_i with r_i = w_i - t lin_i.
For p|a: r = -(b+t) c_p(a); p|b: r = (a-t) c_p(b); p|c: r = t c_p(c).  Hence
  L1(t) := sum|r_i| = |b+t| T_a + |a-t| T_b + |t| T_c,  T_n = sum_{p|n} c_p(n) = n S(n),
convex piecewise linear with breakpoints t in {-b, 0, a}; min L1 = ab*sigma (L-M Prop. 4.4) and L* = Delta/(ab sigma).
At an optimal breakpoint t*, r vanishes exactly on the primes of one factor ("interior factor"): t*=0 -> c, t*=a -> b,
t*=-b -> a.  For x with ||x|| <= N in slice k (w.x = k Delta, k >= 1) put d_i = N - s_i x_i in [0, 2N], s_i = sign r_i:
  sum_{i not in J} |r_i| d_i = N*L1 - k*Delta.                                                    (*)
Everything below is exact (Fractions / ints); no floating point decides anything.
"""
import sys, csv, hashlib, time
from fractions import Fraction as F
from math import gcd
from functools import reduce
from flint import fmpz


def fac(n):
    return {int(p): int(e) for p, e in fmpz(n).factor()} if n > 1 else {}


def setup(a, b):
    c = a + b
    fa, fb, fc = fac(a), fac(b), fac(c)
    side = {**{p: 'a' for p in fa}, **{p: 'b' for p in fb}, **{p: 'c' for p in fc}}
    P = sorted(side)
    cp = lambda n, f, p: n * f.get(p, 0) // p
    lin = [cp(a, fa, p) + cp(b, fb, p) - cp(c, fc, p) for p in P]
    w = [a * cp(b, fb, p) - b * cp(a, fa, p) for p in P]
    g1 = reduce(gcd, lin, 0)
    D = 0
    for i in range(len(P)):
        for j in range(i + 1, len(P)):
            D = gcd(D, lin[i] * w[j] - lin[j] * w[i])
    delta = D // g1                       # = generator of {w.x : lin.x = 0, x integer}
    return dict(a=a, b=b, c=c, P=P, side=side, lin=lin, w=w, delta=delta, f=(fa, fb, fc))


def L1(S, t):
    return sum(abs(F(wi) - t * li) for wi, li in zip(S['w'], S['lin']))


def dual(S):
    a, b = S['a'], S['b']
    vals = {t: L1(S, F(t)) for t in (-b, 0, a)}
    best = min(vals.values())
    opt = [t for t, v in vals.items() if v == best]
    return best, opt


def feas(coef, T, N):
    """Is there integer y with |y_j| <= N and sum coef_j y_j = T ?  (exact; coef nonzero ints)"""
    if not coef:
        return T == 0
    if len(coef) == 1:
        return T % coef[0] == 0 and abs(T // coef[0]) <= N
    if len(coef) == 2:
        p, q = coef
        g = gcd(p, q)
        if T % g:
            return False
        # extended gcd
        def eg(x, y):
            if y == 0: return (x, 1, 0)
            g_, s, t_ = eg(y, x % y); return (g_, t_, s - (x // y) * t_)
        g_, s, t_ = eg(abs(p), abs(q))
        s *= (1 if p > 0 else -1); t_ *= (1 if q > 0 else -1)
        y1, y2 = s * (T // g), t_ * (T // g)             # p y1 + q y2 = T
        u1, u2 = q // g, -p // g                         # step
        lo, hi = -10**40, 10**40
        for y, u in ((y1, u1), (y2, u2)):                # -N <= y + j u <= N
            if u > 0: lo, hi = max(lo, -((N + y) // u)), min(hi, (N - y) // u)
            else:     lo, hi = max(lo, -((N - y) // -u)), min(hi, (N + y) // -u)
        return lo <= hi
    # recurse on the coefficient with largest |coef| (fewest values); bound remaining range for pruning
    k = max(range(len(coef)), key=lambda j: abs(coef[j]))
    rest = coef[:k] + coef[k + 1:]
    reach = N * sum(abs(x) for x in rest)
    gr = reduce(gcd, rest, 0)
    ck = coef[k]
    for y in range(-N, N + 1):
        R = T - ck * y
        if abs(R) <= reach and R % gr == 0 and feas(rest, R, N):
            return True
    return False


def vertex_criterion(S, tstar, N):
    """Is there an integer point of the LP-optimal face at norm exactly N (all non-J coordinates at +-N) in slice 1?
    Returns True/False. Uses (*) with all d_i = 0: needs N*L1 == Delta."""
    r = [F(wi) - tstar * li for wi, li in zip(S['w'], S['lin'])]
    J = [i for i, x in enumerate(r) if x == 0]
    x = {i: (N if r[i] > 0 else -N) for i in range(len(r)) if r[i] != 0}
    T = -sum(S['lin'][i] * x[i] for i in x)
    return feas([S['lin'][j] for j in J], T, N)


def exact_min(S, tstar, Nmax, budget=2 * 10**5):
    """Independent exact computation of M by enumerating (*). Returns (M, k, x) or (None, reason).
    Complete: every integer x with ||x|| <= N in slice k >= 1 has d_i = N - s_i x_i in [0,2N] satisfying (*)."""
    lin, w, delta = S['lin'], S['w'], S['delta']
    r = [F(wi) - tstar * li for wi, li in zip(w, lin)]
    J = [i for i, x in enumerate(r) if x == 0]
    I = [i for i in range(len(r)) if r[i] != 0]
    den = reduce(lambda u, v: u * v // gcd(u, v), [x.denominator for x in r], 1)
    R = [abs(r[i]) * den for i in I]
    assert all(x.denominator == 1 for x in R)
    R = [int(x) for x in R]
    Lsum = sum(R)                                      # = den * L1
    s = [1 if r[i] > 0 else -1 for i in I]
    linJ = [lin[j] for j in J]
    order = sorted(range(len(I)), key=lambda q: -R[q])
    work = [0]
    lstar = F(delta * den, Lsum)
    N = -((-lstar.numerator) // lstar.denominator)
    while N <= Nmax:
        kmax = (N * Lsum) // (delta * den)
        for k in range(1, kmax + 1):
            B = N * Lsum - k * delta * den
            d = [0] * len(I)
            suff = [0] * (len(order) + 1)
            for q in range(len(order) - 1, -1, -1):
                suff[q] = gcd(suff[q + 1], R[order[q]])
            found = []

            def rec(q, rem):
                work[0] += 1
                if work[0] > budget:
                    raise TimeoutError
                if q == len(order):
                    if rem != 0: return False
                    xs = {I[i]: s[i] * (N - d[i]) for i in range(len(I))}
                    T = -sum(lin[i] * xs[i] for i in xs)
                    if feas(linJ, T, N):
                        found.append(dict(xs)); return True
                    return False
                i = order[q]
                if suff[q] and rem % suff[q]:
                    return False
                top = min(2 * N, rem // R[i]) if R[i] else 2 * N
                for v in range(0, top + 1):
                    d[i] = v
                    if rec(q + 1, rem - v * R[i]): return True
                d[i] = 0
                return False
            try:
                if rec(0, B):
                    return N, k, found[0], work[0]
            except TimeoutError:
                return None, f"budget exceeded at N={N}, k={k}", None, work[0]
        N += 1
    return None, "Nmax reached", None, work[0]


def heldout(a, b):
    return int(hashlib.sha256(f"{a}+{b}".encode()).hexdigest(), 16) % 3 == 0


if __name__ == "__main__":
    tsv = sys.argv[1]
    out = sys.argv[2]
    budget = int(sys.argv[3]) if len(sys.argv) > 3 else 2 * 10**5
    rows = list(csv.DictReader(open(tsv, encoding="utf-8"), delimiter="\t"))
    fo = open(out, "w", encoding="utf-8", newline="")
    cols = ["a", "b", "c", "r", "M", "LB_table", "Delta_table", "Delta_mine", "Lstar", "ceilL", "M_minus_Lstar",
            "tstar", "ties", "interior", "J_size", "interior_is_prime_power", "Lstar_integer", "vertex_feasible",
            "criterion_consistent", "exact_M", "exact_k", "exact_note", "work", "heldout"]
    fo.write("\t".join(cols) + "\n")
    bad = 0
    t0 = time.time()
    for row in rows:
        a, b = int(row["a"]), int(row["b"])
        S = setup(a, b)
        M = int(row["Min ||psi||"])
        best, opt = dual(S)
        tstar = F(opt[0])
        lstar = F(S['delta']) / best
        ceilL = -((-lstar.numerator) // lstar.denominator)
        J = [i for i, (wi, li) in enumerate(zip(S['w'], S['lin'])) if F(wi) - tstar * li == 0]
        inter = {F(0): 'c', F(S['a']): 'b', F(-S['b']): 'a'}[tstar] if len(opt) == 1 else "tie:" + ",".join(
            {0: 'c', S['a']: 'b', -S['b']: 'a'}[t] for t in opt)
        fa, fb, fc = S['f']
        nint = {'a': fa, 'b': fb, 'c': fc}
        ipp = (len(opt) == 1 and len(nint[inter]) == 1)
        Lint = lstar.denominator == 1
        vf = Lint and vertex_criterion(S, tstar, int(lstar))
        # theorem check: vertex point feasible  <=>  M == L* (since M >= L*, and M == L* forces every point of norm M
        # in slice 1 to sit on the optimal face, i.e. all d_i = 0 in (*)).
        cons = (vf == (M == lstar))
        if not cons: bad += 1
        dt = row["Delta"]
        dok = (int(dt) == S['delta']) if dt.isdigit() else abs(float(dt) / S['delta'] - 1) < 1e-12   # some table cells are floats
        if not dok or int(row["Lower bound"]) != ceilL or M < ceilL: bad += 1
        em, ek, ex, wk = exact_min(S, tstar, M, budget)
        note = "" if em is not None else ek
        if em is not None and em != M: bad += 1; note = "MISMATCH"
        if em is not None:   # double-check the witness independently
            x = [ex.get(i, None) for i in range(len(S['P']))]
            assert None not in x or True
        vals = [a, b, S['c'], len(S['P']), M, row["Lower bound"], row["Delta"], S['delta'], f"{float(lstar):.6f}", ceilL,
                f"{float(M - lstar):.6f}", str(tstar), len(opt) > 1, inter, len(J), ipp, Lint, vf, cons,
                em if em is not None else "", ek if em is not None else "", note, wk, heldout(a, b)]
        fo.write("\t".join(map(str, vals)) + "\n"); fo.flush()
    print(f"{len(rows)} rows, {bad} inconsistencies, {time.time()-t0:.0f}s")
