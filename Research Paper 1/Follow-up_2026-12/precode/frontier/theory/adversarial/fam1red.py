"""Family 1 (a = 1) exact reduction ("Proposition F3", follow-up v1, 2026-12) and its validation.

Family 1: 1 + b = c with one of b, c a prime power P = p^e and the other N = r1^e1 r2^e2.
With A = c_p(P) = e p^(e-1), G_i = c_{r_i}(N), the plane is  A y = G1 x1 + G2 x2  and W = A y.
  g = gcd(G1, G2), b_i = G_i / g, B = b1 + b2, m = max(b1, b2), d = gcd(A, g), A' = A/d, g' = g/d.
Claims (proved in F3 note):
  L* = max(g', A'/B);  v0 = (0, b2, -b1), |v0| = m;
  Lambda = {(g' t, x1, x2) : b1 x1 + b2 x2 = A' t};  M = min_{t>=1} max(g' t, Nn(A' t)),
  Nn(n) = min{ max|x_i| : b1 x1 + b2 x2 = n }.
Semigroup closed form for Nn: Nn(n) = min{K : B K - n in {b1 i1 + b2 i2 : 0 <= i1, i2 <= 2K}}.

Usage: fam1red.py check X      (compare against r3sweep.solve_fast for all family-1 triples with c <= X)
       fam1red.py big FILE     (compare on (b, c) pairs listed in FILE)"""
import sys, os, math
from fractions import Fraction as F
from flint import fmpz

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r3sweep import solve_fast, factor  # noqa: E402


def params(b, c):
    """reduced parameters of the family-1 triple 1 + b = c, or None if not family 1"""
    fb, fc = factor(b), factor(c)
    if len(fb) == 1 and len(fc) == 2:
        (p, e), = fb; (r1, e1), (r2, e2) = fc; N = c
    elif len(fb) == 2 and len(fc) == 1:
        (p, e), = fc; (r1, e1), (r2, e2) = fb; N = b
    else:
        return None
    A = e * p ** (e - 1)
    G1, G2 = e1 * N // r1, e2 * N // r2
    g = math.gcd(G1, G2); b1, b2 = G1 // g, G2 // g
    d = math.gcd(A, g)
    return dict(p=p, e=e, r1=r1, e1=e1, r2=r2, e2=e2, A=A, g=g, b1=b1, b2=b2, d=d, Ap=A // d, gp=g // d)


def Nn(n, b1, b2):
    """min sup-norm of (x1, x2) with b1 x1 + b2 x2 = n (exact, by convexity along the solution line)"""
    if b2 == 1:
        x10 = 0
    else:
        x10 = (n * pow(b1, -1, b2)) % b2
    B = b1 + b2
    # solutions: x1 = x10 + k b2, x2 = (n - b1 x1)/b2 ; balance point x1 ~ n/B
    k0 = (n // B - x10) // b2
    best = None
    for k in range(k0 - 3, k0 + 4):
        x1 = x10 + k * b2; x2 = (n - b1 * x1) // b2
        v = max(abs(x1), abs(x2))
        best = v if best is None or v < best else best
    return best


def Nn_semigroup(n, b1, b2):
    """the semigroup characterisation, for n >= 0"""
    B = b1 + b2
    K = max(0, -(-n // B))
    while True:
        j = B * K - n
        # j = b1 i1 + b2 i2 with 0 <= i1, i2 <= 2K ?
        ok = False
        for i1 in range(0, min(2 * K, j // b1) + 1):
            if (j - b1 * i1) % b2 == 0 and (j - b1 * i1) // b2 <= 2 * K:
                ok = True; break
        if ok:
            return K
        K += 1


def reduced(b, c):
    P = params(b, c)
    if P is None:
        return None
    b1, b2, Ap, gp = P['b1'], P['b2'], P['Ap'], P['gp']
    B = b1 + b2; m = max(b1, b2)
    Ls = max(F(gp), F(Ap, B))
    M1 = max(gp, Nn(Ap, b1, b2))
    M = M1
    tmax = min(M1 // gp, (M1 * B) // Ap)
    for t in range(2, tmax + 1):
        M = min(M, max(gp * t, Nn(Ap * t, b1, b2)))
    lam = min(M, m)
    ratio = F(M) / max(Ls, lam)
    # closed form in the regime "t = 1 optimal, L* = A'/B >= m, g' <= Nn(A')":
    k = (-Ap * pow(b1, -1, B)) % B if B > 1 else 0
    jstar = min(b1 * k, b2 * (B - k))
    P.update(B=B, m=m, Ls=Ls, M=M, M1=M1, ratio=ratio, case='ii' if m < M else 'i', jstar=jstar,
             closed=1 + F(jstar, Ap))
    return P


def check_pair(b, c, stats):
    """compare with solve_fast and assert every F3 claim on this triple (failures are counted and printed)"""
    r = reduced(b, c)
    if r is None:
        return
    s = solve_fast(1, b, c)
    stats['n'] += 1
    if s is None or s.get('capped'):
        stats['skip'] += 1; return
    def fail(tag):
        stats['bad'] += 1
        print("FAIL", tag, b, c, {k: r[k] for k in ('p', 'e', 'b1', 'b2', 'Ap', 'gp', 'M', 'M1')}, flush=True)
    if (s['M'], s['Ls'], s['v0']) != (r['M'], r['Ls'], r['m']):
        fail(f"MISMATCH solve_fast M,L*,v0={s['M']},{s['Ls']},{s['v0']}")
    b1, b2, B, m, Ap, gp, ratio = r['b1'], r['b2'], r['B'], r['m'], r['Ap'], r['gp'], r['ratio']
    nv = Nn(Ap, b1, b2)
    if nv < 300 and Nn_semigroup(Ap, b1, b2) != nv:
        fail("SEMIGROUP")
    K0 = -(-(Ap + (b1 - 1) * (b2 - 1)) // B)
    X = max(gp, m)
    if not (-(-Ap // B) <= nv <= max((m - 1 + 1) // 2, K0)):          # (F3.3) bounds on Nn(A')
        fail(f"NN-BOUNDS nv={nv} K0={K0}")
    if K0 <= X and ratio != 1:                                      # (F3.4)
        fail("F3.4 ratio-one criterion")
    if ratio > F(max(X, K0)) / max(F(X), F(Ap, B)):                  # (F3.5)
        fail("F3.5")
    if ratio > 1 + F(b1 * b2, max(Ap, B * m, B * gp)):              # (F3.6)
        fail("F3.6")
    if Ap >= B * X:                                                 # (F3.7) regime: asserted, not filtered
        stats['reg'] += 1
        if r['M'] != r['M1'] or ratio != r['closed'] or r['jstar'] > b1 * b2:
            fail(f"F3.7 regime closed={r['closed']} jstar={r['jstar']}")
    if K0 <= X:
        stats['zoneA'] += 1
    elif Ap < B * X:
        stats['zoneMid'] += 1
    if ratio > 1:
        stats['gt1'] += 1
        print(f"GT1	1+{b}={c}	ratio={float(ratio):.6f}	p^e={r['p']}^{r['e']}	b1,b2={b1},{b2}	A'={Ap}	g'={gp}"
              f"	K0={K0}	regime={Ap >= B * X}	F3.6bound={float(1 + F(b1 * b2, max(Ap, B * m, B * gp))):.6f}", flush=True)


def check(X):
    from r3sweep import sieve, prime_powers
    s = sieve(X + 2)
    stats = dict(n=0, skip=0, bad=0, reg=0, zoneA=0, zoneMid=0, gt1=0)
    for P in prime_powers(X + 1, s):
        if P + 1 <= X:
            check_pair(P, P + 1, stats)       # (1a) b = P
        if P - 1 >= 2:
            check_pair(P - 1, P, stats)       # (1b) c = P
    print("STATS", stats, flush=True)
    return stats['bad'] == 0


def pp_pairs(X, emin=2):
    """family-1 pairs (b, c) whose prime-power member is p^e with e >= emin, p^e <= X (p up to X^(1/emin))"""
    from r3sweep import sieve
    pr = [p for p in range(2, int(round(X ** (1 / emin))) + 2) if fmpz(p).is_prime()]
    out = []
    for p in pr:
        P = p ** emin
        while P <= X:
            for b, c in ((P, P + 1), (P - 1, P)):
                if b >= 2 and params(b, c) is not None:
                    out.append((b, c))
            P *= p
    return out


def synth(n, maxb, seed=1):
    """random (b1, b2, A', g') with gcd(b1, b2) = 1: test the arithmetic lemmas F3.3-F3.7 on the reduced problem alone
    (M computed from the reduced formula by brute force over t, independently of the closed forms)"""
    import random
    rnd = random.Random(seed); bad = 0
    for _ in range(n):
        b1 = rnd.randint(1, maxb); b2 = rnd.randint(1, maxb)
        if math.gcd(b1, b2) != 1:
            continue
        B = b1 + b2; m = max(b1, b2)
        Ap = rnd.randint(1, 4 * B * m); gp = rnd.choice([1, 1, 1, rnd.randint(1, 2 * m)])
        if math.gcd(Ap, gp) != 1:
            continue
        nv = Nn(Ap, b1, b2)
        if nv < 200 and Nn_semigroup(Ap, b1, b2) != nv:
            bad += 1; print("SYN SEMIGROUP", b1, b2, Ap)
        M1 = max(gp, nv); M = M1
        for t in range(2, M1 // gp + 1):
            M = min(M, max(gp * t, Nn(Ap * t, b1, b2)))
        Ls = max(F(gp), F(Ap, B)); ratio = F(M) / max(Ls, min(M, m))
        K0 = -(-(Ap + (b1 - 1) * (b2 - 1)) // B); X = max(gp, m)
        ok = (-(-Ap // B) <= nv <= max(m // 2, K0)) and not (K0 <= X and ratio != 1)             and ratio <= F(max(X, K0)) / max(F(X), F(Ap, B)) and ratio <= 1 + F(b1 * b2, max(Ap, B * m, B * gp))
        if Ap >= B * X:
            k = (-Ap * pow(b1, -1, B)) % B if B > 1 else 0
            js = min(b1 * k, b2 * (B - k))
            ok = ok and M == M1 and ratio == 1 + F(js, Ap) and js <= b1 * b2
        if not ok:
            bad += 1; print("SYN FAIL", b1, b2, Ap, gp, M, ratio, flush=True)
    print("SYNTH", n, "bad", bad, flush=True)
    return bad == 0


if __name__ == "__main__":
    if sys.argv[1] == "check":
        print("OK" if check(int(float(sys.argv[2]))) else "FAIL")
    elif sys.argv[1] == "pp":
        stats = dict(n=0, skip=0, bad=0, reg=0, zoneA=0, zoneMid=0, gt1=0)
        prs = pp_pairs(int(float(sys.argv[2])), int(sys.argv[3]) if len(sys.argv) > 3 else 2)
        print("PAIRS", len(prs), flush=True)
        for b, c in prs:
            check_pair(b, c, stats)
        print("STATS", stats); print("OK" if stats['bad'] == 0 else "FAIL")
    elif sys.argv[1] == "synth":
        print("OK" if synth(int(float(sys.argv[2])), int(sys.argv[3])) else "FAIL")
    elif sys.argv[1] == "big":
        stats = dict(n=0, skip=0, bad=0, reg=0, zoneA=0, zoneMid=0, gt1=0)
        for line in open(sys.argv[2]):
            b, c = map(int, line.split()[:2]); check_pair(b, c, stats)
        print("STATS", stats)
