"""Family-1 supremum: exhaustive exact check of the finite candidate set of Proposition F4 (follow-up v1, 2026-12).

Proposition F4 (docs/followup_2026-12/F4_family1_supremum.md) shows, from F3.6 alone, that a family-1 triple with
ratio >= 1 + delta, delta = 115/704 (i.e. ratio >= 819/704), must satisfy

  (bal)  m <= rho * min(b1, b2),          rho = (1 - delta)/delta = 589/115,
  (A)    delta * A' <= b1 * b2,   hence   p^(e-1) <= e1 e2 r1 r2 / (delta h)   (h = gcd(e1 r2, e2 r1)),

and that these force the prime-power member P = p^e into an explicit finite set:

  * p odd:  N = P +- 1 is even, so N = 2^{e1} r^{e2}; then  p^(e-1) <= C * e2^2 <= C * floor(log_3(P + 1))^2,
            C = 4 rho / delta.  For each e >= 2 this fails for all p beyond an explicit point
            (x^(e-1) / log_3(x^e + 1)^2 is increasing for x >= 8), and for all p once it fails at p = 3.
  * p = 2:  N odd.  Shape (e1, e2) = (1, 1): d = g = h = 1, A' = e 2^(e-1), and delta e 2^(e-1) <= 2^e + 1 gives
            e <= 12.  Other shapes: r1^(e1-1) r2^(e2-1) <= 2 e1 e2 / delta + 1/9 together with (bal) bounds both
            primes; the script enumerates every such (e1, e2, r1, r2) and reports N_max.

Every candidate triple is then evaluated exactly (fam1red.reduced, the F3 formula) AND by the independent lattice
solver r3sweep.solve_fast; the two must agree.  Output: the list of all triples with ratio > 1, and the maximum.

Usage: fam1_sup.py"""
import sys, os, math
from fractions import Fraction as F
from flint import fmpz

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fam1red import reduced  # noqa: E402
from r3sweep import solve_fast, factor  # noqa: E402

DELTA = F(os.environ.get('FAM1_DELTA', '115/704'))   # default = the F4 threshold; override for the gap rerun (14/13)
RHO = (1 - DELTA) / DELTA            # 589/115
C_ODD = 4 * RHO / DELTA              # p odd: p^(e-1) <= C_ODD * e2^2


def is_prime(n):
    return n >= 2 and fmpz(n).is_prime()


def floor_log(n, base):
    """largest k with base^k <= n (exact)"""
    k, t = 0, base
    while t <= n:
        k += 1; t *= base
    return k


def odd_candidates():
    """all (p, e), p odd prime, e >= 2, with p^(e-1) <= C_ODD * floor(log_3(p^e + 1))^2"""
    out = []
    e = 2
    while True:
        if 3 ** (e - 1) > C_ODD * floor_log(3 ** e + 1, 3) ** 2 and e >= 3:
            # fails at p = 3; x^(e-1)/log_3(x^e+1)^2 is increasing in x >= 3 for e >= 3, so fails for all p
            # (and the left side outgrows the right in e, checked below)
            ok_later = all(3 ** (f - 1) > C_ODD * floor_log(3 ** f + 1, 3) ** 2 for f in range(e, e + 200))
            assert ok_later
            break
        p, fails_after_8 = 3, 0
        while True:
            if is_prime(p):
                if p ** (e - 1) <= C_ODD * floor_log(p ** e + 1, 3) ** 2:
                    out.append((p, e)); fails_after_8 = 0
                elif p >= 8:
                    # real-valued bound: once x^(e-1) > C_ODD * log_3(x^e + 1)^2 at some x >= 8 it stays so
                    if p ** (e - 1) > C_ODD * (math.log(p ** e + 1, 3) + 1e-9) ** 2:
                        fails_after_8 += 1
                        if fails_after_8 >= 50:
                            break
            p += 2
        e += 1
    return out


def two_shapes():
    """p = 2, shapes other than (1,1): every (e1, e2, r1, r2) allowed by the shape bound and (bal); returns N_max"""
    bound = lambda e1, e2: 2 * F(e1 * e2) / DELTA + F(1, 9)
    nmax, rows = 0, []
    for e1 in range(1, 12):
        for e2 in range(1, 12):
            if (e1, e2) == (1, 1) or F(3) ** (e1 + e2 - 2) > bound(e1, e2):
                continue
            # r1^(e1-1) r2^(e2-1) <= bound; with (bal): e2 r1 <= rho e1 r2 and e1 r2 <= rho e2 r1
            for r1 in range(3, 10 ** 4, 2):
                if not is_prime(r1):
                    continue
                if e1 >= 2 and F(r1) ** (e1 - 1) > bound(e1, e2):
                    break
                for r2 in range(3, 10 ** 4, 2):
                    if r2 == r1 or not is_prime(r2):
                        continue
                    if e2 >= 2 and F(r2) ** (e2 - 1) > bound(e1, e2):
                        break
                    if F(r1) ** (e1 - 1) * F(r2) ** (e2 - 1) > bound(e1, e2):
                        continue
                    if e2 * r1 > RHO * e1 * r2 or e1 * r2 > RHO * e2 * r1:
                        continue
                    N = r1 ** e1 * r2 ** e2
                    rows.append((e1, e2, r1, r2, N)); nmax = max(nmax, N)
    return nmax, rows


def evaluate(P, out):
    for b, c in ((P, P + 1), (P - 1, P)):
        if b < 2:
            continue
        r = reduced(b, c)
        if r is None:
            continue
        s = solve_fast(1, b, c)
        ok = s is not None and not s.get('capped') and s['M'] == r['M'] and s['Ls'] == r['Ls'] and s['v0'] == r['m']
        out.append((b, c, r['ratio'], ok))


def main():
    res = []
    odd = odd_candidates()
    pmax = {}
    for p, e in odd:
        pmax[e] = max(pmax.get(e, 0), p)
        evaluate(p ** e, res)
    print(f"ODD\tcandidates (p,e)={len(odd)}\tmax p per e={sorted(pmax.items())}", flush=True)
    nmax, rows = two_shapes()
    E11 = math.floor((2 / DELTA) * (1 + F(1, 2 ** 4)))   # shape (1,1): e <= (2/delta)(1 + 2^-e), e >= 4 suffices here
    E0 = max(12, E11, floor_log(nmax + 1, 2) + 1)
    print(f"TWO\tshape rows={len(rows)}\tN_max(other shapes)={nmax}\tE0={E0}", flush=True)
    for e in range(2, E0 + 6):
        evaluate(2 ** e, res)
    bad = [x for x in res if not x[3]]
    gt1 = sorted([x for x in res if x[2] > 1], key=lambda x: -x[2])
    for b, c, rt, ok in gt1:
        print(f"GT1\t1+{b}={c}\tratio={rt}={float(rt):.6f}\tsolve_fast_ok={ok}", flush=True)
    best = max(x[2] for x in res)
    atbest = [(b, c) for b, c, rt, ok in res if rt == best]
    print(f"DONE\ttriples={len(res)}\tbad={len(bad)}\tmax_ratio={best}\tattained_at={atbest}\t"
          f"ge_1+delta(delta={DELTA})={[(b, c) for b, c, rt, ok in res if rt >= 1 + DELTA]}", flush=True)


if __name__ == "__main__":
    main()
