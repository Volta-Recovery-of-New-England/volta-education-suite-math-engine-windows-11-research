"""Targeted S-unit search in family 1 for ratio > 1 (follow-up v1, 2026-12).

By Proposition F3.4 (F3_family1_reduction.md), ratio > 1 forces A' >= m^2 + B, so the N-member
r1^e1 r2^e2 must be built from primes that are small compared with sqrt(e p^(e-1)). This script
enumerates N = r1^e1 r2^e2 <= X with primes r1 < r2 <= R, tests N - 1 and N + 1 for being a prime
power P = p^e (p not in {r1, r2}), and evaluates each family-1 triple exactly with fam1red.reduced
(the F3 formula, validated against the lattice solver). Every triple with ratio > 1, and every
triple with A' >= m^2 + B ("CAND"), is cross-checked with r3sweep.solve_fast.

Coverage statement: all family-1 triples whose N-member has both primes <= R and N <= X.
Usage: fam1s.py X R"""
import sys, os
from fractions import Fraction as F
from flint import fmpz

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fam1red import reduced  # noqa: E402
from r3sweep import solve_fast, factor  # noqa: E402


def pp_base(x):
    """(p, e) if x = p^e with p prime, else None"""
    if x < 2:
        return None
    fx = fmpz(x)
    if fx.is_prime():
        return (x, 1)
    if not fx.is_perfect_power():
        return None
    f = factor(x)
    return (f[0][0], f[0][1]) if len(f) == 1 else None


def run(X, R):
    primes = [p for p in range(2, R + 1) if fmpz(p).is_prime()]
    n = cand = gt1 = bad = 0
    best = F(1)
    for ia, r1 in enumerate(primes):
        a1 = r1
        while ia + 1 < len(primes) and a1 * primes[ia + 1] <= X:
            for r2 in primes[ia + 1:]:
                if a1 * r2 > X:
                    break
                N = a1 * r2
                while N <= X:
                    for P, (b, c) in ((N - 1, (N - 1, N)), (N + 1, (N, N + 1))):
                        pe = pp_base(P)
                        if pe is None or pe[0] in (r1, r2):
                            continue
                        r = reduced(b, c)
                        if r is None:
                            continue
                        n += 1
                        isc = r['Ap'] >= r['m'] ** 2 + r['B']
                        if isc or r['ratio'] > 1:
                            s = solve_fast(1, b, c)
                            ok = s is not None and not s.get('capped') and s['M'] == r['M'] \
                                and s['Ls'] == r['Ls'] and s['v0'] == r['m']
                            bad += not ok
                            cand += isc; gt1 += r['ratio'] > 1
                            best = max(best, r['ratio'])
                            print(f"{'GT1' if r['ratio'] > 1 else 'CAND'}\t1+{b}={c}\tratio={float(r['ratio']):.6f}"
                                  f"\t{r['ratio']}\tp^e={r['p']}^{r['e']}\tN={r1}^{r['e1'] if r['r1'] == r1 else r['e2']}"
                                  f"*{r2}\tb1,b2={r['b1']},{r['b2']}\tA'={r['Ap']}\tg'={r['gp']}\tsolve_fast_ok={ok}",
                                  flush=True)
                    N *= r2
            a1 *= r1
        print(f"CKPT\tr1={r1}\ttriples={n}\tcand={cand}\tgt1={gt1}\tbad={bad}\tmax={float(best):.6f}", flush=True)
    print(f"DONE\tX={X}\tR={R}\ttriples={n}\tcand={cand}\tgt1={gt1}\tbad={bad}\tmax_ratio={best}", flush=True)


if __name__ == "__main__":
    run(int(float(sys.argv[1])), int(sys.argv[2]))
