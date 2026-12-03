"""Targeted sweep of family-2 class (b): p^al + q^be = s^ga (coprime, omega(abc) = 3) with AT MOST ONE prime member.

Why this class: Proposition F2 (follow-up v1) proves ratio = 1 whenever at least two members are primes, so in family 2
only class (b) can have ratio > 1. Parity forces one member to be a power of 2, 2^k. Class (b) means: at least two
members have exponent >= 2. Hence some ODD member y = p^e has e >= 2 (if both odd members were primes, 2^k would have
to be the only non-prime and the class needs two). Enumerate y = p^e (p odd prime, e >= 2, y <= X) and k >= 1, and
test the third member x in {y + 2^k, y - 2^k, 2^k - y} for being an odd prime power. Keep the triple unless k = 1 and
x is prime (then two members, 2 and x, are primes: F2's class). If x is also a non-prime power, the triple is found
twice (from y and from x); only the instance with y < x is kept.

Every triple is solved exactly (r3sweep.solve_fast); notable rows are printed at once (GT1, CASEII, PP2, REC);
CKPT lines give the sieve segment reached (restart with START).
Usage: fam2b.py run X SHARD NSHARDS [START] | fam2b.py check X"""
import sys, os, math, time
import numpy as np
from flint import fmpz

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r3sweep import solve_fast, factor  # noqa: E402

SEG = 10 ** 7


def small_primes(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0]


def seg_primes(lo, hi, base):
    """primes in [lo, hi)"""
    s = np.ones(hi - lo, dtype=bool)
    for p in base:
        p = int(p)
        if p * p >= hi:
            break
        st = max(p * p, ((lo + p - 1) // p) * p)
        s[st - lo::p] = False
    if lo <= 1:
        s[:2 - lo] = False
    return np.nonzero(s)[0] + lo


def pp_exp(x):
    """exponent e if x is a prime power p^e (x > 1), else 0"""
    fx = fmpz(x)
    if fx.is_prime():
        return 1
    if not fx.is_perfect_power():
        return 0
    f = factor(x)
    return f[0][1] if len(f) == 1 else 0


def hits_for_y(y, X, kmax):
    out = []
    for k in range(1, kmax + 1):
        T = 1 << k
        for kind in (0, 1, 2):
            if kind == 0:
                x = y + T
                if x > X:
                    continue
                trip = (min(y, T), max(y, T), x)
            elif kind == 1:
                x = y - T
                if x <= 1:
                    continue
                trip = (min(x, T), max(x, T), y)
            else:
                x = T - y
                if x <= 1 or T > X:
                    continue
                trip = (min(x, y), max(x, y), T)
            e = pp_exp(x)
            if e == 0 or (k == 1 and e == 1) or (e >= 2 and x < y):
                continue
            out.append((k, x, e, trip))
    return out


def report(trip, k, e, st):
    """solve exactly; print only notable rows (ratio > 1, case ii, x a non-prime power, new record of min ||v0||/L*)"""
    a, b, c = trip
    r = solve_fast(a, b, c)
    if r is None or r.get('capped'):
        print(f"{'NONE' if r is None else 'CAPPED'}	{a}+{b}={c}", flush=True); st['bad'] += 1; return
    st['n'] += 1
    gt1 = r['ratio'] > 1; cii = r['case'] == 'ii'
    st['gt1'] += gt1; st['ii'] += cii
    q = r['v0'] / r['Ls']                     # case (ii) needs ||v0|| < M <= L* + ||v0||/2, so q < 2 is necessary
    rec = q < st['minq']
    if rec:
        st['minq'] = q
    if gt1 or cii or e >= 2 or rec:
        tag = 'GT1' if gt1 else 'CASEII' if cii else 'REC' if rec else 'PP2'
        print(f"{tag}	{float(r['ratio']):.6f}	{a}+{b}={c}	k={k}	ex={e}	M={r['M']}	L*={float(r['Ls']):.6f}"
              f"	v0={r['v0']}	v0/L*={float(q):.6f}	case={r['case']}", flush=True)


def run(X, shard, ns, start=3):
    kmax = X.bit_length()
    root = math.isqrt(X)
    base = small_primes(math.isqrt(root) + 1)
    lo = max(3, start)
    st = {'n': 0, 'gt1': 0, 'ii': 0, 'bad': 0, 'minq': float('inf')}
    t0 = time.time()
    while lo <= root:
        hi = min(root + 1, lo + SEG)
        for p in seg_primes(lo, hi, base):
            p = int(p)
            if p == 2 or (p // 2) % ns != shard:
                continue
            y = p * p
            while y <= X:
                for k, x, e, trip in hits_for_y(y, X, kmax):
                    report(trip, k, e, st)
                y *= p
        print(f"CKPT	{hi}	triples={st['n']}	gt1={st['gt1']}	case_ii={st['ii']}	bad={st['bad']}"
              f"	min_v0/L*={float(st['minq']):.6f}	{time.time() - t0:.0f}s", flush=True)
        lo = hi
    print(f"DONE	X={X}	shard={shard}/{ns}	triples={st['n']}	ratio_gt_1={st['gt1']}	case_ii={st['ii']}"
          f"	bad={st['bad']}	min_v0/L*={float(st['minq']):.6f}	{time.time() - t0:.0f}s", flush=True)


def classb(a, b, c):
    exps = [factor(t)[0][1] for t in (a, b, c)]
    return sum(e == 1 for e in exps) <= 1


def check(X):
    """compare the targeted enumeration with brute force over all prime powers <= X"""
    ps = [int(p) for p in small_primes(X)]
    pps = sorted(q for p in ps for q in (p ** e for e in range(1, 64)) if q <= X)
    ppset = set(pps)
    brute = set()
    for c in pps:                                 # c = a + b with one of a, b a power of two
        k = 1
        while (1 << k) < c:
            T = 1 << k; o = c - T
            if o > 1 and o in ppset and math.gcd(o, T) == 1:
                trip = (min(o, T), max(o, T), c)
                if classb(*trip):
                    brute.add(trip)
            k += 1
    k = 2
    while (1 << k) <= X:                          # c = 2^k = a + b, both odd
        T = 1 << k
        for o in pps:
            if o >= T - o:
                break
            if o % 2 and (T - o) in ppset and math.gcd(o, T - o) == 1 and classb(o, T - o, T):
                brute.add((o, T - o, T))
        k += 1
    root = math.isqrt(X)
    targ = set()
    for p in ps:
        if p == 2 or p > root:
            continue
        y = p * p
        while y <= X:
            for k, x, e, trip in hits_for_y(y, X, X.bit_length()):
                if trip in targ:
                    print("DUPLICATE", trip)
                targ.add(trip)
            y *= p
    print(f"check X={X}: brute {len(brute)}, targeted {len(targ)}, only-brute {sorted(brute - targ)[:10]}, "
          f"only-targeted {sorted(targ - brute)[:10]}")
    return brute == targ


if __name__ == "__main__":
    if sys.argv[1] == "check":
        print("OK" if check(int(float(sys.argv[2]))) else "FAIL")
    else:
        run(int(float(sys.argv[2])), int(sys.argv[3]), int(sys.argv[4]),
            int(float(sys.argv[5])) if len(sys.argv) > 5 else 3)
