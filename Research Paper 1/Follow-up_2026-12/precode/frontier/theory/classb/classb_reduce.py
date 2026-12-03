"""Family 2, class (b): exact finite reduction of {ratio >= 819/704} and exhaustive evaluation (follow-up v1, 2026-12).

Class (b): members {2^k, p^e, s^f} (p != s odd primes), one member the sum of the other two, at most one exponent = 1.
Notation (F1_F2_ratio_one.md closed forms): R_1 = 2/k, R_p = p/e, R_s = s/f; K = T^2 g;
term_y = K Rmax R_y (S - R_y) / N_y;  t = min_y term_y = ||v0||/L*;  c = R_(2)/(R_(1)+R_(2)).
Theorem A'' (APrime2.lean) gives ratio <= min(1/t + c, 1 + c t) in case (ii) (case (i) has ratio 1), so
ratio >= 1 + delta (delta = 115/704) forces
  (N1)  R_(2) >= gamma R_(1),  gamma = delta/(1-delta) = 115/589,
  (N2-) term_y >= 2 delta for every member y,
  (N2+) term_y <= tau = 704/467 for some member y.
Bounds used for K: 1 <= K <= Kb = lcm(k,e,f)^2 * G, G = gcd(lcm(k,e), lcm(k,f), lcm(e,f)) (G = 1 if an exponent is 1),
and T >= k/gcd(k,2) (T is a multiple of it).

The subclass analysis (see F5 note, Section 3) turns these into ENUMERATION JOBS (h, qlo, qhi, klo, khi): every prime q
in [qlo, qhi] with exponent h and every k in [klo, khi]; the third member x in {q^h + 2^k, q^h - 2^k, 2^k - q^h} is
tested for being an odd prime power r^j (r != q).  Every triple found is evaluated EXACTLY: closed-form A'' bound,
and r3sweep.solve_fast (independent lattice solver) whenever the A'' bound is >= 819/704 or the members are small.
Output: every class-(b) triple found, the maximal exact ratio, and any triple with ratio >= 819/704.

Usage: classb_reduce.py plan | classb_reduce.py run"""
import sys, os, math, time
from fractions import Fraction as F
from flint import fmpz

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'adversarial'))
sys.path.insert(0, HERE)
from r3sweep import solve_fast  # noqa: E402
from closed import quantities, bound  # noqa: E402

D = F(os.environ.get('CLASSB_DELTA', '115/704'))     # default = the F5 threshold; override for self-tests / the gap rerun (delta = 1/13)
GAM = D / (1 - D)                     # 115/589
TAU = 1 / (F(1, 2) + D)               # 704/467
LOG23 = math.log2(3)


def lcm(*a):
    r = 1
    for x in a:
        r = r * x // math.gcd(r, x)
    return r


def Kb(k, e, f):
    G = 1 if 1 in (k, e, f) else math.gcd(math.gcd(lcm(k, e), lcm(k, f)), lcm(e, f))
    return lcm(k, e, f) ** 2 * G


def iroot(X, n):
    """largest integer m >= 0 with m^n <= X (X rational or int)"""
    X = F(X)
    if X < 1:
        return 0
    m = int(fmpz(int(X)).root(n)) if X >= 1 else 0
    while F(m + 1) ** n <= X:
        m += 1
    while F(m) ** n > X:
        m -= 1
    return m


def iroot_lt(X, n):
    """largest integer m >= 0 with m^n < X"""
    m = iroot(X, n)
    while m > 0 and F(m) ** n >= F(X):
        m -= 1
    return m


JOBS = []          # (tag, h, qlo, qhi, klo, khi)
LOG = []


def job(tag, h, qlo, qhi, klo, khi):
    qlo = max(qlo, 3)
    if qhi >= qlo and khi >= klo:
        JOBS.append((tag, h, int(qlo), int(qhi), int(klo), int(khi)))


def first_fail(pred, start, window=400):
    """largest n >= start with pred(n) true, scanning until `window` consecutive failures (caller supplies the
    monotonicity argument that makes the tail fail; that argument is written in F5 section 3, "Loop boxes";
    the scan itself is not a proof of the tail)"""
    last, n, fails = None, start, 0
    while fails < window:
        if pred(n):
            last, fails = n, 0
        else:
            fails += 1
        n += 1
    return last


# ---------------------------------------------------------------------------------------------------------------
# B1: k >= 2, one odd member prime (s, f = 1), the other p^e with e >= 2.  g = 1, K = T^2 <= lcm(k,e)^2.
# ---------------------------------------------------------------------------------------------------------------
def B1():
    # Case A: R_p <= 1.  Top R is s (>= 3 > 1 >= 2/k, R_p), R_(2) <= 1, so (N1) gives s <= 1/gamma < 5.13: s in {3, 5}.
    # (N2-) at 2^k: 2^k <= K s (2/k)(s + R_p)/(2 delta) <= 30 lcm(k,e)^2/(k delta);
    # (N2-) at p^e: p^e <= K s R_p (s + 2/k)/(2 delta) <= 15 lcm(k,e)^2/delta,  and p <= e.
    smax = int(1 / GAM)                    # = 5 for delta = 115/704
    c2, cp = F(smax * (smax + 1)) / D, F(smax * (smax + 1)) / (2 * D)
    feas = [(k, e) for k in range(2, 400) for e in range(3, 400)
            if 2 ** k <= c2 * lcm(k, e) ** 2 / k and 3 ** e <= cp * lcm(k, e) ** 2]
    assert max(k for k, e in feas) < 200 and max(e for k, e in feas) < 200
    kmax = max(k for k, e in feas)
    LOG.append(f"B1-A: s <= {smax}, feasible (k,e) {len(feas)}, k <= {kmax}, e <= {max(e for k, e in feas)}")
    job("B1A", 1, 3, smax, 2, kmax)           # enumerate the prime member s; p^e is the third member
    # Case B, e >= 3: gamma <= s/R_p <= 1/gamma, s <= p/(e gamma) < p^e, so s = |2^k - p^e| and p in {r, r+1},
    # r = floor(2^(k/e)) (proved in the note).  k <= kB from 2^((k-2)/3) <= k (1+gamma)/(gamma^2 delta).
    cB = (1 + GAM) / (GAM ** 2 * D)
    rho = max(F(2), 1 / (1 - 1 / (3 * GAM * 9)))       # p^e <= rho 2^k for e >= 3
    kB = first_fail(lambda k: F(2) ** k <= (k * cB) ** 3 * rho ** 2, 2)
    LOG.append(f"B1-B (e>=3): k <= {kB}")
    for k in range(2, kB + 1):
        for e in range(3, int((k + 1) / LOG23) + 2):
            den = 1 - 1 / (e * GAM * 3 ** (e - 1))             # p^e - p/(e gamma) <= 2^k  =>  p^e <= 2^k/den
            assert den > 0
            P0 = iroot(F(2 ** k) / den, e) + 1
            X = P0 / (e * GAM)                                 # s <= p/(e gamma)
            job("B1B", e, iroot(max(2 ** k - X, 0), e), iroot(2 ** k + X, e) + 1, k, k)
    # Case B, e = 2: min term must be term_{2^k}, and term_{2^k} >= k/8, so k <= 8 tau (= 12.06); p^2 <= 2^k + s.
    kB2 = int(8 * TAU)
    pB2 = first_fail(lambda p: p * p <= 2 ** kB2 + p / (2 * GAM), 3)
    LOG.append(f"B1-B (e=2): k <= {kB2}, p <= {pB2}")
    job("B1B2", 2, 3, pB2, 2, kB2)


# ---------------------------------------------------------------------------------------------------------------
# B2: k = 1 (member 2), e, f >= 2, |p^e - s^f| = 2, g = 1, K <= lcm(e,f)^2.  WLOG R_p >= R_s.
# ---------------------------------------------------------------------------------------------------------------
def B2():
    # Case R_p < 2: Rmax = 2; (N2-): p^e, s^f <= 8 K/delta; p <= 2e - 1.
    Ecap = first_fail(lambda E: 3 ** E <= 8 * F(E ** 4) / D, 2)
    for e in range(2, Ecap + 1):
        Lm = max(lcm(e, f) for f in range(2, Ecap + 1))
        job("B2a", e, 3, min(2 * e - 1, iroot(8 * F(Lm ** 2) / D, e)), 1, 1)
    LOG.append(f"B2 (R_p<2): exponents <= {Ecap}")
    # Case R_p >= 2 > R_s: (N1) R_p <= 2/gamma; p^e <= K R_p^3/delta <= lcm^2 (2/gamma)^3/delta.
    c3 = (2 / GAM) ** 3 / D
    Ecap2 = first_fail(lambda E: 3 ** E <= F(E ** 4) * c3 + 2, 2)
    for e in range(2, Ecap2 + 1):
        Lm = max(lcm(e, f) for f in range(2, Ecap2 + 1))
        job("B2b", e, 3, min(int(2 * e / GAM), iroot(F(Lm ** 2) * c3, e)), 1, 1)
    LOG.append(f"B2 (R_p>=2>R_s): exponents <= {Ecap2}")
    # Case R_p >= R_s >= 2: e < f, and (gamma f/e)^f p^f <= s^f <= p^e + 2, so p^(f-e) <= (e/(gamma f))^f (1 + 2/3^e);
    # if e >= 4 also p^(e-3) <= lcm(e,f)^2/(delta e^3).
    rows = []
    for e in range(2, 60):
        for f in range(e + 1, int(e / GAM) + 2):
            brel = F(e, 1) ** f / (GAM * f) ** f * (1 + F(2, 3 ** e))
            pm = iroot(brel, f - e)
            if e >= 4:
                pm = min(pm, iroot(F(lcm(e, f) ** 2) / (D * e ** 3), e - 3))
            if pm >= 3:
                rows.append((e, f, pm))
    assert max(r[0] for r in rows) < 30
    for e in sorted(set(r[0] for r in rows)):
        job("B2c", e, 3, max(r[2] for r in rows if r[0] == e), 1, 1)
    LOG.append(f"B2 (R_s>=2): (e,f,pmax) rows {len(rows)}, max p {max(r[2] for r in rows)}")


# ---------------------------------------------------------------------------------------------------------------
# B3: k >= 2, e, f >= 2.  e = f gives only 9 + 16 = 25 (note).  WLOG R_p >= R_s.
# ---------------------------------------------------------------------------------------------------------------
def B3():
    job("B3eq", 2, 3, 3, 4, 4)                     # 9 + 16 = 25
    # B3a: 2/k >= R_s: all R <= r = 2/(k gamma); every member <= Nb = Kb r^3/delta; p <= e r.
    nmax, cnt = 0, 0
    for k in range(2, 200):
        r = F(2) / (k * GAM)
        for e in range(2, 200):
            if 3 > e * r:
                continue
            best = 0
            for f in range(2, 200):
                if f == e or 3 > f * r:
                    continue
                Nb = Kb(k, e, f) * r ** 3 / D
                if 2 ** k > Nb or 3 ** e > Nb or 3 ** f > Nb:
                    continue
                best = max(best, min(int(e * r), iroot(Nb, e)))
                nmax = max(nmax, Nb); cnt += 1
            job("B3a", e, 3, best, k, k)
    b3a = [j for j in JOBS if j[0] == "B3a"]
    assert max(j[4] for j in b3a) < 100 and max(j[1] for j in b3a) < 100     # far inside the scanned box
    LOG.append(f"B3a: feasible (k,e,f) {cnt}, max member bound {float(nmax):.4g}")
    # B3b(i): 2/k < R_s, 2^k not the smallest member: max(p^e, s^f) < 2^(k+1);
    #   (N2-) at 2^k: 2^k <= 2 Kb R_p^2/(k delta)  =>  R_p >= Rlo = sqrt(2^k k delta/(2 Kb));
    #   e >= 3: p^(e-2) < 4 Kb/(e^2 k delta);   f >= 3: s^(f-2) < 4 Kb/(f^2 gamma^2 k delta);  R_s >= gamma R_p.
    # k cap: 2^((k-2)/3) <= 2 k m^6/(9 delta gamma^2), m = (k+1)/log2 3.
    kc = first_fail(lambda k: F(2) ** (k - 2) <= (2 * k * F((k + 1) / LOG23) ** 6 / (9 * D * GAM ** 2)) ** 3, 2)
    cnt = 0
    for k in range(2, kc + 1):
        m = int((k + 1) / LOG23) + 1
        for e in range(2, m + 1):
            for f in range(2, m + 1):
                if e == f:
                    continue
                K = Kb(k, e, f)
                Rlo2 = F(2) ** k * k * D / (2 * K)          # R_p^2 >= Rlo2
                if e >= 3:
                    phi = min(iroot_lt(4 * F(K) / (e * e * k * D), e - 2), iroot_lt(2 ** (k + 1), e))
                else:
                    phi = iroot_lt(2 ** (k + 1), e)
                plo = iroot(Rlo2 * e * e, 2)               # p >= e Rlo  (floor, safe)
                if f >= 3:
                    shi = min(iroot_lt(4 * F(K) / (f * f * GAM ** 2 * k * D), f - 2), iroot_lt(2 ** (k + 1), f))
                else:
                    shi = iroot_lt(2 ** (k + 1), f)
                slo = iroot(Rlo2 * GAM ** 2 * f * f, 2)    # s >= f gamma Rlo
                if phi < max(plo, 3) or shi < max(slo, 3):
                    continue
                cnt += 1
                if phi - plo <= shi - slo:
                    job("B3bi", e, plo, phi, k, k)
                else:
                    job("B3bi", f, slo, shi, k, k)
    LOG.append(f"B3b(i): k <= {kc}, feasible (k,e,f) {cnt}")
    # B3b(ii): 2^k smallest: top members p^e, s^f within factor 2 and R_s in [gamma R_p, R_p]  =>  e < f and
    #   p^(f-e) < 2 (e/(gamma f))^f;  e >= 4: p^(e-3) <= Kb/(delta e^3) with k < e log2 p.
    rows = []
    for e in range(2, 60):
        for f in range(e + 1, int(1.6 * e / GAM) + 3):
            pm = iroot_lt(2 * F(e) ** f / (GAM * f) ** f, f - e)
            if pm < 3:
                continue
            if e >= 4:
                kx = int(e * math.log2(pm)) + 1
                pm = min(pm, iroot(F(max(Kb(k, e, f) for k in range(2, kx + 1))) / (D * e ** 3), e - 3))
            if pm >= 3:
                rows.append((e, f, pm))
    assert max(r[0] for r in rows) < 40
    for e in sorted(set(r[0] for r in rows)):
        pm = max(r[2] for r in rows if r[0] == e)
        job("B3bii", e, 3, pm, 2, int(e * math.log2(pm)) + 1)
    LOG.append(f"B3b(ii): (e,f,pmax) rows {len(rows)}, max p {max(r[2] for r in rows)}")


# ---------------------------------------------------------------------------------------------------------------
def primes_in(lo, hi):
    """all primes q with max(lo,3) <= q <= hi (odd), exact"""
    lo = max(lo, 3)
    if hi < lo:
        return []
    if hi - lo < 2000:
        return [q for q in range(lo | 1, hi + 1, 2) if fmpz(q).is_prime()]
    import numpy as np
    r = math.isqrt(hi)
    base = np.ones(r + 1, dtype=bool); base[:2] = False
    for i in range(2, math.isqrt(r) + 1):
        if base[i]:
            base[i * i::i] = False
    s = np.ones(hi - lo + 1, dtype=bool)
    for p in np.nonzero(base)[0]:
        p = int(p)
        st = max(p * p, ((lo + p - 1) // p) * p)
        s[st - lo::p] = False
    return [int(x) + lo for x in np.nonzero(s)[0] if (int(x) + lo) % 2]


def odd_prime_power(x):
    if x < 3 or x % 2 == 0:
        return None
    fx = fmpz(x)
    if fx.is_prime():
        return (x, 1)
    if not fx.is_perfect_power():
        return None
    for j in range(2, x.bit_length() + 1):
        r = int(fx.root(j))
        if r ** j == x:
            if fmpz(r).is_prime():
                return (r, j)
    return None


def run():
    B1(); B2(); B3()
    for l in LOG:
        print("PLAN\t" + l, flush=True)
    est = sum((qhi - qlo + 1) * (khi - klo + 1) for _, _, qlo, qhi, klo, khi in JOBS)
    print(f"PLAN\tjobs={len(JOBS)}\tq*k cells={est}\tmax qhi={max(j[3] for j in JOBS)}", flush=True)
    if sys.argv[1] == 'plan':
        big = sorted(JOBS, key=lambda j: -(j[3] - j[2] + 1) * (j[5] - j[4] + 1))[:15]
        for j in big:
            print("BIG\t", j)
        return
    t0 = time.time()
    seen = {}
    for tag, h, qlo, qhi, klo, khi in JOBS:
        for q in primes_in(qlo, qhi):
            y = q ** h
            for k in range(klo, khi + 1):
                T = 1 << k
                for x, trip in ((y + T, (y, T, y + T)), (y - T, (y - T, T, y)), (T - y, (T - y, y, T))):
                    if x < 3:
                        continue
                    pp = odd_prime_power(x)
                    if pp is None or pp[0] == q:
                        continue
                    exps = (k, h, pp[1])
                    if sum(z == 1 for z in exps) > 1:
                        continue                         # not class (b) (F2's class)
                    a, b, c = sorted(trip[:2]) + [trip[2]]
                    key = (a, b, c)
                    if key in seen:
                        continue
                    mem = [(2, k), (q, h), (pp[0], pp[1])]
                    qq = quantities(mem)
                    bd = bound(qq)
                    row = dict(tag=tag, bound=bd, t=qq['t'], c=qq['c'])
                    if bd >= 1 + D or c < 10 ** 30:
                        s = solve_fast(a, b, c)
                        row['ratio'] = None if s is None or s.get('capped') else s['ratio']
                        row['case'] = None if s is None else s.get('case')
                        if s is not None and not s.get('capped') and s['case'] == 'ii':
                            tt = F(s['v0']) / s['Ls']
                            row['t_ok'] = (tt == qq['t'])
                    seen[key] = row
    rat = [(v.get('ratio'), k) for k, v in seen.items() if v.get('ratio') is not None]
    unsolved = [k for k, v in seen.items() if v.get('ratio') is None]
    hi = [(k, v) for k, v in seen.items() if (v.get('ratio') or 0) >= 1 + D or (v.get('ratio') is None and v['bound'] >= 1 + D)]
    tbad = [k for k, v in seen.items() if v.get('t_ok') is False]
    gt1 = sorted([(r, k) for r, k in rat if r > 1], reverse=True)
    for r, k in gt1:
        print(f"GT1\t{k[0]}+{k[1]}={k[2]}\tratio={r}={float(r):.6f}\t{seen[k]['tag']}", flush=True)
    for k in sorted(seen, key=lambda z: z[2]):
        v = seen[k]
        print(f"TRIPLE\t{k[0]}+{k[1]}={k[2]}\t{v['tag']}\tAbound={float(v['bound']):.6f}\tratio="
              f"{'?' if v.get('ratio') is None else v['ratio']}\tcase={v.get('case')}", flush=True)
    print(f"DONE\tclassb_triples={len(seen)}\tsolved={len(rat)}\tunsolved={len(unsolved)}\tmax_c={max(k[2] for k in seen)}"
          f"\tmax_ratio={max(r for r, k in rat)}\tratio>1={len(gt1)}\tge_1+delta(delta={D})={[k for k, v in hi]}"
          f"\tt_closed_form_mismatch={len(tbad)}\t{time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    run()
