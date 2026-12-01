"""R10.6 theory: sharpness of the factor 3/2 in Theorem A' (rank-2 case), generic vs abc.

Checks (exact integer/Fraction arithmetic; the float t0 of r3_exact is not used here):
  G. A generic integer rank-2 cube-section lattice attaining M = (3/2) max(L*, lambda1) exactly:
       lin = (8, 1, 5), w = (0, 1, 1)  (not from an abc triple).
  S. For every abc triple with omega(abc) = 3 and c <= X (both families of r3_exact):
       - geometry: dominant coordinate i0 (|lin_i0| >= sum of the others) <=> K is a parallelogram;
         rho = min(|r_j|,|r_k|)/max(...) at t = w_i0/lin_i0;  rhombus (K = conv(+-e, +-z*)) <=> parallelogram and rho = 1;
       - Lemma R (rhombus => ||v0|| <= max exponent, and ||v0|| = 1 in family (1));
       - Lemma V (family (2), a=p^al, b=q^be, c=s^ga: v_p(Delta) >= al-1, v_q(Delta) >= be-1, v_s(Delta) >= ga-1);
       - equality M = (3/2) max(L*, lambda1) never occurs; record the max ratio over rhombus cases separately.
Usage: python -I r3_sharp.py X
"""
import os, sys
from fractions import Fraction as F
from math import gcd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r3_exact as R  # noqa: E402


def core(lin, w):
    """Exact M, L*, ||v0||, lambda1, case, ratio for Lambda = ker(lin) cap Z^3, W = w (as r3_exact.analyse)."""
    l1, l2, l3 = lin
    g, s, t = R.eg(abs(l1), abs(l2)); s *= (1 if l1 >= 0 else -1); t *= (1 if l2 >= 0 else -1)
    k1 = [l2 // g, -l1 // g, 0]
    h = gcd(g, abs(l3))
    k2 = [-(l3 // h) * s, -(l3 // h) * t, g // h]
    assert sum(x * y for x, y in zip(lin, k1)) == 0 and sum(x * y for x, y in zip(lin, k2)) == 0
    W = lambda x: sum(p * q for p, q in zip(w, x))
    W1, W2 = W(k1), W(k2)
    D, s1, s2 = R.eg(abs(W1), abs(W2)); s1 *= (1 if W1 >= 0 else -1); s2 *= (1 if W2 >= 0 else -1)
    u = [s1 * x + s2 * y for x, y in zip(k1, k2)]
    v0 = [(W2 // D) * x - (W1 // D) * y for x, y in zip(k1, k2)]
    assert W(u) == D and W(v0) == 0
    verts = []
    for i in range(3):
        for j in range(i + 1, 3):
            kk = 3 - i - j
            for si in (1, -1):
                for sj in (1, -1):
                    x = [None] * 3; x[i] = F(si); x[j] = F(sj)
                    x[kk] = -(lin[i] * x[i] + lin[j] * x[j]) / F(lin[kk])
                    if abs(x[kk]) <= 1:
                        verts.append(tuple(x))
    L1 = max(W(x) for x in verts)
    Ls = F(D) / L1
    M, _ = R.gauss_M(u, v0)
    nv0 = max(map(abs, v0))
    lam1 = min(M, nv0)
    return dict(M=M, Ls=Ls, v0=v0, nv0=nv0, lam1=lam1, Delta=D, L1=L1, nverts=len(set(verts)),
                ratio=F(M) / max(Ls, F(lam1)))


def vp(n, p):
    n = abs(n); e = 0
    while n and n % p == 0:
        n //= p; e += 1
    return e


def geometry(lin, w):
    """dominant index i0 (or None) and rho = min/max of |r_j|,|r_k| at t = w_i0/lin_i0."""
    for i0 in range(3):
        o = [j for j in range(3) if j != i0]
        if abs(lin[i0]) >= abs(lin[o[0]]) + abs(lin[o[1]]):
            t = F(w[i0], lin[i0])
            r = [abs(F(w[j]) - t * lin[j]) for j in o]
            rho = min(r) / max(r) if max(r) else F(0)
            return i0, rho
    return None, None


def generic_test(LB, WB):
    """Lemma E test: over all primitive lin with 1 <= |lin_i| <= LB (up to overall sign) and w in [-WB, WB]^3 with W not
    identically 0 on Lambda, every case with M = L* + ||v0||/2 must have a dominant coordinate and rho = 1.
    Also counts ratio = 3/2 cases (generic extremal family)."""
    from itertools import product
    n = eqA = eq32 = bad = 0; ex = []
    rng = [x for x in range(-LB, LB + 1) if x]
    for lin in product(rng, repeat=3):
        if lin[0] < 0 or gcd(gcd(abs(lin[0]), abs(lin[1])), abs(lin[2])) != 1:
            continue
        for w in product(range(-WB, WB + 1), repeat=3):
            # W vanishes on Lambda iff w is parallel to lin
            cr = (w[1] * lin[2] - w[2] * lin[1], w[2] * lin[0] - w[0] * lin[2], w[0] * lin[1] - w[1] * lin[0])
            if cr == (0, 0, 0):
                continue
            C = core(list(lin), list(w)); n += 1
            if F(C["M"]) == C["Ls"] + F(C["nv0"], 2):
                eqA += 1
                i0, rho = geometry(list(lin), list(w))
                if i0 is None or rho != 1:
                    bad += 1; print("LEMMA E FAILS:", lin, w, C)
                if C["ratio"] == F(3, 2):
                    eq32 += 1
                    if len(ex) < 5:
                        ex.append((lin, w))
    print(f"generic |lin|<={LB}, |w|<={WB}: {n} cases; M = L*+||v0||/2 in {eqA}; Lemma E failures {bad}; "
          f"ratio exactly 3/2 in {eq32}; examples {ex}")


if __name__ == "__main__":
    if sys.argv[1] == "generic":
        generic_test(int(sys.argv[2]), int(sys.argv[3]))
        sys.exit(0)
    # G: generic extremal example
    G = core([8, 1, 5], [0, 1, 1])
    print("generic lin=(8,1,5) w=(0,1,1):", {k: (str(v) if isinstance(v, F) else v) for k, v in G.items()})
    assert G["ratio"] == F(3, 2), "generic example does not attain 3/2"
    i0, rho = geometry([8, 1, 5], [0, 1, 1])
    print("  dominant", i0, "rho", rho)

    X = int(sys.argv[1])
    spf = R.sieve(X + 2)
    nsq = badSq = 0; mxsq = F(0); mxsqrow = None
    n = 0; npar = 0; nrh = 0; eq = 0; badR = 0; badV = 0; mxrh = F(0); mx = F(0); mxrow = None
    for a, b, fa, fb, fc in R.gen(X, spf):
        c = a + b
        side = {**{p: 'a' for p in fa}, **{p: 'b' for p in fb}, **{p: 'c' for p in fc}}
        P = sorted(side)
        ex = {**fa, **fb, **fc}
        cp = lambda m, f, p: m * f.get(p, 0) // p
        lin = [cp(a, fa, p) + cp(b, fb, p) - cp(c, fc, p) for p in P]
        w = [a * cp(b, fb, p) - b * cp(a, fa, p) for p in P]
        C = core(lin, w)
        n += 1
        if C["ratio"] > mx:
            mx, mxrow = C["ratio"], (a, b, c)
        if C["ratio"] == F(3, 2):
            eq += 1; print("EQUALITY 3/2:", a, b, c)
        i0, rho = geometry(lin, w)
        if i0 is not None:
            npar += 1
            if C["M"] > C["nv0"]:   # case (ii): shape-refined bound M <= L* + ||v0|| rho/(1+rho)
                nsq += 1
                bnd = C["Ls"] + F(C["nv0"]) * rho / (1 + rho)
                if F(C["M"]) > bnd:
                    badSq += 1; print("SQUARE BOUND FAILS:", a, b, c, C["M"], bnd)
                rb = bnd / max(C["Ls"], F(C["lam1"]))
                if rb > mxsq:
                    mxsq, mxsqrow = rb, (a, b, c)
        if rho == 1:
            nrh += 1
            emax = max(ex.values())
            fam1 = (a == 1)
            if C["nv0"] > emax or (fam1 and C["nv0"] != 1):
                badR += 1; print("LEMMA R FAILS:", a, b, c, C["nv0"], emax)
            mxrh = max(mxrh, C["ratio"])
            print("rhombus:", a, b, c, "v0", C["v0"], "L*", C["Ls"], "M", C["M"], "ratio", float(C["ratio"]))
        if a > 1:   # family (2): Lemma V
            for p in P:
                if vp(C["Delta"], p) < ex[p] - 1:
                    badV += 1; print("LEMMA V FAILS:", a, b, c, p, vp(C["Delta"], p), ex[p])
    print(f"X={X}: {n} triples; parallelogram {npar}; rhombus {nrh}; Lemma R failures {badR}; Lemma V failures {badV}; "
          f"equality cases {eq}; max ratio {float(mx):.6f} at {mxrow}; max ratio over rhombus cases {float(mxrh):.6f}")
    print(f"  parallelogram + case (ii): {nsq}; square-bound failures {badSq}; max bound/max(L*,lambda1) "
          f"{float(mxsq):.6f} at {mxsqrow}")
