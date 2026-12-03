"""Adversarial generic test of Theorem A, A', B, Corollary B' (sum form), Lemma E, Proposition Q, Proposition G.
Written 2026-12-01 from the statements only, with NO code shared with r3_sharp.py / r3_exact.py / dual_face.py:
 - L1 by PRIMAL vertex enumeration of {lin.x = 0} cap [-1,1]^r (vertices: r-1 coordinates at +-1), exact Fractions
   (the existing code uses the dual breakpoint formula);
 - Lambda basis by LLL of [I | K lin]; Delta = gcd of W on that basis;
 - M, lambda_i by brute-force box enumeration (no reduction theory), v0 = (lin x w)/gcd for r = 3;
 - body shape (r = 3): parallelogram iff the polygon has 4 vertices; rhombus iff its vertex set is {+-e, +-z*}.
Usage: gen_check.py r3 LMAX WMAX | gen_check.py r4 SAMPLES LMAX WMAX SEED | gen_check.py G"""
import sys, math, itertools, random
from fractions import Fraction as F
from flint import fmpz_mat


def gcdl(v):
    g = 0
    for t in v:
        g = math.gcd(g, int(t))
    return g


def lattice_basis(lin):
    r = len(lin)
    K = 10 ** 12
    L = fmpz_mat([[int(i == j) for j in range(r)] + [K * lin[i]] for i in range(r)]).lll()
    B = [[int(L[i, j]) for j in range(r)] for i in range(r) if int(L[i, r]) == 0]
    assert len(B) == r - 1
    return B


def vertices(lin):
    """vertices of P = {lin.x = 0} cap [-1,1]^r (exact): r-1 coordinates at +-1, the last solved (needs lin_i != 0)."""
    r = len(lin); V = set()
    for i in range(r):
        if lin[i] == 0:
            continue
        others = [j for j in range(r) if j != i]
        for signs in itertools.product((-1, 1), repeat=r - 1):
            s = sum(lin[j] * sg for j, sg in zip(others, signs))
            xi = F(-s, lin[i])
            if abs(xi) <= 1:
                x = [F(0)] * r
                for j, sg in zip(others, signs):
                    x[j] = F(sg)
                x[i] = xi
                V.add(tuple(x))
    if any(l == 0 for l in lin):      # coordinates with lin_i = 0 are free in [-1,1]: vertices have them at +-1 too
        V = {v for v in V}
    return V


def box_vectors(lin, T):
    """all x in Z^r, lin.x = 0, 0 < ||x|| <= T (solve the coordinate with largest |lin|)."""
    r = len(lin); i = max(range(r), key=lambda k: abs(lin[k])); others = [j for j in range(r) if j != i]
    out = []
    for ys in itertools.product(range(-T, T + 1), repeat=r - 1):
        s = sum(lin[j] * y for j, y in zip(others, ys))
        if s % lin[i]:
            continue
        xi = -s // lin[i]
        if abs(xi) <= T:
            x = [0] * r
            for j, y in zip(others, ys):
                x[j] = y
            x[i] = xi
            if any(x):
                out.append(x)
    return out


def rank(vs):
    return fmpz_mat(vs).rank() if vs else 0


def minima(vs, m):
    vs = sorted(vs, key=lambda x: max(map(abs, x))); ch = []; sups = []
    for x in vs:
        if rank(ch + [x]) > len(ch):
            ch.append(x); sups.append(max(map(abs, x)))
            if len(ch) == m:
                break
    return ch, sups


def analyse(lin, w, T):
    r = len(lin)
    B = lattice_basis(lin)
    Wb = [sum(a * b for a, b in zip(w, v)) for v in B]
    D = gcdl(Wb)
    if D == 0:
        return None                                 # W identically 0 on Lambda
    V = vertices(lin)
    L1 = max(sum(F(wi) * xi for wi, xi in zip(w, x)) for x in V)
    Ls = F(D) / L1
    vs = box_vectors(lin, T)
    adm = [x for x in vs if sum(a * b for a, b in zip(w, x)) != 0]
    if not adm:
        return "T"
    M = min(max(map(abs, x)) for x in adm)
    vs = [x for x in vs if max(map(abs, x)) <= M]  # minima of Lambda up to M suffice for the checks
    return dict(B=B, D=D, L1=L1, Ls=Ls, M=M, vs=vs, V=V)


def r3(LMAX, WMAX):
    cnt = dict(cases=0, Aprime=0, A=0, Eq=0, Eq_not_rhombus=0, Q=0, Qcases=0, r32=0, rmax=F(0), T=0)
    arg = None
    rng = range(-LMAX, LMAX + 1)
    for lin in itertools.product(rng, repeat=3):
        if gcdl(lin) != 1 or lin <= tuple(-t for t in lin) or 0 in lin:
            continue
        for w in itertools.product(range(-WMAX, WMAX + 1), repeat=3):
            res = analyse(list(lin), list(w), 40)
            if res is None:
                continue
            if res == "T":
                cnt['T'] += 1; continue
            cnt['cases'] += 1
            M, Ls = res['M'], res['Ls']
            cr = [lin[1] * w[2] - lin[2] * w[1], lin[2] * w[0] - lin[0] * w[2], lin[0] * w[1] - lin[1] * w[0]]
            g = gcdl(cr); v0 = [t // g for t in cr]; nv0 = max(map(abs, v0))
            lam1 = min([max(map(abs, x)) for x in res['vs']])
            short = [x for x in res['vs'] if max(map(abs, x)) == lam1]
            case_i = any(sum(a * b for a, b in zip(w, x)) != 0 for x in short)
            if M > Ls + F(nv0, 2):
                cnt['Aprime'] += 1; print("A' VIOLATION", lin, w, M, Ls, nv0)
            if not case_i and not (Ls <= M <= 2 * Ls and nv0 == lam1):
                cnt['A'] += 1; print("A VIOLATION", lin, w)
            if case_i and M != lam1:
                cnt['A'] += 1; print("A(i) VIOLATION", lin, w)
            ratio = F(M) / max(Ls, lam1)
            if ratio > cnt['rmax']:
                cnt['rmax'] = ratio; arg = (lin, w, M, Ls, lam1)
            if ratio >= F(3, 2):
                cnt['r32'] += 1
            V = res['V']
            if M == Ls + F(nv0, 2):
                cnt['Eq'] += 1
                e = [F(t, nv0) for t in v0]
                zst = max(V, key=lambda x: sum(F(wi) * xi for wi, xi in zip(w, x)))
                rh = {tuple(e), tuple(-t for t in e), zst, tuple(-t for t in zst)}
                if set(V) != rh:
                    cnt['Eq_not_rhombus'] += 1; print("LEMMA E VIOLATION", lin, w)
            # Proposition Q: parallelogram (dominant coordinate) and case (ii)
            i0 = max(range(3), key=lambda k: abs(lin[k]))
            j, k = [t for t in range(3) if t != i0]
            if abs(lin[i0]) >= abs(lin[j]) + abs(lin[k]) and not case_i:
                cnt['Qcases'] += 1
                tt = F(w[i0], lin[i0]); rj = abs(w[j] - tt * lin[j]); rk = abs(w[k] - tt * lin[k])
                rho = min(rj, rk) / max(rj, rk)
                if M > Ls + nv0 * rho / (1 + rho):
                    cnt['Q'] += 1; print("PROP Q VIOLATION", lin, w, M, Ls, nv0, rho)
    cnt['rmax'] = f"{float(cnt['rmax']):.6f} at {arg}"
    print(cnt)


def r4(N, LMAX, WMAX, seed):
    random.seed(seed)
    cnt = dict(cases=0, B=0, Bj=0, Bp=0, T=0, maxC=F(0))
    arg = None
    for _ in range(N):
        lin = [random.choice([t for t in range(-LMAX, LMAX + 1) if t]) for _ in range(4)]
        if gcdl(lin) != 1:
            continue
        w = [random.randint(-WMAX, WMAX) for _ in range(4)]
        res = analyse(lin, w, 14)
        if res is None:
            continue
        if res == "T":
            cnt['T'] += 1; continue
        M, Ls = res['M'], res['Ls']
        # successive minima of Lambda (rank 3) and Lambda_0 (rank 2) among vectors of norm <= Tm
        Tm = 14
        allv = box_vectors(lin, Tm)
        ch, lam = minima(allv, 3)
        l0v = [x for x in allv if sum(a * b for a, b in zip(w, x)) == 0]
        ch0, lam0 = minima(l0v, 2)
        if len(lam) < 3 or len(lam0) < 2:
            cnt['T'] += 1; continue
        cnt['cases'] += 1
        if M > max(lam[1], 6 * Ls):
            cnt['B'] += 1; print("THEOREM B VIOLATION", lin, w, M, lam, Ls)
        Wc = [sum(a * b for a, b in zip(w, x)) for x in ch]
        j = next(i for i in range(3) if Wc[i] != 0) + 1
        if M > lam[j - 1] or (j == 1 and M != lam[0]) or (j == 3 and M > 6 * Ls):
            cnt['Bj'] += 1; print("THEOREM B(j) VIOLATION", lin, w, M, lam, j, Ls)
        if M > Ls + F(lam0[0] + lam0[1], 2):
            cnt['Bp'] += 1; print("COROLLARY B' (sum form) VIOLATION", lin, w, M, Ls, lam0)
        C = F(M) / max(Ls, lam[0])
        if C > cnt['maxC']:
            cnt['maxC'] = C; arg = (lin, w, M, Ls, lam[0], lam0)
    cnt['maxC'] = f"{float(cnt['maxC']):.4f} at {arg}"
    print(cnt)


if __name__ == "__main__":
    if sys.argv[1] == "G":
        res = analyse([8, 1, 5], [0, 1, 1], 20)
        print("Prop G:", {k: res[k] for k in ('D', 'L1', 'Ls', 'M')}, "v0 =",
              [1 * 5 - 1 * 1, 5 * 0 - 8 * 1, 8 * 1 - 1 * 0])
    elif sys.argv[1] == "r3":
        r3(int(sys.argv[2]), int(sys.argv[3]))
    else:
        r4(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]))
