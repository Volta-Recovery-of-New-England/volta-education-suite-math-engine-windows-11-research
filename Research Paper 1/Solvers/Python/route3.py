"""Route 3: float HiGHS LPs, but every range/prune is justified by an exact dual certificate checked in Fractions.
max y_j <= h.lam whenever lam >= 0, G^T lam = e_j ; infeasible if lam >= 0, G^T lam = 0, 1.lam = 1, h.lam < 0 (Farkas)."""
import sys, os, time, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from fractions import Fraction as F
from scipy.optimize import linprog
from slice import setup

def lbreal(lin, w, dex):
    L1 = min(sum(abs(F(w[i]) - F(w[j], lin[j])*lin[i]) for i in range(len(w))) for j in range(len(w)) if lin[j])
    return F(dex) / L1

def solve_exact(cols, rhs):
    """Exact solution of sum_i lam_i cols[i] = rhs (any shape; free variables set to 0); None if inconsistent."""
    n, s = len(rhs), len(cols)
    A = [[F(cols[i][k]) for i in range(s)] + [F(rhs[k])] for k in range(n)]
    piv_cols, row = [], 0
    for c in range(s):
        pr = next((q for q in range(row, n) if A[q][c] != 0), None)
        if pr is None: continue
        A[row], A[pr] = A[pr], A[row]
        for q in range(n):
            if q != row and A[q][c] != 0:
                f = A[q][c] / A[row][c]; A[q] = [x - f*y for x, y in zip(A[q], A[row])]
        piv_cols.append(c); row += 1
        if row == n: break
    if any(A[q][s] != 0 for q in range(row, n)): return None
    lam = [F(0)]*s
    for q, c in enumerate(piv_cols): lam[c] = A[q][s] / A[q][c]
    return lam

def cert_from(mu, Gi, hi, rhs, need):
    """Exact dual multipliers on the support of the float multipliers (then on top-'need' rows); lam >= 0 required."""
    order = sorted(range(len(mu)), key=lambda i: -abs(mu[i]))
    supp = [i for i in order if mu[i] > 1e-9 * max(1.0, max(abs(m) for m in mu))]
    for rows in (supp, order[:need], supp[:need]):
        if not rows: continue
        lam = solve_exact([Gi[i] for i in rows], rhs)
        if lam is not None and all(l >= 0 for l in lam): return lam, rows
    return None

def feasible(x0, B, k, m, st):
    r, d = len(x0), len(B)
    Gi = [[B[j][p] for j in range(d)] for p in range(r)] + [[-B[j][p] for j in range(d)] for p in range(r)]
    hi = [m - k*x0[p] for p in range(r)] + [m + k*x0[p] for p in range(r)]
    G = np.array(Gi, float)
    y = [0]*d
    def dfs(j):
        st["nodes"] += 1
        hh = [F(hi[i]) - sum(F(Gi[i][l])*y[l] for l in range(j+1, d)) for i in range(2*r)]
        Gj = [row[:j+1] for row in Gi]
        hf = np.array([float(v) for v in hh])
        bounds = []
        for sgn in (1, -1):   # sgn=1: max y_j ; sgn=-1: min y_j
            res = linprog(-sgn*np.eye(j+1)[j], A_ub=G[:, :j+1], b_ub=hf, bounds=[(None, None)]*(j+1), method="highs")
            if res.status == 2:
                # Farkas: min s s.t. Gz - s <= h ; dual lam >= 0, G^T lam = 0, 1.lam = 1, s* = -h.lam
                A2 = np.hstack([G[:, :j+1], -np.ones((2*r, 1))])
                res2 = linprog(np.eye(j+2)[j+1], A_ub=A2, b_ub=hf, bounds=[(None, None)]*(j+2), method="highs")
                mu = -res2.ineqlin.marginals
                cols = [Gj[i] + [1] for i in range(2*r)]
                c = cert_from(mu, cols, hh, [0]*(j+1) + [1], j+2)
                if c and -sum(l*hh[i] for l, i in zip(*c)) > 0:
                    st["farkas"] += 1; return False
                st["uncert"] += 1; raise RuntimeError("no exact Farkas certificate")
            assert res.status == 0, res.message
            mu = -res.ineqlin.marginals
            c = cert_from(mu, Gj, hh, [sgn*(1 if t == j else 0) for t in range(j+1)], j+1)
            if not c: st["uncert"] += 1; raise RuntimeError("no exact dual certificate")
            bounds.append(sgn*sum(l*hh[i] for l, i in zip(*c)))   # exact: max <= U, min >= L
            st["certs"] += 1
        U, L = bounds
        lo, hi_ = math.ceil(L), math.floor(U)
        for v in range(lo, hi_+1):
            y[j] = v
            if j == 0:
                x = [k*x0[p] + sum(y[i]*B[i][p] for i in range(d)) for p in range(r)]
                if max(abs(t) for t in x) <= m: return x
                continue
            got = dfs(j-1)
            if got: return got
        y[j] = 0
        return False
    return dfs(d-1)

if __name__ == "__main__":
    for s in sys.argv[1:]:
        ab, n = s.split(":"); a, b = map(int, ab.split("+")); n = int(n); t = time.time()
        P, lin, w, dex, x0, B = setup(a, b); lr = lbreal(lin, w, dex)
        st = {"nodes": 0, "certs": 0, "farkas": 0, "uncert": 0}
        try:
            wit = None; ok = True; k = 1
            while math.ceil(k*lr) <= n:
                if math.ceil(k*lr) <= n-1 and feasible(x0, B, k, n-1, st): ok = False; break
                if wit is None: wit = feasible(x0, B, k, n, st) or None
                k += 1
            good = ok and wit is not None and sum(l*x for l, x in zip(lin, wit)) == 0 and sum(v*x for v, x in zip(w, wit)) != 0 and max(map(abs, wit)) == n
            verdict = "CERTIFIED" if good else "FAILED"
        except RuntimeError as e:
            verdict = f"INCOMPLETE ({e})"
        print(f"{a}+{b}: {verdict} min {n} (slices 1..{k-1}; {st['nodes']} nodes, {st['certs']} exact dual bounds, {st['farkas']} exact Farkas prunes; {time.time()-t:.1f}s)", flush=True)
