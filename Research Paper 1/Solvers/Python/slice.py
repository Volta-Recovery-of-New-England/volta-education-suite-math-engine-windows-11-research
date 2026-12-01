import sys, time, math
import os
import numpy as np
from math import gcd
from flint import fmpz_mat, fmpz
from scipy.optimize import milp, LinearConstraint, Bounds, linprog
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

def factor(n):
    from flint import fmpz
    return {int(p): int(e) for p, e in fmpz(n).factor()} if n > 1 else {}
def coef(n, p, f): return n * f.get(p, 0) // p

def setup(a, b):
    c = a + b
    fa, fb, fc = factor(a), factor(b), factor(c)
    P = sorted(set(fa) | set(fb) | set(fc))
    lin = [coef(a,p,fa)+coef(b,p,fb)-coef(c,p,fc) for p in P]
    w = [a*coef(b,p,fb)-b*coef(a,p,fa) for p in P]
    r = len(P)
    M = [lin[:], w[:]]
    U = [[int(i == j) for j in range(r)] for i in range(r)]
    def colop(j, k, q):  # col_j -= q col_k
        for row in M: row[j] -= q*row[k]
        for row in U: row[j] -= q*row[k]
    def swap(j, k):
        for row in M: row[j], row[k] = row[k], row[j]
        for row in U: row[j], row[k] = row[k], row[j]
    for i, piv in enumerate((0, 1)):
        while True:
            nz = [j for j in range(piv, r) if M[i][j] != 0]
            if len(nz) <= 1: break
            j0 = min(nz, key=lambda j: abs(M[i][j]))
            for j in nz:
                if j != j0: colop(j, j0, M[i][j] // M[i][j0])
        nz = [j for j in range(piv, r) if M[i][j] != 0]
        swap(piv, nz[0])
    assert all(M[0][j] == 0 for j in range(1, r)) and all(M[1][j] == 0 for j in range(2, r))
    dex = abs(M[1][1]); s = 1 if M[1][1] > 0 else -1
    x0 = [s*U[p][1] for p in range(r)]
    B = [[U[p][j] for p in range(r)] for j in range(2, r)]   # rows = kernel vectors
    Bl = fmpz_mat(B).lll()
    B = [[int(Bl[i, j]) for j in range(r)] for i in range(Bl.nrows())]
    assert sum(l*x for l, x in zip(lin, x0)) == 0 and sum(v*x for v, x in zip(w, x0)) == dex
    return P, lin, w, dex, x0, B

def milp_min(a, b, k=1):
    P, lin, w, dex, x0, B = setup(a, b)
    r, d = len(P), len(B)
    Bt = np.array(B, dtype=float).T   # r x d
    x0a = k*np.array(x0, dtype=float)
    # vars: y (d) , t ; minimize t ; -t <= x0+By <= t
    A = np.zeros((2*r, d+1)); lo = np.full(2*r, -np.inf); hi = np.zeros(2*r)
    A[:r, :d] = Bt; A[:r, d] = -1; hi[:r] = -x0a
    A[r:, :d] = -Bt; A[r:, d] = -1; hi[r:] = x0a
    res = milp(c=np.r_[np.zeros(d), 1.0], constraints=LinearConstraint(A, lo, hi), integrality=np.r_[np.ones(d), 0],
               bounds=Bounds(np.r_[np.full(d, -1e9), 0], np.r_[np.full(d, 1e9), 1e12]), options={"time_limit": 120, "mip_rel_gap": 0})
    if res.x is None: return None, None, res.message
    y = np.round(res.x[:d]).astype(object)
    x = [k*x0[p] + sum(int(y[i])*B[i][p] for i in range(d)) for p in range(r)]
    return max(abs(v) for v in x), x, res.message

if __name__ == "__main__":
    for s in sys.argv[1:]:
        a, b = map(int, s.split("+"))
        t = time.time()
        n, x, msg = milp_min(a, b)
        print(f"{a}+{b}: MILP min over W=+Delta slice = {n}  ({time.time()-t:.1f}s) {msg}  x={x}", flush=True)
