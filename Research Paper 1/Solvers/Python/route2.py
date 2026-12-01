"""Independent second route: flint HNF/LLL + HiGHS LP ranges (outward margins), own DFS; checks min feasible and min-1 infeasible on every slice."""
import sys, os, time, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from fractions import Fraction as F
from scipy.optimize import linprog
from slice import setup
def lbreal(lin, w, dex):
    L1 = min(sum(abs(F(w[i]) - F(w[j], lin[j])*lin[i]) for i in range(len(w))) for j in range(len(w)) if lin[j])
    return F(dex) / L1
def feasible(x0, B, k, m, stats):
    r, d = len(x0), len(B)
    G = np.vstack([np.array(B, float).T, -np.array(B, float).T])
    h = np.r_[m - k*np.array(x0, float), m + k*np.array(x0, float)]
    y = [0]*d
    def dfs(j):
        stats[0] += 1
        hh = h - (G[:, j+1:] @ np.array(y[j+1:], float) if j+1 < d else 0)
        rng = []
        for sgn in (1, -1):
            c = np.zeros(j+1); c[j] = sgn
            res = linprog(c, A_ub=G[:, :j+1], b_ub=hh, bounds=[(None, None)]*(j+1), method="highs")
            if res.status == 2: return False
            assert res.status == 0, res.message
            rng.append(sgn*res.fun)
        lo, hi = rng
        lo = math.ceil(lo - 1e-6*(1+abs(lo))); hi = math.floor(hi + 1e-6*(1+abs(hi)))
        for v in range(lo, hi+1):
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
        P, lin, w, dex, x0, B = setup(a, b); lr = lbreal(lin, w, dex); stats = [0]
        wit = None; ok = True; k = 1
        while math.ceil(k*lr) <= n:
            if math.ceil(k*lr) <= n-1 and feasible(x0, B, k, n-1, stats): ok = False; print("  COUNTEREXAMPLE slice", k); break
            if wit is None: wit = feasible(x0, B, k, n, stats) or None
            k += 1
        good = ok and wit is not None and sum(l*x for l, x in zip(lin, wit)) == 0 and sum(v*x for v, x in zip(w, wit)) != 0
        print(f"{a}+{b}: {'CONFIRMED' if good else 'NOT CONFIRMED'} min {n} (slices 1..{k-1}; {stats[0]} nodes; {time.time()-t:.1f}s)", flush=True)
