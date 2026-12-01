"""Knuth (1975) tree-size estimator for the slice branch and bound (same tree as PastenSlice.Feasible / route3).
A random probe from the root multiplies the branching counts along its path; the mean over probes is an unbiased
estimate of the node count of the full infeasibility tree at norm m. Float LP bounds (estimation only).
Usage: knuth_est.py a+b m [probes] [k]"""
import sys, os, math, random, statistics
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import linprog
from slice import setup


def probe(G, hi_vec, d, rng):
    y = [0]*d
    est, wgt, j = 0.0, 1.0, d-1
    while True:
        est += wgt
        h = hi_vec - G[:, j+1:] @ np.array(y[j+1:], float) if j+1 < d else hi_vec.copy()
        A = G[:, :j+1]
        r1 = linprog(-np.eye(j+1)[j], A_ub=A, b_ub=h, bounds=[(None, None)]*(j+1), method="highs")
        if r1.status != 0:
            return est
        r2 = linprog(np.eye(j+1)[j], A_ub=A, b_ub=h, bounds=[(None, None)]*(j+1), method="highs")
        lo, hi = math.ceil(r2.x[j] - 1e-9), math.floor(r1.x[j] + 1e-9)
        cnt = hi - lo + 1
        if cnt <= 0 or j == 0:
            return est
        wgt *= cnt
        y[j] = rng.randint(lo, hi)
        j -= 1


def estimate(a, b, m, probes=400, k=1, seed=1):
    P, lin, w, dex, x0, B = setup(a, b)
    r, d = len(x0), len(B)
    G = np.array([[B[j][p] for j in range(d)] for p in range(r)] + [[-B[j][p] for j in range(d)] for p in range(r)], float)
    hv = np.array([m - k*x0[p] for p in range(r)] + [m + k*x0[p] for p in range(r)], float)
    rng = random.Random(seed)
    xs = [probe(G, hv, d, rng) for _ in range(probes)]
    # spread: means of 8 independent batches
    bs = [statistics.fmean(xs[i::8]) for i in range(8)]
    return statistics.fmean(xs), min(bs), max(bs), d


if __name__ == "__main__":
    a, b = map(int, sys.argv[1].split("+")); m = int(sys.argv[2])
    probes = int(sys.argv[3]) if len(sys.argv) > 3 else 400
    k = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    mean, lo, hi, d = estimate(a, b, m, probes, k)
    print(f"{a}+{b} m={m} k={k} d={d}: estimated nodes {mean:.3g} (batch means {lo:.3g} .. {hi:.3g}), {probes} probes", flush=True)
