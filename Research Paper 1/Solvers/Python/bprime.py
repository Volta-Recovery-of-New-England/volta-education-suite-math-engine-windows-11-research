"""Exact test of Corollary B' (M <= L* + (1/2) sum_{i=1}^{n-1} lambda_i(Lambda_0), n = r - 1) on rows the cheap
lambda_1 test of theorem_check.py did not settle. Target T = 2 (M - L*) (exact Fraction).
Radius doubling t = 1, 2, 4, ..., floor(T): enumerate every v in Lambda_0 with sup(v) <= t (Fincke-Pohst on the LLL
kernel basis in the l2 ball of radius sqrt(r) t, floating point only for pruning with slack; each candidate's sup is
computed in integers). Greedy by sup with exact rank (flint) gives d independent vectors whose sups are exactly
lambda_1..lambda_d (all minima <= t); the others are >= t + 1. Lower bound S = sum + (n-1-d)(t+1).
 S >= T: holds (settled). d = n-1: sum is exact, so S < T would be a VIOLATION. Node budget exceeded: untested.
Usage: bprime.py unsettled.tsv out.tsv [node_budget]"""
import sys, csv, math, time
import os
from fractions import Fraction as F
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dual_face import setup, dual
from lambda0 import kernel_basis
from flint import fmpz_mat


class Budget(Exception):
    pass


def enum_box(B, t, budget):
    """all nonzero v (up to sign) in span_Z(B) with sup(v) <= t."""
    d, r = len(B), len(B[0])
    Bf = [[float(v) for v in b] for b in B]
    bs, mu = [], [[0.0] * d for _ in range(d)]
    for i in range(d):
        v = Bf[i][:]
        for j in range(i):
            mu[i][j] = sum(Bf[i][s] * bs[j][s] for s in range(r)) / sum(x * x for x in bs[j])
            v = [v[s] - mu[i][j] * bs[j][s] for s in range(r)]
        bs.append(v)
    nb = [sum(x * x for x in v) for v in bs]
    R2 = r * t * t * (1 + 1e-9) + 1e-6
    out, y, nodes = [], [0] * d, [0]

    def rec(k, partial):
        c = -sum(y[i] * mu[i][k] for i in range(k + 1, d))
        rem = R2 - partial
        if rem < 0:
            return
        h = math.sqrt(rem / nb[k])
        for v in range(math.ceil(c - h), math.floor(c + h) + 1):
            nodes[0] += 1
            if nodes[0] > budget:
                raise Budget
            y[k] = v
            q = partial + (v - c) ** 2 * nb[k]
            if k == 0:
                if any(y):
                    x = [sum(y[i] * B[i][s] for i in range(d)) for s in range(r)]
                    if max(abs(s) for s in x) <= t:
                        out.append(x)
            else:
                rec(k - 1, q)
        y[k] = 0

    rec(d - 1, 0.0)
    return out, nodes[0]


def minima(vecs, m):
    vecs.sort(key=lambda x: max(abs(s) for s in x))
    chosen, sups = [], []
    for x in vecs:
        if fmpz_mat(chosen + [x]).rank() > len(chosen):
            chosen.append(x); sups.append(max(abs(s) for s in x))
            if len(chosen) == m:
                break
    return sups


if __name__ == "__main__":
    rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
    budget = int(sys.argv[3]) if len(sys.argv) > 3 else 2 * 10 ** 6
    cnt = {"holds": 0, "VIOLATION": 0, "budget": 0}
    with open(sys.argv[2], "w") as fo:
        fo.write("a\tb\tr\tM\tLstar\tT\tt_final\td\tminima\tlower_sum\tstatus\tnodes\tsec\n")
        for row in rows:
            a, b, M = int(row["a"]), int(row["b"]), int(row["M"])
            S = setup(a, b); best, _ = dual(S)
            L = F(S['delta']) / best
            r = len(S['lin']); m = r - 2
            T = 2 * (M - L)
            Bk = kernel_basis(S['lin'], S['w'])
            t0 = time.time(); tot = 0; t = 1; status = "budget"; sups = []; lower = 0
            U = math.floor(T)
            try:
                while True:
                    t = min(t, U)
                    vecs, nd = enum_box(Bk, t, budget - tot); tot += nd
                    sups = minima(vecs, m)
                    lower = sum(sups) + (m - len(sups)) * (t + 1)
                    if lower >= T:
                        status = "holds"; break
                    if len(sups) == m or t == U:
                        # all minima known exactly (or every missing one is >= U + 1 > T, which would have held)
                        status = "VIOLATION"; break
                    t *= 2
            except Budget:
                pass
            cnt[status] += 1
            fo.write(f"{a}\t{b}\t{r}\t{M}\t{float(L):.6f}\t{float(T):.6f}\t{t}\t{len(sups)}\t{','.join(map(str, sups))}"
                     f"\t{lower}\t{status}\t{tot}\t{time.time() - t0:.2f}\n")
            fo.flush()
    print(cnt)
