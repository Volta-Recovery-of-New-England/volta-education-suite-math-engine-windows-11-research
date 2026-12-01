"""lambda_1 of Lambda_0 = {x in Z^r : lin.x = 0, w.x = 0} in the sup norm, searched only below the certified M.
Kernel basis: LLL of [I_r | K lin | K w] (K huge); rows with zero tail are a saturated basis of Lambda_0 (rank r-2).
Fincke-Pohst on that basis with l2 radius^2 = r U^2, U = current best sup - 1 (start M - 1); floating GS only prunes
(1e-9 relative slack), every candidate is checked exactly (lin.x = w.x = 0 in integers). Returns lam0 = min sup over
nonzero vectors with sup < M, or None if there is none (then lam0 >= M, every vector of norm < M of Lambda is 0,
i.e. lambda_1(Lambda) = M, case j = 1 of Theorem B).
Then lambda_1(Lambda) = min(M, lam0) (vectors of Lambda with norm < M have W = 0, so lie in Lambda_0).
Usage: lambda0.py va.tsv out.tsv [maxrows]  (va.tsv from verify_analyze.py)."""
import sys, csv, math, time
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dual_face import setup
from flint import fmpz_mat


def kernel_basis(lin, w):
    r = len(lin)
    K = 10 ** 40
    rows = [[int(i == j) for j in range(r)] + [K * lin[i], K * w[i]] for i in range(r)]
    L = fmpz_mat(rows).lll()
    out = []
    for i in range(r):
        row = [int(L[i, j]) for j in range(r + 2)]
        if row[r] == 0 and row[r + 1] == 0:
            out.append(row[:r])
    assert len(out) == r - 2, (len(out), r)
    return out


def min_sup_below(B, M):
    """min sup norm of nonzero v in span_Z(B) with sup < M, or None."""
    if not B:
        return None, 0
    d, r = len(B), len(B[0])
    Bf = [[float(v) for v in b] for b in B]
    # Gram-Schmidt
    bs, mu = [], [[0.0] * d for _ in range(d)]
    for i in range(d):
        v = Bf[i][:]
        for j in range(i):
            mu[i][j] = sum(Bf[i][t] * bs[j][t] for t in range(r)) / sum(x * x for x in bs[j])
            v = [v[t] - mu[i][j] * bs[j][t] for t in range(r)]
        bs.append(v)
    nb = [sum(x * x for x in v) for v in bs]
    best = [M]                     # current bound: want sup < best[0]
    for i in range(d):             # seed with basis vectors and +-b_i +- b_j (upper bounds; enumeration stays exact)
        best[0] = min(best[0], max(abs(t) for t in B[i]))
        for j in range(i):
            for s in (1, -1):
                best[0] = min(best[0], max(abs(B[i][t] + s * B[j][t]) for t in range(r)))
    nodes = [0]
    y = [0] * d

    def rec(k, partial):           # partial = sum_{i>k} squared GS contributions
        U = best[0] - 1
        R2 = r * U * U * (1 + 1e-9) + 1e-6
        c = -sum(y[i] * mu[i][k] for i in range(k + 1, d))
        rem = R2 - partial
        if rem < 0:
            return
        h = math.sqrt(rem / nb[k])
        for v in range(math.ceil(c - h), math.floor(c + h) + 1):
            nodes[0] += 1
            y[k] = v
            q = partial + (v - c) ** 2 * nb[k]
            if k == 0:
                if any(y):
                    x = [sum(y[i] * B[i][t] for i in range(d)) for t in range(r)]
                    s = max(abs(t) for t in x)
                    if s < best[0]:
                        best[0] = s
            else:
                rec(k - 1, q)
        y[k] = 0

    rec(d - 1, 0.0)
    return (best[0] if best[0] < M else None), nodes[0]


if __name__ == "__main__":
    va, op = sys.argv[1], sys.argv[2]
    lim = int(sys.argv[3]) if len(sys.argv) > 3 else 10 ** 9
    rows = list(csv.DictReader(open(va), delimiter="\t"))[:lim]
    with open(op, "w") as fo:
        fo.write("a\tb\tr\tM\tLstar\tlam0_belowM\tlam1_Lambda\tj1\tM_over_max\tnodes\tsec\n")
        for row in rows:
            a, b, M, L = int(row["a"]), int(row["b"]), int(row["M"]), float(row["Lstar"])
            S = setup(a, b)
            lin, w = S['lin'], S['w']
            t = time.time()
            Bk = kernel_basis(lin, w)
            for v in Bk:
                assert sum(p * q for p, q in zip(lin, v)) == 0 and sum(p * q for p, q in zip(w, v)) == 0
            lam0, nodes = min_sup_below(Bk, M)
            lam1 = M if lam0 is None else min(M, lam0)
            fo.write(f"{a}\t{b}\t{len(lin)}\t{M}\t{L:.6f}\t{'' if lam0 is None else lam0}\t{lam1}\t{int(lam0 is None)}"
                     f"\t{M / max(L, lam1):.6f}\t{nodes}\t{time.time() - t:.3f}\n")
            fo.flush()
