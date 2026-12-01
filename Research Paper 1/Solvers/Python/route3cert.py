"""Route 3 with certificate export. For each a+b:n writes certs/<a>_<b>.gp, a PARI/GP-readable proof that n is the
minimal sup-norm of an integer x with lin.x = 0 and w.x != 0, checked independently by check_cert.gp.

File content: C = [a, b, n, x0, B, wit, S]
  x0  : row vector (lin.x0 = 0, w.x0 = Delta > 0); B: matrix whose rows are kernel vectors of both lin and w.
  wit : a derivation with lin.wit = 0, w.wit != 0, max |wit_i| = n.
  S   : for k = 1..K (K = largest k with k Delta / L1 <= n - 1), [k, T]: T proves no x = k x0 + y B with |x| <= n - 1.
  Node ["B", j, Uc, Lc, ch]: y_{j+1..d} fixed by the path; Uc, Lc = [[row, lam], ...] with lam >= 0 and
      sum lam G[row, 1..j] = +e_j (Uc), -e_j (Lc). Then L <= y_j <= U; ch = [[v, node], ...] for every integer v in
      [ceil L, floor U] (j = 1: ch = [], each v is checked directly).
  Node ["F", j, Fc]: lam >= 0, sum lam G[row, 1..j] = 0, sum lam h'[row] < 0 (Farkas: no y).
Rows of G (1-based): p = 1..r: +B[,p].y <= m - k x0_p ; r + p: -B[,p].y <= m + k x0_p, m = n - 1.
"""
import sys, os, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from fractions import Fraction as F
from scipy.optimize import linprog
from slice import setup
from route3 import lbreal, cert_from


def gp(v):
    if isinstance(v, F):
        return str(v.numerator) if v.denominator == 1 else f"{v.numerator}/{v.denominator}"
    return str(v)


def lamstr(c):
    lam, rows = c
    return "[" + ",".join(f"[{i+1},{gp(l)}]" for l, i in zip(lam, rows) if l != 0) + "]"


def tree(x0, B, k, m, st):
    """Certified infeasibility tree for slice k at norm m (raises if some point is feasible or a certificate fails)."""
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
        res = linprog(-np.eye(j+1)[j], A_ub=G[:, :j+1], b_ub=hf, bounds=[(None, None)]*(j+1), method="highs")
        if res.status == 2:
            A2 = np.hstack([G[:, :j+1], -np.ones((2*r, 1))])
            res2 = linprog(np.eye(j+2)[j+1], A_ub=A2, b_ub=hf, bounds=[(None, None)]*(j+2), method="highs")
            mu = -res2.ineqlin.marginals
            c = cert_from(mu, [Gj[i] + [1] for i in range(2*r)], hh, [0]*(j+1) + [1], j+2)
            if not (c and sum(l*hh[i] for l, i in zip(*c)) < 0):
                raise RuntimeError("no exact Farkas certificate")
            return f'["F",{j+1},{lamstr(c)}]'
        bounds, cs = [], []
        for sgn in (1, -1):
            if sgn == -1:
                res = linprog(np.eye(j+1)[j], A_ub=G[:, :j+1], b_ub=hf, bounds=[(None, None)]*(j+1), method="highs")
            assert res.status == 0, res.message
            mu = -res.ineqlin.marginals
            c = cert_from(mu, Gj, hh, [sgn*(1 if t == j else 0) for t in range(j+1)], j+1)
            if not c:
                raise RuntimeError("no exact dual certificate")
            bounds.append(sgn*sum(l*hh[i] for l, i in zip(*c)))
            cs.append(c)
        U, L = bounds
        ch = []
        for v in range(math.ceil(L), math.floor(U)+1):
            y[j] = v
            if j == 0:
                x = [k*x0[p] + sum(y[i]*B[i][p] for i in range(d)) for p in range(r)]
                if max(abs(t) for t in x) <= m:
                    raise RuntimeError(f"feasible point at norm {m}: not minimal")
                continue
            ch.append(f"[{v},{dfs(j-1)}]")
        y[j] = 0
        return f'["B",{j+1},{lamstr(cs[0])},{lamstr(cs[1])},[{",".join(ch)}]]'

    if d == 0:
        if max(abs(k*t) for t in x0) <= m:
            raise RuntimeError("feasible point")
        return '["B",0,[],[],[]]'
    return dfs(d-1)


def witness(x0, B, k, n):
    from route3 import feasible
    st = {"nodes": 0, "certs": 0, "farkas": 0, "uncert": 0}
    return feasible(x0, B, k, n, st)


if __name__ == "__main__":
    outdir = sys.argv[1]
    os.makedirs(outdir, exist_ok=True)
    for s in sys.argv[2:]:
        ab, n = s.split(":"); a, b = map(int, ab.split("+")); n = int(n); t = time.time()
        P, lin, w, dex, x0, B = setup(a, b)
        st = {"nodes": 0}
        try:
            lr = lbreal(lin, w, dex)
            K = 0
            while (K+1)*lr <= n-1:
                K += 1
            wit = None
            # A norm-n point lies in a slice k with k*lr <= n. When lr < 1 that k can exceed K + 1 (e.g. 128 + 4913:
            # lr = 289/501, K = 27, witness at k = 29), so scan every such k, not just 1..K+1. The witness is
            # re-verified by check_cert.gp regardless of how it was found.
            k = 1
            while math.ceil(k*lr) <= n:
                if not B:   # d = 0 (two primes): the lattice is Z x0, the only points in slice k are k x0
                    wit = [k*t for t in x0] if max(abs(k*t) for t in x0) <= n else None
                else:
                    wit = witness(x0, B, k, n) or None
                if wit and max(map(abs, wit)) == n: break
                wit = None
                k += 1
            if wit is None or max(map(abs, wit)) != n:
                raise RuntimeError("no witness at norm n")
            S = [f"[{k},{tree(x0, B, k, n-1, st)}]" for k in range(1, K+1)]
            Bm = ";".join(",".join(map(str, row)) for row in B) if B else ""
            body = (f"C = [{a}, {b}, {n}, [{','.join(map(str, x0))}], [{Bm}], [{','.join(map(str, wit))}], "
                    f"[{','.join(S)}]];\n")
            # Atomic write: the certificate appears under its final name only once complete, so a run killed
            # mid-write (timeout, crash, session end) leaves at most a .gp.part file, never a truncated .gp.
            dst = os.path.join(outdir, f"{a}_{b}.gp")
            with open(dst + ".part", "w") as f:
                f.write(body); f.flush(); os.fsync(f.fileno())
            os.replace(dst + ".part", dst)
            print(f"{a}+{b}: CERT written, n = {n}, slices 1..{K}, {st['nodes']} nodes, {len(body)} bytes; {time.time()-t:.1f}s", flush=True)
        except RuntimeError as e:
            print(f"{a}+{b}: NO CERT ({e}); {time.time()-t:.1f}s", flush=True)
