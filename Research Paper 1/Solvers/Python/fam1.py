"""Family (1) of Theorem S (a = 1, omega(bc) = 3): exact M, L*, lambda_1 by the a = 1 splitting (no lattice reduction).
Splitting (elementary): for a = 1, psi(1) = 0, so Lambda = {psi(b) = psi(c)} and W = psi(b). With P = s^g the
prime-power member and Q = q1^e1 q2^e2 the other: psi(P) = (P g/s) y, psi(Q) = h (A x1 + B x2), h = Q/(q1 q2),
A = e1 q2, B = e2 q1. So M = min over y != 0 of max(|y|, f(N_y)), N_y = (P g/s) y / h, f(N) = min sup |(x1, x2)| with
A x1 + B x2 = N; Lambda_0 = Z v0, v0 = (B, -A)/gcd(A, B) on the Q side, lambda_1 = min(M, ||v0||);
Delta = lcm(P g/s, h gcd(A, B)); L1 = min(T_b, T_c) (L-M Prop. 4.4 with a = 1), L* = Delta / L1.
Usage: fam1.py check | fam1.py explore LOG10MAX"""
import sys, math
import os
from fractions import Fraction as F
from flint import fmpz


def fsup(A, B, N):
    g = math.gcd(A, B)
    if N % g:
        return None
    A, B, N = A // g, B // g, N // g
    x1 = (N * pow(A, -1, B)) % B if B > 1 else 0
    x2 = (N - A * x1) // B
    cands = set()
    for num, den in ((-x1, B), (x2, A), (x2 - x1, A + B), (x2 + x1, A - B) if A != B else (0, 1)):
        if den:
            q = num // den
            cands.update((q - 1, q, q + 1, q + 2))
    return min(max(abs(x1 + B * j), abs(x2 - A * j)) for j in cands)


def factor(n):
    return [(int(p), int(e)) for p, e in fmpz(n).factor()]


def T(n, fac):
    return sum(F(n * e, p) for p, e in fac)


def fam1(b, c):
    fb, fc = factor(b), factor(c)
    if len(fb) + len(fc) != 3:
        return None
    (P, fp), (Q, fq) = ((b, fb), (c, fc)) if len(fb) == 1 else ((c, fc), (b, fb))
    (s, g), = fp
    (q1, e1), (q2, e2) = fq
    gP = P * g // s
    h = Q // (q1 * q2)
    A, B = e1 * q2, e2 * q1
    D = math.lcm(gP, h * math.gcd(A, B))
    L1 = min(T(b, fb), T(c, fc))
    Ls = F(D) / L1
    # layer k (W = k Delta): y = k D/gP, A x1 + B x2 = k D/h; every vector in layer k has norm >= k L*, so stop there
    best = None; k = 1
    while best is None or k * Ls < best:
        if k > 10 ** 6:
            return dict(capped=True, Ls=Ls)
        cand = max(k * D // gP, fsup(A, B, k * D // h))
        if best is None or cand < best:
            best = cand
        k += 1
    M = best
    gg = math.gcd(A, B); v0 = max(A, B) // gg
    lam1 = min(M, v0)
    rho = F(min(A, B), max(A, B))
    return dict(M=M, Ls=Ls, v0=v0, lam1=lam1, ratio=F(M) / max(Ls, lam1), case='ii' if v0 < M else 'i', rho=rho)


def primes(n):
    s = bytearray([1]) * (n + 1); s[:2] = b"\0\0"
    for i in range(2, int(n ** .5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]


if __name__ == "__main__":
    if sys.argv[1] == "check":
        print("1+2047:", fam1(2047, 2048))
        import csv
        va = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "Computational Values", "abc Triples", "va_now.tsv")
        n = bad = 0
        for row in csv.DictReader(open(va), delimiter="\t"):
            if row['a'] == '1' and row['r'] == '3':
                res = fam1(int(row['b']), int(row['c'])); n += 1
                ok = res['M'] == int(row['M']) and abs(float(res['Ls']) - float(row['Lstar'])) < 1e-5
                bad += not ok
                print(row['b'], row['c'], row['M'], res['M'], row['Lstar'], float(res['Ls']), "ok" if ok else "MISMATCH")
        print(f"certified a=1, r=3 rows: {n}, mismatches {bad}")
    else:
        lim = 10 ** int(sys.argv[2])
        rows = []
        for s in primes(200):
            k = 1
            while s ** k <= lim:
                for (b, c) in ((s ** k - 1, s ** k), (s ** k, s ** k + 1)):
                    if b < 2 or math.gcd(b, c) != 1:
                        continue
                    res = fam1(b, c)
                    if res and res.get('capped'):
                        print("CAPPED (more than 10^6 layers, not evaluated):", b, c); continue
                    if res:
                        rows.append((res['ratio'], b, c, res))
                k += 1
        rows.sort(key=lambda t: -t[0])
        print(f"family (1) triples with c = s^k or b = s^k (s < 200 prime), c <= {lim}: {len(rows)}; "
              f"case (ii): {sum(r[3]['case'] == 'ii' for r in rows)}")
        for ratio, b, c, res in rows[:15]:
            print(f"{float(ratio):.6f}\t1+{b}={c}\tM={res['M']} L*={float(res['Ls']):.3f} |v0|={res['v0']} "
                  f"rho={float(res['rho']):.4f} case {res['case']}")
