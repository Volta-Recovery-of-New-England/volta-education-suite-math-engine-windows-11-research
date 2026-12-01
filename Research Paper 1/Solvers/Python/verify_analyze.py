"""Exact witness check + structural quantities for SLICE2 CERTIFIED rows (python -I, flint, exact Fractions).
For each row: recompute lin, w, Delta from (a, b) (dual_face.setup); check lin.x = 0, w.x = W != 0, |W| as printed,
max|x_i| = M. Compute L* = Delta / min L1 (L-M lower bound), the optimal breakpoint(s) (interior factor), e = Delta R/(abc)
(integer by L-M Lemma 4.1; checked), sigma = min L1/(ab), generic bound G = c/(R sigma) so that M/G = e (M/L*),
rho = R M log c / (c log 2) (Pasten Thm 3.3 as restated by L-M: c log 2 <= R ||psi|| log c, so rho >= 1), eta = log M / log R, X.
Usage: verify_analyze.py out.tsv slice_output [slice_output ...]  -> one TSV row per triple (dedup on (a, b))."""
import sys, re, math
import os
from fractions import Fraction as F
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dual_face import setup, dual

pat = re.compile(r"^\s*(\d+) \+ (\d+) = (\d+): X = ([\d.]+), primes (\d+); CERTIFIED minimal norm (\d+) .*?"
                 r"derivation \(([-\d, ]+)\), \|W\| = (\d+)", re.M)
rows = {}
for f in sys.argv[2:]:
    for m in pat.finditer(open(f).read()):
        key = (int(m[1]), int(m[2]))
        rec = (int(m[6]), tuple(int(v) for v in m[7].split(",")), int(m[8]))
        if key in rows and rows[key][0] != rec[0]:
            raise SystemExit(f"conflicting norms {key}: {rows[key][0]} vs {rec[0]}")
        rows[key] = rec
bad = 0
with open(sys.argv[1], "w") as fo:
    fo.write("a\tb\tc\tr\tra\trb\trc\tR\tX\tM\tLstar\tceilL\tM_over_L\tM_eq_ceilL\tinterior\tDelta\tabsW_over_Delta"
             "\te_excess\tsigma\tM_over_G\trho_pasten\teta\twitness_ok\n")
    for (a, b), (M, x, Wp) in sorted(rows.items(), key=lambda t: sum(t[0])):
        S = setup(a, b)
        c, P, lin, w, D = S['c'], S['P'], S['lin'], S['w'], S['delta']
        ok = len(x) == len(P) and sum(l * v for l, v in zip(lin, x)) == 0
        W = sum(wi * v for wi, v in zip(w, x)) if ok else 0
        ok = ok and W != 0 and abs(W) == Wp and max(abs(v) for v in x) == M and W % D == 0
        bad += not ok
        best, opt = dual(S)
        L = F(D) / best
        ceilL = -((-L.numerator) // L.denominator)
        inter = "".join(sorted({{0: 'c', a: 'b', -b: 'a'}[t] for t in opt}))
        R = 1
        for p in P:
            R *= p
        ra = sum(S['side'][p] == 'a' for p in P); rb = sum(S['side'][p] == 'b' for p in P)
        X = math.log(c) / math.log(R)
        num = D * R
        if num % (a * b * c):
            raise SystemExit(f'abc/rad does not divide Delta for {a}+{b}')
        e = num // (a * b * c)
        sig = best / (a * b)
        MG = M * R * float(sig) / c
        rho = R * M * math.log(c) / (c * math.log(2))
        eta = math.log(M) / math.log(R) if M > 1 else 0.0
        fo.write(f"{a}\t{b}\t{c}\t{len(P)}\t{ra}\t{rb}\t{len(P)-ra-rb}\t{R}\t{X:.6f}\t{M}\t{float(L):.6f}\t{ceilL}"
                 f"\t{M/float(L):.6f}\t{int(M == ceilL)}\t{inter}\t{D}\t{abs(W)//D if ok else 0}\t{e}\t{float(sig):.6f}\t{MG:.6f}\t{rho:.6g}"
                 f"\t{eta:.6f}\t{int(ok)}\n")
print(len(rows), "rows,", bad, "witness failures")
