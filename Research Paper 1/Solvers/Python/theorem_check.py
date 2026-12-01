"""Data check of the R10.6 theorems on a certified set (va.tsv from verify_analyze.py, l0.tsv from lambda0.py).
Exact (Fractions / integers) wherever a bound is tested.
 - L-M Cor. 4.3: M >= L*.  Pasten (L-M Thm 4.2): rho >= 1.  L-M Lemma 4.1: e = Delta R/(abc) integer (va checks).
 - Theorem A, A' (r = 3): v0 recomputed (saturated kernel basis of lin, w); case (i)/(ii); M <= L* + ||v0||/2;
   M <= (3/2) max(L*, lambda_1); Theorem S: strict.  Proposition Q is not rechecked here (done to 10^7 in r3_sharp.py).
 - Theorem B (n = r - 1): j = 1 <=> lambda_0 >= M; then M = lambda_1 by construction (not an independent test).
 - Corollary B' (r >= 4): M <= L* + (1/2) sum_{i<n} lambda_i(Lambda_0). Sufficient exact test with lambda_i >= lambda_1(Lambda_0):
   if M <= L* + (n-1)/2 * lam0 (lam0 = lambda_1(Lambda_0), or >= M when none below M) the corollary holds; rows not
   settled this way are listed (they need exact successive minima, MU mode).
 - Conjecture C (Section 4.1): M / max(L*, lambda_1) <= 2 for all rows; <= 1.1 for >= 90%.
Usage: theorem_check.py va.tsv l0.tsv"""
import sys, csv, math
import os
from fractions import Fraction as F
from collections import defaultdict
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dual_face import setup, dual
from lambda0 import kernel_basis

va = {(int(r['a']), int(r['b'])): r for r in csv.DictReader(open(sys.argv[1]), delimiter='\t')}
l0 = {(int(r['a']), int(r['b'])): r for r in csv.DictReader(open(sys.argv[2]), delimiter='\t')}
assert va.keys() == l0.keys(), "row sets differ"


def pw(c):
    return len(str(c)) - 1 if c != 10 ** (len(str(c)) - 1) else len(str(c)) - 2  # c in (10^k, 10^(k+1)] -> k


viol = defaultdict(list)
byr = defaultdict(lambda: [0, 0, 0, 0.0, None])   # n, >2, <=1.1, max ratio, argmax
bypow = defaultdict(lambda: [0, 0, 0])            # n, >2 (C fails), r>=4 B' unsettled
r3 = []
unsettled = []
minrho = (9e9, None)
for key in sorted(va, key=lambda k: sum(k)):
    v, l = va[key], l0[key]
    a, b = key; c = a + b; r = int(v['r']); M = int(v['M']); n = r - 1
    S = setup(a, b)
    best, opt = dual(S)
    L = F(S['delta']) / best                       # exact L*
    if M < L: viol['LM M>=L*'].append(key)
    rho = float(v['rho_pasten'])
    if rho < 1: viol['Pasten rho>=1'].append(key)
    if rho < minrho[0]: minrho = (rho, key)
    lam0 = int(l['lam0_belowM']) if l['lam0_belowM'] else None
    lam1 = min(M, lam0) if lam0 is not None else M
    ratio = F(M) / max(L, lam1)
    if int(l['lam1_Lambda']) != lam1: viol['lam1 mismatch'].append(key)
    st = byr[r]; st[0] += 1; st[1] += ratio > 2; st[2] += ratio <= F(11, 10)
    if float(ratio) > st[3]: st[3], st[4] = float(ratio), key
    k = pw(c); bp = bypow[k]; bp[0] += 1; bp[1] += ratio > 2
    if r == 3:
        B = kernel_basis(S['lin'], S['w'])
        v0 = max(abs(t) for t in B[0])
        case = 'i' if lam0 is None or lam0 >= M else 'ii'   # (ii): shortest vectors are +-v0 (W = 0) and ||v0|| < M
        if lam0 is not None and lam0 != v0: viol['r3 lam0 != ||v0||'].append(key)
        if M > L + F(v0, 2): viol["Theorem A' M<=L*+|v0|/2"].append(key)
        if case == 'ii' and not (L <= M <= 2 * L): viol['Theorem A (ii) L*<=M<=2L*'].append(key)
        if ratio >= F(3, 2): viol['Theorem S strict 3/2'].append(key)
        r3.append((float(ratio), key, M, float(L), v0, case))
    if r >= 4:
        lb = lam0 if lam0 is not None else M           # lambda_i(Lambda_0) >= lambda_1(Lambda_0) >= lb
        if M > L + F(n - 1, 2) * lb:
            unsettled.append((key, r, M, float(L), lam0)); bp[2] += 1

N = len(va)
print(f"rows {N}")
print("violations:", {k: (len(x), x[:5]) for k, x in viol.items()} or "none")
print(f"min Pasten rho = {minrho[0]:.4f} at {minrho[1]}")
print("Conjecture C by r: r, n, ratio>2, share<=1.1, max ratio, argmax")
tot2 = tot11 = 0
for r in sorted(byr):
    s = byr[r]; tot2 += s[1]; tot11 += s[2]
    print(f"  {r}\t{s[0]}\t{s[1]}\t{s[2]/s[0]:.3f}\t{s[3]:.3f}\t{s[4]}")
print(f"  all: ratio>2 on {tot2} of {N} ({tot2/N:.1%}); <=1.1 on {tot11/N:.1%}")
print("by power of ten of c (c in (10^k, 10^(k+1)]): k, n, C fails (>2), B' not settled by the lam0 test")
for k in sorted(bypow):
    print(f"  {k}\t{bypow[k][0]}\t{bypow[k][1]}\t{bypow[k][2]}")
r3.sort(reverse=True)
print(f"r = 3 rows: {len(r3)}; case (ii) {sum(t[5]=='ii' for t in r3)}; top ratios M/max(L*,lambda_1):")
for t in r3[:5]:
    print(f"  {t[0]:.6f}\t{t[1][0]}+{t[1][1]}\tM={t[2]} L*={t[3]:.3f} |v0|={t[4]} case {t[5]}")
print(f"Corollary B' rows (r>=4) not settled by the lambda_1(Lambda_0) lower bound: {len(unsettled)}")
for u in unsettled[:10]:
    print("  ", u)
with open(sys.argv[2].replace('.tsv', '_Bprime_unsettled.tsv'), 'w') as f:
    f.write("a\tb\tr\tM\tLstar\tlam0\n")
    for (a, b), r, M, L, l0v in unsettled:
        f.write(f"{a}\t{b}\t{r}\t{M}\t{L:.6f}\t{'' if l0v is None else l0v}\n")
