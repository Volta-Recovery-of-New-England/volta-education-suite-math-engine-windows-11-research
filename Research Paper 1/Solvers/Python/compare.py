"""Compare two enumerated lists (a<TAB>b<TAB>X) on the set {c <= N, X >= qn/qd} (exact test rad(abc)^qn <= c^qd,
full factorization), and optionally check the count of c < N with X > 1 against a reference value.
Usage: python -I compare.py listA listB N qn qd [expected_count_c_lt_N_q_gt_1]   -> prints IDENT or the differences."""
import sys, math
from flint import fmpz


def rad(n):
    return math.prod(int(p) for p, _ in fmpz(n).factor()) if n > 1 else 1


def load(f, N, qn, qd):
    s = set()
    for ln in open(f):
        p = ln.split("\t")
        if len(p) < 2:
            continue
        a, b = int(p[0]), int(p[1])
        c = a + b
        if c <= N and (rad(a) * rad(b) * rad(c)) ** qn <= c ** qd:
            s.add((a, b))
    return s


A, B, N, qn, qd = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
sa, sb = load(A, N, qn, qd), load(B, N, qn, qd)
print(f"{A}: {len(sa)}  {B}: {len(sb)}  (c <= {N}, X >= {qn}/{qd})")
print("IDENT" if sa == sb else f"DIFFER: only A {sorted(sa - sb)[:10]} only B {sorted(sb - sa)[:10]}")
if len(sys.argv) > 6:
    exp = int(sys.argv[6])
    cnt = 0
    for ln in open(A):
        p = ln.split("\t")
        if len(p) >= 2:
            a, b = int(p[0]), int(p[1])
            c = a + b
            if c < N and rad(a) * rad(b) * rad(c) < c:
                cnt += 1
    print(f"count c < {N}, rad(abc) < c in {A}: {cnt}; reference {exp}: {'MATCH' if cnt == exp else 'MISMATCH'}")
