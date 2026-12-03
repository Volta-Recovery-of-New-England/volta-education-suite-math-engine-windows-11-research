"""Dump the 608-triple F4 candidate set of fam1_sup.py (same enumeration, no change) as a GP vector of [a,b,c]."""
import sys, fam1_sup as F
res = []
for p, e in F.odd_candidates():
    F.evaluate(p ** e, res)
nmax, rows = F.two_shapes()
E0 = max(12, F.floor_log(nmax + 1, 2) + 1)
for e in range(2, E0 + 6):
    F.evaluate(2 ** e, res)
with open(sys.argv[1], 'w') as f:
    f.write("[" + ",".join(f"[1,{b},{c}]" for b, c, rt, ok in res) + "]\n")
print("dumped", len(res))
