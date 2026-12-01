import sys, time, glob, re
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
from slice import setup, milp_min
def lbreal(a, b):
    P, lin, w, dex, x0, B = setup(a, b)
    cands = [F(w[i], lin[i]) for i in range(len(P)) if lin[i] != 0]
    L1 = min(sum(abs(F(w[i]) - t*lin[i]) for i in range(len(P))) for t in cands)
    return F(dex) / L1
def overall(a, b):
    lr = lbreal(a, b); best = None; bk = None; k = 1
    while best is None or -((-(k*lr).numerator)//(k*lr).denominator) < best:
        n, x, msg = milp_min(a, b, k)
        if "Optimal" not in msg: return None, None, f"k={k}: {msg}"
        if best is None or n < best: best, bk = n, k
        k += 1
    return best, bk, k - 1
RUNS = os.environ.get("RUNS", os.path.join(os.path.dirname(os.path.abspath(__file__)), "runs"))
cert = re.compile(r"(\d+) \+ (\d+) = \d+.*?(?:certified minimal norm|CERTIFIED minimal norm) (\d+)")
certs = {}
for f in glob.glob(os.path.join(RUNS, "r10_6*.out")):
    for line in open(f, encoding="utf-8"):
        m = cert.search(line)
        if m: certs[(int(m[1]), int(m[2]))] = int(m[3])
mode = sys.argv[1]
if mode == "cert":
    bad = 0; t0 = time.time()
    for (a, b), n in sorted(certs.items(), key=lambda kv: kv[0][0]+kv[0][1]):
        best, bk, ks = overall(a, b)
        if best != n: bad += 1; print("MISMATCH", a, b, n, best, bk, ks, flush=True)
    print(f"{len(certs)} certified; MILP disagreements: {bad}; {time.time()-t0:.1f}s")
else:
    for s in sys.argv[2:]:
        a, b = map(int, s.split("+")); t = time.time()
        best, bk, ks = overall(a, b)
        print(f"{a}+{b}: MILP min {best} (attained at |W| = {bk}*Delta; slices tried {ks}) {time.time()-t:.1f}s", flush=True)
