"""Independent minimality check of SLICE2 CERTIFIED rows: route3cert.py (LP/Farkas proof tree, separate code path)
writes <fd>/certs/<a>_<b>.gp and PARI/GP check_cert.gp verifies it (reuses make_certs.one). Optional parallel workers.
Usage: python -I gp_check.py slice_output fd out.tsv [workers]   (rows already in out.tsv are skipped, so it can resume)."""
import sys, os, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import make_certs

src, fd, op = sys.argv[1:4]
pat = re.compile(r"^\s*(\d+) \+ (\d+) = \d+: .*?CERTIFIED minimal norm (\d+)", re.M)
items = [((int(m[1]), int(m[2])), int(m[3])) for m in pat.finditer(open(src).read())]
items.sort(key=lambda t: sum(t[0]))
done = set()
if os.path.exists(op):
    for ln in open(op).read().splitlines()[1:]:
        f = ln.split("\t")
        done.add((int(f[0]), int(f[1])))
os.makedirs(os.path.join(fd, "certs"), exist_ok=True)
new = not os.path.exists(op)
workers = int(sys.argv[4]) if len(sys.argv) > 4 else 1   # each worker runs its own python/gp subprocesses
from multiprocessing.pool import ThreadPool
with open(op, "a") as fo, ThreadPool(workers) as pool:
    if new:
        fo.write("a\tb\tn\tstatus\tseconds\n")
    for a, b, n, s, sec in pool.imap_unordered(lambda it: make_certs.one(it, fd), [it for it in items if it[0] not in done]):
        fo.write(f"{a}\t{b}\t{n}\t{s}\t{sec:.1f}\n"); fo.flush()
print("done", len(items))
