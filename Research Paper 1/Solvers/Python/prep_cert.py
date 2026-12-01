"""Split an enumerated list (a<TAB>b<TAB>X, c <= N) into K SLICE2 input shards, skipping every (a, b) already
CERTIFIED in any given SLICE2 output (reuse) and every uncertified (a, b) that already hit TIMEOUT there. Sorted by c and dealt round-robin so shards get similar work.
Usage: python -I prep_cert.py list.tsv outprefix K [existing.out ...]  -> outprefix_<i>.txt with lines a+b."""
import sys, re, glob

src, pre, K = sys.argv[1], sys.argv[2], int(sys.argv[3])
pat = re.compile(r"^\s*(\d+) \+ (\d+) = \d+: .*?CERTIFIED minimal norm", re.M)
tpat = re.compile(r"^\s*(\d+) \+ (\d+) = \d+: .*?TIMEOUT after", re.M)   # earlier 600 s timeouts stay brackets
done, slow = set(), set()
for g in sys.argv[4:]:
    for f in glob.glob(g):
        t = open(f, errors="ignore").read()
        done.update((int(m[1]), int(m[2])) for m in pat.finditer(t))
        slow.update((int(m[1]), int(m[2])) for m in tpat.finditer(t))
slow -= done
rows = []
for ln in open(src):
    p = ln.split("\t")
    if len(p) >= 2:
        rows.append((int(p[0]), int(p[1])))
todo = sorted((r for r in rows if r not in done and r not in slow), key=lambda r: r[0] + r[1])
outs = [open(f"{pre}_{i}.txt", "w") for i in range(K)]
for j, (a, b) in enumerate(todo):
    outs[j % K].write(f"{a}+{b}\n")
for o in outs:
    o.close()
nslow = sum(1 for r in rows if r in slow)
print(f"{len(rows)} listed, {len(rows) - len(todo) - nslow} already certified, {nslow} skipped (earlier TIMEOUT, kept as brackets), {len(todo)} to certify in {K} shards")
