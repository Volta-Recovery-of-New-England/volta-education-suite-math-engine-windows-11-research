"""Certificate files + independent PARI/GP check for the cheap certified rows (time-capped per triple).
Collects (a, b, n) from the manuscript workbook (read-only) and every CERTIFIED line of runs/frontier/r10_6_slice_*.out,
smallest c first. For each: route3cert.py writes certs/<a>_<b>.gp (cap CERT_CAP s), then check_cert.gp checks it
(cap GP_CAP s). Rows over a cap are recorded as SKIPPED (too expensive for this pass), never as checked.
Usage: make_certs.py frontier_dir [workers]. Writes <frontier_dir>/cert_check.tsv: a, b, n, status, seconds."""
import sys, os, re, glob, subprocess, time
from multiprocessing.pool import ThreadPool

HERE = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable
GP = os.environ.get("GP", "gp")
CERT_CAP, GP_CAP = int(os.environ.get("CERT_CAP", 120)), int(os.environ.get("GP_CAP", 60))


def rows(fd):
    import openpyxl
    out = {}
    ws = openpyxl.load_workbook(os.path.join(fd, "R10.6_certified_minimal_derivation_norms.xlsx"),
                                read_only=True, data_only=True).worksheets[0]
    for r in list(ws.iter_rows(values_only=True))[1:]:
        if r[0] is not None:
            out[(int(r[0]), int(r[1]))] = int(r[7])
    pat = re.compile(r"^\s*(\d+) \+ (\d+) = \d+: .*?CERTIFIED minimal norm (\d+)", re.M)
    for f in sorted(glob.glob(os.path.join(fd, "r10_6_slice_*.out"))):
        for m in pat.finditer(open(f).read()):
            k, n = (int(m[1]), int(m[2])), int(m[3])
            if k in out and out[k] != n:
                raise SystemExit(f"conflicting norms for {k}: {out[k]} vs {n}")
            out[k] = n
    # cheapest first: by the slice certifier's node count where known (rows without one, e.g. manuscript rows, first)
    nodes = {}
    pn = re.compile(r"^\s*(\d+) \+ (\d+) = \d+: .*?CERTIFIED minimal norm \d+ .*?(\d+) nodes", re.M)
    for f in glob.glob(os.path.join(fd, "r10_6_slice_*.out")):
        for m in pn.finditer(open(f).read()):
            nodes[(int(m[1]), int(m[2]))] = int(m[3])
    return sorted(out.items(), key=lambda t: (nodes.get(t[0], 0), sum(t[0])))


def one(item, fd):
    (a, b), n = item
    cdir = os.path.join(fd, "certs")
    f = os.path.join(cdir, f"{a}_{b}.gp")
    t = time.time()
    if not os.path.exists(f):
        try:
            p = subprocess.run([PY, "-I", os.path.join(HERE, "route3cert.py"), cdir, f"{a}+{b}:{n}"],
                               capture_output=True, text=True, timeout=CERT_CAP)
        except subprocess.TimeoutExpired:
            return a, b, n, "SKIPPED (certificate over %d s)" % CERT_CAP, time.time() - t
        if not os.path.exists(f):
            return a, b, n, "NO CERT: " + p.stdout.strip().replace("\t", " ")[-200:], time.time() - t
    script = f'read("{HERE.replace(chr(92), "/")}/../PARI-GP/check_cert.gp"); print(chkfile("{f.replace(chr(92), "/")}"))'
    try:
        p = subprocess.run([GP, "-q", "-s", "2000000000", "-f"], input=script, capture_output=True, text=True,
                           timeout=GP_CAP)
    except subprocess.TimeoutExpired:
        return a, b, n, "SKIPPED (GP check over %d s)" % GP_CAP, time.time() - t
    out = p.stdout.strip().splitlines()
    ok = bool(out) and out[-1].strip() == "1"
    return a, b, n, "GP CHECKED" if ok else "GP REJECTED: " + (p.stdout + p.stderr).strip()[-200:], time.time() - t


if __name__ == "__main__":
    fd = sys.argv[1]
    w = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    items = rows(fd)
    print(f"{len(items)} certified rows", flush=True)
    res = []
    # never overwrite an earlier results table (a restart writes <name>.rerunK.tsv instead)
    op = os.path.join(fd, os.environ.get("CERT_OUT", "cert_check.tsv")); base, k = op[:-4], 1
    while os.path.exists(op):
        op, k = f"{base}.rerun{k}.tsv", k + 1
    print("results ->", op, flush=True)
    with ThreadPool(w) as pool, open(op, "w") as fo:
        fo.write("a\tb\tn\tstatus\tseconds\n")
        for a, b, n, s, sec in pool.imap(lambda it: one(it, fd), items):
            fo.write(f"{a}\t{b}\t{n}\t{s}\t{sec:.1f}\n"); fo.flush()
            res.append(s)
            if len(res) % 25 == 0:
                print(f"  {len(res)}: {sum(r == 'GP CHECKED' for r in res)} checked", flush=True)
    from collections import Counter
    print(Counter(r.split(":")[0].split(" (")[0] for r in res), flush=True)
