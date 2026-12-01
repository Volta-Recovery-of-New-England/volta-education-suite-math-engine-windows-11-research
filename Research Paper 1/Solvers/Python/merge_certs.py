"""Union of every SLICE2 CERTIFIED line for the rows of the given enumerated lists (reused and new certificates alike),
deduplicated by (a, b); stops with an error if two outputs certify different norms for the same triple. The merged
file has SLICE2 line format, so verify_analyze.py / gp_check.py read it directly.
Usage: python -I merge_certs.py merged.out "list1.tsv[,list2.tsv...]" out_glob [out_glob ...]
Prints listed / certified / missing counts (missing = listed rows with no CERTIFIED line anywhere)."""
import sys, re, glob

dst, lists, globs = sys.argv[1], sys.argv[2].split(","), sys.argv[3:]
pat = re.compile(r"^\s*(\d+) \+ (\d+) = \d+: .*?CERTIFIED minimal norm (\d+).*$", re.M)
want = set()
for f in lists:
    for ln in open(f):
        p = ln.split("\t")
        if len(p) >= 2 and p[0].isdigit():
            want.add((int(p[0]), int(p[1])))
line, norm, conflicts = {}, {}, []
for g in globs:
    for f in sorted(glob.glob(g)):
        if f == dst:
            continue
        for m in pat.finditer(open(f, errors="ignore").read()):
            k, M = (int(m[1]), int(m[2])), int(m[3])
            if k in norm and norm[k] != M:
                conflicts.append((k, norm[k], M, f))
            if k not in norm:
                norm[k], line[k] = M, m[0]
if conflicts:
    sys.exit(f"NORM CONFLICT {conflicts[:5]}")
have = sorted((k for k in want if k in line), key=lambda k: k[0] + k[1])
with open(dst, "w") as fo:
    fo.write(f"merged SLICE2 CERTIFIED lines: {len(have)} triples\n")
    for k in have:
        fo.write(line[k] + "\n")
miss = sorted((k for k in want if k not in line), key=lambda k: k[0] + k[1])
print(f"listed {len(want)}, certified {len(have)}, missing {len(miss)}, norm conflicts 0; first missing {miss[:5]}")
