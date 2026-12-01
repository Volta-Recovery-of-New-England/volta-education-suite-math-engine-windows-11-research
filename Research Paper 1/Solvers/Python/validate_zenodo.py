"""Exact validation of a published abc-triple CSV (a,b,c,quality): a+b=c, a<b, gcd 1, rad by full factorization,
quality recomputed and compared. Writes q>=1.3 rows (exact test rad^13 <= c^10) and per-decade counts."""
import csv, math, sys
from multiprocessing import Pool
from flint import fmpz
TH = [(1,1,1.0),(21,20,1.05),(11,10,1.1),(6,5,1.2),(13,10,1.3),(7,5,1.4)]   # q > n/d  <=>  rad^n < c^d
def rad(n): return math.prod(int(p) for p, _ in fmpz(n).factor()) if n > 1 else 1
def chk(row):
    a, b, c, qs = int(row[0]), int(row[1]), int(row[2]), float(row[3])
    err = []
    if a + b != c: err.append("sum")
    if math.gcd(a, b) != 1: err.append("gcd")
    if not 0 < a < b: err.append("order")
    r = rad(a)*rad(b)*rad(c)
    q = math.log(c)/math.log(r)
    if abs(q - qs) > 1e-9: err.append(f"q {q} vs {qs}")
    flags = [r**n < c**d for n, d, _ in TH]
    return a, b, c, q, r, err, flags, (r**13 <= c**10)
if __name__ == "__main__":
    src, out13, outcnt = sys.argv[1:4]
    rows = list(csv.reader(open(src, encoding="utf-8")))[1:]
    with Pool(12) as pool: res = pool.map(chk, rows, chunksize=2000)
    bad = [r for r in res if r[5]]
    print(len(res), "rows;", len(bad), "with errors"); [print("BAD", r[:3], r[5]) for r in bad[:20]]
    seen = set(); dup = 0
    for r in res:
        if (r[0], r[1]) in seen: dup += 1
        seen.add((r[0], r[1]))
    print("duplicates:", dup, "; max c:", max(r[2] for r in res), "; max q:", max(r[3] for r in res))
    with open(out13, "w") as f:
        for r in sorted((r for r in res if r[7] and not r[5]), key=lambda r: r[2]): f.write(f"{r[0]}\t{r[1]}\t{r[3]!r}\n")
    with open(outcnt, "w") as f:
        for k in range(2, 21):
            cnt = [sum(1 for r in res if r[2] < 10**k and r[6][i]) for i in range(len(TH))]
            f.write(f"c<10^{k}\t" + "\t".join(map(str, cnt)) + "\n")
