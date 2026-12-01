"""Recover exponents flattened in pdf text: each factor token like '214' is p^e with p prime (prefix) and e (suffix) or e=1.
Try every split, keep a+b=c, gcd=1, and quality matching the printed X to 4 decimals."""
import itertools, math, sys
from flint import fmpz
def isp(n): return n > 1 and fmpz(n).is_prime()
def opts(t):
    o = []
    if isp(int(t)): o.append((int(t), 1))
    for k in range(1, len(t)):
        p, e = t[:k], t[k:]
        if e[0] != '0' and isp(int(p)) and int(e) > 1: o.append((int(p), int(e)))
    return o
def side(s):
    toks = [x.strip() for x in s.split('·')]
    return list(itertools.product(*[opts(t) for t in toks]))
def rad(n): return math.prod(int(p) for p, _ in fmpz(n).factor())
TRIPLES = [l.rstrip('\n') for l in open(sys.argv[1], encoding='utf-8') if l.strip()]
for line in TRIPLES:
    eq, Xs = line.split('|'); X0 = float(Xs)
    lhs, c = eq.split('='); a, b = lhs.split('+')
    sols = []
    cs = {}
    for fc in side(c): cs.setdefault(math.prod(p**e for p, e in fc), fc)
    vbs = [math.prod(p**e for p, e in fb) for fb in side(b)]
    for fa in side(a):
        va = math.prod(p**e for p, e in fa)
        for vb in vbs:
            vc = va + vb
            if vc not in cs or math.gcd(va, vb) != 1: continue
            X = math.log(vc)/math.log(rad(va*vb*vc))
            if abs(X - X0) < 6e-5: sols.append((min(va, vb), max(va, vb), X))
    print(eq.strip(), '->', sorted(set(sols)) if sols else 'NO DECODE')
