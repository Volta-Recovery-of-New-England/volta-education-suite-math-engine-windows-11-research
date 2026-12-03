"""Independent comparison of the family-2 closed forms (F1_F2_ratio_one.md) with the lattice solver, ALL cases:
for each triple: sorted |v0| vector (T*R_i vs solver cross product), L* (u_p u_q u_s/(g T m) vs D/L1), t, c.
Also counts triples whose A'' bound is >= 1 + delta (solver load-bearing or not).
Usage: verify_cf.py region FILE | verify_cf.py upto X"""
import sys, os, math
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'adversarial')); sys.path.insert(0, HERE)
from r3sweep import data, L1_of, lagrange, basis, factor
from closed import quantities, bound
D = F(115, 704)

def solver_parts(a, b, c):
    ps, lin, w = data(a, b, c)
    L1 = L1_of(lin, w)
    b1, b2 = lagrange(*basis(lin))
    Wf = lambda x: sum(p * q for p, q in zip(w, x))
    Dl = math.gcd(Wf(b1), Wf(b2))
    cr = [lin[1] * w[2] - lin[2] * w[1], lin[2] * w[0] - lin[0] * w[2], lin[0] * w[1] - lin[1] * w[0]]
    g = 0
    for x in cr: g = math.gcd(g, x)
    return sorted(abs(x // g) for x in cr), F(Dl) / L1

def closed_parts(trip):
    mem = [tuple(factor(z)[0]) for z in trip]
    q = quantities(mem)
    R = q['R']; T = q['T']; g = q['g']
    u = [1 / r for r in R]; N = [P ** e for P, e in mem]
    m = min((sum(u) - u[i]) / N[i] for i in range(3))
    Ls = u[0] * u[1] * u[2] / (g * T * m)
    return sorted(T * r for r in R), Ls, q

def check(trips):
    n = bad = hi = 0
    for trip in trips:
        v0s, Lss = solver_parts(*trip)
        v0c, Lsc, q = closed_parts(trip)
        tt = F(v0s[-1]) / Lss
        cc = F(v0s[1]) / (v0s[1] + v0s[2])
        ok = (v0s == v0c and Lss == Lsc and tt == q['t'] and cc == q['c'])
        n += 1; bad += not ok
        if not ok: print("MISMATCH", trip, v0s, v0c, Lss, Lsc)
        if bound(q) >= 1 + D: hi += 1; print("AB_GE", trip, float(bound(q)))
    print(f"compared={n}\tmismatch(v0 vector, L*, t, c)={bad}\tAbound>=819/704: {hi}")

if sys.argv[1] == 'region':
    trips = []
    for line in open(sys.argv[2]):
        if line.startswith('TRIPLE'):
            ab, c = line.split('\t')[1].split('='); a, b = ab.split('+'); trips.append((int(a), int(b), int(c)))
    check(trips)
else:
    from fam2b import hits_for_y, small_primes
    X = int(float(sys.argv[2])); trips = []
    for p in small_primes(math.isqrt(X)):
        p = int(p)
        if p == 2: continue
        y = p * p
        while y <= X:
            for k, x, e, trip in hits_for_y(y, X, X.bit_length()): trips.append(tuple(trip))
            y *= p
    check(trips)
