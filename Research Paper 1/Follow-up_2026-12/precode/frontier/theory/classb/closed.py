"""Family-2 closed forms (F1_F2_ratio_one.md) and the A'' necessary conditions for ratio >= 819/704.
members (N_i, P_i, e_i); R_i = P_i/e_i; v0 = T*(R_i); t = ||v0||/L* = T^2 g_l Rmax min_y R_y(S-R_y)/N_y;
c = R_(2)/(R_(1)+R_(2)).  A'': ratio <= min(1/t + c, 1 + c t) in case (ii); case (i) gives ratio 1.
Necessary for ratio >= 1+delta: c >= delta (N1) and delta/c <= t <= 1/(1+delta-c) (N2)."""
import math
from fractions import Fraction as F
DELTA = F(115, 704)

def lcm(a, b): return a * b // math.gcd(a, b)

def quantities(mem):
    """mem = [(P, e)] x3 (any order).  returns dict with t, c, T, g, R"""
    R = [F(P, e) for P, e in mem]
    N = [P ** e for P, e in mem]
    A = [e * P ** (e - 1) for P, e in mem]
    T = 1
    for P, e in mem: T = lcm(T, e // math.gcd(e, P))
    g = math.gcd(math.gcd(A[0], A[1]), A[2])
    S = sum(R); Rm = max(R)
    terms = [T * T * g * Rm * R[i] * (S - R[i]) / N[i] for i in range(3)]
    t = min(terms)
    Rs = sorted(R, reverse=True)
    c = Rs[1] / (Rs[0] + Rs[1])
    return dict(t=t, c=c, T=T, g=g, R=R, terms=terms)

def bound(q):
    """Upper bound on the ratio valid in every case: max(1, min(1/t + c, 1 + c t)).
    Case (i) has ratio 1 (E3); case (ii) is bounded by min(1/t + c, 1 + c t) (Theorem A'')."""
    t, c = q['t'], q['c']
    return max(F(1), min(1 / t + c, 1 + c * t))

def N1(q): return q['c'] >= DELTA
def N2(q): return DELTA / q['c'] <= q['t'] <= 1 / (1 + DELTA - q['c'])
