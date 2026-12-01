"""Rigorous upper bound for |{n <= N : rad(n) <= R}| (memory bound for the R10.6E enumerator).

Rankin's trick: for sigma, tau > 0 every n <= N with rad(n) <= R has (N/n)^sigma (R/rad n)^tau >= 1, so
  count <= sum_n (N/n)^sigma (R/rad n)^tau = N^sigma R^tau prod_p (1 + p^-tau / (p^sigma - 1)),
which converges iff s = sigma + tau > 1. Tail over p > P: log(1+x) <= x and p^sigma - 1 >= p^sigma / 2 when
p^sigma >= 2, so log(tail) <= sum_{n > P} 2 n^-s <= 2 P^(1-s) / (s - 1). Primes up to P are multiplied exactly in
floating point; a relative margin of 1e-9 per factor covers rounding (far more than needed).
Usage: python -I rankin_bound.py N R
"""
import math
import sys

import numpy as np


def primes_upto(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i :: i] = bytearray(len(sieve[i * i :: i]))
    return [i for i in range(n + 1) if sieve[i]]


P = 2_000_000
PR = primes_upto(P)
PRA = np.array(PR, dtype=np.float64)


def log_bound(logN, logR, sig, tau):
    s = sig + tau
    if s <= 1 or P ** sig < 2:   # tail estimate needs p^sigma >= 2 for p > P
        return math.inf
    acc = sig * logN + tau * logR
    acc += float(np.sum(np.log1p(PRA ** -tau / (PRA ** sig - 1)))) * (1 + 1e-9)
    acc += 2 * P ** (1 - s) / (s - 1)
    return acc


def best(N, R):
    logN, logR = math.log(N), math.log(R)
    bestv, arg = math.inf, None
    # coarse grid then local refinement; any (sigma, tau) gives a valid bound, so the search need not be exact
    for sig in [x / 100 for x in range(2, 60)]:
        for s in [1 + x / 100 for x in range(2, 60)]:
            tau = s - sig
            if tau <= 0:
                continue
            v = log_bound(logN, logR, sig, tau)
            if v < bestv:
                bestv, arg = v, (sig, tau)
    sig0, tau0 = arg
    for _ in range(3):
        for ds in [x / 1000 for x in range(-9, 10)]:
            for dt in [x / 1000 for x in range(-9, 10)]:
                sig, tau = sig0 + ds, tau0 + dt
                if sig <= 0 or tau <= 0:
                    continue
                v = log_bound(logN, logR, sig, tau)
                if v < bestv:
                    bestv, arg = v, (sig, tau)
        sig0, tau0 = arg
    return math.exp(bestv), arg


if __name__ == "__main__":
    N, R = float(sys.argv[1]), float(sys.argv[2])
    b, (sig, tau) = best(N, R)
    print(f"N={N:.3g} R={R:.6g}: count <= {b:.4g} (sigma={sig:.3f}, tau={tau:.3f}); 8 bytes each = {8 * b / 2**30:.3g} GiB")
