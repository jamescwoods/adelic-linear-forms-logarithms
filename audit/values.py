#!/usr/bin/env python3
# Independent checks of the numerical examples (Section 10) and a small-height scan of Theorems 1 and 2.
# p-adic logarithms are computed WITHOUT the logarithm series: log u = (u^(p^k) - 1)/p^k modulo p^(k+1) for u = 1 mod p
# (mod 2^(k+5) for u = 1 mod 8). This is a different method from the author's script.
from math import gcd, log
import numpy as np

def plog(a, p, N):
    """Iwasawa logarithm of the p-adic unit a (integer), modulo p^N."""
    assert a % p
    if p == 2:
        u, k = a * a, N + 2            # u = 1 mod 8; log a = log(u)/2
        full = pow(u, 2 ** k, 2 ** (2 * k + 8))
        lu = ((full - 1) // 2 ** k) % 2 ** (k + 5)
        assert (full - 1) % 2 ** k == 0 and lu % 2 == 0
        return (lu // 2) % 2 ** N
    u, k = pow(a, p - 1), N + 1        # u = 1 mod p; log a = log(u)/(p-1)
    full = pow(u, p ** k, p ** (2 * k + 2))
    assert (full - 1) % p ** k == 0
    lu = ((full - 1) // p ** k) % p ** (k + 1)
    return (lu * pow(p - 1, -1, p ** N)) % p ** N

def val(x, p, N):
    x %= p ** N
    if x == 0:
        return N
    v = 0
    while x % p == 0:
        x //= p; v += 1
    return v

# ---- small-height scan, n = 2: bases (3, 5) at p = 2 (Theorem 1)
def scan_single(bases, p, Bmax, N=40):
    l = [plog(a, p, N) for a in bases]
    mod = p ** N
    best = []
    hs = np.arange(-Bmax, Bmax + 1, dtype=object)
    import itertools
    top = {}
    for h1 in range(-Bmax, Bmax + 1):
        for h2 in range(0, Bmax + 1):            # sign symmetry: h -> -h
            if h1 == 0 and h2 == 0:
                continue
            if h2 == 0 and h1 < 0:
                continue
            base = (h1 * l[0] + h2 * l[1]) % mod
            # the best h0 for this (h1, h2) with |h0| <= Bmax: h0 = -base mod p^k for the largest k possible
            for h0 in range(-Bmax, Bmax + 1):
                if gcd(gcd(h0, h1), h2) != 1:
                    continue
                v = val(base + h0, p, N)
                B = max(abs(h0), abs(h1), abs(h2))
                if B < 8:
                    continue
                e = v * log(p) / log(B)
                if e > 2.6:
                    best.append((round(e, 3), B, (h0, h1, h2), v))
    best.sort(reverse=True)
    return best


def main():
    N = 40
    print("unit logarithms: v_2(log_2 a) for a=3,5,7,11:", [val(plog(a, 2, N), 2, N) for a in (3, 5, 7, 11)],
          "; v_3(log_3 a) for a=5,7,11:", [val(plog(a, 3, N), 3, N) for a in (5, 7, 11)])
    f = 40 + 35 * plog(3, 2, N) + plog(5, 2, N)
    print("v_2(40 + 35 log_2 3 + log_2 5) =", val(f, 2, N))
    for p in (2, 3):
        F = -24 + 29 * plog(5, p, N) + 20 * plog(7, p, N) + plog(11, p, N)
        v = val(F, p, N)
        print(f"v_{p}(-24 + 29 log_{p} 5 + 20 log_{p} 7 + log_{p} 11) = {v};  residue mod {p}^{v + 1} = {F % p ** (v + 1)}")
    print("exponents: 19 log 2 / log 40 = %.3f (n+1 = 3);  (9 log 2 + 7 log 3)/log 29 = %.3f (n+1 = 4)"
          % (19 * log(2) / log(40), (9 * log(2) + 7 * log(3)) / log(29)))

    best = scan_single((3, 5), 2, 45)
    print("n=2, bases (3,5), p=2, primitive tuples with 8 <= B <= 45: largest exponents -log|Lambda|_2/log B (critical value 3):")
    for e, B, h, v in best[:6]:
        print(f"   exponent {e}  B={B}  h={h}  v_2={v}  |Lambda|_2 * B^3 = {2.0 ** (-v) * B ** 3:.3f}")
    print(f"   tuples with exponent > 3: {sum(1 for x in best if x[0] > 3)};  with |Lambda|_2 <= 2 B^-3: {sum(1 for e, B, h, v in best if 2.0 ** (-v) * B ** 3 <= 2)}")


if __name__ == "__main__":
    main()
