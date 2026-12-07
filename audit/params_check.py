#!/usr/bin/env python3
# Independent check of the Section 7 parameter system and the Section 10 numbers, by high-precision logarithms
# (the author's script uses partial binomial sums instead). Also a counting check of the simplex limits behind (11).
from fractions import Fraction as Fr
from math import comb
import mpmath as mp
mp.mp.dps = 120
L = lambda q: mp.log(mp.mpf(q.numerator)) - mp.log(mp.mpf(q.denominator))

def check(n, t0=10**24, bases=(5, 7, 11), primes=(2, 3), power=18):
    N = n + 1 + Fr(1, 100)
    delta = Fr(1, 10**4)
    s = (Fr(n, n + 1) + 1 - 1 / N) / 2
    theta, A = 1 - delta, 1 - s * delta
    C = A / theta + Fr(1, 10**10)
    kappa = (A + min(C**(-n), C * theta)) / 2
    eta = (N * (A - theta) - (1 - theta)) / (2 * N * A)
    g = N * (A * (1 - eta) - theta) - (1 - theta)
    # (8), (9)
    assert 0 < theta < A < kappa < 1 < C and A**(n + 1) < theta**n and C > A / theta and C * theta < 1
    assert kappa < min(C**(-n), C * theta) and 0 < eta < 1 and g > 0
    assert Fr(n, n + 1) < s < 1 - 1 / N
    print(f"n={n}: N={N}, s={s}, theta={theta}, A={A}, eta=1/{1/eta}, gap g={g}")
    print(f"   which bound is active in kappa: {'C*theta' if C*theta < C**(-n) else 'C^-n'};  kappa/A - 1 = {float(kappa/A-1):.3e}, "
          f"1 - C^n kappa = {float(1-C**n*kappa):.3e}, 1 - C*theta = {float(1-C*theta):.3e}, 1 - C*A = {float(1-C*A):.3e}")
    # (10) at t0
    m, k = n * t0, n - 1
    logK_hi = m * L(C)                                   # K <= C^m
    logK_lo = logK_hi + mp.log1p(-mp.e**(-logK_hi))      # K >= C^m - 1
    log_omega = -t0 * L(kappa)
    log_v = mp.log(2) + t0 * (L(C) + L(theta) - L(kappa))
    sigma = Fr(1, 100 * (m + n + 3))
    log_dstar = log_omega - log_v
    infl = lambda e: e * mp.log1p(mp.mpf(3) * sigma.numerator / sigma.denominator)
    ok = []
    # Mar_k(m, K), k = n-1 >= 1, and the recursion Mar_{k-1}(m-1, 1), ..., Mar_1
    kk, mm, logKK = k, m, logK_hi
    while kk >= 2:
        ok.append(mm >= kk + 1)
        ok.append(infl(mm + kk + 1) + logKK + (kk + 1) * log_dstar + mm * L(theta) < 0)
        ok.append(mp.log((kk + 2) * (mm + kk + 2)) - L(sigma) < log_dstar)
        kk, mm, logKK = kk - 1, mm - 1, mp.mpf(0)
    ok.append(mm >= 2)
    ok.append(infl(mm + 2) + logKK + 2 * log_dstar + mm * L(theta) < 0)
    ok.append(infl(mm + 1) + log_dstar + (mm - 1) * L(theta) < 0)
    ok.append(infl(mm - 1) + (mm - 1) * L(theta) < 0)
    ok.append(mp.log(4 * (mm + 3)) - L(sigma) < log_dstar)
    ok.append((1 + sigma) * theta < 1)
    print(f"   Mar_{k}(m, K) with its recursion at t0=10^24: {len(ok)} conditions, all hold: {all(ok)};  "
          f"log(K (omega/v)^n theta^m) = {mp.nstr(logK_hi + n*log_dstar + m*L(theta), 8)} (bound -n log 2 = {mp.nstr(-n*mp.log(2), 8)})")
    # collision: c * eta^(1+1/n) * (kappa/A)^t0 / (4(m+n)) > 1 + N for the smallest collision constant
    c_inf = n * mp.log(2) / (2 * (n + 1))
    c_fin = min(mp.mpf(n) / (n + 1) * mp.log(p) / 2 for p in primes)
    log_coll = mp.log(min(c_inf, c_fin)) + (1 + mp.mpf(1) / n) * L(eta) + t0 * (L(kappa) - L(A)) - mp.log(4 * (m + n))
    print(f"   collision: log of [c eta^(1+1/n) (kappa/A)^t0 / (4(m+n))] = {mp.nstr(log_coll, 8)}  (needs > log(1+N) = {mp.nstr(mp.log(1 + mp.mpf(N.numerator)/N.denominator), 5)})")
    # true limit in (11) versus the stated lower bound
    log_lim = (logK_lo + m * L(theta) - n * log_v - m * L(A) - sum(mp.log(m + j) for j in range(1, n + 1))) / n
    log_low = t0 * (L(kappa) - L(A)) - mp.log(4 * (m + n))
    print(f"   (11): log of the limit = {mp.nstr(log_lim, 12)} >= log of the stated bound = {mp.nstr(log_low, 12)}: {log_lim >= log_low}")
    # error terms for S = {2,3}, bases a^18
    used = bases[:n]
    Dinf = 1 + sum(power * mp.log(a) for a in used)
    F0 = mp.mpf(4) * theta.denominator / theta.numerator
    c_lcm = 4 + mp.log(4)
    inv_v = mp.e**(-log_v)
    K_over_omega = mp.e**(logK_hi - log_omega)
    err_dim = (sum(2 * mp.log(p) for p in primes) + c_lcm * F0 + mp.log(2)) * inv_v + 4 * Dinf * K_over_omega \
              + (K_over_omega * max(power * mp.log(a) for a in used) + mp.log(2) * mp.e**(-log_omega))
    print(f"   1/v and K/omega errors (core and Theorem 3): log10 = {mp.nstr(mp.log10(err_dim), 8)};  g/4 = {float(g/4):.3e}")
    wmin = mp.mpf(10) ** 52
    log4KDinf = mp.log(4) + logK_hi + mp.log(Dinf)
    err_w = (mp.log(2 * n) + log4KDinf + mp.mpf(N.numerator) / N.denominator + mp.log(2) + logK_hi + mp.log(Dinf)) / wmin
    need = (mp.log(2 * n) + log4KDinf + mp.mpf(N.numerator) / N.denominator + mp.log(2) + logK_hi + mp.log(Dinf)) * 4 / (mp.mpf(g.numerator) / g.denominator)
    print(f"   1/w_min errors at w_min = 10^52: {mp.nstr(err_w, 5)} < g/4;  smallest sufficient floor about 10^{mp.nstr(mp.log10(need), 5)};  log K = {mp.nstr(logK_hi, 8)}")
    # Theorem 3: label fraction
    log_frac = n * mp.log(2) + n * mp.log(m + n) + m * (L(C) + L(A))
    print(f"   Theorem 3 label fraction: log of 2^n (m+n)^n (CA)^m = {mp.nstr(log_frac, 8)}  (needs < log eta = {mp.nstr(L(eta), 6)})")
    # separation exponent of Section 10
    P = m + n + 1
    log2F = 1 + P * mp.log(P, 2) + P * mp.log(1 + mp.mpf(P) * sigma.denominator / sigma.numerator, 2)
    log2pref = -m * L(theta) / mp.log(2) + n * max(mp.mpf(0), log_v) / mp.log(2)
    print(f"   separation: log2[theta^-m max(1,v)^n F] = {mp.nstr(log2F + log2pref, 30)};  floor 10^52 = 2^{mp.nstr(52*mp.log(10,2), 6)}")
    return log2F + log2pref

e2 = check(2); print(f"   paper: e_sep = 504000000000000000000000754, exceeds the requirement: {mp.mpf(504000000000000000000000754) > e2}")
e3 = check(3); print(f"   paper: e_sep = 762000000000000000000001013, exceeds the requirement: {mp.mpf(762000000000000000000001013) > e3}")

# ---- simplex limits behind (11): exact counts for small fixed data
def count_rows(K, v, theta, w, H, n):
    # (lambda, gamma): v|lambda| + (1/theta) w.gamma < H
    tot = 0
    def rec(i, rem):
        nonlocal tot
        if i == len(w):
            # number of lambda in N_0^n with v|lambda| < rem  <=>  |lambda| <= ceil(rem/v) - 1
            top = -(-rem.numerator * v.denominator // (rem.denominator * v.numerator)) - 1
            if top >= 0:
                tot += comb(top + n, n)
            return
        g = 0
        while rem - g * w[i] / theta > 0:
            rec(i + 1, rem - g * w[i] / theta)
            g += 1
    rec(0, Fr(H))
    return K * tot

def count_labels(w, bound):
    tot = 0
    def rec(i, rem):
        nonlocal tot
        if i == len(w):
            tot += 1
            return
        b = 0
        while rem - b * w[i] >= 0:
            rec(i + 1, rem - b * w[i])
            b += 1
    rec(0, bound)
    return tot

n, K, v, theta, w, A = 2, 3, Fr(1), Fr(1, 2), [Fr(1), Fr(2)], Fr(4, 5)
m = len(w)
lim = (K * theta**m / (v**n * A**m * (m + 1) * (m + 2))) ** 0.5
print("simplex limits, n=2, m=2, K=3, v=1, theta=1/2, w=(1,2), A=4/5:  limit of (1/H)(M/D_A)^(1/n) =", round(float(lim), 5))
for H in (20, 80, 320, 1280):
    M, D = count_rows(K, v, theta, w, H, n), count_labels(w, A * H)
    print(f"   H={H:>5}: M={M:>12}  D_A={D:>8}  (1/H)(M/D_A)^(1/2) = {(M / D) ** 0.5 / H:.5f}   "
          f"M/H^(m+n) = {M / H ** (m + n):.6f} (limit {float(K * theta**m / (24 * v**n * w[0] * w[1])):.6f})")
# degree-ball inequality used for the collision count
assert all(comb(n_ + k_, n_) <= (k_ + 1) ** n_ for n_ in range(1, 9) for k_ in range(0, 60))
print("degree ball: C(n+k, n) <= (k+1)^n for 1 <= n <= 8, 0 <= k < 60: ok")
