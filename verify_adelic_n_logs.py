#!/usr/bin/env python3
"""Exact finite checks for Adelic Linear Forms in Logarithms.

Run with Python 3.9+ and SymPy: python3 verify_adelic_n_logs.py
The separated weights are an explicit geometric configuration. They do not
assert the existence of a sequence of violating tuples with those heights.
The interpolation theorem supplies the unbounded sequence of packet cutoffs.
"""
from fractions import Fraction
from itertools import product
from math import ceil, comb, gcd, prod

from sympy.polys.domains import QQ
from sympy.polys.rings import ring


def power_lower(base, exponent, degree=16):
    """Lower bound base**exponent by a partial positive binomial expansion."""
    assert base > 1 and exponent >= degree
    return sum(comb(exponent, j) * (base - 1)**j for j in range(degree + 1))


def check_parameters(n, error_coefficient=10**12, collision_coefficient=Fraction(1, 100)):
    """Verify the rational margins of Chudnovsky (8.1)–(8.6) by bounds.

    The inputs bound errors by E*((m+1)/v + K/omega) and
    E*(1+log K)/w_min, and bound every collision constant from below by c.
    t and the weight floor adapt to any positive rational E and c.
    """
    q = Fraction
    nu = n + 1 + q(1, 100)
    slope = (q(n, n + 1) + 1 - 1 / nu) / 2
    theta = 1 - q(1, 10**4)
    A = 1 - slope * (1 - theta)
    eta = (nu * (A - theta) - (1 - theta)) / (2 * nu * A)
    C = A / theta + q(1, 10**10)
    balance = (A + min(C**(-n), C * theta)) / 2
    gap = nu * (A * (1 - eta) - theta) - (1 - theta)
    allowance = min(q(1, 2), gap / 2)
    assert q(n, n + 1) < slope < 1 - 1 / nu
    assert 0 < theta < A < 1 and A**(n + 1) < theta**n
    assert 0 < eta < 1 and A / theta < C and C * theta < 1
    assert A < balance < min(C**(-n), C * theta)
    assert gap == q(1, 4_000_000 * (n + 1))

    # (8.2): m=nt, K=floor(C**m), omega=balance**(-t), v=2*(C*theta/balance)**t.
    error_bound, c = q(error_coefficient), q(collision_coefficient)
    assert error_bound > 0 and c > 0 and C * A < 1
    k, t = n - 1, 10**24
    while True:
        m = n * t
        v_lower = 2 * power_lower(C * theta / balance, t)
        k_over_omega_upper = 1 / power_lower(1 / (C**n * balance), t)
        dimension_error = error_bound * ((m + 1) / v_lower + k_over_omega_upper)
        # eta^((n+1)/n) >= eta^2. The last factor is from Lemma 8.4.
        collision_lower = c * eta**2 * power_lower(balance / A, t) / (4 * (m + n))
        # Upper bound for the limiting fraction of low labels in Tier 3.
        label_fraction = 2**n * (m + n)**n / power_lower(1 / (C * A), m)
        if (dimension_error < allowance / 4 and collision_lower > 2 * nu
                and label_fraction < eta):
            break
        # The binomial lower bounds grow as t^16; m grows linearly.
        t *= 10
    sigma = q(1, 100 * (m + k + 4))
    assert k >= 1 and n <= m and power_lower(C, m) >= 2
    assert (1 + sigma) * theta < 1
    # (1+3sigma)^d <= 1/(1-3sigma*d) for d<=m+k+1.
    inflation = 3 * sigma * (m + k + 1)
    assert 0 < inflation < 1 and 1 / (1 - inflation) < 2
    # K*(omega/v)^n*theta^m <= 2^-n. All other stage products are
    # 2^-j*C^(-jt)*theta^(e-jt)<1/2 when j>=1, e>=jt.
    assert q(1, 2**n) < q(1, 2)
    stages = [(n - s, m - s) for s in range(1, k)] + [(1, m - k)]
    assert all(j >= 1 and e >= j * t for j, e in stages)
    assert power_lower(1 / theta, m - k) > 2
    ratio_lower = power_lower(1 / (C * theta), t) / 2
    assert (k + 3) * (m + k + 2) / sigma < ratio_lower

    truncation_factor = 4 / theta
    assert truncation_factor >= 1 / theta
    # log K <= m*(C-1). First bound the analytic weight cost.
    weight_floor = max(10**52, 1 + ceil(4 * error_bound * (1 + m * (C - 1)) / allowance))
    assert error_bound * (1 + m * (C - 1)) / weight_floor < allowance / 4
    # Defs. 4.1–4.2: with torus and additive weights >=1, for the largest
    # differing additive index i the ratio prod(V[A'])/prod(W[A]) is at
    # most theta^(-m)*v^n*(prod_{j<i} w_j)/w_i. Common larger w's cancel.
    # F=2*P^P*(1+P/sigma)^P. Since x<2^bit_length(x), the exponent below
    # bounds F*theta^(-m)*v^n; no huge powers need be expanded.
    P = m + n + 1
    inner = 1 + P / sigma
    assert inner.denominator == 1 and theta > q(1, 2) and 0 < balance < 1
    assert 1 < C * theta / balance < 2  # hence 1 < v < 2^(1+t)
    log2_bound = 1 + P * (P.bit_length() + inner.numerator.bit_length()) + m + n * (1 + t)
    sep_exponent = 1 + max(log2_bound, weight_floor.bit_length())
    # Explicit family, indexed from i=1: w_i=(2^sep_exponent)^(2^(i-1)).
    # 2^(i-1)-sum_{j=1}^{i-1} 2^(j-1)=1, so w_i/prod_{j<i}w_j is
    # identically 2^sep_exponent, greater than the required bound and floor.
    assert sep_exponent > log2_bound and sep_exponent > weight_floor.bit_length()
    print(f'n={n}, nu={nu}, theta={theta}, A={A}, kappa={balance}, C={C}')
    print(f'  eta={eta}, gap={gap}, t={t}, F0={truncation_factor}, '
          f'weight floor={weight_floor}; all displayed margins passed')
    print(f'  w_i=2^(E*2^(i-1)), E={sep_exponent}; Tier 3 label fraction < eta')


def check_concrete_costs(n):
    """Majorize the real and finite analytic constants for S={2,3}."""
    bases, primes, power = (5, 7, 11)[:n], (2, 3), 18
    assert all(pow(a, power, p**3) == 1 for a in bases for p in primes)
    theta, nu = Fraction(9999, 10000), n + 1 + Fraction(1, 100)
    # D=1+sum |log(a**18)| < 1+18*sum a; the bases have denominator one.
    D = 1 + power * sum(bases)
    # c_lcm=4+log 4<6, s_p=p^-2, and log x<=x for x>=1.
    inv_v_cost = 6 * (4 / theta) + 1 + 2 * sum(primes)
    k_over_omega_cost = 4 * D
    # log(2nR)+nu+log(2KD) <= [8nD+nu+2D]+2 log K.
    weight_const = 8 * n * D + nu + 2 * D
    error_coefficient = 10**12
    assert max(inv_v_cost, k_over_omega_cost, weight_const, 2) < error_coefficient
    # R_p/s_p=sqrt(p); c_p=n*log(p)/(2(n+1)).
    # Real and finite collision constants exceed n/(4(n+1)) since log 2>1/2.
    assert Fraction(n, 4 * (n + 1)) > Fraction(1, 100)


def log_residue(a, prime, precision):
    """Iwasawa log of an integer unit modulo p^precision, exactly."""
    assert precision > 0 and a % prime
    modulus = prime**precision
    if prime == 2:
        unit, exponent = (a if a % 4 == 1 else -a), 1
    else:
        exponent = prime - 1
        unit = a**exponent
    delta = unit - 1
    total = 0
    # v_p(delta^j/j) >= j-v_p(j) >= j/2.
    for j in range(1, 2 * precision):
        term = Fraction((-1)**(j - 1) * delta**j, j)
        total += term.numerator * pow(term.denominator, -1, modulus)
    return (total * pow(exponent, -1, modulus)) % modulus


def check_form(bases, coefficients, expected):
    assert len(coefficients) == len(bases) + 1 and gcd(*coefficients) == 1
    for prime, order in expected:
        modulus = prime**(order + 1)
        residue = (coefficients[0] + sum(
            h * log_residue(a, prime, order + 1)
            for a, h in zip(bases, coefficients[1:])
        )) % modulus
        assert 0 < residue < modulus and residue % prime**order == 0
        print(f'bases={bases}, h={coefficients}: v_{prime}(form)={order}, '
              f'residue={residue} mod {modulus}')


def check_translation():
    """Certify (7.4) for all torus Taylor orders of a two-logarithm example.

    Work in Q[L0,L1,s0,s1], with s_j representing log(1+t_j). Keep L0
    and L1 symbolic. Clear L0 in every additive factor so eta_i requires
    no inversion. The common torus monomial cancels. As an identity before
    composition this can be specialized to any local logarithms with L0!=0.
    """
    algebra, L0, L1, s0, s1 = ring('L0,L1,s0,s1', QQ)
    slopes = (QQ(1, 2), QQ(-3, 5))
    shifts = (QQ(11, 7), QQ(-2, 3))
    gamma = (2, 3)
    defects = tuple(L1 - slope * L0 - shift
                    for slope, shift in zip(slopes, shifts))
    count = 0
    for centre in (0, 2, 5):
        z0, z1 = centre * L0 + s0, centre * L1 + s1
        direct = tuple(L0 * (centre * shift + s1 - slope * s0)
                       for slope, shift in zip(slopes, shifts))
        corrected = tuple(L0 * (z1 - slope * z0) - defect * z0
                          for slope, defect in zip(slopes, defects))
        for beta in product(*(range(g + 1) for g in gamma)):
            lhs = prod(comb(g, b) * f**(g - b)
                       for g, b, f in zip(gamma, beta, direct))
            rhs = algebra.zero
            for alpha in product(*(range(b, g + 1) for b, g in zip(beta, gamma))):
                rhs += prod(comb(a, b) * comb(g, a) * (d * s0)**(a - b)
                            * f**(g - a)
                            for a, b, g, d, f in zip(
                                alpha, beta, gamma, defects, corrected))
            assert lhs == rhs, (centre, beta)
            count += 1
    print(f'{count} exact polynomial coefficient identities over Q; '
          'each gives all torus Taylor coefficients after composition')


def check_integral_chart():
    """Actual coefficients of the whole-tuple chart on a two-torus jet.

    Keep the logs symbolic. beta=(5^18,7^18) is admissible at both primes.
    Truncating each log at degree three is exact through total degree three.
    We check unscaled rows and the rows normalized by each tuple height.
    """
    algebra, L0, L1, t0, t1 = ring('L0,L1,t0,t1', QQ)
    periods = (L0, L1)
    logs = tuple(t - QQ(1, 2) * t**2 + QQ(1, 3) * t**3 for t in (t0, t1))
    tuples, alpha = ((-4, 7, 12), (8, -15, 10)), (2, 1)
    centres, bases = (0, 2), (5**18, 7**18)
    indices = list(product(*(range(a + 1) for a in alpha)))
    torus_indices = [(i, j) for i in range(4) for j in range(4 - i)]

    def through_degree_three(polynomial):
        return {d: value for d, value in polynomial.terms() if sum(d[2:]) <= 3}

    def affine_terms(coefs, centre):
        h0, h1, h2 = coefs
        P = lambda point: h1 * point[0] + h2 * point[1]
        z = tuple(centre * x + t for x, t in zip(periods, logs))
        return (-centre * h0 + P(logs), P(z), -centre * (h0 + P(periods)))

    def offset_power(value, exponent):
        # The empty product is one even at the zero centre.
        return algebra.one if exponent == 0 else value**exponent

    count = 0
    for centre, scaled in product(centres, (False, True)):
        prefactor = bases[0]**centre * bases[1]**(2 * centre) * (1 + t0) * (1 + t1)**2
        forms = []
        for coefs in tuples:
            divisor = max(map(abs, coefs)) if scaled else 1
            forms.append(affine_terms([QQ(h, divisor) for h in coefs], centre))
        for gamma in indices:
            lhs = prefactor * prod(comb(a, g) * direct**(a - g)
                                   for a, g, (direct, _, _) in zip(alpha, gamma, forms))
            rhs = algebra.zero
            for b in indices:
                if any(bi < gi for bi, gi in zip(b, gamma)):
                    continue
                rhs += prefactor * prod(
                    comb(bi, gi) * comb(a, bi) * offset_power(offset, bi - gi) * main**(a - bi)
                    for bi, gi, a, (_, main, offset) in zip(b, gamma, alpha, forms))
            assert through_degree_three(lhs) == through_degree_three(rhs)
            count += len(torus_indices)
    print(f'{count} whole-tuple matrix entries agree exactly, including '
          'nonconstant mixed jets and both height normalizations')


if __name__ == '__main__':
    for dimension in (2, 3):
        check_concrete_costs(dimension)
        check_parameters(dimension)
    check_form((3, 5), (40, 35, 1), ((2, 19),))
    check_form((5, 7, 11), (-24, 29, 20, 1), ((2, 9), (3, 7)))
    check_translation()
    check_integral_chart()
