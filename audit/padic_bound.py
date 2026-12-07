#!/usr/bin/env python3
# Section 5, numerical test of the p-adic collision bound behind (4), at p = 2 with a pivot divisible by 2.
# Normalized bases beta = (9, 25) = (3^2, 5^2), both in 1 + 8 Z_2, so x_p = (log_2 9, log_2 25) has |x_p|_2 = 2^-3.
# For square minors of the integral chart (2) the proof gives, for ANY admissible radii s = 2^-a >= |x_p|, R = 2^-c, a > c >= 1:
#   v_2(Delta_sc) >= min over assignments rows -> distinct pairs (b, d) of
#        sum_rows [ (b - gamma).(e + v_2(J)) + (a - c)|d| - a|lambda| ],     e_i = v_2(h_i0 + P_i(x_p)),
# with b >= gamma, w.b <= H, and b = gamma forced on the rows with J = 0 (the translation scalar vanishes there).
# The paper uses (a, c) = (2, 3/2). The right side is computed exactly as a min-cost assignment.
import os, sys, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from itertools import product
import numpy as np
from scipy.optimize import linear_sum_assignment
from toy_chart import Toy, det_frac, pivots_mod, vq, midx
from values import plog, val

P, NPREC = 2, 60
x = [plog(9, P, NPREC), plog(25, P, NPREC)]
assert [val(t, P, NPREC) for t in x] == [3, 3]

def form_val(h):
    return val(h[0] + h[1] * x[0] + h[2] * x[1], P, NPREC)

def search(Bmax, want_even_pivot):
    best = []
    for h1 in range(-Bmax, Bmax + 1):
        for h2 in range(1, Bmax + 1):
            if want_even_pivot is not None and (h2 % 2 == 0) != want_even_pivot:
                continue
            base = (h1 * x[0] + h2 * x[1]) % P ** NPREC
            for h0 in range(-Bmax, Bmax + 1):
                from math import gcd
                if gcd(gcd(h0, h1), h2) != 1:
                    continue
                v = val(base + h0, P, NPREC)
                best.append((v, -max(abs(h0), abs(h1), abs(h2)), (h0, h1, h2)))
    best.sort(reverse=True)
    return best[:5]

def lower_bound(toy, rs, e, a2, c2):
    """a2 = 2a, c2 = 2c (integers); returns the bound times 2."""
    rows = toy.rows
    bs = midx(toy.w, toy.H, False)
    ds = [d for d in product(range(0, 15), repeat=toy.n) if sum(d) <= 14]
    assert len(ds) >= len(rs)
    pairs = [(b, d) for b in bs for d in ds]
    big = 10 ** 9
    cost = np.full((len(rs), len(pairs)), big, dtype=np.int64)
    for i, r in enumerate(rs):
        J, lam, gam = rows[r]
        vJ = None if J == 0 else vq(J, P)
        for k, (b, d) in enumerate(pairs):
            if any(bb < gg for bb, gg in zip(b, gam)):
                continue
            if J == 0 and b != gam:
                continue
            sc = 0 if J == 0 else sum((bb - gg) * (ee + vJ) for bb, gg, ee in zip(b, gam, e))
            cost[i, k] = 2 * sc + (a2 - c2) * sum(d) - a2 * sum(lam)
    ri, ci = linear_sum_assignment(cost)
    tot = int(cost[ri, ci].sum())
    assert tot < big // 2
    return tot

def run(tuples, label, seed, nsub=6):
    rnd = random.Random(seed)
    e = [form_val(h) for h in tuples]
    toy = Toy(betas=[Fr(9), Fr(25)], tuples=tuples, w=[1, 2], omega=1, v=1, theta=Fr(1, 2), H=6, K=2, label=label)
    A = toy.matrix("int")
    print(f"== {label}: tuples {tuples}, pivots {toy.q}, v_2(h_i0 + P_i(x_2)) = {e}, heights {toy.B}; rows {toy.M}, cols {len(toy.cols)}")
    out = []
    rk, piv = pivots_mod(A)
    cases = []
    if rk == toy.M:
        cases.append((list(range(toy.M)), piv, "all rows"))
    tries = 0
    while len(cases) < nsub + 1 and tries < 200:
        tries += 1
        size = rnd.choice((20, 30, 40))
        rs = sorted(rnd.sample(range(toy.M), size))
        r2, p2 = pivots_mod([A[r] for r in rs])
        if r2 == size:
            cases.append((rs, p2, f"{size} random rows"))
    for rs, cs, tag in cases:
        d = det_frac([[A[r][c] for c in cs] for r in rs])
        assert d != 0
        act = vq(d, P)
        lb_paper = lower_bound(toy, rs, e, 4, 3)       # s = 2^-2, R = 2^-3/2
        lb_alt = lower_bound(toy, rs, e, 6, 2)         # s = 2^-3, R = 2^-1
        lb = max(lb_paper, lb_alt)
        assert 2 * act >= lb, ("collision bound violated", tag, act, lb / 2)
        out.append((tag, act, lb_paper / 2, lb_alt / 2))
        print(f"   {tag:>15}: v_2(Delta_sc) = {act:>5}   bound with the paper's radii {lb_paper / 2:>8.1f}   with radii (2^-3, 2^-1) {lb_alt / 2:>8.1f}   holds")
    return out

if __name__ == "__main__":
    good_odd = search(60, False)
    good_even = search(60, True)
    print("best primitive tuples, |h| <= 60, odd pivot :", [(v, h) for v, _, h in good_odd[:3]])
    print("best primitive tuples, |h| <= 60, even pivot:", [(v, h) for v, _, h in good_even[:3]])
    t_good = [good_even[0][2], good_odd[0][2]]
    r1 = run(t_good, "strong 2-adic approximation, first pivot even", seed=11)
    # control: same pivots and logarithmic coefficients, constant terms shifted by one (valuation 0 forms)
    t_ctrl = [(t_good[0][0] + 1, t_good[0][1], t_good[0][2]), (t_good[1][0] + 1, t_good[1][1], t_good[1][2])]
    r2 = run(t_ctrl, "control, constant terms shifted by 1", seed=11)
    print(f"   all-rows minor: v_2 with approximating tuples {r1[0][1]}, with control tuples {r2[0][1]}")
