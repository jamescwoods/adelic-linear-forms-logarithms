#!/usr/bin/env python3
# Section 9, distinct-label bound: sharper toy tests on nonsingular minors chosen by elimination.
# Uses the classes of toy_chart.py (same directory).
import os, sys, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from math import prod
import numpy as np
from scipy.optimize import linear_sum_assignment
from toy_chart import Toy, det_frac, pivots_mod, vq, mbinom, leq

def run(toy, q, nsub, sizes, seed):
    rnd = random.Random(seed)
    A_tr = toy.matrix("tr")
    Z = toy.zmatrix(A_tr)
    labs, C, V = toy.CV()
    rows, cols, m = toy.rows, toy.cols, toy.m
    for r in range(len(rows)):
        supp = [k for k in range(len(labs)) if C[r][k]]
        for c in range(len(cols)):
            assert sum(C[r][k] * V[k][c] for k in supp) == Z[r][c]
    print(f"== {toy.label}: n={toy.n} m={m} K={toy.K} omega={toy.omega} v={toy.v} theta={toy.theta} w={[str(x) for x in toy.w]} H={toy.H}; "
          f"rows {len(rows)}, cols {len(cols)}, labels {len(labs)}; T={toy.T}, Q={toy.Qlcm}")
    print(f"   tuples {toy.h}, gcds {toy.g}, bases {[str(b) for b in toy.betas]}; Z = C*V entry by entry: ok")
    big = 10 ** 9
    costg = np.full((len(rows), len(labs)), big, dtype=np.int64)     # the paper's cost: divisibility by gcds only
    for r, (J, lam, gam) in enumerate(rows):
        for k, (J2, z, b) in enumerate(labs):
            if C[r][k]:
                costg[r, k] = sum((b[i] - gam[i]) * vq(toy.g[i], q) for i in range(m))
    stats = []
    for size in sizes:
        done = tries = 0
        while done < nsub and tries < 60 * nsub:
            tries += 1
            # favour rows of large torus degree, where the label range |zeta| <= H/omega forces b > gamma
            pool = sorted(range(len(rows)), key=lambda r: -sum(rows[r][1]) + rnd.random() * 3)
            rs = sorted(pool[:size]) if rnd.random() < 0.5 else sorted(rnd.sample(range(len(rows)), size))
            rk, piv = pivots_mod([Z[r] for r in rs])
            if rk < size:
                continue
            d = det_frac([[Z[r][c] for c in piv] for r in rs])
            assert d != 0
            ri, ci = linear_sum_assignment(costg[rs, :])
            bd = int(costg[rs, :][ri, ci].sum())
            assert bd < big
            act = vq(d, q)
            assert act >= bd, ("distinct-label bound violated", act, bd)
            # what the clearing factors alone contribute at q (columns' A_J and c_i(J) may carry q)
            stats.append((size, bd, act))
            done += 1
    pos = [s for s in stats if s[1] > 0]
    print(f"   q={q}: {len(stats)} nonsingular minors (sizes {sorted(set(s[0] for s in stats))}); bound holds on all; "
          f"bound positive on {len(pos)}; largest bound {max(s[1] for s in stats)}; "
          f"smallest slack {min(s[2] - s[1] for s in stats)}; slack on positive-bound cases: {sorted(set(s[2] - s[1] for s in pos))[:8]}")

if __name__ == "__main__":
    # q = 5 divides every logarithmic coefficient of both tuples; the constant coefficients are 5-adic units; bases prime to 5;
    # the lcm factors (2 and 6) are prime to 5, so the 5-divisibility of Z can come only from the gcds.
    toy = Toy(betas=[Fr(3, 2), Fr(7, 3)], tuples=[(1, 10, 5), (2, 5, 15)], w=[1, Fr(4, 3)], omega=2, v=1, theta=Fr(1, 3), H=8, K=2, label="D (omega > v, q=5)")
    run(toy, 5, 12, (8, 14, 20), seed=3)
    toy = Toy(betas=[Fr(3, 2), Fr(7, 3)], tuples=[(1, 10, 5), (2, 5, 15)], w=[1, Fr(4, 3)], omega=3, v=1, theta=Fr(1, 3), H=9, K=2, label="D2 (omega = 3v, q=5)")
    run(toy, 5, 12, (8, 14, 20), seed=4)
    # one logarithm (rank one), three tuples, omega > v
    toy = Toy(betas=[Fr(3, 2)], tuples=[(1, 5), (2, 15), (-3, 10)], w=[1, 2, 2], omega=2, v=1, theta=Fr(1, 2), H=8, K=3, label="E (n=1, q=5)")
    run(toy, 5, 12, (8, 14), seed=5)
