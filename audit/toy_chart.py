#!/usr/bin/env python3
# Independent exact toy checks for "Optimal exponents for adelic linear forms in logarithms" (audit, 6 Dec 2026).
# Sections 4-6: source chart -> integral chart (2) -> truncated chart -> integer matrix and Z of (5); real chart of (6).
# Section 9: factorization of the integer matrix as C*V, divisibility by gcds, distinct-label bound.
# Everything is exact rational arithmetic. Written from the statements in the paper, not from the author's script.
from fractions import Fraction as Fr
from itertools import product
from math import comb, gcd, lcm, prod
import random
import sys

# ---------------------------------------------------------------- truncated power series in n variables
def smul(a, b, D):
    out = {}
    for ea, ca in a.items():
        da = sum(ea)
        for eb, cb in b.items():
            if da + sum(eb) > D:
                continue
            e = tuple(x + y for x, y in zip(ea, eb))
            out[e] = out.get(e, 0) + ca * cb
    return {e: c for e, c in out.items() if c != 0}

def sadd(a, b, cb=1):
    out = dict(a)
    for e, c in b.items():
        out[e] = out.get(e, 0) + cb * c
    return {e: c for e, c in out.items() if c != 0}

def sscale(a, c):
    return {e: c * x for e, x in a.items()} if c != 0 else {}

def spow_table(a, emax, D, n):
    one = {(0,) * n: Fr(1)}
    tab = [one]
    for _ in range(emax):
        tab.append(smul(tab[-1], a, D))
    return tab

def unit(n, j, d):
    e = [0] * n
    e[j] = d
    return tuple(e)

def logser(n, j, D, T=None):
    """log(1+t_j) through degree D; if T is given, the polynomial G(t_j) = sum_{1<=d<T} (-1)^(d+1) t_j^d/d."""
    top = D if T is None else min(D, T - 1)
    return {unit(n, j, d): Fr((-1) ** (d + 1), d) for d in range(1, top + 1)}

def binser(n, xi, D):
    s = {(0,) * n: Fr(1)}
    for j, x in enumerate(xi):
        f = {unit(n, j, k): Fr(comb(x, k)) for k in range(0, min(x, D) + 1)}
        s = smul(s, f, D)
    return s

def midx(weights, bound, strict):
    out = []
    def rec(i, cur, tot):
        if i == len(weights):
            out.append(tuple(cur))
            return
        e = 0
        while True:
            t2 = tot + weights[i] * e
            if (t2 >= bound) if strict else (t2 > bound):
                break
            rec(i + 1, cur + [e], t2)
            e += 1
    rec(0, [], Fr(0))
    return out

def mbinom(a, b):
    return prod(comb(x, y) for x, y in zip(a, b))

def leq(a, b):
    return all(x <= y for x, y in zip(a, b))

# ---------------------------------------------------------------- exact linear algebra
def det_frac(M):
    n = len(M)
    if n == 0:
        return Fr(1)
    scale = Fr(1)
    A = []
    for row in M:
        l = 1
        for x in row:
            l = lcm(l, Fr(x).denominator)
        A.append([int(Fr(x) * l) for x in row])
        scale *= l
    sign, prev = 1, 1
    for k in range(n - 1):
        if A[k][k] == 0:
            sw = next((i for i in range(k + 1, n) if A[i][k] != 0), None)
            if sw is None:
                return Fr(0)
            A[k], A[sw] = A[sw], A[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * A[k][k] - A[i][k] * A[k][j]) // prev
        prev = A[k][k]
    return Fr(sign * A[n - 1][n - 1]) / scale

QP = 2147483647
def pivots_mod(M, Q=QP):
    """rank and pivot columns of a rational matrix modulo the prime Q (row reduction)."""
    A = [[(Fr(x).numerator % Q) * pow(Fr(x).denominator % Q, -1, Q) % Q for x in row] for row in M]
    nr, nc = len(A), len(A[0])
    piv, r = [], 0
    for c in range(nc):
        p = next((i for i in range(r, nr) if A[i][c]), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        inv = pow(A[r][c], -1, Q)
        A[r] = [x * inv % Q for x in A[r]]
        for i in range(nr):
            if i != r and A[i][c]:
                f = A[i][c]
                A[i] = [(x - f * y) % Q for x, y in zip(A[i], A[r])]
        piv.append(c)
        r += 1
        if r == nr:
            break
    return r, piv

def vq(x, q):
    x = Fr(x)
    assert x != 0
    a, b, v = x.numerator, x.denominator, 0
    while a % q == 0:
        a //= q; v += 1
    while b % q == 0:
        b //= q; v -= 1
    return v

# ---------------------------------------------------------------- the charts
class Toy:
    def __init__(self, betas, tuples, w, omega, v, theta, H, K, T=None, label=""):
        self.n, self.m, self.K = len(betas), len(tuples), K
        self.betas = [Fr(b) for b in betas]
        self.h = [tuple(t) for t in tuples]
        self.w = [Fr(x) for x in w]
        self.omega, self.v, self.theta, self.H = Fr(omega), Fr(v), Fr(theta), Fr(H)
        n, m = self.n, self.m
        assert all(len(t) == n + 1 and t[n] != 0 for t in self.h)
        self.q = [t[n] for t in self.h]
        self.B = [max(abs(x) for x in t) for t in self.h]
        self.g = [gcd(*t[1:]) for t in self.h]
        self.lg = [(lam, gam) for gam in midx([x / self.theta for x in self.w], self.H, True)
                   for lam in midx([self.v] * n, self.H - sum(a * b for a, b in zip(self.w, gam)) / self.theta, True)]
        self.rows = [(J, lam, gam) for J in range(K) for lam, gam in self.lg]
        self.cols = [(xi, alp) for alp in midx(self.w, self.H, False)
                     for xi in midx([self.omega] * n, self.H - sum(a * b for a, b in zip(self.w, alp)), False)]
        self.D = max(sum(lam) for _, lam, _ in self.rows)
        self.F0 = 4 / self.theta
        # the paper's truncation length, and the minimal admissible one (T v >= w/theta)
        self.T_paper = [-(-(self.F0 * x / self.v).numerator // (self.F0 * x / self.v).denominator) for x in self.w]
        self.T_min = [max(1, -(-(x / (self.theta * self.v)).numerator // (x / (self.theta * self.v)).denominator)) for x in self.w]
        self.T = list(T) if T is not None else self.T_min
        self.Qlcm = [lcm(*range(1, t)) if t > 1 else 1 for t in self.T]
        self.den = [b.denominator for b in self.betas]
        self.num = [b.numerator for b in self.betas]
        self.M = len(self.rows)
        self.wbar = sum(sum(a * b for a, b in zip(self.w, gam)) for _, _, gam in self.rows) / (self.M * self.H)
        self.label = label

    def base_series(self, kind, J, i):
        """the series  const + linear form in the logarithms  for additive coordinate i at centre J"""
        n, h, q = self.n, self.h[i], self.q[i]
        if kind == "src":      # Chudnovsky's chart: x_{J,i} + l_i(log(1+t)),  x_{J,i} = J rho_i
            const = Fr(J) * Fr(-h[0], q)
            coef = [Fr(h[j], q) for j in range(1, n + 1)]     # l_i(z) = z_n - sum r_ij z_j = P_i(z)/q_i
        elif kind in ("int", "tr"):
            const, coef = Fr(-J * h[0]), [Fr(h[j]) for j in range(1, n + 1)]
        elif kind in ("nr", "nrtr"):
            const, coef = Fr(-J * h[0], self.B[i]), [Fr(h[j], self.B[i]) for j in range(1, n + 1)]
        else:
            raise ValueError(kind)
        T = self.T[i] if kind in ("tr", "nrtr") else None
        s = {(0,) * n: const} if const != 0 else {}
        for j in range(n):
            s = sadd(s, logser(n, j, self.D, T), coef[j])
        return s

    def matrix(self, kind):
        n, m, D = self.n, self.m, self.D
        amax = [max(alp[i] for _, alp in self.cols) for i in range(m)]
        out = {}
        for J in range(self.K):
            pw = [spow_table(self.base_series(kind, J, i), amax[i], D, n) for i in range(m)]
            cache_e, cache_x = {}, {}
            for (xi, alp) in self.cols:
                for gam in {g for _, g in self.lg}:
                    if not leq(gam, alp):
                        continue
                    e = tuple(a - g for a, g in zip(alp, gam))
                    if e not in cache_e:
                        s = {(0,) * n: Fr(1)}
                        for i in range(m):
                            s = smul(s, pw[i][e[i]], D)
                        cache_e[e] = s
                    if (xi, e) not in cache_x:
                        cache_x[(xi, e)] = smul(binser(n, xi, D), cache_e[e], D)
                    ser = cache_x[(xi, e)]
                    bj = prod(self.betas[j] ** (J * xi[j]) for j in range(n))
                    out[(J, gam, xi, alp)] = (bj * mbinom(alp, gam), ser)
        Mx = []
        for (J, lam, gam) in self.rows:
            row = []
            for (xi, alp) in self.cols:
                if not leq(gam, alp):
                    row.append(Fr(0))
                    continue
                c, ser = out[(J, gam, xi, alp)]
                row.append(c * ser.get(lam, Fr(0)))
            Mx.append(row)
        return Mx

    def Dxi(self, xi):
        return prod(self.den[j] ** ((self.K - 1) * xi[j]) for j in range(self.n))

    def zmatrix(self, Atr):
        Z = []
        for r, (J, lam, gam) in enumerate(self.rows):
            row = []
            for c, (xi, alp) in enumerate(self.cols):
                if not leq(gam, alp):
                    assert Atr[r][c] == 0
                    row.append(0)
                    continue
                x = Atr[r][c] * self.Dxi(xi) * prod(Fr(self.Qlcm[i]) ** (alp[i] - gam[i]) for i in range(self.m))
                assert x.denominator == 1, ("non-integer entry", (J, lam, gam), (xi, alp), x)
                row.append(int(x))
            Z.append(row)
        return Z

    # ---- Section 9
    def labels(self):
        zs = midx([self.omega] * self.n, self.H, False)
        bs = midx(self.w, self.H, False)
        return [(J, z, b) for J in range(self.K) for z in zs for b in bs]

    def CV(self):
        n, m, D = self.n, self.m, self.D
        labs = self.labels()
        S = []
        for i in range(m):
            s = {}
            for j in range(n):
                s = sadd(s, logser(n, j, D, self.T[i]), Fr(self.Qlcm[i] * self.h[i][j + 1]))
            S.append(s)
        bmax = [max(b[i] for _, _, b in labs) for i in range(m)]
        pw = [spow_table(S[i], bmax[i], D, n) for i in range(m)]
        cache = {}
        def sprod(e):
            if e not in cache:
                s = {(0,) * n: Fr(1)}
                for i in range(m):
                    s = smul(s, pw[i][e[i]], D)
                cache[e] = s
            return cache[e]
        C = []
        for (J, lam, gam) in self.rows:
            row = []
            for (J2, z, b) in labs:
                if J != J2 or not leq(gam, b) or not leq(z, lam):
                    row.append(0)
                    continue
                e = tuple(x - y for x, y in zip(b, gam))
                x = mbinom(b, gam) * sprod(e).get(tuple(x - y for x, y in zip(lam, z)), Fr(0))
                assert x.denominator == 1
                row.append(int(x))
            C.append(row)
        V = []
        for (J2, z, b) in labs:
            row = []
            for (xi, alp) in self.cols:
                if not leq(b, alp) or not leq(z, xi):
                    row.append(0)
                    continue
                AJ = prod(self.num[j] ** (J2 * xi[j]) * self.den[j] ** ((self.K - 1 - J2) * xi[j]) for j in range(n))
                cpart = 1
                for i in range(m):
                    ex = alp[i] - b[i]
                    ci = -J2 * self.Qlcm[i] * self.h[i][0]
                    cpart *= (1 if ex == 0 else ci ** ex)
                row.append(AJ * mbinom(xi, z) * mbinom(alp, b) * cpart)
            V.append(row)
        return labs, C, V


def check_all(toy, primes=(2, 3), seed=1, nsub=6, subsize=12, want_full=True):
    rnd = random.Random(seed)
    n, m, K = toy.n, toy.m, toy.K
    print(f"== {toy.label}: n={n} m={m} K={K} omega={toy.omega} v={toy.v} theta={toy.theta} w={[str(x) for x in toy.w]} H={toy.H}")
    print(f"   tuples={toy.h} pivots q={toy.q} gcds g={toy.g} heights B={toy.B}; rows M={toy.M}, cols={len(toy.cols)}, max |lambda|={toy.D}")
    print(f"   truncation T={toy.T} (paper's choice {toy.T_paper}, minimal admissible {toy.T_min}), lcm factors Q={toy.Qlcm}")
    A_src, A_int, A_tr, A_nr = (toy.matrix(k) for k in ("src", "int", "tr", "nr"))
    rows, cols = toy.rows, toy.cols
    # (a) entrywise scalings of Section 5 and of (6)
    for r, (J, lam, gam) in enumerate(rows):
        for c, (xi, alp) in enumerate(cols):
            if leq(gam, alp):
                sq = prod(Fr(toy.q[i]) ** (alp[i] - gam[i]) for i in range(m))
                sB = prod(Fr(toy.B[i]) ** (alp[i] - gam[i]) for i in range(m))
                assert A_int[r][c] == sq * A_src[r][c]
                assert A_int[r][c] == sB * A_nr[r][c]
            else:
                assert A_src[r][c] == A_int[r][c] == A_tr[r][c] == A_nr[r][c] == 0
    print("   (a) integral chart (2) = q-scaled source chart, real chart = B-scaled integral chart: all entries agree")
    # (b) the truncation shear: A_tr = S' A_int with S' unitriangular and supported inside the packet
    D = toy.D
    tau = []
    for i in range(m):
        s = {}
        for j in range(n):
            s = sadd(s, sadd(logser(n, j, D, toy.T[i]), logser(n, j, D), -1), Fr(toy.h[i][j + 1]))
        tau.append(s)
    gmax = [max(g[i] for _, g in toy.lg) for i in range(m)]
    tpw = [spow_table(tau[i], gmax[i], D, n) for i in range(m)]
    lgset = set(toy.lg)
    index = {rw: k for k, rw in enumerate(rows)}
    outside, offdiag, ok = 0, 0, True
    for r, (J, lam, gam) in enumerate(rows):
        acc = [Fr(0)] * len(cols)
        # all (mu, gam2) with gam2 >= gam and mu <= lam that receive a nonzero coefficient
        for gam2 in product(*(range(gam[i], gam[i] + D + 1) for i in range(m))):
            e = tuple(x - y for x, y in zip(gam2, gam))
            if any(e[i] > gmax[i] for i in range(m)):
                # powers beyond the table: tau^e has order >= sum e_i T_i; check whether it could matter
                if sum(e[i] * toy.T[i] for i in range(m)) <= sum(lam):
                    outside += 1
                continue
            s = {(0,) * n: Fr(1)}
            for i in range(m):
                s = smul(s, tpw[i][e[i]], D)
            for d, coeff in s.items():
                if not leq(d, lam):
                    continue
                mu = tuple(x - y for x, y in zip(lam, d))
                if (mu, gam2) not in lgset:
                    outside += 1
                    continue
                k = index[(J, mu, gam2)]
                cf = mbinom(gam2, gam) * coeff
                if k != r:
                    offdiag += 1
                    assert sum(gam2) > sum(gam)          # strictly higher transverse degree: unitriangular
                else:
                    assert cf == 1
                acc = [a + cf * x for a, x in zip(acc, A_int[k])]
        if acc != A_tr[r]:
            ok = False
    print(f"   (b) truncated chart = S' * full chart: {'holds' if ok and outside == 0 else 'FAILS'}; "
          f"S' unitriangular, {offdiag} off-diagonal entries, {outside} needed jets outside the packet")
    res_b = ok and outside == 0
    # (c) integer matrix
    Z = toy.zmatrix(A_tr)
    print("   (c) cleared truncated chart has integer entries")
    # (d) full-row minor, if the toy map is onto
    rk, piv = pivots_mod(A_src)
    print(f"   rank of the source matrix mod 2^31-1: {rk} of {toy.M} rows")
    def sub(Mx, rs, cs):
        return [[Mx[r][c] for c in cs] for r in rs]
    def uvec(rs, cs):
        return [sum(cols[c][1][i] for c in cs) - sum(rows[r][2][i] for r in rs) for i in range(m)]
    def relations(rs, cs, tag):
        d_src, d_int, d_tr, d_nr = (det_frac(sub(Mx, rs, cs)) for Mx in (A_src, A_int, A_tr, A_nr))
        dZ = det_frac(sub(Z, rs, cs))
        u = uvec(rs, cs)
        assert d_int == d_src * prod(Fr(toy.q[i]) ** u[i] for i in range(m)), "Delta_sc != Delta prod q^u"
        assert d_int == d_nr * prod(Fr(toy.B[i]) ** u[i] for i in range(m)), "Delta_sc != prod B^u Delta_nr"
        clear = prod(toy.Dxi(cols[c][0]) for c in cs) * prod(Fr(toy.Qlcm[i]) ** u[i] for i in range(m))
        assert dZ == clear * d_tr, "Z != clearing * truncated determinant"
        return d_src, d_int, d_tr, dZ, u
    if rk == toy.M and want_full:
        rs = list(range(toy.M))
        d_src, d_int, d_tr, dZ, u = relations(rs, piv, "full")
        assert d_src != 0
        same = d_tr == d_int
        print(f"   (d) full-row minor on {toy.M} pivot columns: Delta != 0; Delta_sc = Delta*prod q_i^u_i and = prod B_i^u_i * Delta_nr: ok; u={u}")
        print(f"       truncated minor == full-log minor: {same};  Z = prod D(xi) prod Q_i^u_i Delta_sc is an integer: {dZ.denominator == 1 and same}")
        assert all(x >= 0 for x in u)
        lhs = sum(toy.w[i] * u[i] for i in range(m))
        print(f"       u_i >= 0; sum w_i u_i = {lhs} <= MH(1-wbar) = {toy.M * toy.H * (1 - toy.wbar)}: {lhs <= toy.M * toy.H * (1 - toy.wbar)}")
        for p in primes:
            print(f"       v_{p}(Z) = {vq(dZ, p)} >= v_{p}(Delta_sc) = {vq(d_int, p)}: {vq(dZ, p) >= vq(d_int, p)}"
                  f"   (p divides pivots: {[x for x in toy.q if x % p == 0]})")
        # a few other column selections (same rows): truncation must not change any full-row minor
        agree = 0
        for _ in range(4):
            cs = sorted(rnd.sample(range(len(cols)), toy.M))
            a, b = det_frac(sub(A_int, rs, cs)), det_frac(sub(A_tr, rs, cs))
            assert (a == b) == res_b or a == b
            agree += (a == b)
        print(f"       4 random full-row column selections: truncated == full-log on {agree} of 4")
        full = (rs, piv, dZ)
    else:
        full = None
        if want_full:
            print("   (d) the toy map is not onto; scaling identities are tested on square submatrices below")
    # (e) square submatrices (any rows, any columns): scaling and clearing identities are formal
    cnt = 0
    for _ in range(nsub):
        rs = sorted(rnd.sample(range(toy.M), min(subsize, toy.M)))
        cs = sorted(rnd.sample(range(len(cols)), len(rs)))
        relations(rs, cs, "sub")
        cnt += 1
    print(f"   (e) Delta_sc = Delta prod q^u = prod B^u Delta_nr and Z = clearing * Delta_tr on {cnt} random square submatrices")
    return A_int, A_tr, Z, full, res_b


def check_CV(toy, Z, full, qs=(2, 3), seed=5, nsub=8, subsize=10):
    from scipy.optimize import linear_sum_assignment
    import numpy as np
    rnd = random.Random(seed)
    labs, C, V = toy.CV()
    rows, cols, m = toy.rows, toy.cols, toy.m
    # entrywise factorization
    nz = 0
    for r in range(len(rows)):
        supp = [k for k in range(len(labs)) if C[r][k]]
        for c in range(len(cols)):
            assert sum(C[r][k] * V[k][c] for k in supp) == Z[r][c], ("CV != Z", rows[r], cols[c])
        nz += len(supp)
    print(f"   (f) integer matrix = C*V entry by entry ({len(rows)} x {len(labs)} x {len(cols)}; {nz} nonzero entries of C)")
    # divisibility of C by prod g_i^(b_i-gamma_i)
    for r, (J, lam, gam) in enumerate(rows):
        for k, (J2, z, b) in enumerate(labs):
            if C[r][k]:
                assert C[r][k] % prod(toy.g[i] ** (b[i] - gam[i]) for i in range(m)) == 0
    print("       prod g_i^(b_i-gamma_i) divides every entry of C")
    def bound(rs, q):
        big = 10 ** 9
        cost = np.full((len(rs), len(labs)), big, dtype=np.int64)
        for a, r in enumerate(rs):
            gam = rows[r][2]
            for k, (J2, z, b) in enumerate(labs):
                if C[r][k]:
                    cost[a, k] = sum((b[i] - gam[i]) * vq(toy.g[i], q) for i in range(m))
        ri, ci = linear_sum_assignment(cost)
        tot = int(cost[ri, ci].sum())
        return None if tot >= big else tot
    def sub(Mx, rs, cs):
        return [[Mx[r][c] for c in cs] for r in rs]
    tests = []
    if full is not None:
        tests.append((full[0], full[1], "full-row minor"))
    tries = 0
    while len(tests) < nsub + (1 if full is not None else 0) and tries < 400:
        tries += 1
        rs = sorted(rnd.sample(range(len(rows)), min(subsize, len(rows))))
        cs = sorted(rnd.sample(range(len(cols)), len(rs)))
        tests.append((rs, cs, "random"))
    for q in qs:
        worst, n_nonzero, n_pos = None, 0, 0
        for rs, cs, tag in tests:
            d = det_frac(sub(Z, rs, cs))
            if d == 0:
                continue
            n_nonzero += 1
            bd = bound(rs, q)
            assert bd is not None
            act = vq(d, q)
            assert act >= bd, ("distinct-label bound violated", q, tag, act, bd)
            n_pos += (bd > 0)
            if tag == "full-row minor":
                print(f"       q={q}: full-row minor: v_q(Z) = {act} >= distinct-label bound {bd}")
            worst = (act - bd) if worst is None else min(worst, act - bd)
        print(f"       q={q} (v_q(g_i) = {[vq(x, q) for x in toy.g]}): v_q(det) >= distinct-label bound on {n_nonzero} nonzero minors, "
              f"bound positive on {n_pos}, smallest slack {worst}")


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "A"
    if which == "A":
        # n = 2 (one slope coordinate), two tuples; 2 and 3 divide pivots; 3 divides every logarithmic coefficient
        toy = Toy(betas=[Fr(3, 2), Fr(5, 3)], tuples=[(1, 6, 12), (-2, 3, 9)], w=[1, 2], omega=1, v=1, theta=Fr(1, 2), H=6, K=2, label="A")
        A_int, A_tr, Z, full, okb = check_all(toy)
        check_CV(toy, Z, full)
    elif which == "Aneg":
        # negative control: truncation shorter than allowed (T v < w/theta)
        toy = Toy(betas=[Fr(3, 2), Fr(5, 3)], tuples=[(1, 6, 12), (-2, 3, 9)], w=[1, 2], omega=1, v=1, theta=Fr(1, 2), H=6, K=2, T=[1, 2], label="A-negative-control")
        check_all(toy)
    elif which == "B":
        # torus weight above jet weight (omega > v), so that the distinct-label bound of Section 9 bites
        toy = Toy(betas=[Fr(3, 2), Fr(5, 3)], tuples=[(1, 6, 12), (-2, 3, 9)], w=[1, 2], omega=2, v=1, theta=Fr(1, 3), H=8, K=2, label="B")
        A_int, A_tr, Z, full, okb = check_all(toy)
        check_CV(toy, Z, full)
    elif which == "C":
        # n = 3 (two slope coordinates), three tuples in general position
        toy = Toy(betas=[Fr(3, 2), Fr(5, 3), Fr(7, 5)], tuples=[(1, 6, 3, 12), (-2, 3, 12, 9), (5, 9, -6, 6)], w=[1, 2, 2], omega=1, v=1,
                  theta=Fr(1, 2), H=4, K=2, label="C")
        A_int, A_tr, Z, full, okb = check_all(toy, subsize=10)
        check_CV(toy, Z, full, subsize=8)
