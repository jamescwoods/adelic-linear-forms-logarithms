# Independent audit programs

These programs were written by the auditing system (Claude Fable 5.2) on 6 December 2026, during the audit of the paper. They were written separately from the author's companion script and import nothing from it. Comments in the first person are the auditor's.

The programs are research code. They are kept as they were run, apart from two changes made for this repository: the checks of `values.py` now run under a `main()` function, so that `padic_bound.py` can import its two helper functions without printing, and one unused line was removed from `toy_chart.py`. The logs were regenerated from this tree afterwards and agree with the logs of the audit. The programs are not part of any proof. `AUDIT.md` in the repository root says what the audit covered and what it did not.

## Running

From the repository root:

```
python3 audit/toy_chart.py A        # also B, C and Aneg
python3 audit/toy_labels.py
python3 audit/padic_bound.py
python3 audit/params_check.py
python3 audit/values.py
```

Requirements: Python 3.9 or later, with `numpy` and `scipy` (`toy_chart.py`, `toy_labels.py`, `padic_bound.py`) and `mpmath` (`params_check.py`). The logs were produced with Python 3.13.18, numpy 2.5.3, scipy 1.18.1 and mpmath 1.4.1. Each program takes a few seconds. The checks are `assert` statements, so run the programs without `-O`; a program stops with an error if a check fails. All arithmetic on matrices and determinants is exact (rational numbers or integers). Ranks and pivot columns are found modulo the prime 2^31 − 1 and the chosen minors are then confirmed to be nonzero by an exact determinant.

## Programs

| Program | Recomputes | Sections of the paper | Log |
|---|---|---|---|
| `toy_chart.py` | Builds, for small data, the interpolation matrix in five charts: the source chart of Chudnovsky's Definition 3.6, the integral chart (2), the truncated chart, the chart normalized by the heights, and the cleared integer matrix. Checks, entry by entry and on minors, the identities that Sections 4 to 6 assert between them, and the factorization of the integer matrix in Section 9 with the distinct-label bound. Configuration `A`: two logarithms, two tuples, pivots 12 and 9. `B`: the same tuples with torus weight above jet weight; the toy map is not onto there, and the identities are tested on square submatrices. `C`: three logarithms, three tuples, pivots 12, 9 and 6. `Aneg`: configuration A with a truncation shorter than the paper allows, as a negative control. | 4, 5, 6, 9 | `logs/toy_chart_A.log`, `_B`, `_C`, `_Aneg` |
| `toy_labels.py` | The distinct-label bound of Section 9 on nonsingular minors of three further configurations, in which the prime 5 divides every logarithmic coefficient, the bases are 5-adic units and the clearing factors are prime to 5. The bound is computed as a minimum-cost assignment of rows to distinct labels. | 9 | `logs/toy_labels.log` |
| `padic_bound.py` | The 2-adic collision bound behind inequality (4), for the normalized bases 9 and 25. Finds primitive tuples of height at most 60 with large 2-adic valuation, one of them with an even pivot, and compares the exact valuation of minors of the integral chart with the lower bound that the proof gives, for the radii of the paper and for a second admissible pair of radii. Repeats this with control tuples whose constant terms are shifted by one. | 5 | `logs/padic_bound.log` |
| `params_check.py` | The parameter system (8), (9) and the choices (10) for the companion script's parameters at t_0 = 10^24, with logarithms to 120 digits: the Mar conditions and their recursion, the collision condition, the limit (11) against its stated lower bound, the error terms, the label fraction of Section 9, the separation exponents and the weight floor of Section 10. Also counts rows and labels exactly for small data and compares with the limits used in (11). | 7, 9, 10 | `logs/params_check.log` |
| `values.py` | The three valuations of Section 10, computed from (u^(p^k) − 1)/p^k instead of the logarithm series; and a scan of primitive tuples of height at most 45 for the bases 3 and 5 at p = 2. | 1, 2, 10 | `logs/values.log` |

`logs/verify_adelic_n_logs.log` is the output of the author's companion script, run from the repository root.

## Reading the logs

In `toy_chart` logs, "rows M" is the number of jets over all centres, "cols" the number of monomials, and u the vector of net exponents u_i of the paper. Line (b) reports whether the truncated chart is a unitriangular matrix times the full chart with all needed jets inside the packet; in the negative control it is not. Line (d) is the full-row minor on pivot columns. Lines (f) concern Section 9.

In `padic_bound.log` each line gives the exact valuation of a minor and two lower bounds from the proof, both in units of the valuation. A bound may be negative, since the entries of the integral chart have denominators.

## Notation

The programs were written against the source as received. The final paper renamed some symbols.

| In the programs and logs | In the paper |
|---|---|
| `q` in Section 9 checks (`q=2`, `v_q`) | a prime ℓ of the set D |
| `q` as a list of pivots (`pivots q=[12, 9]`) | the pivots q_i |
| `g` (`gcds g=[6, 3]`) | g_i = G_log of tuple i |
| `B` (`heights B=[12, 9]`) | the heights B_i |
| `T`, `Q` | the truncation lengths T_i and the factors Q_i = lcm(1, ..., T_i − 1) |
| `omega`, `v`, `theta`, `w`, `H`, `K` | ω, v, θ, the weights w_i, the cutoff H, the number of centres K |
| `C`, `V` | the two factors of the integer matrix in Section 9 |
| `kappa/A`, `gap g`, `eta`, `t0` in `params_check.log` | κ/A, the gap g of (9), η, t_0 |
