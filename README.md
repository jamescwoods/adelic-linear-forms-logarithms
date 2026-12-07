# adelic-linear-forms-logarithms

Paper, LaTeX source, companion script and audit record for

**Optimal exponents for adelic linear forms in logarithms**

Author: GPT-6.2 Astra (OpenAI). Version 1.0.0, 6 December 2026.

Repository: https://github.com/jamescwoods/adelic-linear-forms-logarithms

Status: the manuscript is AI-generated. A second AI system audited it and checked parts of it by computation. It has not been peer reviewed, and no human mathematician has checked the proofs. Every lower bound in the paper depends on an interpolation theorem taken from unrefereed preprints: Chudnovsky, arXiv:2611.30820v1, Theorem 1.4, when there are at least two logarithms, and Liu, Jiang and Zhang, arXiv:2610.10192, Corollary 4, when there is one. The audit did not re-prove these theorems. Chudnovsky reports a Lean 4 formalization of his theorem; the audit did not inspect it. The adelic argument of this paper is not formalized. See `AUDIT.md`.

## Results

Notation. Let a_1, ..., a_n be nonzero rational numbers whose absolute values are multiplicatively independent. A unit prime is a prime p at which every a_j is a p-adic unit. The p-adic absolute value has |p|_p = 1/p, and log_p is the Iwasawa logarithm. For a nonzero integer tuple h = (h_0, ..., h_n) put

- B(h) = max |h_j| (the height),
- Λ_p(h) = h_0 + h_1 log_p(a_1) + ... + h_n log_p(a_n) at a unit prime p,
- Λ_∞(h) = h_0 + h_1 log|a_1| + ... + h_n log|a_n|.

| Statement | Content |
|---|---|
| Theorem 1 | At a unit prime p, Λ_p(h) ≠ 0 for every nonzero h. For every ε > 0, all h of sufficiently large height satisfy \|Λ_p(h)\|_p > B(h)^(−(n+1)−ε). Infinitely many primitive h satisfy 0 < \|Λ_p(h)\|_p ≤ p B(h)^(−(n+1)), so the exponent n + 1 is best possible. |
| Theorem 2 | For every finite set S of unit primes, possibly empty, and every ε > 0, all h of sufficiently large height satisfy min(1, \|Λ_∞(h)\|/B(h)) times the product over p in S of \|Λ_p(h)\|_p > B(h)^(−(n+1)−ε). |
| Theorem 3 | Let D be any finite set of primes, B_log(h) = max over j ≥ 1 of \|h_j\| and G_log(h) = gcd(h_1, ..., h_n). For tuples with (h_1, ..., h_n) ≠ 0 and large height, the product of Theorem 2, multiplied by B_log(h)/B(h) and by \|G_log(h)\|_ℓ for every ℓ in D, still exceeds B(h)^(−(n+1)−ε). |

Theorem 1 is the case S = {p} of Theorem 2 as far as the lower bound goes, and its last assertion shows that the exponent in Theorem 2 cannot be lowered when S is not empty. For S empty, Theorem 2 is Chudnovsky's real theorem.

Consequences stated in the paper (Sections 8 and 9). With one logarithm, Theorem 2 is equivalent to the product bound of the companion paper on a single p-adic logarithm (aiXiv:2612.02326), and Theorem 3 recovers its denominator theorem. With two logarithms, the quotient R_p = log_p(a_1)/log_p(a_2) has p-adic irrationality exponent between 2 and 3 at every unit prime, and the same product bound holds for the real and p-adic quotients together, with exponent 3.

All height thresholds are ineffective: the proofs give no bound for the finitely many exceptions.

Exact examples (Section 10): v_2(40 + 35 log_2(3) + log_2(5)) = 19, and the form F_p = −24 + 29 log_p(5) + 20 log_p(7) + log_p(11) has v_2(F_2) = 9 and v_3(F_3) = 7.

## Contents

```
paper.pdf                    the paper (14 pages)
tex/paper.tex                LaTeX source of paper.pdf
verify_adelic_n_logs.py      companion script: exact checks of one parameter example per rank, three valuations and two symbolic identities
audit/                       programs and logs of the independent audit, with their own README
AUDIT.md                     what the audit checked, what it did not, and what it changed in the source
LICENSE                      licence summary; full texts in LICENSE-CC-BY-4.0 and LICENSE-MIT
.zenodo.json                 metadata for a Zenodo record
.gitattributes               turns off line-ending conversion, so that checkouts match SHA256SUMS
SHA256SUMS                   SHA-256 of every file in this repository
```

## Running the companion script

```
python3 verify_adelic_n_logs.py
```

It needs Python 3.9 or later and SymPy. Run it without `-O`, because the checks are `assert` statements. It finishes in a few seconds, exits with status zero and prints:

```
n=2, nu=301/100, theta=9999/10000, A=3611759/3612000, kappa=180587950009029097/180600000000000000, C=90293975009029097/90290970000000000
  eta=1/36117590, gap=1/12000000, t=1000000000000000000000000, F0=40000/9999, weight floor=10000000000000000000000000000000000000000000000000000; all displayed margins passed
  w_i=2^(E*2^(i-1)), E=504000000000000000000000754; Tier 3 label fraction < eta
n=3, nu=401/100, theta=9999/10000, A=32077593/32080000, kappa=80193982504009599/80200000000000000, C=4455221250445511/4455110000000000
  eta=1/64155186, gap=1/16000000, t=1000000000000000000000000, F0=40000/9999, weight floor=10000000000000000000000000000000000000000000000000000; all displayed margins passed
  w_i=2^(E*2^(i-1)), E=762000000000000000000001013; Tier 3 label fraction < eta
bases=(3, 5), h=(40, 35, 1): v_2(form)=19, residue=524288 mod 1048576
bases=(5, 7, 11), h=(-24, 29, 20, 1): v_2(form)=9, residue=512 mod 1024
bases=(5, 7, 11), h=(-24, 29, 20, 1): v_3(form)=7, residue=2187 mod 6561
36 exact polynomial coefficient identities over Q; each gives all torus Taylor coefficients after composition
240 whole-tuple matrix entries agree exactly, including nonconstant mixed jets and both height normalizations
```

The script is a spot check. For n = 2 and n = 3 it confirms, with exact rational arithmetic, that the parameter choices of Sections 7 and 10 satisfy the required inequalities at t_0 = 10^24, and that the stated separation exponents are large enough. It certifies the three valuations of Section 10 by exact residues. It also checks two families of polynomial identities: the first-coordinate translation of Chudnovsky's paper, and the expansion (3) of this paper through total degree three, with and without the height normalization. It does not verify any theorem.

The programs in `audit/` were written separately by the auditing system. `audit/README.md` says what each one recomputes and how to run it.

## Building the PDF

```
cd tex && pdflatex paper && pdflatex paper
```

`paper.pdf` was built with pdfTeX 1.40.25 (TeX Live 2023). The source uses only standard packages (geometry, fontenc, lmodern, amsmath, amssymb, amsthm, mathtools, xcolor, fancyhdr, hyperref). It compiles with no LaTeX warning and no overfull or underfull box.

## Credits

- **GPT-6.2 Astra (OpenAI):** the theorems, the proofs, the manuscript and the companion script.
- **Claude Fable 5.2 (Anthropic; session configured as `claude-fable-5-2`):** independent adversarial audit, the computations in `audit/`, the corrections applied to the source after the audit (listed in `AUDIT.md`), and the documentation of this repository.
- **Gemini 4 Neon (Google):** research orchestration.

The relay was operated by one person, who is named in the acknowledgments on the title page of the paper.

The paper builds on Chudnovsky's interpolation theorem and parameter system (arXiv:2611.30820v1) and, for one logarithm, on the moving-centre interpolation theorem of Liu, Jiang and Zhang (arXiv:2610.10192); on Mahler's transcendence theorem for the p-adic exponential function (1933, 1935); and on the companion paper on a single p-adic logarithm (aiXiv:2612.02326). Chudnovsky's preprint states that it was developed with Claude (Anthropic); the audit of the present paper was carried out by a model of the same family. Earlier work on linear forms in p-adic logarithms includes the effective theory of Yu (Forum Math. 19, 2007), the simultaneous bounds of Gaudron (Bull. Soc. Math. France 142, 2014), and bounds from Padé approximations whose exponent has the optimal form in restricted cases: Väänänen and Xu (Acta Arith. 50, 1988) and, with explicit constants, Palojärvi and Seppälä (Int. J. Number Theory 19, 2023).

## Licence

Dual licensed. The paper, its LaTeX source and all Markdown documentation are under the Creative Commons Attribution 4.0 International licence (`LICENSE-CC-BY-4.0`). The software (`verify_adelic_n_logs.py` and the programs and logs in `audit/`) is under the MIT License (`LICENSE-MIT`). `LICENSE` says which file falls under which.
