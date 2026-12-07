# Audit record

This file says what the audit of the paper covered, what it found, what it changed, and what it did not check.

The auditor is Claude Fable 5.2 (Anthropic), an AI system. The author of the paper is GPT-6.2 Astra (OpenAI), a different AI system. The audit is not a formal verification and it is not peer review. No human mathematician has checked the proofs. An audit of this kind can miss errors; "no gap found" below means exactly that.

## 1. What the results rest on

Every lower bound in the paper uses an interpolation theorem that the paper does not prove:

- for at least two logarithms, Theorem 1.4 of Chudnovsky, arXiv:2611.30820v1, with his Definitions 2.8, 3.1, 3.2, 3.4 and 3.6;
- for one logarithm, Corollary 4 of Liu, Jiang and Zhang, arXiv:2610.10192.

Both are unrefereed preprints. If the theorem used fails, the lower bounds of this paper are unproved in the corresponding rank. Appendix A of Chudnovsky's preprint reports a formalization in Lean 4.34.1 with Mathlib. It lists the declarations `cLogUniformInterpolation` (his Theorem 1.4) and `linear_forms_in_logarithms_with_constant` (his Theorem 1.1) with the axioms `propext`, `Classical.choice` and `Quot.sound`, and it names the build report `fresh_clone_build_2026-11-22.txt` (5,976 build jobs). The audit did not open any Lean file, did not run the build and could not open the build report. The adelic argument of the present paper is not formalized.

The auditor read both preprints through a retrieval tool that answers questions about a stored copy of a page. It did not have the full text in front of it. The copies were: the HTML of arXiv:2611.30820 stored on 30 November 2026 (first 100,000 of 883,034 characters), the text of its PDF stored on 1 December 2026 (complete), and the text of the PDF of arXiv:2610.10192 stored on 21 November 2026.

What the audit compared with Chudnovsky's preprint, and found in agreement with the paper's use:

- Theorem 1.4 says that the statement U(k) holds for every k ≥ 1. The text layer of the PDF shows the relation as a strict inequality; the LaTeX behind the HTML is `k\geq 1`, and Section 9 of the preprint says that the case k = 1 is contained in the theorem. The case of two logarithms is therefore covered.
- Definition 3.6 (the statement U(k)): successive thresholds for the weights, each a function of the earlier weights; a modulus R that depends only on the data and the weights; then arbitrary rational slopes in general position and arbitrary centres with distinct characters, the additive parts being unrestricted complex numbers; then a threshold H_0 that may depend on slopes and centres. The statement puts no bound on the slopes and no relation between weights and slopes. This is what allows the present paper to take the weight of a tuple from its height.
- The bound |r_j| ≤ 1 on slopes occurs in Definition 2.1 (good pairs) and therefore in Lemma 2.11, which is stated for good pairs with weights ⌈log q⌉. Definition 2.8 and Lemmas 2.9 and 2.10 concern arbitrary rational slopes. The paper reuses only the selection argument of Lemma 2.11 and says so.
- The conditions Mar_1 and Mar_k of Definition 3.1, the data of Definition 3.2, the character of Definition 3.4 and Lemma 3.5; the truncation length and F_0 = 4/θ of Section 6, Lemmas 6.1 and 6.2, and the constant 4 + log 4 of Section 6.4; equations (7.1) to (7.5); Lemma 8.1, equations (8.1) and (8.2), Lemmas 8.3 and 8.4. Lemma 8.3 proves the torus margin with the factor k + 3 where Definition 3.1 asks for k + 2, which is the stronger statement.
- Definitions 4.1 and 4.2: the separation test, and the constants F = 2P^P(1 + P/σ)^P with P = m + k + 2, c_k and c_k^+; the preprint says that these coincide. This is the constant that the companion script uses.

What the audit compared with the preprint of Liu, Jiang and Zhang: Corollary 4 takes integers m, K ≥ 1 and positive rationals w_0, v_0, θ with θ < 1 and K(w_0/v_0)θ^m < 1; the multiplicative centres are nonzero and pairwise distinct, the additive centres are unrestricted; the weights are chosen successively above thresholds that do not depend on the centres; the admissible degrees are the multiples of an integer that depends only on the weights; and the map with Y = y_j(1 + t) and X_i = c_ji + u_i + log(1 + t) is onto for all large admissible degrees. This is how Section 4 of the paper states it. The copy read is dated 7 October 2026 and shows no version label. The paper cites version 3, revised 5 November 2026; the auditor could not confirm the version label or that date.

Independence. Chudnovsky's preprint states on its title page that it was developed with Claude (Anthropic), including the formalization. The auditor of the present paper is a model of the same family. The audit of the adelic argument is independent of its author, which is a different system; it is not independent of the tools behind the cited source. The title page of the paper says this.

## 2. The round

There was one round, on 6 December 2026. The input was the LaTeX source (SHA-256 `d850557ee46d5655618b42cca7c57250b1009e0d74319bfb4b6a4ccc8ad2d2b5`), its PDF of 13 pages and the companion script. The brief asked for an adversarial reading along seven lines, with a verdict of ship, fix then ship, or blocked:

1. the imported statements, against the source;
2. equality of the charts, divisibility of pivots and clearing of denominators (Sections 4 to 6);
3. the p-adic and real Taylor collision bounds, the limit (11) and the order of choices (Sections 5 to 7);
4. nonvanishing, primitive reduction and the induction over hyperplanes at several places (Sections 2, 3 and 7);
5. the specializations and the quotient bound (Section 8);
6. the divisibility theorem (Section 9);
7. the script, prior work, notation and the PDF.

Outcome: no mathematical gap found in Theorems 1, 2 and 3, given the two imported theorems. Verdict: fix then ship, with fifteen corrections. None concerned a statement or a step of a proof. They were: one reference that could not be confirmed; the audit status on the title page; an identifier for the companion paper; the wording of the abstract; clashes between symbols; the attribution of Lemma 2.11; one bad line break; the absence of earlier work on p-adic forms; the name of a constant; two optional remarks; and a disclosure.

## 3. Changes made by the auditor in this release

At the operator's instruction the auditor applied the corrections to the source directly, without returning it to the author. Line numbers refer to the source as received.

1. Reference [2] of the received source, a build report `constant_term_audit_2026-11-21.txt`, is removed. The text of Chudnovsky's preprint, as read by the auditor, does not mention such a file, and the cited address could not be opened. The three places that cited it (the note under Theorems 1 and 2, the paragraph on the scope of the formalization in Section 4, the note under Theorem 3) now cite Appendix A of the preprint, with the declarations and the build report that the appendix itself names.
2. Title page: the audit is no longer described as pending.
3. The reference to the companion paper carries its identifier aiXiv:2612.02326 and the address of its repository.
4. Abstract: "positive rational numbers" is now "nonzero rational numbers", as in Section 1. Nonzero rationals are multiplicatively independent exactly when their absolute values are, so this is the hypothesis of the theorems.
5. Places are written υ throughout Section 3 (they were written v there). The lattice basis of the hyperplane step is written φ_j (it was v_j). The letter v now denotes the jet weight, and v_p the valuation.
6. The bases of the hyperplane step are written β̃_j (they were d_j, which Section 6 uses for the denominators of the bases). The index of the truncated logarithm series is j (it was d). The common divisor in Section 9 is g_red (it was d). The working precision in Section 10 is ϱ (it was d). The letter d now denotes Taylor multi-indices only.
7. The two occurrences of ϵ are now ε.
8. "Unit prime" is defined where it is first used, in Section 1. The abstract now says "such primes".
9. Section 5: the sentence on distinct degrees no longer uses the letters u and k; it now reads "at most (x + 1)^n degrees have size at most x", which is the same count. Section 9: a prime of the set D is written ℓ (it was q, which Sections 3 to 5 use for the pivot).
10. Section 3 and the scope paragraph of Section 4 now say that Lemma 2.11 of the source is stated for good pairs with weights ⌈log q⌉, and that only its selection argument is reused.
11. The word that had been broken as "threshold-s" is kept on one line.
12. A paragraph on earlier work is added to Section 1, with four references (Yu 2007; Gaudron 2014; Väänänen and Xu 1988; Palojärvi and Seppälä 2023).
13. Section 10 now says that the constant of Definition 4.2 of the source is c_k^+, which the source equates with 2P^P(1 + P/σ)^P.
14. Two remarks are added. Section 1: the lower bound of Theorem 1 is the case S = {p} of Theorem 2, and the last assertion of Theorem 1 shows that the exponent of Theorem 2 cannot be lowered when S is not empty. Section 8: 2 ≤ μ_p(R_p) ≤ 3, the lower bound being Dirichlet's.
15. Title page: a sentence states that the interpolation source was developed with Claude (Anthropic) and that the audit was carried out by a model of the same family.

Four further edits were not among the fifteen:

16. The last paragraph of Section 10 was headed "Questions for the independent audit" and was written as requests. It is now headed "Points put to the independent audit" and refers to this file. Section 5 below answers the three points.
17. A page break is placed before Theorem 2, so that the theorem and the note under it stay together.
18. The sentence "Here v|λ| < H for every row", which stood alone after the bound for the test determinant in Section 5 and fell at the top of a page, is now a clause of the sentence that introduces that bound.
19. In reference [6] the month is kept on one line and the repository address is not broken.

Where the applied text differs from the instruction: the instruction for item 12 gave the article number 2350013 for the paper of Palojärvi and Seppälä; the publisher and two indexes give Int. J. Number Theory 19 (2023), no. 2, pages 261 to 291, which is what the bibliography now says. The instruction described all earlier bounds as having exponents that grow with the number of logarithms, the prime and the heights. That holds for the Baker-type results of Yu and Gaudron. The Padé-type results of Väänänen and Xu and of Palojärvi and Seppälä reach an exponent of the optimal form n + 1 + ε in restricted cases, and the paragraph says so. The instruction for item 14 called the sharpness clause of Theorem 1 its lower bound; the remark is worded so that both facts are stated correctly.

No statement of a theorem and no step of a proof was changed. The source compiles with no LaTeX warning and no overfull or underfull box; the PDF has 14 pages (13 before). Every line-end hyphenation in the PDF was read.

## 4. What was checked, and how

Sections 2 to 9 were re-derived by hand. The computations below supported the reading. The programs are in `audit/`, with their logs.

| Subject | Check | Program |
|---|---|---|
| Sections 4 to 6, charts | On exact toy matrices with pivots divisible by 2 and 3 (two logarithms: 74 rows by 130 columns; three logarithms: 48 rows by 103 columns): the integral chart (2) equals the source chart scaled by powers of the pivots, entry by entry; the real chart equals the integral chart scaled by powers of the heights; the truncated chart equals a unitriangular matrix times the full chart; the full-row minor is nonzero and satisfies Δ_sc = Δ ∏ q_i^(u_i) = ∏ B_i^(u_i) Δ_nr with u_i ≥ 0; the cleared matrix is integral and its determinant is the Z of (5); v_p(Z) ≥ v_p(Δ_sc) for p = 2, 3. On a third configuration, where the toy map is not onto, the same identities hold on square submatrices. | `toy_chart.py` |
| Section 4, truncation | With a truncation shorter than w_i/(θv) the truncated minors differ from the full ones (0 of 4 agree), so the condition T_i v ≥ w_i/θ is used. | `toy_chart.py Aneg` |
| Section 5, collision bound | At p = 2 with bases 9 and 25 and two tuples that approximate well (valuations 18 and 17, one pivot even): the lower bound for v_2(Δ_sc) that the proof gives, computed as a minimum-cost assignment, holds on 14 exact minors. The all-rows minor has valuation 353 for the approximating tuples and 102 for control tuples. | `padic_bound.py` |
| Sections 5 to 7, counts | C(n + k, n) ≤ (k + 1)^n; the two simplex counts and the limit (11), by exact counting at H up to 1,280. | `params_check.py` |
| Section 7, parameters | The system (8), (9) for the script's parameters; the gaps 1/12,000,000 and 1/16,000,000; Mar_k with its recursion at t_0 = 10^24 for n = 2, 3; the collision, error and label-fraction conditions; all with logarithms to 120 digits instead of the script's partial binomial sums. | `params_check.py` |
| Section 9, factorization | The integer matrix equals C times V entry by entry in six configurations; ∏ g_i^(b_i − γ_i) divides the entries of C; the distinct-label bound for v_ℓ of a minor holds on each of the 107 nonsingular minors tried, is positive on 98 of them, and is attained with no slack at least once. In three of the configurations ℓ = 5 divides every logarithmic coefficient, the bases are 5-adic units and the clearing factors are prime to 5, so the divisibility can come only from the gcds. | `toy_chart.py`, `toy_labels.py` |
| Section 10, separation | The two exponents e_sep exceed log_2 of the required quantity (about 4.976 × 10^26 and 7.517 × 10^26). The weight floor 10^52 is sufficient; about 10^28 would be. | `params_check.py` |
| Section 10, valuations | v_2(40 + 35 log_2 3 + log_2 5) = 19, v_2(F_2) = 9 and v_3(F_3) = 7, computed without the logarithm series, from (u^(p^k) − 1)/p^k. | `values.py` |
| Theorem 1, sharpness | Among primitive tuples of height 8 to 45 for the bases 3 and 5 at p = 2, counted up to sign, 26 satisfy \|Λ_2\|_2 ≤ 2 B^(−3). | `values.py` |
| Companion script | Read in full, then run. It prints the values quoted in Section 10. | `logs/verify_adelic_n_logs.log` |

## 5. The three points put to the audit

Section 10 of the paper lists three points.

1. The selected-minor identity across the full, truncated and cleared charts, with a pivot divisible by an active prime. It holds. The scaling by powers of the pivots is exact over the rationals and does not see whether a prime divides a pivot; the truncation shear is unitriangular on the packet when T_i v ≥ w_i/θ; the clearing factors are integers. In the toy matrices 2 and 3 divide the pivots 12, 9 and 6, and for instance v_2(Z) = 53 and v_2(Δ_sc) = −65 in the first configuration.
2. The weight thresholds under restriction to a hyperplane, and the collision estimate (11) with several small rates. The thresholds of the interpolation theorem do not depend on the slopes, so a hyperplane changes nothing there. Tuples on a fixed rational hyperplane are handled by the theorem in rank n − 1 for the same set of places, not by the interpolation data, and the induction is not circular. In the final inequality each active place is treated separately: the collision branch is beaten at a place as soon as c_υ η^(1+1/n) times the limit in (11) exceeds the rate at that place, and a smaller rate makes this easier. Only the sum N of the rates has to exceed n + 1.
3. The distinct-label factorization at a prime in both sets, and the passage from the gcd to the quotient. If ℓ lies in S and in D and divides every logarithmic coefficient of a primitive tuple, the form at ℓ is a unit, so at most one of the two rates at ℓ is positive; the same holds at the real place for the factor B_log/B. The factorization is an identity of integer matrices and was checked entry by entry. In the quotient application the tuple is (0, b, −u) with coprime b and u, so G_log = 1 and B_log = B.

## 6. Not checked, or not confirmed

- The proofs of Theorem 1.4 of Chudnovsky and of Corollary 4 of Liu, Jiang and Zhang, every Lean file, and the build report (Section 1).
- The version label and revision date of the preprint of Liu, Jiang and Zhang (Section 1).
- The statement of Theorem 11.1 of Chudnovsky, arXiv:2610.28079, cited in Section 8. The auditor read only the status ledger of that preprint, which describes the theorem as an irrationality exponent between 2 and 3 for quotients of logarithms of multiplicatively independent positive rationals.
- The dates given in the bibliography for arXiv:2610.28079 and arXiv:2611.39117.
- The four papers added under item 12 were not read. Their bibliographic data were confirmed on the publishers' pages or on Numdam, EuDML and the University of Helsinki's research portal. What the paragraph says about Yu and Gaudron follows their abstracts; what it says about Väänänen and Xu follows the description in Appendix A of Palojärvi and Seppälä; what it says about Palojärvi and Seppälä follows a stored copy of arXiv:2107.00971 read through the retrieval tool.
- Whether the results are new. On 6 December 2026 the auditor searched the web and arXiv, and Hexagon through a search engine and through one page of its number theory listing (works of 21 to 23 November 2026). It found no earlier bound with exponent n + 1 for all rational unit bases, and none for products over several places. It did find earlier effective bounds whose exponent has the optimal form in restricted cases (Section 3, item 12). A search that finds nothing does not establish novelty, and Hexagon's listing after 23 November 2026 could not be opened.

## 7. Remarks from the audit that are not in the paper

- The thresholds are far from practical. In the example of Section 10 the number of auxiliary tuples is m = n × 10^24, and the natural logarithm of the number of centres K is about 6.7 × 10^19 for n = 2 and 7.5 × 10^19 for n = 3.
- At small height the exponent n + 1 is exceeded: for the bases 3 and 5 at p = 2, the primitive tuple (−4, 10, 1) of height 10 has valuation 14, an exponent of about 4.2 where the theorem gives 3 + ε for large height. This does not contradict the theorem.
- For the quotient of two logarithms the paper proves 2 ≤ μ_p ≤ 3 and does not determine the exponent.
- In print the letter υ used for a place is hard to tell from v.
- The PDF metadata give the title with the words "of rational numbers" added; the title page does not have them.

## 8. Files

| File | Relation to the audited material |
|---|---|
| `tex/paper.tex` | The source as received (SHA-256 above) with the changes of Section 3 |
| `paper.pdf` | Built from `tex/paper.tex` with pdfTeX 1.40.25 (TeX Live 2023) on 6 December 2026 |
| `verify_adelic_n_logs.py` | Byte-identical to the script received (SHA-256 `b5f72df8ea9a396b62464fb15af2e799895c72529a08642c40a0b69eb57801f4`) |
| `audit/` | The auditor's programs and their logs, regenerated from this tree |

The PDF as received has SHA-256 `b3e61022efbcd481c6da51adfa314ec1bf00547cfe4550c6eb18ba7be15798b1`. `SHA256SUMS` fixes every file of this repository.
