# Paper 12 — band weights for Proposition (1+α)

Status 2026-12-28: draft, revised after three internal reviews (of commits 2384bec, 95b200c and 80f0f45); not refereed.
**No exponent below 1.699998 is obtained or claimed.**

## Files
- `paper12_goldbach_1_plus_alpha_draft.tex/.pdf` — draft.
- `goldbach_1_plus_alpha_opt.py` — single thread, about 95 s. Writes `.json` and `.log`. Floating point, exploratory.
- `verify_constant_enclosure.py` — independent check of the level-1/2 constant, single thread, 7 s
  (argument = mesh multiplier, default 32); writes `verify_constant_enclosure_<arg>.json/.log`.
  The proof in the paper refers to the argument 32. `verify_constant_enclosure_48.json/.log` is a run of the
  same program on a finer mesh, kept as a stability check only.
- `make_paper12_figures.py` — `fig1_alpha_history.pdf`, `fig2_oblique_domain.pdf`, `fig3_variational_gain.pdf`.

## What is in the draft
- Theorem 1.1 (proved in full at level 1/2 from the linear sieve, Bombieri–Vinogradov, Pan–Ding): for band weights the
  lower bound is a concave piecewise linear functional (a linear programme); switching a marked sum never helps;
  transfer identity C(b) = C(1) − 8 log(1/b) at level 1/2 **when the fixed partition has a band edge t\* with
  1/2 − α0/2 ≤ t\* ≤ τ_b** (for all b ≥ (1−α0)/(1+α0) if 1/2 − α0/2 is itself an edge).
- Corollary 1.3: D_{1,2}(N) ≥ 0.9358 H_N and Proposition (1+1.8897), level 1/2 only. It uses the explicit weight
  W\* and the substitution Λ_b(W\*) = Λ_1(W\*) − 8 log(1/b) (b ≥ 0.53), not the transfer identity.
- Calibration: 11 printed constants of Li–Liu (arXiv:2606.05224) reproduced; the thresholds 1.9, 1.894,
  1.737365562, 1.7077 reproduced from printed constants. Li–Liu (6.24) integrates f_1 where s<2 (harmless).
- Numerical statement 1.2 (floating point, NOT certified, exploratory):
  - level 1/2 only, α0 = 1/13.27: constant 0.9385, exponent 1.8893;
  - twin primes, Li–Liu levels, α0 = 1/12: constant 1.1355, exponent 1.7372 (Li–Liu: 1.75).

## Enclosure of Λ_1(W\*) (outward rounding)
| argument | program end points | six decimals, rounded outward |
|---|---|---|
| 32 (used in the proof) | 0.9358649697 … 0.9398836717 | [0.935864, 0.939884] |
| 48 (stability check)   | 0.9361239466 … 0.9397190393 | [0.936123, 0.939720] |

1455 patterns, 733 with positive weight, in both runs. With the lower end 0.935864: Λ_b(W\*) > 0 for
b ≥ 0.889601, and Λ_{0.8897}(W\*) ≥ 8.9·10⁻⁴. The earlier text "0.935865" and "all b > 0.8896" rounded inward and
has been withdrawn.

## Changes of 2026-12-26 (after the internal review)
1. Proposition 3.6 (remainders): A = 6 instead of A = 1. N/log N is not o(H_N) (take N = 2^k); the remainder is
   now O(N log^{-6} N), and the multiplicity of each modulus is bounded (at most 1/(2α0) large prime factors).
2. Proposition 3.7 (switching, main term): the pairs with ap < N/log² N were bounded by N/log N, which is of the
   order of the main term. They are now grouped by the product m = ap: each m has at most 2/α0 representations,
   so they number O(N/log² N). Every a belongs to exactly one short interval; no separate end-point count.
   The closing paragraph on error terms is rewritten accordingly.
3. Theorem 1.1(iv): the existence of the band edge t\* is now an explicit hypothesis; C(b) refers to the fixed
   partition; the "exactly when" statement is restricted to the present lower-bound method.
4. New Lemma 3.9: at level 1/2 the linear-sieve bound is the smaller term of U_i for t ≤ 1/2 − α0
   (A_+(s) ≤ s for s ≥ 1 and Buchstab's ω ≥ 1/2). This justifies the upper end of the enclosure, which is
   computed with the linear-sieve term only.
5. Proposition 4.1: end points rounded outward (0.935864); "positive for b > 0.8896" replaced by the margin at
   b = 0.8897; a rounding budget covering the delay recursion, the index conversion, the cell sums, the
   convolutions and the final additions; the run with argument 48 reported as a stability check.
   `verify_constant_enclosure.py` now prints outward-rounded end points.
6. Table 2: comparison with Li–Liu and Guo et al. by level of distribution and effectivity.

## Open points
1. Corollary 1.3 has a written proof (Section 3.4 and the enclosure). NOT refereed and not checked by a second
   person beyond the internal review above: a constant above Wu's published 0.899 from the same level should be
   read with that in mind. Not a record claim: preprints with stronger input announce larger constants
   (e.g. 2.05987).
2. The enclosure has a-priori rounding bounds checked by hand (budget in Section 4.1); it is not an
   operation-by-operation interval computation. The Pan–Ding mean value theorem is quoted, not reproved.
3. The proof covers level 1/2 only; the twin-prime and GB-PROJ lines remain numerical.
4. Chan (aiXiv:2611.00586), Zhu and Wei (Zenodo), Su–ChatGPT note, and the certificates of arXiv:2612.04463
   (github.com/Nero-17/goldbach-below-two) were not examined.
5. The explicit threshold of arXiv:2612.04463 (Theorem 3.12) uses L(s,χ) ≠ 0 for Re s > 1/2 from the
   verification files of a formal proof.
6. The line "GB-PROJ" (levels displayed in arXiv:2612.04463 §2.1, exponent 1.7875) is a projection only.

## Changes of 2026-12-28 (after the third internal review, of commit 80f0f45; package `Astra 6.3审稿意见/十四篇论文复审包`, folder `paper12/round3`; verdict: to a specialist check of the mean value theorem)

Text only; no program and no number is changed. The review closed the empty-interval point (switching proposition, now 3.8,
ceil(y)−1 end points; its own enumeration of 16,641 boundary cases passed) and reran the enclosure with argument 32:
[0.935864, 0.939884], 1455 patterns, 733 positive.

1. New Remark 3.5 after Lemma 3.4: the exact form of the Pan–Ding mean value theorem that is used (α0 fixed; g real,
   |g| ≤ 1, supported on a ≤ N^{1−α0}; g independent of d, l, y but depending on N; constant depending on A and α0
   only), and how the coefficients of Proposition 3.8 (switching) satisfy it (indicator functions g_j of M ∩ [A_j, A_{j+1}),
   ≪ log³N of them, fixed class l = N). The uniformity in g is declared part of the quoted statement.
   **Not done:** the statement was read in Li–Liu (arXiv:2606.05224, Lemma 3.1) only; the original
   Pan–Ding 1979 paper was not available, and the uniformity in the coefficient was not checked against it.
2. Section 4.1: one sentence that 1.8897 is not replaced by 1.8896 (exp(−0.935864/8) = 0.8896003…) and that W\* is
   not claimed to be optimal in the class.
3. Date line: no review history in the paper.

**Relation to the triple-mark paper** (repository goldbach-twin-triple-mark-band-weights): the two papers share
the linear-sieve reduction, the switching step and the same quoted mean value theorems. Agreement between their
constants is therefore not an independent confirmation of either.

### Literature check of 2026-12-28 (supersedes the "Not done" line of item 1 above)

Lemma 3.4(b) (Pan–Ding) was compared with three public quotations, all in the form of Pan–Pan, *Goldbach Conjecture* §8:
R. Li, arXiv:2309.03218v7, Lemma 4.1 (g real, g ≪ 1, k ≤ E(x), 1/2 ≤ E(x) ≪ x^{1−α}, main term π-form, B(A) = 3A/2 + 17:
identical to (b)); Li–Liu, arXiv:2606.05224v2, Lemma 3.1 with Conjecture WEH (Li(y/m) form); Wu, arXiv:0705.1652v1
(Acta Arith. 114), Lemma 2.3 (li(y/m) form, extra factor μ²(q)3^{ν(q)}). Level, ranges and hypotheses agree; the π- and
li-forms are equivalent (shown in Remark 3.5). **Result on uniformity:** in none of the three is the uniformity of the
implied constant over a family of g with a common bound stated as a separate clause (hypothesis "g ≪ 1", B depending on
A only). Remark 3.5 now says exactly this; the uniform form remains part of the quoted statement. Pan–Ding 1979 and the
Pan–Pan book themselves were not available. Paper now 20 pp.
