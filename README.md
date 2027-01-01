# Paper 12 — band weights for Proposition (1+α)

Status 2027-01-01: preprint (text of 2026-12-30), revised after four internal reviews (of commits 2384bec, 95b200c, 80f0f45 and 7c7fda6); not refereed.
**No exponent below 1.699998 is obtained or claimed.**

Zenodo: DOI [10.5281/zenodo.25868169](https://doi.org/10.5281/zenodo.25868169) (reserved on 2027-01-01; the link
resolves once the record is published). The DOI is printed in the footnote of the first page of the paper.

## Files
- `paper12_goldbach_1_plus_alpha.tex/.pdf` — the paper, 23 pp. (until commit 32c44e9 the two files were named
  `paper12_goldbach_1_plus_alpha_draft.tex/.pdf`).
- `goldbach_1_plus_alpha_opt.py` — single thread, about 95 s. Writes `.json` and `.log`. Floating point, exploratory.
- `verify_constant_enclosure.py` — independent check of the level-1/2 constant, single thread, 7 s
  (argument = mesh multiplier, default 32); writes `verify_constant_enclosure_<arg>.json/.log`.
  The proof in the paper refers to the argument 32. `verify_constant_enclosure_48.json/.log` is a run of the
  same program on a finer mesh, kept as a stability check only.
- `make_paper12_figures.py` — `fig1_alpha_history.pdf`, `fig2_oblique_domain.pdf`, `fig3_variational_gain.pdf`.
- `check_pattern_mass_identity.py` — floating-point check of Lemma 3.11 (pattern masses against Buchstab's
  function, band by band, with K = 1 and with K(t) = 4/(1−t)) and exact values of Φ(y,z) for u near 1; single
  thread, about 3 s (argument = cells per 1/2000, default 8); writes `check_pattern_mass_identity.log`.
  `check_pattern_mass_identity_16.log` is the same program on cells of half the width (the differences are
  halved). A check only; no proof and no number of the paper depends on it.

## Numbering (same as in commit 7c7fda6; one lemma added at the end of Section 3)
Theorem 1.1, Numerical statement 1.2, Corollary 1.3; Remark 2.1; Definition 3.1, Remark 3.2, Lemma 3.3 (linear
sieve), Lemma 3.4 (mean value theorems), Remark 3.5 (published forms of Lemma 3.4(b)), Lemma 3.6 (sums over
primes), Proposition 3.7 ((L1)–(L3) at level 1/2), Proposition 3.8 (switching), Proposition 3.9 (switched bound
for a marked sum), Lemma 3.10 (cheaper bound), **Lemma 3.11 (pattern masses and Buchstab's function; new)**;
Proposition 4.1 (enclosure). Equations (3.1)–(3.16) as before, in particular (3.8) exceptional set, (3.11)
conversion to H_N, (3.12) remainder. Table 6 is the weight W\*. Older sections of this file use the numbers that
were current when they were written.

## What is in the paper
- Theorem 1.1 (proved in full at level 1/2 from the linear sieve, Bombieri–Vinogradov, Pan–Ding): for band weights the
  lower bound is a concave piecewise linear functional (a linear programme); switching a marked sum never helps;
  transfer identity C(b) = C(1) − 8 log(1/b) at level 1/2 **when the fixed partition has a band edge t\* with
  1/2 − α0/2 ≤ t\* ≤ τ_b** (for all b ≥ (1−α0)/(1+α0) if 1/2 − α0/2 is itself an edge).
  Parts (iii), (iv) and Proposition 3.9 rest on Lemma 3.11, an identity between the pattern masses and
  Buchstab's function proved from the delay equation (no asymptotic formula for rough numbers is used).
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
   operation-by-operation interval computation. The Pan–Ding mean value theorem is quoted, not reproved: the
   quoted statement is (Q) after Lemma 3.4, taken from R. Li, arXiv:2309.03218v7, Lemma 4.1; neither Pan–Ding
   1979 nor the book of Pan and Pan was available. Since 2026-12-30 the uniformity in the coefficient is no
   longer part of the quoted statement: it is derived from (Q) by the uniform boundedness principle, with a
   constant that is not explicit.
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
(The last clause on the uniform form is superseded by item 3 of the changes of 2026-12-30 below.)

## Changes of 2026-12-30 (after the fourth internal review, of commit 7c7fda6; package `Astra审核意见/十三篇论文复审包(1)`, folder `paper12/round4`; verdict: narrow the range of the formula)

Text, one new lemma and one new check script. No program of the earlier versions and no number is changed.
Reruns on 2026-12-30: `verify_constant_enclosure.py 32` reproduces the archived JSON digit for digit
(0.9358649697 … 0.9398836717, 1455 patterns, 733 positive); the reviewer's `control.py` reproduces its log
(margin 8.96·10⁻⁴ at b = 0.8897 and −2.84·10⁻⁶ at b = 0.8896 with the lower end 0.935864; 16,641 end-point cases).

The review had five items. Items 4 and 5 ask for no change: the empty product intervals of the switching
proposition stay closed (the order "decide which j are kept, then take the difference at the two end points" is
unchanged), and 1.8897 is kept; 1.8896 would need the run with argument 48 together with a new rounding budget, and
is not claimed. Items 1–3 are accepted:

1. **Buchstab's formula (item 1).** The proof of Proposition 3.9 quoted Φ(y,z) = (w(u) + o(1)) y/log z "uniformly
   for z ≤ y ≤ N". That is false at the lower end: for a composite integer z, Φ(z,z) = 1, while
   w(1) z/log z = z/log z. The statement of Proposition 3.9 is unchanged. Its proof no longer uses an asymptotic
   formula for Φ: **new Lemma 3.11** (end of Section 3) states, for any partition, any band J ⊂ [α0, 1/2] and any
   bounded K, Σ_{|P|≥2} n_J(P) π_P^(J) = ∫_J K(t) α0⁻¹ w((1−t)/α0) dt/t, and proves it from the symmetry of the
   measure dt_1…dt_{k−1}/(t_1…t_k) and the delay equation u w(u) = 1 + ∫_1^{u−1} w. The same identity, with variable
   K, is what the proof of Theorem 1.1(iii) uses; that proof now cites the lemma.
   The review proposed to quote the formula on the compact range that is actually met and to add the loss from
   non-squarefree products. The paragraph after Proposition 3.9 records exactly this as the arithmetic meaning of the
   lemma (formula uniform for 2 ≤ z ≤ y^{1/2}; here u = (1−t)/α0 ∈ [1/(2α0), 1/α0] and 1/(2α0) > 2; the pairs with pm not
   squarefree, including p | m, number ≪ N/z; the failure at y = z), and says that it is not used in the proofs.
   Not affected: Corollary 1.3 and Proposition 4.1 (the marks of W\* use the linear-sieve term, Proposition 3.7(b)).
   Source note: Tenenbaum's book was not at hand. The form used is the one quoted by K. Fan, arXiv:2306.03347, (1.3)
   (there: Theorem III.6.4 of the third edition, uniformly for 2 ≤ y ≤ √x); the first edition's Theorem III.6.3, as
   quoted by A. Weingartner, arXiv:1411.6974, Lemma 2, is Φ(x,y) = (xω(u) − y)/log y + O(x/log² y) for x ≥ y ≥ 2.
   The paper cites the chapter only.
2. **Quotation and moduli of the mean value theorem (item 2).** Lemma 3.4(b) is now taken from R. Li,
   arXiv:2309.03218v7, Lemma 4.1 (there: Pan–Pan, Corollary 8.2), written out as statement (Q) after the lemma. The
   three quotations were read again on 2026-12-30 from the arXiv PDFs. Correction: "it is Lemma 3.1 of Li–Liu" was
   imprecise; their Lemma 3.1 says that Conjecture WEH(θ) holds for θ ≤ 1/2, and the inequality is the first display
   of WEH(θ) in their §1.3. Remark 3.5 now states the support in the moduli: R. Li and Li–Liu have all moduli up to
   x^{1/2} log^{−B} x; Wu's Lemma 2.3 has the factor μ(q)² 3^{ν(q)} and gives the squarefree moduli only. This paper
   applies the lemma to squarefree moduli coprime to N only, so each of the three suffices for its results; the
   all-moduli form of Lemma 3.4(b) rests on the first two. Convention added: li y = 0 for y < 2, in Lemma 3.4(a) and
   in the comparison of the π- and li-forms (in the li-forms of Li–Liu and Wu, li = ∫_2, the maximum over y would
   otherwise pass through the singularity at 1). The displays of Lemma 3.4 are unchanged.
3. **Uniformity in the coefficient (item 3).** It is now derived, not assumed: the proof after Lemma 3.4 applies the
   uniform boundedness principle to the functionals g ↦ (log^A N / N) Σ_d ε_d Σ_a g(a)(π(y_d; a, d, l_d) − π(y_d/a)/φ(d))
   on ℓ^∞. It needs (Q) for every bounded real g with one B = B(A) for all g (B = 3A/2 + 17 in R. Li), and gives a
   constant depending on A and α0 only, which is not explicit. Each of R. Li, Li–Liu and Wu applies its lemma to the
   indicator function of a set defined by N. **Still not done:** (Q) is a quotation of a quotation; Pan–Ding 1979 and
   the Pan–Pan book were not available, and the original proof was not checked.
4. **Check script.** `check_pattern_mass_identity.py` (floating point): for the partition of W\* and a second one the two
   sides of Lemma 3.11 agree to 3.6·10⁻⁵ (K = 1) and 1.6·10⁻⁴ (K = 4/(1−t)) in relative terms on cells of width
   1/16000, and to half of that on cells of width 1/32000; Φ(z,z) = 1 for z = 50, 100, 200; at y = 2·10⁶ the ratio
   Φ(y,z) / (w(u) y/log z) is 0.25 at u = 1.02 and 0.76 at u = 1.1.
5. Date line 30 December 2026; reference [16] (Pan–Pan, not seen) added; paper now 23 pp.

**For the papers that cite this one.** All numbers of commit 7c7fda6 are unchanged (theorems, lemmas, propositions,
remarks, equations (3.1)–(3.16), tables, figures, references [1]–[15]). Added: Lemma 3.11, reference [16]. Statements
whose wording changed: Lemma 3.4 ((a): convention for li below 2; (b): "real function", constant depending on A and α0
only; displays unchanged) and Remark 3.5 (rewritten). Proofs changed: Theorem 1.1(iii) (cites Lemma 3.11),
Lemma 3.4(b) (new derivation of the uniformity), Proposition 3.9.

## Change of 2027-01-01 (Zenodo DOI)

The reserved DOI 10.5281/zenodo.25868169 is added to the first-page footnote of the paper, after the address of the
repository. Nothing else is changed: the date line (30 December 2026), every statement, proof and number, the
numbering, the programs and their logs are those of commit c761c72; 23 pp.

## Change of 2027-01-01 (file name; "draft" removed)

The paper is renamed from `paper12_goldbach_1_plus_alpha_draft.tex/.pdf` to `paper12_goldbach_1_plus_alpha.tex/.pdf`.
Two wordings on the first page follow the name: the date line reads "Preprint, 30 December 2026 --- not refereed"
(was "Draft of 30 December 2026 --- not refereed"), and the footnote reads "accompany this paper" (was "this
draft"). The paper is still not refereed, and the section "Open points" stands as written. No statement,
proof, number or program is changed; 23 pp. Sections of this file written before this date say "draft" where the
paper is meant.

## Change of 2027-01-01 (status note moved from the date line to a first-page footnote)

The line under the author now reads "Preprint, 30 December 2026" only. The status note that followed it there
("Theorem 1.1 is proved in full at level 1/2 ... No exponent below the value 1.699998 of [7] is claimed") is a
footnote to that line at the bottom of the first page, below the footnote with the address, the repository and the
DOI; it begins "Not refereed." and its wording is otherwise unchanged. The first page has more room for the text, so
the page breaks have moved up by a few lines (p. 22 now ends with reference [9]; before, with [4]); still 23 pp. No
statement, proof, number, numbering or program is changed. Where earlier sections of this file say "date line", this
footnote is meant. The same change was made in Paper 13.

## Change of 2027-01-01 (date line removed)

The line "Preprint, 30 December 2026" under the author is removed: the record at Zenodo states the type (preprint)
and the date of publication (2027-01-01). The status note ("Not refereed. Theorem 1.1 is proved in full at level
1/2 ...") is now a footnote to the title and is printed first at the bottom of the first page; the footnote with the
address, the repository and the DOI follows it. The wording of both is unchanged. The paper itself now carries no
date; its text is that of 2026-12-30 (commit c761c72) with the first-page changes described above. Pages 1–3 break
a line or two earlier, from p. 4 on the pages are as in commit 8ff5685; 23 pp. No statement, proof, number,
numbering or program is changed. The same change was made in Paper 13.
