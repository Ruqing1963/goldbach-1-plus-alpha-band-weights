# Paper 12 — band weights for Proposition (1+α)

Status 2026-12-24: draft, 16 pages. **No exponent below 1.699998 is obtained or claimed.**

## Files
- `paper12_goldbach_1_plus_alpha_draft.tex/.pdf` — draft.
- `goldbach_1_plus_alpha_opt.py` — single thread, about 95 s. Writes `.json` and `.log`.
- `verify_constant_enclosure.py` — independent check of the level-1/2 constant, single thread, 7 s (argument = mesh multiplier, default 32); writes `verify_constant_enclosure_32.json/.log`.
- `make_paper12_figures.py` — `fig1_alpha_history.pdf`, `fig2_oblique_domain.pdf`, `fig3_variational_gain.pdf`.

## What is in the draft
- Theorem 1.1 (proved in full at level 1/2 from the linear sieve, Bombieri–Vinogradov, Pan–Ding): for band weights the
  lower bound is a concave piecewise linear functional (a linear programme); switching a marked sum never helps;
  for α−1 ≥ (1−α0)/(1+α0) the optimal constant is C(1) − 8 log(1/(α−1)) at level 1/2 (transfer identity).
- Calibration: 11 printed constants of Li–Liu (arXiv:2606.05224) reproduced; the thresholds 1.9, 1.894,
  1.737365562, 1.7077 reproduced from printed constants. Li–Liu (6.24) integrates f_1 where s<2 (harmless).
- Numerical statement 1.2 (floating point, NOT certified):
  - level 1/2 only, α0 = 1/13.27: constant 0.9385, exponent 1.8893;
  - twin primes, Li–Liu levels, α0 = 1/12: constant 1.1355, exponent 1.7372 (Li–Liu: 1.75).

## Open points
1. Corollary 1.3 (D_{1,2}(N) >= 0.9358 H_N, Proposition (1+1.8897), level 1/2 only) now has a written proof:
   Section 3.4 (Lemmas 3.3-3.5, Propositions 3.6-3.8) proves the level data at level 1/2 from the linear sieve,
   Bombieri-Vinogradov and Pan-Ding, and `verify_constant_enclosure.py` gives Lambda_1 in [0.935865, 0.939884]
   for the 7-band weight of Table 5 (monotone enclosures + a-priori rounding bounds; not an
   operation-by-operation interval library). No `[verify]` mark is left. NOT refereed and not checked by a
   second person: a constant above Wu's published 0.899 from the same level should be read with that in mind.
   Not a record claim: preprints with stronger input announce larger constants (e.g. 2.05987).
   Changes made while writing the proof: the support condition on pair marks is now e_{i+1}+e_{j+1} <= 1/2
   (Table 5 did not satisfy the old condition with +2 alpha0 for (1,4) and (2,3); the bound is 0 there, as in
   the program); the sieve error term is (log N)^{-1/3}, so the total error is o(H_N), not O(H_N / log N).
   The proof covers level 1/2 only; the twin-prime and GB-PROJ lines remain numerical.
2. Chan (aiXiv:2611.00586), Zhu and Wei (Zenodo), Su–ChatGPT note, and the certificates of arXiv:2612.04463
   (github.com/Nero-17/goldbach-below-two) were not examined.
3. The explicit threshold of arXiv:2612.04463 (Theorem 3.12) uses L(s,χ) ≠ 0 for Re s > 1/2 from the
   verification files of a formal proof.
4. The line "GB-PROJ" (levels displayed in arXiv:2612.04463 §2.1, exponent 1.7875) is a projection only.
