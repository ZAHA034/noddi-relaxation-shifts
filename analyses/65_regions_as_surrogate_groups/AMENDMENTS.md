# AMENDMENTS (time, reason). None before computation.

## A1 — 2026-11-28 (before any ON-H or Tong outcome was computed; PLAN.sha256 is of the text before this amendment)
Clarification of PLAN section 6 (ii), shuffle control: the clause "≤ 10 % of the 200 shuffles reach p < 0.05 ..." is implemented as: for each shuffle, the statistic b_plant_only = slope of the planted-only data (TE_c·β_π(r), no Tong noise) on the true β is compared with 1,000 permutations of the β labels; the fraction of shuffles with one-sided p < 0.05 must be ≤ 0.10. The criteria on mean and SD of (b − b_noise) are unchanged.
Also: the count "108 sessions" in section 2 was an unchecked estimate; the real count of sessions used is reported in RESULTS.md from the code (no effect on any rule).
2026-11-28T09:18:41Z

## A2 — 2026-11-28T09:31:06Z (after the primary results were seen; exploratory, cannot change the reading)
Added after seeing primary b: per-pair slopes and leave-one-pair-out for subset (b) and per-pair slopes for (a) (`code/extra.py`, `out/extra_results.json`), to show which pairs carry the primary slope. Reason: (b) has only four pairs sharing acquisitions.
## A3 — same time (note, no rule changed)
In the Tong planted-control run the participant-bootstrap interval of the pipeline degenerates (3 participants: a replicate keeps a pair only if 3 distinct common participants were drawn, i.e. only 6 of 27 resamples keep any pair; the interval is the identity resample). The pass criteria of PLAN §6 (ii) use b_planted − b_noise and the permutation p, not the Tong bootstrap interval, so the control stands; the Tong bootstrap interval is not used or reported elsewhere.

## A4 — 2026-11-28T09:32:35Z
Session interrupted around 18:31 KST (after RESULTS.md was written). On resume: no process of mine was running; RESULTS.md numbers re-checked against out/*.json (primary b, intervals, p, Spearman/Kendall, level-controlled, TE-label p, planted/shuffle, placebo SD, leave-one-pair-out) and all matched. Nothing recomputed; no rule changed.

## A5 — exploratory sensitivity: noise-floor-corrected slope vectors (fixed before any computation with them)
Grade: **exploratory** (defined after the primary result was seen; cannot change the reading of PLAN §7).
Question (the only one): "Does the prediction of ON-Harmony difference-in-differences survive when the slope vector is corrected for the noise floor?"
Slope vectors (per-unit OLS slope of x on the 8 TEs, per participant, averaged over the 3 participants; from the stored corrected ROI tables of `../nf/out/roi_<variant>/<sub>/roi_TE*.json`, read as derived ROI values only): primary corrected `kb_L1` (L = 1, sigma_E2); `kb_L1_s125` (sigma x 1.25); `kb_L1_s08` (sigma x 0.8); `kb_L4` (L = 4; per-unit slopes exist; reported as is, it has a negative mean slope). Reference: `raw` (uncorrected COMMON; expected to reproduce the primary result).
Statistics, subsets, bootstrap (4,000 participant resamples), permutation (20,000 unit-label permutations, one-sided and two-sided p), Spearman, Kendall, level-controlled regression (level = uncorrected unit mean x as before), Tong placebo (same 2,000 fictitious-TE draws; placebo slope SD with each slope vector): exactly as PLAN.md for subsets (b) primary and (a). No new thresholds.
Wording per outcome, per slope vector and subset: bootstrap 95 % interval of b excludes 0 on the positive side and permutation p < 0.05 -> "the ON-H difference-in-differences are associated with the noise-floor-corrected slope vector (the prediction survives the correction in this pattern sense)"; interval includes 0 (or p >= 0.05) -> "not detected with the corrected slope vector"; interval entirely below 0 -> "opposite sign". The magnitude of b is not read against 1 (a correction that shrinks the slopes rescales b, expected about 1/retention if only relaxation is left); b is compared only with its placebo range.
Also reported: Pearson and Spearman correlation across the 27 units of the corrected with the uncorrected slope vector; correlation of each vector with unit NDI level (mean raw NDI) and with unit SNR (nf definition: ROI-mean uncorrected b = 2000 signal of TE132 and TE132R2 over sigma_E1 of those series, mean over participants).
Outputs: `out/nfcorr_results.json`; RESULTS.md section "민감도: 잡음 바닥 보정 기울기 (탐색)". Limits: <= 2 threads, small memory, no background jobs.
**A5 time (UTC): 2026-11-28T12:19:38Z ; sha256 of the entry text above (heading to last line, file as written): e880b38a82352a7d62925fdba2084b3ebbe6ee1e401166ceee90459bfbede0d5**
