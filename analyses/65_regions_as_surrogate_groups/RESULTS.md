# RESULTS — region-as-group test of Proposition 4 (post hoc; plan fixed in PLAN.md, sha256 in PLAN.sha256)

Every number below is from `out/<file>.json`, field path in brackets. Seed 20261128, 108 ON-H sessions, 20 participants. Code: `code/`.

## Controls (PLAN §6) — all passed
- Loaders reproduce stored numbers [`controls_i.json`]: Tong x size-test share 0.931139 vs stored 0.93114 (`tong_x_ratio`); multi-TE x linear share ORIGINAL 0.8148 = 66/81 and COMMON 0.9259 = 75/81, equal to `mte/out/summary.json` (`wong_x_linear_share_*`); all 19 ON-H FISO pair values equal `onh_pairs.json`, max difference 0.0 (`onh_fiso_pairs`); x and raw NDI of all 2,916 session-unit values equal an independent recomputation (`onh_x_recompute`); unit-centred slope equals explicit ROI-pair slope (`slope_equivalence`); vectorised permutations equal loop.
- Planted effect in Tong data [`tong_results.json: planted_control`]: b_planted − b_noise = 1.0000 (needs 0.95–1.05), permutation p = 0.0002; shuffled plants (200): mean (b − b_noise) = −0.007, SD 0.193 (expected ≈ 0.20), 3.5 % with p < 0.05. `all_pass = true`. The unplanted Tong data give b_noise = −0.036 (p = 0.58). (The control is largely a plumbing check: the regression is linear, so recovery of 1.000 shows signs, orientation and indexing are right; the shuffles show the permutation test has its nominal size.)

## Design [`onh_results.json: design`]
Eight acquisitions (TE: NOT4GEP 68, OXF4GEP 69.65, NOT1ACH 70.6, NOT2ING-89 89, OXF1PRI 92, OXF2PRI 92, OXF3TRI 96.4, NOT2ING-98 98). 23 pairs with ≥ 3 common participants, 22 with ΔTE > 0 (a). Subset (b) within vendor, ΔTE ≥ 4: OXF3TRI−OXF1PRI, OXF3TRI−OXF2PRI (4.4 ms, n 10 each), NOT2ING-89−NOT1ACH (18.4 ms, n 4), NOT2ING-98−NOT1ACH (27.4 ms, n 16). (c) ΔTE < 4: 7 pairs. Cross-vendor ΔTE ≥ 4 complement: 12 pairs.
Slope vector: between-unit SD 0.0029 per ms (COMMON; `beta_summary.x_COMMON.sd`); COMMON–ORIGINAL correlation 0.93 (`beta_corr_COMMON_vs_ORIGINAL`); mean pairwise correlation of the three participants' slope vectors 0.78, reliability of their mean 0.90 (`reliability.spearman_brown_3_mean_COMMON`); correlation of slope with unit level of x 0.71 (`beta_corr_x_vs_level`).

## Primary result: logit NDI x, subset (b), COMMON slopes [`onh_results.json: results.x_b_COMMON_primary`]
| quantity | value | field |
|---|---|---|
| slope b (expected 1 / 0) | **1.169** | `b` |
| participant-bootstrap 95 % interval | **0.590 – 1.399** (SD 0.224; 3.5 of 4 pairs kept per replicate on average) | `boot_b_ci95`, `boot_b_sd`, `boot_mean_pairs_kept` |
| permutation p (20,000 unit-label permutations, one-sided) | **0.0001** (smallest possible 0.00005); null SD 0.32, 95 % range −0.61 to 0.64 | `perm_p_b_onesided`, `perm_null_b_sd`, `perm_null_b_q` |
| joint bootstrap (also resampling the 3 multi-TE participants) | 0.502 – 1.356 | `joint_boot_b_ci95` |
| mean Spearman(Δ_r, β_r) over pairs | 0.494 [0.303, 0.533], p = 0.0003 | `rho_spearman_mean`, `boot_spearman_ci95`, `perm_p_spearman_onesided` |
| pooled Kendall τ of D vs P | 0.369 [0.245, 0.389], p = 0.0005 (2,000 perms) | `kendall_pooled`, `boot_kendall_ci95`, `perm_p_kendall_onesided` |

**Reading by the fixed rule (PLAN §7): "consistent with Proposition 4's structure"** — interval excludes 0 and includes 1, p < 0.05, controls passed. Qualifier (2) not triggered: b lies outside the Tong equal-TE placebo 95 % range (−0.47 to 0.51). Qualifier (3) applies: subset (a) reads differently (below).

## Other subsets [`onh_results.json: results`]
| subset | b | bootstrap 95 % | perm p | Spearman mean | Kendall | reading by the same rule |
|---|---|---|---|---|---|---|
| (a) all ΔTE > 0, 22 pairs (`x_a_COMMON`) | 0.475 | 0.335 – 0.591 | 0.0003 | 0.153 (p 0.009) | 0.117 (p 0.0015) | structure present, smaller than predicted (excludes 0 and 1); vendor-confounded |
| cross-vendor ΔTE ≥ 4, 12 pairs (`x_complement_COMMON`) | 0.372 | 0.245 – 0.500 | 0.0011 | 0.149 | 0.108 | descriptive; smaller than 1 |
| (c) ΔTE < 4, 7 pairs (`x_c_COMMON_descriptive`) | −6.18 (P tiny, ΣP² small; not interpretable) | — | — | −0.044 | −0.101 | no association, as expected |
Exploratory sensitivities (cannot change the reading): ORIGINAL slopes, (b): b = 1.301 [0.711, 1.506], p < 0.0001 (`x_b_ORIGINAL_E1`); (a): 0.512 [0.351, 0.642] (`x_a_ORIGINAL_E1`). Raw NDI outcome with raw-NDI slopes, (b): b = 1.179 [0.485, 1.499], p = 0.0003 (`ndi_b_COMMON_secondary`); (a): 0.439 [0.280, 0.570], p = 0.005. Level-controlled regression (E3, adds ΔTE × unit level): (b) b_β = 0.894 (p = 0.001); (a) 0.202 (p = 0.042); complement 0.108 (p = 0.145) (`level_controlled`). TE-label permutation over the eight acquisitions, (a) (E4): p = 0.143, null 95 % range −0.70 to 0.67 (`E4_te_label_perm_a`), i.e. relative to reassigning TEs among scanners the (a) slope is not unusual.

## Which pairs carry the primary slope [`extra_results.json`, exploratory A2]
Weight shares in (b): NOT2ING-98−NOT1ACH 0.67 (b = 0.67, Spearman 0.53), NOT2ING-89−NOT1ACH 0.30 (b = 1.99, n = 4), the two Siemens pairs 0.02 each (b ≈ 3.5–3.7, ΔTE 4.4). Leave-one-pair-out b: 1.13, 1.12, 0.82, **2.16** (without NOT2ING-98−NOT1ACH). So the primary b of 1.17 is an average of one pair with b = 0.67 and a four-participant pair with b = 2.0; the single best-powered pair alone is below 1. Across (a) the pair slopes are heterogeneous (e.g. OXF1PRI−NOT1ACH, 21 ms, n = 20: b = −0.17, Spearman −0.30; NOT2ING-98−NOT4GEP 0.87, NOT2ING-98−OXF4GEP 1.02; the 3 ms NOT2ING-89 pairs are −12 with tiny P).

## Tong negative control [`tong_results.json: x_negative_control`]
Participant-averaged D over 45 centre pairs × 351 ROI pairs: mean −0.0046, SD 0.185 (single-participant D: mean −0.0046, SD 0.249). Placebo slope with fictitious TEs drawn from the ON-H TEs (2,000 draws): mean −0.004, SD 0.267, 95 % range −0.47 to 0.51; per single participant SD 0.27–0.42. So region-specific centre effects at equal TE give slope noise of about ±0.5 with this slope vector; the primary b (1.17) and the (a) slope (0.48; just inside the placebo range, which concerns a different pair design) should be read against it. Raw NDI: D SD 0.027 (participant mean), placebo slope SD 0.128.
SD of D, ON-H over Tong [`sd_ratio_onh_over_tong`, x]: single-participant D 0.83 (b), 0.84 (a), 0.76 (c), 0.83 (complement); participant-mean D 0.82, 0.87, 0.90, 0.84. ON-H region-contrasts between scanners are therefore not larger than Tong's equal-TE centre differences, even where TE differs by 20–30 ms (raw NDI ratios 1.1–1.2). The SD of D is the same in (c) (ΔTE < 4) as in (b) and (a): the predicted TE effect (SD of P ≈ 0.08 for the largest pair) is small relative to the scanner-specific scatter (SD of D ≈ 0.15–0.17 participant-averaged).

## Power statement as fixed [`power.json`] versus outcome
Fixed: subset (b) SD of b 0.26–0.30 (Tong-sized scanner effects), 0.47–0.53 (doubled). Observed bootstrap SD of b in (b) was 0.224, and ON-H D scatter is 0.83 of Tong's, so the Tong-sized scenario is the relevant one: the test could detect a slope of 1 (simulated power 0.96) but its interval half-width is about 0.4–0.5, so it separates 1 from 0 only marginally; the interval 0.59–1.40 does exclude 0 and cannot exclude 1, and cannot distinguish 1 from ≈ 0.6 or ≈ 1.4.

## Deviations
None of PLAN's rules changed. A1 (clarification of the shuffle-control wording, before computation), A2 (exploratory per-pair/leave-one-out, after the primary result was seen), A3 (note on the Tong bootstrap interval) are in `AMENDMENTS.md`. The Tong bootstrap interval in the planted control is degenerate (3 participants) and is not used.

## Limitations (plain)
1. The slope vector may reflect noise floor, registration or NDI-level dependence instead of (or together with) relaxation; β correlates 0.71 with unit level of x. Adding level to the regression leaves (b) at 0.89 but reduces (a) to 0.20 and the complement to 0.11. A parallel analysis (`../nf`) was not read.
2. Regions are not patient groups; they differ in more than ΔR2 (fibre density, orientation, partial volume).
3. In ON-H TE is largely tied to vendor and diffusion timing (δ/Δ, TR) is unrecorded; the within-vendor set (b) is only four pairs, two acquisitions repeated in them (NOT1ACH twice, OXF3TRI twice), 97 % of the weight on two Philips pairs (NOT2ING-98−NOT1ACH, and NOT2ING-89−NOT1ACH with four participants), whose scanner model, TR (≈ 4 vs ≈ 10 s) and coil also differ. Pairs not within a vendor give a smaller slope (0.37–0.48) with positive but weak association, and the TE-label permutation does not single out the TE assignment in (a).
4. The slope vector comes from three participants (reliability 0.90); a slope of exactly 1 is not expected even if Proposition 4 held without other effects.
5. The permutation p tests association with this slope vector, not relaxation specifically. The bootstrap with 20 participants and pairs requiring ≥ 3 common draws is coarse for the 4-participant pair.
6. The "consistent with" reading is a statement about the pattern in a post hoc analysis with a result that is sensitive to which pair is included (leave-one-pair-out 0.82–2.16).

## Files
`PLAN.md`, `PLAN.sha256`, `AMENDMENTS.md`, `read_log.jsonl`, `code/{common,pipeline,power,controls_i,main_onh,tong,extra}.py`, `out/{power,controls_i,onh_results,tong_results,extra_results}.json`, `out/tong_stdout.txt`.

## 민감도: 잡음 바닥 보정 기울기 (탐색)
Defined in `AMENDMENTS.md` A5 (exploratory; defined after the primary result; fixed before computing; entry sha256 recorded there). Slope vectors = per-unit OLS TE slope of x, mean over 3 participants, from the stored nf corrected ROI tables (`../nf/out/roi_*`); code `code/nfcorr.py`; all numbers from `out/nfcorr_results.json` (field paths in brackets; variants: raw, kb_L1_primary, kb_L1_s125, kb_L1_s08, kb_L4). The "raw" run reproduces the stored COMMON slope vector exactly (max |diff| 0.0, `raw_vs_stored_COMMON_beta_max_abs_diff`); its b differs slightly from the primary run only through the bootstrap random stream (1.169, interval 0.604–1.389 vs 0.590–1.399). Question: does the ON-H difference-in-differences prediction survive when the slope vector is corrected for the noise floor? Statistics as PLAN (4,000 bootstraps, 20,000 permutations); no new thresholds.

| slope vector (mean slope /ms) | subset | b | bootstrap 95 % | perm p (one-sided) | Spearman | Kendall | level-controlled b (p) | wording (A5) |
|---|---|---|---|---|---|---|---|---|
| raw (0.00784) | (b) | 1.169 | 0.604–1.389 | 0.0001 | 0.494 | 0.368 | 0.894 (0.001) | associated |
| raw | (a) | 0.475 | 0.335–0.587 | 0.0005 | 0.153 | 0.117 | 0.202 (0.042) | associated |
| **kb L1 sigma_E2 (primary; 0.00492)** | (b) | **1.236** | **0.681–1.464** | < 0.0001 (min. 0.00005) | 0.580 | 0.430 | 1.166 (0.001) | **associated** |
| kb L1 primary | (a) | 0.551 | 0.397–0.684 | < 0.0001 | 0.223 | 0.157 | 0.387 (0.001) | associated |
| sigma x1.25 (0.00311) | (b) | 1.173 | 0.657–1.398 | < 0.0001 | 0.574 | 0.432 | 1.132 (0.001) | associated |
| sigma x1.25 | (a) | 0.546 | 0.403–0.673 | < 0.0001 | 0.240 | 0.167 | 0.434 (0.001) | associated |
| sigma x0.8 (0.00600) | (b) | 1.170 | 0.622–1.406 | < 0.0001 | 0.565 | 0.411 | 1.002 (0.001) | associated |
| sigma x0.8 | (a) | 0.511 | 0.370–0.634 | < 0.0001 | 0.201 | 0.143 | 0.300 (0.001) | associated |
| L = 4 (−0.00422; reported as is) | (b) | 0.544 | 0.351–0.646 | 0.0052 | 0.445 | 0.273 | 0.157 (0.210) | associated; level-controlled not detected |
| L = 4 | (a) | 0.340 | 0.286–0.401 | 0.0001 | 0.246 | 0.156 | 0.185 (0.008) | associated |
[`onh["<variant>|b"|"<variant>|a"].{b, boot_b_ci95, perm_p_b_onesided, rho_spearman_mean, kendall_pooled, level_controlled.{b_beta, perm_p_onesided}}`; joint bootstrap (also resampling the multi-TE participants) in `joint_boot_b_ci95`: primary (b) 0.538–1.583, (a) 0.328–0.707.]

Correlations across the 27 units [`correlations.<variant>`]: corrected primary vs uncorrected slope vector Pearson 0.939 / Spearman 0.904 (sigma x1.25 0.874 / 0.827; sigma x0.8 0.969 / 0.963; L = 4 0.566 / 0.557) [`with_uncorrected_raw`]. Correlation with unit NDI level (Pearson / Spearman): uncorrected 0.696 / 0.661; primary 0.757 / 0.778; x1.25 0.761 / 0.755; x0.8 0.741 / 0.761; L = 4 0.651 / 0.661 [`with_level_ndi`] (with level of x: 0.707, 0.766, 0.770, 0.749, 0.663 [`with_level_x`]). Correlation with unit SNR (nf definition): uncorrected 0.247 / 0.194; primary 0.515 / 0.554; x1.25 0.633 / 0.648; x0.8 0.413 / 0.424; L = 4 0.604 / 0.608 [`with_snr`]. Slope summary: pooled mean slope and between-unit SD [`slope_summary`] (primary 0.00492, SD 0.00301; raw 0.00784, SD 0.00291).
Tong placebo with each slope vector (SD; 95 % range of the placebo slope) [`tong_placebo`]: raw 0.265 (−0.44, 0.50); primary 0.357 (−0.53, 0.64); x1.25 0.320 (−0.55, 0.60); x0.8 0.294 (−0.49, 0.58); L = 4 0.179 (−0.33, 0.33). The (b) slopes under raw, primary, x1.25 and x0.8 (1.17–1.24) lie outside the placebo range; the (a) slopes (0.51–0.55) lie inside the primary placebo range (as for the uncorrected vector); L = 4 (b) 0.544 and (a) 0.340 lie outside the L = 4 range.

**Reading (A5 wording).** The ON-H difference-in-differences remain associated with the noise-floor-corrected slope vector: the (b) interval excludes 0 for the primary and both sigma variants and for L = 4, with p < 0.0001 (L = 4: 0.005). The corrected slope vector is nearly the same unit pattern as the uncorrected one (r 0.94), so this is expected; b does not fall (1.24 vs 1.17) although the mean slope fell by 0.63, i.e. the association is carried by the between-unit pattern, not by the common floor-sensitive mean. Under L = 4, which reverses the mean slope sign, the pattern is still positively associated (r 0.57 with the uncorrected vector) and b 0.54 is smaller than the other variants. b is not read against 1 here (A5). Uncertain: the correction does not remove the strong dependence of the slope pattern on unit NDI level (r 0.70 → 0.76) or SNR (0.25 → 0.52), so the association may still reflect level/noise-related unit differences; the level-controlled b stays near 1 for the L = 1 variants but disappears for L = 4 (b); (a) is still confounded with vendor; three participants supply the slopes; the ordering of units in the corrected tables comes from the same registration as the uncorrected ones.
