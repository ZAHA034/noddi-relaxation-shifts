# RESULTS_B — second-TE design: extrapolation bias at fitter output (B1) and sample size (B2) (exploratory)

Sources: out/B1_results.json (sha256 ded08d7dea9ab911…), out/B2_results.json (0bad5818eea550c2…), produced by code/B under PLAN_B (sha256 3dfa0eee…, fixed 2026-12-15 17:39:01 KST, before any outcome). Amendments B-1 to B-4 (before the full run) and B-5 to B-7 (after the outcomes; code error in a B2 planned output corrected, outputs brought in line with the plan, records; no fitted number changed — compared field by field with work/B/*_before_fix.json). Results review: REVIEW_results_B.md (not an outside review): 1 must-fix (B-5), 4 should-fix (B-6), notes (B-7). Fix report IMPL_B_fix.md; the controller re-diffed the outputs independently.

Every number below is copied by a script (work/B/make_results_B.py) from the field named beside it, rounded to the digits shown.

## 1. B1 readings (PLAN_B 2.4, stored text, `readings`)

- **H0**: Fitted at each TE, a relaxation-only difference of deficit size extrapolated to −0.250 at zero TE (−0.232 without the residual, −0.115 with a noise floor that followed the change), against 0 in the signal model; with the extra-neurite diffusivity following the apparent fraction it extrapolated to −0.129.
- **decomposition**: Of this, −0.116 came from averaging NDI over the region before the logit; averaging logit NDI instead gave −0.226.
- **attribution**: and the fitter's part comes mainly from the tie of that diffusivity to the fitted fraction (Proposition 2) (F also differs from R in apparent FISO.)
- **attribution_fitter_part_logit_first**: and the tie accounts for 0.715 of the fitter's part (F also differs from R in apparent FISO.)
- **H1**: A fraction-only difference of the same size extrapolated to −1.107 (ratio 0.985), and half of each to −0.662 (ratio 1.178).
- **separation**: the fitted extrapolations under relaxation alone and under fraction alone differed by +0.857

Controls (`controls[*].pass`): K True, B0 True, S True, Sm True, Z True, XB True, XBm True, XBalpha True, C0_before_result True, C0_after_result True.

## 2. Relaxation-only bias of the zero-TE extrapolation, H0-P7 (deficit size, δ0 = 0 in the signal model) (`h0_bias_by_pair`)

| Arm | 72/102 | 72/132 | 102/132 | 3-TE OLS |
|---|---|---|---|---|
| R (fitted, residual kept) | −0.250 | −0.332 | −0.481 | −0.343 |
| N (no residual) | −0.232 | −0.296 | −0.412 | −0.305 |
| Q-d (noise floor follows change) | −0.115 | −0.093 | −0.051 | −0.089 |
| F (diffusivity follows apparent fraction) | −0.129 | −0.276 | −0.544 | −0.296 |
| Q-d Monte Carlo half-difference of two draws | 0.0026 | 0.0021 | 0.0010 | 0.0020 |

H0-P5 arm R (`h0_bias_by_pair["H0-P5"].R`): 72_102 −0.117, 72_132 −0.167, 102_132 −0.259, OLS −0.174.

H0-P6 arm R (`h0_bias_by_pair["H0-P6"].R`): 72_102 −0.245, 72_132 −0.362, 102_132 −0.577, OLS −0.378.

Spread, H0-P7 arm R 72/102 (`extrap["H0-P7|R|72_102"].d0hat`): participant means −0.245, −0.253, −0.252; 5th–95th percentile over 81 units −0.340 to −0.154.

## 3. Decomposition and attribution, H0-P7, 72/102 (`decomposition["H0-P7"]`, `attribution`)

- NDI-first: b_R −0.250 = averaging part b_pipe −0.116 + fitter part −0.135; with F, fitter part −0.014; tie share of the fitter part 0.898 ("mainly" rule: |b_F − b_pipe| ≤ 0.25·|b_R − b_pipe|: True).
- Logit-first: b_R^L −0.226 = averaging part 0.006 + fitter part −0.232; tie share 0.715 (mainly: False). Averaging logit NDI removes the averaging part but not the bias.
- Raw share 1 − b_F/b_R, H0-P5 (`attribution["H0-P5"]["72_102"]`): b_R −0.117, b_F −0.068, share 0.418.
- Raw share 1 − b_F/b_R, H0-P6 (`attribution["H0-P6"]["72_102"]`): b_R −0.245, b_F −0.151, share 0.381.
- Raw share 1 − b_F/b_R, H0-P7 (`attribution["H0-P7"]["72_102"]`): b_R −0.250, b_F −0.129, share 0.483.
- Raw share 1 − b_F/b_R, HH (`attribution["HH"]["72_102"]`): b_R −0.100, b_F −0.053, share 0.469.
- The fixed reading applies the plan's rule to the fitter parts (after removing b_pipe), where the tie dominates; the raw share 1 − b_F/b_R includes the averaging part, which F does not remove.

## 4. Fraction-only and mixed differences (`readings.H1`, `predictions`, `ratios_descriptive`)

- Prediction H1 ratio within 0.90–1.10 (arms R, N; PLAN_B 2.5): R 0.985 (True), N 0.989 (True).
- Prediction Q-d: d̂0 further from zero than δ0 (−1.124): 72_102 −1.102 (False); 72_132 −1.150 (True); 102_132 −1.238 (True); OLS −1.157 (True); fitted response by TE 72/102/132: −1.0331, −1.0042, −0.9356 (falls with TE: True). Not borne out at 72/102; borne out at the other pairs and OLS.
- H½ linearity (descriptive): d̂0(H½) −0.662 against half-sum −0.679; |difference| 0.0169 (< 0.05).

## 5. B2 — sample size for a within-person lesion study (`B2_results.json`)

- **Main reading** (`readings.main`): With assumed between-person SD 0.25 at the first TE, half of it measurement noise, and fitted means from healthy voxel states (AMICO, the participants' scheme, NDI-first ROI summary), a within-person lesion study at 72 and 102 ms needed 8 participants to detect a fraction-only deficit at 80 % power and 20 to detect the TE slope of a relaxation-only one; under these conditions the intercept test rejected zero under relaxation alone in 0.108 of studies of that size; reading the interval against zero assumes no fitter or averaging bias.
- Qualifier (`readings.qualifier`): Lesion NDI (0.30 in Table 1) is lower than the healthy states (about 0.6) from which the fitted means come.
- Ranges over the 12 σ_tot × q combinations, τ_g = 0.0, r_e = 0.0 (`readings.ranges`): n80 for the fraction-only intercept 3–21; n80 for the relaxation-only slope 3–68; intercept rejection rate under relaxation alone at n80(H1) 0.098–0.299.
- Rate at which the zero-TE intercept test rejects zero under relaxation alone (H0-P7, fitted means, 72/102, primary combination; `analytic.fitted_R["H0-P7"]["72_102"].combos[...].power_intercept`) by n = [10, 20, 30, 50, 100, 200, 400]: 0.127, 0.227, 0.326, 0.505, 0.805, 0.980, 1.000. First n above 0.10: 8; above 0.50: 50; 0.80 at n = 99. In the signal model the rate is 0.05 at every n (`analytic.signal_model`).
- Design 72_102 (primary combination): n80 fraction-only intercept 8; n80 relaxation-only slope 20; relaxation-only intercept "detected" at 80 % from n = 99; mean fitted intercept under relaxation alone −0.250.
- Design 72_132 (primary combination): n80 fraction-only intercept 5; n80 relaxation-only slope 13; relaxation-only intercept "detected" at 80 % from n = 30; mean fitted intercept under relaxation alone −0.332.
- Design 72_102_132 (primary combination): n80 fraction-only intercept 5; n80 relaxation-only slope 13; relaxation-only intercept "detected" at 80 % from n = 31; mean fitted intercept under relaxation alone −0.343.
- Separation (`separation.fitted_R["72_102|…"]`): fitted intercepts under relaxation alone and fraction alone differ by −0.857; n 7 for separation (half-width 0.813).
- B2 controls: MC True, MC-m True, SM True, H0-size True.

## 6. Notes

- Fitted means come from healthy voxel states (NDI about 0.6) with lesion-sized relaxation imposed; lesion NDI is about 0.30 (B2 qualifier).
- The fixed readings use pair 72/102, which has the smallest bias of the three pairs in arms R, N and F (in Q-d the largest); the other pairs are larger in those arms (Section 2).
- Logit-first is not a remedy (Section 3); its rule sits near the 0.25 threshold and depends on the clip constants (clip counts in `set_clip_counts_n_clip_low_n_clip_high_n_D`).
