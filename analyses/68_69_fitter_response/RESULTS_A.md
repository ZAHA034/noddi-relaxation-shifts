# RESULTS_A — fitter response of reference B (exploratory)

Source: out/A_results.json (sha256 95c2972f50538103…), produced by code/A under PLAN_A (sha256 dcb55e7f…, fixed 2026-12-15 17:39:01 KST, before any outcome). Amendments: AMENDMENTS.md A-1 to A-7 (A-4 to A-7 written after the outcomes; none changes a number, category or stored reading). Results review: REVIEW_results_A.md (not an outside review): no must-fix finding; independent re-derivation of all 24 entries, 0 discrepancies.

Every number below is copied by a script (make_results_A.py) from the field named beside it, rounded to the digits shown. Section 4 lists values computed after the readings were fixed, with the plan's own formula; they are labelled as such.

## 1. Readings (PLAN_A 3.11, stored text)

- **T72** (`reading_final.T72`): Under AMICO fits of healthy young-adult voxel states with the extra-neurite diffusivity set from the fitted fraction, Gong et al.'s estimation at their scheme, TEs and SNR returned 82.5 and 52 ms for planted intra- and extra-neurite T2 of 82.6 and 53.6 ms (participants 82.2-83.0 and 53.5-53.8 ms); reference B would then span −0.665 to −1.182, and the hyperintensity deficits (−1.124, −1.135) would lie within it.
- **T0** (`reading_final.T0`): Under AMICO fits of healthy young-adult voxel states with the extra-neurite diffusivity set from the relaxation-free fraction, Gong et al.'s estimation at their scheme, TEs and SNR returned 82.5 and 52 ms for planted intra- and extra-neurite T2 of 81.3 and 54.4 ms (participants 80.9-81.7 and 54.3-54.5 ms); reference B would then span −0.633 to −1.150, and the hyperintensity deficits (−1.124, −1.135) would lie within it.
- **Joint clause** (`joint_clause_parts`): stored "and on the noise level and scheme (W-Q|T72)"; reader wording (A-5): "The category depends on the noise level and scheme (the participants' scheme at their own noise level)."
- **Anchor** (`reading_final.anchor`): On Gong et al.'s own simulated voxel, AMICO with their estimation returned T0: 90.0 ± 2.6 and 57.3 ± 5.6 ms; Tapp: 91.1 ± 2.4 and 58.0 ± 3.7 ms against their 91.0 ± 1.7 and 57.6 ± 3.7 ms.
- Controls failed (`controls_failed`): [].

## 2. Inversions and reference B by arm (primary summary = mean; pooled = mean of three participants)

Fields: `inversions[<arm>|<conv>|mean].pooled.solutions["82.5,52.0"].x`, `.consequences_pooled.b.B_near/B_far`, `.consequences_per_participant[sub].b.B_far`, `categories[...]`.

| Arm | Conv. | Status | x_in, x_en (ms) | B_near | B_far | B_far by participant | Category mean / median / window |
|---|---|---|---|---|---|---|---|
| G-50 | T72 | primary | 82.61, 53.60 | −0.665 | −1.182 | −1.174, −1.184, −1.188 | reaches / reaches / reaches |
| G-50 | T0 | primary | 81.33, 54.35 | −0.633 | −1.150 | −1.142, −1.152, −1.155 | reaches / reaches / reaches |
| G-N | T72 | secondary (no noise) | 84.16, 51.43 | −0.737 | −1.253 | −1.252, −1.254, −1.254 | reaches / reaches / reaches |
| G-N | T0 | secondary (no noise) | 82.91, 53.07 | −0.681 | −1.198 | −1.196, −1.198, −1.199 | reaches / reaches / reaches |
| G-N | Tapp | secondary (no noise) (descriptive conv.) | 82.32, 52.12 | −0.700 | −1.216 | −1.217, −1.216, −1.216 | reaches / reaches / reaches |
| G-100 | T72 | secondary (SNR 100) | 84.05, 52.56 | −0.706 | −1.223 | −1.218, −1.224, −1.226 | reaches / reaches / reaches |
| W-N | T72 | secondary (participants' scheme, no noise) | 85.01, 51.01 | −0.757 | −1.273 | −1.274, −1.271, −1.274 | reaches / reaches / reaches |
| W-Q | T72 | secondary (participants' scheme, their noise) | 73.19, 57.50 | −0.465 | −0.981 | −0.944, −1.013, −0.984 | beyond / beyond / beyond |

Category rule (PLAN_A 3.10): "reaches" if B_far ≤ −1.135; "beyond" if B_far > −1.124; "between" otherwise; a category stands only if the three participants agree. The paper's reference B with the printed controls (82.5, 52) is −0.70 to −1.22 (`controls.K.got.near/far` −0.7046, −1.2214).

Flags: every entry has surrogate_adequate true and confirmed true (`inversions[*].flags`): True. Not carried in `flags` (REVIEW finding 5): every W-Q median inversion lies outside the grid (`inversions["W-Q|T72|median"].pooled.solutions["82.5,52.0"].inside` = False, x = 76.67, 63.84).

Confirmation fits (G-50, `inversions[...].confirmation.pooled_recovered`): T72: 82.48, 51.99 ms (target 82.5, 52; confirmed True); T0: 82.47, 51.97 ms (target 82.5, 52; confirmed True).

## 3. Recovery at the printed controls (82.5, 52) (`recovery_ratios`)

| Arm | Conv. | r_Δ | r_in | r_en | mean T2in, T2en (ms) |
|---|---|---|---|---|---|
| G-50 | T72 | 1.131 | 0.997 | 0.970 | 82.3, 50.4 |
| G-50 | T0 | 1.211 | 1.016 | 0.956 | 83.8, 49.7 |
| G-N | T72 | 0.938 | 0.981 | 1.011 | 80.9, 52.6 |
| G-N | T0 | 1.052 | 0.996 | 0.979 | 82.2, 50.9 |
| G-N | Tapp | 1.011 | 1.002 | 0.998 | 82.7, 51.9 |
| G-100 | T72 | 1.027 | 0.982 | 0.989 | 81.0, 51.4 |
| W-N | T72 | 0.903 | 0.972 | 1.019 | 80.2, 53.0 |
| W-Q | T72 | 1.750 | 1.102 | 0.933 | 90.9, 48.5 |

Voxel-state check (`voxel_state_check`): mean fitted NDI at TE 68 and 132: T72 0.607, 0.700; T0 0.606, 0.711; Gong et al. 0.60, 0.71.

Noise level of W-Q (`cells[<sub>|W-Q|T72|main|t6|d0].sigma` over the G-50 cell's sigma, SNR 50 by the scheme-G definition): equivalent SNR 14.5, 15.6, 14.9 (sub-01 to sub-03).

## 4. Values computed after the readings were fixed (descriptive)

B_far with the PLAN_A 3.10 formula at stored solutions; the plan defines no category for these.

| Conv. | Quantity | Value |
|---|---|---|
| T72 | margin of pooled B_far beyond −1.135 | 0.0469 |
| T72 | smallest participant margin | 0.0388 |
| T72 | target (82.0, 51.0) = Gong et al. participant mean: x = 82.15, 52.57; B_far | −1.2029 |
| T72 | target (83.0, 53.0) = Gong et al. participant mean: x = 83.07, 54.62; B_far | −1.1618 |
| T72 | median summary: pooled B_far (category reaches) | −1.1857 |
| T72 | window summary: pooled B_far (category reaches) | −1.1874 |
| T72 | fitted far end |B_far| × 0.6693 (R) and × 0.7169 (Q-d), approximation | 0.791, 0.847 (deficit 1.124) |
| T0 | margin of pooled B_far beyond −1.135 | 0.0148 |
| T0 | smallest participant margin | 0.0071 |
| T0 | target (82.0, 51.0) = Gong et al. participant mean: x = 80.79, 53.34; B_far | −1.1688 |
| T0 | target (83.0, 53.0) = Gong et al. participant mean: x = 81.86, 55.36; B_far | −1.1317 |
| T0 | median summary: pooled B_far (category reaches) | −1.1493 |
| T0 | window summary: pooled B_far (category reaches) | −1.1550 |
| T0 | fitted far end |B_far| × 0.6693 (R) and × 0.7169 (Q-d), approximation | 0.770, 0.824 (deficit 1.124) |

The (82, 51) and (83, 53) targets are the two white-matter means Gong et al. report for their two participants (PLAN_A Section 0); (82.5, 52) is their average, the value the paper uses.

## 5. Anchor: Gong et al.'s simulated voxel (`anchor.results`, f0iso 0, 1000 realizations)

- T0: T2in 90.0 ± 2.6, T2en 57.3 ± 5.6 ms (valid 1000).
- Tapp: T2in 91.1 ± 2.4, T2en 58.0 ± 3.7 ms (valid 1000).
- Gong et al. Table 1: T2in 91.0 ± 1.7, T2en 57.6 ± 3.7 ms.

## 6. Controls and run

- C0 after (`controls.c0_after`): utc 2026-12-15T10:39:16+00:00, files 79, differences 0, pass True.
- K pass True; B0 pass True; X pass True; X-m caught {'sub-01': True, 'sub-02': True, 'sub-03': True}; Z pass True; D2-G pass True; D2-G-m caught True; approval pass True; NLS-eq pass False (not a stop control; solver scipy, A-3).
- RD could not fail on words, disagreement or the joint clause; the production path was checked by the reviewer's probe (A-7).
- Window summary applies the T2in and T2en windows separately, not jointly as the plan states (A-6).
- Voxel sets V′: sub-01 17734, sub-02 19967, sub-03 16136 (`counts[*].n_Vprime`). Full run 18:17–19:39 KST, peak RSS 4.0 GB (`meta.peak_rss_mb_max`), 6 processes.
