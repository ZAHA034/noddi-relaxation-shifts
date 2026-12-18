# Register of analyses

Every numbered analysis of Supplementary Table S5 of the article, with its definition and first-computation times as recorded, and where its code and outputs are in this repository.
Times marked «file time» are modification times of the files on the analysis server, not third-party time stamps; «plan hash» is the time written beside the SHA-256 of the plan before the run; «development commit» times come from the private development repository, whose history is available to editors and reviewers on request.

## Pre-specified tests (T1–T10)

Fixed in the fixed analysis document (`decomp/remeasure/MEASUREMENT_FIXED.md`; English `docs/fixed_analysis_document.md`) before any image value was computed (committed 2026-10-28 01:56:00 KST). Outcomes: `decomp/results/remeasure/judgements.json` (English `docs/verdict_record.md`); the calibration test of the auxiliary estimator (T1) is described in `docs/judge_specification.md` and `docs/judge_computation_record.md`.

| No. | Analysis | Grade |
|---|---|---|
| T1 | Calibration test of the auxiliary estimator (its NDI cell unblinded) | blinded confirmation |
| T2 | Negative control, magnitude test | blinded confirmation |
| T3 | Negative control, direction test | blinded confirmation |
| T4 | FISO sign | unblinded check |
| T5 | FISO magnitude order | unblinded check |
| T6 | ODI against the predicted relaxation shift | descriptive |
| T7 | ODI against single-scan retest | descriptive |
| T8 | TE linearity (and the analysis without separately registered series) | descriptive |
| T9 | Fitter fidelity, noise-free simulation | descriptive |
| T10 | Algebraic pair summaries | descriptive |

## Analyses 1–46

Defined after the pre-specified outcomes were recorded. Code and outputs: `decomp/explore/` (see its README), `decomp/rules_env/` with outputs in `decomp/results/rules_env/` (Nos. 34–44), and `ledger/derived/` (Nos. 45 and 46). The last column keeps the status as recorded; section numbers of an earlier draft were removed.

| No. | Analysis | Grade | Defined | First computed or reported | Status |
|---|---|---|---|---|---|
| 1 | Bias against spread, Prisma pair | post hoc | 2026-11-01 22:33:57 KST | 2026-11-03 01:00:56 | — |
| 2 | Thresholds matched to the applied rule | post hoc (order with the start of the test-data draws not determinable) | 2026-11-02 10:49:42 KST | 2026-11-02 17:37:46 | — |
| 3 | Simulator expectation of the measured difference; judge rerun with equal noise-floor settings | post hoc | 2026-11-03 02:19:46 KST | 2026-11-03 02:20:20 (expectation); 02:19:55–02:43:33 (judge) | — |
| 4 | Measured difference over all units, with a subject bootstrap | exploratory (after No. 23 had been seen) | 2026-11-03 17:26:59 KST | 2026-11-03 17:27:38 | — |
| 5 | Mean x difference and unit SD relative to σ_d | exploratory | after the results had been seen | — | — |
| 6 | Direction of the multi-TE unit trajectories (E1) | exploratory (after the main multi-TE results) | 2026-10-31 23:30:15 KST | 2026-10-31 23:33:10 | — |
| 7 | TE slopes: ratio to the literature prediction | exploratory | not defined in advance | 2026-11-01 | — |
| 8 | TE slopes of ODI (E2) | exploratory (as No. 6) | 2026-10-31 23:30:15 | 2026-10-31 23:33:10 | — |
| 9 | Noise floor in the data: mask, statistic R, known-answer simulation, head-mask repair | post hoc | 2026-11-03 21:23:18 KST; repair 2026-11-03 21:40:16 KST | Siemens 2026-11-04 00:01:33 – 00:01:50 KST; Philips and GE 2026-11-04 00:21:48 – 00:22:03 KST | — |
| 10 | Decision rule on log₂ effective L | post hoc | 2026-11-03 23:49:22 KST | as No. 9 | — |
| 11 | First rule, on differences in median R | post hoc | 2026-11-03 21:23:18 | as No. 9 | Replaced before any image was read |
| 12 | Re-reading: exact zeros, distribution shape, two further estimators | exploratory (after the first readings) | tolerances 2026-11-04 00:45:19 KST; amended 2026-11-04 01:36:42 KST | 2026-11-04 01:36:51 | Deposit |
| 13 | Known-answer test as defined (rigid motion only) | post hoc | 2026-11-04 10:18:45 | 2026-11-04 10:55 | Deposit (same reading) |
| 14 | H1′: the noise implied by the b0-based SNR exceeds the thermal noise | exploratory | 2026-11-02 11:39:21 KST | with No. 9 | Could not be tested |
| 15 | Simulations at the OXF1PRI acquisition centered on tissue reproducing the observed NDI and FISO | exploratory | 2026-11-02 10:55:57 KST | 2026-11-02 10:59:51 | — |
| 16 | Apparent FISO at seven scanners against the test data | exploratory | not defined in advance | 2026-11-02 11:39:21 | — |
| 17 | Prediction on coil combinations including the 64-channel setting | post hoc | 2026-11-02 12:27:49 | 2026-11-03 01:00:56 | Did not hold |
| 18 | Normal approximation splitting the coverage deficit | exploratory | not defined in advance | 2026-11-03 01:00:56 KST | — |
| 19 | Sign of the mean standardized errors | post hoc (expected direction recorded the second the resampling started) | 2026-11-02 18:02:26; direction 18:08:15 | 2026-11-03 01:00:56 | — |
| 20 | Within-session spread of the per-voxel ratio | exploratory | after the results had been seen | 2026-11-04 02:16:39 | Deposit |
| 21 | Between-session spread of R against the known-answer test | post hoc | 2026-11-03 23:49:22 | with No. 9 | Deposit |
| 22 | Synthetic test of the shape check | exploratory | not defined in advance | 2026-11-04 01:36:42 | Deposit |
| 23 | Measured logit-NDI difference by ROI position, Prisma pair | exploratory | not defined in advance | 2026-11-03 02:23:15 | — |
| 24 | Scan–rescan dispersion in repeated OXF1PRI sessions against simulation | exploratory (the OXF1PRI retest SD of ODI had been read, 2026-10-25) | before computing (plan of 2026-11-01 22:33:57) | 2026-11-01 23:16 | — |
| 25 | Response of the judge to its coil term; additive scanner model of the ODI mean errors | post hoc | 2026-11-02 18:02:26; 2026-11-03 02:19:46; 2026-11-02 10:49:42 | 2026-11-02 18:03; 2026-11-03 02:19:55; 2026-11-03 01:05 | — |
| 26 | Noise-free grid simulation of the multi-TE slopes | exploratory | 2026-11-02 10:55:57 | 2026-11-02 10:57:21 | — |
| 27 | OXF3TRI ODI cells with their recorded coil combinations | exploratory (cells grouped after the V4 results) | 2026-11-02 18:02:26 | 2026-11-02 18:03:45 | — |
| 28 | B1-S: simulation of the multi-TE processing (flattening of the TE trajectories) | exploratory | 2026-11-01 23:53:38 | 2026-11-02 00:54 | Conclusion invalidated (2026-11-02 10:51:38) |
| 29 | D3: joint multi-TE fit of the compartmental T2 ratio | exploratory (order not determinable) | plan of 2026-11-01 22:33:57 | — | Conditions not met |
| 30 | D3 extension: known-answer test with true ratios up to 3.0 | exploratory | 2026-11-01 23:53:38 | 2026-11-02 00:12 | Conditions not met; no real-data fit |
| 31 | D3-v3: continuous profile with systematic-error variants | exploratory | 2026-11-02 01:15:58 | 2026-11-02 02:47:33 | Conditions not met; conclusion invalidated (2026-11-02 10:51:38) |
| 32 | D5 (3): unit-level outliers within each scanner | exploratory (rule R21) | 2026-11-02 09:40 | 2026-11-02 10:02 | Conclusion invalidated (2026-11-02 10:33) |
| 33 | D5 (4): concentration of the judge's failures in the units of No. 32 | exploratory | 2026-11-02 09:40 | not computed | Invalidated with No. 32 |
| 34 | Environment S1a: offset-subtracted retest share at fitter output, reference tissues (stored stage-3 fits) | exploratory (closely related results had been seen) | 2026-11-14 18:22:45 (committed, 03631a0) | 2026-11-14 18:28:33–18:28:49 | — |
| 35 | Environment S1b: fitter output with ROI-matched tissue states | exploratory (closely related results had been seen) | 2026-11-14 18:22:45 (committed, 03631a0) | 2026-11-14 18:28:49–18:29:42 | — |
| 36 | Environment S2: Proposition 4 at fitter output (population mode after Table S1 (b), No. 11) | exploratory (closely related results had been seen) | 2026-11-14 18:22:45 (committed, 03631a0); changed 18:27:55 | 2026-11-14 18:29:42–18:31:37 | — |
| 37 | Environment K8: FISO signs predicted with the fitter | exploratory (closely related results had been seen) | 2026-11-14 18:22:45 (committed, 03631a0) | 2026-11-14 18:31:37–18:32:34 | — |
| 38 | Environment E1: TE-slope heterogeneity and ΔTE*, multi-TE series (pooled ΔTE* recomputed, Table S1 (b), No. 15) | exploratory (closely related results had been seen) | 2026-11-14 18:22:45 (committed, 03631a0) | 2026-11-14 18:32:34–18:32:41 | — |
| 39 | Environment E2: offset-subtracted shares, ON-Harmony | exploratory (closely related results had been seen) | 2026-11-14 18:22:45 (committed, 03631a0) | 2026-11-14 18:32:41–18:32:42 | — |
| 40 | Environment E3: offset-subtracted shares, ten centers | exploratory (closely related results had been seen) | 2026-11-14 18:22:45 (committed, 03631a0) | 2026-11-14 18:32:42–18:32:44 | — |
| 41 | Environment E4: scale comparison | exploratory (closely related results had been seen) | 2026-11-14 18:22:45 (committed, 03631a0) | 2026-11-14 18:32:44–18:32:54 | — |
| 42 | Environment E5: slope structure and the scale comparison | exploratory (defined after No. 41 had been seen) | 2026-11-15 03:52:36 (committed, 2c7d2b6) | 2026-11-15 03:52:56–03:52:57 | — |
| 43 | Environment E6: scale comparison with shared relaxation (stored fits) | exploratory (defined after No. 41 had been seen) | 2026-11-15 03:52:36 (committed, 2c7d2b6) | 2026-11-15 03:52:57–03:52:59 | — |
| 44 | Environment S3: raw-scale site × group term (algebra) | exploratory (defined after No. 41 had been seen; one value seen before, Table S1 (b), No. 14) | 2026-11-15 03:52:36 (committed, 2c7d2b6) | 2026-11-15 03:52:59 | — |
| 45 | Values from the signal model and the fixed rules: size of Proposition 2, tolerance of the 0.90 criterion in NDI, expected multi-TE results under repeat noise only, power of the group × TE term | exploratory (closely related values had been seen) | 2026-11-16, in a plan outside the repository, before computing | 2026-11-16 20:08:48 (first run; later runs, the last on 2026-11-17 00:56:10, changed only the recorded description of the grade) | 4.1, 4.3 and 5.2 |
| 46 | Tissue-T2 path on apparent FISO | exploratory (closely related values had been seen) | 2026-11-17, in a plan approved before computing | 2026-11-17 00:54:27 (recomputed at 01:06:59 to record decreases rather than levels; same values) | — |

## Analyses 47–60

Plans fixed before computing: `docs/design_sim_analysis_plan.md` and `docs/design_sim_m6_plan.md` (Nos. 47, 48, 56, 59; code `decomp/design_sim/`, outputs `decomp/results/design_sim/` and `decomp/results/design_sim_m6/`), `docs/s73_post_hoc_plan.md` with `docs/s73_implementation.md` and `docs/s73_amendment.md` (Nos. 49–52; code `decomp/explore/s73/`), `docs/age_te_analysis_plan.md` with `docs/age_te_e1_decision.md` (Nos. 57, 58; code `decomp/age_te/`) and `docs/rsv_table_plan.md` (No. 60; outputs `decomp/results/rsv_table/`). Dates are as recorded in the grade.

| No. | Analysis | Grade, with the date of its plan |
|---|---|---|
| 47 | Multi-site design simulation: plan, checks and readings | post hoc |
| 48 | Design simulation values read after its results: spread-design and vendor-linked rows, ComBat rejection with relaxation only, power with measured relaxation, the other analyses of the same cells | exploratory (read after No. 47) |
| 49 | Tissue dependence of the shift at fitter output (cells of No. 34): logit NDI, raw NDI, y | post hoc (plan of 2026-11-16) |
| 50 | Noise floor in the multi-TE data, simulated at the session SNR | post hoc (plan of 2026-11-16) |
| 51 | One registration for all multi-TE series (rigid-registration check) | post hoc (plan of 2026-11-16) |
| 52 | Shares of the blinded magnitude test by participant, and by FISO below and above its median | post hoc (plan of 2026-11-16) |
| 53 | Medians of the c10 retest SDs and their ratio to the OXF1PRI retest SDs | exploratory (both SDs had been seen; 2026-11-17) |
| 54 | Shares of the blinded magnitude test rescaled to the OXF1PRI retest SDs | exploratory (2026-11-18) |
| 55 | Signal-model values: bulk-matched NDI drop, intra-neurite raise, inverse threshold d/TE, variance factor of TE·ΔR₂ | exploratory (2026-11-18) |
| 56 | Design simulation: biases in standard errors, SE of the extrapolation, cells not shown in Table S13 (a, b) | post hoc (cells of No. 47, read 2026-11-18) |
| 57 | Age × TE in the traveling heads (plan with a rule for running it, 2026-11-18) | post hoc; not run by its rule |
| 58 | TE slopes of the multi-TE series by participant and their between-person SD | post hoc (plan 2026-11-18) |
| 59 | Design simulation: a second TE within each site (in every participant or in half) | post hoc (plan 2026-11-18) |
| 60 | Relaxation sensitivity value applied to published clinical results | post hoc (plan 2026-11-18; change record 3 after the values) |

## Analyses 61–69 and the patient data (A1–A13)

| No. | Analysis | Grade | Plan | Defined | First computed | In this repository |
|---|---|---|---|---|---|---|
| 61 | Participant-level summaries and mixed-effects models of the public-data tests | post hoc (participant-level proportions); exploratory (the rest) | RULES.en.md (Korean original not deposited) | plan written 2026-11-28 before computing (plan file time 11:58:02 KST) | first output file 2026-11-28 11:59:05 KST | analyses/61_participant_level_statistics |
| 62 | One rigid registration within each participant and ROI values from the voxels valid in all series | post hoc (linearity); exploratory (the rest) | RULES.md (hash before the run in RULES.sha256; the deposited version is that of RULES.final.sha256); English RULES.en.md | plan written 2026-11-28 11:59:57 KST, hash in RULES.sha256 (same time); after the run a change record was added at the end of the plan, hash in RULES.final.sha256 (12:07:16 KST) | first read 2026-11-28 03:01:06 UTC (read_log.jsonl); first output file 2026-11-28 12:01:08 KST | analyses/62_single_registration_multi_te |
| 63 | Multi-site design at fitter output with a noise floor and registration error; second-TE spacing and stability of the extrapolation (plan fixed before the run) | post hoc (readings fixed in the plan); exploratory (other comparisons) | RULES.md; English RULES.en.md | plan written 2026-11-28 12:06 KST (date in the plan); the plan file time 12:07:51 KST is that of the note recording the pilot and the start of the main run at 12:07:46 KST, which changed no rule | pre-run checks 2026-11-28 12:07:32–12:07:40 KST (out/check_signal.json, out/cal.json); main run from 12:07:46 KST; summary 2026-11-29 06:07:18 KST (file times; pilot outputs not deposited) | analyses/63_design_simulation_fitter_output |
| 64 | Voxel-wise correction of the multi-TE series for a single-channel noise floor | post hoc and exploratory | PLAN.md, AMENDMENTS.md | plan hash 2026-11-28 18:17:54 KST (PLAN.sha256) | first output file 2026-11-28 18:18:52 KST; the eight reads before the plan (one series, for b0 statistics and timing of one fit; 09:13:20 UTC onward in read_log.jsonl) are listed in the plan, line 6 | analyses/64_noise_floor_correction |
| 65 | Regions as surrogate groups | post hoc (primary subset); exploratory (the rest) | PLAN.md, AMENDMENTS.md | plan hash 2026-11-28 09:18:33 UTC (PLAN.sha256) | power simulation for plan section 8 from 2026-11-28 09:16:18 UTC (multi-TE slopes and variance components, listed in the plan, line 5; out/power.json); outcomes after the plan hash (read_log.jsonl) | analyses/65_regions_as_surrogate_groups |
| 66 | Comparison of the compartmental-T2 bias with other NODDI biases at fitter output (plan fixed before the run) | exploratory | PLAN.md, AMENDMENTS.md | plan hash 2026-11-29 15:47:42 KST (PLAN.sha256) | first output file 2026-11-29 15:52:04 KST | analyses/66_bias_comparison |
| 67 | Check of Eq. (6) of the main text in the multi-TE series (plan fixed before the run) | exploratory | PLAN.md | plan hash 2026-12-02 12:17:52 KST (PLAN.sha256) | first read 2026-12-02 03:18:54 UTC = 12:18:54 KST (read_log.jsonl) | analyses/67_equation6_multi_te |
| A1 | ADNI: within-person contrasts H1 and H3, direction and size readings (fixed before any regional NODDI value was computed; the NODDI maps existed) | blinded confirmation (direction); descriptive (size) | decomp/adni/ANALYSIS_PLAN.md (English docs/adni_analysis_plan.md) | plan frozen 2026-11-30 14:04:56 KST (development commit 0f211d1) | group tables 2026-12-01 22:42 KST (results.md file time) | decomp/adni/, data/adni/results.md |
| A2 | ADNI: diagnostic-group contrasts H2 and H4–H6, direction readings and sensitivity values | blinded confirmation (direction); descriptive (sensitivity values) | as A1 | as A1 | as A1 | decomp/adni/, data/adni/results.md |
| A3 | ADNI: quality gates (exclusion balance, positive control, agreement with the ADNI volumes, registration check) | descriptive | as A1 | as A1 | 2026-12-01 (file times of the tables) | decomp/adni/, data/adni/qc_summary.md, wmh_register_summary.md, roi_masks_summary.md |
| A4 | ADNI: band reading of H1 against reported lesion relaxation (rule fixed in the plan) and of the core and distance-band sensitivity analyses (frozen analyses, read after the results) | exploratory (H1); frozen rule read post hoc (the others) | as A1 (section 10-5) | as A1 | as A1 | data/adni/results.md; analyses/lesion_relaxation_values |
| A5 | ADNI: sensitivity analyses S3–S9 and alternative control T2 | exploratory (fixed in the plan) | as A1 (section 12) | as A1 | as A1 | data/adni/results.md |
| A6 | ADNI: exploration (ODI, FA, MD, free-water coordinate, contrasts within diagnoses) | exploratory (fixed in the plan) | as A1 | as A1 | as A1 | data/adni/results.md |
| A8 | ADNI: compartment signals from the mean b0 (analysis plan, Section 18-4; deposit) | post hoc | plan section 18-4 | committed 2026-12-02 01:46:21 KST (development commit 93927d8) | 2026-12-02 01:56 KST (posthoc_b0.md file time) | decomp/adni/posthoc_b0.py, data/adni/posthoc_b0.md |
| A9 | ADNI: what relaxation alone would need from the two equations (floor of Eq. (6), intra- and extra-neurite T2), from group values | post hoc | from group values; simulation plan analyses/adni_lesion_snr_simulation/PLAN.md | simulation plan file time 2026-12-02 00:37:40 KST | ident_v21.json 2026-12-02 09:13:57 KST; design_checks_v22.json 2026-12-02 11:38:05 KST (file times) | analyses/adni_derived_values (ident_v21, design_checks_v22); analyses/adni_lesion_snr_simulation |
| A10 | ADNI: further checks of the within-person contrasts (joint reading, cores within distance bands, free-water weighting, noise instrument, lesion-free contrast) | post hoc (joint-reading rule fixed after a first computation from group values) | plan section 18-5; CSF instrument plan analyses/adni_csf_noise_instrument/PLAN.md | 18-5 committed 2026-12-02 16:12:49 KST (development commit 15ea9f8); CSF plan hash 2026-12-02 12:25:57 KST | posthoc_checks.md 2026-12-02 16:55 KST (file time); joint_v22.json 2026-12-04 11:45:10 KST | decomp/adni/posthoc_checks.py, data/adni/posthoc_checks.md; analyses/adni_csf_noise_instrument; analyses/adni_derived_values (joint_v22, derive_v35, derive_v36) |
| A11 | ADNI: replication of the lesion readings in further participants, readings registered before download | blinded confirmation (registered replication) | plan section 19; registration osf.io/arvt2 (docs/adni_replication_registration.md) | section 19 committed 2026-12-02 16:12:49 KST (development commit 15ea9f8), registered before any replication image was downloaded | 2026-12-04 19:15 KST (file time) | decomp/adni/replication.py, data/adni/replication_rep19_2026-12-04.md and the other rep19 tables |
| 68 | Reference B with its controls re-estimated at fitter output: the multi-echo estimation of its controls simulated (plan fixed before the run) | exploratory | PLAN_A.md (PLAN_A.sha256), AMENDMENTS.md, RESULTS_A.md | plan hash 2026-12-15 17:39:01 KST (PLAN_A.sha256) | first read 2026-12-15 08:54:29 UTC (read_log.jsonl); full run 2026-12-15 18:17–19:39 KST (the working record) | analyses/68_69_fitter_response (part A: code/A, out/A_*) |
| 69 | Second-TE extrapolation at fitter output and the sample size of a within-person two-TE study (plan fixed before the run) | exploratory | PLAN_B.md (PLAN_B.sha256), AMENDMENTS.md, RESULTS_B.md | plan hash 2026-12-15 17:39:01 KST (PLAN_B.sha256) | full chain finished 2026-12-15 20:26 KST (the working record); corrected outputs 20:50 KST (AMENDMENTS.md, B-5 to B-7) | analyses/68_69_fitter_response (part B: code/B, out/B1_*, B2_*) |
| A12 | ADNI: field-map diagnostic of the replication (the registered readings after field-map distortion correction; rules fixed before the second download) | exploratory (diagnostic) | plan section 19-6 | committed 2026-12-05 13:22:58 KST (development commit 103a5bc) | 2026-12-06 20:43 KST (file time) | decomp/adni/fieldmap19.py, data/adni/replication_rep19fm.md, fmap19_branch_rep19fm.md |
| A13 | ADNI: reference B with a longer T2 of normal-appearing white matter (signal model and group values; plan fixed before computing) | exploratory | PLAN.md | plan hash 2026-12-07 09:46:21 KST (PLAN.sha256) | first output file 2026-12-07 09:47:02 KST | analyses/adni_reference_b_nawm_t2 |

Table S5 of the article lists the analyses its text reports; this register lists all of them. The fitter-level simulation at the ADNI SNR of Supplementary Section S9.5 is listed with A9. Table S5 has no row A7. The calibration at fitter output of Supplementary Section S2.7 (Table S1 (d)–(h)) and its synthetic reconciliation (Table S1 (i)) have no row in Table S5; they are listed below.

| Analysis | Grade | Plan | Defined | In this repository |
|---|---|---|---|---|
| Calibration of the sensitivity value at fitter output on real multi-TE data (S2.7; main text, Section 4.5) | exploratory, fixed before computation | PLAN.md, AMENDMENTS.md | plan hash 2026-12-11 18:39:05 KST (PLAN.sha256) | analyses/calibration_multi_te_fitter_output |
| Synthetic reconciliation of the fitter-level results of S2.5 and S2.7 (Table S1 (i)) | post hoc, explanatory | PLAN.md | plan fixed 2026-12-12 15:49:58 KST (PLAN.sha256) | analyses/calibration_reconciliation_synthetic |

The descriptions of analyses 1–60 are copied from records written before submission, which cite the supplementary material by the numbers of an earlier draft (for example «S-M9», «Table S13» or «Table S1 (b), No. 11», the last being the deviation records now in `docs/supplement_details.md`). `docs/deposit_index.md` maps the published numbers to files.
