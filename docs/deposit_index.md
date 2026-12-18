# Index of the deposit

Each place where the article or its supplementary material points to the deposit, with the files that hold what it names. Paths are relative to the top folder of this repository.

Records and code comments written before submission cite sections, tables and figures of the supplementary material by the numbers they had when they were written (for example «S-M9» or «Table S17»); those numbers are not the numbers of the published supplementary material. This index and `docs/analysis_register.md` use the published numbers.

| Place in the article | What it names | Where |
|---|---|---|
| Main text, Section 3.5 | code, fixed analysis document, analysis records, frozen weights and test data, derived ROI values and result tables, exploratory analyses | `decomp/` (code), `decomp/remeasure/MEASUREMENT_FIXED.md` with `docs/fixed_analysis_document.md`, `records/`, `data/`, `decomp/results/`, `analyses/`; frozen weights and test data in the figshare file `frozen_weights_and_test_data.zip` |
| Main text, Section 3.5 | for ADNI only the analysis code, the frozen plan and group-level tables | `decomp/adni/` (code), `decomp/adni/ANALYSIS_PLAN.md` (frozen plan; English `docs/adni_analysis_plan.md`), `decomp/adni/GROUPING_RULE.md` (English `docs/adni_grouping_rule.md`), `data/adni/` (group-level tables) |
| Main text, Section 3.5 | versions of all other packages in the lock files | `uv.lock`, `requirements.lock.txt`, `envs/reference/uv.lock` |
| Supplement S1 | fitter simulations of Proposition 2 | `decomp/results/rules_env/s1a.json`, `s1b.json`, `s2.json` (plan `docs/environment_analysis_plan.md`); `analyses/66_bias_comparison/out/` |
| Supplement S2.1 | angles of Fig. S2b, c | `ledger/derived/derived.json` (key `gong`), computed by `ledger/derived/derive.py` |
| Supplement S2.2, Table S1 | derivation of the focal-lesion relaxation scenario | `docs/judge_specification.md` (lesion scenario of the relaxation levels) and `decomp/s4/s4cfg.py` |
| Supplement S2.5 | Eq. (5) against the fitted residual in all 36 cells | `decomp/results/rules_env/s2.json` |
| Main text, Section 4.5; Supplement S2.7, Table S1 (d)–(h) | calibration at fitter output on the multi-TE series: plan, code, outputs | `analyses/calibration_multi_te_fitter_output/` (PLAN.md, AMENDMENTS.md, RESULTS_E2.md, `code/`, `out/`; the planned within-person joint fit, not reported because a control failed: RESULTS_E1.md) |
| Supplement S2.7, Table S1 (i) | extra-neurite diffusivity tied to the relaxation-free, apparent or following fraction (synthetic) | `analyses/calibration_reconciliation_synthetic/` |
| Main text, Section 4.5; Supplement S2.7, Table S1 (j) | reference B with its controls re-estimated at fitter output (analysis 68) | `analyses/68_69_fitter_response/` (PLAN_A.md, `code/A/`, `out/A_results.json`, RESULTS_A.md) |
| Main text, Sections 4.4 and 5.3; Supplement S2.8, Table S1 (k) | second-TE extrapolation at fitter output and the two-TE sample size (analysis 69) | `analyses/68_69_fitter_response/` (PLAN_B.md, `code/B/`, `out/B1_results.json`, `out/B2_results.json`, RESULTS_B.md) |
| Main text, Figs. 1–4; Supplement Figs. S1–S7 | figure files, scripts and plotted values | `figures/README.md` |
| Supplement S3 | all cells of the design simulation | `decomp/results/design_sim/all_cells.md` and `cells/`; at fitter output `analyses/63_design_simulation_fitter_output/out/` |
| Supplement S3, Table S2 (e) | plan of the second TE within each site | `docs/design_sim_m6_plan.md` (Korean original `decomp/design_sim/PLAN_M6.md`) |
| Supplement S3, Table S2 (f), (g) | the signal-model limit (180 comparisons, two planted faults) and the noise-free checks of the fitter | `analyses/63_design_simulation_fitter_output/out/check_signal.json` (signal-model limit); `out/SUMMARY.md`, last section (no noise, SNR = ∞; English `out/SUMMARY.en.md`; cells `out/stage2/*_snrinf*.json`), and `out/cal.json` (calibration of the noise-free fitter on the fraction scale) |
| Supplement S5.1 | fixed document and access records of image reads | `decomp/remeasure/MEASUREMENT_FIXED.md` (English `docs/fixed_analysis_document.md`), `records/access_records.csv` |
| Supplement S5.1 | deviations from the fixed document | `docs/supplement_details.md`, sections «Table S1 (a)» and «Table S1 (b) (deviation records in full)» |
| Supplement S5.3, Table S3 | wording of the full rules, combined readings and consequences | `docs/fixed_analysis_document.md` |
| Supplement S6.1 | plan of the noise-floor correction (2026-11-28) | `analyses/64_noise_floor_correction/PLAN.md` and `AMENDMENTS.md` |
| Supplement S6.2 | plan of one registration and common voxels | `analyses/62_single_registration_multi_te/RULES.md` (English `RULES.en.md`) |
| Supplement S6.6 | isotropic T2 and T2 ratio matching the multi-TE slopes | `ledger/derived/s90_values.py` and `.json` |
| Supplement S6.6 | lesion-scale T1 and apparent FISO | `ledger/derived/s75_values.py` and `.json`; plan `docs/post_verdict_plan.md` |
| Supplement S6.7 | plan of the check of Eq. (6) | `analyses/67_equation6_multi_te/PLAN.md` |
| Supplement S7.1 | plan of the table of published group differences, with its change records | `docs/rsv_table_plan.md` |
| Supplement S7.1 | PubMed query of 2026-11-18 and the records screened | `docs/rsv_table_plan.md` and `decomp/results/rsv_table/C2_extract.json` (key `meta`) |
| Supplement S7.1 | location of every extracted value | `decomp/results/rsv_table/C2_extract.json` (key `rows`); the later literature audit with its own protocol (2026-11-28) and its check against the article PDFs: `analyses/60_published_clinical_results/` |
| Supplement S7.1 | query for reported bulk T2 | `decomp/results/rsv_table/C2_extract.json` (key `bonnier2014`) |
| Supplement S8.1, Table S5 | analyses not listed in Table S5, with definition and computation times | `docs/analysis_register.md` |
| Supplement S8.2 | dated analysis plans | `docs/analysis_register.md` (column «Plan») and the plans it names |
| Supplement S8.2 | access records of image reads | `records/access_records.csv`; reads of the later analyses in `read_log.jsonl` of each folder of `analyses/` |
| Supplement S8.2 | file hashes | `MANIFEST.csv`; `decomp/results/committed_sha256.json`; the `.sha256` files beside the plans |
| Supplement S8.2 | session SNR | `data/remeasure/onharmony/` (session SNR table; see `data/README.md`) |
| Supplement S8.2 | search log | `records/literature_search_log.md` and `analyses/literature/search_2026-12-07/LOG.md` |
| Supplement S8.2 | ledger of main-text numbers | `ledger/numbers.csv` and `ledger/selectors.csv`; checked by `reproduce/step1_check_numbers.py` |
| Supplement S8.2 | auxiliary simulation-trained estimator and its calibration test | `decomp/s4/`, `docs/judge_specification.md`, `docs/judge_computation_record.md`, `docs/verdict_record.md`; frozen weights on figshare |
| Supplement S8.3, Table S6 | full log of the literature searches for prior work | `records/literature_search_log.md`, `analyses/literature/search_2026-12-07/LOG.md` |
| Supplement S9.5 | plan of the fitter-level simulation with the ADNI shells | `analyses/adni_lesion_snr_simulation/PLAN.md` and `AMENDMENTS.md`; outputs in `out/` |
| Supplement S9.5 | noise-free intra-neurite ratios at fitter output | `analyses/adni_derived_values/design_checks_v22.json` |
| Supplement S9.6 | values of the floor of Eq. (6) | `analyses/adni_derived_values/ident_v21.json` (computed by `ident_v21.py` from `data/adni/`) |
| Supplement S9.6, Table S7 | group-level values of the patient data | `data/adni/` (see its README) |
| Supplement S9.7 | rules of the further post hoc checks | `docs/adni_analysis_plan.md`, section 18-5; values in `data/adni/posthoc_checks.md`, `analyses/adni_derived_values/joint_v22.json`, `derived_v35.json` and `derived_v36.json` |
| Supplement S9.8 | registered replication | `docs/adni_replication_registration.md` (osf.io/arvt2); `docs/adni_analysis_plan.md`, section 19; `data/adni/replication_rep19_2026-12-04.md` |
| Table S5, T10 | algebraic pair summaries | `decomp/manuscript/cards_summary/` and `decomp/fixed/` |
| Table S5, No. 42 | slope structure and the scale comparison | `decomp/results/rules_env/e5.json` |
| Table S5, Nos. 45 and 46 | values from the signal model; tissue-T2 path on apparent FISO | `ledger/derived/` (see `docs/analysis_register.md`) |
| Table S5, A6 | exploration of the patient data | `data/adni/results.md` |
