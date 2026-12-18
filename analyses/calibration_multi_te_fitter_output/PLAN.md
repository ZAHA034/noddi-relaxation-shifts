# PLAN — calibration of the relaxation sensitivity value at NODDI fitter output on real multi-TE data

Grade: **exploratory, fixed before computation.** Written 2026-12-11 from `PLAN_draft.md` and the in-project review `REVIEW_plan.md`; not yet fixed. It is fixed by sha256 (`PLAN.sha256`, with UTC time) before any outcome is computed; after that, changes go to `AMENDMENTS.md` only, each with time and reason. Nothing here changes a pre-specified result of the paper; in particular E2 and E1 change neither the ADNI readings of Section 4.3 nor Table 1.

No file of participant data (images, b-values, b-vectors, stored maps or ROI tables) is opened before the owner has approved the read in chat; the time of that approval is the first line of `read_log.jsonl`.

Questions addressed: review questions (3) and (4) on the v40 manuscript. E2 (Section 3) is the primary experiment; E1 (Section 4) is secondary.

## 0. What was seen before this plan

- Manuscript and supplement, reader version v40: Sections 2, 3.1, 3.4, 4.1, 4.3, 4.4, 4.5, 5.2; S1, S2.2–S2.6, S4, S6.1–S6.7, S9.5. Results already in the paper that shape expectations: without noise, a 9.84 % T2 lengthening of both tissue compartments changed AMICO's apparent NDI by −0.010 to −0.016, and of the extra-neurite compartment alone by −0.027 to −0.040 (S2.6, Table S1 (c)); at fitter output the change of a group difference between sites was 1.00–1.30 times Eq. (5), and 0.99–1.26 times with ComBat (S2.5); the pooled TE slope of logit NDI in the multi-TE series was 7.8 × 10⁻³ per ms, 4.9 × 10⁻³ after the noise-floor adjustment (S6.1), and before that adjustment its median was 1.12 times the slope predicted from the compartmental T2 of Gong et al. (S6.6); without the cerebrospinal-fluid reference, the Eq. (6) check gave intra-neurite, extra-neurite and tissue T2 of 80, 59 and 72 ms (S6.7); relaxation-only lesions reached −1.64 at a single-channel SNR of 6 (S9.5, Section 5.2).
- `rev_v18/bias_compare` (PLAN, AMENDMENTS, RESULTS, code). Its check C3 failed at ν 0.60 because the plan had not said at which ν level the criterion applied. Section 3.8 states the level of every criterion.
- Public analyses 62, 64, 65, 67 (plans, results, code) and `docs/code_guide.md`.
- Headers, shapes and metadata only (no voxel value): DWI headers of TE 72, 102 and 132 ms of the three participants (84 × 84 × 48 × 64, 2.5 mm, float32, TR field 5.8 s); bval files (4 × b 0, 30 × 700, 30 × 2000 s/mm²); `DONE.json` of the three participants; the AMICO log of one stored fit (94,331 voxels, 2 s with 8 threads); array names and shapes of one `rev_v17q/mte/wk/<sub>_<series>.npz` (37,253 template voxels) and array names of one `rev_v17q/nf/wk/std_<sub>_<series>.npz`; the file list of `rev_v17q/mte/wk/sub-02/`; the rigid matrices of 62's `registration.json`; the first entries of 64's `sigma.json`; the key names of 65's `nfcorr_results.json`.
- Environment: AMICO 2.1.1 imports in `dmri_cov/envs/reference` (no multi-TE model); timing of AMICO's synthesis functions on a synthetic scheme. Details in `NOTES_feasibility.md`.
- A synthetic check at review (2026-12-11; no participant data): AMICO 2.1.1 NODDI with the paper's settings on a synthetic scheme (4 b0, 30 directions at b 700 and 30 at b 2000 s/mm²), 120 noise-free states and 24 states × 30 Rician replicates at SNR 15 and 30, grid points of Section 3.3 at TE 72 and 102 ms. Its values are quoted in Sections 1, 3.5 and 3.9 and listed in `REVIEW_plan.md` (appendix).
- No perturbed signal of participant data was generated or fitted, no ratio on participant data was computed and no joint fit was run.

## 1. Questions and predictions

**Q-E2 (review question 4).** At NODDI fitter output, on the fitted signals of real white-matter voxels, how large is the fitted change of logit NDI after a known change of compartmental T2, relative to the prediction of Eq. (4), Δ_an = TE·(ΔR₂,en − ΔR₂,in) (the change of ln(w_in/w_en))? The ratio ρ = fitted/Δ_an is also the factor by which the sensitivity value misreads the relaxation behind a shift at fitter output: a relaxation difference ξ gives ρ·TE·ξ, so the ξ that alone gives a fitted shift d is d/(ρ·TE); d/TE overstates it when ρ > 1 and understates it when ρ < 1.

**Q-E1 (review question 3).** Within a person, does the TE slope of logit NDI from single-TE fits match R₂,en − R₂,in from a joint fit of all TEs of the same person?

No independent lesion multi-TE dataset is available; both experiments use the healthy multi-TE series of Wongkornchaovalit et al. (2025).

**Predictions (written before any run).** Under Proposition 1 (attenuations independent of the fractions) ρ = 1 exactly. In E2 the planted tissue is each voxel's fitted NODDI model, so apart from the tortuosity tie of Proposition 2, AMICO's dictionary grid and its regularization, ρ = 1 by construction.

- Synthetic expectation (reviewer's check of Section 0; a synthetic 30 + 30-direction scheme, **not the participants' scheme**; no noise): with the extra-neurite diffusivity kept at the baseline fraction, as in E2, median voxel ratios of about **0.84–0.91 for the diffuse cells** (P1–P3 0.89–0.90; P4 0.91 at TE 72 and 0.84 at TE 102) and about **0.70–0.81 for the lesion cells** (P5 0.74–0.79, P6 0.70–0.71; ROI-mean ratios 0.72–0.80 in the small noisy E2 of that check). With the diffusivity following the apparent fraction the median was 1.00 in every cell.
- In the same check the frozen residual moved the ROI-mean ratio by at most 0.052 from the no-residual arm, whereas a Rician noise draw that followed the perturbed signal moved it by +0.03 to +0.24 at SNR 30 and by up to +0.86 at SNR 15 (largest for P2).
- On the participants' own schemes: as the first step of the run, before any voxel value is opened, the same noise-free computation is repeated on each participant's TE 72 and 102 ms scheme over a fixed state grid (ν 0.30, 0.45, 0.60, 0.75, 0.85 × ODI 0.05, 0.12, 0.25, 0.45 × FISO 0, 0.05, 0.15 × fibre directions 0 and 3 of `config.FIBRE_DIRS`) and written to `out/e2_expectation.json` (per grid point and TE: median, 5th and 95th percentile of the voxel ratio, for both tortuosity treatments). These values are the prediction for arm N.

E2 therefore measures how far the fitted states of real voxels, their residual, a noise floor that follows the change (arm Q) and ROI averaging move ρ̄ from this expectation; it does not measure how tissue responds to relaxation. Under full agreement of a joint multi-TE model, E1's ratio is expected near E2's fitter ratio for diffuse changes (about 0.9 in the synthetic check), not near 1 (Section 4.7).

## 2. Data, inputs and fitter (read-only; every data file opened is logged)

Abbreviations: `W` = `data/external/wongkornchaovalit2025/MTE-dMRI`; `M` = `data/remeasure/wong`; `Q` = `<project-notes>/x15/rev_v17q`; `P` = `analyses`; `R` = `<repo>` (repository); `F` = `<workspace>/fsl` (FSL 6.0.7.23). `<sub>` ∈ {sub-01, sub-02, sub-03}; `<s>` a series name; `[own_<s>/]` = the subfolder `own_<s>/` for every series except TE62 (all three participants, per `DONE.json`). For deposit the paths are rewritten to placeholders as in the public analyses.

Data: provider's preprocessed series (MRtrix3 denoising, topup and eddy in FSL 6.0.5.1, affine alignment to the first session); b 0 (4 volumes), 700 (30), 2000 (30) s/mm²; δ/Δ 15.2/25.2 ms per the original report; TR field 5.8 s.

| Input | Exact path | Used by |
|---|---|---|
| DWI, b-values, b-vectors | `W/<sub>/dwi/<sub>_acq-<s>_dwi.nii.gz`, `.bval`, `.bvec` | E2 (TE72, TE102, TE132), E1 (TE62 … TE132) |
| Brain mask of the paper (not the provider's `_mask`) | `M/<sub>/[own_<s>/]nodif_brain_mask.nii.gz` | E2, E1 (TE62) |
| Stored single-TE fits | `M/<sub>/[own_<s>/]f2_<s>_{NDI,ODI,FWF,FA,f2valid,extvalid}.nii.gz` | E2 (decomposition, B0, σ reference), E1 (TE62) |
| Stored warp to FMRIB58 | `M/<sub>/[own_<s>/]fa2std_warp.nii.gz` | E2 (series' own), E1 (TE62's) |
| Stored ROI tables (table «주») | `M/<sub>/[own_<s>/]roi_<s>.json` | E2 control B0 |
| TE62 mean b0 (E1 reference grid) | `M/<sub>/b0_mean.nii.gz` | E1 |
| Rigid series → TE62 matrices (analysis 62) | `Q/mte/wk/<sub>/<s>_to_ref.mat` (same values in `P/62_single_registration_multi_te/out/registration.json`) | E1 |
| COMMON voxel arrays (template index, brain, f2valid, extvalid) | `Q/mte/wk/<sub>_<s>.npz` | E1 |
| Single-TE NDI at the template voxels, noise-floor variants | `Q/nf/wk/std_<sub>_<s>.npz` (`kb_L1_NDI`, `raw_NDI`) | E1 (observed) |
| Stored observed ROI tables | `P/64_noise_floor_correction/out/roi_{kb_L1,raw}/<sub>/roi_<s>.json` | E1 control |
| Stored pooled slopes | `P/65_regions_as_surrogate_groups/out/nfcorr_results.json` (`slope_summary.kb_L1_primary`, `slope_summary.raw`) | E1 control |
| Noise levels | `P/64_noise_floor_correction/out/sigma.json` (`sigma_E2`, `s0_wm_median`) | E2 arm Q, E1 |
| Atlas and label names | `R/prereg/artifacts/atlas/JHU-ICBM-labels-1mm.nii.gz`, `JHU-labels.xml` | both |
| Template, skeleton | `F/data/standard/FMRIB58_FA_1mm.nii.gz`, `F/data/standard/FMRIB58_FA-skeleton_1mm.nii.gz` (threshold 2000) | both |
| ROI and mask code (imported read-only) | `R/decomp/remeasure/roi.py`, `rconfig.py`; `P/62_single_registration_multi_te/mte_lib.py` | both |
| Fibre directions, ODI → κ | `R/decomp/stage1/config.py` (`FIBRE_DIRS`, `odi_to_kappa`) | E2 expectation, E1 synthetic |

**Fitter (the paper's; S2.5, S4.2, `R/decomp/remeasure/fit_f2.py`).** AMICO 2.1.1 NODDI, dPar 1.7 × 10⁻³ mm²/s, dIso 3.0 × 10⁻³ mm²/s, `b0_thr` 10, default settings otherwise, kernels generated for each scheme, the series' brain mask, the provider's b-values and unit-normalized b-vectors, `BLAS_nthreads` 1, `nthreads` ≤ 2 (the stored fits used 8 threads; analysis 64 reproduced them with 4 threads at a largest difference of 0). AMICO runs only in `R/envs/reference` (`.venv/bin/python -I -B`, `unset VIRTUAL_ENV`, `PYTHONDONTWRITEBYTECODE=1`), from code in this folder; nothing in the main package imports it.

## 3. E2 (primary): semi-synthetic controlled perturbation on the fitted signals of real voxels

### 3.1 Echo times

TE 72 ms (primary; nearest to the 71 ms of the patient data), TE 102 ms (secondary; long end of the 70–100 ms range of Section 4.1 and the second site of S2.5), TE 132 ms (descriptive only; lowest SNR, strongest noise floor). The repeat series are not used.

### 3.2 Decomposition

Per participant and TE, the domain D is brain mask ∩ stored f2valid = 1 ∩ finite stored maps. For each voxel v in D:

1. Refit the original signal y_v with the paper's fitter (this also writes AMICO's `fit_dir`, n̂_v). Control B0 (3.9) requires the refit to equal the stored maps.
2. Take ν̂ = NDI, f̂ = FWF, κ̂ = 1/tan(π·ODI/2) (`config.odi_to_kappa`), n̂ = `fit_dir`.
3. Compute unit-S0 compartment signals over the 64 measurements with AMICO 2.1.1's own synthesis classes on the series' scheme, as `R/decomp/stage1/synth.py` and `rev_v18/bias_compare` do: e_in = Watson-dispersed sticks (dPar 1.7, κ̂, n̂); e_en(ν) = Watson-averaged hindered tensor with d⊥ = dPar·(1 − ν); e_iso = isotropic (dIso 3.0); b0 rows = 1.
4. ŝ_v = (1 − f̂)[ν̂·e_in + (1 − ν̂)·e_en(ν̂)] + f̂·e_iso; S0_v = ⟨ŝ_v, y_v⟩ / ⟨ŝ_v, ŝ_v⟩ over all 64 measurements; Ŝ_in = S0(1 − f̂)ν̂·e_in, Ŝ_en = S0(1 − f̂)(1 − ν̂)·e_en(ν̂), Ŝ_iso = S0·f̂·e_iso; Ŝ = Ŝ_in + Ŝ_en + Ŝ_iso; residual r_v = y_v − Ŝ.

Voxels outside D keep y_v unchanged in every arm. Voxels, not ROI-mean signals, are decomposed: the paper's ROI values are ROI means of voxel fits, and NODDI fitted to an ROI-mean signal mixes fibre orientations and is not a value the paper reports.

Diagnostics stored (not outcomes): per participant × TE, the number of voxels in D, the median and 95th percentile of ‖r_v‖/‖y_v‖ over D and over voxels that map into the ROI set, the median of S0_v divided by the mean b0, and the number of voxels with ν̂ within 10⁻⁴ of 0 or 1.

### 3.3 Perturbation grid

Each grid point is a change of relaxation rates, ΔR₂,k = 1/(m_k·T₂,k) − 1/T₂,k, at the control values of Section 3.1 (T₂,in 82.5 ms, T₂,en 52 ms). Compartment k is multiplied by a_k = exp(−TE·ΔR₂,k); a_iso = 1 (isotropic T2 unchanged) at every grid point. For mono-exponential decay the factor does not depend on the voxel's own T2. T1, proton density and diffusivities are unchanged. Δ_an = TE·ξ with ξ = ΔR₂,en − ΔR₂,in.

| Key | Class | m_in | m_en | Source of size | ξ (per ms) | Δ_an TE 72 | TE 102 | TE 132 |
|---|---|---|---|---|---|---|---|---|
| P1 D_en | diffuse | 1 | 1.0984 | Section 4.1 (9.84 %), extra-neurite only | −0.0017228 | −0.1240 | −0.1757 | −0.2274 |
| P2 D_both | diffuse | 1.0984 | 1.0984 | Section 4.1, both tissue compartments | −0.0006369 | −0.0459 | −0.0650 | −0.0841 |
| P3 D_in | diffuse | 1.0984 | 1 | Section 4.1, intra-neurite only | +0.0010859 | +0.0782 | +0.1108 | +0.1433 |
| P4 Fig1 | diffuse (illustration) | 1 | 70/52 | Section 2.2, Fig. 1 (T₂,en 52 → 70 ms) | −0.0049451 | −0.3560 | −0.5044 | −0.6527 |
| P5 L_small | lesion | 1.02 | 2.1 | S2.2 focal lesion, small end (Table S1) | −0.0098356 | −0.7082 | −1.0032 | −1.2983 |
| P6 L_large | lesion | 0.77 | 3.4 | S2.2 focal lesion, large end (Table S1) | −0.0171953 | −1.2381 | −1.7539 | −2.2698 |
| P7 H1_match | deficit-matched (descriptive) | 1 | 294/52 | Section 4.3: extra-neurite T2 of 294 ms gives −1.124 at TE 71 ms | −0.0158294 | −1.1397 | −1.6146 | −2.0895 |

At TE 71 ms these constants give −0.698 (P5), −1.221 (P6) and −1.124 (P7), the reference-B ends of Table S1 (b) and the value of Section 4.3 (control K). P4 is not a reported value but the illustration size of Section 2.2, Fig. 1 and the fitter-level design of S2.5; it stays in the diffuse class because it lies between the 9.84 % changes and the lesion sizes and is used throughout the paper; manuscript sentences therefore speak of "the sizes used in Sections 2.2 and 4.1", not of reported sizes. P7 is an implied, not a reported, T2 (5.65 times the control value) and is never in a primary cell.

### 3.4 Arms

- **R (primary):** y′_v = a_in·Ŝ_in + a_en·Ŝ_en + Ŝ_iso + r_v; baseline y_v.
- **N (secondary, descriptive):** y′_v = a_in·Ŝ_in + a_en·Ŝ_en + Ŝ_iso; baseline Ŝ (no residual).
- **Q (secondary, pre-specified; noise floor that follows the change):** baseline |Ŝ + n₁ + i·n₂|, perturbed |a_in·Ŝ_in + a_en·Ŝ_en + Ŝ_iso + n₁ + i·n₂|, with n₁, n₂ independent Gaussian (SD σ) per measurement and voxel, the same draws for the baseline and every grid point of one job (Section 8, Seeds), so the magnitude floor responds to the perturbed signal. Single-channel (Rician) noise, as the primary assumption of analysis 64. σ levels, fixed now:
  - **Q-d (from the data):** σ = `sigma_E2` of that participant and series from `P/64_noise_floor_correction/out/sigma.json` (S6.1 method: median magnitude at b ≥ 1500 s/mm² in cerebrospinal-fluid voxels divided by 1.1774). Used in the Section 5.2 sentence.
  - **Q-30 and Q-15 (stated SNR):** σ = s_ref/SNR with SNR 30 and 15, where s_ref is the median of S0_v at TE 72 ms over voxels of D with stored FA (`f2_TE72_FA`) ≥ 0.4 (the white-matter definition of analysis 64); the same σ is used at TE 72 and 102 ms of that participant (SNR defined at the first TE, as in the paper's simulations).
  - TEs 72 and 102 ms; grid points P1–P7; two independent draws per σ level (d = 0, 1). Reported value: the mean of the two draws; Monte Carlo spread: half the absolute difference between them.
  - Arm Q is reported beside arm R in every cell, classified against the band but never read, and never replaces arm R. Its noise adds to a fitted state that already carries the data's floor (Section 3.5), so the paired change measures the floor's response, not the floor's level.
- Controls K, M1, B0, Z, D2, D2-m, F, G, I and M2 (Section 3.9).

Arms R and N run for P1–P7 at TE 72, 102 and 132 ms.

### 3.5 The residual, the noise floor and what E2 takes from the data

- The real residual r_v enters the baseline and the perturbed signal of arm R once and unchanged. No noise is drawn and none is added in arm R, so the noise is not counted twice, and baseline and perturbed signals are paired.
- r_v contains the noise of the preprocessed (denoised) data, the Rician floor at the baseline signal level, the misfit of the NODDI model (including the difference between AMICO's dictionary fit and the single NODDI forward model at the fitted values) and artefacts.
- What E2 takes from the real data: the fitted states (NDI, ODI, FISO, fibre direction) of every voxel in the 27 ROI units, the scheme (b 700 and 2000 s/mm², 30 directions each, 4 b0), the residual of each voxel at its baseline level, the measured noise level (arm Q-d), and the paper's fitter and ROI pipeline. The word «realistic» is not used for E2 in any output or manuscript sentence.
- It does not give: a noise realization that responds to the change in arm R (arm Q supplies a drawn one); lesion tissue (the voxels are healthy young-adult white matter); a change confined to a lesion or a group; misfit that changes with relaxation (r_v is treated as a part without relaxation change); a test of whether NODDI or its tortuosity relation holds in tissue.
- In the synthetic check of Section 0 the frozen residual moved the ROI-mean ratio by 0.002–0.052 from the no-residual arm (SNR 15 and 30), whereas a Rician noise draw that followed the perturbed signal moved it by +0.03 to +0.24 at SNR 30 and by up to +0.86 at SNR 15 (largest for P2). Arm R therefore carries the residual's level but not the noise floor's response; ρ̄_R is always reported with ρ̄_N and ρ̄_Q, ρ̄_R − ρ̄_N is the only part of ρ̄ attributed to the real residual, and ρ̄_Q − ρ̄_N is the part attributed to a floor that follows the change at the stated σ.

### 3.6 Refit, ROI values and units of analysis

- Every signal set is fitted with the fitter of Section 2; kernels are generated once per scheme in the job's own AMICO study folder and reused.
- Each refitted NDI, ODI and FWF map is warped with the series' stored warp (`applywarp`, trilinear, to FMRIB58_FA_1mm), as in the paper. The ROI voxel set is fixed from the stored baseline and is the same in every arm: label ∩ skeleton (≥ 2000) ∩ valid mask (brain mask warped nearest-neighbour > 0.5; stored f2valid and extvalid warped trilinear ≥ 0.99; `roi.valid_mask`).
- Label value = mean NDI over those voxels (zeros included, as table «주»); unit value = mean of the label means of its labels (27 units, `roi.unit_table`); x_u = logit of the unit value with NDI kept at least 10⁻⁴ from 0 and 1 (S4.3).
- Units of analysis: the ROI measurement (participant × unit; 81 per cell) is the unit of the outcome. Voxel level (template voxels of the ROI set) is reported as distributions only.
- Non-finite refit values: in each cell a template voxel enters both ROI means only if its refit value is finite in both the baseline and the perturbed signal set, so baseline and perturbed values are always means over the same voxels; dropped voxels are counted per cell. A primary cell with more than 1 % of its ROI voxels dropped keeps its class but is named in the reading ("n % of ROI voxels not fitted"); if any primary cell drops more than 5 %, the reading is "controls failed: fit failures".
- Perturbed signals that become negative in any measurement (possible only where a_in < 1, P6) are kept as they are and counted per cell (`n_negative_meas`).

### 3.7 Outcomes

Per cell c = (grid point g, TE, arm):

- Δx_u = x_u(perturbed) − x_u(baseline); ρ_u = Δx_u / Δ_an(g, TE).
- ρ̄_p = mean of ρ_u over the 27 units (units without a value are dropped and counted); ρ̄ = mean of the three ρ̄_p.
- **Primary outcome: ρ̄ in arm R for P1–P6 at TE 72 and 102 ms (12 primary cells: 8 diffuse, 4 lesion).**
- X–Y = minimum and maximum of ρ̄ over the cells of each class (diffuse P1–P4: X_d–Y_d; lesion P5–P6: X_l–Y_l), per TE, and over all 12 cells (reported only together with the class ranges). X is printed rounded down and Y rounded up to two decimals; where a printed value would equal 0.80 or 1.25 while the unrounded value lies on the other side of that bound, three decimals are printed.
- Spread: minimum and maximum of ρ̄_p; 5th, 50th and 95th percentiles of the 81 ρ_u and their share within the band.
- Decomposition (arm R, descriptive): the pipeline-exact prediction Δ^pipe_u is the native map of Eq. (3), ν̂·a_in / (ν̂·a_in + (1 − ν̂)·a_en) (defined also at ν̂ = 0 or 1), passed through the same warp and ROI code, minus the baseline value; ρ^fit_u = Δx_u / Δ^pipe_u (fitter only) and α_u = Δ^pipe_u / Δ_an (ROI averaging and interpolation), so ρ_u = ρ^fit_u·α_u. Summaries ρ̄^fit and ᾱ as for ρ̄. All ratios named "fit" are unit-level quantities.
- Arms N and Q: ρ̄_N, ρ̄_Q-d, ρ̄_Q-30, ρ̄_Q-15 (descriptive), reported beside ρ̄ in every cell where they exist.
- Control F as a bracket: ρ̄^fit_F (Section 3.9) beside ρ̄ in every primary cell, and ρ̄/ρ̄^fit_F as the part of the departure due to the tortuosity tie.
- By residual size (descriptive): ρ̄_R − ρ̄_N within tertiles of the unit-median ‖r‖/‖y‖ (tertiles over the 81 ROI measurements of each TE).
- Descriptive: Δ logit FWF and Δ ODI per unit, with the Proposition 1 prediction for FISO, f_app = f̂ / [f̂ + (1 − f̂)(ν̂·a_in + (1 − ν̂)·a_en)], computed voxel-wise and passed through the same pipeline.
- Descriptive: Spearman correlation, over the 81 ROI measurements of each primary cell, of ρ_u with the unit's baseline NDI, ODI and FWF.
- Comparison with the prediction: per primary cell, ρ̄_N against the participants' expectation of `out/e2_expectation.json` (descriptive).
- P7 and all TE 132 ms cells: the same quantities, descriptive.

### 3.8 Agreement band and the levels at which it applies

Band: **0.80–1.25** (0.80 = 1/1.25), the convention the paper uses for fitter-level agreement with Eq. (5) (S2.5, from equivalence practice). Here it is carried over from the ratio of a between-site change (Eq. (5)) to the ratio of a shift at one condition (Eq. (4)); one convention is kept across the paper and no new margin is introduced. The band is not a statistical test: within a participant arm R has no sampling error (paired, deterministic refits), and the spread across ROIs and participants is anatomy.

| Level | Statistic | Band |
|---|---|---|
| Primary cell (P1–P6 × TE 72, 102; arm R) | ρ̄ | **applied and read**, through the class readings (Section 3.10) |
| Class (diffuse 8 cells, lesion 4 cells) | category of its cells; X–Y | **read** (primary sentences) |
| All 12 primary cells | X–Y | reported only with the class readings |
| Per TE | min–max of ρ̄ over the 6 cells of that TE | reported; not read separately |
| P7 cells; all TE 132 ms cells | ρ̄ | classified and reported; not read |
| Arms N and Q | ρ̄_N, ρ̄_Q | classified and reported; never read, never replace arm R |
| Participant | ρ̄_p | counted (how many of 3 within); not read |
| ROI measurement | ρ_u | share within reported; not read |
| Voxel | voxel ratio | not applied |
| By ROI, NDI, ODI, FWF or residual level | — | not applied (descriptive only) |
| ρ̄^fit, ᾱ, ρ̄/ρ̄^fit_F | — | not applied (descriptive) |
| Controls F, G, I, M2, D2 (Section 3.9) | as stated there | applied as controls, at the levels stated there |

A cell is "within" if 0.80 ≤ ρ̄ ≤ 1.25, "above" if ρ̄ > 1.25, "below" if ρ̄ < 0.80; a below cell with ρ̄ < 0 is also "opposite". Bounds are applied to the unrounded value.

### 3.9 Failure controls (each can fail; criterion and level fixed now)

| Control | What is done | Pass | If it fails |
|---|---|---|---|
| **K** constants | Δ_an at TE 71 ms for P5, P6, P7 | −0.698, −1.221, −1.124 to ±0.0006 | stop |
| **M1** classifier test (code, before any participant data is read) | the classification and reading functions applied to fixed inputs: ρ̄ = (−0.10, 0.00, 0.7999, 0.80, 1.00, 1.25, 1.2501) must give (below + opposite, below, below, within, within, within, above); the cell sets {12 within}, {11 within, 1 opposite}, {10 within, 1 above, 1 opposite}, {11 within, 1 above} must give (A), (C), (D), (B); the rounding rule of 3.7 applied to 0.7996 and 1.2504 must print 0.799 and 1.251 | as stated | stop |
| **B0** baseline reproduction | refit of y_v through this analysis's code | max abs difference to stored `f2_<s>_{NDI,ODI,FWF}` within the brain mask ≤ 10⁻⁶, and to the unit NDI of the stored table «주» ≤ 10⁻⁶; every participant × TE | stop |
| **Z** zero perturbation | arm R with a_in = a_en = 1 through the whole path (split, recombine, write, refit, warp, ROI). Z tests writing, refitting, warping and ROI code only; it passes even with a wrong split, which D2 tests | max over the 81 ROI measurements of abs Δx_u ≤ 10⁻⁴ at each TE (0.2 % of the smallest abs Δ_an, P2 at TE 72); voxel maximum of abs Δ NDI reported | stop |
| **D2** decomposition | refit of the noise-free model signal Ŝ (baseline of arm N) against the stored fit | for each participant × TE (9 cases), the median over the 27 units of abs [x_u(model signal) − x_u(stored)] ≤ 0.10; a detector of gross errors (κ conversion, direction frame, units, scheme), not a precision criterion (synthetic noise-free recovery: median 0.008, maximum 0.20 logit over 120 states) | stop |
| **D2-m** mutation of D2 | as D2 with n̂ rotated by 90° about an axis perpendicular to it (sub-01, TE 72) | D2 must fail (caught) | stop (D2 cannot fail) |
| **F** fraction change of known size | y_F = S0[(1 − f̂)(ν′·e_in + (1 − ν′)·e_en(ν′)) + f̂·e_iso] + r_v, ν′ = ν̂·e^δ / (ν̂·e^δ + 1 − ν̂), δ = Δ_an(g, TE), for P1–P6 at TE 72 and 102; baseline y_v. The change is consistent with NODDI including tortuosity, so the fitter should return it. For NDI, F is the counterpart of arm R in which the extra-neurite diffusivity follows the apparent fraction (it differs from that construction only in FISO) | ρ̄^fit_F (fitted over pipeline-exact δ, summarized as ρ̄) within 0.80–1.25 in all 12 cells | run completes; no reading |
| **G** planted non-relaxation change | y_G = S0[(1 − f̂)(ν̂·e_in(d∥′) + (1 − ν̂)·e_en(ν̂; d∥′)) + f̂·e_iso] + r_v with tissue d∥′ = 0.9 × 1.7 µm²/ms (extra-neurite d⊥ = d∥′(1 − ν̂)), relaxation unchanged, so Eq. (4) predicts no change; TE 72 and 102, every participant; baseline y_v; fitted and passed through the same warp and ROI code as the arms | for each participant × TE, the mean over the 27 units of Δx_u ≥ +0.04 (synthetic noise-free expectation: median +0.21, minimum +0.08 over 120 states). A path that returns the Eq. (4) translation, or reads the Δ^pipe maps in place of refits, gives 0 and fails | run completes; no reading |
| **I** common tissue scaling | arm R with a_in = a_en = 1.5, a_iso = 1, TE 72 and 102, every participant. By the full statement of Proposition 2 this equals a change of FISO to f′ = f̂ / [f̂ + 1.5(1 − f̂)] with NDI unchanged | for each participant × TE: mean over the 27 units of abs Δx_u ≤ 0.03, and mean over the 27 units of abs (ΔFWF_u − predicted ΔFWF_u) ≤ 0.01, the prediction passed through the same pipeline (synthetic noise-free: Δ logit NDI maximum 0.020, ΔFWF − prediction maximum 0.005) | run completes; no reading |
| **M2** generator mutation | arm R with a_in and a_en exchanged, TE 72, P1 and P6, all participants; ρ̄ computed with the unexchanged Δ_an(g, TE) | ρ̄ ≤ −0.50 in both cells (caught with reversed sign; synthetic expectation −0.89 to −0.96) | run completes; no reading |

Order: M1 (before any data), K, B0, Z, D2, D2-m; then F, G, I, M2 and the arms. Failures of M1, K, B0, Z, D2 or D2-m stop the run and are reported with their values. Failures of F, G, I or M2 do not stop the computation; all results are reported and the reading is "controls failed: [names]; no reading".

### 3.10 Readings (fixed words)

Categories, applied separately to the 8 diffuse cells (P1–P4) and to the 4 lesion cells (P5–P6) of arm R; they are exhaustive and mutually exclusive, and an opposite cell counts as below:

- **(A) within:** all cells of the class within.
- **(B) above:** at least one cell above and none below.
- **(C) below:** at least one cell below and none above.
- **(D) mixed:** at least one cell above and at least one below.

Any opposite cell is also named as "opposite in sign to Eq. (4)". Clauses: (A) "within the 0.80–1.25 agreement convention"; (B) "above 1.25 for [cells]; for these changes the fitter moved NDI more than Eq. (4) predicts, so d/TE overstated by up to a factor Y the relaxation difference that alone produces a fitted shift"; (C) "below 0.80 for [cells]; for these changes d/TE understated by up to a factor 1/X the relaxation difference that alone produces a fitted shift"; (D) both clauses. The class readings are the primary sentences (Section 6); the pooled X–Y over 12 cells is reported only together with them. If any control of 3.9 fails: "The calibration controls failed ([names]); no reading is given."

Attribution sentence (fixed rule): if ρ̄^fit_F lies within 0.90–1.11 in all 12 primary cells and abs(ρ̄ − ρ̄^fit_F) > 0.05 in at least 6 of them, the sentence "the departure from Eq. (4) comes mainly from NODDI's tie of the extra-neurite diffusivity to the fitted fraction (Proposition 2)" is used; otherwise only the values are given.

Qualifiers always attached: "three healthy participants, one scheme (b 700 and 2000 s/mm²), denoised data; the split uses each voxel's fitted model; the residual is kept at its baseline level".

### 3.11 Manuscript treatment (fixed now, for every reading)

E2 changes neither the pre-specified ADNI readings of Section 4.3 nor Table 1. The lesion ranges of references A and B are not rescaled in Section 4.3, and no sentence is added to Section 4.3. E2 enters the manuscript in exactly three places, (a), (b) and (d), with the wording of (b) fixed by rule (c):

**(a) Section 2 (Theory, opening paragraph), replacing the sentence** «In a fitter-level simulation with ComBat, the change of the group difference between sites was 0.99–1.26 times Eq. (5) (Supplementary Section S2.5).» (the Eq. (5) ratio stays in S2.5 and is cited in S2.7). Template, with the class clauses of 3.10:

> "In a fitter-level calibration on the fitted NODDI signals of white-matter voxels of a healthy multi-TE series, with the T2 changes of Sections 2.2 and 4.1 imposed and each voxel's fit residual kept, the ROI-averaged fitted shift of logit NDI was X_d–Y_d times the shift predicted by Eq. (4) for diffuse changes ([clause_d]) and X_l–Y_l times for lesion-sized changes ([clause_l]) (TE 72 and 102 ms; Supplementary Section S2.7)."

followed, when the attribution rule of 3.10 holds, by: "With the extra-neurite diffusivity following the apparent fraction the ratio was X_F–Y_F, so the departure comes mainly from the tie of that diffusivity to the fitted fraction (Proposition 2)."

**(b) Section 5.2, one sentence after** «At a single-channel SNR of 6 in normal-appearing white matter, simulated relaxation-only lesions reached −1.64 …». It reports, at TE 72 ms, ρ̄_R of P5 and P6 (the grid points of the two ends of reference B) beside ρ̄_Q-d of the same cells and beside the SNR-6 result. Let v_R = 1.22 × ρ̄_R(P6, TE 72) and v_Q = 1.22 × ρ̄_Q-d(P6, TE 72) (the fitted shift of the upper end of reference B, −1.22, in absolute value). Template:

> "In a calibration on the fitted signals of healthy multi-TE voxels (Supplementary Section S2.7), lesion-sized relaxation changes gave a ROI-averaged fitted shift of a_R–b_R times the shift predicted by Eq. (4) with the noise floor held at its baseline level and a_Q–b_Q times with a noise floor that followed the change at the measured noise level, against the −1.64 that relaxation-only lesions reached at a single-channel SNR of 6; [consequence clause R]; [consequence clause Q]."

with a_R–b_R the lower and higher of ρ̄_R(P5, TE 72) and ρ̄_R(P6, TE 72), a_Q–b_Q likewise for arm Q-d, and the consequence clauses fixed by rule (c).

**(c) Rule for the Section 5.2 sentence**, applied to v_R and, separately, to v_Q (deficits 1.124, Prisma Fit, and 1.135, Prisma, in absolute value):

| Value | Clause R (v_R) | Clause Q (v_Q) |
|---|---|---|
| ≥ 1.135 | "with the noise floor held at its baseline level, the fitted shift of the upper reported lesion T2 still reaches both deficits (v_R)" | "with a noise floor that followed the change, it reaches both deficits (v_Q)" |
| 1.124 to < 1.135 | "with the noise floor held at its baseline level, the fitted shift of the upper reported lesion T2 reaches the Prisma Fit deficit but not the Prisma deficit (v_R against 1.124 and 1.135)" | "with a noise floor that followed the change, it reaches the Prisma Fit deficit but not the Prisma deficit (v_Q)" |
| < 1.124 | "with the noise floor held at its baseline level, the fitted shift of the upper reported lesion T2 would fall short of the deficit (v_R against 1.124)" | "with a noise floor that followed the change, it would fall short of the deficit (v_Q against 1.124)" |

These clauses are reported in every reading category, including "controls failed" (then with the words "uncalibrated, controls failed"). Whether the abstract changes is not decided by this plan; it is left to the authors and recorded in `AMENDMENTS.md` with its date.

**(d) New Supplementary Section S2.7** with the full tables: S2.7a every cell (P1–P7 × TE 72, 102, 132 × arms R, N, Q-d, Q-30, Q-15 where run): Δ_an, ρ̄, participant range, ROI 5th–95th percentile, share within band, class; S2.7b decomposition (ρ̄^fit, ᾱ, ρ̄^fit_F, ρ̄/ρ̄^fit_F, ρ̄_R − ρ̄_N by residual tertile); S2.7c the participants' expectation of `out/e2_expectation.json` beside ρ̄_N; S2.7d controls; S2.7e lesion ranges at fitter output: each end of the lesion ranges of Section 4.1 (TE 71 ms) multiplied, separately, by ρ̄_R, ρ̄^fit_F and ρ̄_Q-d (TE 72 ms) of the grid point nearest in abs Δ_an — reference A [·(P4)·(−0.35), ·(P5)·(−0.87)], reference B [·(P5)·(−0.70), ·(P6)·(−1.22)] — whether the H1 point estimates (−1.124, −1.135) lie within each rescaled reference-B range, and the fitted shift and ρ̄ of P7 at TE 72 ms; the mapping is approximate (reference A uses young-adult reference T2; neighbouring grid points stand for the range ends; healthy-tissue states and this scheme stand for lesions and the patient scheme); S2.7f E1 (Section 4).

### 3.12 What E2 can and cannot show

E2 can show how the paper's fitter responds to a known compartmental relaxation change at the fitted states of real white-matter voxels, with their orientation dispersion, partial volume, scheme, residual and measured noise level, and how far the ROI-level shift departs from Eq. (4) for diffuse and lesion-sized changes; with arms N and Q, control F and the factors ρ^fit and α it separates the parts due to the residual, to a noise floor that follows the change, to the tortuosity treatment, to the fitter and to ROI averaging.

E2 cannot show whether NODDI or its tortuosity relation holds in tissue, since the split uses the fitted model. The split fixes the extra-neurite perpendicular diffusivity at dPar(1 − ν̂), with ν̂ the fitted NDI of the series (itself relaxation-weighted at that TE), and the imposed change leaves it there; the departure E2 measures is that of this treatment. It is the treatment in which relaxation does not alter diffusion, but it is not the true-fraction convention of S2.2, which ties the diffusivity to the relaxation-free fraction. Control F gives the ratio when the diffusivity follows the apparent fraction instead. E2 does not show the behaviour of lesion tissue, of other schemes such as the patient data's, or of other fitters; nor does it show that any observed patient difference is due to relaxation.

## 4. E1 (secondary): within-person multi-TE consistency

### 4.1 Feasibility and gate

- **Full multi-echo NODDI (voxel-wise; directions, orientation dispersion, fractions and compartmental T2 free; fractions shared across TEs): not feasible within about two days.** AMICO 2.1.1 has no multi-TE model; dmipy is not installed in `envs/reference` (it sits in the optional `ext` group), and installing it needs the authors' approval under the project rules; a directional joint fitter across eight series with different b-vectors, with its validation, would be new code.
- **Reduced version E1r: feasible in about 1–1.5 days.** It fits the shell means (b 0, 700, 2000) of the eight series jointly, with orientation dispersion and fibre direction fixed per voxel from the TE 62 ms single-TE fit. Model shell means come from AMICO's own synthesis functions on the TE62 scheme, computed once per voxel, so the joint fit has five parameters.
- **Gate:** E1r is fitted to real data only if E1-L, the TE 62 ms refit check (as B0, ≤ 10⁻⁶ against the stored TE62 maps, every participant) and its synthetic controls (4.6) pass; otherwise E1 is reported as "not run: [control]" and no real-data joint fit is computed. **Whether E1 runs does not depend on E2's controls or readings** (E1 shares with E2 only the fitter, which its own TE 62 ms check covers), and E1's reading never depends on E2. E1 starts after E2 has completed or stopped.

### 4.2 Design of E1r

- Series: TE 62, 72, 82, 92, 102, 112, 122, 132 ms (repeats excluded, as in the slope analyses of 64 and 65).
- Per series, in its native space: the noise-floor adjustment of 4.3 applied to every DWI volume; shell means of b ≤ 10 (4 volumes), b = 700 (30) and b = 2000 (30); the three maps placed in TE62 native space with the rigid matrix of analysis 62 (`flirt -applyxfm`, trilinear, reference `M/<sub>/b0_mean.nii.gz`; TE62 unchanged).
- Per TE62 voxel (brain mask ∩ stored f2valid of TE62): κ̂ and n̂ from the TE62 refit; model shell means ē_in,j, ē_iso,j and ē_en,j(ν) on a grid ν = 0.01, 0.02, …, 0.99 (linear interpolation), all from the TE62 scheme and used for all eight series (approximation: the series' b-vectors differ by eddy rotation and the rigid alignment).
- Joint model for series s (TE_s) and shell j: m_{s,j} = S0·[(1 − f)(ν·e^{−TE_s/T₂,in}·ē_in,j + (1 − ν)·e^{−TE_s/T₂,en}·ē_en,j(ν)) + f·e^{−TE_s/T₂,iso}·ē_iso,j], fitted to the 24 values by `scipy.optimize.least_squares` (trf, unweighted, signal units). Parameters S0 > 0, ν ∈ [0.001, 0.999], f ∈ [0, 0.999], T₂,in and T₂,en ∈ [20, 300] ms; T₂,iso fixed at 1000 ms (S2.2). Starts (T₂,in, T₂,en) ∈ {(80, 80), (85, 55), (100, 45)} with ν and f from the TE62 fit; the lowest cost is kept. A fit with any parameter at a bound is counted. A single S0 across series assumes the same receive scaling in every series.
- Predicted slope: for each TE_s, ν_pred(TE_s) = ν̂·e^{TE_s·ξ̂} / (ν̂·e^{TE_s·ξ̂} + 1 − ν̂) with ξ̂ = 1/T₂,en − 1/T₂,in (Eqs. 3–4, equal T1 and proton density); each map warped with TE62's warp (no premat) and sampled at the template voxels of `Q/mte/wk/<sub>_TE62.npz`; ROI values on the COMMON mask of analysis 62 (valid in all ten series; at least 10 voxels per label; 27 units) ∩ warped fit-success map ≥ 0.99; x = logit of the unit value (bounds 10⁻⁴); OLS slope over the eight TEs → β^pred_{p,u}.
- Observed slope: `kb_L1_NDI` (primary) or `raw_NDI` (sensitivity) from `Q/nf/wk/std_<sub>_<s>.npz`, the same voxels, ROI code and slope → β^obs_{p,u}.
- Sensitivities (descriptive; they never replace the reading; whether their category agrees is stated): (S-a) no noise-floor adjustment on either side (`raw`); (S-b) per-series gain free (gain of TE62 fixed at 1), so ξ comes from the change of signal shape only — the same information that moves single-TE NDI, so agreement under S-b is close to a tautology and is labelled so; (S-c) T₂,iso free in [100, 3000] ms; (S-d) the prediction passed through the fitter: for each TE_s, the noise-free directional signal of the joint-fit parameters with κ̂ and n̂ on the TE62 scheme, fitted with the paper's fitter, warped and summarized as above → β^pred,fit and R_d = Σβ^obs / Σβ^pred,fit, which removes E2's fitter ratio from R.

### 4.3 Noise-floor handling (fixed)

Primary: the primary variant of analysis 64 (`kb_L1`: Koay–Basser mean-matching inversion, one effective channel, σ = `sigma_E2` of the series), applied to each DWI volume before shell averaging, and the observed slopes of the same variant. Sensitivity S-a uses unadjusted data on both sides. Observed and predicted slopes always come from the same variant.

### 4.4 Outcomes

- **Primary:** R = Σ_p Σ_u β^obs / Σ_p Σ_u β^pred (units missing on either side dropped from both), for the `kb_L1` variant.
- R_p per participant; across the 27 units, Pearson r and the through-origin slope of β^obs on β^pred, per participant and pooled (81).
- Descriptive: per unit and pooled medians of T₂,in, T₂,en and ξ̂ of the voxels in the ROI set; the share of fits at a bound; the same for S-a to S-d; R_d of S-d.

### 4.5 Band and readings (fixed words)

The band 0.80–1.25 applies to R only; R_p is counted (how many of 3 within); units are not read.

- 0.80 ≤ R ≤ 1.25: "Within each participant, the TE slope of logit NDI from single-TE fits was R times the slope that the compartmental relaxation-rate difference of a joint fit of the same eight TEs predicts, within the 0.80–1.25 convention."
- R > 1.25: "… R times …; the single-TE slope was steeper, so d/TE computed from single-TE fits overstated the joint-fit relaxation-rate difference by a factor R."
- 0 ≤ R < 0.80: "… R times …; the single-TE slope was shallower, so d/TE computed from single-TE fits understated the joint-fit relaxation-rate difference by a factor 1/R."
- R < 0: "opposite in sign to the joint-fit relaxation-rate difference."
- Qualifiers always attached: "same signals, not an independent measurement; joint model with mono-exponential compartments, no exchange, orientation dispersion and direction from the TE 62 ms fit, isotropic T2 1000 ms and one receive scaling across series; noise-floor adjustment of S6.1; three participants; under full agreement of the joint model R is expected near the fitter ratio of E2, about 0.9 for diffuse changes in the synthetic check, not 1 (S-d gives the ratio with the fitter included)".

### 4.6 Failure controls

| Control | What is done | Pass | If it fails |
|---|---|---|---|
| **E1-L** loader | observed ROI values recomputed from `Q/nf/wk/std_*` on the COMMON voxels equal the tables `P/64_noise_floor_correction/out/roi_{kb_L1,raw}` (≤ 10⁻⁶); pooled observed slopes equal `slope_summary.kb_L1_primary` and `slope_summary.raw` of `P/65_regions_as_surrogate_groups/out/nfcorr_results.json` (≤ 10⁻⁹ against the stored values) | as stated | E1 not run |
| **E1-B** TE62 refit | as B0, TE62, every participant | ≤ 10⁻⁶ | E1 not run |
| **E1-S** synthetic recovery | cells ν ∈ {0.45, 0.60, 0.75} × ODI ∈ {0.10, 0.25} × f ∈ {0.02, 0.10} × (T₂,in, T₂,en) ∈ {(82.5, 52), (75, 60), (90, 50)} ms (ξ 0.00711, 0.00333, 0.00889 per ms), T₂,iso 1000 ms, 50 replicates per cell, fibre directions cycling over the 8 directions of `config.FIBRE_DIRS`; each participant's TE62 scheme for all eight series; S0 such that the TE62 b0 equals that participant's `s0_wm_median` (TE62); Rician noise (one channel) with σ = `sigma_E2` of each series; the same adjustment, shell means, TE62 single-TE AMICO fit for κ̂ and n̂, and joint fit | for each participant's noise setting separately (3 settings; all must pass): (i) Σξ̂/Σξ over all 36 cells × 50 replicates within 0.90–1.11; (ii) Pearson r over the 36 cell means of ξ̂ against the true ξ ≥ 0.90; (iii) the share of the 1,800 fits with any parameter at a bound ≤ 0.05 | E1 not run |
| **E1-0** zero difference | as E1-S with T₂,in = T₂,en = 70 ms (12 cells) | for each participant's noise setting separately, abs of the mean ξ̂ over the 12 cells × 50 replicates ≤ 0.0005 per ms (about 10 % of the pooled adjusted slope) | E1 not run |
| **E1-m** mutation | E1-S signals with the TE order reversed in the fitter | Σξ̂/Σξ < 0 for every participant's noise setting (caught) | E1 not run |

The tolerance 0.90–1.11 of E1-S lies inside the reading band, so that a fitter bias cannot by itself carry R across the band.

### 4.7 Circularity: what agreement would and would not mean

Both quantities come from the same signals of the same people, and the joint fit learns the compartmental T2 difference mainly from the same change of signal shape with TE that moves single-TE NDI. The difference between them is the model: fractions shared across TEs, the extra-neurite diffusivity tied to the TE-free fraction, the isotropic weighting, AMICO's dictionary fit and the single receive scaling. Under S-b the joint fit uses only the change of shape, so agreement there is close to a tautology.

Agreement would mean: in these data, single-TE NODDI fits change with TE as a joint model with fixed fractions and compartmental T2 predicts, so per millisecond of TE the shift is consistent with the compartmental relaxation-rate difference that model finds. It would not mean that these T2 are the tissue's, that the joint model is right, or that d/TE estimates a patient–control relaxation difference; and it is not independent evidence.

Disagreement would mean: single-TE fits do not follow the joint model's relaxation difference in these data, through the tortuosity tie of Proposition 2, the noise floor, misspecification (several T2 per compartment, exchange, orientation-dependent T2), registration or the fixed orientation dispersion. E1 cannot tell these apart.

If E2's arm R gives ρ̄ for P3 (the grid point with ξ > 0, the sign of the multi-TE slopes) near E1's R, the two are reported side by side, descriptively. Because E1's predicted slope applies Eq. (4) to the joint-fit ξ̂ without passing through the fitter, full agreement of the joint model would give R near the fitter ratio of E2 (about 0.9 for diffuse single-compartment changes in the synthetic check of Section 0), not 1; this is stated with every E1 reading, and S-d gives the ratio with the fitter included.

## 5. Outputs

All under this folder; every number in a later RESULTS.md and in the manuscript sentences is copied from a field below.

- `read_log.jsonl`: first line the time of the owner's approval of the read; then one line per data file opened, written before the read: `{"utc", "path", "sha256", "why"}`.
- `out/e2_expectation.json`: `{"<sub>|TE<te>": {"P<k>": {baseline_tie: {median, p05, p95}, apparent_tie: {median, p05, p95}}}}`, computed before any voxel value is opened.
- `out/e2_controls.json`: `M1 {cases, pass}`; `K {values, tol, pass}`; `B0 {by: {"<sub>|TE<te>": {max_abs_map_diff, max_abs_unit_ndi_diff}}, tol_map, tol_unit, pass}`; `Z {by, max_abs_dx_unit, max_abs_dndi_voxel, tol, pass}`; `D2 {by: {"<sub>|TE<te>": median_abs_dx}, tol, pass}`; `D2_m {median_abs_dx, caught}`; `F {cells: {"P<k>|TE<te>": {rho_fit_bar, rho_fit_p, class}}, pass}`; `G {by: {"<sub>|TE<te>": mean_dx}, threshold, pass}`; `I {by: {"<sub>|TE<te>": {mean_abs_dx, mean_abs_dfwf_minus_pred}}, pass}`; `M2 {cells: {"P1|TE72", "P6|TE72": {rho_bar}}, threshold, caught}`; `all_pass`; `stop_reason`.
- `out/e2_results.json`: `meta {plan_sha256, code_sha256, module_sha256 {roi.py, rconfig.py, mte_lib.py, config.py, synth.py}, kernel_sha256, uv_lock_sha256, amico_version, fsl_version, stored_fit_threads, started_utc, finished_utc, wall_s, peak_rss_total_mb, n_processes, threads_per_process, seeds}`; `grid {"P<k>": {m_in, m_en, dR2_in, dR2_en, xi, delta_an: {TE72, TE102, TE132}, class}}`; `decomposition {"<sub>|TE<te>": {n_domain_vox, n_boundary_vox, rel_resid_median, rel_resid_p95, rel_resid_roi_median, s0_over_b0mean_median, s_ref, sigma: {Q-d, Q-30, Q-15}}}`; `cells {"P<k>|TE<te>|<arm>": {delta_an, rho_bar, rho_p, rho_u, dx_u, rho_u_p05, rho_u_p50, rho_u_p95, share_u_in_band, rho_fit_bar, alpha_bar, dlogit_fwf_bar, dlogit_fwf_pred_bar, dodi_bar, spearman_rho_u_vs {ndi, odi, fwf}, n_dropped_roi_vox, share_dropped, n_negative_meas, class, mc_halfdiff (arm Q)}}` with `<arm>` ∈ {R, N, Q-d, Q-30, Q-15}; `residual_tertiles {"P<k>|TE<te>": [three values of rho_R − rho_N]}`; `classes {diffuse: {category, X, Y, cells_above, cells_below, cells_opposite}, lesion: {…}}`; `pooled {X, Y}`; `by_te {TE72: [X, Y], TE102: [X, Y]}`; `attribution_rule {holds, n_cells_differ}`; `reading`; `manuscript {section2: {X_d, Y_d, X_l, Y_l, clause_d, clause_l, X_F, Y_F, attribution}, section5_2: {a_R, b_R, a_Q, b_Q, v_R, v_Q, clause_R, clause_Q}}`; `s2_7e {refA {R, F, Q-d}, refB {R, F, Q-d}, h1_within_refB {R, F, Q-d}, p7_te72_fitted_shift, p7_te72_rho_bar}`.
- `out/e1_synthetic.json`: `{cells: {…: {xi_true, xi_hat_mean, xi_hat_sd, n_at_bound}}, by_participant_noise {"<sub>": {pooled_ratio, pearson, share_at_bound, zero_mean_xi_hat, mutation_ratio}}, pass}`.
- `out/e1_results.json` (only if the gate passes): `meta`; `loader {max_abs_unit_diff, pooled_slope_diff, pass}`; `te62_refit {max_abs_diff, pass}`; `voxels {"<sub>": {n_fit, n_at_bound, share_at_bound}}`; `slopes {"<variant>": {"<sub>": {"<unit>": {obs, pred}}}}`; `primary {R, R_p, pearson_p, pearson_pooled, origin_slope_p, origin_slope_pooled, class, reading}`; `t2 {"<sub>": {"<unit>": {t2_in_median, t2_en_median, xi_median}}, pooled}`; `sensitivity {S_a, S_b, S_c, S_d: {R, R_p, class}}`.
- `out/runtime.json`; `pilot.log`; `work/mem.log` (memory watcher).

## 6. Sentence templates for the manuscript (filled only from the JSON fields; no other wording)

E2: Section 2 and Section 5.2 as fixed in 3.11 (a)–(c); Supplementary S2.7 as in 3.11 (d), with this opening and limits sentence:

- "Compartmental T2 changes of the sizes used in Sections 2.2 and 4.1 were imposed on each voxel's fitted NODDI components in the multi-TE series of three healthy participants, with the fit residual kept unchanged, and the signals were fitted again with the same AMICO settings."
- "Without the residual the ratio was X_N–Y_N, with a noise floor that followed the change it was X_Q–Y_Q, with the extra-neurite diffusivity following the apparent fraction X_F–Y_F, and averaging within ROIs contributed a factor of α_min–α_max."
- "The split uses each voxel's fitted model and keeps its residual unchanged, so this calibrates the fitter's response to relaxation at the fitted states of healthy voxels; it does not show how tissue responds, and the tissue was healthy."

E1 (S2.7f; a main-text sentence in Section 4.5 is optional, decided before RESULTS.md is written and recorded in `AMENDMENTS.md`):

- "Within each participant, a joint fit of the eight TEs with fractions shared across TEs and the diffusivities of Section 3.4 gave R₂,en − R₂,in of q per ms (median over ROIs), and the TE slope of logit NDI from the single-TE fits, after the noise-floor adjustment of Supplementary Section S6.1, was R times the slope this difference predicts (participants R₁–R₃) [within / above / below] the 0.80–1.25 convention; with the fitter included in the prediction the ratio was R_d."
- "Both come from the same signals, so this shows whether single-TE fits follow the compartmental relaxation of a joint model of the same data; it does not measure tissue T2 independently."
- If not run: "A reduced joint multi-TE fit [did not pass control …] (Supplementary Section S2.7), so the within-person comparison is not reported."

Wording rules for all templates: no claim of being new or first; not "realistic", "observed shift" (for E2), "validated", "confirmed", "in tissue", "d/TE is accurate"; methods "fit", "split", "impose", "keep", "adjust" — never "remove", "restore", "harmonize" or "correct" for what a method does to data.

## 7. Limitations stated in advance

1. The split uses the fitted NODDI model; E2 calibrates the fitter at fitted states, not the model in tissue, and inherits the tortuosity treatment of Section 3.12.
2. The residual is frozen in arm R: no new noise, a floor fixed at the baseline signal level, and misfit without relaxation change. Part of the floor is not in the residual but in the fitted state (the floor raises ν̂), and that part is scaled with the compartments it inflated. Arm Q draws a floor that follows the change at stated σ levels, but its noise adds to a state that already carries the data's floor; TE 132 ms cells, where the floor is strongest, stay descriptive. Arm N shows the case without residual.
3. Relaxation changes are applied uniformly to all brain voxels, tissue compartments only (isotropic T2, T1, proton density and diffusivities unchanged; their sizes are in S2.6).
4. Three healthy participants, one scanner, one scheme (b 700 and 2000 s/mm², 30 directions per shell), provider-denoised data. The patient data used another scheme; the ratios are specific to this scheme and fitter.
5. Lesion-sized changes are imposed on healthy-tissue voxels; lesions have other fractions, dispersion and partial volume, so lesion-sized ratios describe lesion-sized relaxation changes at healthy states.
6. TE 72 ms stands for the patient data's 71 ms; the measured σ of arm Q-d is that of this series, not of the patient data (whose SNR the paper does not know, S9.5).
7. ROI values are logits of ROI means (S4.3), so part of the departure from Eq. (4) is ROI averaging; α separates it.
8. E1 uses the same data as the single-TE fits (Section 4.7), fixes orientation dispersion and direction from one TE, fixes the isotropic T2, assumes one receive scaling across series, approximates every series' shell means with the TE62 scheme, and depends on the noise-floor adjustment (one effective channel, one σ per series) and on registration (the self-registration check of S6.2 left one participant unverified).
9. All results are exploratory; nothing here changes a pre-specified result.

## 8. Execution

- **Data reading.** No participant file is opened before the owner's approval in chat; its time is the first line of `read_log.jsonl`. M1 and the code tests run before that.
- **Compute limits.** CPU only (`CUDA_VISIBLE_DEVICES=`); at most 8 processes; `nice -n 10`; `OMP_NUM_THREADS`, `MKL_NUM_THREADS` and `OPENBLAS_NUM_THREADS` ≤ 2 per process (AMICO `nthreads` ≤ 2, `BLAS_nthreads` 1; FSL single-threaded); total memory below 40 GB; process pools with `maxtasksperchild=1` (`max_tasks_per_child=1`); no `/dev/shm`. A memory watcher (`work/mem.log`, every 30 s) records the summed RSS of the run's processes and stops the pool above 40 GB; RSS is checked once after start. `free -g` and `df -h` of this folder are recorded before the full run.
- **Folders and disk.** Each job has its own AMICO study folder under `work/<job>/`, so parallel jobs never share kernels or result folders. Each DWI written for a fit (about 87 MB) is deleted right after the fit; `work/` is deleted after the run except logs.
- **Environment.** `unset VIRTUAL_ENV; PYTHONDONTWRITEBYTECODE=1 nice -n 10 <repo>/envs/reference/.venv/bin/python -I -B <script>`; repository modules imported read-only by explicit path; sha256 of `uv.lock`, of the imported modules and of the kernel files recorded in `meta`.
- **Seeds.** One seed per job, derived from 20261211 by a fixed rule: `np.random.default_rng([20261211, e, p, t, l, d])` with e the experiment code (1 = E2 arm Q, 2 = E1-S and E1-m, 3 = E1-0), p the participant index (1–3), t the TE in ms (0 for E1), l the σ level (0 = Q-d or `sigma_E2`, 1 = SNR 30, 2 = SNR 15) and d the draw (0, 1; 0 for E1). Within a job the draws are taken in a fixed order: for arm Q, n₁ for all domain voxels in C order of the native volume × 64 measurements, then n₂ in the same order; for E1, cells in the order of 4.6 (ν, ODI, f, T2 pair), then replicates, then series, then n₁ before n₂. E2 arms R and N and all its other controls have no random draws. The seed lists are stored in `meta.seeds`.
- **Pilot.** After the plan is fixed and the read approved: sub-01, TE 72, the expectation step, controls K, B0, Z and one grid point (arms R, N and one Q-d draw), timed with `/usr/bin/time -v` into `pilot.log`. The values of K, B0 and Z are control values and are read; the pilot's arm outputs are deleted unread. The full run starts only if the pilot extrapolates to less than 6 h and less than 40 GB.
- **Run-time estimate.** E2: expectation step about 1 min per participant × TE; per participant × TE, split about 4 min plus about 3 min for the G attenuations; about 30 refits for arms R, N and controls at TE 72 and 102 (about 20 refits at TE 132), each about 20 s (AMICO about 10 s at 2 threads, writing 3 s, three warps 7 s); arm Q 48 refits per participant at each of TE 72 and 102 (3 σ levels × 2 draws × 8 signal sets). In total about 4.2 process-hours, about 50–70 min of wall time with 4–6 processes of 2 threads; at most 3 GB per process. E1: preparation about 10 min; synthetic controls about 10 min; model shell means about 6 min per participant; joint fits about 45 process-minutes per participant and variant (four variants), plus S-d (8 refits per participant); about 1–1.25 h of wall time with 8 processes. **Total about 2–2.5 h of wall time**, plus about 1 day of implementation for E2 and 1–1.5 days for E1r.
- **Order.** M1 and code tests → owner's approval → E2 expectation → K, B0, Z, D2, D2-m → F, G, I, M2, arms R, N, Q → summary → RESULTS. Then E1-L, E1-B, E1-S, E1-0, E1-m → E1 real data if its gate passes, independent of E2's outcome.
- **Code.** In `code/` (E2 library, run, summary; E1 preparation, synthetic control, fit, summary; tests of the band classification and rounding (M1) and of the decomposition on a synthetic voxel that must fail for a wrong compartment assignment). Outputs in `out/*.json`; RESULTS.md written from them.

## 9. Open items

1. The owner's approval of the read (Section 8, Data reading).
2. The repository's external-data access log (`R/prereg/artifacts/decomp/external_data_access_log.json`) is written by the repository pipeline; this analysis writes only its own `read_log.jsonl`. Whether an entry is needed is left to the authors.
3. Any change to the abstract is left to the authors (3.11 (c)).
4. Resolved: E1 runs regardless of E2 (Section 4.1, Gate).

## 10. Review handling (`REVIEW_plan.md`)

| Item | Handling | Reason or place |
|---|---|---|
| MF-1 predictions, «realistic» | accepted | Section 1 (synthetic expectations, marked as not the participants' scheme; participants' expectation computed first), 3.5 |
| MF-2 wording | accepted, merged with the controller's placement | 3.11 (a), 6: "ROI-averaged fitted shift", "shift predicted by Eq. (4)"; no «realistic», «observed shift» |
| MF-3 exhaustive categories | accepted | 3.10; class readings are primary |
| MF-4 rounding | accepted | 3.7; tested in M1 |
| MF-5 non-finite voxels, negative signals | accepted | 3.6 |
| MF-6a M1 as classifier test | accepted | 3.9 (also tests rounding) |
| MF-6b M2 threshold | accepted | 3.9 |
| MF-6c control G | accepted | 3.9 |
| MF-6d D2 per participant × TE | accepted | 3.9 |
| MF-6e F renamed ρ^fit and reread as bracket | accepted | 3.7, 3.9, 3.10 (attribution rule fixed) |
| MF-7 tortuosity description | accepted | 3.12, 7.1 |
| MF-8 lesion-range rescaling | changed | per the controller's decision: no rescaling in Section 4.3; the reviewer's computation kept in S2.7e with ρ̄_R, ρ̄^fit_F and ρ̄_Q-d; the 5.2 sentence follows 3.11 (b)–(c), with the rule on 1.22 × ρ̄_R(P6) rather than on rescaled ranges |
| MF-9 P3 has ξ > 0; E1 expectation | accepted | 4.5, 4.7 |
| MF-10 E1 gate levels | accepted | 4.6 |
| MF-11 E1 independent of E2 | accepted | 4.1 (controller's decision 1) |
| MF-12 seeds | accepted, extended | 8: one seed per job by a fixed rule, covering arm Q as well |
| MF-13 reviewer's check in Section 0 | accepted | 0 |
| MF-14 floor in the fitted state | accepted, updated | 7.2 now also names arm Q |
| SF-1 noise arm | accepted as arm Q | 3.4 (controller's decision 3; σ from the data and at SNR 30 and 15) |
| SF-2 control I | accepted | 3.9 |
| SF-3 pilot reads control values; stored fit threads | accepted | 8, `meta.stored_fit_threads`, 2 |
| SF-4 study folders, disk | accepted | 8 |
| SF-5 per-TE row, band transfer | accepted | 3.8 |
| SF-6 S-d; S-b tautology | accepted | 4.2, 4.7 |
| SF-7 by residual tertile | accepted | 3.7 |
| SF-8 hashes in meta | accepted | 5, 8 |
| SF-9 approval time | accepted | header, 5, 8 |
| SF-10 boundary voxels | changed | Δ^pipe and F now use the odds form of Eq. (3), defined at ν̂ = 0 or 1, so all arms treat the same voxels; boundary voxels are still counted |
| SF-11 P4 | kept in the diffuse class | reason in 3.3; manuscript wording "sizes used in Sections 2.2 and 4.1" |
| Controller: «without a noise floor» example wording | changed | arm R keeps the floor at its baseline level, so the clause reads "with the noise floor held at its baseline level"; arm Q supplies the "followed the change" case |
