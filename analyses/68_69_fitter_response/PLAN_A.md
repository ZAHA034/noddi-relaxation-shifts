# PLAN A — reference B at fitter output: what multi-echo NODDI estimation returns for known compartmental T2

Grade: **exploratory, fixed before computation.** Draft 1, 2026-12-15 17:15 KST (sha256 98757370…). Revised after the in-project plan review (`REVIEW_plan.md`, not an outside review); the disposition of each finding is in Section 9. The plan is fixed by sha256 (`PLAN_A.sha256`, UTC time) before any outcome is computed. Later changes go to `AMENDMENTS.md` only, with time and reason. Nothing here changes a pre-specified result of the paper: the ADNI readings of Section 4.3, Table 1 and Table S1 (b) stay as printed.

Owner's approval of the read (chat, 2026-12-15, before 17:00:56 KST): [message quoted in Korean in the working record; not copied here]. It was given after the controller proposed this check on the healthy multi-TE data, and it is the first line of `read_log.jsonl`.

## 0. What was seen before this plan

- **Manuscript and supplement v51.** Sections 2.1–2.3, 3.1, 4.1, 4.3, 5.2; S2.2, S2.7, Table S1 (b), (d), (i).
- **Reference B as the paper builds it** (main 4.1; Table S1 (b)). Each reported lesion pair (T2in, T2en) is inserted into Eq. (4) against the control values (82.5, 52) ms:
  - The lesion values are absolute: the five lesions of Lampinen et al. 2019 (Table 4), (63, 173), (67, 137), (70, 123), (84, 110) and (83, 169) ms, and the mean of five elderly participants of Lampinen et al. 2020 (Table 3), (71, 149) ms. They are as coded in `rev_v17q/lesion_pred/lesion_pred.py` (sha256 f45eddaf…), `L19_LESIONS` and `L20_LESION`.
  - Shift at TE 71: s = 71·[(1/T2en,L − 1/T2in,L) − (1/x_en − 1/x_in)].
  - The controller recomputed the printed values with this formula. Five lesions: −0.7046 to −1.2214 (printed −0.70, −1.22). Mean: −1.0283 (−1.03). With the control extra-neurite T2 9.84 % longer: −0.5822 to −1.0990 (−0.58, −1.10). With both compartments longer: −0.6593 to −1.1761 (−0.66, −1.18).
  - The focal-lesion multipliers of S2.2 belong to the S3/S4 simulations (ratios to 82 and 51.25 ms), not to reference B.
- **`calib_2026-12-11/`** (PLAN, AMENDMENTS, RESULTS_E2, sealed `e2_results.json` and `e2_controls.json`, code `code/e2/`).
  - Values used below: E2 ρ̄ of P6 at TE 72 ms, arm R 0.6693 and arm Q-d 0.7169.
  - Unit-level fitter-only ratios ρ̄^fit at TE 72 and 102: arm N 0.796–0.874 (diffuse) and 0.686–0.771 (lesion); arm R 0.738–0.817 and 0.678–0.758.
  - Boundary voxels (ν̂ within 1e-4 of 0 or 1): 6–13 % of the domain.
  - No participant data was opened for this plan.
- **Gong et al. 2020** (NeuroImage 217, 116906), author copy, full text (`review_v51_2026-12-15/CONTROLLER_CHECK.md`; extracted text in the controller's scratch).
  - Protocol: 3T Prisma; TE 68, 78, 88, 98, 108, 118, 132 ms; TR 4000 ms; 3 b0 and b 1000, 2000, 3000 s/mm² × 30 directions; δ/Δ 17.1/32.5 ms fixed. Processing: MP-PCA per TE, topup/eddy, NODDI MATLAB toolbox per TE, rigid alignment.
  - Estimation:
    - f0in and ΔR2 = 1/T2en − 1/T2in by non-linear least squares of their Eq. [6] on NDI(TE) over the 7 TEs: one random start, 0 ≤ f0in ≤ 1, −0.03 ≤ ΔR2 ≤ 0.03 ms⁻¹ ("determined by assuming 28 ≤ T2en, T2in ≤ 200 ms"), interior trust region, tolerances 1e-10, at most 1000 iterations.
    - T2in by linear least squares of their Eq. [12], ln[S(b=0, TE)·fin(TE)·(1 − fiso(TE))] = −TE/T2in + ln S0in.
    - T2en from T2in and ΔR2.
  - White-matter means: T2in 82 ± 18 and 83 ± 17 ms; T2en 51 ± 17 and 53 ± 17 ms (two participants). Mean white-matter NDI rose from 0.60 at TE 68 to 0.71 at TE 132 ms.
  - Simulations, run with their modified toolbox: f0in 0.5, T2in 90, T2en 60 ms, κ 2.5, θ 1, φ 2, Di 1.7e-3, Diso 3e-3 mm²/s, T2iso 1000 ms, f0iso 0, 0.1 and 0.5. Rician noise with S(b=0, TE 98)/σ = 50 for the pure white-matter voxel; 1000 realizations. Table 1 gives T2in 91.035 ± 1.668, 90.579 ± 1.972 and 90.697 ± 1.982 ms, and T2en 57.564 ± 3.744, 59.884 ± 5.948 and 59.160 ± 5.851 ms.

## 1. Question and predictions

**Q-A.** Apply Gong et al.'s two-step estimation to single-TE NODDI fits (the paper's AMICO fitter) of series with known compartmental T2. How do the recovered white-matter values of ΔR2, T2in and T2en compare with the planted ones? Which planted control values (x_in, x_en) give recovered values equal to the printed 82.5 and 52 ms? With those controls, where does reference B lie relative to the hyperintensity deficits (−1.124, −1.135)?

Why it matters: reference B's controls are Gong et al.'s printed means, and their ΔR2 is read from the TE slope of *fitted* NDI. S2.7 shows that AMICO's fitted shift departs from Eq. (4), and that the departure depends on how the extra-neurite diffusivity is set (S2.7, Table S1 (i)). If the same response enters the TE slope, the printed T2 are not the planted ones.

**Predictions (before any run).**
- With the diffusivity tied to the fitted fraction (convention T72, Section 3.3), E2's voxel-level ratio ρ̄^fit ≈ 0.7–0.87 predicts a recovered ΔR2 below the planted one. Recovered T2en would then be longer than planted, so the planted control reproducing 52 ms would be shorter than 52 ms, and reference B would extend beyond −1.22.
- With the relaxation-free fraction (convention T0), S2.7's ratios near 1 predict a smaller departure.
- A noise floor raises NDI more at long TE (Gong et al.), which raises the recovered ΔR2. At SNR 50 the direction may reverse.
- T2in from Eq. [12] is exact in the signal model (control X) but inherits any fitter departure in NDI and FISO.
- The combined direction is not predicted.

## 2. Data, inputs and fitter (read-only; every data file opened is logged before it is opened)

Same sources and helpers as E2 (`calib_2026-12-11/PLAN.md` Section 2; `code/e2/e2_jobs.real_src`, `e2_lib`), TE 72 ms series only, participants sub-01, sub-02, sub-03:
- From the provider's TE 72 series: the DWI, bval and bvec.
- The paper's brain mask.
- The stored single-TE fits `f2_TE72_{NDI,ODI,FWF,FA,f2valid}`.
- `sigma_E2` of TE72 from `64_noise_floor_correction/out/sigma.json`.
- Fitter: AMICO 2.1.1 NODDI with the paper's settings (dPar 1.7e-3, dIso 3.0e-3 mm²/s, b0_thr 10, kernels per scheme, `BLAS_nthreads` 1, `nthreads` 2), in `dmri_cov/envs/reference/.venv`. It is a stand-in for the NODDI MATLAB toolbox. The anchor of Section 3.5 compares it with Gong et al.'s own simulation.
- Lesion values for reference B are read from `rev_v17q/lesion_pred/lesion_pred.py` (constants only; sha256 checked against f45eddaf…).
- No other participant file and no ADNI file of any kind is opened. Nothing under `<adni-processing-folder>`, `data/adni_tools`, `data/adni_pending` or `public_repo_*/analyses/adni_*` is read.

## 3. Method

### 3.1 Voxels and base states
- Domain D as in E2 3.2: brain mask ∩ stored f2valid = 1 ∩ finite stored maps.
- White-matter set V = D ∩ stored FA ≥ 0.4, the white-matter definition of analysis 64.
- **Analysis set V′ = V ∩ {0.01 ≤ ν̂ ≤ 0.99}.** Exclusions are counted per participant. A descriptive set V′₀.₂ uses FA ≥ 0.2.
- Each voxel of D is refitted once at TE 72. This gives AMICO's fibre direction n̂ and the B0 control.
- The base state of a voxel of V′ is (ν̂, κ̂, f̂, n̂, S0) with its residual r, as in E2 3.2 (`e2_lib.split`, `parts`).

### 3.2 Schemes
- **W** (the participants' own TE 72 scheme): 4 b0, 30 × b 700, 30 × b 2000.
- **G** (Gong-like): 3 b0, then b 1000, 2000 and 3000 s/mm² with 30 directions each.
  - b 1000 and b 3000 take the participant's 30 b = 700 directions; b 2000 takes its 30 b = 2000 directions. The choice is deterministic and gives 60 unique directions; Gong et al.'s directions are not known.
  - δ/Δ do not enter, since all NODDI compartments are Gaussian.

### 3.3 Planted relaxation, TEs and the extra-neurite diffusivity
TEs: TE_k ∈ {68, 78, 88, 98, 108, 118, 132} ms.

Decay of compartment c relative to the base at TE 72: a_c(TE_k) = exp(−(TE_k − 72)/T2c*), c ∈ {in, en}; a_iso(TE_k) = exp(−(TE_k − 72)/1000). ΔR2* = 1/T2en* − 1/T2in*. The base state is the voxel's state at TE 72.

Truth grid:
- Primary: 12 points, T2in* ∈ {70, 82.5, 95} × T2en* ∈ {40, 46, 52, 60} ms.
- Descriptive: (90, 60).

Signal on scheme X ∈ {G, W}: S0[(1 − f̂)(ν̂·a_in·e_in + (1 − ν̂)·a_en·e_en(d⊥)) + f̂·a_iso·e_iso]. Three conventions set the extra-neurite perpendicular diffusivity d⊥ (S2.2's three tortuosity conventions):
- **T72 (fitted fraction at TE 72):** d⊥ = dPar(1 − ν̂) at every TE (E2's setting).
- **T0 (relaxation-free fraction):** d⊥ = dPar(1 − ν0) at every TE, ν0 = expit(logit ν̂ − 72·ΔR2*). Under T0 the base signal at TE 72 differs from the fitted state.
- **Tapp (following the apparent fraction):** at TE_k, d⊥ = dPar(1 − ν_k), ν_k = expit(logit ν̂ + (TE_k − 72)·ΔR2*).

Which of these holds in tissue is not known (S2.7). T72 and T0 are primary and are read separately. Tapp is descriptive.

### 3.4 Arms
Rician noise is |signal + n₁ + i·n₂|, with n₁, n₂ ~ N(0, σ²) independent per measurement and voxel. σ_G is set per participant as the median over V′ of the noise-free **tissue-only** b0 at TE 98 ms for the truth point (82.5, 52) under T72, S0(1 − f̂)(ν̂·a_in + (1 − ν̂)·a_en), divided by the SNR. The same σ_G is used for all truth points, conventions and TEs.

| Arm | Scheme | Noise | Conventions | Draws | Status |
|---|---|---|---|---|---|
| G-50 | G | Rician, SNR 50 (Gong et al.'s level) | T72, T0 | 2 | **primary** |
| G-N | G | none | T72, T0, Tapp | 1 | secondary |
| G-100 | G | Rician, SNR 100 (proxy for denoised data) | T72 | 1 | secondary |
| W-N | W | none | T72 | 1 | secondary |
| W-Q | W | Rician, σ = `sigma_E2` of the participant's TE 72 series | T72 | 1 | secondary |

Noise-free arms at TE 72 under T72 give the same signal at every truth point; they are fitted once per participant.

### 3.5 Anchor: Gong et al.'s own simulation (descriptive)
- Synthetic voxels with Gong et al.'s parameters (Section 0) are built on scheme G of sub-01, under conventions T0 (d⊥ from f0in) and Tapp.
- Each of the three f0iso configurations gets 1000 Rician realizations at their SNR definition.
- Each set is fitted with the fitter of Section 2 and estimated with Section 3.7.
- Reported: mean and SD of T2in and T2en against their Table 1.
- This tests whether AMICO stands in for their toolbox on their own simulation. It does not enter the readings.

### 3.6 Fits
Every signal set (arm × convention × truth point × draw × TE) is fitted with the fitter of Section 2 on its scheme, over V′ only. Kernels are generated once per scheme in the job's own AMICO folder and reused. Output per voxel: NDI, ODI, FWF.

### 3.7 Multi-echo estimation (Gong et al. 2020, Sections 2.2–2.3 and 3.2.3), per voxel
1. **ΔR2 and f0in:** non-linear least squares of NDI(TE_k) = f0·e^{TE_k·Δ} / (f0·e^{TE_k·Δ} + 1 − f0) over the 7 TEs.
   - Parameters f0 ∈ [0, 1], Δ ∈ [−0.03, 0.03] ms⁻¹; one start drawn uniformly within the bounds (seeded, Section 7).
   - Reference implementation: `scipy.optimize.least_squares(method="trf", bounds, xtol=ftol=gtol=1e-10, max_nfev=1000)`.
   - A vectorized implementation may replace it only if control NLS-eq passes.
2. **T2in:** ordinary least squares of ln[S_b0(TE_k)·NDI_k·(1 − FWF_k)] on TE_k; the slope is −1/T2in. S_b0(TE_k) is the mean of the b0 measurements of the set fitted at TE_k.
3. **T2en** = 1/(1/T2in + Δ).
4. **Validity.** A voxel is invalid in a cell if any of the following holds; invalid voxels are counted per cell:
   - its fitted NDI is outside (0.001, 0.999) at any TE;
   - any Eq. [12] argument is non-positive;
   - the NLS did not converge (status ≤ 0);
   - T2in or T2en is not finite or not in (0, 1000] ms.
5. Secondary (descriptive): Δ by ordinary least squares of logit NDI on TE (their Eq. [8]).

### 3.8 Outcomes
Per participant × arm × convention × truth point × draw, over valid voxels of V′: mean, median and SD of Δ̂, T2in_hat and T2en_hat; the count invalid. Draws are averaged; the Monte Carlo spread is half the absolute difference of the two draws. The pooled value is the mean of the three participants' values.
- **Summaries.** Primary: means over valid voxels, as Gong et al. report means. Fixed sensitivities: medians, and means within the window [28, 200] ms that Gong et al. assumed for their bounds.
- **Recovery ratios** at (82.5, 52): r_Δ = Δ̂/ΔR2*, r_in = T2in_hat/T2in*, r_en = T2en_hat/T2en*.
- **Voxel-state check** (descriptive): mean fitted NDI over V′ at TE 68 and 132 in G-N (T72 and T0) at (82.5, 52), against Gong et al.'s 0.60 and 0.71.
- **Map** F_{a,c}: (T2in*, T2en*) → (summary T2in_hat, summary T2en_hat) over the 12 grid points, pooled and per participant.

### 3.9 Inversion and confirmation
- **Surrogate.** For each arm, convention and summary, fit each output of F_{a,c} with a full quadratic in (T2in*, T2en*) over the 12 grid points (6 coefficients, least squares). Report the residual RMS. The surrogate is "adequate" if RMS ≤ max(0.25 ms, Monte Carlo spread).
- **Solve.** Solve F(x) = (82.5, 52) with `scipy.optimize.least_squares`, starting at (82.5, 52), bounded to [55, 110] × [30, 75] ms.
  - "Inside" if the solution lies in [70, 95] × [40, 60], otherwise "outside the grid (extrapolated)".
  - "Not reached" if no solution is within 0.5 ms of the target in both outputs.
  - Solved pooled, per participant, and for the targets (82, 51) and (83, 53).
- **Confirmation (G-50, T72 and T0, primary summary).** At the pooled solution x*, generate and fit the series (2 draws × 3 participants × 7 TEs = 42 fits per convention). The pooled recovered means must lie within 0.5 ms of (82.5, 52); otherwise the inversion is "not confirmed".

### 3.10 Consequences (signal model, TE 71 ms; Eq. (4) and Eq. (6) as in the main text)
- **Primary (the paper's construction, lesion values absolute):** B(x) = {s_j(x)} over the five 2019 lesions j, with s_j(x) = 71·[(1/T2en,j − 1/T2in,j) − (1/x_en − 1/x_in)].
  - Ends: B_near(x) = max_j s_j and B_far(x) = min_j s_j.
  - Also the 2020 mean lesion, and B with the normal-appearing T2 9.84 % longer (extra-neurite only and both), as in Table S1 (b).
- **Category against the deficits** −1.124 and −1.135:
  - "reaches", if B_far(x) ≤ −1.135;
  - "beyond", if B_far(x) > −1.124;
  - "between", otherwise (B reaches one estimate and not the other).
- **Descriptive (multipliers fixed):** dR2(m, x) = 1/(m·x) − 1/x with E2's P5 (1.02, 2.1) and P6 (0.77, 3.4); s = 71·[dR2(m_en, x_en) − dR2(m_in, x_in)].
- **Descriptive fitted far end, as in main 5.2:** |B_far(x)| × 0.6693 (E2 `P6|TE72|R`) and × 0.7169 (`P6|TE72|Q-d`), against 1.124. These ρ̄ were measured at the printed P6 size, so the product is an approximation and is labelled so.
- **Descriptive, Eq. (6):** the intra-neurite relaxation factor exp(−71·(1/T2in,j − 1/x_in)) for the lesion of B_far, printed against inverted control.

### 3.11 Readings (fixed words; arm G-50, primary summary, pooled inversion, read separately for T72 and T0)
For convention c:

"Under AMICO fits of healthy young-adult voxel states with the extra-neurite diffusivity set from [the fitted fraction | the relaxation-free fraction], Gong et al.'s estimation at their scheme, TEs and SNR returned 82.5 and 52 ms for planted intra- and extra-neurite T2 of [x_in] and [x_en] ms (participants [ranges]); reference B would then span [B_near] to [B_far], and the hyperintensity deficits (−1.124, −1.135) would [lie within it | lie beyond it | lie at its edge, within for one scanner and beyond for the other]."

- **Category rule.** A category stands only if the three participants' inversions give the same category. Otherwise the clause reads "the category was participant-dependent ([categories])".
- **Flags.** "Outside the grid", "not reached", "not confirmed" or "surrogate inadequate" are stated in the sentence. "Not reached" and "not confirmed" replace the category with "no category".
- **Joint clause:**
  - if the categories of T72 and T0 differ: "the category depends on the tortuosity setting";
  - if any secondary arm differs from G-50 in category: "and on the noise level and scheme ([arms])";
  - if the median or [28, 200] summaries differ: "and on the summary statistic ([summaries])".
- **Anchor clause, always:** "On Gong et al.'s own simulated voxel, AMICO with their estimation returned [T2in ± SD] and [T2en ± SD] ms against their 91.0 ± 1.7 and 57.6 ± 3.7 ms."
- **Control failure.** If any stop control of 3.12 fails: "The controls failed ([names]); no reading."

### 3.12 Failure controls (each can fail; criteria fixed now)
| Control | What | Pass | If it fails |
|---|---|---|---|
| **C0** | The calib folder is made read-only (`chmod -R a-w`, previous modes recorded) for the run, and its manifest (relative path, size, sha256) is taken before and after. E2 path constants are redirected in a shim imported by every worker (Pool initializer). The redirected constants include OUT, WORK, READ_LOG, SEALED, GATE_FILE, DISK_LOG, SYNTH_SRC, test_results and per-source `work`/`read_log`. A code test checks the paths inside a spawned worker. | Manifest identical; no write error. | Stop; report. Modes are restored after the run. |
| **K** | With controls (82.5, 52), the lesion values of 3.10 give the printed values of Table S1 (b) (−0.70, −1.22, −1.03; −0.58, −1.10; −0.66, −1.18). The multiplier construction gives −0.698 and −1.221. | Within ±0.005 (print rounding), and ±0.0006 for the multipliers. | Stop. |
| **B0** | TE 72 refit of the measured signal through this code vs stored `f2_TE72_{NDI,ODI,FWF}` within the brain mask. | Max abs difference ≤ 1e-6, each participant. | Stop. |
| **X** (estimation code) | Fitted NDI and FWF are replaced by the exact apparent values of the signal model at each TE: Eq. (3) for NDI; for FISO, Proposition 1, f_app = f̂·a_iso / [f̂·a_iso + (1 − f̂)(ν̂·a_in + (1 − ν̂)·a_en)]. S_b0 is replaced by the exact b0 of the noise-free scheme-G signal. Then 3.7 is run on V′. | At all 12 truth points, each participant: median abs (Δ̂ − ΔR2*) ≤ 1e-6 ms⁻¹ and 99th percentile ≤ 1e-4 ms⁻¹; median abs error of T2in_hat and of T2en_hat ≤ 0.01 ms; invalid ≤ 0.1 %. Voxels beyond the 99th-percentile bound are counted and reported. | Stop. |
| **X-m** (mutation of X) | As X at (82.5, 52), with T2in* and T2en* exchanged in the generator but not in the comparison. | X's criterion must fail, and mean Δ̂ must have the sign opposite to ΔR2*. | Stop (X cannot fail). |
| **NLS-eq** (only if a vectorized NLS is used) | Vectorized vs scipy reference on 2,000 seeded random valid voxels of each of: X at (82.5, 52); G-N T72 at (70, 40); G-50 T72 at (95, 60). | abs (Δ̂_vec − Δ̂_scipy) ≤ 1e-8 ms⁻¹ in ≥ 99.9 % of voxels of each set. | Use scipy. |
| **Z** (no decay) | Arm G-N (T72) with a_in = a_en = a_iso = 1 at every TE. | Over V′, median abs Δ̂ ≤ 1e-5 ms⁻¹ and 99th percentile ≤ 1e-4 ms⁻¹, each participant. | Stop. |
| **D2-G** (scheme-G synthesis) | G-N (T72) at TE 72 (all a = 1), refitted vs stored TE 72 fit, voxels of V′. | Each participant: median over V′ of abs [logit NDI_G − logit NDI_stored] ≤ 0.10, and E2's angle statistic (median angle between refit and stored directions) ≤ 1°. | Stop. |
| **D2-G-m** (mutation) | As D2-G for sub-01 with dPar given in mm²/s instead of µm²/ms in the synthesis only (E2's D2wu fault, which gave 4.00 in E2). | D2-G must fail on the NDI statistic. | Stop (D2-G cannot fail). |
| **RD** (reading code) | Classifier and reading tests on synthetic inputs: B_far at −1.1349, −1.135, −1.1241, −1.124, −1.1239; participant disagreement; each flag. | Every expected category and sentence. | Stop. |

Order:
1. Code tests (no data), including RD and the spawned-worker path test.
2. C0 (before).
3. K.
4. Approval present.
5. B0.
6. X, X-m, NLS-eq if used, Z, D2-G, D2-G-m.
7. Anchor.
8. Arms.
9. Inversions and confirmation fits.
10. Summaries.
11. C0 (after).

Stop controls are reported with their values whatever the outcome.

## 4. Pilot and run size
- **Pilot** (after the plan is fixed): sub-01, truth point (82.5, 52), arms G-50 T72 (one draw) and G-N T72, all 7 TEs.
  - Timed with `/usr/bin/time -v`, including kernel generation per job and the NLS per cell.
  - Control values are read; the pilot's arm outputs are deleted unread.
- **Full run start.** It starts only if the pilot projects less than 8 h of wall time at the process count of Section 7 and less than 24 GB summed RSS. Otherwise, reduce in this order, each step recorded in AMENDMENTS:
  1. W-Q dropped.
  2. G-100 dropped.
  3. G-N Tapp dropped.
- **Full size.** 3 participants × 13 truth points × 7 TEs × (T72: G-50 ×2, G-N, G-100, W-N, W-Q; T0: G-50 ×2, G-N; Tapp: G-N) = 2,730 fits, less the 72 repeated noise-free TE-72 fits. Add 84 confirmation fits, the anchor (≈ 42 small fits) and the controls.

## 5. Outputs
- **`out/A_results.json`:**
  - meta: plan sha256, code sha256, E2 module sha256, `lesion_pred.py` sha256, AMICO version, seeds, wall time, peak RSS, processes, threads;
  - V, V′ and V′₀.₂ counts per participant;
  - per cell (participant × arm × convention × truth × draw): the summaries of 3.8;
  - recovery ratios; voxel-state check; anchor;
  - surrogate fits and inversions per arm, convention and summary (solution, inside/outside, RMS, per-participant solutions, target range, confirmation);
  - consequences of 3.10; categories; readings; controls with values.
- **`out/A_voxels_<sub>.npz`** for G-50 draw 0 and G-N at (82.5, 52), T72 and T0 only: Δ̂, T2in_hat, T2en_hat, validity.
- **`RESULTS_A.md`**: every number copied from a named field of `A_results.json`.

## 6. Not claimed
- AMICO stands in for the NODDI toolbox; the anchor measures how far.
- The voxel states are healthy young-adult white matter of one dataset at TE 72 ms with b 700/2000 (scheme G reuses its directions).
- Gong et al.'s denoising, registration and exact noise are not reproduced; SNR 100 is a proxy for denoised data.
- The inversion maps printed means to planted values under this fitter, these states and each tortuosity convention only. Which convention holds in tissue is not known.
- Nothing is said about the lesion values, which come from another method (Lampinen et al.).
- The pre-specified ADNI readings are not recomputed.

## 7. Execution
- **Environment:** `unset VIRTUAL_ENV; PYTHONDONTWRITEBYTECODE=1 CUDA_VISIBLE_DEVICES= nice -n 15 <repo>/envs/reference/.venv/bin/python -I -B <script>`. OMP, MKL and OpenBLAS threads 2; AMICO nthreads 2, BLAS 1.
- **Limits:**
  - At most 6 worker processes (`maxtasksperchild=1`, spawn context). E2's `N_PROC` and `MEM_LIMIT_MB` are overridden in the shim.
  - A watcher (every 30 s, `work/mem.log`) stops the pool if the summed RSS of the run exceeds 24 GB. RSS is checked once after the start.
  - No `/dev/shm`.
- **Disk:**
  - Each DWI written for a fit is deleted right after the fit. `work/` keeps logs only after the run. Outputs stay under 2 GB in total.
  - Before each fit, free space on <server-path> is checked. Below 30 GB the pool pauses: it waits, checking every 5 min, for up to 2 h, then stops. A restart resumes, skipping jobs whose atomically written outputs exist.
- **Seeds** (common random numbers across truth points and conventions):
  - Noise: `np.random.default_rng([20261215, 1, p, t, a, d])`, with p the participant (1–3), t the TE in ms, a the arm (G-50 1, G-100 2, W-Q 4, confirmation 11, anchor 12) and d the draw.
  - NLS starts: `np.random.default_rng([20261215, 2, p, a, d])`, with arm indices G-50 1, G-100 2, W-Q 4, G-N 5, W-N 6, X 8, X-m 9, Z 10, confirmation 11, anchor 12. Voxels are taken in C order.
  - Seeds are stored in meta.
- **Code and tests:** code in `code/`; tests in `code/test_A.py` run without participant data (synthetic voxel states). They cover X, X-m, Z, the inversion on a known quadratic map, K, RD, the seed scheme, C0 on a temporary copy, and the paths in a spawned worker.
- **Read log:** every participant file opened is logged in `read_log.jsonl` before it is opened (path, sha256, reason, UTC).

## 8. Manuscript treatment (fixed now; wording and caps decided by the authors)
- **Not rewritten:** 4.1, 4.3, Table 1 ("Beyond A, within B") and Table S1 (b). They report the pre-specified construction with the printed controls; this check is exploratory and sits beside them.
- **Supplement:** S2.7 gets one paragraph (≤ 150 words) with the readings of 3.11 for T72 and T0, the anchor clause, and a new Table S1 part (inversions, B ends, categories, anchor). This is added whatever the outcome.
- **5.2:** one sentence carrying the two readings in short form, whatever the outcome. Body cap: v51 has 5,981 of 5,988 words, so the sentence needs equal cuts or an author-recorded cap change. Supplement prose cap: 10,013 (v51: 10,004), likewise.
- **Unchanged:** abstract, highlights, figures and Box 1.
- **On control failure:** if the controls fail, the supplement records the failure (one sentence) and nothing else enters.

## 9. Disposition of the plan review (REVIEW_plan.md)

| Finding | Disposition |
|---|---|
| 1 primary construction | Accepted after the controller recomputed Table S1 (b) (Section 0). Absolute lesion values are primary; multipliers descriptive; categories against the deficits. |
| 2 D2-G-m uncatchable | Accepted: dPar-unit mutation; angle statistic added to D2-G. |
| 3 boundary voxels | Accepted: V′, NDI validity window, criteria on V′; Z on median and 99th percentile. |
| 4 tortuosity convention | Accepted: T72 and T0 primary, read separately; Tapp descriptive. |
| 5 path redirection in workers | Accepted: shim in the Pool initializer, read-only calib folder, spawned-worker test. |
| 7 manuscript treatment | Accepted: Section 8. |
| 8 reading words | Accepted: conditional template; participant-agreement rule; both T2 enter through B_far. |
| 10 window, means | Accepted: medians and [28, 200] as fixed sensitivities; FA ≥ 0.2 descriptive; voxel-state check. |
| 11 inversion check | Accepted: RMS criterion and confirmation fits. |
| 12 seeds | Accepted: common random numbers; all arm indices defined. |
| 13 Gong anchor | Accepted: Section 3.5. |
| 16 timing | Accepted: pilot times kernels and NLS; vectorized NLS allowed with NLS-eq; up to 6 processes. |
| 17 reading code | Accepted: control RD. |
| 18 cited ratios | Accepted: Section 0 now quotes ρ̄^fit by arm. |
| 19 SNR definition | Accepted: tissue-only b0. |
| 22 disk | Accepted: pause and resume policy. |
| 6, 9, 14, 15, 20, 21, 23 | Concern PLAN_B; disposition there. |
