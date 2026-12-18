# PLAN B — the second-TE design at fitter output: extrapolation bias for lesion-sized differences (B1) and the sample size of a decisive study (B2)

Grade: **exploratory, fixed before computation.** Draft 1 2026-12-15 17:15 KST (sha256 e53e7041…), revised after the in-project plan review (`REVIEW_plan.md`, not an outside review; disposition in Section 7). Fixed by sha256 (`PLAN_B.sha256`, UTC time) before any new outcome is computed; later changes go to `AMENDMENTS.md` with time and reason. The pre-specified ADNI readings (Section 4.3, Table 1) are not recomputed and no ADNI file of any kind is opened.

Owner's approval: as PLAN_A (chat 2026-12-15 before 17:00:56 KST, [message quoted in Korean in the working record; not copied here]); first line of `read_log.jsonl`.

## 0. What was seen before this plan (outcomes already known)

- Manuscript v51: 2.3 (Proposition 7), 4.4 (second-TE simulations: diffuse sizes, extra-neurite T2 9.84 % longer, coverage 0.931–0.955 at fitter output over spacings 10–40 ms; SE 3.1 and 2.8 times the site term at SNR 10 and 20), 5.2, 5.3 (group × TE model; "Measuring relaxation"), Table 2 row "Group difference after additive site adjustment". Supplement S2.7 (E2), S3 (design simulation).
- **Sealed E2 values (`calib_2026-12-11/sealed/e2_results.json`, `e2_controls.json`) were used for arithmetic before this plan was written**, so the following are known and are not predictions: with the extrapolated difference d̂0 = TE1·TE2·ξ·(ρ̄1 − ρ̄2)/(TE2 − TE1) of a relaxation-only change (true d0 = 0), the pooled values are, for TE pair (72, 102) ms:
  - P7 (deficit-matched): N −0.232, R −0.250, Q-d −0.115.
  - P6: N −0.230, R −0.245, Q-d −0.142.
  - P5: N −0.102, R −0.117, Q-d +0.000.
  - (72, 132), P7: N −0.296, R −0.332. Three-TE OLS, P7: N −0.305, R −0.343.
  - Control F (fraction change, extra-neurite diffusivity following it): ρ̄^fit 0.976–0.994 at TE 72 and 102 for P1–P6.
  - The pipeline-exact factor ᾱ (Eq. (3) applied voxel-wise, then E2's warp and ROI mean of NDI before the logit) also falls with TE. For P7 it is 0.9385, 0.9086 and 0.8457 at 72, 102 and 132 ms. With fitting replaced by exact values, this alone gives d̂0 = −0.116 (P7, 72/102), −0.233 (72/132) and −0.130 (P6, 72/102). Part of the H0 bias therefore comes from averaging NDI over a ROI before taking the logit, not from the fitter.
- Hence the new computation is not exploratory in direction for H0. It (i) recomputes these values in one run under a reproduction control, (ii) adds the cells E2 did not run (Q-d and F at TE 132; F for P7), and (iii) adds the scenarios that contain a fraction change (H1, H½), whose fitted extrapolation is not known.

## 1. Questions

**Q-B1.** In a study that fits NODDI separately at two or three TEs with the same diffusion timing (the design of Proposition 7 and 5.3), and extrapolates the logit-NDI difference linearly to zero TE, what does the extrapolation return at fitter output for lesion-sized differences:
- (H0) relaxation alone, deficit-matched (P7) and reference-B sizes (P5, P6), true d0 = 0;
- (H1) neurite fraction alone, δ0 = −1.124 at every TE;
- (H½) half of each, δ0 = −0.562 plus half the P7 relaxation?

And how much of the departure goes away when the extra-neurite diffusivity follows the apparent fraction (attribution to the tortuosity tie, Proposition 2)?

**Q-B2.** With those fitted means, how many participants does a within-person, two-TE lesion study need to tell H1 from H0? What is the rejection rate of the naive test "d0 = 0" under H0, with assumed between-person and measurement variances?

## 2. B1 — fitter-level extrapolation (new fits on the E2 machinery)

### 2.1 Data and code
- Same sources, domain, decomposition, fitter, ROI pipeline and units as E2 (`calib_2026-12-11/PLAN.md` Sections 2–3.7): participants sub-01–03, the provider's TE 72, 102 and 132 ms series, 27 ROI units per participant, ROI-mean NDI then logit, ρ_u = Δx_u/Δ_an, ρ̄_p = mean over units, ρ̄ = mean over participants.
- E2 modules (`code/e2/e2_lib.py`, `e2_jobs.py`, `e2_summary.py`) are imported read-only. New set kinds are added in this folder's code; for E2's own kinds, E2's `build` is used unchanged.
- **Every path that E2 code writes to is redirected to this folder in a shim imported by every worker (Pool initializer, spawn context), as PLAN_A control C0** (OUT, WORK, READ_LOG, SEALED, GATE_FILE, DISK_LOG, SYNTH_SRC, test_results, per-source `work` and `read_log`; `N_PROC` and `MEM_LIMIT_MB` overridden). The calib folder is read-only during the run. Control C0 (Section 2.6) checks that `calib_2026-12-11/` did not change.
- Control S requires E2's own code path for E2's kinds (`job_split`, `job_sets`, `build`, the float32 round trip of the unit signals, `warp_take`, `pair`, `cell`) unchanged. The logit-first map is computed in addition and must leave the NDI values bit-identical (code test S-bits).
- Q-d at TE 132 (not run in E2) uses E2's `sigma_d` on the TE 132 series and E2's seed scheme.

### 2.2 Sets (per participant × TE ∈ {72, 102, 132})
Base sets as in E2: `base_y` (arm R baseline), `N|base`, `Q-d|d|base` for d ∈ {0, 1} (E2's seeds, so the noise of each draw is shared by base and perturbed sets, as in E2).

Perturbed sets. The amplitudes a_in, a_en follow `e2_lib.amps` with ξ of the scenario. ν′ is the odds shift ν′ = ν̂e^δ/(ν̂e^δ + 1 − ν̂). E_en(ν′) is the extra-neurite signal with perpendicular diffusivity dPar(1 − ν′), as in E2's F.

| Set | Signal | Truth d0 | Arms |
|---|---|---|---|
| H0-P5, H0-P6, H0-P7 | E2's R / N / Q-d sets of P5, P6, P7 (unchanged code) | 0 | R, N, Q-d ×2 |
| H1 | S0[(1 − f̂)(ν′·e_in + (1 − ν′)·e_en(ν′)) + f̂·e_iso] (+ r for R; Rician Q-d noise as E2), δ = −1.124 at every TE | −1.124 | R, N, Q-d ×2 |
| H½ | S0[(1 − f̂)(ν′·a_in·e_in + (1 − ν′)·a_en·e_en(ν′)) + f̂·e_iso], δ = −0.562, a_in = 1, a_en = exp(−TE·ξ7/2), ξ7 = dR2_en of P7 | −0.562 | R, N, Q-d ×2 |
| F-P5, F-P6, F-P7 | E2's F construction with δ = TE·ξ of the grid point (attribution: relaxation-sized apparent change, diffusivity following the apparent fraction) | 0 (read as relaxation) | R only (as E2's F) |
| F-H½ | as H½ but with the relaxation part also applied as a fraction shift that the diffusivity follows: δ = −0.562 + TE·ξ7/2 | −0.562 | R only |

For H1 and H½ the N arm omits r, as E2's N. F differs from R also in apparent FISO (E2 PLAN 3.9, F), since its tissue signal is not attenuated. Counts: per participant × TE, 4 base + 3 × 4 (H0) + 4 (H1) + 4 (H½) + 4 (F) = 28 fits, 252 in all, plus the B0 refits (9), Z (9) and S-m (3). The H0 sets and the F sets at TE 72 and 102 recompute sealed E2 cells; they are the reproduction control S (Section 2.6).

### 2.3 Outcomes
Two unit summaries are computed from the same fits:
- **NDI-first (E2's and the paper's ROI summary, primary):** x_u = logit of the ROI mean of warped NDI.
- **Logit-first (secondary):** x_u^L = ROI mean of the warped native map logit(clip(NDI, 0.01, 0.99)), using the same warp and ROI code; the number of clipped voxels is counted per set.

For scenario s, arm a, ROI unit u, TE t: the fitted contrast Δx_u(s, a, t) = x_u(perturbed) − x_u(base of the same arm and draw), and likewise Δx_u^L. Q-d is averaged over its two draws; the Monte Carlo spread is half their absolute difference.
- Extrapolated difference per unit and TE pair (t1, t2) ∈ {(72, 102), (72, 132), (102, 132)}: d̂0_u = [t2·Δx_u(t1) − t1·Δx_u(t2)]/(t2 − t1). Three-TE: OLS intercept of Δx_u(t) on t.
- Fitted slope per unit: ŝ_u = [Δx_u(t2) − Δx_u(t1)]/(t2 − t1).
- Summaries: mean over units per participant, then over participants (the E2 order). Also min and max of the participant means, and the 5th, 50th and 95th percentiles over the 81 unit values.
- **Primary outcome:** bias b(s, a, pair) = d̂0 − d0_true for H0-P7, H1 and H½, arm R, pair (72, 102). For H1 and H½ also the ratio d̂0/d0_true.
- Attribution (descriptive): for H0 and H½, b with the F sets against b with the R sets, and the share 1 − b_F/b_R.
- Decomposition (descriptive), arm R:
  - b_pipe: the bias with fitting replaced by the pipeline-exact apparent NDI (Eq. (3) voxel-wise, then the NDI-first summary). This is the part due to ROI averaging and interpolation (E2's ᾱ).
  - b_R − b_pipe: the part due to the fitter.
  - b_R^L: the logit-first bias at fitter output.
- The signal-model value of every quantity (Eq. (4) with Proposition 7) is reported beside it. Voxel-wise in the signal model the logit shift is exactly δ0 + t·ξ. A ROI summary is not exact even when linear: the shift is applied only on each TE's domain D, boundary and clipped voxels cannot shift, and each TE has its own D, warp and ROI voxel set. With w̄_u(t) the ROI mean of the warped indicator of shifted, unclipped voxels, the logit-first pipeline-exact contrast is Δx_u^L(t) = w̄_u(t)·(δ0 + t·ξ). Control X-B checks this identity, and the resulting d̂0 is reported beside every fitted value.

### 2.4 Readings (fixed words; pair (72, 102), arm R, pooled)
- H0 sentence, always: "Fitted at each TE, a relaxation-only difference of deficit size extrapolated to [b_R(H0-P7)] at zero TE ([b_N] without the residual, [b_Q] with a noise floor that followed the change), against 0 in the signal model; with the extra-neurite diffusivity following the apparent fraction it extrapolated to [b_F]."
- Decomposition clause, always: "Of this, [b_pipe] came from averaging NDI over the region before the logit; averaging logit NDI instead gave [b_R^L]."
- Attribution clause, applied to the fitter parts (b_F − b_pipe against b_R − b_pipe): if |b_F − b_pipe| ≤ 0.25·|b_R − b_pipe|, "and the fitter's part comes mainly from the tie of that diffusivity to the fitted fraction (Proposition 2)"; otherwise "and the tie accounts for [share] of the fitter's part". The same rule is reported for the logit-first summary. (F also differs from R in apparent FISO.)
- H1 sentence, always: "A fraction-only difference of the same size extrapolated to [d̂0(H1)] (ratio [r1]), and half of each to [d̂0(H½)] (ratio [r½])."
- Separation clause: "the fitted extrapolations under relaxation alone and under fraction alone differed by [d̂0(H0-P7) − d̂0(H1)]".
- If any control of 2.6 fails: "The controls failed ([names]); no reading."

### 2.5 Predictions
For H0 the direction is known (Section 0). For H1, from control F (ρ̄^fit ≈ 0.98 nearly constant over TE), the prediction is a ratio d̂0/d0 within 0.90–1.10 in arms R and N. With the noise floor (Q-d), the fitted response to a fraction loss is expected to fall at longer TE as NDI approaches the floor, pulling d̂0 further from zero than δ0. The size is not predicted. For H½ the prediction is the sum of the halves within 0.05 (linearity), not tested formally.

### 2.6 Failure controls
| Control | What | Pass | If it fails |
|---|---|---|---|
| **C0** | manifest (relative path, size, sha256) of every file under `calib_2026-12-11/`, before and after the run | identical | stop; report |
| **K** | `e2_lib.control_K()` | pass | stop |
| **B0** | E2's B0 control through this code (refit of the measured series vs stored fits), all 9 participant × TE | as E2 (≤ 1e-6) | stop |
| **S** (reproduction) | recomputed vs sealed: `e2_results.json` `cells["P<k>|TE<te>|<arm>"]["rho_p"]` for P5, P6, P7, arms R and N at TE 72, 102, 132 and Q-d at 72, 102; `e2_controls.json` `F.cells["P<k>|TE<te>"]["rho_fit_p"]` for P5, P6 at 72, 102 | max abs difference ≤ 1e-6 over every participant value | stop: this code is not E2's |
| **S-m** (mutation of S) | as S for P7|TE72|R with ξ multiplied by 1.01 in the generator only | S must fail | stop (S cannot fail) |
| **X-B** (extrapolation code, linear path) | replace fitted NDI by the pipeline-exact apparent NDI of each set (E2's Δ^pipe construction), take the **logit-first** summary, compute w̄_u(t) from the warped indicator of shifted, unclipped voxels, run 2.3 | per unit, abs (Δx_u^L(t) − w̄_u(t)·(δ0 + t·ξ)) ≤ 1e-5, and abs (d̂0 − d̂0 predicted from w̄) ≤ 1e-5 at every pair, for H0-P5/P6/P7, H1 and H½ | stop |
| **X-B-m** | X-B with t1 and t2 exchanged in the extrapolation formula only | X-B must fail for H0-P7 | stop |
| **X-B-α** (consistency with E2) | the NDI-first pipeline-exact ᾱ recomputed here vs sealed `alpha_bar` for P5–P7 at 72, 102, 132 (arm R) | max abs difference ≤ 1e-6 | stop |
| **Z** | E2's Z control at all 9 participant × TE | as E2 | stop |

Order: code tests (no data; including S-bits and the spawned-worker path test) → C0 (before) → K → approval line present → B0 → S, S-m → Z → new sets → X-B, X-B-m, X-B-α → summaries → C0 (after).

### 2.7 Compute
At most 3 worker processes (`maxtasksperchild=1`, spawn), AMICO nthreads 2, BLAS 1, nice 15, CPU only. A watcher stops the pool above 12 GB summed RSS (E2 peaked at 10 GB). No `/dev/shm`. Disk: below 30 GB free the pool pauses (checks every 5 min, up to 2 h, then stops); a restart resumes, skipping jobs with atomically written outputs. Fitted maps are deleted after their ROI values and the voxel arrays needed for X-B are written. Pilot: sub-01 at TE 72, sets base_y, H0-P7|R and H1|R, timed (E2 measured 50.3 s per fit); control values are read, the pilot's set outputs are deleted unread. The full run starts only if the fits of Section 2.2 extrapolate to under 6 h.

### 2.8 Outputs
`out/B1_results.json`:
- meta: plan sha, code sha, E2 module sha256, seeds, timing, RSS.
- per scenario × arm × TE: ρ̄, Δx summaries.
- per scenario × arm × pair: d̂0, b, ratio, ŝ, spreads.
- attribution; controls; readings.

Then `RESULTS_B.md` (B1 part), with numbers copied from named fields.

## 3. B2 — sample size of a within-person two-TE lesion study (assumed values; analytic with Monte Carlo check)

### 3.1 Model
Per person i, a within-person lesion contrast (lesion − normal-appearing white matter, logit NDI) is measured at TEs t1 < t2 (and t3):

  c_i(t) = μ_s(t) + b_i + t·g_i + e_i(t),  b_i ~ N(0, τ_b²), g_i ~ N(0, τ_g²), e_i(t) ~ N(0, σ_m(t)²), with corr(e_i(t), e_i(t′)) = r_e for t ≠ t′ (a shared lesion mask makes the errors positively correlated; r_e ∈ {0, 0.5}).

- μ_s(t): the fitted mean contrast of scenario s at TE t from B1 (pooled Δx, NDI-first summary, arm R primary; logit-first summary and arms N and Q-d secondary). Signal-model means μ_s(t) = δ0 + t·ξ_s are run as the reference case.
- σ_m(t) = σ_m(72)·exp((t − 72)/80): measurement noise grows as the signal decays (assumed white-matter T2 80 ms).
- Assumed totals. The total between-person SD of the contrast at TE 72, σ_tot = √(τ_b² + σ_m(72)²), takes the values {0.15, 0.25, 0.40}; 0.25 is of the order implied by the printed interval of the hyperintensity deficit in Table 1 (n 259; the plan review computed 0.215–0.246), which is a model-based interval across centers. The measurement share q = σ_m(72)²/σ_tot² ∈ {0.015, 0.25, 0.5, 0.75}: q = 0.015 corresponds to the healthy-ROI measurement SD of S3 (0.031) at σ_tot 0.25; the larger shares are assumed for lesion contrasts, whose error also carries lesion-mask and partial-volume variation. Slope spread τ_g ∈ {0, 0.3·|ξ7|}.
- Per-person estimates: intercept d̂0_i = Σ_k w_k·c_i(t_k) with OLS intercept weights w (two TEs: w = (t2, −t1)/(t2 − t1)); slope with OLS slope weights. Since Σ w_k = 1 and Σ w_k·t_k = 0, b_i passes with weight 1 and g_i cancels: Var(d̂0_i) = τ_b² + wᵀΣ_e w, Σ_e = D·Rcorr·D, D = diag(σ_m(t_k)).
- Tests (α = 0.05, two-sided one-sample t, n persons): intercept = 0; slope = 0.

### 3.2 Grid
- Designs: (72, 102), (72, 132), (72, 102, 132).
- n ∈ {10, 20, 30, 50, 100, 200, 400}.
- Scenarios H0-P7, H1, H½ (and H0-P6 descriptive).
- Mean sets: signal model; fitted (arm R); fitted (N, Q-d) secondary.

### 3.3 Outcomes
- Power of the intercept test under H1 and H½.
- Rejection rate of the intercept test under H0 (a relaxation-only difference read as a fraction difference): its value at each n. Also the n at which it first exceeds 0.10 and 0.50.
- Power of the slope test under H0.
- n for 80 % power (smallest n of the grid, and the exact analytic n).
- Separation: the n at which the 95 % interval of the mean intercept is expected to exclude the other hypothesis' fitted mean intercept (H0 vs H1), with its half-width.

Every outcome is computed analytically (noncentral t with the variance above). It is checked by Monte Carlo with 20,000 studies per cell (control MC) over the enumerated primary cells: designs × n × scenarios {H0-P7, H1, H½} × the fitted arm-R means, at σ_tot 0.25, q 0.5, τ_g 0, r_e 0 (63 cells; the list and its order, which fixes the seed cell index, are written to `out/B2_cells.json` before the Monte Carlo runs).

### 3.4 Readings (fixed words; design (72, 102), σ_tot 0.25, q 0.5, τ_g 0, fitted arm R)
- "With assumed between-person SD 0.25 at the first TE, half of it measurement noise, and fitted means from healthy voxel states (AMICO, the participants' scheme, NDI-first ROI summary), a within-person lesion study at 72 and 102 ms needed [n80(H1)] participants to detect a fraction-only deficit at 80 % power and [n80_slope(H0)] to detect the TE slope of a relaxation-only one; under these conditions the intercept test rejected zero under relaxation alone in [rate at n80(H1)] of studies of that size; reading the interval against zero assumes no fitter or averaging bias."
- Qualifier, always: lesion NDI (0.30 in Table 1) is lower than the healthy states (about 0.6) from which the fitted means come.
- The ranges over σ_tot and q are given beside it.

### 3.5 Failure controls
| Control | What | Pass | If it fails |
|---|---|---|---|
| **MC** | analytic rejection rate vs Monte Carlo (20,000 studies; seeds fixed) in each of the K = 63 enumerated cells | abs difference ≤ z_(1−0.025/K)·√(p(1−p)/20000) + 0.002, p the analytic rate | stop |
| **MC-m** | analytic variance with the t1² and t2² weights exchanged | MC must fail in at least one cell | stop |
| **SM** | signal-model means: E[d̂0] = δ0 exactly for every scenario | abs ≤ 1e-12 | stop |
| **H0-size** | signal-model means, H0-P7, the 21 cells of designs × n: rejection rate of the intercept test equals α | abs (rate − 0.05) ≤ z_(1−0.025/21)·√(0.05·0.95/20000) + 0.002 | stop |

### 3.6 Compute
NumPy/SciPy only, no participant data, under 5 min, one process. Uses `out/B1_results.json` (fitted means) and nothing else.

### 3.7 Outputs
`out/B2_results.json` (grid, analytic and Monte Carlo values, n80, separations, controls, readings) and the B2 part of `RESULTS_B.md`.

## 4. Manuscript treatment (fixed in advance; wording and caps decided by the authors)
- No change to Proposition 7 (a signal-model statement), 4.3 or Table 1.
- 5.3 "Modeling across TEs" / "Measuring relaxation": at most one sentence naming the fitted extrapolation bias for lesion-sized relaxation and the design consequence (B1 H0 sentence in short form; B2 n). Body cap: v51 has 5,981 of 5,988 words, so the sentence needs equal cuts or a recorded cap change by the authors.
- Supplement: a new subsection (S2.8 or S3, ≤ 200 words prose) with one table (B1 primary cells and attribution; B2 n80 and H0 rejection). Supplement prose cap 10,013 (v51: 10,004): also an author decision.
- Abstract, highlights and figures unchanged. Table 2 (row "Group difference after additive site adjustment": "read the difference extrapolated to zero TE") and Box 1 ("averaged before or after any transform") are not changed by this plan; if B1 bears on them, any change is a later author decision recorded with its reason.
- If B1 or B2 controls fail, the supplement records the failure (one sentence) and nothing else enters.

## 5. Not claimed
- B1 uses healthy young-adult voxel states of one dataset at its own TEs (NDI about 0.6, against 0.30 in hyperintensities); lesion tissue and patient schemes are not simulated. The tortuosity attribution concerns AMICO's NODDI and the paper's dPar. A fit without the tie, or a joint multi-TE fit, is not tested.
- B2's variances are assumed; its n values scale with them and are not a power analysis of ADNI.
- Neither analysis shows that relaxation explains the ADNI deficit.

## 6. Execution
- Environment, seeds and logging as PLAN_A Section 7. B1 Q-d noise uses E2's seeds `[20261211, 1, p, te, l, d]` unchanged (pairing with E2's bases). Every other new random number uses `[20261215, 3, …]`. B2 Monte Carlo uses `[20261215, 4, cell index]`.
- Tests `code/test_B.py` without participant data: d̂0 formula on exact lines; the OLS intercept; the analytic variance against brute-force simulation; the mutations S-m (on synthetic sets), X-B-m and MC-m.
- Order: one pool at a time; B1 and analysis A run in the order their pilots clear; B2 after B1.

## 7. Disposition of the plan review (REVIEW_plan.md)

| Finding | Disposition |
|---|---|
| 5 path redirection | Accepted: shim in every worker, read-only calib folder (2.1). |
| 6 X-B not linear end to end | Accepted: identity with w̄_u(t) at 1e-5; "exact" qualified (2.3). |
| 8 B2 reading | Accepted: conditional wording, qualifiers (3.4). |
| 9 attribution unreachable | Accepted: rule on fitter parts and on logit-first; FISO difference stated (2.4). |
| 14 MC tolerance | Accepted: 63 enumerated cells, Bonferroni-type tolerance (3.5). |
| 15 S fields and path | Accepted: exact fields; identical code path; S-bits test (2.1, 2.6). |
| 16 pilot unread | Accepted (2.7). |
| 20 model assumptions | Accepted: r_e ∈ {0, 0.5}; q = 0.015 from S3; justification of larger shares; healthy-state qualifier (3.1, 3.4, 5). |
| 21 counts, order | Accepted (2.2, 2.6). |
| 22 disk | Accepted: pause and resume (2.7). |
| 23 Table 2, Box 1 | Accepted: not changed by this plan; later author decision (4). |
| Others | Concern PLAN_A; disposition there. |
