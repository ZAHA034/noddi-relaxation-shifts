# Plan — size of the compartmental-T2 bias against other NODDI biases (fitter level)

Written 2026-11-29 before any outcome was computed. Status for the paper: **exploratory**. All perturbation sizes are assumptions or taken from the manuscript/supplement as stated; nothing is calibrated on data. Later changes go to AMENDMENTS.md.

## 1. Question
A referee will ask how large the compartmental-T2 bias (manuscript Sections 2.1, 4.1) is compared with other known NODDI biases: wrong fixed intrinsic diffusivity, T1 weighting, proton-density weighting (and, optionally, wrong isotropic diffusivity).

## 2. Generator (own code in `code/`, reuses the existing AMICO synthesis wrapper)
- Signal per voxel: S = (1−f)·[ν·w_in·E_ic + (1−ν)·w_en·E_ec] + f·w_iso·E_iso (the form of rev_v17q `common.voxel_signals`), E_* from the AMICO 2.1.1 synthesis classes via `synth.Proto` (read-only repository code), Watson dispersion, tortuosity d⊥ = d∥,true·(1−ν) with the **true** ν (the "T-in" rule of the earlier simulation).
- w_k = ρ_k·[1 − exp(−TR/T1_k)]·exp(−TE/T2_k) (Eq. 2). Baseline TR = infinity (T1 factor absent) as in the earlier simulation, except in the T1 scenarios. Baseline ρ = 1 in all compartments (supplement S2.2: equal proton densities).
- Control values: true ν 0.46 (second level 0.60), true isotropic signal fraction f = 0.08, T2,in 82.5 ms, T2,en 52 ms, T2,iso 1000 ms, T1,iso 4300 ms, d∥,true 1.7, d_iso,true 3.0 µm²/ms. Tissue T1: geometric mean 1100 ms (the central value of the earlier simulation) with T1,in/T1,en ∈ {1/1.3, 1, 1.3} (the three orderings of the supplement). 
- Voxel types (all crossed): ν ∈ {0.46, 0.60} × ODI ∈ {0.10, 0.20, 0.30} × fibre direction ∈ {0, 3} (indices into the 8 deterministic directions of `config.FIBRE_DIRS`) = 12 types, 6 per ν level; equal weights.
- Acquisition: direction scheme P2b (7 b0, 50 directions at b≈1000, 50 at b≈2000 s/mm²: two shells), TE 70 ms and 100 ms as two separate acquisitions. TR: infinity (T2, d∥, proton-density, d_iso scenarios); 3.6 s and 10.215 s (the two TRs of the ON-Harmony acquisitions in the earlier simulation's configuration) for the T1 scenarios.
- Noise: Rician (single channel), σ = S0,ref(TE,TR)/SNR with S0,ref the b0 signal of the control reference voxel (ν 0.6, f 0.08, control T2/T1, ρ 1) at that TE and TR: the same σ in group A and B. SNR 20 and noise-free.
- Pairing: group A and B voxels of the same type and replicate share the same noise draws (common random numbers) for perturbation contrasts; the null check uses independent noise (A vs a second copy A′).

## 3. Fitter
`code/fitter.py` = verbatim copy of rev_v17q/sim/code/fitter.py: AMICO 2.1.1 NODDI, d∥ 1.7, d_iso 3.0 µm²/ms, b0 threshold 10, nthreads 1, BLAS 1, per-voxel fit; output NDI, ODI, FWF. One process, no multiprocessing.

## 4. Scenarios (group A = control values; group B differs in exactly one property)
| key | B differs from A by | size | source of size |
|---|---|---|---|
| T2_both | T2,in and T2,en × 1.0984 | +9.84 % | manuscript 4.1 (Brandhofe 2021 group means) — reference bias |
| T2_en | T2,en × 1.0984 only | +9.84 % | same, extra-neurite assignment |
| T2_in | T2,in × 1.0984 only | +9.84 % | same (extra; sign opposite) |
| DPAR_m10, DPAR_m20, DPAR_p10 | true d∥ of tissue 1.53, 1.36, 1.87 (fitter fixed 1.7) | −10 %, −20 %, +10 % | **assumed**; neither manuscript nor supplement gives a disease-specific d∥ value (the manuscript only cites that disease can change it, farrher2025, without a number) |
| T1_both_{TR}_{ratio} | T1,in and T1,en × 1.0441 | +4.41 % | supplement S2.2 diffuse-pathology level (Thaler 2021 Table 2 as printed there) |
| T1_en_{TR}_{ratio} | T1,en × 1.0441 only | +4.41 % | same |
| PD_5, PD_10 | ρ_en × 1.05, × 1.10 | +5 %, +10 % | **assumed** |
| DISO_25 | true d_iso 2.5 (fitter fixed 3.0) | −17 % | **assumed**, optional |
TR ∈ {3.6, 10.215} s, ratio ∈ {1/1.3, 1, 1.3} (T1,in/T1,en). With ratio 1 and both compartments lengthened the T1 term of Eq. (4) is exactly zero (expected, not a failure).

## 5. Outcomes (per scenario, TE 70 and 100, per ν level, headline ν = 0.46)
1. Algebraic (signal-model, Eqs. 2–4, no free water): ν_app(B) − ν_app(A) and the logit difference (only for T2, T1, PD; Eq. 4 has no d∥ or d_iso term).
2. Fitted, noise-free: ΔNDI = mean_types NDI_B − mean_types NDI_A; Δlogit = logit(mean NDI_B) − logit(mean NDI_A).
3. Fitted at SNR 20: same, 300 replicates per type (1800 voxels per ν level and group), paired noise; MCSE of ΔNDI = SD of paired voxel differences within type, combined over the 6 types with equal weights; MCSE of Δlogit by bootstrap (200) within type. Requirement: MCSE(ΔNDI) < 0.002; if not met the scenario is flagged and N is raised (amendment).
4. Ratio to the T2 reference: ρ_x = ΔNDI_x/ΔNDI_T2_both, noise-free and SNR 20 (reference = both compartments, the diffuse illustration; ratio to T2_en also stored). MCSE of the SNR-20 ratio by the delta method ignoring covariance (approximate; stated).

## 6. Checks (each can fail)
- C1 null: noise-free A vs A: |Δ| < 1e-9. SNR 20, A vs independent copy A′ (1000 replicates per type): |ΔNDI| ≤ 3.5·MCSE at each TE and ν level (4 comparisons).
- C2 algebra reproduces the manuscript: at ν 0.46, ΔNDI(T2_both) rounds to −0.011 (TE 70) and −0.015 (TE 100) and ΔNDI(T2_en) to −0.030 and −0.041 (tolerance ±0.0006).
- C2b Eq. (3) vs Eq. (4) consistency: ν_app from the generator weights equals expit of Eq. (4) within 1e-12 (T2, T1, PD).
- C3 factor range: for T2_both and T2_en, noise-free fitted [Δlogit(TE100) − Δlogit(TE70)]/Eq.(5) lies in 1.00–1.30 (tolerance 0.005 below 1.00). Eq. (5) = 30 ms × (ΔR2,B − ΔR2,A). Same function applied to the null contrast must FAIL (ratio 0).
- C4 planted wrong sign: the sign check applied to T2_en with the expected sign deliberately reversed must report FAIL; with the correct sign PASS.
- C5 MCSE < 0.002 for each reported SNR-20 ΔNDI (paired contrasts).
Failure of C1–C3 marks the whole analysis "check failed" and the cause is recorded.

## 7. Wording of each outcome (fixed before the results)
Let T = |ΔNDI(T2_both)| (fitted, noise-free, ν 0.46) and D = |ΔNDI(DPAR_m10)|, the smallest assumed d∥ size.
- Selected paragraph **B** ("the T2 bias is smaller than the fixed-diffusivity bias") iff T < D at both TE 70 and 100 in both the noise-free and SNR-20 results.
- Otherwise selected paragraph **A** ("same order as or larger than the others"), except when some other scenario at its assumed size exceeds 3× T at ν 0.46 (|ΔNDI_x| > 3T at both TE): then the result is "mixed", reported as such and the A paragraph is used with that scenario named in its slot.
- Every sentence for the manuscript states that the sizes are assumed (except T2 and T1 sizes, which come from the manuscript's own diffuse illustration) and that the analysis is exploratory.

## 8. Resources
Single process, `nice -n 10`, expected RSS < 2 GB, scratch in `work/` under this folder (deleted afterwards), no /dev/shm, CPU only, python `-I -B` of the reference environment. Pilot (≈300 voxels per set, a few scenarios) with `/usr/bin/time -v` → `pilot.log`; full run only if estimated < 60 min and < 4 GB. `free -g` before the full run recorded in `pilot.log`/run log.
