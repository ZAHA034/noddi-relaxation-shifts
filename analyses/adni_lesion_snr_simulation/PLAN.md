# Plan — fitted lesion − NAWM logit-NDI differences of relaxation-only lesions at ADNI-like SNR

Written 2026-12-02 before any fitted value was computed. **Status for the paper: exploratory and post hoc** — the design was defined after the ADNI lesion results had been seen (lesion − NAWM logit NDI −1.12 / −1.13 for all lesions, −1.43 for lesion cores; FISO contrast about +0.86 in logit; session SNR proxy about 6). No ADNI file or participant data is read; these numbers are taken from the brief. Every later change goes to AMENDMENTS.md (PLAN.md is never edited after PLAN.sha256 is written).

Done before this plan (code checks only, no fitting, no outcome): C0 generator identity (section 8) passed with maximum absolute difference 0.0 (`out/check_generator.json`); the scenario parameters in section 5 were computed from the algebra.

## 1. Question
At fitter output (AMICO NODDI) with an ADNI-like acquisition and SNR, how far do the fitted lesion − NAWM logit-NDI differences of lesions that differ from NAWM **only in compartmental T2** (reported lesion values) depart from Eq. 4, and can (a) the Rician noise floor at NAWM SNR 6 (lesions are brighter on b0, so they sit higher above the floor), (b) a higher isotropic fraction in lesions, or (c) a wrong fixed intrinsic diffusivity d∥ bring such a lesion to the core value −1.43?

## 2. Generator (own code in `code/`, AMICO synthesis classes reused read-only)
### 2.1 Signal
S = (1−f)·[ν·w_in·E_ic + (1−ν)·w_en·E_ec] + f·w_iso·E_iso, w_k = exp(−TE/T2_k), TE = 71 ms, TR infinite (no T1 factor), equal proton densities (ρ = 1). E_* from the AMICO 2.1.1 synthesis classes (Watson-dispersed sticks; hindered extra-neurite tensor with tortuosity d⊥ = d∥,true·(1 − ν_true), the "T-in" rule of the earlier simulations; isotropic d_iso,true = 3.0 µm²/ms), computed by `SchemeProto`, a subclass of the repository's `synth.Proto` whose constructor takes the scheme as arrays (all signal methods inherited unchanged; `code/lesion_lib.py`).
### 2.2 Voxel types
ν_true ∈ {0.46, 0.60} × ODI ∈ {0.10, 0.20, 0.30} × fibre direction ∈ {0, 3} (indices into `config.FIBRE_DIRS`) = 12 types, 6 per ν level, equal weights. Lesion voxels have the same ν, ODI and direction as the NAWM voxels unless a scenario says otherwise.
### 2.3 Acquisition (ADNI-like, synthetic)
b = 0: 7 volumes (**an assumption**; the real ADNI b0 count was not checked here — no data and no web access; it only changes the noise of the b0 average); 6 directions at b = 500, 48 at b = 1000, 60 at b = 2000 s/mm² (114 diffusion-weighted volumes, 121 in all). Directions per shell from the repository's deterministic, antipodally symmetric electrostatic construction (`config.repulsion_dirs(n)`; smallest axis angle 62.8°, 20.2°, 18.1°). Gradient timing as derived by AMICO from the b-values (same conversion in generator and fitter; the stick, hindered and isotropic signals do not depend on timing). No participant data are used.
### 2.4 Values
NAWM (group A): ν as above, f = 0.08, T2,in 82.5 ms, T2,en 52 ms, T2,iso 1000 ms, d∥ 1.7 µm²/ms.

## 3. Noise arms and sample size
- σ = b0(NAWM control voxel of that ν level, TE 71) / SNR — the same σ for lesion and NAWM voxels of a level (NAWM b0 depends only on ν, not on ODI or direction: 0.3803 at ν 0.46, 0.4019 at ν 0.60 in units of the TE-0 proton signal). Data are scaled so that NAWM b0 = 1000.
- Arms: **nf** (noise-free, one voxel per type) — **primary**; **R12**, **R6** (single-channel Rician, NAWM SNR 12 and 6) — **primary**; **R4** (Rician, NAWM SNR 4) — secondary sensitivity: if the ADNI proxy divided by the standard deviation of a single-channel (Rayleigh) background, the true σ is that SD/0.655 and the proxy 6 corresponds to SNR ≈ 3.9; **G6** (Gaussian real-channel noise at SNR 6; the fitter sets negative values to 0, AMICO 2.1.1 `core.fit`) — secondary, separates the Rician floor (R6 − G6) from other noise-induced fitter effects (G6 − nf).
- Noisy arms: n = 2000 voxels per type and group (12 000 per ν level, 24 000 per group). Common random numbers: one standard-normal stream (seed 20261202, stream 1) for every group and every noisy arm (G6 uses its real part); an independent stream (stream 2) for the L0 copy of NAWM.
- ROI: the "lesion ROI" and "NAWM ROI" are all voxels of the group in the cell (large-ROI limit; the ROI size and the person-level sampling are not simulated).

## 4. Fitter
`code/fitter.py` = copy of rev_v18/bias_compare/code/fitter.py without the `amico.setup()` call (it only precomputes rotation matrices already present in the AMICO cache): AMICO 2.1.1 NODDI, d∥ 1.7, d_iso 3.0 µm²/ms, b0 threshold 10, nthreads 1, BLAS 1, no Rician debiasing, per-voxel fit; outputs NDI, ODI, FWF.

## 5. Scenarios (group B = lesion; B − A is the reported contrast)
| key | lesion differs from NAWM by | parameters (ν 0.46 / ν 0.60 where they differ) | Eq. 4 shift | role |
|---|---|---|---|---|
| L0 | nothing (independent noise copy of A) | — | 0 | null check |
| L1 | T2,en ×2.1, T2,in ×1.02 (mild reported lesion values) | T2,in 84.15, T2,en 109.2 ms | −0.698 | relaxation only |
| L2 | T2,en ×3.4, T2,in ×0.77 (strong reported lesion values) | T2,in 63.525, T2,en 176.8 ms | −1.221 | relaxation only, **rule** |
| L3 | L2 + f 0.17 (true volume fraction; +0.86 logit) | apparent logit-FISO contrast +0.43 / +0.59 | −1.221 | **rule** |
| L3b | L2 + f chosen so that the *apparent* (T2-weighted) logit-FISO contrast is +0.86 at TE 71 | f 0.2404 / 0.2113 | −1.221 | secondary |
| L4 | L2 + true d∥ 1.53 (−10 %), fitter 1.7 | | −1.221 | **rule** |
| L5 | L2 + true d∥ 1.87 (+10 %) | | −1.221 | **rule** |
| L4b | L2 + true d∥ 1.36 (−20 %) | | −1.221 | secondary |
| L5b | L2 + true d∥ 2.04 (+20 %) | | −1.221 | secondary |
| L6 | L2 + ν lowered so that Eq. 4 gives −1.43 (logit ν − 0.209) | ν 0.4087 / 0.5489 | −1.430 | positive control |
| EQ | NAWM with T2,en = T2,in = 82.5 ms (noise-free only) | | — | pipeline check C2 |
Sizes: T2 factors from the brief (reported lesion values relative to control T2); f 0.17 and the +0.86 contrast from the brief (ADNI FISO contrast); d∥ ±10 % from the brief, ±20 % assumed (secondary). L3 as specified reproduces only +0.43 / +0.59 of apparent FISO contrast because lesion tissue is brighter at TE 71; L3b is added so one scenario matches the ADNI FISO contrast on the apparent scale (a refinement, reason stated). Lesion b0 relative to NAWM b0: L1 1.36 / 1.25, L2 1.43 / 1.25, L3 1.53 / 1.35, L3b 1.61 / 1.40.

## 6. Outcomes (per arm × group × cell; cells: ν 0.46, ν 0.60, pooled over all 12 types)
- **O1 fitted Δlogit NDI** = logit(ROI-mean fitted NDI, lesion) − logit(ROI-mean fitted NDI, NAWM); ROI mean = equal-weight mean over the cell's types of the mean over voxels. MCSE by the delta method (paired voxel-wise for L1–L6 under common random numbers; independent for L0).
- **O2 Eq. 4 value**: `eq4_voxel` = the per-voxel Eq. 4 shift (TE·Δ(R2,en − R2,in) + Δlogit ν; the manuscript's number); `eq4_roi` = logit(mean ν_app,B) − logit(mean ν_app,A) over the cell's types with ν_app from Eq. 3 (same averaging order as O1; equals `eq4_voxel` within a ν level).
- **O3 ratio** fitted/Eq. 4 = O1 / `eq4_voxel` (MCSE = MCSE(O1)/|eq4_voxel|; undefined for L0).
- **O4 noise part** = O1(arm) − O1(nf); MCSE = MCSE(O1, arm).
- **O5 noise decomposition (secondary)**: Rician-floor part = O1(R6) − O1(G6) (voxel-paired across arms, delta-method MCSE); other noise part = O1(G6) − O1(nf).
- **O6 context**: fitted Δlogit FISO (same ROI rule, from FWF) and ΔODI (difference of ROI means), with MCSE; algebraic apparent Δlogit FISO.
- **O7 info**: ROI-mean fitted NDI of NAWM and lesion; NAWM noise-free fitted NDI vs ν_app.
- **O8 derived (secondary)**: additional true neurite loss (in logit ν, beyond L2) needed for the fitted pooled difference to reach −1.43, by linear interpolation between L2 (0) and L6 (−0.209): x = −0.209·(−1.43 − O1_L2)/(O1_L6 − O1_L2); flagged "extrapolated" when outside [−0.209, 0]; not computed when O1_L6 ≥ O1_L2.
- Context only: whether the L1–L5 fitted values at R6 span the ADNI all-lesion value −1.12.

## 7. Reading rule (fixed before any fit)
- Family F = {L2, L3, L4, L5}; arm R6; cells pooled, ν 0.46, ν 0.60 (12 cells). A cell **reaches** the core value when O1 ≤ −1.43 + 2·MCSE.
- If at least one cell of F reaches → **Sentence A**; otherwise → **Sentence B**.
- The rule is applied only if C0, C1, C2 pass and C4 passes for arm R6; otherwise `selection.selected` = "check_failed" and no sentence is recommended. A C3 failure that remains after the investigation of section 8 does not block the rule; it is reported next to the sentence.
- Secondary statements (reported, never change the selection): the same test for L1, L3b, L4b, L5b at R6, for every scenario at R12, R4 and G6, and for the positive control L6.
- Sentence templates (≤ 60 words; slots `⟨…⟩` are `out/results.json` fields; numbers to 2 decimals):
  - **Sentence A**: "In an exploratory, post hoc simulation (AMICO NODDI, ADNI-like shells, NAWM SNR 6), a lesion with ⟨mechanism of selection.primary_min.scenario⟩ reached the core value: fitted lesion − NAWM logit-NDI difference ⟨selection.primary_min.dlogit⟩ (Eq. 4: ⟨selection.primary_min.eq4_voxel⟩; noise part ⟨selection.primary_min.noise_part⟩). At ADNI SNR, the core deficit therefore does not by itself require neurite loss." (58 words with the longest mechanism text, "−" counted as a word; `primary_min` = the cell of F with the most negative O1 among the reaching cells.)
    Mechanism map: L2 "only the reported relaxation changes"; L3 "the reported relaxation changes and more free water"; L4 "the reported relaxation changes and a 10 % lower intrinsic diffusivity"; L5 "the reported relaxation changes and a 10 % higher intrinsic diffusivity".
  - **Sentence B**: "In an exploratory, post hoc simulation (AMICO NODDI, ADNI-like shells, NAWM SNR 6), lesions with only the reported relaxation changes, with or without more free water or a 10 % intrinsic-diffusivity error, gave fitted lesion − NAWM logit-NDI differences of ⟨selection.range_L1_L5.max⟩ to ⟨selection.range_L1_L5.min⟩ (Eq. 4: −0.70 to −1.22; noise part ⟨selection.noise_part_range_L1_L5.min⟩ to ⟨selection.noise_part_range_L1_L5.max⟩), short of the core value −1.43."
    (59 words.) Ranges over L1–L5, pooled cell, arm R6.

## 8. Checks (each can fail; failures are reported, never hidden)
- **C0 generator identity** (code): `SchemeProto` given the P2b arrays reproduces `synth.Proto("P2b")` E_ic, E_ec, E_iso, max |diff| ≤ 1e-12. (Passed before this plan: 0.0.)
- **C1 algebra**: |expit(Eq. 4) − ν_app(Eq. 3)| ≤ 1e-12 for every group and level; the brief's numbers reproduced: L1 −0.70, L2 −1.22, −TE/52 −1.37 (each ±0.005); L6 Eq. 4 = −1.43 (±1e-9); L3b apparent Δlogit FISO = +0.86 (±1e-9).
- **C2 pipeline on the new scheme** (noise-free EQ group, ν_app = ν): |fitted NDI − ν| ≤ 0.05 and |fitted FWF − f_app| ≤ 0.05 for each of the 12 types.
- **C3 Eq. 4 gate** (noise-free; fixed factor 1.5): fitted Δlogit NDI / `eq4_voxel` within [1/1.5, 1.5] for L1 and L2 in all three cells (6 values). Failing controls: the same function given swapped groups (NAWM as lesion, L2 as NAWM) and given L0 (ratio 0) must report FAIL.
- **C4 null**: noise-free L0 |O1| ≤ 1e-12; in each noisy arm (R12, R6, R4, G6) and cell, |O1(L0)| ≤ 3·MCSE (12 comparisons).
- **C5 precision**: MCSE(O1) ≤ 0.01 for every group and cell in R6 and R12. Not met → flagged; the rule uses the actual MCSE; no rerun without an amendment.
- **C6 rule logic**: `reading_rule` on planted inputs: one cell −1.50 (MCSE 0.005) → A; all cells −1.30 (0.005) → B; −1.41 with MCSE 0.01 (exactly −1.43 + 2·MCSE) → A; −1.409 with MCSE 0.0005 → B; the swapped-group contrast (+1.2) → B.
- **C7 positive control**: pooled O1(L6) < O1(L2) noise-free and at R6.
- Procedure: the noise-free arm is run first and C1, C2, C3 are evaluated before any noisy arm. C0/C1/C2 failure → stop, find the bug, fix (amendment), rerun. C3 failure → stop and inspect the generator (C0 identity, weights, scheme, sign); if a bug is found → fix (amendment) and rerun; if none is found → record the departure in AMENDMENTS.md, continue, and report C3 as failed (the departure is then itself a result). C4/C5/C7 failures are reported; a C4 failure in R6 blocks the rule (section 7).

## 9. Resources
CPU only, no GPU. Reference environment `<repo>/envs/reference/.venv/bin/python -I -B`, PYTHONDONTWRITEBYTECODE=1, `nice -n 15`, one thread per process. Noise-free arm: one process. Noisy arms: four processes in parallel (R12, R6, R4, G6), at most 4 at any time; expected RSS < 0.9 GB per process, < 4 GB in total. Scratch in `work/` under this folder (deleted afterwards). Pilot for timing only (n = 50 per type, groups A and L2, arm R6): wall time and RSS read from `/usr/bin/time -v`, its outputs deleted unread. If the pilot projects > 30 min wall or > 0.9 GB per process, n is reduced by an amendment. `free -g` recorded before the full run; wall time in `run_full.log`.

## 10. Limitations fixed in advance
Single-channel Rician noise (a multi-channel, parallel-imaging magnitude floor is higher at the same σ; R4 is the only proxy for this); no partial volume, T2 heterogeneity, motion, eddy currents or denoising; 12 voxel types; d_iso fixed at the true 3.0; lesion ODI unchanged; large-ROI limit; tortuosity with the true ν. Whether the ADNI fits used the same fitter settings is not checked here.

## 11. Deliverables
PLAN.md, PLAN.sha256, `code/`, `out/results.json`, RESULTS.md (numbers with their fields, checks, selected sentence), MANUSCRIPT_SENTENCES.md (both sentences with slots and filled values), AMENDMENTS.md (if any), `pilot.log`, `run_full.log`.
