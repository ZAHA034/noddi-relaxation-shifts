# NOTES — feasibility checks behind PLAN_draft.md (2026-12-11)

No outcome was computed. Only headers, shapes, key names, logs and the environment were inspected; one timing ran on a synthetic scheme without data.

## Environment
- `dmri_cov/envs/reference/.venv/bin/python -I -B` imports AMICO 2.1.1 (numpy 2.5.3, scipy 1.18.1, nibabel 5.4.2); `uv.lock` sha256 `bb0739127d6ba65878b7788cb7519d0a83bdb9a08645fbda6b19c51b4f8ad1a5`.
- Models in `amico.models`: StickZeppelinBall, CylinderZeppelinBall, NODDI, FreeWater, VolumeFractions, SANDI. No multi-TE model. `models` is compiled, so AMICO's dictionary coefficients are not reachable without re-implementing the fit; E2 therefore splits the signal with AMICO's synthesis classes at the fitted values, and the difference to AMICO's own dictionary fit goes into the residual (control D2 bounds it).
- NODDI grid of AMICO 2.1.1: 12 intra-neurite fractions 0.10–0.99, 12 ODI values 0.03–0.99; dPar 1.7e-3, dIso 3.0e-3 as set by the paper.
- `envs/` holds only `reference`; dmipy is not installed (listed in `PINS.md` for the optional `ext` group).
- Timing (synthetic 64-measurement scheme, 1 thread): `NODDIIntraCellular._synth_meas_watson_SH_cyl_neuman_PGSE` 1.7 ms per call; `NODDIExtraCellular._synth_meas_watson_hindered_diffusion_PGSE` 0.02 ms per call. For a BVECTOR scheme AMICO assumes δ = Δ = 29.7 ms; the fitter's kernels use the same convention, so the split matches the fitter.

## Data inventory (headers and metadata only)
- DWI of TE 72, 102, 132 ms, all three participants: 84 × 84 × 48 × 64, 2.5 mm, float32, TR field 5.8 s. b-values: 4 × 0, 30 × 700, 30 × 2000.
- `remeasure/wong/<sub>/DONE.json`: every series except TE62 was registered on its own FA (`own_<series>/` holds its mask, fits, warp and ROI table).
- Stored AMICO log (sub-01, TE62): 94,331 brain voxels fitted in 2 s with 8 threads (about 16 thread-seconds per volume).
- `rev_v17q/mte/wk/<sub>_<series>.npz`: `idx` (37,253 template voxels), brain, f2valid, extvalid and maps; `rev_v17q/mte/wk/<sub>/<series>_to_ref.mat` rigid matrices exist for all nine non-reference series.
- `rev_v17q/nf/wk/std_<sub>_<series>.npz`: keys include `kb_L1_NDI`, `raw_NDI` (single-TE fits at the template voxels, per noise-floor variant).
- `public_repo_v40/analyses/65_regions_as_surrogate_groups/out/nfcorr_results.json`: `slope_summary` with keys `raw`, `kb_L1_primary`, …
- `public_repo_v40/analyses/64_noise_floor_correction/out/sigma.json`: per series `sigma_E1`, `sigma_E2`, `s0_wm_median`, SNR fields.

## Feasibility judgements
- E2: feasible as drafted. Split cost about 2–3 ms per voxel (one intra-neurite call, a few extra-neurite calls); refits about 10 s per volume at 2 threads; about 13 min per participant × TE.
- E1, full multi-echo NODDI (directional, all parameters free): not feasible in about two days (no multi-TE model in AMICO, no dmipy, a directional joint fitter across eight series with different b-vectors and its validation would be new code).
- E1r (shell means, orientation dispersion and direction fixed from the TE62 fit, five parameters): feasible in about 1–1.5 days; cost dominated by the joint fit (about 30 ms per voxel with three starts).

## Risks seen in advance (for the reviewer)
- Frame of AMICO's `fit_dir` against the scheme: a mismatch would show in control D2 (and the 90° mutation must fail D2).
- AMICO's dictionary is discrete (fraction step about 0.08); small changes such as P2 (−0.046 logit at TE 72) may be returned with some attenuation. Control F measures this at matched sizes.
- Voxels with NDI 0 or FWF 1: the split is still defined; logit-based maps keep fractions at least 1e-4 from the bounds.
- E1: one receive scaling across series is an assumption (analysis 67 found its CSF reference decaying); sensitivity S-b frees the per-series gain.
