# PLAN — D9: does the intra-neurite signal of Eq. (6) decay with an intra-neurite T2 in real multi-TE data?

Written 2026-12-02 (server clock; `PLAN.sha256`) **before any D9 quantity was computed**. Approved by the author in chat on 2026-12-02 («D9 승인»).
Grade: post hoc / exploratory (defined after the ADNI results and the in-project design review; design DESIGN_v22.md 11-9). Three participants: description, not inference. It changes no earlier result file.

## 1. Question
Eq. (6) of the manuscript says that b0 · (1 − FISO) · NDI, the intra-neurite signal, carries the intra-neurite T2 weighting exp(−TE/T2,in) and no extra-neurite T2. If so, across the eight TEs of the multi-TE series (62–132 ms, fixed diffusion timing) ln S_in falls linearly with TE at slope −1/T2,in, with T2,in near the white-matter intra-neurite values used in the paper (70–95 ms prior; 82.5 ms central), and the extra-neurite signal b0 · (1 − FISO) · (1 − NDI) falls faster (T2,en < T2,in). This is the only real-data check of Eq. (6) available without new acquisitions.

## 2. Inputs (nothing else is opened; reads logged in `read_log.jsonl`)
- Voxel arrays already resampled to FMRIB58 by the noise-floor reanalysis (`../../rev_v17q/nf/wk/std_<sub>_<series>.npz`): `raw_S0` (uncorrected mean b0 of the series), `<variant>_NDI`, `<variant>_FWF` for the variants `kb_L1` (noise-floor-corrected fit, PRIMARY) and `raw` (uncorrected fit, secondary), at the skeleton ∩ JHU-label voxels `idx`.
- The COMMON voxel mask and units of that reanalysis: `../../rev_v17q/mte/wk/<sub>_<series>.npz` (brain, f2valid, extvalid), `mte_lib.valid_mask` · `common_mask` · `label_stats` · `unit_table` (min 10 voxels), the JHU atlas of the repository, 27 units.
- For the CSF reference (§3): in each series' native space, `nodif_brain_mask.nii.gz`, `b0_mean.nii.gz` and `f2_<series>_FWF.nii.gz` of `dmri_work/remeasure/wong/<sub>/[own_<series>/]` (derived maps, not the DWI).

## 3. Quantities
Per participant × series × unit (ROI mean over the COMMON voxels of the voxel-wise products, as `posthoc_b0.py` does for ADNI):
S_t = mean[b0 (1 − FWF)], S_in = mean[b0 (1 − FWF) NDI], S_en = mean[b0 (1 − FWF)(1 − NDI)], S_iso = mean[b0 FWF].
**Receive-gain reference (PRIMARY)**: the series' CSF signal S_csf = median b0 over native brain-mask voxels with FWF ≥ 0.9 (≥ 100 voxels, else the participant × series is NA), assumed T2,csf = 1500 ms. Normalized: ln(S_in / S_csf) has TE slope −(1/T2,in − 1/T2,csf), so T2,in = 1 / (−slope + 1/1500). Secondary: no normalization (slope −1/T2,in directly; assumes the same receive gain in every series). Sensitivity: T2,csf 1000 and 2000 ms.
Slopes: OLS of ln S on TE over the eight TEs (repeats TE62R2 · TE132R2 excluded), per participant × unit. T2 = 1 / R2 where R2 > 0; units with R2 ≤ 0 are counted and reported as «no decay».
Outcomes (each for S_in, S_en, S_t, S_iso; variant kb_L1 primary, raw secondary):
O1 median T2 over the 3 × 27 participant × unit values and its interquartile range; O2 per-participant medians; O3 share of units with R2 ≤ 0; O4 median of T2,in / T2,en within units.

## 4. Reading (fixed now)
PRIMARY (kb_L1, CSF-normalized, T2,csf 1500 ms): **«consistent with Eq. (6)»** if the pooled median T2,in lies in [60, 110] ms **and** the pooled median T2,en is below the pooled median T2,in; otherwise **«not consistent»**, reported as found. If the CSF reference is NA for more than one participant, the primary reading switches to the non-normalized route and says so. The secondary routes are described, never substituted for the primary reading. Nothing is excluded after seeing values.

## 5. Failure controls (each can fail)
C1 the unit means of NDI and FWF computed here equal those in `../../rev_v17q/nf/out/roi_kb_L1` and `roi_raw` (tolerance 1e-6) — same voxels, same units. C2 synthetic: voxel arrays built from the signal model with known T2,in 82.5 · T2,en 52 · T2,iso 1000 ms (NDI and FWF computed by Eqs. 3 and 1 at each TE, exact) return T2,in 82.5 ± 0.5 and T2,en 52 ± 0.5 ms through the same code; a planted gain jump of ×1.2 at TE 102 changes the non-normalized slope and leaves the CSF-normalized one unchanged.

## 6. Outputs
`out/results.json` (all numbers), `out/RESULTS.md` (tables, the reading), `read_log.jsonl`. Runtime: seconds, CPU, `dmri_cov/.venv` python, memory < 2 GB.
