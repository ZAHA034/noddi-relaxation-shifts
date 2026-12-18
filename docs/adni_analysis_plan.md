# ADNI branch — analysis plan (English translation)

> English translation of `decomp/adni/ANALYSIS_PLAN.md` (SHA-256 6a5e892208ad762e90b00dad9ac72f545611f77913a4134a00082d4f5778bd9d), checked by script for numbers and identifiers. The Korean file is the record, and the code reads it; where the two differ, the Korean file governs.

# ADNI branch — analysis plan (white-matter hyperintensities · diagnostic groups, within a single-TE scanner group)

동결: 예 (frozen: yes)

Version: 2 (2026-11-30). Location in the repository: `decomp/adni/ANALYSIS_PLAN.md`.

Manuscript section and supplement numbers (e.g., manuscript 2.4, 5.4, supplement S-M2, S-M6, S-M13, Table S11) follow the manuscript version of 2026-11-28. The numbers changed in later manuscript versions.

This document is the full analysis plan of the ADNI branch (G2). Scanner groups, who is included, scanner-group size, feasibility tier and diagnosis matching were already fixed by Sections 1–5 of
`decomp/adni/GROUPING_RULE.md`, and this plan follows them as they are (it neither changes nor restates them).
What this plan newly sets are the items that Section 6 handed over: predictions and reading, segmentation of white-matter hyperintensities (WMH), registration, ROI, statistics, outputs.

The plan is frozen by changing the value of the «동결» (frozen) line at the top to «예» (yes) and committing. Before that commit, `pipeline.plan_frozen()` is false, so
the ROI step does not run and the white-matter NODDI medians in the scanner-group summary are masked. (Nowhere else in this document is the same text as that line written,
because `plan_frozen()` becomes true if that text appears anywhere in the file.)

분석 고정 값 (analysis fixed values): SEGCSVD_THR=0.35 · TRUENET_THR=0.5 · TRUENET_LIBERAL_THR=0.1 · RIM_MM=3 · RIM_SENS_MM=6 · PV_MM=10 · SUPERSAMPLE=3 · F_WMH=0.5 · F_WMH_CORE=0.9 · F_NAWM=0.9 · F_CSF_MAX=0.1 · MIN_WMH_VOX=10 · MIN_WMH_VOX_SENS=50 · MIN_NAWM_VOX=1000 · MOTION_REL_MAX=1.0 · MASK_COVER_MIN=0.95 · REG_FLAG_Z=3 · REG_RANDOM_N=20 · REG_RANDOM_FAIL_MAX=2 · SYNTHSEG_QC_MIN=0.65 · UCD_RHO_MIN=0.7 · CLIP=1e-4 · T2_IN_MS=82.5 · T2_EN_MS=52 · CI_PRIMARY=0.975 · CI_SECONDARY=0.9875 · CI_OTHER=0.95 · BOOT=10000 · SEED=8141 · K_CELL=5 · REG_DICE_MIN=0.7 · REG_TRANS_MAX_MM=40 · REG_ROT_MAX_DEG=30 · REG_NMI_GAIN_MIN=0 · PRED_LES_T2_IN_MS=71 · PRED_LES_T2_EN_MS=149 · PRED_REF_T2_IN_MS=69 · PRED_REF_T2_EN_MS=60 · PRED_PV_LO=0.65 · PRED_PV_HI=0.80 · PRED_X_LO=-0.23 · PRED_X_HI=-0.87 · PRED_X_REF_B=-1.22 · PRED_TE_MS=71 · WMH_MODE=liberal-segcsvd · SEGCSVD_LIBERAL_THR=0.1 · REG_METHOD=normmi · EXCL_DIFF_PP=10 · BULK_SVD_PCT=9.84

(The «분석 고정 값» line must equal the constants of the same names in the analysis code. A test compares the two and fails if only one side changes —
the same scheme as the «고정 값» (fixed values) line of GROUPING_RULE.)

Added to the line in draft 2: the exclusion-proportion difference criterion EXCL_DIFF_PP (3-2), the reported bulk T2 difference BULK_SVD_PCT (10-4; (113.03 − 102.9)/102.9), four automatic registration pass limits (item 0 of 5-3), the lesion band constants (10-5; computed by `adni_stats.lesion_band`, and a test recomputes −0.23 · −0.87 · −1.22 and compares them), and three choices
WMH_MODE · SEGCSVD_LIBERAL_THR · REG_METHOD (the code refuses the corresponding step if these three are not in the line). SEGCSVD_LIBERAL_THR = 0.1 is a value set without looking at ADNI data (4-1).
TRUENET_THR · TRUENET_LIBERAL_THR are not used in this analysis (kept so that the comparison test stays in place).

## 1. Aim and scope of claims

### 1-1. Aim

In the signal model of the manuscript (Section 2), the NODDI metrics at one TE are signal fractions weighted by compartment relaxation. The gap pointed out by a co-author is
patient data. The ADNI branch applies the manuscript's rules and relaxation sensitivity values (Section 2.4, 5.4) to patient data as set in advance:

1. Within-person contrast: the difference between WMH and normal-appearing white matter (NAWM) in the same person.
2. Diagnostic-group contrast: the NAWM difference between cognitively normal (CN) · mild cognitive impairment (MCI) · dementia (Dementia) (the difference within WMH is exploratory).

For each contrast, (a) whether the direction agrees with the model's prediction and (b) whether the difference is of a size that «compartment T2 differences alone» could produce are read with the relaxation sensitivity value
(d/TE).

### 1-2. Claims this branch can support

- Within one protocol (ADNI4 Prisma, scanner-group TE, expected 71 ms), the direction and magnitude of the apparent NDI · FWF differences between WMH and NAWM and of the NAWM differences between diagnostic groups
  (participant-level estimates and confidence intervals).
- For each difference, the compartment relaxation difference that alone would produce that difference (the difference in R2,en − R2,in, s⁻¹) and its T2 equivalent (with the compartment assignment stated), and
  whether it is larger or smaller than the T2 differences reported in the literature: «a size that relaxation alone can explain» or «requires a relaxation difference larger than
  reported». This is a statement about the **upper bound** of the share that relaxation can take. It is not about how much relaxation actually takes.
- Whether the direction agrees with the model prediction. However, for the direction of lower NDI, relaxation (lengthening of tissue-compartment T2) and fraction (loss of neurites) predict the same direction,
  so agreement in NDI direction cannot separate the two (Section 10). For FWF the two explanations predict different directions, so it is read separately (10-3).

### 1-3. Claims it cannot support (not written in the manuscript text)

- A causal claim that some part of a difference is due to relaxation. T2 was not measured and there is one TE.
- Conversely, a claim that a difference is neurite loss · free-water increase (what the reading rules of manuscript 5.4 block).
- A real-data test of Proposition 4 (site × group residual) and its covariate corollary. In tier C there is no TE difference, so this term is 0. The sentence of manuscript 5.3,
  «Neither Proposition 4 nor its covariate form was tested with real data», stays true as it is.
- Real-data evidence that logit NDI is better than the raw scale for between-person comparison.
- Generalization to other scanners · TEs. Scanner groups with fewer than 20 people (the MSV25 name family, about 18 people) are reported as counts only, without values, per Section 3 of GROUPING_RULE.
- Explaining ODI differences by relaxation (in the signal model relaxation does not move ODI — manuscript 2.3).
- Causal · disease-mechanism claims linking diagnosis with WMH · NODDI, and clinical prediction claims.

## 2. Handling of the feasibility tier

- The official tier is read once all scanner groups are done, by running the rules of Section 4 of GROUPING_RULE once on the sidecars left in the output folders (main.json · main.bval · ready.json)
  (CODE_SPEC module M1, calling the grouping · tier functions of `protocol_summary` as they are). This plan does not set the tier in advance.
  The analysis code reads the value of that tier report and runs only the sections for that tier.
- Expected: tier C (grounds in Section 1 of the handoff document). If the result differs from the expectation, the corresponding section below runs. The decision rules and numbers are not changed.

| Official tier | What runs in this plan |
|---|---|
| C (expected) | All of Sections 3–14, separately for each scanner group of 20 or more people. Scanner groups are not pooled. Results only as «direction agreement and upper bound» |
| B | All of C (for each of the two scanner groups) + 2-1. The two-TE contrast is direction only. **The code for 2-1 is written only after the official tier comes out as B** |
| A | All of C (per scanner group) + 2-2. Results only as «direction agreement and upper bound» (last paragraph of Section 4 of GROUPING_RULE). **The code for 2-2 is written only after the official tier comes out as A** |
| D | Not analyzed. Counts only (dropped from G2) |

### 2-1. What is added in tier B (two-TE contrast, direction only)

In the two scanner groups chosen by Section 4 of GROUPING_RULE (TE_short, TE_long), the logit NDI difference d of the family-1 (primary) contrasts H1 · H2 is computed per scanner group.
- Prediction: if the compartment relaxation difference is the same in the people of the two scanner groups, the relaxation component is proportional to TE, so d(TE_long) is more negative (ratio d_long/d_short ≈
  TE_long/TE_short). If the difference is fraction only, the two d are equal on the logit scale (Proposition 3). (The code for this section does not exist yet. Unreviewed draft functions are kept apart in `decomp/adni/adni_stage_ab_unused.py` and are not called anywhere in the analysis path. If the official tier comes out as B, they are reviewed against the text of this section and then used.)
- Reading: if the 97.5 % interval of d_long − d_short lies entirely below 0, «direction consistent with a relaxation component»; if entirely above 0, «opposite direction»; if it
  straddles 0, «cannot be determined». Because scanner model · diffusion timing · cohort composition · WMH severity change together with TE (manuscript 5.4 «timing follows
  TE»), magnitude and attribution are not read.

### 2-2. What is added in tier A (TE meta-regression)

The contrast estimates d_g and standard errors of the scanner groups of 20 or more people are treated as known values (grounds in Section 3 of GROUPING_RULE), and a weighted linear
regression on scanner-group TE is run. The slope is the relaxation component (an estimate of Δ(R2,en − R2,in), confounded with vendor · timing), and the intercept is the extrapolation to TE → 0. The caveats of the manuscript 5.4 «Model»
paragraph (the extrapolation has a large standard error, and vendor and TE are confounded) are written as they are. Reading is limited to direction agreement of the slope sign and the range of the intercept. (The code situation is the same as in 2-1: `adni_stage_ab_unused.py`.)

## 3. Participants · exclusions · QC (rules fixed now)

### 3-1. Participants

**Analysis sample (one sentence)**: the 475 participants whose processing finished, among participants for whom the earliest session with a usable diffusion series and FLAIR was chosen and whose diffusion series with the most diffusion-weighted volumes in that session carries a target protocol name
(Prisma «Axial MB DTI … (MSV21)», Skyra «Axial MB Level 2 dMRI … (MSV25)»; scanner model included); this is not all ADNI4 participants or all available participants. Scanner groups are formed by Section 1 of GROUPING_RULE (the scanner-model text was brought into two forms, «prisma fit» and «prisma», by the 2026-11-30 matching rule of Section 8), and the two scanner groups of 20 or more people are each analyzed separately (not pooled; tier C). Results come out as one set per scanner group.

Sessions chosen by Section 2 of GROUPING_RULE that were processed as main-processing targets (ADNI4 Prisma «Axial MB DTI PA (MSV21)» and the MSV25 name family).
Analysis is done only in the scanner groups of 20 or more people of Section 3. The WMH masks of all sessions are made from FLAIR by the method of Section 4 (ADNI4 has no
masks), and this is flagged per scanner group (end of Section 2 of GROUPING_RULE).

### 3-2. Exclusion rules (applied from the top, counts taken at each step)

| No. | Rule | Grounds |
|---|---|---|
| E1 | Processing failure (`FAILED`), or any of b0 · mask · NDI · ODI · FWF · FA · MD · flair · t1 · main.json · ready.json missing from the output folder | Analysis inputs |
| E2 | No reverse phase-encoding image (has_rev false in ready.json) — topup did not run, so susceptibility distortion is left in b0 and the maps | Prerequisite for FLAIR registration |
| E3 | Mean eddy relative motion (mean of the second column of eddy_movement_rms) > MOTION_REL_MAX = 1.0 mm | Fixed threshold. The scanner-group quartiles seen in the processing summary (0.26–0.39 mm) are recorded in 15-3 |
| E4 | SynthSeg failure, or the general white-matter item of the SynthSeg QC score < SYNTHSEG_QC_MIN = 0.65 | Billot et al. 2023, PNAS 120:e2216399120, Materials and Methods «Automated QC Module»: failure if the predicted Dice is below 0.65 (a value set with a validation set). That value was set on SynthSeg+ (`--robust`) output; here the same value is used on SynthSeg 2.0 (no `--robust`) output (Section 16) |
| E5 | WMH tool (segcsvd) failure (no output · grid mismatch). WMH of 0 is not a failure | The NAWM definition needs the probability map |
| E6 | Registration QC failure (5-3) | |
| E7 | The diffusion brain mask covers < MASK_COVER_MIN = 0.95 of the cerebral white matter moved into diffusion space | Mask QC |
| E8 | NAWM ROI below MIN_NAWM_VOX = 1000 diffusion voxels | For anomaly detection (normally tens of thousands) |

- Extra conditions per analysis: analyses that use WMH (H1 · H3 · WMH exploratory) include only people with WMH ROI ≥ MIN_WMH_VOX = 10 diffusion voxels. Diagnostic-group contrasts include only people whose
  diagnosis was matched by Section 8 (Section 5 item 3 of GROUPING_RULE: without a diagnosis, a person enters only the within-person contrasts).
- Counts for exclusions · per-analysis conditions are taken by diagnostic group (cells below 5 masked). If exclusion proportions differ between diagnostic groups, this is written in the results text.
- **Judging «differ» for exclusion proportions (fixed, EXCL_DIFF_PP = 10)**: for each diagnostic group (CN · MCI · Dementia; «no diagnosis» excluded), «overall exclusion proportion» = 100 × (1 − E8 row ÷ start row). Among two or more groups that can be shown,
  if the largest difference between two proportions is 10 percentage points or more, «differ». **Reported only, not tested.** A proportion is given only when the start cell is 5 or more and the excluded count is 0 or 5 or more (cells of 1–4 people are masked as «<5», so they must not be
  back-calculated from proportions). A group for which it cannot be given is written as «proportion not given because a cell is below 5». Sentence that must be in the results text: when «differ» —
  «The proportion of participants excluded by the rules differed between diagnostic groups by 10 percentage points or more (largest difference X points; CN a %, MCI b %, Dementia c %); counts are in the inclusion flow. This is reported, not tested; a difference in who is excluded may bias the group contrasts.»
  when not — the same sentence with «by less than 10 percentage points». Computed by `adni_analysis.exclusion_by_group`, printed under table T2.
- The eddy outlier-slice record is not kept (the processing version used eddy default options, no `--repol` · only motion kept in the output folder), so it cannot be used for QC.
  This is written as a limitation.
- Two people in pilot batch 90 were processed with a version from before T1 · FLAIR · b0 were kept, so they fall under E1. They are not reprocessed and are excluded under E1 (decided in draft 2).

### 3-3. Eye check (author only · in writing only)

All people flagged by automatic QC, and REG_RANDOM_N = 20 people drawn with a fixed seed from those not flagged, are viewed by the author in FSLeyes (5-3).
Results are recorded only as item numbers and yes/no text, and screen captures · photos are not sent anywhere (OPS_RECORD rule). The eye-check list
carries no diagnosis (diagnosis matching runs after the QC decisions are recorded — Section 14).

## 4. WMH segmentation

### 4-1. Tools

| Role | Tool | Version · settings (fixed) |
|---|---|---|
| Main · the only one (fixed, WMH_MODE=liberal-segcsvd) | segcsvd_WMH (Gibson et al., Hum Brain Mapp 2024) | A version unpacked from the container (run directly on CPU without the container; only one path and one line with the `thr_` file name changed — «modified version»; sha256 of the 15 weight files in Section 16) · input FLAIR + SynthSeg 2.0 (CSF included, as in the README) · the output probability map `seg_wmh` binarized at SEGCSVD_THR = 0.35 (the README example value · not tuned on ADNI data) · other README arguments (e.g., «96,128») as in the README example |
| NAWM exclusion mask (fixed) | The same probability map | A wide mask of voxels with probability ≥ SEGCSVD_LIBERAL_THR = 0.1 (so that weak lesions · borders missed by the WMH binarized at 0.35 do not mix into NAWM). **0.1 is a value set without looking at ADNI data** (grounds: taken from the wide threshold of TrUE-Net for the same role, TRUENET_LIBERAL_THR = 0.1; segcsvd probabilities are calibrated differently, so whether this value is suitable has not been confirmed). Not changed after looking at the data |
| Not used | FSL TrUE-Net | Not installed (it is not in the FSL used for the manuscript, and union · intersection sensitivity analyses of two tools · swapping tool roles were the proposal of draft 1). The constants TRUENET_THR · TRUENET_LIBERAL_THR remain in the «분석 고정 값» line to keep the comparison test against the code constants, but are not used in this analysis |

- SynthSeg is run on FLAIR (used jointly for the segcsvd input · the tissue labels of the Section 6 ROIs · the brain mask of the Section 5 registration). The QC score is produced with `--qc`.
  The version (the FreeSurfer version or the standalone SynthSeg version) and command options are written in Section 16 after installation.
- All segmentation outputs are kept on the native FLAIR grid (segcsvd output is on the FLAIR grid · if on another grid, it is brought onto the FLAIR grid by nearest-neighbor · linear interpolation and counted under E5).
- Tools · thresholds are not changed after looking at ADNI data. The timing measurement (step 0 of Section 14) looks only at time · failure counts.

### 4-2. Volume agreement with an external reference (aggregate summary)

- Reference: TOTAL_WMH of ADNI's UC Davis WMH table (UCD_WMH). Rows are matched by the same participant (RID) · the same scan date (the column names of the table are confirmed
  from the header row only).
- Report: number matched, Spearman ρ between segcsvd volume (ml) and TOTAL_WMH, Lin's concordance coefficient of log volume, median and
  quartiles of the volume ratio (tool/UCD). Produced at the QC stage, without diagnosis attached.
- Rule (fixed): if ρ < UCD_RHO_MIN = 0.7, all analyses that use WMH (H1 · H3 · WMH exploratory) are downgraded to exploratory in reporting. Since there is one tool, there is no swapping
  of tool roles. If the number matched is below 20 or ADNI4 sessions have no UCD values, «agreement cannot be checked» is written and the analyses stay as they are.
- 0.7 is a conservative lower limit set by this plan (set before seeing results).

## 5. FLAIR → diffusion-space registration

### 5-1. Method

The reference image on the diffusion side is the mean b0 in the output folder (mean of the topup-processed `hifi_b0`, on the same grid as the diffusion maps).
1. Initialization: `flirt -in b0 -ref FLAIR -dof 6 -cost normmi` (the executable of FSL 6.0.7.23 used for the manuscript, used read-only). The method is fixed at REG_METHOD=normmi: **mutual information with 6 degrees of freedom only; boundary-based registration (BBR) is not used** (grounds: processing time and synthetic phantom results). If the eye check fails in item 3 of 5-3, no other registration method is tried.
2. FLAIR → b0 by the inverse matrix (`convert_xfm -inverse`).
3. Binary masks in FLAIR space are moved into diffusion space as **partial-volume fractions**: for each diffusion voxel, SUPERSAMPLE³ = 27 sub-points are moved into FLAIR space and their nearest-neighbor values are averaged
   (FLIRT's trilinear looks at only one point, the voxel center, so it does not give fractions from 1 mm → 2 mm). The FLIRT matrix → world-coordinate matrix
   conversion uses the same formula as fslpy `fromFlirt` and is compared by a test.
- The diffusion maps are not resampled (analysis is on the native diffusion grid).

### 5-2. What was not chosen and why

- Via T1 (b0 → T1 epi_reg + FLAIR → T1): resampling · steps increase and the errors of two registrations accumulate. T1 is not used in the analysis (kept only).
- Boundary-based registration (BBR): not used (5-1). On the synthetic phantom, mutual information with 6 degrees of freedom recovered the planted transform, and BBR was tilted by 2–5°. Which is more accurate on real images is not known; the eye check of 5-3 decides.
- Nonlinear registration: the distortion left after topup is small, and rigid-body (6 dof) was judged sufficient for within-person comparison. Nonlinear registration risks pulling WMH borders toward b0 intensity.

### 5-3. Registration QC (pass/fail rules, fixed now)

0. Automatic pass limits (fixed, catching only clear failures): Dice between the FLAIR brain mask moved into diffusion space and the diffusion brain mask ≥ REG_DICE_MIN = 0.7, translation of the registration transform ≤ REG_TRANS_MAX_MM = 40 mm,
   rotation ≤ REG_ROT_MAX_DEG = 30°, and NMI of the registered FLAIR and b0 not lower than with alignment from header information alone (NMI gain ≥ REG_NMI_GAIN_MIN = 0). If any one is exceeded, that person fails (E6).
   These numbers were set without looking at ADNI data and are not changed after looking at the data. The pass limits are not meant to judge precision (that is the job of 1 · 2 below).
1. Automatic metric: registration cost = 2 − NMI (normalized mutual information NMI of the registered FLAIR and b0; larger is better, so it is turned into a value where smaller is better) and cerebral white-matter coverage (E7). If the cost exceeds the scanner-group median + REG_FLAG_Z = 3 × (1.4826 × MAD),
   the person is «flagged». This threshold is relative to the scanner-group distribution but is set without looking at NODDI values or diagnosis.
2. Eye check by the author (in writing only): all flagged people + 20 random people drawn with a fixed seed from those not flagged. Items (yes/no): (a) does the lateral-ventricle edge
   match the ventricle border of b0 within one diffusion voxel, (b) do the upper and lower borders of the corpus callosum match, (c) is the cerebral cortex border free of misalignment
   over a wide extent. If any is «no», that person fails (E6).
3. If failures among the 20 random people exceed REG_RANDOM_FAIL_MAX = 2 (3 people or more), the registration check is taken as not passed. **What to do then (set in advance)**: no other registration method is tried (the method is not changed after seeing results).
   Within-person WMH analyses (H1 · H3 · WMH exploratory · 10-5 band reading) are downgraded to «exploratory» in reporting, and the number of failures (exact count, x of 20) is written in the results text. Diagnostic-group NAWM contrasts (H2 · H4–H6) are read as they are, with the same number of failures written alongside. This decision and its reasons are written in Section 18.
4. The number of registration failures per diagnostic group is reported alongside at the results stage (below 5 masked).

### 5-4. Positive control (pipeline gate)

At the end of the QC stage, the median of the within-person WMH − NAWM MD difference is examined. That WMH has higher MD than NAWM is an established observation, and it is not a prediction
target of this plan (NDI · FWF). If the median is 0 or below, it is taken as a registration · ROI error and the work stops (no NODDI results are produced). Any change made is recorded in Section 18.

## 6. ROI definitions

All masks are made in FLAIR space (SynthSeg labels and segcsvd output), moved by item 4 of 5-1 into diffusion-space fraction maps (f), and then the diffusion-space rules are
applied. The diffusion maps (NDI · ODI · FWF · FA · MD) are not used to choose ROIs (white-matter definitions such as FA > 0.3 are not used, because WMH lowers FA).

| ROI | Definition in FLAIR space | Rule in diffusion space |
|---|---|---|
| WMH (main) | main-tool WMH ∖ (cortex · ventricle · CSF · cerebellum · brainstem SynthSeg labels) | f_WMH ≥ F_WMH = 0.5 · f_CSF ≤ F_CSF_MAX = 0.1 · inside the diffusion brain mask |
| NAWM (main) | SynthSeg cerebral white matter (2 · 41) ∖ {Euclidean distance ≤ RIM_MM = 3 mm from the wide mask of segcsvd probability ≥ SEGCSVD_LIBERAL_THR = 0.1} | f_NAWM ≥ F_NAWM = 0.9 · inside the mask |
| CSF (auxiliary) | ventricles (4 · 5 · 43 · 44 · 14 · 15) ∪ CSF (24) | only for computing f_CSF |
| Periventricular / deep (secondary) | WMH and NAWM each split by distance from the lateral ventricles (4 · 5 · 43 · 44) ≤ PV_MM = 10 mm / > 10 mm | rules above + distance band |

- Wide mask and rim: NAWM excludes places with probability 0.1 or more and their 3 mm rim (so that weak lesions missed by the WMH binarized at 0.35 and partial volume at borders do not mix into NAWM).
  3 mm corresponds to 1.5 diffusion voxels (ADNI4 Prisma 2 mm isotropic expected — checked from the sidecars). The «penumbra» of WMH can reach farther than this, so
  6 mm is kept as a sensitivity analysis (S3).
- A WMH fraction of 0.5 takes in border voxels and pulls WMH values toward NAWM (toward a smaller difference, conservative). A 0.9 core WMH is kept as a sensitivity analysis (S4).
- The 10 mm of the periventricular / deep split is a distance-from-ventricle rule (this plan's definition). Contrasting WMH and NAWM within the same distance band
  reduces how much differences in location (fiber composition) mix into the contrast. This contrast is used as a location sensitivity analysis of H1 (S5).
- The value of each ROI is the simple mean of the diffusion voxels that pass the rules (no weighting). The voxel count is also kept.

## 7. Measures and coordinates

- Maps: NDI (ν), ODI, FWF (f, the manuscript's FISO), FA, MD — those in the output folder as they are (AMICO 2.1.1, dPar 1.7e-3, dIso 3.0e-3; dtifit).
- The convention of manuscript S-M6 as it is: transform **after** taking the ROI mean. x = logit NDI, logit FWF, y = logit FWF − ln NDI. Fractions are
  clipped to [CLIP, 1 − CLIP] = [10⁻⁴, 1 − 10⁻⁴]. The number of person × ROI cases hit by clipping is reported.
- Family-1 (primary) · family-2 (secondary) outcomes are x and logit FWF. y is descriptive only (manuscript 4.1: the parallel shift of y does not hold in AMICO output). ODI · FA · MD on the raw scale, descriptive.
- The mean before transformation (above) is the main one, and the value from transforming each voxel and then averaging is kept as a sensitivity analysis (S7). The sentence of manuscript S-M6, «transforming after averaging heterogeneous tissue makes the parallel shift
  approximate», also applies to this branch.

## 8. Diagnosis · covariates

### 8-1. Diagnosis matching

Section 5 of GROUPING_RULE is implemented **as it is**: (1) same RID · imaging visit code = DXSUM VISCODE2 (if several, the row whose EXAMDATE is closest to the
scan date), (2) if none, the closest row within ±90 days (DX_WINDOW_DAYS) for the same RID (if tied, the earlier one), (3) if neither, no diagnosis. DIAGNOSIS only 1 · 2 · 3;
rows with blanks · values outside the dictionary are treated as absent rows. Counts per path (1 · 2 · 3) are reported per scanner group.
- Grouping of diagnostic categories (what Section 5 of GROUPING_RULE handed to the plan): the three categories are kept as they are. CN = 1, MCI = 2, Dementia = 3. Not merged.
- If there is no table of imaging visit codes (including when the IDA search CSV has no visit column), everyone is matched by (2) (the ±90-day rule) — this is set in advance (draft 2). If there is one, (1) is used, and which path was used is reported through the per-path counts.
- RID is the trailing digits of the participant ID (RRRR of NNN_S_RRRR). If DXSUM has a PTID column, matching is by PTID, and rows that disagree with RID are counted.

### 8-2. Covariates

- Age (at scan, years, centered on the scanner-group mean) and sex. Source: the demographics table (birth year · month and sex in PTDEMOG — column names to be confirmed).
- Center: the first three digits of the participant ID (ADNI center number). Center numbers are not printed in outputs.
- Why and how center is included:
  - In tier C there is one TE, so the site × group residual of manuscript Proposition 4 (proportional to ΔTE) is 0, and cross-site adjustment such as ComBat is not needed (not used;
    even if used, it would only preserve group differences, as in manuscript 2.4).
  - However, even with the same model · protocol, levels can differ between centers because of differences in calibration · coils · software versions (in the blinded negative control of manuscript 4.3,
    y needed a site term among ten sites of the same model), and if the diagnostic-group composition differs between centers, this blurs between-person comparison. So the diagnostic-group model includes
    center fixed effects, and standard errors are clustered by center (Section 9).
  - In the within-person contrast, the center level common to the two ROIs of the same person drops out, so no center term is put in the point estimate; only the standard errors are clustered by center.
- Not included: education · APOE · amyloid (unrelated to the measurement question, and they would add reading of new tables), ComBat, intracranial volume (the metrics are not volumes).
  WMH volume and motion only as sensitivity analyses (S6 · S8) — WMH volume may be a mediator between diagnosis and NAWM values, so it is not put in the family-1 (primary) analyses.

## 9. Statistical model (participant level, no pseudo-replication of voxels · ROIs)

One participant gives one value to each contrast (ROI mean → transform). Voxels or ROIs are not used as units of observation.

### 9-1. Within-person contrast (H1 · H3)

D_i = v(WMH_i) − v(NAWM_i), v ∈ {x, logit FWF}. The estimand is the mean D. Intercept-only OLS with CR1 standard errors clustered by center, t distribution with degrees of freedom
G − 1 (G = number of centers). Described alongside: median and quartiles of D, proportion of people with D < 0. As an auxiliary, a center-level bootstrap (BOOT = 10,000, fixed seed)
interval is written alongside (reading uses the CR1 interval).

### 9-2. Diagnostic-group contrast (H2 · H4 · H5 · H6)

v(NAWM_i) = β0 + β_MCI · [MCI] + β_Dem · [Dementia] + β_age · age + β_sex · sex + center fixed effects + ε. OLS, CR1 clustered by center, degrees of freedom
G − 1. Contrasts: β_Dem (Dementia − CN), β_MCI (MCI − CN). No ordinal trend test is done (no spacing between the three categories is assumed).

### 9-3. Implementation

numpy · scipy only (already in the reference environment; the lock file is not changed). Mixed models are not used (they need a new dependency, and center fixed effects +
clustered standard errors serve the same purpose with fewer assumptions). Missing data: complete cases only, with counts reported at each step.

### 9-3a. Raw-scale companion values (descriptive, not used for reading)

For each contrast (H1–H6), the **raw-scale difference** is also produced by the same method (same contrast · same model · same center-clustered CR1 · interval at the same family level): for H1 · H2 · H5 the difference in apparent NDI, for H3 · H4 · H6 the difference in apparent FWF (untransformed ROI means).
These are **descriptive companion values** of the logit results. Direction reading · magnitude reading · sensitivity values · band reading are all done on the logit results only. They form the last column of table T6.

### 9-4. Expected precision (estimate, for reference before computing)

With a between-person SD of within-person D of 0.3 logit and about 450 people analyzed, the standard error of mean D is about 0.014 (97.5 % interval ±0.03). With a between-person SD of NAWM x
of 0.1 logit and about 60 Dementia · about 250 CN, the standard error of β_Dem is about 0.015 (97.5 % interval ±0.035). The diagnostic-group sizes
have not been seen by anyone, so these numbers are assumptions.

## 10. Predictions · reading · relaxation sensitivity values

### 10-1. Reference values of the signal model (control-group T2 of manuscript 2.4, at the scanner-group TE; numbers for TE 71 ms)

Control group: T2,in = 82.5 ms, T2,en = 52 ms (manuscript 2.4, mean of the two subjects of Gong et al.), true NDI 0.46. The change in logit NDI (x) when the compartment T2 values are changed,
d = TE · [Δ(R2,en) − Δ(R2,in)] (Eq. 4, exact), and the logit change of apparent FWF (Eq. 3, true f = 0.10, isotropic-compartment T2 taken as equal in both conditions).
The code recomputes these with the scanner-group TE. Below are the values for TE 71 ms; with the same equations, the TE 70 ms raw-scale values of manuscript Table S11 (−0.030 · −0.011 · −0.170 ·
−0.288) were reproduced as a check.

| Relaxation difference (control → patient / NAWM → WMH) | Source | d (logit NDI) | logit FWF change |
|---|---|---|---|
| T2,en + 9.84 % (extra-neurite compartment only) | Diffuse-pathology level, whole-NAWM T2 in SVD (Brandhofe et al.) — manuscript S-M2 | −0.122 | −0.053 |
| T2,in · T2,en + 9.84 % (both compartments) | Same | −0.045 | −0.096 |
| T2,en × 2.1, T2,in × 1.02 | Focal-lesion level, small end (Lampinen et al. 2019 · 2020, age-related white-matter lesions) — S-M2 | −0.698 | −0.367 |
| T2,en × 3.4, T2,in × 0.77 | Focal-lesion level, large end — S-M2 | −1.221 | −0.432 |
| Both compartments lengthened by the same ratio without limit (limit of the model) | Eq. 4 | at most −0.505 (= TE · (R2,en − R2,in)) | — |
| Only T2,en lengthened without limit (T2,in unchanged, limit of the model) | Eq. 4 | at most −1.365 (= TE / T2,en) | — |

- With the two-compartment assignment, x cannot be lowered by more than TE · (R2,en − R2,in). With the extra-neurite compartment only, it cannot be lowered by more than TE / T2,en. A larger NDI
  deficit than that needs shortening of the intra-neurite compartment T2 or a change in fraction (this limit also depends on the control-group T2 assumption).
- When tissue-compartment T2 lengthens, the tissue weighting grows and apparent FWF **falls** (fourth column of the table above; Proposition 2 — raising both tissue weightings together is exactly equivalent to a
  decrease in FISO). For apparent FWF to rise, the isotropic-compartment fraction must increase, or the isotropic-compartment T2 must be longer in WMH, or the intra-neurite compartment T2 must
  shorten (T2,in × 0.77 alone gives +0.142). So «FWF is higher where T2 is longer» is not a prediction of tissue-compartment relaxation.

### 10-2. Predictions and families

| No. | Family | Contrast · ROI | Measure | Predicted direction | Tissue-compartment relaxation only (reference values) | Fraction only |
|---|---|---|---|---|---|---|
| H1 | 1 (primary) | WMH − NAWM (within-person) | x | < 0 | < 0 (all reference scenarios) | < 0 (neurite loss) |
| H2 | 1 (primary) | Dementia − CN, NAWM | x | < 0 | < 0 | < 0 |
| H3 | 2 (secondary) | WMH − NAWM | logit FWF | > 0 | **< 0** (when isotropic T2 is equal) | > 0 (free-water increase) |
| H4 | 2 (secondary) | Dementia − CN, NAWM | logit FWF | > 0 | **< 0** | > 0 |
| H5 | 2 (secondary) | MCI − CN, NAWM | x | < 0 | < 0 | < 0 |
| H6 | 2 (secondary) | MCI − CN, NAWM | logit FWF | > 0 | **< 0** | > 0 |

Exploratory (95 % intervals only, no claims): all contrasts of ODI · FA · MD · y, diagnostic-group contrasts within WMH (people with WMH ≥ 10 voxels, a selected group), WMH − NAWM
contrasts by diagnostic group (interaction), contrasts by periventricular / deep band, diagnostic-group summary of WMH volume.

### 10-3. Direction reading (at the interval level of the family)

- **Direction agreement is not evidence for either explanation**: relaxation (lengthening of tissue-compartment T2) and fraction change (neurite loss) predict the same sign in NDI (table in 10-2), so «direction agreement» is not used as support for either side. The only reading in this analysis that separates the two to some degree is
  **the magnitude reading of 10-5 (band contrast)**, and that too only for bands recomputed with the actual TE of the scanner group (the band is also written with its limitation, «the band is wide, so the information is weak»).
- Interval entirely on the predicted side: «direction agreement». For H1 · H2 · H5 the sentence that this does not separate relaxation and fraction is written alongside.
- Interval entirely on the opposite side: «direction disagreement». If x is higher for H1 · H2 · H5, it is written that within the model this requires lengthening of the intra-neurite compartment T2 (which can mask neurite loss —
  manuscript 2.4) or an increase in fraction.
- Interval straddles 0: «cannot be determined».
- Additional reading for FWF (H3 · H4 · H6): if «direction agreement» (FWF higher), «in the signal model this increase does not arise from lengthening of tissue-compartment T2 alone; a difference in the fraction or the T2 of the isotropic
  compartment is needed». If «direction disagreement» (FWF lower), «consistent with the direction of tissue-compartment relaxation, but cannot be separated from a decrease in free water».
  Caveat (fixed): in AMICO output the predictions of FISO · y did not hold in manuscript 4.1 · 4.3 (with assumed relaxation, the FISO sign prediction agreed in 2 of 8 pairs), so this
  reading is written as «at the level of the signal model».

### 10-4. Relaxation sensitivity value and magnitude reading (x contrasts H1 · H2 · H5)

- Equations of manuscript 2.4 · S-M13: s = d / TE (s⁻¹), lengthening of the extra-neurite compartment only 1/T2,en′ = 1/T2,en + s, common factor for both compartments 1/k = 1 + s / (1/T2,en − 1/T2,in).
  If there is no solution (right-hand side 0 or below), «no lengthening is enough under that assignment». d is computed at the point estimate and at both ends of the family interval.
- Comparison references (fixed before results):
  - H1 (WMH − NAWM): the focal-lesion level (S-M2: T2,en × 2.1–3.4, T2,in × 0.77–1.02), and the bulk T2 ratio of WMH to NAWM. For the latter, as of 2026-11-28 there is no value read from a full text
    (not found in the prior literature search; the fixed search of Section 16 has not been run yet) → «no reported T2 change to compare».
  - H2 · H5 (NAWM, diagnostic groups): reported bulk T2 difference = **9.84 %** (BULK_SVD_PCT). Source: Brandhofe A et al., J Cereb Blood Flow Metab 2021;41(7):1767–1777 (DOI 10.1177/0271678X20972511), NAWM of 39 patients with small vessel disease (SVD) versus
    the white matter of 18 age-matched controls, 3 T, 5 TEs (17 · 86 · 103 · 120 · 188 ms), mono-exponential T2: patients 113.03 ± 13.70 ms, controls 102.9 ± 10.58 ms (p. 1771 Results, p = 0.002). **9.84 % is not a value printed in the paper; it is computed from these two means**
    ((113.03 − 102.9) / 102.9). Checked against the original PDF (2026-11-29). No value has been read for the white-matter T2 difference in AD · MCI (this is an SVD value, not an AD-specific one). By default the code puts this value in as
    `H2 = H5 = BULK_SVD_PCT` and adds the reference «reported bulk T2 change (extra-neurite compartment only / both compartments)» (the report shows that producing the same bulk change with the extra-neurite compartment only needs a larger lengthening).
  - H1 has no bulk value read → «no reported T2 change to compare». If another value becomes available, it is taken via `--bulk H1=…,H2=…,H5=…` (percent) (overriding the default H2 = H5 = BULK_SVD_PCT).
- Magnitude reading (interval [lo, hi], lo being the end farther from 0; for each assignment — extra-neurite compartment only / both compartments):
  - If the d_ref produced by the reference is as large as lo or larger (|d_ref| ≥ |lo|): «a size that relaxation alone can explain (under that assignment)».
  - If the reference d_ref does not reach even hi (|d_ref| < |hi|): «requires a relaxation difference larger than reported (under that assignment)».
  - In between: «cannot be determined at this precision». If the reference is a range (2.1–3.4 times), the first only when the small end is already enough, the second only when even the large end falls short.
  - A contrast with direction disagreement is not read for magnitude; only the value on the side of intra-neurite compartment lengthening (1/T2,in′ = 1/T2,in − s) is described.
- Written alongside: the bulk T2 equivalent of the needed lengthening (the same code as manuscript Table S11 · S-M13 — descriptive), the ratio of the reference d_ref to the observed d, and the values with the control-group T2 assumption
  changed to the ends of the S-M2 range (T2,in 70 · 95 ms, ratio 1.6) (descriptive). Bulk T2 lengthening also arises when the fraction of a long-T2 compartment (free water) increases while the compartment T2 values stay the same
  (manuscript S-M2), so the comparison with reported bulk values is read on the upper-bound side of compartment lengthening.
- No sensitivity value is computed for FWF (the shift of FISO depends on ν, and the parallel shift of y does not hold in AMICO output — manuscript 2.3 · 4.1).

### 10-5. A predicted band for the "relaxation-only share" from lesion compartment T2, and a prespecified exploratory reading of H1 (exploratory)

Source and verification: a calculation record outside the repository and its independent verification record (where the two differ, the verification is followed). This section is neither a new hypothesis nor a new test. The reading rules below state that, because the band is the range of individual lesions and the comparison is with an interval for the cohort mean, "inside the band" is an expected, weakly informative result.

- Input values (read from the full text): compartment T2 of age-related white-matter lesions in Lampinen et al. 2019 (Hum Brain Mapp 40:2529, Table 4) and 2020 (Magn Reson Med 84:1605, Table 3). Lesion stick (intra)/zeppelin (extra) T2:
  2020 mean 71/149 ms (PRED_LES_T2_IN_MS · PRED_LES_T2_EN_MS); the five lesions of 2019, 63/173 · 67/137 · 70/123 · 84/110 · 83/169 ms (code constants). Reference tissue: 2020 adult anterior corona radiata 69/60 ms (PRED_REF_T2_IN_MS · PRED_REF_T2_EN_MS).
  The reference and the lesions are not from the same protocol (the adults were measured with a different protocol), the reference is not age-matched, and the lesion "zeppelin" may contain water that corresponds to the free-water compartment of NODDI — the limitations are listed below.
- Equation: with equal true fractions, T1 and proton density, Δx = TE · [(R2,en − R2,in)lesion − (R2,en − R2,in)reference], R2 = 1000/T2 (manuscript Eq. 4, exact). The band constants are computed at TE 71 ms (PRED_TE_MS) and are recomputed at **the actual TE of the scanner group** (the median TE of the scanner group, read from the sidecars by the stage determination) by scaling with TE/71 (Δx is exactly proportional to TE). The TE used is printed in result table T7.
- Pure lesion values (TE 71 ms): −0.354 … −0.871 (logit NDI) over the six lesions. They are multiplied by the partial-volume factors PRED_PV_LO = 0.65 · PRED_PV_HI = 0.80. **These factors are an assumption taken from a synthetic phantom test of this processing pipeline (the within-person contrast was about 65–80 % of the pure lesion value), not a measurement.**
  They may differ under the actual segmentation, registration and lesion-size distribution. The factors are used only in this section and are not put in the manuscript.
- Band [H, L] = [PRED_X_HI, PRED_X_LO] = [−0.87, −0.23]: H is the strongest lesion (no attenuation — attenuation is deliberately not credited), L is the weakest lesion with the strongest attenuation 0.65 (−0.354 × 0.65 = −0.230). The more extreme reference value PRED_X_REF_B = −1.22 is
  the pure value of the strongest lesion with the manuscript control values (T2,in 82.5 · T2,en 52 ms) as the reference (−1.221), and is used only as the second threshold in (iii) below.
- Comparison: the interval that H1 already computes (CI_PRIMARY = 97.5 %, the logit NDI interval [a, b] of the within-person mean D, a < b). No new test, no new level, no multiplicity adjustment. **Status: exploratory — written in this plan as exploratory in advance (before freezing).** The manuscript's definition is followed: "exploratory = defined after the prespecified tests, or written in advance as exploratory in the analysis plan". This reading is the latter and is not post hoc.
- Order of reading (fixed): **the direction reading of 10-3 is done first** (direction consistency is evidence for neither explanation, and this band reading is the only reading that separates the two to some extent). If the direction is not "direction consistent" (interval entirely negative), that is, if the interval straddles 0 or is entirely positive, the band reading is not done and only "band reading not applicable (direction reading first)" is written.
  The same holds when the interval straddles 0 and a lies on the 0 side of L. Only when the direction is consistent is the following used:
  - (i) a > L (interval entirely on the 0 side of −0.23): "The deficit is smaller than the band of lesion values computed from relaxation alone."
  - (ii) H ≤ a and b ≤ L (interval entirely inside the band): "It is within the size that the model gives from the reported lesion relaxation alone." **This is the expected result and is weakly informative**: the band is the range of point predictions for six individual lesions, and
    the comparison is with the interval of the cohort mean, so "inside the band" comes out almost by default. This result neither supports nor excludes the relaxation explanation or the fraction explanation.
  - (iii) b < PRED_X_REF_B = −1.22 (interval entirely below the more extreme reference value): "A deficit beyond the reported lesion relaxation remains (within the signal model; subject to the limitations below)."
    If b < H but b ≥ −1.22, the wording changes: "Below the band under the adult reference (with the manuscript control values as reference, relaxation alone can give values down to −1.22, so this is not excluded)."
  - Otherwise (interval straddles a band boundary): "Cannot be decided at this precision."
- FWF: **no reading is attached to the direction of FWF in this prediction.** The independent verification showed that the sign changes with the change in lesion diffusivities and with how free water is allocated (the 10-3 reading of H3 · H4 · H6 is unchanged).
- Limitations (written together with the results): the external sample is 5 + 5 people with age-related lesions from one laboratory (possibly overlapping, large between-person variance); the reference protocol differs and is not age-matched; part of the lesion zeppelin water goes to the NODDI FISO, so the NDI prediction may be too large (about 35 % in a toy test);
  fixed diffusivities · the tortuosity constraint can make the deficit larger; the assumption of equal fractions is false in lesions (stick fractions .24–.46 in 2019), so this band is a counterfactual for the "relaxation-only share", not a prediction of the actual deficit; the partial-volume factors are assumed; the ADNI TR was not checked.
- Computation: `adni_stats.lesion_band` and `adni_stats.band_reading` (applied to the H1 interval by `adni_analysis.analyse_batch` in the analysis stage; written in table T7).

## 11. Multiple comparisons

- Family 1, primary (H1 · H2): Bonferroni, read with the 97.5 % interval (CI_PRIMARY) in each scanner group.
- Family 2, secondary (H3 · H4 · H5 · H6): Bonferroni, 98.75 % interval (CI_SECONDARY).
- Exploratory and sensitivity analyses: 95 % intervals only, no multiplicity adjustment, marked "exploratory", not used as the basis of claims.
- In stage C, if there are two or more scanner groups of 20 or more participants, the families are kept separately for each scanner group. p values are also written, but the reading is made with the intervals.
- The size reading (10-4) is not a test and uses the family interval of that contrast.
- The lesion band reading of 10-5 is a prespecified exploratory reading that uses the same H1 interval (CI_PRIMARY). It is not a new hypothesis, so it does not enlarge the family.

## 12. Sensitivity analyses (fixed list)

| No. | What changes | Applies to |
|---|---|---|
| S1 · S2 | (the two-tool sensitivity analyses of draft 1: deleted — there is one tool. The numbers are left empty to match the code) | — |
| S3 | NAWM rim 6 mm | all |
| S4 | WMH core (f_WMH ≥ 0.9) | H1 · H3 |
| S5 | Contrast within the same distance band (periventricular WMH − periventricular NAWM, deep − deep) | H1 · H3 |
| S6 | Mean relative motion added to the diagnostic-group model | H2 · H4 · H5 · H6 |
| S7 | Transform per voxel, then average | H1 · H2 · H5 |
| S8 | log(1 + WMH ml) added to the diagnostic-group model / center fixed effects dropped and software version added | H2 · H4 · H5 · H6 |
| S9 | WMH ≥ MIN_WMH_VOX_SENS = 50 voxels | H1 · H3 |

Reading (fixed): the sensitivity analyses do not change the readings of families 1 · 2. If a sensitivity analysis flips a direction reading between "consistent" ↔ "inconsistent", that result is
written in the main text as "not robust to sensitivity analysis". If a size reading changes, that fact is written in the table.

## 13. Outputs (group summaries only)

- All outputs are markdown tables in the shared zone (`ADNI_share`). Participant-level tables (ROI values · diagnosis · age · keys) stay only inside the data zone and are not taken out.
- Masking: cells of 1–4 participants are shown as "<5". Statistics from fewer than 5 participants (mean · interval · median) are not output. Figures that show minimum · maximum values or individual points
  (scatter plots · box plots with points) are not made. Figures show group estimates and intervals only.
- **Exception (exact count)**: the number of participants who failed among the random 20 of the registration eye check (0–20) is the value that decides the method-failure rule (3 or more, REG_RANDOM_FAIL_MAX = 2) and is not an individual-level value, so it is not masked as "<5" and the **exact count** is printed (T3; the same holds for the second version after the registration downgrade). All other cells follow the masking rule.
- Output check: the same check as `protocol_summary.output_problems` (participant ID · date · image number · numbers of six or more digits · paths) + a check for the session-key pattern
  (12 digits in base 16) + a check for fragments of data-zone paths. If any one is hit, nothing is written and the run stops. Counts use thousands commas, decimals have at most four places,
  and p is "<0.001" or three significant digits. At the top of the report, the first 16 characters of the sha256 of the scripts that made it are written, split into groups of four.
- List of tables: (T1) stage report, (T2) inclusion flow (counts by exclusion step · by diagnostic group), (T3) QC summary (motion · registration cost · eye-check pass · failures by diagnostic group),
  (T4) WMH volume and agreement with UCD, (T5) ROI size (voxel-count quartiles · clipping counts), (T6) results of families 1 · 2 (estimate · interval · p · n · direction reading · original-scale companion value),
  (T7) relaxation sensitivity values and size readings (including the 10-5 band reading), (T8) sensitivity analyses, (T9) exploratory (ODI · FA · MD · y · by band · diagnostic group within WMH),
  (T10) nomogram point (within-person WMH − NAWM contrast: TE · mean apparent NDI of NAWM · mean apparent NDI of WMH · logit difference and interval — group values only).
  Below T2 goes the sentence on exclusion proportions by diagnostic group (3-2); T3 holds the registration eye-check failure count (exact count) and **the median · quartiles of session SNR by diagnostic group**.
- Session SNR (reported only; not used for exclusion or adjustment): in simulation, a noise floor at low SNR inflated group differences, so SNR differences between diagnostic groups are made visible to readers. The retained results have no temporal-SNR field —
  `qc.json` holds only the mask · white-matter voxel count · white-matter median · motion. The cheapest proxy: from the retained mean b0 (`b0.nii.gz`) and brain mask (`mask.nii.gz`), the median b0 of the NAWM ROI voxels ÷ the noise σ of the background more than 10 voxels away from the brain mask
  (background standard deviation ÷ √(2 − π/2), the Rayleigh factor for magnitude images). If the background has fewer than 500 voxels, there is no value. This is a **spatial SNR proxy**, not temporal SNR (topup · eddy interpolation can smooth the background noise), and it is labeled as such. Computed by `roi_plan.b0_snr`, table T3.
- The manuscript · deposit contain only the group values of these tables and the code. Participant-level derived data (maps · ROI values) are not deposited (ADNI agreement).

## 14. Execution stages and blinding

0. Timing (allowed before freezing): only the WMH tool · registration are run on 10 or fewer random participants, and only the time taken and the failure count are seen (masks · volumes · map values are not seen).
1. Freezing: the author changes the «동결» (Frozen) line of this document and commits (full test suite passing). Before that, 2–4 are not run.
2. Segmentation · registration (everyone). Run by the author; no AI tools are used on this server during processing.
3. QC stage outputs: T2 (without diagnosis) · T3 · T4 · positive control (5-4). Eye check by the author (3-3 · 5-3); a decision record file (QC_DONE: counts of the eye-check results only) is
   left in the data zone.
4. Results stage: runs only when both QC_DONE and the freeze are present. Diagnosis matching → ROI values → models → T5–T9. All are output at once.
5. The results text is written from the group-summary tables in the shared zone only.
- If the results stage has to be rerun (code error), the reason · time · changed counts are written in Section 18, and the first outputs are also kept, not deleted.

### 14-1. Compute resources (shared server)

- The total memory used by our jobs on this server does not exceed 50 GB (set after the 2026-11-28 server outage). Worker counts follow the values in `RUNBOOK_analysis.md`:
  WMH segmentation `--workers 6 --synthseg-slots 2` (SynthSeg 2 × about 13 GB + network 6 × about 2 GB ≈ 38 GB, estimate), registration 8 (about 8–16 GB, estimate), ROI masks 2 (about 3 GB, estimate), the rest 1.
- Stages are not run overlapping each other, and memory is checked with `free -g` 5–10 minutes after the start. No GPU is used (CPU only).

## 15. Fixed · post hoc · what was seen before the plan

### 15-1. Fixed

All rules · numbers · predictions · readings · families · the sensitivity list in this document are fixed at the freeze commit. The slots of Section 16 are filled before freezing.

### 15-2. Post hoc

Analyses added or changed after freezing are written in Section 18 with reason and time, and are marked "post hoc" in the manuscript. Post hoc analyses do not change the readings of
families 1 · 2.

### 15-3. What was seen before writing the plan

- The items of GROUPING_RULE Section 7 (IDA Variable View graphs, public protocol documents).
- Group summaries in the shared zone: batch-plan counts (participants with the target diffusion 528 · without FLAIR 5 · selected Prisma 505 · MSV25 name family 18 · reverse phase-encoding images
  Prisma 487 · MSV25 18), for batches 001–006 the processed counts · failure counts · stage times · disk · GPU memory · motion quartiles (absolute mean 0.45–0.88 mm,
  relative mean 0.26–0.39 mm), passing of the tolerance in the Mac–server comparison (upper bounds of the differences only).
- Eye check of the processing results of the two pilot participants (by the author, 7 items yes/no). Nobody saw the NODDI values · WMH · diagnoses of these two.
- What nobody saw: white-matter NODDI values (masked), WMH masks · volumes, diagnostic-group counts and diagnosis values, age · sex distributions, UCD volumes.
- The 1.0 mm of E3 was set after seeing the motion quartiles above, but it is a fixed value far above the quartiles and is expected to exclude almost nobody (estimate).

## 16. To be filled before freezing

| Slot | How it is filled |
|---|---|
| segcsvd version · how it is run | **Filled (2026-11-28)**: segcsvd_WMH rc03 run directly on CPU without a container (unprivileged containers blocked · no Apptainer). Container `segcsvd_rc03.sif` sha256 `99d45ae509aefb14f93c15b6e8e56c7aefc799877d2bf106905d2bff7d0b5a66` (checked after download, deleted after unpacking). Changes from the original scripts: three paths · `python3` → the environment Python · one line for the `thr_` output file name (WMH_ENV.md Section 3, `diff` available) — written in the methods text as "a modified version" |
| sha256 of the 15 segcsvd WMH weight files (`weights_wmh.sha256`, copied from WMH_ENV.md Section 4) | **Filled**: the list "sha256 of the 15 weight files" below the table (same as `weights_wmh.sha256` in WMH_ENV.md, `sha256sum -c` 15/15 passed) |
| SynthSeg version · command options | **Filled**: SynthSeg 2.0 (code of BBillot/SynthSeg commit `2a2aa3bbfccb83f8253a51ca8b329b9938a2646d` + weights `synthseg_2.0.h5`, sha256 `f190bfd742f450ef3ca2c9df9ed4d2e0232b3a74471da5e51b7770bacdf80c3e`), TensorFlow-cpu 2.2.0, `--cpu --threads N --qc`. Options in WMH_ENV.md and the code (`wmh_segment.py`) |
| Name of the SynthSeg QC score item and source of SYNTHSEG_QC_MIN = 0.65 | **Filled (2026-11-30)**: the item name "general white matter" is in the name list of the installed code. Source of 0.65: Billot et al. 2023, PNAS 120:e2216399120, Materials and Methods "Automated QC Module" — "classified as failed if it obtains a predicted Dice score lower than 0.65 (a value chosen based on the validation set)" (full text checked 2026-11-30). The SynthSeg README · FreeSurfer wiki give no threshold. This value was set on SynthSeg+ (`--robust`) output, whereas the command of this plan uses SynthSeg 2.0 without `--robust` (the same paper reports that SynthSeg is slightly more accurate than SynthSeg+ on 1 mm isotropic research images). So the 0.65 of E4 is a value carried over to non-robust output, and this is written as a limitation in the results text. QC weights `synthseg_qc_2.0.h5` (same FreeSurfer 7.4.1 distribution) sha256 `fb92e37daa0842bdd8a03bc06a3b36b0d38810e31c714659cedd09119c0abfb7` |
| FreeSurfer software license terms (SynthSeg 2.0 weights) | **Not subject to freezing (administrative)**: the weights (SynthSeg 2.0 and QC) were taken from the FreeSurfer 7.4.1 distribution (non-commercial research license, WMH_ENV.md Section 4). Whether this study's use meets the terms, and the citation in the methods text, are checked by the author before submission |
| TrUE-Net | Not used (4-1) — no slot |
| WMH-to-NAWM bulk T2 ratio (reference for H1) | Fixed search: PubMed, `("white matter hyperintensities" OR leukoaraiosis OR "white matter lesions") AND ("T2 relaxometry" OR "T2 relaxation time" OR "quantitative T2" OR "T2 mapping")`, sorted by relevance, the first Q1 original article that reports WMH and NAWM bulk T2 in the same people (full text readable, multiple sclerosis excluded). Value and page are written. **Current: this fixed search was not run, and the prior literature survey found no such value read in full text → "no reported T2 change to compare". Decision (2026-11-30): the fixed search is not run, and this wording is frozen (the size reading of H1 is handled by the lesion band of 10-5).** |
| AD · MCI white-matter T2 difference (reference for H2 · H5) | The fixed search has not yet been run. No value read → for AD · MCI, "no reported T2 change to compare". Instead, the NAWM value in SVD (next row) is used as the reported value at the level of diffuse pathology |
| Reported bulk T2 difference for H2 · H5 | **Filled (2026-11-29, checked against the original PDF)**: Brandhofe 2021 JCBFM 41(7):1767–1777, p. 1771 Results: SVD patients (n = 39) NAWM 113.03 ± 13.70 ms, controls (n = 18) white matter 102.9 ± 10.58 ms, p = 0.002. The 9.84 % difference is computed from the two means (not printed in the paper). |
| Lesion compartment T2 values of 10-5 | **Filled (read from the full text, 2026-11-28)**: Lampinen 2019 Table 4 · 2020 Table 3 (checked against the printed tables by the independent verification) |
| Literature for the periventricular 10 mm rule | **Decided (2026-11-30)**: used as this plan's definition (no literature support is claimed) |
| ADNI data use · acknowledgment wording | **Not subject to freezing (administrative)**: the author line "for the Alzheimer's Disease Neuroimaging Initiative*" and its footnote, the ADNI description paragraph in the methods section, the funding wording, and review by the ADNI publications committee (DPC) before submission. The wording uses the original text provided by ADNI verbatim |
| Source table · column name of the imaging visit code | **Decided (draft 2)**: if there is no table, the ±90-day rule for everyone. If there is one, the column name is checked by the author looking at the header line only (checking column names is not subject to freezing — implementation) |
| Column names of DXSUM · PTDEMOG · UCD_WMH | **Not subject to freezing (implementation)**: checked by the author looking at the header line only. The code looks for aliases and, if none is found, stops and names the column |
| Diffusion voxel size | Tallied from the sidecars by the stage report (M1) |

sha256 of the 15 weight files (segcsvd_WMH rc03, files `epoch_*.pt`; the folders are the three sets of the ensemble):

```
xunet_9064/epoch_300.pt f081fb3b75aaf16ce266ca6a385ef3f009bab2ec7a0711ee930770eec2373199
xunet_9064/epoch_350.pt f98c0f9db747d6a67b0e56bd26a302ac5287c37b32ca14f0048f3a06dbcac17b
xunet_9064/epoch_378.pt f2a0f5297f77571c7112f9951d6ee1dfa4494b8338ca60f990fa4d8c70c16a35
xunet_9064/epoch_469.pt 1a67293ad620afb60c1c250dd52146be6df3509dbdd5c9f9a7a525d961d7f593
xunet_9064/epoch_512.pt 966e79655982f356a6646b6bdef46128aa1ab7808ff0becbfe519d39b192e964
xunet_9065/epoch_310.pt c20693d932ba422ec586c85f34cb43126eadebef272227411cde8696d2cba8af
xunet_9065/epoch_360.pt 236d5df439dcce7daf6c87cbf0c8a83f8a601ca73b2b3b0b28d52a73c8001d2a
xunet_9065/epoch_388.pt cec94d43b590bdddef633be9b33e6b37c6a60e147e3531d4eb222d0da01fcf68
xunet_9065/epoch_459.pt e8a751b5cec1568306f4560e59cc70cbacab197d1d8417e0e8a0be351bf6480a
xunet_9065/epoch_474.pt 8351f9b18b6e3116cef201aa3efca1008a09459d80e1f1b688511f5c99699b28
xunet_9066/epoch_303.pt d86090a5e318dcf08be92b1759e039dd741ac1369e8131db663c828925ad6a65
xunet_9066/epoch_320.pt b995c23b59859adf5fed1e34066c3717c243ee73f5208fe84568f9e640904a45
xunet_9066/epoch_370.pt 82fc65459e0be78cc6774152b5f634d72d5fae4620461d55619d64a5d4abfdfe
xunet_9066/epoch_430.pt 0025526acff281ffde9d98842ab322f6ad518b65583419a5b44decaa62707a3f
xunet_9066/epoch_520.pt 84faa82c5ac8c592d3ae33742423577ea3b8a64d844b951e27aea969cfc1e738
```

## 17. Schedule

Kept in `TIMELINE.md` (working folder). Summary: end of the main processing (around 11-29) → stage determination → tool installation and analysis code (synthetic tests) → review by the author · freezing →
segmentation · registration (16 cores, about 1–2.5 days, estimate) → QC → results → manuscript text → ADNI data · publications committee (DPC) review, about 2 weeks → submission.

## 18. Change record

(Only changes after the freeze commit are written here.)

### 18-1. Registration QC measures translation · rotation · the header-based reference NMI in world coordinates (2026-12-01, implementation fix)

- What was wrong: in item 0 of 5-3, translation · rotation were read directly from the FSL matrix. The FSL matrix is in voxel coordinates with an image corner as the origin, so the translation values mixed in the field-of-view difference between FLAIR and b0. The NMI for alignment by header information alone (the baseline of the NMI gain) was also computed with the identity matrix instead of the header information.
- How it was found: in the group summary of the first run (2026-12-01 01:05–02:49), 445 of 475 participants exceeded the translation threshold (40 mm) (median translation 57.8 mm, median rotation 1.21°, median Dice 0.908). Only this summary and the QC stage summary (inclusion flow · positive control · agreement with external volumes) were seen; NODDI values · results by diagnosis were not seen.
- What was changed: translation · rotation are measured after moving them into world (scanner) coordinates with the header information of the two images, and the header-based reference NMI is computed with the header matrix. The four thresholds (Dice 0.7 · NMI gain 0 · translation 40 mm · rotation 30°) and the registration method (normmi) are unchanged, and the registration transform itself does not change. Two tests were added with images of the same head that differ only in field of view.
- What was rerun: registration QC · ROI masks · ROI values · the QC stage were rerun on 2026-12-01 14:51–17:21. The results stage ran only once, after this (2026-12-01 22:42).
- Changed counts: registration QC passed 30 → 466, failed 445 → 9 (median translation 1.53 mm, median rotation 1.17°). Sessions remaining after E6 29 → 450. Positive-control participants 28 → 428 (median MD difference 2.96e-04 → 3.03e-04 mm²/s, both pass). Number matched to external volumes 24 → 392 (Spearman ρ 0.972 → 0.941, both keep their role).

### 18-2. Eye check done on still images (2026-12-01)

3-3 stated that the check is done in FSLeyes, but display forwarding (X11) did not work on this server. The same images (FLAIR moved to the b0 grid) were viewed as still images drawn with FSL slicer: four sagittal · coronal · axial slices each (35 · 45 · 55 · 65 %), top row FLAIR edges on b0, bottom row b0 edges on FLAIR (the layout of the FEAT registration report). The participants (flagged 11 · random 20) · the three items · the decision rule are unchanged, and the image names carry only numbers instead of keys. Result: 31 participants were seen, with 0 failures among the random 20.

### 18-3. Number of processing folders and number of participants

The results folder holds 477 sessions; two of them have no processing record (diffusion sidecar · b-values · preparation record) and did not enter the feasibility stage (475 participants). The first row of T2 counts folders, so it starts at 477; these two drop out at E1, belong to no scanner group and were not used in the analysis. The inclusion flow in the manuscript starts at 475 participants.

### 18-4. Post hoc exploratory: within-person ratios of compartment signals split out of the mean b0 (2026-12-02, post hoc · exploratory)

- What was added: with the retained mean b0 (no diffusion weighting; weighted by T2 at the scanner-group TE, T1 at the TR, proton density and receive sensitivity) and NDI · FWF, compartment signals are split per voxel and then averaged over the ROI — tissue S_t = b0 · (1 − FWF), intra-neurite S_in = S_t · NDI, extra-neurite S_en = S_t · (1 − NDI). The logs of the ratios between WMH and NAWM in the same person (log R_t · log R_in · log R_en) are written next to the tissue ratio R_t,pred = NDI_NAWM + (1 − NDI_NAWM) · exp(−Δ) (= NDI_NAWM / NDI_WMH) that holds if the logit NDI difference Δ of Section 7 (transform after ROI averaging · clipping) arose from extra-neurite T2 prolongation alone with equal proton density · T1 · receive sensitivity, together with the factor k = R_t,obs / R_t,pred that proton density · T1 · receive sensitivity would then have to make up.
  There are four contrasts: main (the H1 ROIs), core WMH (f_WMH ≥ 0.9 of S4), periventricular band · deep band (S5). The participants are the same as in the results stage (E1–E8 · QC record · positive control · scanner groups of 20 or more · WMH-side ROI of that contrast ≥ MIN_WMH_VOX = 10 diffusion voxels · center present). For each scanner group · contrast, n, the mean and the center-bootstrap 95 % interval (BOOT · SEED unchanged) are output, together with the median TE of the scanner group and the median TR of the retained diffusion sidecars (main.json).
  Code `posthoc_b0.py`, command `analyze.py posthoc-b0`. The participant-level table is kept only in the data zone at `_analysis/posthoc_b0.csv`; in the shared zone a single `posthoc_b0.md` with group values only is written, under the output check · masking below 5 of Section 13 unchanged.
- Reason: an internal check asked for a way to bound, within the data, the share of the NDI deficit that relaxation weighting can take. The readings of 10-4 · 10-5 rest on compartment T2 values from the literature, so the same person's b0 signal is used to describe what factor from proton density · T1 · receive sensitivity would be needed if it were "relaxation only".
- Order: defined after the results stage (2026-12-01 22:42). No b0 ratio of the real data was computed before the definition · code · synthetic-data tests were committed; on the real data it runs after that commit.
- Status: post hoc · exploratory. As in 15-2, it is marked "post hoc" in the manuscript. None of the readings fixed in advance (10-3 direction · 10-4 size · 10-5 band · Section 12 sensitivity) is changed, and there are no tests and no multiplicity adjustment.
- Caveat for reading (also written in the report): at the level of ROI means, log k = log R_in = log R_en + Δ (since apparent NDI is S_in / S_t). The table values differ from this identity only by the difference between the mean of voxel products and the product of means. So k equals the factor by which the intra-neurite signal changed in WMH, and it cannot separate the product of proton density (raises) · T1 at the TR (lowers) · receive sensitivity (roughly cancels within the same distance band) · intra-neurite T2 · change of the true fraction (with a true-fraction change alone, k is the ratio of true fractions).

### 18-5. Post hoc exploratory: further checks of the within-person lesion contrast — joint reading · core × distance band · free-water grid · CSF noise instrument · receive sensitivity (2026-12-02, post hoc · exploratory)

- **What was added** (code `posthoc_checks.py`, command `analyze.py posthoc-checks`; the equations and decisions are all in `decomp/relaxsens/relaxsens.py`):
  - **Joint reading (the reading of every contrast)**: if neurite · tissue fractions are equal and only relaxation differs, Eq. (4) (logit NDI difference Δ) and Eq. (6) (intra-neurite b0 signal ratio R_in = ratio of b0 (1 − FWF) NDI) are fixed together. For each set of control values (intra-neurite T2 70–95 ms · intra/extra T2 ratio 1.0–1.8 · T1 850–1100 ms), it is checked whether the corner of the reported lesion values most favorable to relaxation (shortest intra-neurite T2 · longest extra T2 · lesion T1 ×1.56 · proton-density ratio 1.00) reaches the 95 % upper bounds of Δ and R_in **at the same time**. Of the two conventions for lesion values (multiples of the control values, "ratio": intra ×0.77–1.02 · extra ×2.1–3.4 / absolute values, "absolute": intra 63–84 · extra 110–177 ms), the more lenient one is read. Readings: "reaches within the prior range" · "reaches only outside the prior range" (searched with the ratio widened up to 2.4) · "does not reach". The median TE · TR of the scanner group are put in (if fewer than 5 sidecars record TR, D2 · D3 of that scanner group are "not computed"). Whether it is within the prior range is decided by solving exactly at the intra/extra T2 ratio 1.8; if outside, the ratio is found by bisection.
  - **D2 core × distance band**: WMH_core_pv = f[WMH_pv] ≥ F_WMH_CORE(0.9) · CSF rule, WMH_core_deep by the same formula, each contrasted with the NAWM of the same band. The fraction maps and roi_plan are unchanged (no new mask).
  - **D3 free-water grid**: for each participant, the true tissue-fraction ratio (1 − f)_L / (1 − f)_N is computed from the apparent FWF (lesion F_L · normal F_N) for each cell of the grid of water weighting ratios k_L ∈ {0.7, 1.0, 1.46, 2.0, 3.9} · k_N ∈ {1.46, 2.0, 2.5, 3.9} (f = F / (F + k (1 − F))), subtracted from log R_in, and the joint reading is redone (contrasts: core_pv · core_deep · main · core). Only cells that "reach within the prior range" are counted, and all such cells are listed. Leave-one-center-out is not done for the grid cells.
  - **D4 CSF noise instrument**: in pure ventricular CSF (f[CSF] ≥ 0.95 built from the SynthSeg ventricle labels and label 24, eroded by 1 voxel; label 24 includes CSF outside the ventricles, so places with strong pulsation can be mixed in. Pulsation lowers both the diffusion-weighted signal and the CSF b0, which reduces φ and raises the NAWM/CSF ratio, so the SNR lower bound can come out **high** — the non-conservative side, written together when (a) is read), φ = mean[b0 (1 − FWF)] / mean b0. With the calibration `csf_calibration.json` (simulation, does not read ADNI data: plan sha256 e11142f1…, amendment A1 sha256 99c10581…; ADNI-like scheme, single-channel Rician, AMICO-like settings), φ is turned into CSF SNR and multiplied by NAWM b0 / CSF b0 to give the NAWM effective SNR. If φ ≤ φ(22.6), the instrument saturates and gives only the lower bound "SNR ≥ 22.6 × b0 ratio".
  - **D5 receive sensitivity**: NORM (prescan normalize) in the sidecar ImageType and the receive coil names are counted (descriptive). **Negative control** NAWM_pv − NAWM_deep (Δ · log R_in · log b0): its |mean log R_in| is added to the log R_in upper bound of the contrasts that compare with the whole NAWM (main · core), and then the joint reading is made.
  - **AD (descriptive)**: the lesion / normal log ratio of the axisymmetric approximation AD = MD (1 + 2 FA / √(3 − 2 FA²)). It is not a compartment diffusivity.
- **Decision rules (fixed)**: in each scanner group, fewer than 20 participants (N_READ) gives "too few"; if moving both upper bounds together by the **paired** shifts of the Δ mean and the log R_in mean when one center is left out changes the decision, "undecided (one center)" (this check is not done with fewer than two centers); when scanner groups are combined, those that are "too few" are left out; if the decisions of the remaining scanner groups differ, "undecided (scanner groups)", if they are the same, that decision (if only one scanner group remains, "one scanner group" is written); if all are "too few", "too few"; if any one is "not computed", "not computed" (then none of the sentences below is chosen). Center bootstrap · BOOT · SEED · 95 % as in 18-4. No tests · multiplicity adjustment.
  - D3: if the three core-family contrasts (those readable among core · core_pv · core_deep) "reach within the prior range" in **no cell** of the grid, D3(a); if any one does, D3(b) with the list of those cells. Scanner groups are combined as above.
  - D4: the denominator is the participants with a pure-CSF value (including those outside the calibration; the number without one is written separately). (a) If 80 % or more of the participants got only a lower bound and the median of that lower bound is greater than 6 (the NAWM SNR at which, in a fitter-level simulation, relaxation-only lesions reached the core deficit): "a noise floor of that size is excluded in most participants"; (b) if 20 or more participants have a value, the validity gate (Spearman correlation of NAWM NDI with log SNR, center-bootstrap upper bound < 0) is checked first, and only if it passes are the regression slopes of Δ_core · log R_in(core) · NAWM NDI on log SNR (covariates age · log core voxel count) read. The sign prediction of a noise floor is the three **together** (each 95 % interval excludes 0): Δ slope > 0, log R_in slope < 0, NDI slope < 0 — if together, (b); if the gate is passed but they are not together, (b2). All three regressions include the same covariates. (c) If the gate is not passed, "instrument uninformative". If the participants with a value or the core contrast number fewer than 20, "too few"; if the labels of the two scanner groups differ, both are written by scanner group. In no case is "there is no noise floor" written.
- **Manuscript sentences by result (fixed, used verbatim in the English original; {} are numbers)**:
  - D2(a) both bands "does not reach" or "only outside the prior range": "Within the same distance band, lesion cores lay beyond what relaxation alone reaches inside the prior range in both bands, so neither location nor receive gain accounts for the core result."
  - D2(b) only the periventricular cores do so and the deep cores are "too few": "Within the periventricular band, lesion cores lay beyond what relaxation alone reaches inside the prior range; deep cores were too few to read."
  - D2(c) the periventricular cores do so and the deep cores "reach within the prior range": "Within the periventricular band, lesion cores lay beyond what relaxation alone reaches, whereas deep cores lay within it, so the core result holds for periventricular cores only." — "lesion cores" in the abstract · conclusion is narrowed to "periventricular lesion cores".
  - D2(d) the periventricular cores "reach within the prior range": "Within the same distance band, periventricular lesion cores lay within what relaxation alone reaches, so the core result rests on the comparison with the whole normal-appearing white matter." — the core-lesion claim is taken out of the abstract.
  - D2(e) "undecided": "Within the same distance band the reading of lesion cores was undecided ({scanner groups or one centre} changed it)." — "against the whole normal-appearing white matter" is appended to the core-lesion sentence of the abstract.
  - D3(a): "Allowing any replacement of tissue by water that the rise in apparent FISO permits, with water weighted 0.7 to 3.9 times the tissue, relaxation alone still did not reach the core values, so the core signal needs fewer neurites."
  - D3(b, the list of cells is {cells}): "Relaxation alone reached the core values only if part of the rise in apparent FISO is tissue replaced by water ({cells}), so the core signal needs fewer neurites or less tissue."
  - D4(a): "In {share} of participants the CSF instrument gave only a lower bound, an effective normal-appearing SNR of at least {median}, above the SNR of 6 at which a simulated noise floor let relaxation alone reach the core deficit."
  - D4(b), gate passed · three signs together: "Lower effective SNR came with higher normal-appearing NDI, a larger core deficit and a higher intra-neurite ratio, consistent with a noise-floor contribution ({slopes})." — the "unless a noise floor" caveat in the abstract is kept. Gate passed · signs not together: "Lower effective SNR came with higher normal-appearing NDI, but the core values did not change with SNR as a noise floor would make them ({slopes})."
  - The rest of D4 ("too few" · scanner groups differ): only the numbers are written in the supplement, and the noise-floor sentence is not changed.
  - D2 "too few" (periventricular cores): only "cores within one distance band were too few to read" is written in the supplement.
  - D4(c): "The CSF instrument did not track normal-appearing NDI, so it was read as uninformative."
  - D5 · AD: descriptive sentences with numbers only (count of NORM · log R_in of the negative control · AD ratio).
- **Reason**: an internal design check (2026-12-02) pointed out that (1) the floor 0.67–0.72 hinges on one convention, the one that carries the lesion values over "as multiples" (with the other convention, 0.618 at control T2,in 95 ms), (2) a noise floor enlarges Δ but raises the fitted R_in, and (3) location · receive sensitivity · free water can lower R_in. The joint reading looks at the two equations and the two conventions together instead of a threshold for one factor at a time.
- **Order · what had already been seen (disclosed)**: defined after the 18-4 group results (2026-12-02). The joint-reading rule was set after a trial computation on the group values of 18-4 (core "only outside the prior range"; main · periventricular · deep "reach within the prior range"). None of the new quantities of D2 · D3 · D4 · D5 was computed on the real data before this section · code · synthetic tests · calibration file were committed; on the real data they run after that commit. The CSF calibration simulation does not read ADNI data.
- **Status**: post hoc · exploratory. None of the readings fixed in advance (10-3 · 10-4 · 10-5 · Section 12) and none of the results of 18-4 is changed. The participant-level table is only in the data zone at `_analysis/posthoc_checks.csv`; the shared zone gets a single `posthoc_checks.md` with group values only (output check · masking below 5 of Section 13).

## 19. Replication: the post hoc lesion reading applied to new participants with rules fixed before processing (2026-12-02, fixed before download)

### 19-1. Aim and status
- The post hoc reading of 18-4 · 18-5 (relaxation alone does not reach lesion cores within the prior range, but does reach deep-band lesions) is applied, with **rules fixed before processing**, to participants who were not in the original analysis. Status: a confirmatory replication (same family of centers · same TE family of protocols, different participants). No result · reading of the original sample is changed.
- The replication data are downloaded **after** this section · the code (`replication.py` · `plan_batches.py --families adni3`) · synthetic tests are committed and that commit hash and a copy of this section are left as a public time stamp (OSF registration, private embargo possible).

### 19-2. Sample (fixed)
- Candidates: from an IDA search (2026-12-02, ADNI phase 3, image type Original, MRI · DTI), participants who have an "Axial MB DTI" diffusion series (exactly this name, case ignored; variant names are not included, and only those names and their counts are written in the summary) and a FLAIR on the same day, and who are **not** in the original batch lists (`plan/subjects_*.txt`). For each participant, the earliest such date (the same rule as GROUPING_RULE Section 2). The same-day MPRAGE and "Field Mapping" are also downloaded (the field map only for the diagnostic of 19-5).
- What was seen before download (disclosed): counts only, and those counted over series whose name **contains** "MB DTI" (derived maps excluded, but variant names · other manufacturers mixed in) — participants 255, same-day FLAIR 255, overlap with the original lists 108, new participants 147, of whom those with a same-day reverse phase-encoding b0 series fewer than 5. New participants with exactly the same name are fewer than this, and their number has not yet been counted. And the protocol document (ADNI3-Advanced-Prisma: "Axial MB DTI", monopolar, TE 71 ms; field map instead of reverse phase-encoding). No image · NODDI value was seen.
- Filtering after processing by sidecar · bval (`replication.protocol_ok`): Siemens Prisma or Prisma Fit · TE 69–73 ms · b values other than 0 only 500 · 1,000 · 2,000 (±5 %) · 90 or more diffusion-weighted volumes. The numbers filtered out are reported by reason. The pre-download lists do not show the scanner model, so other manufacturers are filtered out here.

### 19-3. Processing (fixed)
- The same repository code · same stages · same settings as for the original sample (orchestrate · tier · wmh · register · masks · dx · roi · qc · qc-record · posthoc-checks session stages). orchestrate is run with `--target all` (the default target rule keeps only the ADNI4 protocol). Separate results folder. Filtering of what is processed is done by `replication.protocol_ok` alone. The eye-check · QC-record rules are also as in 3-3 · 5-3.
- **One difference (B)**: this family has no reverse phase-encoding series, so eddy is run without topup (exactly what the pipeline does for sessions without reverse phase-encoding). So E2 of 3-2 (no reverse phase-encoding) is not applied, in this sample only (`replication.py` sets has_rev to true). The other exclusions E1 · E3–E8 · the positive control (median MD of WMH > NAWM) are reapplied unchanged inside `replication.py`. So the E2 flow table of the `qc` report and its positive control are not used for this sample (because of E2, the number remaining comes out close to 0). The eye-check sample draw is not affected by E2 and is used as is. The b0 also differs from the original sample: originally the mean b0 made by topup (hifi), in this sample the mean of the b0 volumes without distortion unwarping. FLAIR → b0 registration · brain mask · R_in use this b0, and since R_in is a ratio of two tissues, the overall scale cancels. If EPI distortion remains, the lesion edges carried over from FLAIR blur, which is expected to make the core deficit smaller (expectation), but where distortion is large R_in can move either way, so a failure is examined through 19-5.

### 19-4. Four main readings (fixed, both scanner models combined, center bootstrap stratified by scanner model, BOOT · SEED · 95 %)
| Label | Quantity | Original value | Criterion for "agrees" |
|---|---|---|---|
| J | Joint reading of core (f ≥ 0.9) − NAWM (rule of 18-5; the \|mean log R_in\| of the negative control NAWM_pv − NAWM_deep is added to the R_in upper bound) | reaches only outside the prior range (both scanner groups) | "only outside the prior range" or "does not reach" |
| R1 | 95 % upper bound of Δ for core − NAWM | −1.43 | < −1.2214 × TE/71 |
| R3 | 95 % interval of Δ for deep-band WMH − deep-band NAWM | −0.83 · −0.81 | whole interval inside [−1.2214, −0.3541] × TE/71 |
| R4 | Joint reading of the deep band | reaches within the prior range | "reaches within the prior range" |

- Sample size: J · R1 are read only with 50 or more participants in the core contrast, R3 · R4 only with 30 or more in the deep contrast. Otherwise "too few, not read". If the number is enough to read but a value cannot be computed (no TR · negative control · interval), the run stops without a label.
- Leave-one-center-out is not done for J (unlike 18-5). If one center uses both scanner models, each scanner model counts as a separate cluster in the bootstrap. The limit values −1.2214 · −0.3541 (71 ms) are obtained from the band function of 10-5, `adni_stats.lesion_band`, at the median TE of the sample. Values by scanner model are descriptive and are not read.
- Labels and manuscript sentences (verbatim in the English original; {} are numbers):
  - S19-a (all four agree): "In {n} further ADNI participants, analysed with rules fixed before processing, the lesion-core values again lay beyond what relaxation alone reaches inside the prior range and the deep-lesion values within it (Section 4.3)." — "and replicated in {n} further participants" is appended after the "Read post hoc" sentence of the abstract. "loss replicated" is not written.
  - S19-b (J · R1 agree; the deep band does not agree or is too few): "In {n} further participants the lesion-core values replicated; the deep-band reading {did not replicate / was not read, too few}."
  - S19-c (J or R1 does not agree): "In {n} further participants analysed with rules fixed before processing, the lesion-core values did not replicate ({values})." — the core-lesion claim in the abstract · conclusion is lowered to "found in one sample, not replicated".
  - S19-d (too few): "Too few further participants were available to read the replication ({n})." — one sentence in the limitations section.

### 19-5. Field-map diagnostic if the replication fails (fixed in advance)
- If S19-c, the same sample is processed again with field-map-based distortion unwarping (the code · tests · an amendment record of this item are committed first at that point). The result is reported only as a **diagnostic (exploratory)**: "with field-map correction the core values were {…} (exploratory)". Even if the diagnostic comes out as agreement, the S19-c decision and the abstract wording do not change.
- If S19-a · S19-b · S19-d, the field-map diagnostic is not done.

### 19-6. Processing rules of the field-map diagnostic (2026-12-04, after the replication decision S19-c, fixed before the second download)
- **Order · what had already been seen (disclosed)**: set after the replication decision came out as S19-c. When a batch finishes, `orchestrate.finish` deletes the downloaded raw data (field maps included), so the raw data of the same participants are downloaded again **after** this item · the code (`fieldmap19.py` · `orchestrate.py prepare --fieldmap --only-keys` · `process --fieldmap --field-sign` · the field-map path in `pipeline.py`) · synthetic tests are committed. Nobody saw the field-map images · sidecars · their values of the replication sample; what was seen is only the group summaries of the replication (replication report · batch summary · stratum summary · group registration summary), the list of series names in IDA, and the public protocol documents. Public protocol documents (ADNI3 Advanced Prisma · Advanced Vida, "Field Mapping"): Siemens, GRE with two echoes TE1 4.92 ms · TE2 7.38 ms, magnitude · phase-difference reconstruction, 54 slices of 3 mm; diffusion with phase encoding P>>A.
- **Sample (fixed)**: the same people as the replication sample of 19-4. `fieldmap19.py sample` (or `analyze.py fmap19-sample`) builds the list of session keys with the same functions · in the same order as the sample part of `replication.analyse` (freeze check · QC record · required tables · load_rows · E2 exemption in session_facts · exclusion_steps · positive control · protocol_ok) and keeps it only in the replication results folder at `_analysis/fmap19_sample.json`. Only counts appear on screen ("sample n (prisma a; prisma fit b)"), and the next step starts only after checking that these counts equal those of the replication report. The keys are hashes of participant and date, so they are the same when the same data are downloaded again. The second download happens once: `fieldmap19.py imageids` rebuilds the keys from participant · scan date in the batch plan of the replication and picks the image IDs (diffusion · field map · MPRAGE · FLAIR) of the sample sessions into one list (it stops if any key cannot be rebuilt); one IDA collection is downloaded with this list, and the three processing roots take it by links from the same zip folder (`--zips-keep`, one batch). From the second download, `prepare --only-keys` prepares only the sessions on this list, and the rest are counted as `not_in_sample`. People who drop out of processing · analysis (no field map · processing failure · exclusion · filtering) are not replaced with other people and are written as counts by step.
- **Field-map role file (`prepare --fieldmap --only-keys <목록>` (list))**: `--fieldmap` runs only together with a key list (the sample list or the pilot list), and writes that list (path, role: pilot if it is a pilot list carrying expected signs, otherwise main, count) to `manifests/fieldmap19.json`. One root uses only one list. Within the same session, the dcm2niix outputs whose series name matches the regular expression `field.?map` (case ignored) are sorted by their sidecars. The phase difference is the one with "P" or "PHASE" in ImageType (if there is no ImageType, the one that has both EchoTime1 · EchoTime2); the magnitude is, among the rest, EchoNumber 1 (if absent, the shortest EchoTime). Magnitude · phase pairing: if a session has several field maps, the pair is the phase difference whose series number (SeriesNumber, when all have it; otherwise the order within the session) is closest to that of the diffusion series (at equal distance, the one acquired before the diffusion), and the first echo of the magnitude series whose series number is closest to that phase difference (at equal distance, the one acquired before the phase difference). Why series numbers rather than file-name order: the lexicographic order of dcm2niix names (`%p_%s`) is not the acquisition order. ΔTE (ms) = (EchoTime2 − EchoTime1) × 1000 from the phase sidecar; if absent, the EchoTime difference of the two magnitude echoes; if still absent, or if either the phase or the magnitude is missing, "incomplete". Protocol check (before preparation): for every complete field map of the listed sessions to be prepared in this batch, TE1 · TE2 (EchoTime1 · EchoTime2 of the phase sidecar; if absent, the EchoTime of the two magnitude echoes) are checked against the protocol values 4.92 · 7.38 ms within ±0.01 ms, and the manufacturer (Manufacturer, in both the phase-difference sidecar and the paired magnitude sidecar) against Siemens. If even one session deviates, prepare prepares nothing and stops, and the screen shows only the number of sessions by kind of mismatch (echo time · manufacturer). The values are constants in `orchestrate.py` (`FMAP_TE_MS` · `FMAP_TE_TOL_MS` · `FMAP_MANUFACTURER`, with the public protocol document in a comment). `has_fmap` · `fmap_dte_ms` are added to READY, and `with_fieldmap` · `fieldmap_incomplete` to the preparation counts.
- **Processing (`process --fieldmap --field-sign +1|-1`)**: the sign must be given (no default). One processing root uses only one sign · one eddy · one FSL version (written with the list in `manifests/fieldmap19.json`); anything else is run in a new root. The unwarping methods are mixed: sessions with a reverse phase-encoding series are unwarped with topup as now and are not counted in the field-map path; only sessions without a reverse phase-encoding series and with a complete field map go to the field-map path. If the field map is missing or incomplete, that session counts as a `fieldmap_missing` failure (it is not processed without unwarping). The batch summary · `signcheck` · the branch report give the counts by unwarping method (topup · field map).
  - Same tools: the two pilot roots and the main root are run with the same eddy (eddy_cuda) · the same FSL version. When the pilot rule settles the sign, `signcheck` writes the sign · expected sign · eddy · FSL version to the sign record `fmap19_sign.json` next to the pilot list (in the same `_analysis` folder as the sample list). `process` in the main root prepared from the sample list does not run if this record is missing or if any of the given sign · eddy · FSL version differs from the record.
  - The b0 pair · mask are as now (`fslroi` first b0, `fslmaths -Tmean`, `bet -m -f 0.25` → nodif_brain).
  - Field map: magnitude image `bet -m -f 0.5` → erode the mask once (`-ero`) to leave out the edge phase → `fsl_prepare_fieldmap SIEMENS 위상차 침식한-크기-뇌 fmap_rads ΔTE` (placeholders: phase difference, eroded magnitude brain) → divide by 2π to get Hz, multiply by the sign → dilate four times outside the brain (`-dilM`, FMAP_DILATE = 4) → register the magnitude brain to nodif_brain with 6 degrees of freedom normmi (`flirt`) → with that transform, move the field directly onto the diffusion grid (the grid as is, with the slice count padded to an even number) by trilinear interpolation. For eddy, only `--field=fmap_hz_b0` is added to the current command (`--field_mat` is not used: its direction convention cannot be confirmed from the help text).
  - Unwarped b0: the mean of the b ≤ 50 volumes of the eddy output (b0c_mean), `bet -m -f 0.25` → unwarped mask. dtifit · AMICO use the unwarped mask, and the b0 · mask that are kept are also the unwarped ones (file names are as now, so FLAIR registration · ROI · R_in use them). The two field-map sidecars are also kept.
  - QC (session qc.json, data zone): `nmi_mag_uncorr` = the NMI inside the brain mask before unwarping, after registering the magnitude brain to the mean b0 before unwarping with 6 degrees of freedom normmi (`wmh_register.nmi`, 48 bins); `nmi_mag_corr` = the same with the unwarped mean b0 and the unwarped mask; `field_abs_p95_hz` = the 95 % quantile of the absolute field on the diffusion grid (inside the mask before unwarping). The batch summary (shared) gives only the session counts by unwarping method (topup · field map), the number with `nmi_mag_corr > nmi_mag_uncorr` / total, and the median [quartiles] of the three values (masked below K_CELL). These counts are descriptive and are not a reading criterion of the diagnostic.
- **Sign (pilot rule fixed before processing: the expected sign is written first and the two signs are compared directly)**:
  - Expected sign (derived from the documentation): the pipeline writes the PhaseEncodingDirection of the diffusion sidecar as a vector in acqparams (j → 0 1 0, j- → 0 −1 0), and eddy turns the field (Hz) of `--field` into a displacement of field × readout time along that vector (the same convention as the topup field). `fsl_prepare_fieldmap` outputs the phase difference divided by ΔTE (rad/s) with the sign of the phase difference unchanged, and the pipeline only divides by 2π. So the polarity of phase encoding is carried by acqparams and no separate sign is attached to the field, and the expected sign is +1 for every phase-encoding direction (`pipeline.expected_field_sign`). Whether the sign of the Siemens phase difference matches the field convention of eddy · topup cannot be settled from the documentation (the FUGUE guide also says to check it with data), so +1 is taken as the value that acqparams implies, and the pilot checks it. `fieldmap19.py pilot` derives the expected sign from the phase-encoding directions of the 3 pilot participants (diffusion sidecars of the replication results) and writes it in the pilot list (it stops if the direction of any session is unknown).
  - Pilot: `fieldmap19.py pilot` draws 3 participants from the sorted sample keys with SEED (8141) (numpy default_rng, the same way as the eye-check sample; the key list in the data zone, only counts on screen). These 3 are always processed in two new roots, with the same eddy · FSL version as the main processing — one with +1, one with −1.
  - Comparison measure: only the registration quality between the unwarped mean b0 and the field-map magnitude image (`nmi_mag_corr`). Neither NDI · R_in · lesion contrasts nor any output of the diffusion model is used to choose the sign. The comparison with the b0 before unwarping (`nmi_mag_uncorr`, number of sessions more similar than before unwarping) is written alongside as descriptive only and is not used in the rule — in synthetic data the gain of the right sign is small (+0.001) and the loss of the wrong sign is large (−0.03), so run-to-run jitter of eddy can make the right sign drop out of "more similar than before unwarping", but the difference between the two signs (0.03) does not depend on the value before unwarping.
  - Outcomes (all written in advance, no majority vote, no new threshold): for each person, `nmi_mag_corr` of the +1 root and the −1 root are compared (`fieldmap19.py signcheck --pilot --plus --minus`; equal does not count as higher). (1) One sign is higher in all 3 participants and it is the expected sign → that sign is settled and the sign record is left. (2) The opposite of the expected sign is higher in all 3 → stop and report. (3) Split 2 to 1 → stop. (4) Any tie → stop. (5) A pilot session missing · failed · with a different sign · not on the field-map path (topup etc., the wrong path) · without a value, in either root → stop. (6) The eddy · FSL versions of the two pilot roots differ, or the pilot list has no expected sign → stop without reading. On a stop, no sign is chosen and only what came out is reported (it may be a problem other than the sign).
  - With the settled sign, the whole sample (including the 3 pilot participants) is processed in the main root, and the number of sessions more similar than before unwarping is reported over all of them (descriptive). Only the results of the main root are read.
- **Analysis chain**: in the results folder of the main root, the same stages as 19-3 (wmh segmentation again · register · masks · dx · roi · qc · eye check (3-3 · 5-3 · 18-2 unchanged) · qc-record · posthoc-checks session stages) → `analyze.py replication <필드맵 결과> --out <공유>/rep19fm/replication.md` (placeholders: field-map results folder, shared zone) → `analyze.py fmap19-branch <필드맵 결과> --out <공유>/rep19fm/fmap19_branch.md`. Order: `replication` · `fmap19-branch` are run only after the eye check and `qc-record` are finished — both go through `replication.analyse`, which stops if there is no QC record (an existing guard; confirmed by synthetic tests).
- **Reading (fixed)**: `replication.py` is run unchanged on the field-map results folder — the E2 exemption · protocol filter · the four readings of 19-4 and their "agrees" criteria · the sample-size thresholds (N_CORE 50 · N_DEEP 30) are unchanged, and there is no new threshold. If the pilot rule stops, the main field-map processing and this reading are not done, and only the branch-0 sentence is written. When the main processing was done, branches 1–3 are decided by J · R1 only (`fieldmap19.py branch` chooses from the result of `replication.analyse`). R3 · R4 and the S19 label printed in that report are only descriptions of the field-map results and are not used as a replication decision.
  - Branch 0, the pilot rule stopped (the sign could not be settled, so the main field-map processing was not done): "The field-map diagnostic was not run: a pilot of three participants, under a rule fixed before processing, did not settle the sign of the field map (exploratory)."
  - Branch 0, otherwise stopped at a check of this item before the main processing (sample count differs from the replication report · the image-ID list cannot be built · the phase-encoding direction of the pilot is unknown · the echo times or manufacturer of the field map differ from the protocol · the sign-record check of the main processing): "The field-map diagnostic was not run: it stopped at a check fixed before processing, before any corrected value was seen (exploratory)." Which check it stopped at is written as one phrase in the supplement. The two branch-0 sentences are in `fieldmap19.NOT_RUN` with the same characters.
  - `fmap19-branch` reads only from the main root: a root prepared from the sample list (a root prepared from the pilot list stops it) and processed with the same sign · eddy · FSL version as the sign record settled by the pilot (`fieldmap19.main_root`). Otherwise it writes nothing and stops.
  - Branch 1, J and R1 both agree: "With field-map correction, the core values in the same participants were {Δ} ({lo} to {hi}) with an intra-neurite ratio of {R_in}, and the core readings agreed with the first sample (exploratory)."
  - Branch 2, otherwise (the core contrast can be read): "With field-map correction, the core values in the same participants were {Δ} ({lo} to {hi}) with an intra-neurite ratio of {R_in}; the core readings still did not agree with the first sample (exploratory)."
  - Branch 3, core contrast below N_CORE: "Too few participants remained after field-map correction to read the diagnostic ({n})."
  - The conditional sentence is appended only in branch 1 and only when the 95 % interval of log R_in for the negative control (NAWM_pv − NAWM_deep) of the field-map results includes 0: "This suggests that the b0 equation needs a distortion-corrected b0, which a lesion-free contrast can check (exploratory)."
  - Numbers: {Δ} · {lo} · {hi} = mean and 95 % interval of Δ of the core contrast (center bootstrap stratified by scanner model, as in 19-4), {R_in} = exp(mean of log R_in of the core contrast), {n} = number in the core contrast (masked below K_CELL). Next to the numbers of the sentence, the branch report also gives the number in the core contrast by unwarping method (topup · field map).
  - In every branch (branch 0 included), the S19-c label and the abstract · highlights · conclusion wording do not change, and the lesion-core claim is not reinstated on the basis of this diagnostic.
- **Status · what is not changed**: diagnostic (exploratory). In any branch, the values of the field-map results go only into the supplement and one sentence of the main text, not into figures. The rules of 19-1–19-5, the replication results and the readings of the original sample are not changed at all. Without the new options, the behavior · command lines · outputs of the processing · analysis commands are as now (the processing records of the original sample and the replication are preserved). `replication.py` · `adni_analysis.py` · `posthoc_checks.py` · `wmh_register.py` · `roi_*` · `adni_constants.py` were not modified. Participant-level files (sample · pilot key lists, session QC) are kept only in the data zone; in the shared zone only the batch summary · replication report · branch report (group values, output check of Section 13 unchanged) are created.
