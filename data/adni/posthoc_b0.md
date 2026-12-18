# ADNI analysis: compartment signals from the mean b0, WMH against NAWM (post hoc, exploratory)

Post hoc (defined after the results stage), exploratory; not in the frozen plan (its record is plan section 18-4). No test and no adjustment for multiplicity; it changes no reading of the plan.

Scripts (sha256 starts): posthoc_b0.py 61f2-6515-5acc-c56b; adni_analysis.py 24dd-93b9-502b-996c; adni_stats.py e01f-6dc2-283d-03ae; adni_constants.py 2e51-dea7-28b4-04a4; adni_report.py 6196-4dbb-d211-b2b3; roi_plan.py 64b1-e348-a36c-45a1; roi_masks.py e067-18d4-80e1-6858. Cells of 1 to 4 participants read <5; statistics from fewer than 5 participants are not shown. Intervals: centre bootstrap, 10,000 draws of centres, seed 8141, 95 % percentile interval.

## Definitions

- Per diffusion voxel, from the kept mean b0 (no diffusion weighting: weighted by T2 at the bundle TE, by T1 at the TR, by proton density and by the receive field) and the NODDI signal fractions: tissue S_t = b0 (1 - FWF), intra-neurite S_in = S_t NDI, extra-neurite S_en = S_t (1 - NDI). Each ROI value is the plain mean over the ROI voxels (voxel rules of plan section 6) where b0, NDI and FWF are finite.
- Within a person, WMH against NAWM (natural logarithm): log R_t = log of S_t in WMH over S_t in NAWM; log R_in and log R_en in the same way.
- Delta = logit NDI in WMH minus logit NDI in NAWM, ROI means first, clipped as in plan section 7 (the coordinate of H1).
- Relaxation only: if Delta came only from a longer extra-neurite T2 with proton density, T1 and receive field unchanged, the intra-neurite signal would not change (log R_in = 0, log R_en = minus Delta) and R_t,pred = NDI_NAWM + (1 - NDI_NAWM) exp(-Delta), which equals NDI_NAWM over NDI_WMH.
- k = R_t,obs over R_t,pred: the factor that relaxation alone would need from proton density (raises the lesion signal), T1 at the TR (lowers it) and the receive field (cancels approximately within one distance band). A change of the true neurite fraction alone gives k = the ratio of the true fractions (below 1 for a loss).
- At the level of ROI means the quantities are tied: log k = log R_in = log R_en + Delta, because the apparent NDI is S_in over S_t. The values below differ from these identities only by the gap between the mean of a voxel-wise product and the product of the means.
- Participants: those kept by the exclusions E1 to E8 of the results stage in a scanner group of 20 or more, with at least 10 diffusion voxels in the WMH-side ROI of the contrast and a centre.

## Sessions

Sessions in the participant-level table by status: ok 475; roi masks missing <5. Participants left after E1 to E8: 450.

## Results

Group G1 (median TE 71 ms; median TR 3400 ms from the kept diffusion sidecars (275 sessions); participants kept 275)

| contrast | n | centres | quantity | mean | 95 % bootstrap interval |
|---|---|---|---|---|---|
| main | 259 | 18 | log R_t (tissue) | 0.3223 | [0.3126, 0.3313] |
| main | 259 | 18 | log R_in (intra-neurite) | -0.3412 | [-0.3539, -0.3282] |
| main | 259 | 18 | log R_en (extra-neurite) | 0.8005 | [0.7827, 0.8153] |
| main | 259 | 18 | Delta (logit NDI, WMH minus NAWM) | -1.124 | [-1.1473, -1.0989] |
| main | 259 | 18 | log R_t,pred (relaxation only) | 0.6465 | [0.6307, 0.6619] |
| main | 259 | 18 | log k (log R_t minus log R_t,pred) | -0.3242 | [-0.3371, -0.3107] |
| main | 259 | 18 | k (exp of the mean log k) | 0.7231 | [0.7138, 0.7329] |
| core | 210 | 18 | log R_t (tissue) | 0.3985 | [0.3852, 0.4091] |
| core | 210 | 18 | log R_in (intra-neurite) | -0.487 | [-0.5034, -0.4671] |
| core | 210 | 18 | log R_en (extra-neurite) | 0.9469 | [0.9239, 0.963] |
| core | 210 | 18 | Delta (logit NDI, WMH minus NAWM) | -1.4261 | [-1.4511, -1.3916] |
| core | 210 | 18 | log R_t,pred (relaxation only) | 0.8741 | [0.8513, 0.891] |
| core | 210 | 18 | log k (log R_t minus log R_t,pred) | -0.4755 | [-0.4917, -0.4562] |
| core | 210 | 18 | k (exp of the mean log k) | 0.6216 | [0.6116, 0.6337] |
| periventricular band | 259 | 18 | log R_t (tissue) | 0.3473 | [0.3385, 0.3575] |
| periventricular band | 259 | 18 | log R_in (intra-neurite) | -0.3515 | [-0.3647, -0.3384] |
| periventricular band | 259 | 18 | log R_en (extra-neurite) | 0.8555 | [0.8383, 0.8712] |
| periventricular band | 259 | 18 | Delta (logit NDI, WMH minus NAWM) | -1.2016 | [-1.2262, -1.1761] |
| periventricular band | 259 | 18 | log R_t,pred (relaxation only) | 0.6867 | [0.6704, 0.7032] |
| periventricular band | 259 | 18 | log k (log R_t minus log R_t,pred) | -0.3395 | [-0.3528, -0.3262] |
| periventricular band | 259 | 18 | k (exp of the mean log k) | 0.7121 | [0.7027, 0.7217] |
| deep band | 146 | 18 | log R_t (tissue) | 0.2939 | [0.2782, 0.3095] |
| deep band | 146 | 18 | log R_in (intra-neurite) | -0.1826 | [-0.1963, -0.1697] |
| deep band | 146 | 18 | log R_en (extra-neurite) | 0.6671 | [0.6401, 0.6925] |
| deep band | 146 | 18 | Delta (logit NDI, WMH minus NAWM) | -0.8347 | [-0.867, -0.8033] |
| deep band | 146 | 18 | log R_t,pred (relaxation only) | 0.4644 | [0.4448, 0.4854] |
| deep band | 146 | 18 | log k (log R_t minus log R_t,pred) | -0.1704 | [-0.1838, -0.1579] |
| deep band | 146 | 18 | k (exp of the mean log k) | 0.8433 | [0.8321, 0.8539] |

Contrasts: main = WMH (f_WMH at least 0.5) against NAWM, the ROIs of H1; core = WMH core (f_WMH at least 0.9) against NAWM, as sensitivity S4; periventricular band = periventricular WMH against periventricular NAWM, as S5; deep band = deep WMH against deep NAWM, as S5.
Participant ROIs whose voxel count or mean NDI differs from the ROI table of the results stage: 0.

Group G2 (median TE 71 ms; median TR 3400 ms from the kept diffusion sidecars (171 sessions); participants kept 171)

| contrast | n | centres | quantity | mean | 95 % bootstrap interval |
|---|---|---|---|---|---|
| main | 165 | 15 | log R_t (tissue) | 0.3204 | [0.3124, 0.3318] |
| main | 165 | 15 | log R_in (intra-neurite) | -0.3511 | [-0.3709, -0.3284] |
| main | 165 | 15 | log R_en (extra-neurite) | 0.7999 | [0.7831, 0.8178] |
| main | 165 | 15 | Delta (logit NDI, WMH minus NAWM) | -1.1349 | [-1.1704, -1.0974] |
| main | 165 | 15 | log R_t,pred (relaxation only) | 0.6557 | [0.6303, 0.68] |
| main | 165 | 15 | log k (log R_t minus log R_t,pred) | -0.3354 | [-0.3552, -0.312] |
| main | 165 | 15 | k (exp of the mean log k) | 0.7151 | [0.7011, 0.732] |
| core | 133 | 14 | log R_t (tissue) | 0.3994 | [0.3898, 0.4105] |
| core | 133 | 14 | log R_in (intra-neurite) | -0.4887 | [-0.5222, -0.4621] |
| core | 133 | 14 | log R_en (extra-neurite) | 0.9458 | [0.9248, 0.97] |
| core | 133 | 14 | Delta (logit NDI, WMH minus NAWM) | -1.4276 | [-1.4816, -1.3858] |
| core | 133 | 14 | log R_t,pred (relaxation only) | 0.8777 | [0.849, 0.9164] |
| core | 133 | 14 | log k (log R_t minus log R_t,pred) | -0.4783 | [-0.5102, -0.4529] |
| core | 133 | 14 | k (exp of the mean log k) | 0.6198 | [0.6004, 0.6358] |
| periventricular band | 164 | 15 | log R_t (tissue) | 0.3448 | [0.3365, 0.355] |
| periventricular band | 164 | 15 | log R_in (intra-neurite) | -0.3654 | [-0.388, -0.3437] |
| periventricular band | 164 | 15 | log R_en (extra-neurite) | 0.8534 | [0.8364, 0.8692] |
| periventricular band | 164 | 15 | Delta (logit NDI, WMH minus NAWM) | -1.2154 | [-1.2479, -1.1797] |
| periventricular band | 164 | 15 | log R_t,pred (relaxation only) | 0.6998 | [0.6749, 0.7239] |
| periventricular band | 164 | 15 | log k (log R_t minus log R_t,pred) | -0.3549 | [-0.3777, -0.3319] |
| periventricular band | 164 | 15 | k (exp of the mean log k) | 0.7012 | [0.6855, 0.7175] |
| deep band | 86 | 13 | log R_t (tissue) | 0.2857 | [0.2681, 0.3036] |
| deep band | 86 | 13 | log R_in (intra-neurite) | -0.1725 | [-0.1836, -0.1545] |
| deep band | 86 | 13 | log R_en (extra-neurite) | 0.6539 | [0.6272, 0.6779] |
| deep band | 86 | 13 | Delta (logit NDI, WMH minus NAWM) | -0.8115 | [-0.8384, -0.7789] |
| deep band | 86 | 13 | log R_t,pred (relaxation only) | 0.4464 | [0.4231, 0.4662] |
| deep band | 86 | 13 | log k (log R_t minus log R_t,pred) | -0.1607 | [-0.1706, -0.1447] |
| deep band | 86 | 13 | k (exp of the mean log k) | 0.8516 | [0.8431, 0.8652] |

Contrasts: main = WMH (f_WMH at least 0.5) against NAWM, the ROIs of H1; core = WMH core (f_WMH at least 0.9) against NAWM, as sensitivity S4; periventricular band = periventricular WMH against periventricular NAWM, as S5; deep band = deep WMH against deep NAWM, as S5.
Participant ROIs whose voxel count or mean NDI differs from the ROI table of the results stage: 0.

