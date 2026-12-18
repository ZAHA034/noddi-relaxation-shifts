# ADNI analysis: further checks of the within-person lesion contrasts (post hoc, exploratory; plan section 18-5)

Post hoc (defined after the results of plan section 18-4), exploratory; rules and readings fixed in plan section 18-5 before any value of these checks was computed. No test and no adjustment for multiplicity; it changes no reading of the plan.

Scripts (sha256 starts): posthoc_checks.py bc2f-d3d4-b7f3-7a1d; posthoc_b0.py 61f2-6515-5acc-c56b; adni_analysis.py 24dd-93b9-502b-996c; adni_stats.py e01f-6dc2-283d-03ae; adni_constants.py 2e51-dea7-28b4-04a4; adni_report.py 6196-4dbb-d211-b2b3; roi_plan.py 64b1-e348-a36c-45a1; roi_masks.py e067-18d4-80e1-6858; relaxsens.py 553f-6b39-c123-8c26; csf_calibration.json 9463-40cd-586c-8624. Cells of 1 to 4 participants read <5; statistics from fewer than 5 participants are not shown. Intervals: centre bootstrap, 10,000 draws of centres, seed 8141, 95 % percentile interval; jackknife: the range of the mean when one centre is left out.

Readings (plan 18-5): joint = does relaxation alone, at any control setting of the prior, reach the 95 % upper ends of Delta and R_in at once (within prior, outside prior only or not reached); too few under 20 participants; undecided when leaving out one centre changes the reading. For main and core the |mean log R_in| of the negative control is added to the upper end of R_in first.

## Sessions

Sessions in the participant-level table by status: ok 475; roi masks missing <5. Participants left after E1 to E8: 450.

## Group G1 (median TE 71 ms; median TR 3400 ms (275 sidecars); participants kept 275)

| contrast | n | centres | quantity | mean | 95 % bootstrap interval | jackknife range |
|---|---|---|---|---|---|---|
| core_pv | 204 | 18 | Delta (logit NDI) | -1.5085 | [-1.5335, -1.4755] | [-1.515, -1.4999] |
| core_pv | 204 | 18 | log R_in (intra-neurite) | -0.5007 | [-0.5184, -0.4778] | [-0.5059, -0.4947] |
| core_pv | 204 | 18 | log b0 ratio | 0.5233 | [0.5118, 0.5356] | - |
| core_pv | 204 | 18 | log (1 - FWF) ratio | -0.0994 | [-0.1091, -0.09] | - |
| core_pv | 204 | 18 | log AD ratio | 0.1962 | [0.1897, 0.2024] | - |
| core_deep | 74 | 17 | Delta (logit NDI) | -1.0535 | [-1.126, -0.9851] | [-1.0795, -1.0381] |
| core_deep | 74 | 17 | log R_in (intra-neurite) | -0.2721 | [-0.3123, -0.2349] | [-0.2862, -0.2618] |
| core_deep | 74 | 17 | log b0 ratio | 0.4863 | [0.4658, 0.5089] | - |
| core_deep | 74 | 17 | log (1 - FWF) ratio | -0.1283 | [-0.1367, -0.1196] | - |
| core_deep | 74 | 17 | log AD ratio | 0.269 | [0.2471, 0.2914] | - |
| main | 259 | 18 | Delta (logit NDI) | -1.124 | [-1.1473, -1.0989] | [-1.1276, -1.1167] |
| main | 259 | 18 | log R_in (intra-neurite) | -0.3412 | [-0.3539, -0.3282] | [-0.3449, -0.337] |
| main | 259 | 18 | log b0 ratio | 0.4228 | [0.4136, 0.4332] | - |
| main | 259 | 18 | log (1 - FWF) ratio | -0.0937 | [-0.0995, -0.0879] | - |
| main | 259 | 18 | log AD ratio | 0.2494 | [0.2414, 0.2582] | - |
| core | 210 | 18 | Delta (logit NDI) | -1.4261 | [-1.4511, -1.3916] | [-1.4312, -1.4177] |
| core | 210 | 18 | log R_in (intra-neurite) | -0.487 | [-0.5034, -0.4671] | [-0.4913, -0.4815] |
| core | 210 | 18 | log b0 ratio | 0.5246 | [0.5141, 0.5346] | - |
| core | 210 | 18 | log (1 - FWF) ratio | -0.1218 | [-0.1303, -0.1134] | - |
| core | 210 | 18 | log AD ratio | 0.3135 | [0.3063, 0.3199] | - |
| pv | 259 | 18 | Delta (logit NDI) | -1.2016 | [-1.2262, -1.1761] | [-1.207, -1.1926] |
| pv | 259 | 18 | log R_in (intra-neurite) | -0.3515 | [-0.3647, -0.3384] | [-0.3543, -0.3464] |
| pv | 259 | 18 | log b0 ratio | 0.4208 | [0.4084, 0.4342] | - |
| pv | 259 | 18 | log (1 - FWF) ratio | -0.0712 | [-0.0777, -0.065] | - |
| pv | 259 | 18 | log AD ratio | 0.1337 | [0.1261, 0.1424] | - |
| deep | 146 | 18 | Delta (logit NDI) | -0.8347 | [-0.867, -0.8033] | [-0.8422, -0.8267] |
| deep | 146 | 18 | log R_in (intra-neurite) | -0.1826 | [-0.1963, -0.1697] | [-0.1877, -0.1799] |
| deep | 146 | 18 | log b0 ratio | 0.3965 | [0.383, 0.4081] | - |
| deep | 146 | 18 | log (1 - FWF) ratio | -0.1014 | [-0.1087, -0.0941] | - |
| deep | 146 | 18 | log AD ratio | 0.2204 | [0.2123, 0.2289] | - |
| negctrl | 275 | 18 | Delta (logit NDI) | 0.0789 | [0.0713, 0.0863] | [0.0767, 0.0807] |
| negctrl | 275 | 18 | log R_in (intra-neurite) | -0.0062 | [-0.0158, 0.0033] | [-0.0112, -0.005] |
| negctrl | 275 | 18 | log b0 ratio | 0.0086 | [-0.0016, 0.0187] | - |
| negctrl | 275 | 18 | log (1 - FWF) ratio | -0.0344 | [-0.0368, -0.0324] | - |
| negctrl | 275 | 18 | log AD ratio | 0.1808 | [0.1778, 0.184] | - |

Contrasts: core_pv = WMH core (f >= 0.9) in the periventricular band against periventricular NAWM; core_deep = WMH core in the deep band against deep NAWM; main = WMH (f >= 0.5) against NAWM, the ROIs of H1; core = WMH core (f >= 0.9) against NAWM, as S4; pv = periventricular WMH against periventricular NAWM, as S5; deep = deep WMH against deep NAWM, as S5; negctrl = negative control: periventricular NAWM against deep NAWM.
Participant ROIs whose S_in differs from the table of plan 18-4: 0.

Negative control |mean log R_in| added for main and core: 0.0062.

| contrast | joint reading (D2) |
|---|---|
| core_pv | undecided (one centre changes it) |
| core_deep | within prior |
| main | within prior |
| core | outside prior only |
| pv | within prior |
| deep | within prior |


| contrast | free-water grid reading (D3) | cells |
|---|---|---|
| core_pv | D3 (b): reached inside the prior at 12 of 20 (k_L, k_N) cells | k_L 0.7, k_N 1.46: within prior; k_L 0.7, k_N 2.0: within prior; k_L 0.7, k_N 2.5: within prior; k_L 0.7, k_N 3.9: within prior; k_L 1.0, k_N 1.46: within prior; k_L 1.0, k_N 2.0: within prior; k_L 1.0, k_N 2.5: within prior; k_L 1.0, k_N 3.9: within prior; k_L 1.46, k_N 1.46: outside prior only; k_L 1.46, k_N 2.0: within prior; k_L 1.46, k_N 2.5: within prior; k_L 1.46, k_N 3.9: within prior; k_L 2.0, k_N 1.46: outside prior only; k_L 2.0, k_N 2.0: outside prior only; k_L 2.0, k_N 2.5: outside prior only; k_L 2.0, k_N 3.9: within prior; k_L 3.9, k_N 1.46: not reached; k_L 3.9, k_N 2.0: outside prior only; k_L 3.9, k_N 2.5: outside prior only; k_L 3.9, k_N 3.9: outside prior only |
| core_deep | D3 (b): reached inside the prior at 20 of 20 (k_L, k_N) cells | k_L 0.7, k_N 1.46: within prior; k_L 0.7, k_N 2.0: within prior; k_L 0.7, k_N 2.5: within prior; k_L 0.7, k_N 3.9: within prior; k_L 1.0, k_N 1.46: within prior; k_L 1.0, k_N 2.0: within prior; k_L 1.0, k_N 2.5: within prior; k_L 1.0, k_N 3.9: within prior; k_L 1.46, k_N 1.46: within prior; k_L 1.46, k_N 2.0: within prior; k_L 1.46, k_N 2.5: within prior; k_L 1.46, k_N 3.9: within prior; k_L 2.0, k_N 1.46: within prior; k_L 2.0, k_N 2.0: within prior; k_L 2.0, k_N 2.5: within prior; k_L 2.0, k_N 3.9: within prior; k_L 3.9, k_N 1.46: within prior; k_L 3.9, k_N 2.0: within prior; k_L 3.9, k_N 2.5: within prior; k_L 3.9, k_N 3.9: within prior |
| main | D3 (b): reached inside the prior at 20 of 20 (k_L, k_N) cells | k_L 0.7, k_N 1.46: within prior; k_L 0.7, k_N 2.0: within prior; k_L 0.7, k_N 2.5: within prior; k_L 0.7, k_N 3.9: within prior; k_L 1.0, k_N 1.46: within prior; k_L 1.0, k_N 2.0: within prior; k_L 1.0, k_N 2.5: within prior; k_L 1.0, k_N 3.9: within prior; k_L 1.46, k_N 1.46: within prior; k_L 1.46, k_N 2.0: within prior; k_L 1.46, k_N 2.5: within prior; k_L 1.46, k_N 3.9: within prior; k_L 2.0, k_N 1.46: within prior; k_L 2.0, k_N 2.0: within prior; k_L 2.0, k_N 2.5: within prior; k_L 2.0, k_N 3.9: within prior; k_L 3.9, k_N 1.46: within prior; k_L 3.9, k_N 2.0: within prior; k_L 3.9, k_N 2.5: within prior; k_L 3.9, k_N 3.9: within prior |
| core | D3 (b): reached inside the prior at 15 of 20 (k_L, k_N) cells | k_L 0.7, k_N 1.46: within prior; k_L 0.7, k_N 2.0: within prior; k_L 0.7, k_N 2.5: within prior; k_L 0.7, k_N 3.9: within prior; k_L 1.0, k_N 1.46: within prior; k_L 1.0, k_N 2.0: within prior; k_L 1.0, k_N 2.5: within prior; k_L 1.0, k_N 3.9: within prior; k_L 1.46, k_N 1.46: within prior; k_L 1.46, k_N 2.0: within prior; k_L 1.46, k_N 2.5: within prior; k_L 1.46, k_N 3.9: within prior; k_L 2.0, k_N 1.46: outside prior only; k_L 2.0, k_N 2.0: within prior; k_L 2.0, k_N 2.5: within prior; k_L 2.0, k_N 3.9: within prior; k_L 3.9, k_N 1.46: outside prior only; k_L 3.9, k_N 2.0: outside prior only; k_L 3.9, k_N 2.5: outside prior only; k_L 3.9, k_N 3.9: outside prior only |


D4: participants with a CSF reference 275 (without one 0): with an SNR value 275, with only a lower bound (instrument saturated) 0, above the calibrated range 0; share with only a bound 0. Effective NAWM SNR where a value is given: median 9.651 (quartiles 8.9608, 10.4117). Validity gate: Spearman of NAWM NDI on log SNR -0.0673 [-0.2059, 0.0399] -> not passed.
Reading: D4 (c): the instrument is uninformative.

D5: sidecars with NORM in ImageType 211 of 275; receive coils: HeadNeck_20 88; HeadNeck_64 152; Head_32 35.

## Group G2 (median TE 71 ms; median TR 3400 ms (171 sidecars); participants kept 171)

| contrast | n | centres | quantity | mean | 95 % bootstrap interval | jackknife range |
|---|---|---|---|---|---|---|
| core_pv | 130 | 14 | Delta (logit NDI) | -1.5081 | [-1.5602, -1.4669] | [-1.5236, -1.4885] |
| core_pv | 130 | 14 | log R_in (intra-neurite) | -0.5033 | [-0.5395, -0.4763] | [-0.512, -0.4887] |
| core_pv | 130 | 14 | log b0 ratio | 0.5192 | [0.5074, 0.5348] | - |
| core_pv | 130 | 14 | log (1 - FWF) ratio | -0.0955 | [-0.1035, -0.0898] | - |
| core_pv | 130 | 14 | log AD ratio | 0.1965 | [0.1839, 0.2119] | - |
| core_deep | 48 | 11 | Delta (logit NDI) | -1.0195 | [-1.0672, -0.9659] | [-1.0344, -0.9978] |
| core_deep | 48 | 11 | log R_in (intra-neurite) | -0.2471 | [-0.259, -0.2272] | [-0.2505, -0.2428] |
| core_deep | 48 | 11 | log b0 ratio | 0.4707 | [0.4492, 0.4934] | - |
| core_deep | 48 | 11 | log (1 - FWF) ratio | -0.1192 | [-0.1271, -0.1092] | - |
| core_deep | 48 | 11 | log AD ratio | 0.2482 | [0.2295, 0.2639] | - |
| main | 165 | 15 | Delta (logit NDI) | -1.1349 | [-1.1704, -1.0974] | [-1.1454, -1.119] |
| main | 165 | 15 | log R_in (intra-neurite) | -0.3511 | [-0.3709, -0.3284] | [-0.3564, -0.3418] |
| main | 165 | 15 | log b0 ratio | 0.4218 | [0.4165, 0.432] | - |
| main | 165 | 15 | log (1 - FWF) ratio | -0.0944 | [-0.1004, -0.0884] | - |
| main | 165 | 15 | log AD ratio | 0.2522 | [0.2454, 0.2579] | - |
| core | 133 | 14 | Delta (logit NDI) | -1.4276 | [-1.4816, -1.3858] | [-1.4447, -1.4052] |
| core | 133 | 14 | log R_in (intra-neurite) | -0.4887 | [-0.5222, -0.4621] | [-0.4958, -0.475] |
| core | 133 | 14 | log b0 ratio | 0.5201 | [0.5109, 0.531] | - |
| core | 133 | 14 | log (1 - FWF) ratio | -0.1168 | [-0.1223, -0.1124] | - |
| core | 133 | 14 | log AD ratio | 0.3147 | [0.3034, 0.328] | - |
| pv | 164 | 15 | Delta (logit NDI) | -1.2154 | [-1.2479, -1.1797] | [-1.2237, -1.2002] |
| pv | 164 | 15 | log R_in (intra-neurite) | -0.3654 | [-0.388, -0.3437] | [-0.3698, -0.3538] |
| pv | 164 | 15 | log b0 ratio | 0.4218 | [0.4138, 0.4321] | - |
| pv | 164 | 15 | log (1 - FWF) ratio | -0.074 | [-0.0808, -0.0676] | - |
| pv | 164 | 15 | log AD ratio | 0.1351 | [0.1273, 0.1427] | - |
| deep | 86 | 13 | Delta (logit NDI) | -0.8115 | [-0.8384, -0.7789] | [-0.8209, -0.8049] |
| deep | 86 | 13 | log R_in (intra-neurite) | -0.1725 | [-0.1836, -0.1545] | [-0.1765, -0.1668] |
| deep | 86 | 13 | log b0 ratio | 0.3862 | [0.3687, 0.4027] | - |
| deep | 86 | 13 | log (1 - FWF) ratio | -0.099 | [-0.1073, -0.0889] | - |
| deep | 86 | 13 | log AD ratio | 0.215 | [0.1989, 0.2252] | - |
| negctrl | 171 | 15 | Delta (logit NDI) | 0.0702 | [0.0597, 0.0787] | [0.0658, 0.0734] |
| negctrl | 171 | 15 | log R_in (intra-neurite) | -0.0076 | [-0.0192, 0.004] | [-0.011, -0.0035] |
| negctrl | 171 | 15 | log b0 ratio | 0.0086 | [-0.0016, 0.0215] | - |
| negctrl | 171 | 15 | log (1 - FWF) ratio | -0.0324 | [-0.0349, -0.0301] | - |
| negctrl | 171 | 15 | log AD ratio | 0.1848 | [0.1791, 0.1903] | - |

Contrasts: core_pv = WMH core (f >= 0.9) in the periventricular band against periventricular NAWM; core_deep = WMH core in the deep band against deep NAWM; main = WMH (f >= 0.5) against NAWM, the ROIs of H1; core = WMH core (f >= 0.9) against NAWM, as S4; pv = periventricular WMH against periventricular NAWM, as S5; deep = deep WMH against deep NAWM, as S5; negctrl = negative control: periventricular NAWM against deep NAWM.
Participant ROIs whose S_in differs from the table of plan 18-4: 0.

Negative control |mean log R_in| added for main and core: 0.0076.

| contrast | joint reading (D2) |
|---|---|
| core_pv | undecided (one centre changes it) |
| core_deep | within prior |
| main | within prior |
| core | outside prior only |
| pv | within prior |
| deep | within prior |


| contrast | free-water grid reading (D3) | cells |
|---|---|---|
| core_pv | D3 (b): reached inside the prior at 12 of 20 (k_L, k_N) cells | k_L 0.7, k_N 1.46: within prior; k_L 0.7, k_N 2.0: within prior; k_L 0.7, k_N 2.5: within prior; k_L 0.7, k_N 3.9: within prior; k_L 1.0, k_N 1.46: within prior; k_L 1.0, k_N 2.0: within prior; k_L 1.0, k_N 2.5: within prior; k_L 1.0, k_N 3.9: within prior; k_L 1.46, k_N 1.46: outside prior only; k_L 1.46, k_N 2.0: within prior; k_L 1.46, k_N 2.5: within prior; k_L 1.46, k_N 3.9: within prior; k_L 2.0, k_N 1.46: outside prior only; k_L 2.0, k_N 2.0: outside prior only; k_L 2.0, k_N 2.5: outside prior only; k_L 2.0, k_N 3.9: within prior; k_L 3.9, k_N 1.46: not reached; k_L 3.9, k_N 2.0: outside prior only; k_L 3.9, k_N 2.5: outside prior only; k_L 3.9, k_N 3.9: outside prior only |
| core_deep | D3 (b): reached inside the prior at 20 of 20 (k_L, k_N) cells | k_L 0.7, k_N 1.46: within prior; k_L 0.7, k_N 2.0: within prior; k_L 0.7, k_N 2.5: within prior; k_L 0.7, k_N 3.9: within prior; k_L 1.0, k_N 1.46: within prior; k_L 1.0, k_N 2.0: within prior; k_L 1.0, k_N 2.5: within prior; k_L 1.0, k_N 3.9: within prior; k_L 1.46, k_N 1.46: within prior; k_L 1.46, k_N 2.0: within prior; k_L 1.46, k_N 2.5: within prior; k_L 1.46, k_N 3.9: within prior; k_L 2.0, k_N 1.46: within prior; k_L 2.0, k_N 2.0: within prior; k_L 2.0, k_N 2.5: within prior; k_L 2.0, k_N 3.9: within prior; k_L 3.9, k_N 1.46: within prior; k_L 3.9, k_N 2.0: within prior; k_L 3.9, k_N 2.5: within prior; k_L 3.9, k_N 3.9: within prior |
| main | D3 (b): reached inside the prior at 20 of 20 (k_L, k_N) cells | k_L 0.7, k_N 1.46: within prior; k_L 0.7, k_N 2.0: within prior; k_L 0.7, k_N 2.5: within prior; k_L 0.7, k_N 3.9: within prior; k_L 1.0, k_N 1.46: within prior; k_L 1.0, k_N 2.0: within prior; k_L 1.0, k_N 2.5: within prior; k_L 1.0, k_N 3.9: within prior; k_L 1.46, k_N 1.46: within prior; k_L 1.46, k_N 2.0: within prior; k_L 1.46, k_N 2.5: within prior; k_L 1.46, k_N 3.9: within prior; k_L 2.0, k_N 1.46: within prior; k_L 2.0, k_N 2.0: within prior; k_L 2.0, k_N 2.5: within prior; k_L 2.0, k_N 3.9: within prior; k_L 3.9, k_N 1.46: within prior; k_L 3.9, k_N 2.0: within prior; k_L 3.9, k_N 2.5: within prior; k_L 3.9, k_N 3.9: within prior |
| core | D3 (b): reached inside the prior at 16 of 20 (k_L, k_N) cells | k_L 0.7, k_N 1.46: within prior; k_L 0.7, k_N 2.0: within prior; k_L 0.7, k_N 2.5: within prior; k_L 0.7, k_N 3.9: within prior; k_L 1.0, k_N 1.46: within prior; k_L 1.0, k_N 2.0: within prior; k_L 1.0, k_N 2.5: within prior; k_L 1.0, k_N 3.9: within prior; k_L 1.46, k_N 1.46: within prior; k_L 1.46, k_N 2.0: within prior; k_L 1.46, k_N 2.5: within prior; k_L 1.46, k_N 3.9: within prior; k_L 2.0, k_N 1.46: within prior; k_L 2.0, k_N 2.0: within prior; k_L 2.0, k_N 2.5: within prior; k_L 2.0, k_N 3.9: within prior; k_L 3.9, k_N 1.46: outside prior only; k_L 3.9, k_N 2.0: outside prior only; k_L 3.9, k_N 2.5: outside prior only; k_L 3.9, k_N 3.9: outside prior only |


D4: participants with a CSF reference 171 (without one 0): with an SNR value 171, with only a lower bound (instrument saturated) 0, above the calibrated range 0; share with only a bound 0. Effective NAWM SNR where a value is given: median 9.8017 (quartiles 9.1633, 10.6163). Validity gate: Spearman of NAWM NDI on log SNR -0.1599 [-0.282, -0.0165] -> passed.
Reading: D4 (b2): the core values did not change with SNR as a noise floor would make them.

| outcome | n | slope on log SNR (age, log core voxels) | 95 % bootstrap interval |
|---|---|---|---|
| delta | 133 | 0.4968 | [0.1909, 1.0872] |
| lRin | 133 | 0.0938 | [-0.0627, 0.4563] |
| ndi_n | 133 | -0.0602 | [-0.1102, -0.0218] |


D5: sidecars with NORM in ImageType 144 of 171; receive coils: HeadNeck_20 11; HeadNeck_64 140; Head_32 20.

## Over the scanner groups (plan 18-5)

| contrast | joint reading over the groups |
|---|---|
| core_pv | undecided (one centre changes it) |
| core_deep | within prior |
| main | within prior |
| core | outside prior only |
| pv | within prior |
| deep | within prior |


Pre-written sentences selected: D2 (e): undecided; D3 (b); D4: groups differ (D4 (c): the instrument is uninformative; D4 (b2): the core values did not change with SNR as a noise floor would make them).

