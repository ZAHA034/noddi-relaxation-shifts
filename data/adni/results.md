# ADNI analysis: group-level results

Scripts (sha256 starts): adni_constants.py 2e51-dea7-28b4-04a4; adni_stats.py e01f-6dc2-283d-03ae; adni_analysis.py 24dd-93b9-502b-996c; adni_report.py 6196-4dbb-d211-b2b3; roi_masks.py e067-18d4-80e1-6858; roi_plan.py 64b1-e348-a36c-45a1. Cells of 1 to 4 participants read <5; statistics from fewer than 5 participants are not shown. Interval levels: primary 97.5 %, secondary 98.75 %, other 95 %; bootstrap 10,000 draws of centres, seed 8141.

## T1. Scanner groups

| group | median TE (ms) | participants | 20 or more |
|---|---|---|---|
| G1 | 71 | 296 | yes |
| G2 | 71 | 175 | yes |
| G3 | 93 | <5 | no |
| G4 | 71 | <5 | no |

## T2. Inclusion flow (participants left after each rule, by diagnosis)

| rule | text | CN | MCI | Dementia | no diagnosis |
|---|---|---|---|---|---|
| start | sessions in the results folder | 286 | 111 | 31 | 49 |
| E1 | failed, or an input file missing | 286 | 110 | 31 | 47 |
| E2 | no reverse phase-encoding series | 276 | 106 | 30 | 46 |
| E3 | mean relative motion above 1 mm | 276 | 106 | 30 | 44 |
| E4 | SynthSeg failed or white-matter QC score below 0.65 | 276 | 106 | 30 | 44 |
| E5 | WMH tool output missing or grids differ | 276 | 106 | 30 | 44 |
| E6 | registration QC failed | 273 | 105 | 29 | 43 |
| E7 | brain mask covers under 0.95 of the carried white matter | 273 | 105 | 29 | 43 |
| E8 | NAWM under 1000 diffusion voxels | 273 | 105 | 29 | 43 |

Share excluded by diagnostic group (reported, not tested): The proportion of participants excluded by the rules differed between diagnostic groups by less than 10 percentage points (largest difference 0.9 points; CN 4.5 %, MCI 5.4 %); counts are in the inclusion flow. For Dementia the share is not shown because a count is below five.

## T3. Quality control

Positive control: median MD difference WMH minus NAWM 3.03e-04 mm2 per s (428 participants); passed: yes.

- relative motion (mm), median and quartiles: 0.314 [0.273, 0.366]
- eye check: sessions looked at: 31
- eye check: random sample failures, round 1: 0 of 20

Session SNR proxy of the kept mean b0 (median NAWM b0 divided by the noise sigma of the background; not a temporal SNR), by diagnosis:

| diagnosis | n | median | quartiles |
|---|---|---|---|
| CN | 273 | 6.2152 | [5.4425, 7.079] |
| MCI | 105 | 6.0237 | [5.3176, 6.8041] |
| Dementia | 29 | 6.3583 | [5.5648, 7.1717] |


## T4. WMH volume and agreement with the external volume

Matched with the external table: 392; verdict by the fixed rule: keep roles.
- main tool: Spearman rho 0.9409; Lin concordance of log volume 0.6769; ratio tool to reference, median 3.1911 (quartiles [2.1363, 5.5036]).

Group G1: WMH volume (ml) by diagnosis

| diagnosis | n | median | quartiles |
|---|---|---|---|
| CN | 148 | 2.2475 | [0.9085, 4.759] |
| MCI | 78 | 4.5655 | [1.2305, 11.184] |
| Dementia | 20 | 9.5905 | [4.9143, 15.8475] |

Group G2: WMH volume (ml) by diagnosis

| diagnosis | n | median | quartiles |
|---|---|---|---|
| CN | 123 | 2.399 | [1.021, 5.865] |
| MCI | 27 | 5.032 | [1.404, 12.848] |
| Dementia | 9 | 7.212 | [3.562, 9.555] |

## T5. ROI size (diffusion voxels) and means touched by the clip

| group | ROI | n | median | quartiles | means clipped |
|---|---|---|---|---|---|
| G1 | WMH | 275 | 206 | [70, 744] | 0 |
| G1 | NAWM | 275 | 31432 | [28139, 35354.5] | 0 |
| G2 | WMH | 171 | 234 | [78, 765] | <5 |
| G2 | NAWM | 171 | 31061 | [26792.5, 34586.5] | 0 |

## T6. Primary and secondary results

Group G1 (median TE 71 ms)

| hypothesis | estimate (logit) | family level | family interval | 95 % interval | bootstrap interval | p | n | centres | direction reading | raw-scale difference (descriptive companion, same level and method) |
|---|---|---|---|---|---|---|---|---|---|---|
| H1 | -1.124 | 97.5 % | [-1.1541, -1.0939] | [-1.1498, -1.0982] | [-1.1504, -1.0959] | <0.001 | 259 | 18 | direction agrees | NDI -0.2668 [-0.2734, -0.2603] |
| H2 | -0.0937 | 97.5 % | [-0.2132, 0.0258] | [-0.1963, 0.0089] | [-0.2352, -0.0134] | 0.0708 | 246 | 18 | cannot be decided | NDI -0.0232 [-0.0527, 0.0064] |
| H3 | 0.8591 | 98.75 % | [0.8038, 0.9145] | [0.8173, 0.901] | [0.8144, 0.9099] | <0.001 | 259 | 18 | direction agrees | FWF 0.0825 [0.0754, 0.0896] |
| H4 | -0.0055 | 98.75 % | [-0.1381, 0.1272] | [-0.1057, 0.0948] | [-0.1328, 0.0774] | 0.91 | 246 | 18 | cannot be decided | FWF -5.53e-04 [-0.0093, 0.0081] |
| H5 | -0.0269 | 98.75 % | [-0.0651, 0.0112] | [-0.0557, 0.0019] | [-0.0602, -7.19e-05] | 0.0653 | 246 | 18 | cannot be decided | NDI -0.0066 [-0.016, 0.0028] |
| H6 | 0.0303 | 98.75 % | [-0.0278, 0.0885] | [-0.0136, 0.0743] | [-0.0131, 0.0881] | 0.163 | 246 | 18 | cannot be decided | FWF 0.0022 [-0.0019, 0.0062] |

Group G2 (median TE 71 ms)

| hypothesis | estimate (logit) | family level | family interval | 95 % interval | bootstrap interval | p | n | centres | direction reading | raw-scale difference (descriptive companion, same level and method) |
|---|---|---|---|---|---|---|---|---|---|---|
| H1 | -1.1349 | 97.5 % | [-1.1815, -1.0883] | [-1.1748, -1.0951] | [-1.1753, -1.0927] | <0.001 | 165 | 15 | direction agrees | NDI -0.2686 [-0.2784, -0.2587] |
| H2 | -0.1425 | 97.5 % | [-0.2985, 0.0134] | [-0.2758, -0.0092] | [-0.2509, -8.25e-17] | 0.0378 | 159 | 15 | cannot be decided | NDI -0.0353 [-0.0742, 0.0037] |
| H3 | 0.905 | 98.75 % | [0.8469, 0.9632] | [0.8615, 0.9486] | [0.8571, 0.9657] | <0.001 | 165 | 15 | direction agrees | FWF 0.0835 [0.076, 0.091] |
| H4 | 0.0046 | 98.75 % | [-0.2372, 0.2464] | [-0.1765, 0.1857] | [-0.1375, 0.3449] | 0.957 | 159 | 15 | cannot be decided | FWF 0.0012 [-0.0131, 0.0155] |
| H5 | -0.0272 | 98.75 % | [-0.1128, 0.0584] | [-0.0913, 0.0369] | [-0.0952, 0.0345] | 0.378 | 159 | 15 | cannot be decided | NDI -0.0067 [-0.0277, 0.0143] |
| H6 | 0.0161 | 98.75 % | [-0.0561, 0.0883] | [-0.0379, 0.0702] | [-0.0694, 0.0815] | 0.533 | 159 | 15 | cannot be decided | FWF 9.19e-04 [-0.0031, 0.0049] |

The last column is a descriptive companion on the raw scale (apparent NDI for H1, H2, H5; apparent FWF for H3, H4, H6): the same contrast and interval method on the unchanged maps. The readings rest on the logit result only.
Agreement in direction is not evidence for either explanation, since relaxation and a change in fractions predict the same sign; the only reading that separates them to some degree is the size reading against the band (T7).
Readings of H3, H4 and H6 are at the level of the signal model (the fitted free-water fraction did not follow it in the manuscript). Direction agreement of H1, H2 and H5 does not separate relaxation from a change of fraction.

## T7. Relaxation sensitivity value and size reading (x contrasts)

Group G1, H1: d = -1.124; sensitivity value -15.831 per s; extra-neurite T2 would be 294.1407 ms (control 52); both compartments would be multiplied by no lengthening is enough; bulk equivalent of the extra-neurite lengthening [137.8389, 151.7294] %.
  direction: direction agrees
  - reference lesion-level (T2,en x2.1 to x3.4, T2,in x1.02 to x0.77): cannot be decided at this precision; ratio of the reference d to the observed d 0.6213
  - no reported T2 change was entered for comparison
  - control assumption T2in=70: extra-neurite lengthening 225.3173 %
  - control assumption T2in=95: extra-neurite lengthening 1565.771 %
Group G1, H2: d = -0.0937; sensitivity value -1.32 per s; extra-neurite T2 would be 55.8322 ms (control 52); both compartments would be multiplied by 1.228; bulk equivalent of the extra-neurite lengthening [2.4738, 3.2554] %.
  direction: cannot be decided
  - control assumption T2in=70: extra-neurite lengthening 6.1287 %
  - control assumption T2in=95: extra-neurite lengthening 8.5037 %
Group G1, H5: d = -0.0269; sensitivity value -0.3791 per s; extra-neurite T2 would be 53.0456 ms (control 52); both compartments would be multiplied by 1.0563; bulk equivalent of the extra-neurite lengthening [0.6513, 0.8825] %.
  direction: cannot be decided
  - control assumption T2in=70: extra-neurite lengthening 1.6863 %
  - control assumption T2in=95: extra-neurite lengthening 2.3025 %
Group G2, H1: d = -1.1349; sensitivity value -15.9846 per s; extra-neurite T2 would be 308.0577 ms (control 52); both compartments would be multiplied by no lengthening is enough; bulk equivalent of the extra-neurite lengthening [142.2491, 157.5108] %.
  direction: direction agrees
  - reference lesion-level (T2,en x2.1 to x3.4, T2,in x1.02 to x0.77): cannot be decided at this precision; ratio of the reference d to the observed d 0.6153
  - no reported T2 change was entered for comparison
  - control assumption T2in=70: extra-neurite lengthening 232.5876 %
  - control assumption T2in=95: extra-neurite lengthening 1864.1376 %
Group G2, H2: d = -0.1425; sensitivity value -2.0073 per s; extra-neurite T2 would be 58.0605 ms (control 52); both compartments would be multiplied by 1.3934; bulk equivalent of the extra-neurite lengthening [4.0076, 5.1681] %.
  direction: cannot be decided
  - control assumption T2in=70: extra-neurite lengthening 9.6276 %
  - control assumption T2in=95: extra-neurite lengthening 13.5314 %
Group G2, H5: d = -0.0272; sensitivity value -0.3835 per s; extra-neurite T2 would be 53.0582 ms (control 52); both compartments would be multiplied by 1.057; bulk equivalent of the extra-neurite lengthening [0.6593, 0.8932] %.
  direction: cannot be decided
  - control assumption T2in=70: extra-neurite lengthening 1.7066 %
  - control assumption T2in=95: extra-neurite lengthening 2.3303 %
Group G1, exploratory band from reported lesion compartment T2 (plan 10-5): band for the within-person difference in logit NDI at the bundle TE 71.0 ms (constants of 71 ms scaled by TE/71) is [-0.8709, -0.2302] (pure lesions -0.8709 to -0.3541, times a partial-volume factor of 0.65 to 0.8 that is an assumption from a synthetic phantom); more extreme reference value -1.2214. H1 interval is read against it: the deficit is below the band under the young-adult reference; with the control T2 values of Section 2.4 relaxation alone can reach the more extreme reference value, so a deficit beyond relaxation is not shown.
  No reading is attached to the free-water direction from this prediction.
Group G2, exploratory band from reported lesion compartment T2 (plan 10-5): band for the within-person difference in logit NDI at the bundle TE 71.0 ms (constants of 71 ms scaled by TE/71) is [-0.8709, -0.2302] (pure lesions -0.8709 to -0.3541, times a partial-volume factor of 0.65 to 0.8 that is an assumption from a synthetic phantom); more extreme reference value -1.2214. H1 interval is read against it: the deficit is below the band under the young-adult reference; with the control T2 values of Section 2.4 relaxation alone can reach the more extreme reference value, so a deficit beyond relaxation is not shown.
  No reading is attached to the free-water direction from this prediction.

## T8. Sensitivity analyses (95 % intervals, no adjustment; direction reading changed to the other side is marked)

Group G1

| analysis | hypothesis | estimate | 95 % interval | n | reading | mark |
|---|---|---|---|---|---|---|
| S3 | H1 | -1.1149 | [-1.1413, -1.0886] | 259 | direction agrees |  |
| S4 | H1 | -1.4261 | [-1.458, -1.3941] | 210 | direction agrees |  |
| S9 | H1 | -1.1181 | [-1.1418, -1.0944] | 226 | direction agrees |  |
| S5 periventricular | H1 | -1.2016 | [-1.2294, -1.1738] | 259 | direction agrees |  |
| S5 deep | H1 | -0.8347 | [-0.8697, -0.7996] | 146 | direction agrees |  |
| S7 | H1 | -1.1822 | [-1.2095, -1.1548] | 259 | direction agrees |  |
| S3 | H3 | 0.8988 | [0.8578, 0.9398] | 259 | direction agrees |  |
| S4 | H3 | 1.0225 | [0.9698, 1.0752] | 210 | direction agrees |  |
| S9 | H3 | 0.869 | [0.8292, 0.9088] | 226 | direction agrees |  |
| S5 periventricular | H3 | 0.5598 | [0.5105, 0.609] | 259 | direction agrees |  |
| S5 deep | H3 | 1.0142 | [0.947, 1.0815] | 146 | direction agrees |  |
| S7 | H3 | 1.8147 | [1.701, 1.9285] | 259 | direction agrees |  |
| S3 | H2 | -0.099 | [-0.1996, 0.0017] | 246 | cannot be decided |  |
| S6 | H2 | -0.0914 | [-0.1969, 0.0141] | 246 | cannot be decided |  |
| S7 | H2 | -0.1003 | [-0.2077, 0.0071] | 246 | cannot be decided |  |
| S8 log WMH volume | H2 | -0.0594 | [-0.1538, 0.035] | 246 | cannot be decided |  |
| S8 software version instead of centre | H2 | -0.0744 | [-0.1658, 0.0169] | 246 | cannot be decided |  |
| S3 | H4 | -0.0168 | [-0.1181, 0.0845] | 246 | cannot be decided |  |
| S6 | H4 | -0.0092 | [-0.1061, 0.0877] | 246 | cannot be decided |  |
| S7 | H4 | -0.2089 | [-0.5133, 0.0956] | 246 | cannot be decided |  |
| S8 log WMH volume | H4 | -0.02 | [-0.1266, 0.0866] | 246 | cannot be decided |  |
| S8 software version instead of centre | H4 | -0.0173 | [-0.0974, 0.0628] | 246 | cannot be decided |  |
| S3 | H5 | -0.03 | [-0.0593, -6.46e-04] | 246 | direction agrees |  |
| S6 | H5 | -0.0249 | [-0.0539, 0.0041] | 246 | cannot be decided |  |
| S7 | H5 | -0.0292 | [-0.0591, 7.86e-04] | 246 | cannot be decided |  |
| S8 log WMH volume | H5 | -0.0171 | [-0.0454, 0.0113] | 246 | cannot be decided |  |
| S8 software version instead of centre | H5 | -0.022 | [-0.0488, 0.0048] | 246 | cannot be decided |  |
| S3 | H6 | 0.0247 | [-0.0205, 0.07] | 246 | cannot be decided |  |
| S6 | H6 | 0.0271 | [-0.0147, 0.069] | 246 | cannot be decided |  |
| S7 | H6 | -0.0306 | [-0.1177, 0.0566] | 246 | cannot be decided |  |
| S8 log WMH volume | H6 | 0.0262 | [-0.015, 0.0674] | 246 | cannot be decided |  |
| S8 software version instead of centre | H6 | 0.0413 | [-2.62e-04, 0.0828] | 246 | cannot be decided |  |

Group G2

| analysis | hypothesis | estimate | 95 % interval | n | reading | mark |
|---|---|---|---|---|---|---|
| S3 | H1 | -1.1262 | [-1.1684, -1.0839] | 165 | direction agrees |  |
| S4 | H1 | -1.4276 | [-1.4833, -1.3719] | 133 | direction agrees |  |
| S9 | H1 | -1.1357 | [-1.1757, -1.0958] | 138 | direction agrees |  |
| S5 periventricular | H1 | -1.2154 | [-1.2517, -1.179] | 164 | direction agrees |  |
| S5 deep | H1 | -0.8115 | [-0.8403, -0.7827] | 86 | direction agrees |  |
| S7 | H1 | -1.1929 | [-1.2339, -1.1519] | 165 | direction agrees |  |
| S3 | H3 | 0.946 | [0.8996, 0.9924] | 165 | direction agrees |  |
| S4 | H3 | 1.0377 | [1.01, 1.0654] | 133 | direction agrees |  |
| S9 | H3 | 0.9047 | [0.8558, 0.9536] | 138 | direction agrees |  |
| S5 periventricular | H3 | 0.6061 | [0.5598, 0.6525] | 164 | direction agrees |  |
| S5 deep | H3 | 1.0425 | [0.9678, 1.1172] | 86 | direction agrees |  |
| S7 | H3 | 1.9295 | [1.7477, 2.1113] | 165 | direction agrees |  |
| S3 | H2 | -0.1403 | [-0.273, -0.0077] | 159 | direction agrees |  |
| S6 | H2 | -0.1409 | [-0.2825, 5.57e-04] | 159 | cannot be decided |  |
| S7 | H2 | -0.1497 | [-0.2871, -0.0124] | 159 | direction agrees |  |
| S8 log WMH volume | H2 | -0.1326 | [-0.2668, 0.0015] | 159 | cannot be decided |  |
| S8 software version instead of centre | H2 | -0.1601 | [-0.2768, -0.0433] | 159 | direction agrees |  |
| S3 | H4 | 3.72e-04 | [-0.1874, 0.1881] | 159 | cannot be decided |  |
| S6 | H4 | 0.0046 | [-0.1771, 0.1862] | 159 | cannot be decided |  |
| S7 | H4 | -0.2113 | [-0.7911, 0.3685] | 159 | cannot be decided |  |
| S8 log WMH volume | H4 | 0.0013 | [-0.1815, 0.1841] | 159 | cannot be decided |  |
| S8 software version instead of centre | H4 | -0.0248 | [-0.1837, 0.134] | 159 | cannot be decided |  |
| S3 | H5 | -0.0267 | [-0.0938, 0.0404] | 159 | cannot be decided |  |
| S6 | H5 | -0.0287 | [-0.0871, 0.0297] | 159 | cannot be decided |  |
| S7 | H5 | -0.0288 | [-0.0967, 0.0391] | 159 | cannot be decided |  |
| S8 log WMH volume | H5 | -0.0217 | [-0.076, 0.0326] | 159 | cannot be decided |  |
| S8 software version instead of centre | H5 | -0.0237 | [-0.0816, 0.0341] | 159 | cannot be decided |  |
| S3 | H6 | 0.0176 | [-0.0375, 0.0726] | 159 | cannot be decided |  |
| S6 | H6 | 0.0162 | [-0.0425, 0.0748] | 159 | cannot be decided |  |
| S7 | H6 | -0.0593 | [-0.2473, 0.1287] | 159 | cannot be decided |  |
| S8 log WMH volume | H6 | 0.0143 | [-0.0455, 0.0741] | 159 | cannot be decided |  |
| S8 software version instead of centre | H6 | 0.0378 | [-0.0153, 0.0909] | 159 | cannot be decided |  |

## T9. Exploration (95 % intervals, no claim)

Group G1

| contrast | estimate | 95 % interval | n |
|---|---|---|---|
| WMH - NAWM, ODI | -0.0266 | [-0.0337, -0.0195] | 259 |
| NAWM ODI, MCI - CN | 8.70e-04 | [-0.0029, 0.0047] | 246 |
| NAWM ODI, Dementia - CN | 5.78e-05 | [-0.0056, 0.0057] | 246 |
| WMH - NAWM, FA | -0.155 | [-0.1631, -0.147] | 259 |
| NAWM FA, MCI - CN | -0.0047 | [-0.0122, 0.0028] | 246 |
| NAWM FA, Dementia - CN | -0.0118 | [-0.0266, 0.003] | 246 |
| WMH - NAWM, MD | 3.05e-04 | [2.96e-04, 3.13e-04] | 259 |
| NAWM MD, MCI - CN | 6.38e-06 | [8.77e-07, 1.19e-05] | 246 |
| NAWM MD, Dementia - CN | 1.89e-05 | [6.47e-07, 3.72e-05] | 246 |
| WMH - NAWM, y | 1.5056 | [1.4547, 1.5565] | 259 |
| NAWM y, MCI - CN | 0.0421 | [-0.0084, 0.0927] | 246 |
| NAWM y, Dementia - CN | 0.0373 | [-0.0475, 0.1221] | 246 |
| WMH x (WMH >= 10 voxels), MCI - CN | 0.0505 | [0.0211, 0.0799] | 231 |
| WMH x (WMH >= 10 voxels), Dementia - CN | -0.0604 | [-0.1241, 0.0033] | 231 |
| WMH - NAWM, x, within CN | -1.1525 | [-1.1871, -1.1179] | 137 |
| WMH - NAWM, x, within MCI | -1.087 | [-1.1181, -1.0559] | 74 |
| WMH - NAWM, x, within Dementia | -1.1081 | [-1.1687, -1.0476] | 20 |
| WMH lf (WMH >= 10 voxels), MCI - CN | 0.069 | [-0.0181, 0.1562] | 231 |
| WMH lf (WMH >= 10 voxels), Dementia - CN | 0.1567 | [0.0429, 0.2706] | 231 |
| WMH - NAWM, lf, within CN | 0.8146 | [0.7711, 0.858] | 137 |
| WMH - NAWM, lf, within MCI | 0.8705 | [0.8134, 0.9277] | 74 |
| WMH - NAWM, lf, within Dementia | 0.9942 | [0.8361, 1.1522] | 20 |

Group G2

| contrast | estimate | 95 % interval | n |
|---|---|---|---|
| WMH - NAWM, ODI | -0.0307 | [-0.0385, -0.0229] | 165 |
| NAWM ODI, MCI - CN | 0.003 | [-0.0014, 0.0075] | 159 |
| NAWM ODI, Dementia - CN | -0.004 | [-0.0108, 0.0028] | 159 |
| WMH - NAWM, FA | -0.1552 | [-0.1649, -0.1455] | 165 |
| NAWM FA, MCI - CN | -0.007 | [-0.0176, 0.0037] | 159 |
| NAWM FA, Dementia - CN | -0.0157 | [-0.0391, 0.0078] | 159 |
| WMH - NAWM, MD | 3.07e-04 | [2.98e-04, 3.17e-04] | 165 |
| NAWM MD, MCI - CN | 5.77e-06 | [-5.56e-06, 1.71e-05] | 159 |
| NAWM MD, Dementia - CN | 2.87e-05 | [4.58e-06, 5.27e-05] | 159 |
| WMH - NAWM, y | 1.5608 | [1.5231, 1.5985] | 165 |
| NAWM y, MCI - CN | 0.0287 | [-0.017, 0.0743] | 159 |
| NAWM y, Dementia - CN | 0.0705 | [-0.0599, 0.201] | 159 |
| WMH x (WMH >= 10 voxels), MCI - CN | -0.0645 | [-0.1624, 0.0335] | 153 |
| WMH x (WMH >= 10 voxels), Dementia - CN | -0.1314 | [-0.1776, -0.0851] | 153 |
| WMH - NAWM, x, within CN | -1.1374 | [-1.2004, -1.0744] | 119 |
| WMH - NAWM, x, within MCI | -1.1471 | [-1.2202, -1.074] | 25 |
| WMH - NAWM, x, within Dementia | -1.0997 | [-1.2021, -0.9972] | 9 |
| WMH lf (WMH >= 10 voxels), MCI - CN | 0.0178 | [-0.1364, 0.1719] | 153 |
| WMH lf (WMH >= 10 voxels), Dementia - CN | 0.2075 | [0.0742, 0.3409] | 153 |
| WMH - NAWM, lf, within CN | 0.8748 | [0.8001, 0.9495] | 119 |
| WMH - NAWM, lf, within MCI | 0.9526 | [0.8533, 1.0519] | 25 |
| WMH - NAWM, lf, within Dementia | 1.0527 | [0.9982, 1.1073] | 9 |

## T10. Point for the nomogram (within-person WMH minus NAWM; group level)

| group | TE (ms) | n | mean apparent NDI in NAWM | mean apparent NDI in WMH | logit difference | interval | level |
|---|---|---|---|---|---|---|---|
| G1 | 71.0 | 259 | 0.5625 | 0.2957 | -1.124 | [-1.1541, -1.0939] | 97.5 % |
| G2 | 71.0 | 165 | 0.5617 | 0.2931 | -1.1349 | [-1.1815, -1.0883] | 97.5 % |

