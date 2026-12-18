# ADNI replication of the post hoc lesion readings (plan section 19)

Rules fixed before processing (plan section 19); E2 waived for this series (no reverse phase-encoding series, processed without topup). Pooled over the scanner models; centre bootstrap stratified by model, 10,000 draws, seed 8141, 95 % interval. Cells of 1 to 4 read <5.

Scripts (sha256 starts): replication.py a800-16d0-58eb-87ea; posthoc_checks.py bc2f-d3d4-b7f3-7a1d; adni_analysis.py 24dd-93b9-502b-996c; adni_stats.py e01f-6dc2-283d-03ae; adni_constants.py 2e51-dea7-28b4-04a4; roi_plan.py 64b1-e348-a36c-45a1.

Participants kept by E1, E3-E8: 52; left out by the protocol filter: none; replication sample 52 (prisma 16; prisma fit 36).
Median TE 71 ms, median TR 3400 ms.

| contrast | n | centres | quantity | mean (95 % interval) |
|---|---|---|---|---|
| core | 43 | 13 | Delta (logit NDI) | -1.0841 [-1.2097, -0.9989] |
| core | 43 | 13 | log R_in | -0.3552 [-0.4087, -0.3175] |
| deep | 32 | 13 | Delta (logit NDI) | -0.55 [-0.6992, -0.449] |
| deep | 32 | 13 | log R_in | -0.096 [-0.1509, -0.0616] |
| main | 51 | 14 | Delta (logit NDI) | -0.8355 [-0.9299, -0.757] |
| main | 51 | 14 | log R_in | -0.2452 [-0.2854, -0.2135] |
| pv | 51 | 14 | Delta (logit NDI) | -0.9143 [-0.9986, -0.8446] |
| pv | 51 | 14 | log R_in | -0.3175 [-0.351, -0.2909] |
| core_pv | 43 | 13 | Delta (logit NDI) | -1.1619 [-1.2747, -1.085] |
| core_pv | 43 | 13 | log R_in | -0.4315 [-0.4797, -0.3987] |
| core_deep | 20 | 11 | Delta (logit NDI) | -0.7064 [-0.9243, -0.5675] |
| core_deep | 20 | 11 | log R_in | -0.1594 [-0.2593, -0.0964] |
| negctrl | 52 | 14 | Delta (logit NDI) | 0.0813 [0.0593, 0.0975] |
| negctrl | 52 | 14 | log R_in | 0.0974 [0.0749, 0.1163] |


Negative control |mean log R_in| added for the core joint reading: 0.0974. Band limits at the median TE: -1.2214 and -0.3541. J has no leave-one-centre-out check; centres scanned on both models form one cluster per model in the stratified bootstrap.

| contrast | scanner model | n | mean Delta | mean log R_in |
|---|---|---|---|---|
| core | prisma | 13 | -1.1941 | -0.4183 |
| core | prisma fit | 30 | -1.0365 | -0.3279 |
| deep | prisma | 10 | -0.6379 | -0.1433 |
| deep | prisma fit | 22 | -0.51 | -0.0745 |


| reading | value | agrees with the original sample |
|---|---|---|
| J | too few to read | not read |
| R1 | too few to read | not read |
| R3 | [-0.6992, -0.449] | yes |
| R4 | within prior | yes |


Pre-written sentence of plan section 19: S19-d: too few to read.

