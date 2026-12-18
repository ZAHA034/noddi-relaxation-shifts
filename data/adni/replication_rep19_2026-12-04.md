# ADNI replication of the post hoc lesion readings (plan section 19)

Rules fixed before processing (plan section 19); E2 waived for this series (no reverse phase-encoding series, processed without topup). Pooled over the scanner models; centre bootstrap stratified by model, 10,000 draws, seed 8141, 95 % interval. Cells of 1 to 4 read <5.

Scripts (sha256 starts): replication.py a800-16d0-58eb-87ea; posthoc_checks.py bc2f-d3d4-b7f3-7a1d; adni_analysis.py 24dd-93b9-502b-996c; adni_stats.py e01f-6dc2-283d-03ae; adni_constants.py 2e51-dea7-28b4-04a4; roi_plan.py 64b1-e348-a36c-45a1.

Participants kept by E1, E3-E8: 67; left out by the protocol filter: scanner model <5; replication sample 63 (prisma 19; prisma fit 44).
Median TE 71 ms, median TR 3400 ms.

| contrast | n | centres | quantity | mean (95 % interval) |
|---|---|---|---|---|
| core | 54 | 13 | Delta (logit NDI) | -0.9568 [-1.0729, -0.8791] |
| core | 54 | 13 | log R_in | -0.3304 [-0.3783, -0.2994] |
| deep | 39 | 13 | Delta (logit NDI) | -0.4395 [-0.6163, -0.3269] |
| deep | 39 | 13 | log R_in | -0.0616 [-0.1297, -0.0212] |
| main | 61 | 13 | Delta (logit NDI) | -0.7394 [-0.8315, -0.6741] |
| main | 61 | 13 | log R_in | -0.2396 [-0.2851, -0.2084] |
| pv | 61 | 13 | Delta (logit NDI) | -0.8208 [-0.8939, -0.7688] |
| pv | 61 | 13 | log R_in | -0.3086 [-0.3477, -0.2828] |
| core_pv | 54 | 13 | Delta (logit NDI) | -1.036 [-1.1288, -0.9755] |
| core_pv | 54 | 13 | log R_in | -0.4011 [-0.4465, -0.3674] |
| core_deep | 23 | 12 | Delta (logit NDI) | -0.6464 [-0.8759, -0.4523] |
| core_deep | 23 | 12 | log R_in | -0.1436 [-0.2503, -0.054] |
| negctrl | 63 | 14 | Delta (logit NDI) | 0.0846 [0.0625, 0.103] |
| negctrl | 63 | 14 | log R_in | 0.0839 [0.0611, 0.1024] |


Negative control |mean log R_in| added for the core joint reading: 0.0839. Band limits at the median TE: -1.2214 and -0.3541. J has no leave-one-centre-out check; centres scanned on both models form one cluster per model in the stratified bootstrap.

| contrast | scanner model | n | mean Delta | mean log R_in |
|---|---|---|---|---|
| core | prisma | 16 | -1.0846 | -0.4111 |
| core | prisma fit | 38 | -0.903 | -0.2964 |
| deep | prisma | 12 | -0.6171 | -0.122 |
| deep | prisma fit | 27 | -0.3606 | -0.0347 |


| reading | value | agrees with the original sample |
|---|---|---|
| J | within prior | no |
| R1 | -0.8791 | no |
| R3 | [-0.6163, -0.3269] | no |
| R4 | within prior | yes |


Pre-written sentence of plan section 19: S19-c: cores do not agree.

