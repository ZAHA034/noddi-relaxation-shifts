# ADNI analysis: quality-control stage (no diagnosis)

Scripts (sha256 starts): adni_constants.py 2e51-dea7-28b4-04a4; adni_stats.py e01f-6dc2-283d-03ae; adni_analysis.py 24dd-93b9-502b-996c; adni_report.py 6196-4dbb-d211-b2b3; roi_masks.py e067-18d4-80e1-6858; roi_plan.py 64b1-e348-a36c-45a1. Cells of 1 to 4 sessions read <5.

## T2. Inclusion flow

| rule | text | left |
|---|---|---|
| start | sessions in the results folder | 477 |
| E1 | failed, or an input file missing | 474 |
| E2 | no reverse phase-encoding series | 458 |
| E3 | mean relative motion above 1 mm | 456 |
| E4 | SynthSeg failed or white-matter QC score below 0.65 | 456 |
| E5 | WMH tool output missing or grids differ | 456 |
| E6 | registration QC failed | 450 |
| E7 | brain mask covers under 0.95 of the carried white matter | 450 |
| E8 | NAWM under 1000 diffusion voxels | 450 |

## T3. Quality control

Registration flags: 11 flagged, 20 drawn at random for the eye check.
Positive control: median MD difference WMH minus NAWM 3.03e-04 mm2 per s (428 participants); passed: yes.

## T4. Agreement with the external WMH volume

Matched: 392; verdict: keep roles.

- main tool: Spearman rho 0.9409; Lin concordance of log volume 0.6769.

