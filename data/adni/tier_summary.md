# ADNI feasibility tier from the processed sessions

Made by adni_tier.py, sha256 starts 4f65-a99d-30b5-b962. Rules are those of GROUPING_RULE.md sections 1-4, applied through protocol_summary.py without change. Cells of 1 to 4 participants read <5.

Sessions read: 477; entered: 475; left out: <5 (records missing (main.json, main.bval or ready.json): <5).

Reverse phase-encoding diffusion series in the entered session: yes 458; no 17.

## Groups

| manufacturer | model | series name | shells (s/mm2) | DW volumes | scheme by rule | median TE (ms) | rounded TE range | participants | >= 20 |
|---|---|---|---|---|---|---|---|---|---|
| Siemens | prisma fit | Axial MB DTI PA (MSV21) | 0,500,1000,2000 | 114 | monopolar | 71 | 71-71 | 296 | yes |
| Siemens | prisma | Axial MB DTI PA (MSV21) | 0,500,1000,2000 | 114 | monopolar | 71 | 71-71 | 175 | yes |
| Siemens | skyra fit | Axial MB Level 2 dMRI PA (MSV25) | 0,500,1000,2000 | 91 | monopolar | 93 | <5 participants | <5 | no |
| Siemens | prisma fit | Axial MB DTI PA (MSV21) | 0,500,1000,2000 | 74 | monopolar | 71 | <5 participants | <5 | no |

Scanner model as shown in the table: the spelling normalised for grouping (lower case, a leading «magnetom» removed, «_» and repeated spaces turned into one space; GROUPING_RULE.md section 8). Raw spellings merged into each group (participants; 1 to 4 read <5):

- group 1 (prisma fit, 296 participants): Prisma_fit (222); MAGNETOM Prisma Fit (74)
- group 2 (prisma, 175 participants): Prisma (120); MAGNETOM Prisma (55)
- group 3 (skyra fit, <5 participants): MAGNETOM Skyra fit (<5)
- group 4 (prisma fit, <5 participants): Prisma_fit (<5)

## Tier

Groups with >= 20 participants: 2.
Median TEs of those groups (ms): 71, 71; distinct TE levels 1; span 0 ms; participant-weighted mean 71.0 ms, SD 0.00 ms.

- distinct TE levels >= 3: fail
- TE span >= 15 ms: fail
- weighted SD of TE >= 7.5 ms: fail
- two-level contrast: no qualifying pair

Tier C: within-group analysis only (direction check at each group's TE).
