# Fig. S2 (v41) — values, guards and audit

- Recomputed on the relaxation grid (config.py copy acde78213382): TE wedge 48.52402858387413–72.12130340415867° (N-049/N-050), TR fan 85.30113021242245–94.34340172195854° (N-059/N-060); printed as N-206 and N-207.
- Grid: T2_in [70.0, 82.0, 95.0] ms, r [1.3, 1.6, 1.8], T2_iso [1000.0] ms; T1 sets [(850.0, 0.7692307692307692), (850.0, 1.0), (850.0, 1.3), (1100.0, 0.7692307692307692), (1100.0, 1.0), (1100.0, 1.3)] (geometric mean, T1_in/T1_en), T1_iso 4300.0 ms; acquisitions A ('P2a', 92.0, 3600.0), Q1 ('P2a', 68.0, 3600.0), Q4 ('P2a', 92.0, 10215.0).
- TE step vector [0.2132867132867133, 0.3336363636363637] (N-064/N-065), direction 57.41007382071915° (N-602).
- Directions: R2en up 0.0°, R2in up 135.0°, R2iso up 270.0°, T2en up 180.0°, tissue T1 up 90.0°, neurite loss 158.19859051364818°, free water 90.0°.
- Figure texts audited: 41; all ≥ 8.2 pt, inside the figure, no overlap.
- Caption: 64 words; checked with the manuscript's number checker: no failure

| ID | raw value | manuscript text | role |
|---|---|---|---|
| N-628 | 70|82|95 | 70, 82 and 95 ms | intra-neurite T2 of the grid |
| N-051 | 1.3 | 1.3 | r of the grid |
| N-052 | 1.6 | 1.6 | r of the grid |
| N-053 | 1.8 | 1.8 | r of the grid |
| N-629 | 1000 | 1000 ms | free-water T2 of the grid |
| N-634 | 4300 | 4300 ms | free-water T1 of the grid |
| N-630 | 3,600 | 3,600 | short TR of the TR change |
| N-631 | 10,215 | 10,215 ms | long TR of the TR change |
| N-049 | 48.52402858387413 | 48.5 | x1.json end, guard |
| N-050 | 72.12130340415867 | 72.1° | x1.json end, guard |
| N-059 | 85.30113021242245 | 85.3 | x1.json end, guard |
| N-060 | 94.34340172195854 | 94.3° | x1.json end, guard |
| N-206 | 48.5|72.1 | 48.5–72.1° | printed range |
| N-207 | 85.3|94.3 | 85.3–94.3° | printed range |
| N-644 | 82.5 | 82.5 ms | T2 intra |
| N-043 | 52 | 52 ms | T2 extra — literature row, not recomputed |
| N-046 | 1000 | 1000 ms | T2 free water — literature row, not recomputed |
| N-063 | 30.0 | 30 ms | TE step |
| N-064 | 0.21328671328671367 | 0.21 | x shift |
| N-065 | 0.33363636363636373 | 0.33 | y shift |
| N-602 | 57.41007382071915 | 57° | direction of the TE step |
| N-073 | 0.45 | 0.45 | tissue state NDI |
| N-074 | 0.60 | 0.60 | tissue state NDI |
| N-075 | 0.75 | 0.75 | tissue state NDI |
| N-076 | 0.02 | 0.02 | tissue state FISO |
| N-077 | 0.05 | 0.05 | tissue state FISO |
| N-078 | 0.12 | 0.12 | tissue state FISO |
| N-067 | 0.6 | 0.6 | NDI of the neurite-loss direction |
| N-068 | 0 | 0° | direction: R2en up |
| N-069 | 135 | 135° | direction: R2in up |
| N-070 | 270 | 270° | direction: R2iso up |
| N-071 | 180 | 180° | direction: T2en up |
| N-072 | 90 | 90° | direction: tissue T1 up |
| N-072 | 90 | 90° | direction: free water |
| N-066 | 158.19856581218227 | 158° | direction: neurite loss |

## Visible texts with numbers

| where | text | IDs |
|---|---|---|
| FISO 0.02 | FISO 0.02 | N-076 |
| FISO 0.05 | FISO 0.05 | N-077 |
| FISO 0.12 | FISO 0.12 | N-078 |
| NDI 0.45 | NDI 0.45 | N-073 |
| NDI 0.60 | NDI 0.60 | N-074 |
| NDI 0.75 | NDI 0.75 | N-075 |
| Δy 0.33 | Δy 0.33 | N-065 |
| Δx 0.21 | Δx 0.21 | N-064 |
| same states, TE + 30 ms | same states, TE + 30 ms | N-063 |
| 57°, as in (a) | 57°, as in (a) | N-602 |
| free water ↑ (90°) | free water ↑ (90°) | N-072 |
| neurite loss (158° at NDI 0.6, FISO fixed) | neurite loss (158° at NDI 0.6, FISO fixed) | N-066 · N-067 |
| TE 48.5–72.1° | TE 48.5–72.1° | N-206 |
| TR 85.3–94.3° | TR 85.3–94.3° | N-207 |
| ≡ tissue T1 ↑ | ≡ tissue T1 ↑ |  |
| (equal T1) | (equal T1) |  |
