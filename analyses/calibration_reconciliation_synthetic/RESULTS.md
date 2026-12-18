# Results of the synthetic reconciliation (2026-12-12 15:52:08 KST)

Post hoc and explanatory (PLAN.md, fixed 15:49:58 KST). Noise-free, synthetic schemes, no participant file. Numbers: out/recon.json, out/reading.json.

Checks: K1 passed (TRUE mode reproduces the four C3 factors to 4 decimals; FITTED mode does not: 0.85, 0.93, 0.85, 0.83). K2 passed (FOLLOW within-TE means 1.004–1.007). K3 passed (difference 0).

Reading by the fixed rule
- B (what the extra-neurite diffusivity is tied to at baseline), threshold 0.2 for both P1 and P2: scheme P2b 0.288 and 0.319 (met); scheme W 0.183 and 0.361 (P1 misses). The plan did not say how to combine the two schemes, so B is NOT met in full; it is met in 3 of 4 cells and has the same sign in all 4.
- A (neurite fraction within TRUE), threshold 0.2 for both: P2b 0.288 and 0.149; W −0.276 and −0.756. Not met. The C3 fall from ν 0.46 to 0.60 is not a trend: the ratio moves up and down with ν.

Descriptive, mean over ν 0.30–0.75 (range over changes, TE 72/102 and the two schemes), within-TE ratio to Eq. (4)
- P1, P2, P4: TRUE 0.97–1.02, FITTED 0.82–0.84, FOLLOW 1.03–1.04
- P5, P6 (lesion): TRUE 0.85–0.94, FITTED 0.71–0.81, FOLLOW 1.01–1.02
- Between-TE ratio to Eq. (5), P1, P2, P4: TRUE 1.00–1.06, FITTED 0.81–0.86

Effect on the lesion reading: 1.22 × the P6 ratio at TE 72, per ν level: TRUE 1.02–1.16 (means 1.05 and 1.07), reaching 1.124 at 1 of 20 ν × scheme levels; FITTED 0.89–0.97, at 0 of 20.

Meaning. The calibration of S2.7 starts from each voxel's fitted state, so its extra-neurite diffusivity is tied to the fitted fraction. The S2.5 generator ties it to the relaxation-free fraction, as NODDI assumes of tissue. The ratio to the signal model therefore depends on that tie. The calibration's 0.61–0.77 must be read under its own tie and with its noise floor held.

Not shown: P3 (intra-neurite T2 alone) was not in the grid; noise, residuals and ROI averaging are absent; which tie holds in tissue is not known.
