# Synthetic reconciliation of two fitter-level results (fixed before the run)

Question. Supplement S2.5: at fitter output the change of the group difference between two TEs was 1.00–1.30 × Eq. (5). Supplement S2.7 (calibration on fitted voxels): the within-TE shift was 0.61–0.77 × Eq. (4) with the noise floor held, and its cells at TE 72 and 102 imply about 0.6–0.7 × Eq. (5). Why do they differ? Known before this plan: the printed S2.5–S2.7 values, the C3 factors (ν 0.46: 1.273, 1.144; ν 0.60: 0.919, 0.672) and the synthetic medians of e2_expectation.json. So this is an explanatory, post hoc check, not a blind test.

No participant file is opened: synthetic schemes only. Noise-free. Same fitter (AMICO, d∥ 1.7, dIso 3.0).

Two candidate factors.
 A. Neurite fraction of the state.
 B. What the extra-neurite perpendicular diffusivity is tied to at baseline: the relaxation-free fraction (TRUE; S2.5 generator, d⊥ = d∥(1−ν)) or the apparent fraction of that TE (FITTED; the calibration, d⊥ = d∥(1−ν_app(TE))). In both modes d⊥ stays fixed when the T2 change is imposed.
 Mode FOLLOW (d⊥ follows the apparent fraction after the change) is the positive control.

Grid: ν 0.30–0.75 in steps of 0.05, ODI 0.10/0.20/0.30, FISO 0/0.08, fiber directions 0 and 3; T2 82.5/52/1000 ms; changes P1 (extra-neurite), P2 (both), P4 (52→70 ms), P5, P6 (lesion); TE 72 and 102 ms; two synthetic schemes: W (4 b0 + 30 at b 700 + 30 at b 2000) and P2b (the S2.6 scheme).

Outputs, mean over states at each ν: within-TE ratio = fitted Δlogit / Eq. (4); between-TE ratio = [fitted Δ(102) − fitted Δ(72)] / [Eq. (4) at 102 − at 72].

Checks that must hold, else stop:
 K1. Mode TRUE with scheme P2b, TE 70/100, FISO 0.08, ν 0.46 and 0.60, logit of the mean NDI, reproduces the four C3 factors within 0.02.
 K2. Mode FOLLOW within-TE ratio within 0.95–1.05 (mean over FISO 0 states) for P1, P4.
 K3. With T2,in = T2,en at baseline, TRUE and FITTED are the same signals: identical fitted NDI.
 Failure control of K1: mode FITTED must not reproduce the C3 factors within 0.02.

Reading, fixed now:
 - B explains the gap if, averaged over ν 0.45–0.60, TRUE minus FITTED between-TE ratio is ≥ 0.2 for both P1 and P2.
 - A explains it if, within mode TRUE, the between-TE ratio falls by ≥ 0.2 from ν 0.45 to 0.60 for both P1 and P2.
 - Both, one or neither can hold; report which. If neither holds, the manuscript says the two differ and gives no cause.
