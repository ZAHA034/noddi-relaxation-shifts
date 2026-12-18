# Amendments to PLAN.md

## A1 (2026-12-02, after the primary calibration run; no ADNI or other data seen)
The primary grid showed phi = 0 exactly from SNR 32 on and 0.0019 at 22.6: AMICO assigns the whole signal to the isotropic compartment once
the floor is small, so the instrument saturates. Added (the primary grid is kept unchanged): a finer grid 16, 18, 20, 22.6, 25.4, 28.5,
32 with the same voxels per level and the next seed 20261204, written to out/calibration_A1.json, to place the saturation. Consequence for
plan 18-5 (written before 18-5 is committed): a participant whose phi is at or below the largest phi of the saturated levels gets only a
lower bound of the CSF SNR (the smallest saturated SNR), not a value.
