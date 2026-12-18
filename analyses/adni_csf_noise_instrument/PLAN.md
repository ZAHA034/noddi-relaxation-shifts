# PLAN — calibration of the CSF noise-floor instrument of plan section 18-5 (D4)

Written 2026-12-02 (server clock; `PLAN.sha256`) before the simulation was run. Simulation only; no ADNI or other data are read.

## Question
In pure CSF the diffusion-weighted signal at b = 1,000 and 2,000 s/mm² is close to zero (D 3.0 µm²/ms), so a NODDI fit returns FWF near 1 and
the fitted non-isotropic share phi = mean(b0 (1 − FWF)) / mean(b0) near 0. A noise floor lifts the high-b signal and so phi. This simulation
gives phi as a function of the CSF SNR (CSF b0 over the noise sigma of one channel), so that 18-5 can turn the phi of a participant's
ventricles into an SNR.

## Design (fixed)
- Scheme: the ADNI-like scheme of `../lesion_snr_sim` (7 b0, 6 × 500, 48 × 1,000, 60 × 2,000 s/mm²; `lesion_lib.adni_scheme`).
- Signal: pure isotropic, S = S0 exp(−b · 3.0e-3), S0 = 1000 (PRIMARY). Secondary: 97 % CSF + 3 % white-matter-like tissue
  (NODDI stick and zeppelin of `lesion_lib` at nu 0.6, ODI 0.2, fibre along x, dpar 1.7, tortuosity, T2 weights at TE 71 of 82.5 / 52 ms
  for tissue and 1500 ms for CSF, volume fractions 0.03 / 0.97) — partial volume raises phi without noise.
- Noise: single-channel Rician, sigma = S0 / SNR, SNR in {4, 5.7, 8, 11.3, 16, 22.6, 32, 45.3, 64, 90.5, 128, 181}; plus noise-free.
  2,000 voxels per level, seed 20261203.
- Fit: AMICO 2.1.1 NODDI with the settings of the ADNI processing (dPar 1.7e-3, dIso 3.0e-3, b0_thr 10), the `Fitter` of `../lesion_snr_sim`.
- phi per level = mean over voxels of b0_v (1 − FWF_v) / mean of b0_v, with b0_v the mean of the seven noisy b0 of the voxel.
- Output `out/calibration.json`: snr, phi (primary and secondary), noise-free phi, n per level; check that phi falls monotonically with
  SNR (report, do not edit, if it does not). The file copied to `decomp/adni/csf_calibration.json` is the primary curve.

## Limits (stated now)
Single-channel noise; the ADNI data are multi-channel (noncentral chi, parallel imaging), ventricular CSF pulsates (signal loss at b > 0,
which lowers phi and so overstates SNR) and partial volume with tissue raises phi (understates SNR). The instrument ranks participants and
gives an order of magnitude; it is not an exact SNR.
