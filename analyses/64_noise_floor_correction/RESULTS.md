# RESULTS — noise-floor correction of the multi-TE series (post hoc / exploratory; 3 participants = description)

Plan: `PLAN.md` (sha256 in `PLAN.sha256`), amended by `AMENDMENTS.md` (A1 primary sigma = E2; A2 interruption note; A3 below). Every number is followed by [file: field]. Slopes are per ms of TE over the 8 TEs 62-132 ms on logit NDI (x) or y; 'pooled' = mean over all 81 participant x unit slopes (27 units per participant, [out/outcomes.json: raw.n_units]).

## 0. Reading by the fixed rule (PLAN s7 + A1)

**survives (but depends on sigma within +-25 %)** [out/reading.json: final_reading]. Controls: (i) reproduction pass = True, (ii) synthetic recovery pass = True [out/reading.json: control_i_pass, control_ii_pass].
Primary (Koay-Basser, L = 1, sigma_E2): pooled x slope 0.00492 /ms vs uncorrected 0.00784 /ms, retention rho = 0.628 (unit bootstrap 95 % 0.579-0.670); participants 0.00482, 0.00536, 0.00458 (all > 0) [out/reading.json: variants.kb_L1.{pooled,pooled_raw,rho,rho_ci95,by_participant}] -> category 'survives' (rho >= 0.5, all participants > 0).
The category is NOT stable to sigma: with sigma x1.25 rho falls to 0.397 ('partly attributable (intermediate)'), with m2 to 0.393 ('partly attributable (intermediate)'); with sigma x0.8 it is 0.765 and with the b0-difference sigma_E1 0.972 (both 'survives'); at L = 4 the slope reverses sign (-0.00422 /ms) [out/reading.json: variants.*.rho, category]. So the added rule fires: 'depends on sigma within +-25 %' [out/reading.json: depends_on_sigma = True].

Plain statement: the TE slope of logit NDI does not vanish after noise-floor correction at the measured noise level (it keeps about 0.6 of its size, still positive in all three participants, and the unit-level linearity is unchanged), but how much of it is floor depends strongly on the noise sigma, which is uncertain by more than the +-25 % tested; at 25 % higher sigma only 0.40 is kept, and a larger effective channel number (L = 4) removes it entirely. This does not separate compartmental-T2 weighting from the floor.

## 1. Noise estimates

sigma_E1 (within-series b0 differences) 3.60-8.84 (greater AP than PA pair); sigma_E2 (CSF Rayleigh floor, b >= 1500) 14.08-17.57 [out/sigma.json: series.*.*.sigma_E1, sigma_E2]. Independent-series check E4 (upper bound): TE132 vs TE132R2 sigma = 15.1, 17.5, 11.5 (sub-01, -02, -03), TE62 vs TE62R2 21.4, 20.1, 28.6 [out/sigma_E4_diagnostic.json]. sigma_E1 is 2-4x smaller than sigma_E2/E4 (see AMENDMENTS A1). sigma_E2 at TE132: sub-01 15.7 (WM b0 SNR 9.6), sub-02 14.6 (WM b0 SNR 10.3), sub-03 14.5 (WM b0 SNR 9.8) [out/sigma.json].

## 2. Failure controls

(i)(a) voxel level: max |raw AMICO map - stored original-space map| over 30 series x 3 maps = 0.0 (tol 1e-06) [out/control_i_voxel.json: max_abs_diff]. (i)(b) ROI level: max relative diff of my raw ROI tables vs stored ../mte COMMON = 0.0; outcome differences 0.0; stored ORIGINAL linear share x 0.8148, y 0.9012 (stored judge 0.8148/0.9012) [out/control_i_roi.json]; ok = True.
(ii) synthetic (six tissue states, T2 82.5/52/1000 ms, noise-free AMICO truth slope of x = 0.00689 /ms; measured sigma_E2 and WM b0; L = 1):

| participant | truth | uncorrected | kb(sigma) | kb(2 sigma) | kb(0.5 sigma) | m2(sigma) | pass |
|---|---|---|---|---|---|---|---|
| sub-01 | 0.00689 | 0.02078 | 0.00379 | -0.01878 | 0.01617 | -0.00069 | True |
| sub-02 | 0.00689 | 0.01882 | 0.00391 | -0.01898 | 0.01493 | -0.00051 | True |
| sub-03 | 0.00689 | 0.01977 | 0.00381 | -0.01902 | 0.01553 | -0.00066 | True |
[out/synthetic_control.json: participants.*.conds.*.pooled_slope_per_ms, criteria.pass]. The correction with the true sigma removes more than half of the floor-induced error in all three, but does not fully recover the truth (kb undershoots by about 0.003 /ms); a doubled sigma overshoots to negative slopes; m2 overcorrects slightly. The uncorrected synthetic slope (about 0.019-0.021 /ms) is 2.5x the observed raw slope (0.0078), i.e. the simulation at sigma_E2 overstates the floor effect relative to the real data (as in S-M9.6 at L = 1).

## 3. Outcomes by variant [out/outcomes.json]

| variant | x slope pooled /ms | x by participant | between-unit SD x | y slope pooled | SD y | linear share x / y | apparent dR2 s-1 (ratio to 7.11) | Spearman(slope x, SNR b2000@TE132) mean (by participant) |
|---|---|---|---|---|---|---|---|---|
| ORIGINAL (stored, own warps) | 0.00835 | 0.00906, 0.00820, 0.00780 | 0.00299 | 0.00376 | 0.00417 | 0.8148 / 0.9012 | 8.35 (1.175) | 0.227 (0.27, 0.06, 0.34) |
| COMMON (stored) | 0.00784 | 0.00824, 0.00798, 0.00731 | 0.00314 | 0.00537 | 0.00386 | 0.9259 / 0.9012 | 7.84 (1.103) | 0.241 (0.31, 0.13, 0.29) |
| raw (my reproduction) | 0.00784 | 0.00824, 0.00798, 0.00731 | 0.00314 | 0.00537 | 0.00386 | 0.9259 / 0.9012 | 7.84 (1.103) | 0.241 (0.31, 0.13, 0.29) |
| kb L1 sigma_E2 (PRIMARY) | 0.00492 | 0.00482, 0.00536, 0.00458 | 0.00332 | 0.00547 | 0.00403 | 0.9012 / 0.9012 | 4.92 (0.692) | 0.546 (0.64, 0.39, 0.60) |
| m2 L1 | 0.00309 | 0.00295, 0.00350, 0.00281 | 0.00329 | 0.00557 | 0.00415 | 0.9136 / 0.9136 | 3.09 (0.434) | 0.623 (0.68, 0.53, 0.66) |
| kb L1 sigma_E1 | 0.00762 | 0.00781, 0.00785, 0.00721 | 0.00344 | 0.00547 | 0.00404 | 0.8519 / 0.9012 | 7.62 (1.072) | 0.259 (0.35, 0.13, 0.30) |
| kb L1 sigma_E2 x0.8 | 0.00600 | 0.00602, 0.00637, 0.00561 | 0.00337 | 0.00553 | 0.00402 | 0.8889 / 0.9012 | 6.00 (0.844) | 0.421 (0.55, 0.25, 0.47) |
| kb L1 sigma_E2 x1.25 | 0.00311 | 0.00294, 0.00355, 0.00285 | 0.00342 | 0.00523 | 0.00415 | 0.9136 / 0.9136 | 3.11 (0.438) | 0.658 (0.73, 0.57, 0.68) |
| kb L4 | -0.00422 | -0.00458, -0.00338, -0.00470 | 0.00442 | 0.00672 | 0.00682 | 0.6790 / 0.7901 | -4.22 (-0.594) | 0.647 (0.58, 0.68, 0.68) |

[each cell: out/outcomes.json: <variant>.slope_x.pooled_per_ms / by_participant_per_ms / between_unit_sd_per_ms, slope_y.*, linear_share.{x,y}.share, apparent_dR2_s-1, apparent_dR2_over_central, spearman_slope_x_vs_snr.snr_b2000_TE132.*]. Central value 1/52 - 1/82.5 ms-1 = 7.110 s-1.
Secondary SNR definition (b0 at TE62): mean Spearman ORIGINAL_stored: -0.279, COMMON_stored: -0.384, raw: -0.384, kb_L1: -0.080, m2_L1: -0.027, kb_L1_E1: -0.360, kb_L1_s08: -0.200, kb_L1_s125: 0.008, kb_L4: 0.166 [out/outcomes.json: *.spearman_slope_x_vs_snr.snr_b0_TE62.mean_rho].
Retention rho (corrected/raw pooled x slope) with unit-bootstrap 95 % interval: kb_L1 0.628 [0.579, 0.670]; m2_L1 0.393 [0.327, 0.454]; kb_L1_E1 0.972 [0.948, 0.984]; kb_L4 -0.538 [-0.705, -0.393]; kb_L1_s08 0.765 [0.727, 0.795]; kb_L1_s125 0.397 [0.327, 0.462] [out/reading.json: variants.*.rho, rho_ci95].

Observations: (a) the x slope falls from 0.0078 to 0.0049 /ms (apparent dR2 7.84 -> 4.92 s-1, central 7.11) with the primary correction; the between-unit SD of the slope is not reduced (0.00314 -> 0.00332 /ms), so the unit-to-unit variation of the slope is not explained by the floor correction. (b) Linear share of x stays 0.90 (raw 0.93). (c) The slope's positive relation to unit SNR (b = 2000 at TE132) strengthens after correction (mean rho 0.24 -> 0.55): low-SNR units lose more slope, consistent with a floor contribution that varies by SNR, yet the corrected slopes remain positive overall. y slopes are unchanged by correction (0.0054 -> 0.0055).

## 4. Limitations
Three participants, description only. sigma is a scalar per series from CSF b >= 1500 voxels (E2); the within-series b0 route (E1) disagrees by 2-4x and independent-series differences (E4) favour E2 only as an upper-bound-consistent check; noise may vary spatially (CSF is central) and the provider's resampling may have altered the noise statistics. L = 1 is assumed (not measured here); L = 4 reverses the sign. Voxel-wise correction leaves AMICO's low-SNR fitting bias, does not fix registration, and the synthetic control uses an own simplified forward model (correction with the true sigma still left 0.003 /ms of error). DWI files were opened for this analysis (../mte read only derived maps).
