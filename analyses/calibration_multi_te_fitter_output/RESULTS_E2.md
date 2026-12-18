# RESULTS — E2 (PLAN.md Section 3; exploratory, fixed before computation)

Plan sha256 `acc1709f85255197c784be6ef43405c280036ecbbc77daf61e49adff5aae1b48` (results: meta.plan_sha256). Amendments: AMENDMENTS.md E2-A1, E2-A2 (with addendum), E2-A3 (disk rule during the run), E2-A4 (mutation (iii) clip; stops on non-finite signals and dead workers), E2-A5 (D2-dir tolerance 1°, adopted by the owner's decision of 2026-12-11 21:51:06 KST; Section 0). Every number below is copied from the named field; `results:` = out/e2_results.json, `controls:` = out/e2_controls.json. In tables the header gives the path template and the row key fills it. Bounds were applied to unrounded values; numbers here are rounded to three decimals for print.

Qualifiers (PLAN 3.10): three healthy participants, one scheme (b 700 and 2000 s/mm²), denoised data; the split uses each voxel's fitted model; the residual is kept at its baseline level.

## 0. D2-dir history (AMENDMENTS.md E2-A2, E2-A4, E2-A5)

- Under E2-A2 the D2-dir tolerance was 0.04° (out/e2_controls_A2stop.json: D2.tol_angle_deg). In the run started 2026-12-11 21:08:43 KST, D2-dir exceeded it in 9 of 9 cases, ROI medians 0.0550–0.0593° (D2.by.*.angle_med; native medians over D 0.0159–0.0184°, D2.by.*.angle_native_median), while the NDI statistic and D2-odi passed (D2.by.*.median_abs_dx, odi_med). Under E2-A2 the E2 run therefore stops: stop_reason «D2 failed» (out/e2_controls_A2stop.json: stop_reason). No arm value and no value of F, G, I or M2 existed.
- E2-A5 (AMENDMENTS.md, 2026-12-11 21:36:27 KST) set the D2-dir tolerance to 1.0° (controls: D2.tol_angle_deg) after the D2-dir values above were seen and before any arm value existed; the rerun was sealed. Owner decision 2026-12-11 21:51:06 KST: approved (나); status changed from PROVISIONAL to adopted (AMENDMENTS.md, under E2-A5). The results below are those of the sealed rerun, opened after that decision.

## 1. Reading (PLAN 3.10, fixed words)

- Reading: diffuse: (C) below 0.80 for P1|TE72, P2|TE72, P3|TE72, P4|TE72, P1|TE102, P2|TE102, P3|TE102, P4|TE102; for these changes d/TE understated by up to a factor 1.47 the relaxation difference that alone produces a fitted shift; lesion: (C) below 0.80 for P5|TE72, P6|TE72, P5|TE102, P6|TE102; for these changes d/TE understated by up to a factor 1.64 the relaxation difference that alone produces a fitted shift (results: reading)
- diffuse: category (C) (results: classes.diffuse.category); X–Y = 0.68–0.77 (results: classes.diffuse.X_print, Y_print; unrounded 0.685–0.768, classes.diffuse.X, Y); above: none; below: ['P1|TE72', 'P2|TE72', 'P3|TE72', 'P4|TE72', 'P1|TE102', 'P2|TE102', 'P3|TE102', 'P4|TE102']; opposite: none (results: classes.diffuse.cells_*)
  - clause: «below 0.80 for P1|TE72, P2|TE72, P3|TE72, P4|TE72, P1|TE102, P2|TE102, P3|TE102, P4|TE102; for these changes d/TE understated by up to a factor 1.47 the relaxation difference that alone produces a fitted shift» (results: classes.diffuse.clause)
- lesion: category (C) (results: classes.lesion.category); X–Y = 0.61–0.72 (results: classes.lesion.X_print, Y_print; unrounded 0.611–0.714, classes.lesion.X, Y); above: none; below: ['P5|TE72', 'P6|TE72', 'P5|TE102', 'P6|TE102']; opposite: none (results: classes.lesion.cells_*)
  - clause: «below 0.80 for P5|TE72, P6|TE72, P5|TE102, P6|TE102; for these changes d/TE understated by up to a factor 1.64 the relaxation difference that alone produces a fitted shift» (results: classes.lesion.clause)
- All 12 primary cells (reported only with the class readings): 0.61–0.77 (results: pooled.X_print, Y_print)
- TE72 (6 cells; reported, not read): 0.669–0.768 (results: by_te.TE72)
- TE102 (6 cells; reported, not read): 0.611–0.755 (results: by_te.TE102)
- Attribution rule: holds = True (results: attribution_rule.holds); cells with |ρ̄ − ρ̄^fit_F| > 0.05: 12 of 12 (results: attribution_rule.n_cells_differ); ρ̄^fit_F per cell in results: attribution_rule.rho_fit_F. The sentence on Proposition 2 is used.

## 2. Controls (PLAN 3.9; E2-A2)

| Control | Pass | Values (field) |
|---|---|---|
| M1 | True | 15/15 cases (controls: M1.cases) |
| K | True | P5 -0.6983, P6 -1.2209, P7 -1.1239 (controls: K.values) |
| B0 | True | max map diff 0.00e+00, max unit NDI diff 0.00e+00 over 9 cases (controls: B0.by.*) |
| Z | True | max abs Δx_u 0.00e+00; voxel max abs ΔNDI 0.00e+00 (controls: Z.max_abs_dx_unit, Z.max_abs_dndi_voxel) |
| D2 | True | NDI stat max 0.0316 (tol 0.10); D2-dir max 0.0593° (tol 1.0°); D2-odi max 0.0052 (tol 0.009) (controls: D2.by.*) |
| D2-m | True | dPar units 4.001; rot90 89.97°; κ via tan 0.755 (controls: D2_m.mutations.*); κ-via-tan voxels with ODI > 0.99 clipped: 5672 of 94299 (controls: D2_m.n_odi_clipped_kappa_tan, n_domain_vox_sub01_te72) |
| F | True | ρ̄^fit_F 0.976–0.994 over 12 cells (controls: F.cells.*.rho_fit_bar) |
| G | True | mean Δx_u 0.198–0.234 (≥ 0.04) (controls: G.by) |
| I | True | max mean abs Δx 0.0085 (≤ 0.03); max mean abs ΔFWF − pred 0.0009 (≤ 0.01) (controls: I.by) |
| M2 | True | P1|TE72 -0.768; P6|TE72 -0.774 (≤ −0.50) (controls: M2.cells) |

All controls passed: True (controls: all_pass); stop reason: None (controls: stop_reason).

Descriptive relative residual median of the D2 cases (controls: D2.by.*.rel_resid_median): sub-01|TE72 0.061, sub-01|TE102 0.065, sub-01|TE132 0.078, sub-02|TE72 0.059, sub-02|TE102 0.068, sub-02|TE132 0.081, sub-03|TE72 0.054, sub-03|TE102 0.058, sub-03|TE132 0.070.

## 3. Manuscript sentences (PLAN 3.11, slots filled from fields)

(a) Section 2 (results: manuscript.section2.*):

> "In a fitter-level calibration on the fitted NODDI signals of white-matter voxels of a healthy multi-TE series, with the T2 changes of Sections 2.2 and 4.1 imposed and each voxel's fit residual kept, the ROI-averaged fitted shift of logit NDI was 0.68–0.77 times the shift predicted by Eq. (4) for diffuse changes (below 0.80 for P1|TE72, P2|TE72, P3|TE72, P4|TE72, P1|TE102, P2|TE102, P3|TE102, P4|TE102; for these changes d/TE understated by up to a factor 1.47 the relaxation difference that alone produces a fitted shift) and 0.61–0.72 times for lesion-sized changes (below 0.80 for P5|TE72, P6|TE72, P5|TE102, P6|TE102; for these changes d/TE understated by up to a factor 1.64 the relaxation difference that alone produces a fitted shift) (TE 72 and 102 ms; Supplementary Section S2.7)."
> "With the extra-neurite diffusivity following the apparent fraction the ratio was 0.97–1.00, so the departure comes mainly from the tie of that diffusivity to the fitted fraction (Proposition 2)."

(b)–(c) Section 5.2 (results: manuscript.section5_2.*):

- a_R–b_R = 0.669–0.714; a_Q–b_Q = 0.717–0.796; v_R = 1.22 × ρ̄_R(P6, TE 72) = 0.816; v_Q = 1.22 × ρ̄_Q-d(P6, TE 72) = 0.875.
> "In a calibration on the fitted signals of healthy multi-TE voxels (Supplementary Section S2.7), lesion-sized relaxation changes gave a ROI-averaged fitted shift of 0.669–0.714 times the shift predicted by Eq. (4) with the noise floor held at its baseline level and 0.717–0.796 times with a noise floor that followed the change at the measured noise level, against the −1.64 that relaxation-only lesions reached at a single-channel SNR of 6; with the noise floor held at its baseline level, the fitted shift of the upper reported lesion T2 would fall short of the deficit (0.816 against 1.124); with a noise floor that followed the change, it would fall short of the deficit (0.875 against 1.124)."

(d) S2.7 opening (PLAN 6; results: manuscript.s2_7_opening.*):

> "Without the residual the ratio was 0.618–0.810, with a noise floor that followed the change it was 0.623–1.349, with the extra-neurite diffusivity following the apparent fraction 0.976–0.994, and averaging within ROIs contributed a factor of 0.907–0.943."

(Q-30: 0.666–1.196; Q-15: 0.348–2.223; same object.)

## 4. S2.7a — every cell

Path template: results: cells.<key>.{delta_an, rho_bar, rho_p (min–max), rho_u_p05–rho_u_p95, share_u_in_band, class, mc_halfdiff (Q), share_dropped, n_negative_meas}

| key | Δ_an | ρ̄ | participants | ROI p05–p95 | share in band | class | MC ½-diff | dropped | neg. meas |
|---|---|---|---|---|---|---|---|---|---|
| P1|TE72|R | -0.124 | 0.748 | 0.745–0.750 | 0.611–0.860 | 0.296 | below | — | 0.000 | 29965 |
| P1|TE72|N | -0.124 | 0.775 | 0.767–0.781 | 0.657–0.857 | 0.370 | below | — | 0.000 | 1280 |
| P1|TE72|Q-d | -0.124 | 0.859 | 0.848–0.871 | 0.716–0.933 | 0.827 | within | 0.002 | 0.000 | 0 |
| P1|TE72|Q-30 | -0.124 | 0.832 | 0.825–0.836 | 0.692–0.896 | 0.728 | within | 0.000 | 0.000 | 0 |
| P1|TE72|Q-15 | -0.124 | 0.953 | 0.944–0.960 | 0.819–1.054 | 0.951 | within | 0.002 | 0.000 | 0 |
| P2|TE72|R | -0.046 | 0.730 | 0.725–0.733 | 0.495–0.854 | 0.321 | below | — | 0.000 | 28593 |
| P2|TE72|N | -0.046 | 0.779 | 0.770–0.786 | 0.664–0.862 | 0.395 | below | — | 0.000 | 1280 |
| P2|TE72|Q-d | -0.046 | 1.100 | 1.071–1.135 | 0.932–1.228 | 0.963 | within | 0.003 | 0.000 | 0 |
| P2|TE72|Q-30 | -0.046 | 0.980 | 0.969–0.987 | 0.815–1.059 | 0.963 | within | 0.001 | 0.000 | 0 |
| P2|TE72|Q-15 | -0.046 | 1.526 | 1.509–1.534 | 1.271–1.810 | 0.049 | above | 0.004 | 0.000 | 0 |
| P3|TE72|R | 0.078 | 0.768 | 0.764–0.774 | 0.621–0.866 | 0.407 | below | — | 0.000 | 28693 |
| P3|TE72|N | 0.078 | 0.810 | 0.805–0.813 | 0.703–0.876 | 0.691 | within | — | 0.000 | 1280 |
| P3|TE72|Q-d | 0.078 | 0.723 | 0.717–0.730 | 0.591–0.810 | 0.086 | below | 0.002 | 0.000 | 0 |
| P3|TE72|Q-30 | 0.078 | 0.755 | 0.750–0.759 | 0.625–0.839 | 0.358 | below | 0.002 | 0.000 | 0 |
| P3|TE72|Q-15 | 0.078 | 0.608 | 0.603–0.613 | 0.440–0.715 | 0.000 | below | 0.001 | 0.000 | 0 |
| P4|TE72|R | -0.356 | 0.740 | 0.736–0.744 | 0.611–0.844 | 0.247 | below | — | 0.000 | 29757 |
| P4|TE72|N | -0.356 | 0.758 | 0.752–0.763 | 0.648–0.844 | 0.309 | below | — | 0.000 | 1280 |
| P4|TE72|Q-d | -0.356 | 0.837 | 0.826–0.846 | 0.708–0.906 | 0.765 | within | 0.002 | 0.000 | 0 |
| P4|TE72|Q-30 | -0.356 | 0.811 | 0.805–0.814 | 0.687–0.875 | 0.691 | within | 0.001 | 0.000 | 0 |
| P4|TE72|Q-15 | -0.356 | 0.926 | 0.918–0.931 | 0.800–1.016 | 0.951 | within | 0.000 | 0.000 | 0 |
| P5|TE72|R | -0.708 | 0.714 | 0.709–0.719 | 0.603–0.804 | 0.099 | below | — | 0.000 | 29199 |
| P5|TE72|N | -0.708 | 0.726 | 0.720–0.732 | 0.629–0.801 | 0.074 | below | — | 0.000 | 1280 |
| P5|TE72|Q-d | -0.708 | 0.796 | 0.785–0.803 | 0.687–0.862 | 0.642 | below | 0.001 | 0.000 | 0 |
| P5|TE72|Q-30 | -0.708 | 0.771 | 0.765–0.775 | 0.667–0.830 | 0.309 | below | 0.001 | 0.000 | 0 |
| P5|TE72|Q-15 | -0.708 | 0.881 | 0.874–0.885 | 0.762–0.961 | 0.877 | within | 0.000 | 0.000 | 0 |
| P6|TE72|R | -1.238 | 0.669 | 0.664–0.675 | 0.588–0.738 | 0.000 | below | — | 0.000 | 35007 |
| P6|TE72|N | -1.238 | 0.673 | 0.667–0.680 | 0.611–0.738 | 0.000 | below | — | 0.000 | 1280 |
| P6|TE72|Q-d | -1.238 | 0.717 | 0.707–0.723 | 0.640–0.772 | 0.000 | below | 0.001 | 0.000 | 0 |
| P6|TE72|Q-30 | -1.238 | 0.701 | 0.695–0.707 | 0.628–0.752 | 0.000 | below | 0.001 | 0.000 | 0 |
| P6|TE72|Q-15 | -1.238 | 0.771 | 0.765–0.775 | 0.671–0.829 | 0.383 | below | 0.000 | 0.000 | 0 |
| P7|TE72|R | -1.140 | 0.666 | 0.659–0.671 | 0.579–0.740 | 0.000 | below | — | 0.000 | 29142 |
| P7|TE72|N | -1.140 | 0.672 | 0.666–0.680 | 0.600–0.740 | 0.000 | below | — | 0.000 | 1280 |
| P7|TE72|Q-d | -1.140 | 0.731 | 0.720–0.736 | 0.647–0.784 | 0.012 | below | 0.001 | 0.000 | 0 |
| P7|TE72|Q-30 | -1.140 | 0.709 | 0.702–0.715 | 0.627–0.758 | 0.000 | below | 0.001 | 0.000 | 0 |
| P7|TE72|Q-15 | -1.140 | 0.805 | 0.798–0.810 | 0.700–0.868 | 0.642 | within | 0.000 | 0.000 | 0 |
| P1|TE102|R | -0.176 | 0.717 | 0.710–0.723 | 0.549–0.843 | 0.222 | below | — | 0.000 | 21871 |
| P1|TE102|N | -0.176 | 0.757 | 0.746–0.763 | 0.650–0.849 | 0.296 | below | — | 0.000 | 768 |
| P1|TE102|Q-d | -0.176 | 0.894 | 0.881–0.916 | 0.705–0.995 | 0.827 | within | 0.001 | 0.000 | 0 |
| P1|TE102|Q-30 | -0.176 | 0.863 | 0.850–0.873 | 0.716–0.950 | 0.802 | within | 0.001 | 0.000 | 0 |
| P1|TE102|Q-15 | -0.176 | 1.069 | 1.056–1.092 | 0.833–1.232 | 0.926 | within | 0.010 | 0.000 | 0 |
| P2|TE102|R | -0.065 | 0.685 | 0.673–0.699 | 0.446–0.834 | 0.185 | below | — | 0.000 | 19911 |
| P2|TE102|N | -0.065 | 0.762 | 0.750–0.771 | 0.592–0.862 | 0.333 | below | — | 0.000 | 768 |
| P2|TE102|Q-d | -0.065 | 1.349 | 1.306–1.427 | 1.033–1.649 | 0.284 | above | 0.001 | 0.000 | 0 |
| P2|TE102|Q-30 | -0.065 | 1.196 | 1.162–1.219 | 0.946–1.405 | 0.617 | within | 0.003 | 0.000 | 0 |
| P2|TE102|Q-15 | -0.065 | 2.223 | 2.174–2.301 | 1.621–2.778 | 0.012 | above | 0.036 | 0.000 | 0 |
| P3|TE102|R | 0.111 | 0.755 | 0.748–0.767 | 0.597–0.864 | 0.383 | below | — | 0.000 | 19986 |
| P3|TE102|N | 0.111 | 0.808 | 0.799–0.812 | 0.688–0.892 | 0.630 | within | — | 0.000 | 768 |
| P3|TE102|Q-d | 0.111 | 0.623 | 0.608–0.632 | 0.450–0.737 | 0.000 | below | 0.002 | 0.000 | 0 |
| P3|TE102|Q-30 | 0.111 | 0.670 | 0.669–0.670 | 0.513–0.773 | 0.012 | below | 0.001 | 0.000 | 0 |
| P3|TE102|Q-15 | 0.111 | 0.348 | 0.337–0.358 | 0.140–0.549 | 0.000 | below | 0.005 | 0.000 | 0 |
| P4|TE102|R | -0.504 | 0.704 | 0.697–0.707 | 0.556–0.819 | 0.111 | below | — | 0.000 | 21687 |
| P4|TE102|N | -0.504 | 0.732 | 0.724–0.737 | 0.627–0.821 | 0.160 | below | — | 0.000 | 768 |
| P4|TE102|Q-d | -0.504 | 0.860 | 0.847–0.878 | 0.696–0.953 | 0.778 | within | 0.001 | 0.000 | 0 |
| P4|TE102|Q-30 | -0.504 | 0.829 | 0.816–0.838 | 0.692–0.914 | 0.728 | within | 0.001 | 0.000 | 0 |
| P4|TE102|Q-15 | -0.504 | 1.034 | 1.018–1.057 | 0.824–1.181 | 0.951 | within | 0.007 | 0.000 | 0 |
| P5|TE102|R | -1.003 | 0.665 | 0.659–0.669 | 0.548–0.762 | 0.000 | below | — | 0.000 | 20893 |
| P5|TE102|N | -1.003 | 0.683 | 0.676–0.689 | 0.597–0.769 | 0.000 | below | — | 0.000 | 768 |
| P5|TE102|Q-d | -1.003 | 0.796 | 0.782–0.811 | 0.656–0.883 | 0.593 | below | 0.000 | 0.000 | 0 |
| P5|TE102|Q-30 | -1.003 | 0.767 | 0.754–0.777 | 0.642–0.845 | 0.296 | below | 0.000 | 0.000 | 0 |
| P5|TE102|Q-15 | -1.003 | 0.962 | 0.945–0.983 | 0.782–1.088 | 0.914 | within | 0.005 | 0.000 | 0 |
| P6|TE102|R | -1.754 | 0.611 | 0.606–0.617 | 0.532–0.674 | 0.012 | below | — | 0.000 | 30117 |
| P6|TE102|N | -1.754 | 0.618 | 0.614–0.621 | 0.552–0.673 | 0.012 | below | — | 0.000 | 768 |
| P6|TE102|Q-d | -1.754 | 0.683 | 0.676–0.689 | 0.598–0.741 | 0.000 | below | 0.002 | 0.000 | 0 |
| P6|TE102|Q-30 | -1.754 | 0.666 | 0.662–0.673 | 0.588–0.726 | 0.000 | below | 0.001 | 0.000 | 0 |
| P6|TE102|Q-15 | -1.754 | 0.784 | 0.771–0.798 | 0.658–0.874 | 0.531 | below | 0.002 | 0.000 | 0 |
| P7|TE102|R | -1.615 | 0.601 | 0.594–0.606 | 0.505–0.668 | 0.000 | below | — | 0.000 | 20859 |
| P7|TE102|N | -1.615 | 0.612 | 0.605–0.618 | 0.542–0.675 | 0.000 | below | — | 0.000 | 768 |
| P7|TE102|Q-d | -1.615 | 0.701 | 0.688–0.713 | 0.596–0.770 | 0.012 | below | 0.000 | 0.000 | 0 |
| P7|TE102|Q-30 | -1.615 | 0.678 | 0.665–0.687 | 0.573–0.740 | 0.000 | below | 0.000 | 0.000 | 0 |
| P7|TE102|Q-15 | -1.615 | 0.838 | 0.821–0.856 | 0.695–0.936 | 0.728 | within | 0.004 | 0.000 | 0 |
| P1|TE132|R | -0.227 | 0.666 | 0.663–0.668 | 0.509–0.806 | 0.074 | below | — | 0.000 | 13111 |
| P1|TE132|N | -0.227 | 0.727 | 0.720–0.731 | 0.612–0.823 | 0.160 | below | — | 0.000 | 192 |
| P2|TE132|R | -0.084 | 0.608 | 0.599–0.624 | 0.359–0.780 | 0.012 | below | — | 0.000 | 10568 |
| P2|TE132|N | -0.084 | 0.734 | 0.724–0.741 | 0.607–0.831 | 0.198 | below | — | 0.000 | 192 |
| P3|TE132|R | 0.143 | 0.719 | 0.713–0.724 | 0.577–0.856 | 0.259 | below | — | 0.000 | 10648 |
| P3|TE132|N | 0.143 | 0.783 | 0.778–0.789 | 0.644–0.879 | 0.519 | below | — | 0.000 | 192 |
| P4|TE132|R | -0.653 | 0.652 | 0.649–0.655 | 0.519–0.780 | 0.012 | below | — | 0.000 | 12902 |
| P4|TE132|N | -0.653 | 0.696 | 0.690–0.699 | 0.602–0.787 | 0.049 | below | — | 0.000 | 192 |
| P5|TE132|R | -1.298 | 0.606 | 0.604–0.609 | 0.490–0.700 | 0.000 | below | — | 0.000 | 11925 |
| P5|TE132|N | -1.298 | 0.635 | 0.632–0.639 | 0.548–0.719 | 0.000 | below | — | 0.000 | 192 |
| P6|TE132|R | -2.270 | 0.536 | 0.533–0.539 | 0.456–0.606 | 0.000 | below | — | 0.000 | 25985 |
| P6|TE132|N | -2.270 | 0.552 | 0.548–0.557 | 0.484–0.620 | 0.000 | below | — | 0.000 | 192 |
| P7|TE132|R | -2.089 | 0.533 | 0.531–0.537 | 0.445–0.603 | 0.000 | below | — | 0.000 | 11749 |
| P7|TE132|N | -2.089 | 0.554 | 0.551–0.558 | 0.482–0.620 | 0.000 | below | — | 0.000 | 192 |

## 5. S2.7b — decomposition (arm R) and residual tertiles

Path template: results: cells.<key>|R.{rho_fit_bar, alpha_bar, dlogit_fwf_bar, dlogit_fwf_pred_bar, dodi_bar}; controls: F.cells.<key>.rho_fit_bar; results: residual_tertiles.<key>

| key | ρ̄ | ρ̄^fit | ᾱ | ρ̄^fit_F | ρ̄/ρ̄^fit_F | ρ̄_R − ρ̄_N by residual tertile (low, mid, high) | Δlogit FWF (pred) | ΔODI |
|---|---|---|---|---|---|---|---|---|
| P1|TE72 | 0.748 | 0.792 | 0.942 | 0.991 | 0.755 | -0.021, -0.025, -0.035 | -0.084 (-0.035) | -0.001 |
| P2|TE72 | 0.730 | 0.771 | 0.942 | 0.985 | 0.741 | -0.022, -0.052, -0.073 | -0.095 (-0.075) | -0.001 |
| P3|TE72 | 0.768 | 0.814 | 0.943 | 0.994 | 0.773 | -0.050, -0.038, -0.037 | -0.018 (-0.041) | -0.000 |
| P4|TE72 | 0.740 | 0.785 | 0.942 | 0.986 | 0.751 | -0.010, -0.018, -0.024 | -0.287 (-0.109) | -0.003 |
| P5|TE72 | 0.714 | 0.758 | 0.940 | 0.985 | 0.725 | -0.007, -0.013, -0.017 | -0.762 (-0.252) | -0.007 |
| P6|TE72 | 0.669 | 0.714 | 0.938 | 0.982 | 0.681 | -0.001, -0.004, -0.005 | -1.313 (-0.266) | -0.008 |
| P7|TE72 | 0.666 | 0.709 | 0.938 | — | — | -0.003, -0.007, -0.010 | -1.531 (-0.426) | -0.009 |
| P1|TE102 | 0.717 | 0.775 | 0.922 | 0.982 | 0.730 | -0.026, -0.032, -0.062 | -0.090 (-0.044) | -0.001 |
| P2|TE102 | 0.685 | 0.738 | 0.922 | 0.984 | 0.696 | -0.046, -0.074, -0.111 | -0.123 (-0.103) | -0.001 |
| P3|TE102 | 0.755 | 0.817 | 0.923 | 0.989 | 0.763 | -0.055, -0.051, -0.052 | -0.041 (-0.062) | -0.000 |
| P4|TE102 | 0.704 | 0.764 | 0.919 | 0.982 | 0.717 | -0.021, -0.022, -0.041 | -0.326 (-0.138) | -0.004 |
| P5|TE102 | 0.665 | 0.726 | 0.915 | 0.981 | 0.678 | -0.012, -0.015, -0.028 | -0.894 (-0.334) | -0.009 |
| P6|TE102 | 0.611 | 0.678 | 0.907 | 0.976 | 0.626 | -0.005, -0.003, -0.013 | -1.425 (-0.364) | -0.009 |
| P7|TE102 | 0.601 | 0.661 | 0.909 | — | — | -0.007, -0.009, -0.019 | -1.739 (-0.586) | -0.012 |
| P1|TE132 | 0.666 | 0.750 | 0.885 | — | — | -0.043, -0.060, -0.080 | -0.080 (-0.043) | -0.002 |
| P2|TE132 | 0.608 | 0.680 | 0.887 | — | — | -0.075, -0.110, -0.195 | -0.143 (-0.126) | -0.001 |
| P3|TE132 | 0.719 | 0.806 | 0.890 | — | — | -0.068, -0.067, -0.059 | -0.073 (-0.087) | -0.000 |
| P4|TE132 | 0.652 | 0.741 | 0.877 | — | — | -0.028, -0.042, -0.062 | -0.294 (-0.141) | -0.005 |
| P5|TE132 | 0.606 | 0.700 | 0.864 | — | — | -0.018, -0.026, -0.044 | -0.811 (-0.358) | -0.011 |
| P6|TE132 | 0.536 | 0.639 | 0.841 | — | — | -0.010, -0.013, -0.025 | -1.098 (-0.357) | -0.015 |
| P7|TE132 | 0.533 | 0.630 | 0.846 | — | — | -0.012, -0.018, -0.033 | -1.432 (-0.640) | -0.016 |

(ρ̄/ρ̄^fit_F is the quotient of the two copied fields.)

## 6. S2.7c — participants' expectation (baseline tie, median of the state grid) beside ρ̄_N

Path template: results: expectation_vs_N.<key>.{rho_N_bar, expectation_baseline_tie_median.<sub>}

| key | ρ̄_N | sub-01 | sub-02 | sub-03 |
|---|---|---|---|---|
| P1|TE72 | 0.775 | 0.886 | 0.896 | 0.902 |
| P2|TE72 | 0.779 | 0.871 | 0.891 | 0.886 |
| P3|TE72 | 0.810 | 0.899 | 0.907 | 0.898 |
| P4|TE72 | 0.758 | 0.884 | 0.902 | 0.910 |
| P5|TE72 | 0.726 | 0.803 | 0.808 | 0.783 |
| P6|TE72 | 0.673 | 0.721 | 0.719 | 0.710 |
| P1|TE102 | 0.757 | 0.877 | 0.890 | 0.902 |
| P2|TE102 | 0.762 | 0.883 | 0.890 | 0.885 |
| P3|TE102 | 0.808 | 0.909 | 0.910 | 0.900 |
| P4|TE102 | 0.732 | 0.844 | 0.851 | 0.844 |
| P5|TE102 | 0.683 | 0.742 | 0.768 | 0.741 |
| P6|TE102 | 0.618 | 0.700 | 0.720 | 0.704 |

## 7. S2.7e — lesion ranges at fitter output (TE 72 ms; approximate mapping, PLAN 3.11 (d))

- R: reference A [-0.259, -0.621] (results: s2_7e.refA.R); reference B [-0.500, -0.816] (results: s2_7e.refB.R); H1 −1.124 within B: False, −1.135 within B: False (results: s2_7e.h1_within_refB.R)
- F: reference A [-0.345, -0.857] (results: s2_7e.refA.F); reference B [-0.690, -1.198] (results: s2_7e.refB.F); H1 −1.124 within B: True, −1.135 within B: True (results: s2_7e.h1_within_refB.F)
- Q-d: reference A [-0.293, -0.692] (results: s2_7e.refA.Q-d); reference B [-0.557, -0.875] (results: s2_7e.refB.Q-d); H1 −1.124 within B: False, −1.135 within B: False (results: s2_7e.h1_within_refB.Q-d)
- P7, TE 72, arm R: fitted shift -0.759 (results: s2_7e.p7_te72_fitted_shift), ρ̄ 0.666 (results: s2_7e.p7_te72_rho_bar)

## 8. Decomposition diagnostics (not outcomes; results: decomposition.<sub>|TE<te>.*)

| key | voxels in D | boundary | ‖r‖/‖y‖ median | p95 | ROI median | S0/mean b0 | s_ref | σ Q-d | σ Q-30 | σ Q-15 |
|---|---|---|---|---|---|---|---|---|---|---|
| sub-01|TE72 | 94299 | 5636 | 0.061 | 0.276 | 0.082 | 1.000 | 382.353 | 17.031 | 12.745 | 25.490 |
| sub-01|TE102 | 95059 | 6623 | 0.065 | 0.274 | 0.088 | 1.000 | 382.353 | 15.950 | 12.745 | 25.490 |
| sub-01|TE132 | 95436 | 7687 | 0.078 | 0.297 | 0.101 | 1.000 | 382.353 | — | 12.745 | 25.490 |
| sub-02|TE72 | 98625 | 6339 | 0.059 | 0.238 | 0.081 | 1.000 | 378.817 | 15.691 | 12.627 | 25.254 |
| sub-02|TE102 | 98997 | 7903 | 0.068 | 0.277 | 0.089 | 1.000 | 378.817 | 14.632 | 12.627 | 25.254 |
| sub-02|TE132 | 97315 | 8846 | 0.081 | 0.295 | 0.102 | 1.000 | 378.817 | — | 12.627 | 25.254 |
| sub-03|TE72 | 102547 | 10289 | 0.054 | 0.231 | 0.076 | 1.000 | 365.562 | 15.760 | 12.185 | 24.371 |
| sub-03|TE102 | 102975 | 11864 | 0.058 | 0.248 | 0.082 | 1.000 | 365.562 | 14.078 | 12.185 | 24.371 |
| sub-03|TE132 | 101832 | 13149 | 0.070 | 0.275 | 0.094 | 1.000 | 365.562 | — | 12.185 | 24.371 |

## 9. Run

- Wall time 2.06 h (results: meta.wall_s), started 2026-12-11T12:37:22+00:00, finished 2026-12-11T14:40:57+00:00; peak summed RSS 9.8 GB (results: meta.peak_rss_total_mb); 5 processes × 2 threads (results: meta.n_processes, threads_per_process).
- Pilot: extrapolated 1.67 h, 12.9 GB, disk 4.3 GB (out/pilot.json: estimate.*); K, B0, Z of the pilot passed: True, True, True.
- Disk (E2-A3): minimum free space 6.1 GB (out/runtime.json: min_free_gb); gate closed 2 times, 162 s in total (out/runtime.json: disk_waits, disk_wait_total_s); waits also in work/disk.log.
- AMICO 2.1.1, FSL 6.0.7.23, uv.lock bb0739127d6b… (results: meta.*).
