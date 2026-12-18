# Builds F/RESULTS_B.md from out/B1_results.json and out/B2_results.json; every number is read from a named field.
import json, hashlib, sys
F = sys.argv[1]
B1 = json.load(open(f'{F}/out/B1_results.json')); B2 = json.load(open(f'{F}/out/B2_results.json'))
h = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest()[:16]
def f(v, n=3): return (f'{v:+.{n}f}' if False else f'{v:.{n}f}').replace('-', '−')
out = []; w = out.append
w('# RESULTS_B — second-TE design: extrapolation bias at fitter output (B1) and sample size (B2) (exploratory)\n')
w(f'Sources: out/B1_results.json (sha256 {h(F+"/out/B1_results.json")}…), out/B2_results.json ({h(F+"/out/B2_results.json")}…), produced by code/B under PLAN_B (sha256 {B1["plan_sha256"][:8]}…, fixed 2026-12-15 17:39:01 KST, before any outcome). '
  'Amendments B-1 to B-4 (before the full run) and B-5 to B-7 (after the outcomes; code error in a B2 planned output corrected, outputs brought in line with the plan, records; no fitted number changed — compared field by field with work/B/*_before_fix.json). '
  'Results review: REVIEW_results_B.md (not an outside review): 1 must-fix (B-5), 4 should-fix (B-6), notes (B-7). Fix report IMPL_B_fix.md; the controller re-diffed the outputs independently.\n')
w('Every number below is copied by a script (work/B/make_results_B.py) from the field named beside it, rounded to the digits shown.\n')
w('## 1. B1 readings (PLAN_B 2.4, stored text, `readings`)\n')
for k in ('H0', 'decomposition', 'attribution', 'attribution_fitter_part_logit_first', 'H1', 'separation'):
    w(f'- **{k}**: {B1["readings"][k].replace("-0.", "−0.").replace("-1.", "−1.")}')
w('\nControls (`controls[*].pass`): ' + ', '.join(f'{k} {v.get("pass")}' for k, v in B1['controls'].items()) + '.\n')
w('## 2. Relaxation-only bias of the zero-TE extrapolation, H0-P7 (deficit size, δ0 = 0 in the signal model) (`h0_bias_by_pair`)\n')
w('| Arm | 72/102 | 72/132 | 102/132 | 3-TE OLS |'); w('|---|---|---|---|---|')
names = {'R': 'R (fitted, residual kept)', 'N': 'N (no residual)', 'Q-d': 'Q-d (noise floor follows change)', 'F': 'F (diffusivity follows apparent fraction)'}
hb = B1['h0_bias_by_pair']['H0-P7']
for a in ('R', 'N', 'Q-d', 'F'):
    w(f'| {names[a]} | ' + ' | '.join(f(hb[a][p]) for p in ('72_102', '72_132', '102_132', 'OLS')) + ' |')
w('| Q-d Monte Carlo half-difference of two draws | ' + ' | '.join(f(hb['Q-d_mc_halfdiff_of_two_draws'][p], 4) for p in ('72_102', '72_132', '102_132', 'OLS')) + ' |')
for s in ('H0-P5', 'H0-P6'):
    w(f'\n{s} arm R (`h0_bias_by_pair["{s}"].R`): ' + ', '.join(f'{p} {f(B1["h0_bias_by_pair"][s]["R"][p])}' for p in ('72_102', '72_132', '102_132', 'OLS')) + '.')
r = B1['extrap']['H0-P7|R|72_102']['d0hat']
w(f'\nSpread, H0-P7 arm R 72/102 (`extrap["H0-P7|R|72_102"].d0hat`): participant means {", ".join(f(x) for x in r["participant_means"])}; 5th–95th percentile over 81 units {f(r["p05"])} to {f(r["p95"])}.\n')
d = B1['decomposition']['H0-P7']
w('## 3. Decomposition and attribution, H0-P7, 72/102 (`decomposition["H0-P7"]`, `attribution`)\n')
w(f'- NDI-first: b_R {f(d["b_R"])} = averaging part b_pipe {f(d["b_pipe"])} + fitter part {f(d["fitter_part_R"])}; with F, fitter part {f(d["fitter_part_F"])}; tie share of the fitter part {d["tie_share_of_fitter_part"]:.3f} ("mainly" rule: |b_F − b_pipe| ≤ 0.25·|b_R − b_pipe|: {d["tie_mainly"]}).')
w(f'- Logit-first: b_R^L {f(d["b_R_L"])} = averaging part {f(d["b_pipe_L"])} + fitter part {f(d["fitter_part_R_L"])}; tie share {d["tie_share_of_fitter_part_L"]:.3f} (mainly: {d["tie_mainly_L"]}). Averaging logit NDI removes the averaging part but not the bias.')
for s in ('H0-P5', 'H0-P6', 'H0-P7', 'HH'):
    a = B1['attribution'][s]['72_102']
    w(f'- Raw share 1 − b_F/b_R, {s} (`attribution["{s}"]["72_102"]`): b_R {f(a["b_R"])}, b_F {f(a["b_F"])}, share {a["share_1_minus_bF_over_bR"]:.3f}.')
w('- The fixed reading applies the plan\'s rule to the fitter parts (after removing b_pipe), where the tie dominates; the raw share 1 − b_F/b_R includes the averaging part, which F does not remove.\n')
w('## 4. Fraction-only and mixed differences (`readings.H1`, `predictions`, `ratios_descriptive`)\n')
p = B1['predictions']
w(f'- Prediction H1 ratio within 0.90–1.10 (arms R, N; PLAN_B 2.5): R {p["H1|R"]["ratio"]:.3f} ({p["H1|R"]["within_0_90_1_10"]}), N {p["H1|N"]["ratio"]:.3f} ({p["H1|N"]["within_0_90_1_10"]}).')
q = p['H1|Q-d_direction']
w('- Prediction Q-d: d̂0 further from zero than δ0 (−1.124): ' + '; '.join(f'{k} {f(q[k]["d0hat"])} ({q[k]["further_from_zero_than_delta0"]})' for k in ('72_102', '72_132', '102_132', 'OLS')) +
  f'; fitted response by TE 72/102/132: {", ".join(f(v,4) for v in q["fitted_dx_mean_by_TE"].values())} (falls with TE: {q["fitted_response_falls_with_TE"]}). Not borne out at 72/102; borne out at the other pairs and OLS.')
hh = p['HH_vs_half_sum']
w(f'- H½ linearity (descriptive): d̂0(H½) {f(hh["d0hat_HH"])} against half-sum {f(hh["half_sum"])}; |difference| {hh["absdiff"]:.4f} (< 0.05).\n')
w('## 5. B2 — sample size for a within-person lesion study (`B2_results.json`)\n')
w(f'- **Main reading** (`readings.main`): {B2["readings"]["main"]}')
w(f'- Qualifier (`readings.qualifier`): {B2["readings"]["qualifier"]}')
R = B2['readings']['ranges']
w(f'- Ranges over the {R["n_combinations"]} σ_tot × q combinations, τ_g = {R["tau_g_mult"]}, r_e = {R["r_e"]} (`readings.ranges`): n80 for the fraction-only intercept {R["n80_H1_intercept_over_sigma_tot_q"][0]}–{R["n80_H1_intercept_over_sigma_tot_q"][1]}; n80 for the relaxation-only slope {R["n80_H0_slope_over_sigma_tot_q"][0]}–{R["n80_H0_slope_over_sigma_tot_q"][1]}; intercept rejection rate under relaxation alone at n80(H1) {R["H0_intercept_rejection_rate_at_n80_H1_over_sigma_tot_q"][0]:.3f}–{R["H0_intercept_rejection_rate_at_n80_H1_over_sigma_tot_q"][1]:.3f}.')
key = 'sigma_tot=0.25|q=0.5|tau_g_mult=0.0|r_e=0.0'; ng = B2['grid']['n']
c0 = B2['analytic']['fitted_R']['H0-P7']['72_102']['combos'][key]
w(f'- Rate at which the zero-TE intercept test rejects zero under relaxation alone (H0-P7, fitted means, 72/102, primary combination; `analytic.fitted_R["H0-P7"]["72_102"].combos[...].power_intercept`) by n = {ng}: ' + ', '.join(f'{x:.3f}' for x in c0['power_intercept']) +
  f'. First n above 0.10: {c0["n_first_exceeding_0.10_intercept"]}; above 0.50: {c0["n_first_exceeding_0.50_intercept"]}; 0.80 at n = {c0["n80_intercept_exact"]}. In the signal model the rate is 0.05 at every n (`analytic.signal_model`).')
for des in ('72_102', '72_132', '72_102_132'):
    a1 = B2['analytic']['fitted_R']['H1'][des]['combos'][key]; a0 = B2['analytic']['fitted_R']['H0-P7'][des]['combos'][key]
    w(f'- Design {des} (primary combination): n80 fraction-only intercept {a1["n80_intercept_exact"]}; n80 relaxation-only slope {a0["n80_slope_exact"]}; relaxation-only intercept "detected" at 80 % from n = {a0["n80_intercept_exact"]}; mean fitted intercept under relaxation alone {f(B2["analytic"]["fitted_R"]["H0-P7"][des]["mean_intercept"])}.')
s = B2['separation']['fitted_R'][f'72_102|{key}']
w(f'- Separation (`separation.fitted_R["72_102|…"]`): fitted intercepts under relaxation alone and fraction alone differ by {f(s["delta_mean_intercept"])}; n {s["n_separation"]} for separation (half-width {s["half_width_at_n"]:.3f}).')
cs = B2['controls']
w(f'- B2 controls: ' + ', '.join(f'{k} {v.get("pass", v.get("caught"))}' for k, v in cs.items() if isinstance(v, dict)) + '.\n')
w('## 6. Notes\n')
w('- Fitted means come from healthy voxel states (NDI about 0.6) with lesion-sized relaxation imposed; lesion NDI is about 0.30 (B2 qualifier).')
w('- The fixed readings use pair 72/102, which has the smallest bias of the three pairs in arms R, N and F (in Q-d the largest); the other pairs are larger in those arms (Section 2).')
w('- Logit-first is not a remedy (Section 3); its rule sits near the 0.25 threshold and depends on the clip constants (clip counts in `set_clip_counts_n_clip_low_n_clip_high_n_D`).')
open(f'{F}/RESULTS_B.md', 'w', encoding='utf-8').write('\n'.join(out) + '\n'); print('ok', len(out))
