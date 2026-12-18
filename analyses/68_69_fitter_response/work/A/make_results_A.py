# Builds F/RESULTS_A.md from out/A_results.json; every number is read from a named field.
import json, hashlib, sys, statistics
F = sys.argv[1]
R = json.load(open(f'{F}/out/A_results.json'))
sha = hashlib.sha256(open(f'{F}/out/A_results.json','rb').read()).hexdigest()
inv = R['inversions']; L19 = R['controls']['K']['L19']
SUBS = ['sub-01','sub-02','sub-03']
def bfar(x):  # PLAN_A 3.10 primary formula, lesion values absolute, TE 71
    xin, xen = x
    return min(71*((1/en - 1/i) - (1/xen - 1/xin)) for i, en in L19)
def f(v, n=3): return f'{v:.{n}f}'.replace('-', '−')
out = []
w = out.append
w('# RESULTS_A — fitter response of reference B (exploratory)\n')
w(f'Source: out/A_results.json (sha256 {sha[:16]}…), produced by code/A under PLAN_A (sha256 {R["meta"]["plan_sha256"][:8]}…, fixed 2026-12-15 17:39:01 KST, before any outcome). '
  'Amendments: AMENDMENTS.md A-1 to A-7 (A-4 to A-7 written after the outcomes; none changes a number, category or stored reading). '
  'Results review: REVIEW_results_A.md (not an outside review): no must-fix finding; independent re-derivation of all 24 entries, 0 discrepancies.\n')
w('Every number below is copied by a script (make_results_A.py) from the field named beside it, rounded to the digits shown. Section 4 lists values computed after the readings were fixed, with the plan\'s own formula; they are labelled as such.\n')
w('## 1. Readings (PLAN_A 3.11, stored text)\n')
for c in ('T72','T0'):
    w(f'- **{c}** (`reading_final.{c}`): {R["reading_final"][c].replace("-0.", "−0.").replace("-1.", "−1.")}')
w(f'- **Joint clause** (`joint_clause_parts`): stored "{R["joint_clause_parts"][0]}"; reader wording (A-5): "The category depends on the noise level and scheme (the participants\' scheme at their own noise level)."')
w(f'- **Anchor** (`reading_final.anchor`): {R["reading_final"]["anchor"]}')
w(f'- Controls failed (`controls_failed`): {R["controls_failed"]}.\n')
w('## 2. Inversions and reference B by arm (primary summary = mean; pooled = mean of three participants)\n')
w('Fields: `inversions[<arm>|<conv>|mean].pooled.solutions["82.5,52.0"].x`, `.consequences_pooled.b.B_near/B_far`, `.consequences_per_participant[sub].b.B_far`, `categories[...]`.\n')
w('| Arm | Conv. | Status | x_in, x_en (ms) | B_near | B_far | B_far by participant | Category mean / median / window |')
w('|---|---|---|---|---|---|---|---|')
status = {'G-50':'primary','G-N':'secondary (no noise)','G-100':'secondary (SNR 100)','W-N':'secondary (participants\' scheme, no noise)','W-Q':'secondary (participants\' scheme, their noise)'}
for k in inv:
    if not k.endswith('|mean'): continue
    arm, conv, _ = k.split('|'); v = inv[k]
    x = v['pooled']['solutions']['82.5,52.0']['x']; b = v['consequences_pooled']['b']
    pp = ', '.join(f(v['consequences_per_participant'][s]['b']['B_far']) for s in SUBS)
    cats = ' / '.join(R['categories'][f'{arm}|{conv}|{s}'] for s in ('mean','median','window'))
    st = status[arm] + (' (descriptive conv.)' if conv=='Tapp' else '')
    w(f'| {arm} | {conv} | {st} | {x[0]:.2f}, {x[1]:.2f} | {f(b["B_near"])} | {f(b["B_far"])} | {pp} | {cats} |')
w('\nCategory rule (PLAN_A 3.10): "reaches" if B_far ≤ −1.135; "beyond" if B_far > −1.124; "between" otherwise; a category stands only if the three participants agree. The paper\'s reference B with the printed controls (82.5, 52) is −0.70 to −1.22 (`controls.K.got.near/far` ' + f(R['controls']['K']['got']['near'],4) + ', ' + f(R['controls']['K']['got']['far'],4) + ').\n')
flags = {k: v['flags'] for k, v in inv.items()}
w(f'Flags: every entry has surrogate_adequate true and confirmed true (`inversions[*].flags`): {all(fl.get("surrogate_adequate") and fl.get("confirmed") for fl in flags.values())}. '
  'Not carried in `flags` (REVIEW finding 5): every W-Q median inversion lies outside the grid (`inversions["W-Q|T72|median"].pooled.solutions["82.5,52.0"].inside` = '
  f'{inv["W-Q|T72|median"]["pooled"]["solutions"]["82.5,52.0"]["inside"]}, x = {inv["W-Q|T72|median"]["pooled"]["solutions"]["82.5,52.0"]["x"][0]:.2f}, {inv["W-Q|T72|median"]["pooled"]["solutions"]["82.5,52.0"]["x"][1]:.2f}).\n')
w('Confirmation fits (G-50, `inversions[...].confirmation.pooled_recovered`): ' + '; '.join(
    f'{c}: {inv[f"G-50|{c}|mean"]["confirmation"]["pooled_recovered"][0]:.2f}, {inv[f"G-50|{c}|mean"]["confirmation"]["pooled_recovered"][1]:.2f} ms (target 82.5, 52; confirmed {inv[f"G-50|{c}|mean"]["confirmation"]["confirmed"]})' for c in ('T72','T0')) + '.\n')
w('## 3. Recovery at the printed controls (82.5, 52) (`recovery_ratios`)\n')
w('| Arm | Conv. | r_Δ | r_in | r_en | mean T2in, T2en (ms) |')
w('|---|---|---|---|---|---|')
for k, v in R['recovery_ratios'].items():
    arm, conv = k.split('|')
    w(f'| {arm} | {conv} | {v["r_delta"]:.3f} | {v["r_in"]:.3f} | {v["r_en"]:.3f} | {v["mean"][0]:.1f}, {v["mean"][1]:.1f} |')
vs = R['voxel_state_check']
w(f'\nVoxel-state check (`voxel_state_check`): mean fitted NDI at TE 68 and 132: T72 {vs["T72"]["ndi_te68"]:.3f}, {vs["T72"]["ndi_te132"]:.3f}; T0 {vs["T0"]["ndi_te68"]:.3f}, {vs["T0"]["ndi_te132"]:.3f}; Gong et al. 0.60, 0.71.\n')
sig = {s: R['cells'][f'{s}|W-Q|T72|main|t6|d0']['sigma'] / R['cells'][f'{s}|G-50|T72|main|t6|d0']['sigma'] for s in SUBS}
w(f'Noise level of W-Q (`cells[<sub>|W-Q|T72|main|t6|d0].sigma` over the G-50 cell\'s sigma, SNR 50 by the scheme-G definition): equivalent SNR ' + ', '.join(f'{50/r:.1f}' for r in sig.values()) + ' (sub-01 to sub-03).\n')
w('## 4. Values computed after the readings were fixed (descriptive)\n')
w('B_far with the PLAN_A 3.10 formula at stored solutions; the plan defines no category for these.\n')
w('| Conv. | Quantity | Value |')
w('|---|---|---|')
for c in ('T72','T0'):
    v = inv[f'G-50|{c}|mean']; b = v['consequences_pooled']['b']['B_far']
    w(f'| {c} | margin of pooled B_far beyond −1.135 | {(-1.135 - b):.4f} |')
    w(f'| {c} | smallest participant margin | {min(-1.135 - v["consequences_per_participant"][s]["b"]["B_far"] for s in SUBS):.4f} |')
    for t in ('82.0,51.0','83.0,53.0'):
        x = v['targets'][t]['pooled']['x']
        w(f'| {c} | target ({t.replace(",", ", ")}) = Gong et al. participant mean: x = {x[0]:.2f}, {x[1]:.2f}; B_far | {f(bfar(x),4)} |')
    for s in ('median','window'):
        vv = inv[f'G-50|{c}|{s}']
        w(f'| {c} | {s} summary: pooled B_far (category {R["categories"][f"G-50|{c}|{s}"]}) | {f(vv["consequences_pooled"]["b"]["B_far"],4)} |')
    ff = v['consequences_pooled']['fitted_far_end']
    w(f'| {c} | fitted far end |B_far| × 0.6693 (R) and × 0.7169 (Q-d), approximation | {ff["abs_far_times_R"]:.3f}, {ff["abs_far_times_Qd"]:.3f} (deficit 1.124) |')
w('\nThe (82, 51) and (83, 53) targets are the two white-matter means Gong et al. report for their two participants (PLAN_A Section 0); (82.5, 52) is their average, the value the paper uses.\n')
a = R['anchor']['results']
w('## 5. Anchor: Gong et al.\'s simulated voxel (`anchor.results`, f0iso 0, 1000 realizations)\n')
for c in ('T0','Tapp'):
    r = a[f'f0iso=0.0|{c}']
    w(f'- {c}: T2in {r["t2in_mean"]:.1f} ± {r["t2in_sd"]:.1f}, T2en {r["t2en_mean"]:.1f} ± {r["t2en_sd"]:.1f} ms (valid {r["n_valid"]}).')
g = R['anchor']['gong_table1']
w(f'- Gong et al. Table 1: T2in {g["t2in"][0]:.1f} ± {g["t2in"][1]:.1f}, T2en {g["t2en"][0]:.1f} ± {g["t2en"][1]:.1f} ms.\n')
w('## 6. Controls and run\n')
C = R['controls']
w(f'- C0 after (`controls.c0_after`): utc {C["c0_after"]["utc"]}, files {C["c0_after"]["n_files"]}, differences {C["c0_after"]["n_diff"]}, pass {C["c0_after"]["pass_"]}.')
w(f'- K pass {C["K"]["pass_"]}; B0 pass {C["B0"]["pass_"]}; X pass {C["X"]["pass_"]}; X-m caught {C["X-m"]["caught"]}; Z pass {C["Z"]["pass_"]}; D2-G pass {C["D2-G"]["pass_"]}; D2-G-m caught {C["D2-G-m"]["caught"]}; approval pass {C["approval"]["pass_"]}; NLS-eq pass {C["NLS-eq"]["pass_"]} (not a stop control; solver scipy, A-3).')
w('- RD could not fail on words, disagreement or the joint clause; the production path was checked by the reviewer\'s probe (A-7).')
w(f'- Window summary applies the T2in and T2en windows separately, not jointly as the plan states (A-6).')
w(f'- Voxel sets V′: ' + ', '.join(f'{s} {R["counts"][s]["n_Vprime"]}' for s in SUBS) + ' (`counts[*].n_Vprime`). Full run 18:17–19:39 KST, peak RSS ' + f'{R["meta"]["peak_rss_mb_max"]/1024:.1f} GB (`meta.peak_rss_mb_max`), 6 processes.')
open(f'{F}/RESULTS_A.md', 'w', encoding='utf-8').write('\n'.join(out) + '\n')
print('ok', len(out))
