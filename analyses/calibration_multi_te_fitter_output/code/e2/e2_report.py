"""RESULTS_E2.md from e2_results.json and e2_controls.json (sealed/ in the sealed run; out/ with --final), out/runtime.json, out/pilot.json,
out/e2_controls_A2stop.json (copy only; no computation beyond selecting fields, counting and rounding for print).
Tables give the path template in the header; the row key fills the template.
"""
from __future__ import annotations

import json
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import e2_lib as L  # noqa: E402


def f3(v):
    return "—" if v is None or (isinstance(v, float) and v != v) else f"{v:.3f}"


def main(quiet: bool = False, final: bool = False):
    base = L.OUT if final else L.SEALED                                # E2-A5: sealed run; --final after the owner's decision
    rp, cp = ("out" if final else "sealed") + "/e2_results.json", ("out" if final else "sealed") + "/e2_controls.json"
    R = json.loads((base / "e2_results.json").read_text())
    C = json.loads((base / "e2_controls.json").read_text())
    A2p = L.OUT / "e2_controls_A2stop.json"
    A2 = json.loads(A2p.read_text()) if A2p.exists() else None
    rt = json.loads((L.OUT / "runtime.json").read_text())
    pl = json.loads((L.OUT / "pilot.json").read_text())
    c, man, cl = R["cells"], R["manuscript"], R["classes"]
    dm = C.get("D2_m", {})
    clip = (dict(n_odi_clipped=dm["n_odi_clipped_kappa_tan"], n_domain_vox=dm["n_domain_vox_sub01_te72"])
            if "n_odi_clipped_kappa_tan" in dm else None)
    o = []
    w = o.append
    w("# RESULTS — E2 (PLAN.md Section 3; exploratory, fixed before computation)\n")
    a5 = ("E2-A5 (D2-dir tolerance 1°, adopted by the owner's decision of 2026-12-11 21:51:06 KST; Section 0). " if final
          else "E2-A5 (PROVISIONAL: D2-dir tolerance 1°; run sealed). ")
    w(f"Plan sha256 `{R['meta']['plan_sha256']}` (results: meta.plan_sha256). Amendments: AMENDMENTS.md E2-A1, E2-A2 (with addendum), E2-A3 (disk rule during the run), "
      "E2-A4 (mutation (iii) clip; stops on non-finite signals and dead workers), " + a5
      + f"Every number below is copied from the named field; `results:` = {rp}, `controls:` = {cp}. "
      "In tables the header gives the path template and the row key fills it. Bounds were applied to unrounded values; numbers here are rounded to three decimals for print.\n")
    w("Qualifiers (PLAN 3.10): three healthy participants, one scheme (b 700 and 2000 s/mm²), denoised data; the split uses each voxel's fitted model; the residual is kept at its baseline level.\n")
    if A2 is not None:
        b2 = A2["D2"]["by"]
        n_fail = sum(v["angle_med"] > A2["D2"]["tol_angle_deg"] for v in b2.values())
        w("## 0. D2-dir history (AMENDMENTS.md E2-A2, E2-A4, E2-A5)\n")
        w(f"- Under E2-A2 the D2-dir tolerance was {A2['D2']['tol_angle_deg']}° (out/e2_controls_A2stop.json: D2.tol_angle_deg). In the run started 2026-12-11 21:08:43 KST, "
          f"D2-dir exceeded it in {n_fail} of {len(b2)} cases, ROI medians {min(v['angle_med'] for v in b2.values()):.4f}–{max(v['angle_med'] for v in b2.values()):.4f}° "
          f"(D2.by.*.angle_med; native medians over D {min(v['angle_native_median'] for v in b2.values()):.4f}–{max(v['angle_native_median'] for v in b2.values()):.4f}°, "
          f"D2.by.*.angle_native_median), while the NDI statistic and D2-odi passed (D2.by.*.median_abs_dx, odi_med). Under E2-A2 the E2 run therefore stops: "
          f"stop_reason «{A2['stop_reason']}» (out/e2_controls_A2stop.json: stop_reason). No arm value and no value of F, G, I or M2 existed.")
        w(f"- E2-A5 (AMENDMENTS.md, 2026-12-11 21:36:27 KST) set the D2-dir tolerance to {C['D2']['tol_angle_deg']}° (controls: D2.tol_angle_deg) after the D2-dir values above were "
          "seen and before any arm value existed; the rerun was sealed. Owner decision 2026-12-11 21:51:06 KST: approved (나); status changed from PROVISIONAL to adopted "
          "(AMENDMENTS.md, under E2-A5). The results below are those of the sealed rerun, opened after that decision.\n")
    w("## 1. Reading (PLAN 3.10, fixed words)\n")
    w(f"- Reading: {R['reading']} (results: reading)")
    for k in ("diffuse", "lesion"):
        v = cl[k]
        w(f"- {k}: category ({v['category']}) (results: classes.{k}.category); X–Y = {v['X_print']}–{v['Y_print']} "
          f"(results: classes.{k}.X_print, Y_print; unrounded {f3(v['X'])}–{f3(v['Y'])}, classes.{k}.X, Y); "
          f"above: {v['cells_above'] or 'none'}; below: {v['cells_below'] or 'none'}; opposite: {v['cells_opposite'] or 'none'} (results: classes.{k}.cells_*)")
        w(f"  - clause: «{v['clause']}» (results: classes.{k}.clause)")
    p = R["pooled"]
    w(f"- All 12 primary cells (reported only with the class readings): {p['X_print']}–{p['Y_print']} (results: pooled.X_print, Y_print)")
    for te, xy in R["by_te"].items():
        w(f"- {te} (6 cells; reported, not read): {f3(xy[0])}–{f3(xy[1])} (results: by_te.{te})")
    a = R["attribution_rule"]
    w(f"- Attribution rule: holds = {a['holds']} (results: attribution_rule.holds); cells with |ρ̄ − ρ̄^fit_F| > 0.05: {a['n_cells_differ']} of 12 "
      f"(results: attribution_rule.n_cells_differ); ρ̄^fit_F per cell in results: attribution_rule.rho_fit_F. "
      + ("The sentence on Proposition 2 is used." if a["holds"] else "Only the values are given."))
    if R.get("dropped_named"):
        w(f"- Cells with > 1 % ROI voxels not fitted: {R['dropped_named']} (results: dropped_named)")
    w("\n## 2. Controls (PLAN 3.9; E2-A2)\n")
    w("| Control | Pass | Values (field) |\n|---|---|---|")
    w(f"| M1 | {C['M1']['pass']} | {sum(x['ok'] for x in C['M1']['cases'])}/{len(C['M1']['cases'])} cases (controls: M1.cases) |")
    w(f"| K | {C['K']['pass']} | P5 {C['K']['values']['P5']:.4f}, P6 {C['K']['values']['P6']:.4f}, P7 {C['K']['values']['P7']:.4f} (controls: K.values) |")
    if "B0" in C:
        mm = max(v["max_abs_map_diff"] for v in C["B0"]["by"].values())
        mu = max(v["max_abs_unit_ndi_diff"] for v in C["B0"]["by"].values())
        w(f"| B0 | {C['B0']['pass']} | max map diff {mm:.2e}, max unit NDI diff {mu:.2e} over 9 cases (controls: B0.by.*) |")
    if "Z" in C:
        w(f"| Z | {C['Z']['pass']} | max abs Δx_u {C['Z']['max_abs_dx_unit']:.2e}; voxel max abs ΔNDI {C['Z']['max_abs_dndi_voxel']:.2e} (controls: Z.max_abs_dx_unit, Z.max_abs_dndi_voxel) |")
    if "D2" in C:
        by = C["D2"]["by"]
        w(f"| D2 | {C['D2']['pass']} | NDI stat max {max(v['median_abs_dx'] for v in by.values()):.4f} (tol 0.10); D2-dir max {max(v['angle_med'] for v in by.values()):.4f}° "
          f"(tol {C['D2']['tol_angle_deg']}°); D2-odi max {max(v['odi_med'] for v in by.values()):.4f} (tol {C['D2']['tol_odi']}) (controls: D2.by.*) |")
    if "D2_m" in C:
        m = C["D2_m"]["mutations"]
        w(f"| D2-m | {C['D2_m']['caught']} | dPar units {m['dpar_units']['median_abs_dx']:.3f}; rot90 {m['rot90']['angle_med']:.2f}°; κ via tan {m['kappa_tan']['odi_med']:.3f} "
          f"(controls: D2_m.mutations.*)"
          + (f"; κ-via-tan voxels with ODI > 0.99 clipped: {clip['n_odi_clipped']} of {clip['n_domain_vox']} (controls: D2_m.n_odi_clipped_kappa_tan, n_domain_vox_sub01_te72)" if clip else "") + " |")
    if "F" in C:
        fv = [v["rho_fit_bar"] for v in C["F"]["cells"].values()]
        w(f"| F | {C['F']['pass']} | ρ̄^fit_F {min(fv):.3f}–{max(fv):.3f} over 12 cells (controls: F.cells.*.rho_fit_bar) |")
    if "G" in C:
        w(f"| G | {C['G']['pass']} | mean Δx_u {min(C['G']['by'].values()):.3f}–{max(C['G']['by'].values()):.3f} (≥ 0.04) (controls: G.by) |")
    if "I" in C:
        w(f"| I | {C['I']['pass']} | max mean abs Δx {max(v['mean_abs_dx'] for v in C['I']['by'].values()):.4f} (≤ 0.03); "
          f"max mean abs ΔFWF − pred {max(v['mean_abs_dfwf_minus_pred'] for v in C['I']['by'].values()):.4f} (≤ 0.01) (controls: I.by) |")
    if "M2" in C:
        w(f"| M2 | {C['M2']['caught']} | " + "; ".join(f"{k} {v['rho_bar']:.3f}" for k, v in C["M2"]["cells"].items()) + " (≤ −0.50) (controls: M2.cells) |")
    w(f"\nAll controls passed: {C['all_pass']} (controls: all_pass); stop reason: {C['stop_reason']} (controls: stop_reason).\n")
    w("Descriptive relative residual median of the D2 cases (controls: D2.by.*.rel_resid_median): "
      + ", ".join(f"{k} {v['rel_resid_median']:.3f}" for k, v in C["D2"]["by"].items()) + ".\n")
    w("## 3. Manuscript sentences (PLAN 3.11, slots filled from fields)\n")
    s2 = man["section2"]
    w("(a) Section 2 (results: manuscript.section2.*):\n")
    w(f"> \"In a fitter-level calibration on the fitted NODDI signals of white-matter voxels of a healthy multi-TE series, with the T2 changes of Sections 2.2 and 4.1 "
      f"imposed and each voxel's fit residual kept, the ROI-averaged fitted shift of logit NDI was {s2['X_d']}–{s2['Y_d']} times the shift predicted by Eq. (4) for diffuse changes "
      f"({s2['clause_d']}) and {s2['X_l']}–{s2['Y_l']} times for lesion-sized changes ({s2['clause_l']}) (TE 72 and 102 ms; Supplementary Section S2.7).\"")
    if s2["attribution"]:
        w(f"> \"With the extra-neurite diffusivity following the apparent fraction the ratio was {s2['X_F']}–{s2['Y_F']}, so the departure comes mainly from the tie of that diffusivity to the fitted fraction (Proposition 2).\"")
    if R["controls_failed"]:
        w(f"\n(Controls failed: {R['controls_failed']} — results: controls_failed; the fixed reading is «The calibration controls failed (…); no reading is given.»)")
    s5 = man["section5_2"]
    w("\n(b)–(c) Section 5.2 (results: manuscript.section5_2.*):\n")
    w(f"- a_R–b_R = {f3(s5['a_R'])}–{f3(s5['b_R'])}; a_Q–b_Q = {f3(s5['a_Q'])}–{f3(s5['b_Q'])}; v_R = 1.22 × ρ̄_R(P6, TE 72) = {f3(s5['v_R'])}; v_Q = 1.22 × ρ̄_Q-d(P6, TE 72) = {f3(s5['v_Q'])}.")
    w(f"> \"In a calibration on the fitted signals of healthy multi-TE voxels (Supplementary Section S2.7), lesion-sized relaxation changes gave a ROI-averaged fitted shift of "
      f"{f3(s5['a_R'])}–{f3(s5['b_R'])} times the shift predicted by Eq. (4) with the noise floor held at its baseline level and {f3(s5['a_Q'])}–{f3(s5['b_Q'])} times with a noise floor "
      f"that followed the change at the measured noise level, against the −1.64 that relaxation-only lesions reached at a single-channel SNR of 6; {s5['clause_R']}; {s5['clause_Q']}.\"")
    op = man["s2_7_opening"]
    w("\n(d) S2.7 opening (PLAN 6; results: manuscript.s2_7_opening.*):\n")
    w(f"> \"Without the residual the ratio was {f3(op['N'][0])}–{f3(op['N'][1])}, with a noise floor that followed the change it was {f3(op['Q-d'][0])}–{f3(op['Q-d'][1])}, "
      f"with the extra-neurite diffusivity following the apparent fraction {f3(op['F'][0])}–{f3(op['F'][1])}, and averaging within ROIs contributed a factor of {f3(op['alpha'][0])}–{f3(op['alpha'][1])}.\"")
    w(f"\n(Q-30: {f3(op['Q-30'][0])}–{f3(op['Q-30'][1])}; Q-15: {f3(op['Q-15'][0])}–{f3(op['Q-15'][1])}; same object.)\n")
    w("## 4. S2.7a — every cell\n")
    w("Path template: results: cells.<key>.{delta_an, rho_bar, rho_p (min–max), rho_u_p05–rho_u_p95, share_u_in_band, class, mc_halfdiff (Q), share_dropped, n_negative_meas}\n")
    w("| key | Δ_an | ρ̄ | participants | ROI p05–p95 | share in band | class | MC ½-diff | dropped | neg. meas |\n|---|---|---|---|---|---|---|---|---|---|")
    for te in L.TES:
        for g in L.GRID:
            for arm in L.ARMS:
                k = f"{g}|TE{te}|{arm}"
                if k not in c:
                    continue
                v = c[k]
                w(f"| {k} | {f3(v['delta_an'])} | {f3(v['rho_bar'])} | {f3(min(v['rho_p']))}–{f3(max(v['rho_p']))} | {f3(v['rho_u_p05'])}–{f3(v['rho_u_p95'])} | "
                  f"{f3(v['share_u_in_band'])} | {v['class']} | {f3(v.get('mc_halfdiff'))} | {f3(v['share_dropped'])} | {v['n_negative_meas']} |")
    w("\n## 5. S2.7b — decomposition (arm R) and residual tertiles\n")
    w("Path template: results: cells.<key>|R.{rho_fit_bar, alpha_bar, dlogit_fwf_bar, dlogit_fwf_pred_bar, dodi_bar}; controls: F.cells.<key>.rho_fit_bar; results: residual_tertiles.<key>\n")
    w("| key | ρ̄ | ρ̄^fit | ᾱ | ρ̄^fit_F | ρ̄/ρ̄^fit_F | ρ̄_R − ρ̄_N by residual tertile (low, mid, high) | Δlogit FWF (pred) | ΔODI |\n|---|---|---|---|---|---|---|---|---|")
    for te in L.TES:
        for g in L.GRID:
            k = f"{g}|TE{te}"
            v = c[f"{k}|R"]
            fF = C["F"]["cells"].get(k, {}).get("rho_fit_bar") if "F" in C else None
            ratio = (v["rho_bar"] / fF) if fF else None
            t = R["residual_tertiles"][k]
            w(f"| {k} | {f3(v['rho_bar'])} | {f3(v['rho_fit_bar'])} | {f3(v['alpha_bar'])} | {f3(fF)} | {f3(ratio)} | {', '.join(f3(x) for x in t)} | "
              f"{f3(v['dlogit_fwf_bar'])} ({f3(v['dlogit_fwf_pred_bar'])}) | {f3(v['dodi_bar'])} |")
    w("\n(ρ̄/ρ̄^fit_F is the quotient of the two copied fields.)\n")
    w("## 6. S2.7c — participants' expectation (baseline tie, median of the state grid) beside ρ̄_N\n")
    w("Path template: results: expectation_vs_N.<key>.{rho_N_bar, expectation_baseline_tie_median.<sub>}\n")
    w("| key | ρ̄_N | sub-01 | sub-02 | sub-03 |\n|---|---|---|---|---|")
    for k, v in R["expectation_vs_N"].items():
        e = v["expectation_baseline_tie_median"]
        w(f"| {k} | {f3(v['rho_N_bar'])} | {f3(e['sub-01'])} | {f3(e['sub-02'])} | {f3(e['sub-03'])} |")
    e7 = R["s2_7e"]
    w("\n## 7. S2.7e — lesion ranges at fitter output (TE 72 ms; approximate mapping, PLAN 3.11 (d))\n")
    for arm in ("R", "F", "Q-d"):
        w(f"- {arm}: reference A [{f3(e7['refA'][arm][0])}, {f3(e7['refA'][arm][1])}] (results: s2_7e.refA.{arm}); reference B [{f3(e7['refB'][arm][0])}, {f3(e7['refB'][arm][1])}] "
          f"(results: s2_7e.refB.{arm}); H1 −1.124 within B: {e7['h1_within_refB'][arm]['-1.124']}, −1.135 within B: {e7['h1_within_refB'][arm]['-1.135']} (results: s2_7e.h1_within_refB.{arm})")
    w(f"- P7, TE 72, arm R: fitted shift {f3(e7['p7_te72_fitted_shift'])} (results: s2_7e.p7_te72_fitted_shift), ρ̄ {f3(e7['p7_te72_rho_bar'])} (results: s2_7e.p7_te72_rho_bar)")
    w("\n## 8. Decomposition diagnostics (not outcomes; results: decomposition.<sub>|TE<te>.*)\n")
    w("| key | voxels in D | boundary | ‖r‖/‖y‖ median | p95 | ROI median | S0/mean b0 | s_ref | σ Q-d | σ Q-30 | σ Q-15 |\n|---|---|---|---|---|---|---|---|---|---|---|")
    for k, v in R["decomposition"].items():
        sg = v["sigma"]
        w(f"| {k} | {v['n_domain_vox']} | {v['n_boundary_vox']} | {f3(v['rel_resid_median'])} | {f3(v['rel_resid_p95'])} | {f3(v['rel_resid_roi_median'])} | "
          f"{f3(v['s0_over_b0mean_median'])} | {f3(v['s_ref'])} | {f3(sg['Q-d'])} | {f3(sg['Q-30'])} | {f3(sg['Q-15'])} |")
    m = R["meta"]
    w("\n## 9. Run\n")
    w(f"- Wall time {m['wall_s'] / 3600:.2f} h (results: meta.wall_s), started {m['started_utc']}, finished {m['finished_utc']}; peak summed RSS {m['peak_rss_total_mb'] / 1024:.1f} GB "
      f"(results: meta.peak_rss_total_mb); {m['n_processes']} processes × {m['threads_per_process']} threads (results: meta.n_processes, threads_per_process).")
    w(f"- Pilot: extrapolated {pl['estimate']['wall_h_at_5']:.2f} h, {pl['estimate']['mem_extrapolated_gb']:.1f} GB, disk {pl['estimate']['disk_gb']['total_gb']:.1f} GB (out/pilot.json: estimate.*); "
      f"K, B0, Z of the pilot passed: {pl['K']['pass']}, {pl['B0']['pass']}, {pl['Z']['pass']}.")
    w(f"- Disk (E2-A3): minimum free space {rt['min_free_gb']:.1f} GB (out/runtime.json: min_free_gb); gate closed {len(rt['disk_waits'])} times, "
      f"{rt['disk_wait_total_s']:.0f} s in total (out/runtime.json: disk_waits, disk_wait_total_s); waits also in work/disk.log.")
    w(f"- AMICO {m['amico_version']}, FSL {m['fsl_version']}, uv.lock {m['uv_lock_sha256'][:12]}… (results: meta.*).")
    dest = (L.CALIB if final else L.SEALED) / "RESULTS_E2.md"
    dest.write_text("\n".join(o) + "\n", encoding="utf-8")
    if not quiet:
        print("written", dest)


if __name__ == "__main__":
    main(final="--final" in sys.argv)
