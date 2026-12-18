"""analyze — algebra, ROI contrasts, checks and the reading rule -> <outdir>/results.json + <outdir>/tables.md (PLAN.md 6-8).
    python -I -B analyze.py <outdir> [--gate]
--gate: noise-free arm only; evaluates C1, C2, C3 (+ failing controls), writes <outdir>/gate.json, exit 0 if all pass else 3.
"""
from __future__ import annotations

import json
import math
import os
import pathlib
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402

import lesion_lib as L  # noqa: E402

NOISY = ("R12", "R6", "R4", "G6")
LES = [g for g in L.GROUPS if g != "A"]
C3_FACTOR = 1.5


def load(out, arm):
    p = out / f"arm_{arm}.npz"
    if not p.exists():
        return None
    V = np.load(p)
    return {k: V[k].astype(np.float64) for k in V.files}


def lg(x):
    return float(L.logit(x))


# ---- algebra (O2, O6 apparent FISO; C1) ---------------------------------------------------------------
def algebra():
    R, cons = {}, 0.0
    for g in list(L.GROUPS) + list(L.NF_EXTRA):
        R[g] = {}
        for nu0 in L.NU_LEVELS:
            p = L.params(g, nu0)
            cons = max(cons, abs(float(L.expit(L.eq4_logit(p))) - L.nu_app(p)))
        for cell in L.CELLS:
            ix = L.cell_idx(cell)
            pa = [L.params("A", L.TYPES[i][0]) for i in ix]
            pb = [L.params(g, L.TYPES[i][0]) for i in ix]
            eqv = [L.eq4_logit(b) - L.eq4_logit(a) for a, b in zip(pa, pb)]
            nua, nub = np.mean([L.nu_app(a) for a in pa]), np.mean([L.nu_app(b) for b in pb])
            fa, fb = np.mean([L.fiso_app(a) for a in pa]), np.mean([L.fiso_app(b) for b in pb])
            R[g][cell] = dict(eq4_voxel=float(np.mean(eqv)), eq4_voxel_spread=float(max(eqv) - min(eqv)),
                              eq4_roi=lg(nub) - lg(nua), apparent_dlogit_fiso=lg(fb) - lg(fa),
                              nu_app_nawm=float(nua), nu_app_lesion=float(nub))
    return R, cons


# ---- fitted contrasts (O1, O3, O6, O7) --------------------------------------------------------------------
def contrasts(V, ALG, groups):
    out = {}
    for g in groups:
        if f"{g}__ndi" not in V:
            continue
        paired = g != "L0"
        out[g] = {}
        for cell in L.CELLS:
            c = L.roi_contrast(V["A__ndi"], V[f"{g}__ndi"], cell, paired)
            f = L.roi_contrast(V["A__fwf"], V[f"{g}__fwf"], cell, paired)
            o = L.roi_contrast(V["A__odi"], V[f"{g}__odi"], cell, paired, logit_scale=False)
            e = ALG[g][cell]["eq4_voxel"]
            has = abs(e) > 1e-12
            out[g][cell] = dict(dlogit_ndi=c["est"], mcse=c["mcse"], eq4_voxel=e, eq4_roi=ALG[g][cell]["eq4_roi"],
                                ratio_eq4=(c["est"] / e if has else None), mcse_ratio=(c["mcse"] / abs(e) if has else None),
                                ndi_roi_nawm=c["mA"], ndi_roi_lesion=c["mB"],
                                dlogit_fiso=f["est"], mcse_fiso=f["mcse"], fwf_roi_nawm=f["mA"], fwf_roi_lesion=f["mB"],
                                apparent_dlogit_fiso=ALG[g][cell]["apparent_dlogit_fiso"],
                                dodi=o["est"], mcse_odi=o["mcse"], odi_roi_nawm=o["mA"], odi_roi_lesion=o["mB"],
                                n_per_type=c["n_per_type"])
    return out


def c3_ok(dl, eq4):
    r = dl / eq4
    return bool(1 / C3_FACTOR <= r <= C3_FACTOR), r


def gate_checks(V_nf, ALG, F_nf, cons):
    ck = {}
    # C1
    tgt = {"L1": -0.70, "L2": -1.22}
    items = {g: dict(eq4=ALG[g]["pooled"]["eq4_voxel"], brief=v, ok=bool(abs(ALG[g]["pooled"]["eq4_voxel"] - v) <= 0.005)) for g, v in tgt.items()}
    unl = -L.TE / L.T2_EN
    items["unlimited_-TE/52"] = dict(eq4=unl, brief=-1.37, ok=bool(abs(unl - (-1.37)) <= 0.005))
    l6 = max(abs(ALG["L6"][c]["eq4_voxel"] - L.CORE) for c in L.CELLS)
    l3b = max(abs(ALG["L3b"][c]["apparent_dlogit_fiso"] - L.FISO_ADNI) for c in ("nu0.46", "nu0.6"))
    spread = max(ALG[g][c]["eq4_voxel_spread"] for g in ALG for c in L.CELLS)
    ck["C1_algebra"] = dict(eq3_eq4_max_abs_diff=cons, brief_numbers=items, L6_eq4_max_abs_dev=l6, L3b_fiso_max_abs_dev=l3b,
                            eq4_voxel_spread_within_cells=spread,
                            passed=bool(cons <= 1e-12 and all(v["ok"] for v in items.values()) and l6 <= 1e-9 and l3b <= 1e-9))
    # C2
    nd, fw = V_nf["EQ__ndi"][:, 0], V_nf["EQ__fwf"][:, 0]
    nu_true = np.array([t[0] for t in L.TYPES])
    f_app = np.array([L.fiso_app(L.params("EQ", t[0])) for t in L.TYPES])
    ck["C2_pipeline_EQ"] = dict(max_abs_ndi_minus_nu=float(np.abs(nd - nu_true).max()), max_abs_fwf_minus_fapp=float(np.abs(fw - f_app).max()),
                                ndi_by_type=nd.tolist(), fwf_by_type=fw.tolist(), f_app=float(f_app[0]), tol=0.05,
                                passed=bool(np.abs(nd - nu_true).max() <= 0.05 and np.abs(fw - f_app).max() <= 0.05))
    # C3 + failing controls
    it = {}
    for g in ("L1", "L2"):
        for cell in L.CELLS:
            ok, r = c3_ok(F_nf[g][cell]["dlogit_ndi"], ALG[g][cell]["eq4_voxel"])
            it[f"{g}|{cell}"] = dict(ratio=r, ok=ok)
    ctrl = {}
    for cell in L.CELLS:
        sw = L.roi_contrast(V_nf["L2__ndi"], V_nf["A__ndi"], cell, True)["est"]      # swapped groups
        ok_sw, r_sw = c3_ok(sw, ALG["L2"][cell]["eq4_voxel"])
        nul = L.roi_contrast(V_nf["A__ndi"], V_nf["L0__ndi"], cell, True)["est"]     # null contrast
        ok_n, r_n = c3_ok(nul, ALG["L2"][cell]["eq4_voxel"])
        ctrl[cell] = dict(swapped_ratio=r_sw, swapped_detected=not ok_sw, null_ratio=r_n, null_detected=not ok_n)
    ck["C3_eq4_gate"] = dict(factor=C3_FACTOR, items=it, passed=all(v["ok"] for v in it.values()),
                             failing_controls=ctrl, controls_detected=all(v["swapped_detected"] and v["null_detected"] for v in ctrl.values()))
    return ck


def main():
    out = pathlib.Path(sys.argv[1])
    gate = "--gate" in sys.argv
    ALG, cons = algebra()
    V = {"nf": load(out, "nf")}
    F = {"nf": contrasts(V["nf"], ALG, LES + list(L.NF_EXTRA))}
    ck = gate_checks(V["nf"], ALG, F["nf"], cons)
    if gate:
        g = dict(algebra=ALG, fitted_nf=F["nf"], checks=ck)
        json.dump(g, open(out / "gate.json", "w"), indent=1)
        okall = ck["C1_algebra"]["passed"] and ck["C2_pipeline_EQ"]["passed"] and ck["C3_eq4_gate"]["passed"] and ck["C3_eq4_gate"]["controls_detected"]
        print(json.dumps({k: v["passed"] for k, v in ck.items()} | {"C3_controls_detected": ck["C3_eq4_gate"]["controls_detected"]}))
        sys.exit(0 if okall else 3)

    for a in NOISY:
        V[a] = load(out, a)
        F[a] = contrasts(V[a], ALG, LES)
    # O4 noise part
    for a in NOISY:
        for g in F[a]:
            for cell in L.CELLS:
                F[a][g][cell]["noise_part"] = F[a][g][cell]["dlogit_ndi"] - F["nf"][g][cell]["dlogit_ndi"]
    # O5 decomposition (R6 - G6 paired across arms; G6 - nf)
    D = {}
    for g in LES:
        D[g] = {}
        for cell in L.CELLS:
            d = L.roi_diff_of_contrasts(V["R6"]["A__ndi"], V["R6"][f"{g}__ndi"], V["G6"]["A__ndi"], V["G6"][f"{g}__ndi"], cell)
            D[g][cell] = dict(rician_floor_part=d["est"], mcse=d["mcse"],
                              other_noise_part=F["G6"][g][cell]["dlogit_ndi"] - F["nf"][g][cell]["dlogit_ndi"],
                              mcse_other=F["G6"][g][cell]["mcse"])
    # ---- checks ----
    gen = json.load(open(out / "check_generator.json"))
    ck["C0_generator_identity"] = gen["C0_identity"]
    c4 = {}
    for cell in L.CELLS:
        c4[f"nf|{cell}"] = dict(dlogit=F["nf"]["L0"][cell]["dlogit_ndi"], ok=bool(abs(F["nf"]["L0"][cell]["dlogit_ndi"]) <= 1e-12))
    for a in NOISY:
        for cell in L.CELLS:
            x = F[a]["L0"][cell]
            z = x["dlogit_ndi"] / x["mcse"]
            c4[f"{a}|{cell}"] = dict(dlogit=x["dlogit_ndi"], mcse=x["mcse"], z=z, ok=bool(abs(z) <= 3.0))
    c4_r6 = all(v["ok"] for k, v in c4.items() if k.startswith("R6|") or k.startswith("nf|"))
    ck["C4_null"] = dict(items=c4, max_abs_z=max(abs(v["z"]) for v in c4.values() if "z" in v), passed=all(v["ok"] for v in c4.values()), passed_R6=c4_r6)
    mc = {f"{a}|{g}|{cell}": F[a][g][cell]["mcse"] for a in ("R6", "R12") for g in LES for cell in L.CELLS}
    worst = max(mc, key=mc.get)
    ck["C5_precision"] = dict(max_mcse=mc[worst], where=worst, threshold=0.01, flagged=[k for k, v in mc.items() if v > 0.01],
                              passed=bool(mc[worst] <= 0.01))
    planted = [
        ("one cell -1.50", [dict(dlogit=-1.50, mcse=0.005), dict(dlogit=-1.0, mcse=0.005)], "A"),
        ("all -1.30", [dict(dlogit=-1.30, mcse=0.005)] * 4, "B"),
        ("boundary -1.41 mcse 0.01", [dict(dlogit=-1.43 + 2 * 0.01, mcse=0.01)], "A"),
        ("-1.409 mcse 0.0005", [dict(dlogit=-1.409, mcse=0.0005)], "B"),
        ("swapped groups R6 pooled", [dict(dlogit=L.roi_contrast(V["R6"]["L2__ndi"], V["R6"]["A__ndi"], "pooled", True)["est"],
                                           mcse=F["R6"]["L2"]["pooled"]["mcse"])], "B"),
    ]
    c6 = {name: dict(got=L.reading_rule(cells)[0], expected=exp, ok=L.reading_rule(cells)[0] == exp) for name, cells, exp in planted}
    c6["swapped groups R6 pooled"]["input"] = planted[-1][1][0]["dlogit"]
    ck["C6_rule_logic"] = dict(items=c6, passed=all(v["ok"] for v in c6.values()))
    c7 = {a: dict(L6=F[a]["L6"]["pooled"]["dlogit_ndi"], L2=F[a]["L2"]["pooled"]["dlogit_ndi"],
                  ok=bool(F[a]["L6"]["pooled"]["dlogit_ndi"] < F[a]["L2"]["pooled"]["dlogit_ndi"])) for a in ("nf", "R6")}
    ck["C7_positive_control"] = dict(items=c7, passed=all(v["ok"] for v in c7.values()))

    # ---- reading rule (PLAN 7) ----
    cellsF = [dict(scenario=g, cell=c, dlogit=F["R6"][g][c]["dlogit_ndi"], mcse=F["R6"][g][c]["mcse"],
                   eq4_voxel=F["R6"][g][c]["eq4_voxel"], noise_part=F["R6"][g][c]["noise_part"]) for g in L.PRIMARY_RULE for c in L.CELLS]
    sel, hits = L.reading_rule(cellsF)
    blocked = not (ck["C0_generator_identity"]["passed"] and ck["C1_algebra"]["passed"] and ck["C2_pipeline_EQ"]["passed"] and c4_r6)
    closest = min(cellsF, key=lambda c: c["dlogit"])
    closest = {**closest, "margin_to_core": closest["dlogit"] - L.CORE, "margin_in_mcse": (closest["dlogit"] - L.CORE) / closest["mcse"]}
    r15 = {g: F["R6"][g]["pooled"]["dlogit_ndi"] for g in ("L1", "L2", "L3", "L4", "L5")}
    n15 = {g: F["R6"][g]["pooled"]["noise_part"] for g in ("L1", "L2", "L3", "L4", "L5")}
    secondary = {}
    for a in ("nf",) + NOISY:
        for g in ("L1", "L2", "L3", "L3b", "L4", "L5", "L4b", "L5b", "L6"):
            for c in L.CELLS:
                x = F[a][g][c]
                secondary[f"{a}|{g}|{c}"] = dict(dlogit=x["dlogit_ndi"], mcse=x["mcse"],
                                                 reaches=bool(x["dlogit_ndi"] <= L.CORE + 2 * x["mcse"]))
    S = dict(rule="family L2,L3,L4,L5; arm R6; cells pooled, nu0.46, nu0.6; reaches if dlogit <= -1.43 + 2 MCSE",
             rule_outcome=sel, selected=("check_failed" if blocked else sel), blocked_by_checks=blocked,
             hits=hits, primary_min=(min(hits, key=lambda c: c["dlogit"]) if hits else None), closest_primary=closest,
             range_L1_L5=dict(min=min(r15.values()), max=max(r15.values()), argmin=min(r15, key=r15.get), argmax=max(r15, key=r15.get)),
             noise_part_range_L1_L5=dict(min=min(n15.values()), max=max(n15.values())),
             reaches_secondary=secondary,
             secondary_reaching=[k for k, v in secondary.items() if v["reaches"] and "|L6|" not in k],
             all_lesion_value_spanned_R6_pooled=bool(min(r15.values()) <= L.ALL_LES <= max(r15.values())))
    # ---- O8 derived ----
    sh = float(L.logit(L.params("L6", 0.46)["nu"]) - L.logit(0.46))
    O8 = {}
    for a in ("nf",) + NOISY:
        O8[a] = {}
        for c in L.CELLS:
            d2, d6 = F[a]["L2"][c]["dlogit_ndi"], F[a]["L6"][c]["dlogit_ndi"]
            if d6 >= d2:
                O8[a][c] = dict(x=None, note="not computed (L6 not below L2)")
                continue
            x = sh * (L.CORE - d2) / (d6 - d2)
            O8[a][c] = dict(x=x, extrapolated=bool(not (sh - 1e-12 <= x <= 1e-12)), fitted_slope_per_logit_nu=(d6 - d2) / sh)
    metas = {a: json.load(open(out / f"arm_{a}_meta.json")) for a in ("nf",) + NOISY}
    R = dict(status="exploratory, post hoc (defined after the ADNI results were seen)",
             plan_sha256=open(out.parent / "PLAN.sha256").read().split()[0],
             meta=dict(te=L.TE, nu_levels=L.NU_LEVELS, types=L.TYPES, groups=L.GROUPS, cells=L.CELLS, core=L.CORE, seed=L.SEED,
                       arms={a: dict(noise=m["noise"], snr=m["snr"], n_per_type=m["n_per_type"], wall_s=m["wall_s"], peak_rss_mb=m["peak_rss_mb"]) for a, m in metas.items()},
                       params={g: {str(nu0): L.params(g, nu0) for nu0 in L.NU_LEVELS} for g in list(L.GROUPS) + list(L.NF_EXTRA)},
                       ref_b0={str(nu0): L.ref_b0(nu0) for nu0 in L.NU_LEVELS}),
             algebra=ALG, fitted=F, noise_decomposition=D, derived_extra_nu_loss=O8, checks=ck, selection=S)
    json.dump(R, open(out / "results.json", "w"), indent=1)
    write_tables(R, out / "tables.md")
    print(json.dumps(dict(checks={k: v["passed"] for k, v in ck.items()}, C3_controls=ck["C3_eq4_gate"]["controls_detected"],
                          selected=S["selected"], closest=S["closest_primary"]), indent=1))


def write_tables(R, path):
    F, D = R["fitted"], R["noise_decomposition"]
    lines = []
    for cell in L.CELLS:
        lines.append(f"\n### Δlogit NDI, lesion − NAWM, cell `{cell}` (fitted ± MCSE; Eq. 4 = `eq4_voxel`)\n")
        lines.append("| scenario | Eq. 4 | nf | R12 | R6 | R4 | G6 | ratio nf | ratio R12 | ratio R6 | noise part R12 | noise part R6 | noise part R4 | Rician floor R6−G6 |")
        lines.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for g in LES:
            e = F["nf"][g][cell]["eq4_voxel"]
            v = {a: F[a][g][cell] for a in ("nf",) + NOISY}
            def fm(x):
                return f"{x['dlogit_ndi']:+.3f}" + ("" if x["mcse"] == 0 else f" ± {x['mcse']:.3f}")
            def rt(x):
                return "—" if x["ratio_eq4"] is None else f"{x['ratio_eq4']:.2f}"
            lines.append(f"| {g} | {e:+.3f} | {fm(v['nf'])} | {fm(v['R12'])} | {fm(v['R6'])} | {fm(v['R4'])} | {fm(v['G6'])} | {rt(v['nf'])} | {rt(v['R12'])} | {rt(v['R6'])} | "
                         f"{v['R12']['noise_part']:+.3f} | {v['R6']['noise_part']:+.3f} | {v['R4']['noise_part']:+.3f} | {D[g][cell]['rician_floor_part']:+.3f} ± {D[g][cell]['mcse']:.3f} |")
    lines.append("\n### Context, pooled cell: Δlogit FISO (fitted; apparent algebraic) and ΔODI\n")
    lines.append("| scenario | apparent Δlogit FISO | fitted nf | R12 | R6 | R4 | ΔODI nf | ΔODI R6 | NDI ROI NAWM / lesion, nf | NDI ROI NAWM / lesion, R6 |")
    lines.append("|---|---|---|---|---|---|---|---|---|---|")
    def ff(x):
        return "undef. (ROI FWF 0)" if x is None else f"{x:+.3f}"
    for g in LES:
        v = {a: F[a][g]["pooled"] for a in ("nf",) + NOISY}
        lines.append(f"| {g} | {v['nf']['apparent_dlogit_fiso']:+.3f} | {ff(v['nf']['dlogit_fiso'])} | {ff(v['R12']['dlogit_fiso'])} | {ff(v['R6']['dlogit_fiso'])} | {ff(v['R4']['dlogit_fiso'])} | "
                     f"{v['nf']['dodi']:+.3f} | {v['R6']['dodi']:+.3f} | {v['nf']['ndi_roi_nawm']:.3f} / {v['nf']['ndi_roi_lesion']:.3f} | {v['R6']['ndi_roi_nawm']:.3f} / {v['R6']['ndi_roi_lesion']:.3f} |")
    open(path, "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
