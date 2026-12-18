"""E2 outcomes, controls, readings (PLAN 3.7–3.11, Section 5) from the per-set ROI values written by e2_jobs.
Every value written to out/*.json is computed here; RESULTS_E2.md copies from those fields.
"""
from __future__ import annotations

import json
import pathlib

import numpy as np

import e2_lib as L


class Ctx:
    """One participant × TE: ROI labels, units, prediction maps, stored table."""

    def __init__(self, src: dict):
        self.src = src
        wd = pathlib.Path(src["work"])
        sp = np.load(wd / "split.npz")
        self.labels = sp["roi_labels"]
        self.pred = {str(n): sp["pred_vals"][i] for i, n in enumerate(sp["pred_names"])}
        self.u_stored = sp["u_stored"]
        js = json.loads((wd / "split.json").read_text(encoding="utf-8"))
        self.units, self.unit_labels, self.split = js["units"], js["unit_labels"], js
        self.n_roi = len(self.labels)
        self._cache = {}

    def set(self, name: str, fault: str | None = None) -> dict:
        key = (name, fault)
        if key not in self._cache:
            tag = name.replace("|", "_") + (f"__{fault}" if fault else "")
            z = np.load(pathlib.Path(self.src["work"]) / "sets" / f"{tag}.npz")
            self._cache[key] = {k: z[k] for k in z.files}
        return self._cache[key]

    def u(self, vals, keep=None):
        return L.unit_values(vals, self.labels, self.unit_labels, keep)


def pair(C: Ctx, base: str, pert: str, dan: float | None, g: str | None, fault: str | None = None) -> dict:
    """Unit-level quantities of one participant for one (baseline, perturbed) pair (3.6 finite-both rule, 3.7)."""
    b, p = C.set(base), C.set(pert, fault)
    out = {}
    keeps = {}
    for j, m in enumerate(("NDI", "ODI", "FWF")):
        keeps[m] = np.isfinite(b["vals"][j]) & np.isfinite(p["vals"][j])
        out[f"u_base_{m}"] = C.u(b["vals"][j], keeps[m])
        out[f"u_pert_{m}"] = C.u(p["vals"][j], keeps[m])
    k = keeps["NDI"]
    out["n_dropped"] = int((~k).sum())
    out["n_roi"] = C.n_roi
    out["dx_u"] = L.logit(out["u_pert_NDI"]) - L.logit(out["u_base_NDI"])
    out["dx_u"][~(np.isfinite(out["u_pert_NDI"]) & np.isfinite(out["u_base_NDI"]))] = np.nan
    out["dfwf_u"] = out["u_pert_FWF"] - out["u_base_FWF"]
    out["dlogit_fwf_u"] = L.logit(out["u_pert_FWF"]) - L.logit(out["u_base_FWF"])
    out["dodi_u"] = out["u_pert_ODI"] - out["u_base_ODI"]
    out["n_negative_meas"] = int(p["n_negative_meas"])
    if dan is not None:
        out["rho_u"] = out["dx_u"] / dan
    if g is not None:
        dpipe = L.logit(C.u(C.pred[f"nu_pred|{g}"], k)) - L.logit(C.u(C.pred["nu_hat"], k))
        out["dpipe_u"] = dpipe
        out["rho_fit_u"] = out["dx_u"] / dpipe
        if dan is not None:
            out["alpha_u"] = dpipe / dan
        kf = keeps["FWF"]
        out["dlogit_fwf_pred_u"] = L.logit(C.u(C.pred[f"f_app|{g}"], kf)) - L.logit(C.u(C.pred["f_hat"], kf))
    return out


def pmean(per_p: list[np.ndarray]) -> tuple[float, list[float]]:
    """ρ̄_p = mean over units (units without a value dropped); ρ̄ = mean of the participants' means."""
    ps = [float(np.nanmean(a)) if np.isfinite(a).any() else float("nan") for a in per_p]
    return float(np.mean(ps)), ps


# ── controls ───────────────────────────────────────────────────────────────────
def control_B0(ctxs: dict) -> dict:
    by = {k: dict(max_abs_map_diff=C.split["B0"]["max_abs_map_diff"], max_abs_unit_ndi_diff=C.split["B0"]["max_abs_unit_ndi_diff"],
                  detail=C.split["B0"]) for k, C in ctxs.items()}
    ok = all(v["max_abs_map_diff"] <= L.TOL_B0 and v["max_abs_unit_ndi_diff"] <= L.TOL_B0 for v in by.values())
    return {"by": by, "tol_map": L.TOL_B0, "tol_unit": L.TOL_B0, "pass": bool(ok)}


def control_Z(ctxs: dict, fault: str | None = None) -> dict:
    by, ok = {}, True
    tes = sorted({C.src["te"] for C in ctxs.values()})
    for te in tes:
        dxs, vox = [], []
        for k, C in ctxs.items():
            if C.src["te"] != te:
                continue
            q = pair(C, "base_y", "Z", None, None, fault)
            dxs.append(q["dx_u"])
            a, b = C.set("Z", fault)["ndi_native"], C.set("base_y")["ndi_native"]
            fin = np.isfinite(a) & np.isfinite(b)
            vox.append(float(np.max(np.abs(a[fin].astype(float) - b[fin].astype(float)))))
        dx = np.concatenate(dxs)
        m = float(np.nanmax(np.abs(dx)))
        by[f"TE{te}"] = dict(max_abs_dx_unit=m, max_abs_dndi_voxel=max(vox), n_measurements=int(np.isfinite(dx).sum()))
        ok &= m <= L.TOL_Z
    return {"by": by, "max_abs_dx_unit": max(v["max_abs_dx_unit"] for v in by.values()),
            "max_abs_dndi_voxel": max(v["max_abs_dndi_voxel"] for v in by.values()), "tol": L.TOL_Z, "pass": bool(ok)}


def d2_stats(C: Ctx, name: str) -> dict:
    """Statistics of one refit of a model signal against the stored fit (PLAN 3.9 D2; E2-A2 2)."""
    s, b = C.set(name), C.set("base_y")
    fin = np.isfinite(s["vals"][0])
    xu = L.logit(C.u(s["vals"][0], fin))
    out = dict(median_abs_dx=float(np.nanmedian(np.abs(xu - L.logit(C.u_stored)))))
    if s["vals"].shape[0] > 3:
        a = s["vals"][3]
        out["angle_med"] = float(np.median(a[np.isfinite(a)]))
    fo = np.isfinite(s["vals"][1]) & np.isfinite(b["vals"][1])
    out["odi_med"] = float(np.median(np.abs(s["vals"][1][fo] - b["vals"][1][fo])))
    out["rel_resid_median"] = float(s["rel_resid_median"]) if "rel_resid_median" in s else float("nan")
    if "angle_native_median" in s:
        out["angle_native_median"] = float(s["angle_native_median"])
    return out


def d2_case_pass(st: dict, tol_angle: float, tol_odi: float) -> bool:
    return bool(st["median_abs_dx"] <= L.TOL_D2 and st["angle_med"] <= tol_angle and st["odi_med"] <= tol_odi)


def control_D2(ctxs: dict, name: str = "N|base", tol_angle: float | None = None, tol_odi: float | None = None) -> dict:
    ta = L.TOL_D2_ANGLE if tol_angle is None else tol_angle
    to = L.TOL_D2_ODI if tol_odi is None else tol_odi
    by = {k: d2_stats(C, name) for k, C in ctxs.items()}
    return {"by": by, "tol": L.TOL_D2, "tol_angle_deg": ta, "tol_odi": to, "pass": bool(all(d2_case_pass(v, ta, to) for v in by.values()))}


MUTATIONS = {"dpar_units": ("D2wu", "median_abs_dx"), "rot90": ("D2m", "angle_med"), "kappa_tan": ("D2wk", "odi_med")}


def control_D2m(C: Ctx, tol_angle: float | None = None, tol_odi: float | None = None, read_stored_instead: bool = False) -> dict:
    """Three mutations of the Ŝ generator (E2-A2 3); each must be caught by its own statistic.
    read_stored_instead is a planted fault (tests only): the D2 path reads the B0 refit in place of the mutated refit."""
    ta = L.TOL_D2_ANGLE if tol_angle is None else tol_angle
    to = L.TOL_D2_ODI if tol_odi is None else tol_odi
    tol = {"median_abs_dx": L.TOL_D2, "angle_med": ta, "odi_med": to}
    out = {}
    for key, (name, stat) in MUTATIONS.items():
        st = d2_stats(C, "N|base" if read_stored_instead else name)
        st.update(statistic=stat, tol=tol[stat], caught=bool(st[stat] > tol[stat]))
        out[key] = st
    ok = all(v["caught"] for v in out.values())
    return {"mutations": out, "caught": bool(ok), "pass": bool(ok)}


def control_F(ctxs: dict, cells: list[tuple[str, int]], fault: str | None = None) -> dict:
    out, ok = {}, True
    for g, te in cells:
        per = [pair(C, "base_y", f"F|{g}", None, g, fault)["rho_fit_u"] for C in ctxs.values() if C.src["te"] == te]
        if not per:
            continue
        r, rp = pmean(per)
        c = L.classify(r)
        out[f"{g}|TE{te}"] = dict(rho_fit_bar=r, rho_fit_p=rp, **{"class": L.class_label(r)})
        ok &= c["class"] == "within"
    return {"cells": out, "pass": bool(ok)}


def control_G(ctxs: dict, fault: str | None = None) -> dict:
    by = {k: float(np.nanmean(pair(C, "base_y", "G", None, None, fault)["dx_u"])) for k, C in ctxs.items() if C.src["te"] in L.PRIMARY_TES}
    return {"by": by, "threshold": L.THR_G, "pass": bool(all(v >= L.THR_G for v in by.values()))}


def control_I(ctxs: dict, fault: str | None = None) -> dict:
    by, ok = {}, True
    for k, C in ctxs.items():
        if C.src["te"] not in L.PRIMARY_TES:
            continue
        q = pair(C, "base_y", "I", None, None, fault)
        kf = np.isfinite(C.set("base_y")["vals"][2]) & np.isfinite(C.set("I", fault)["vals"][2])
        pred = C.u(C.pred["f_I"], kf) - C.u(C.pred["f_hat"], kf)
        a = float(np.nanmean(np.abs(q["dx_u"])))
        b = float(np.nanmean(np.abs(q["dfwf_u"] - pred)))
        by[k] = dict(mean_abs_dx=a, mean_abs_dfwf_minus_pred=b)
        ok &= a <= L.TOL_I_DX and b <= L.TOL_I_DFWF
    return {"by": by, "tol_dx": L.TOL_I_DX, "tol_dfwf": L.TOL_I_DFWF, "pass": bool(ok)}


def control_M2(ctxs: dict, fault: str | None = None, cells=(("P1", 72), ("P6", 72))) -> dict:
    out, ok = {}, True
    for g, te in cells:
        dan = L.amps(g, te)[2]                                     # unexchanged Δ_an
        per = [pair(C, "base_y", f"M2|{g}", dan, None, fault)["rho_u"] for C in ctxs.values() if C.src["te"] == te]
        r, rp = pmean(per)
        out[f"{g}|TE{te}"] = dict(rho_bar=r, rho_p=rp)
        ok &= r <= L.THR_M2
    return {"cells": out, "threshold": L.THR_M2, "caught": bool(ok), "pass": bool(ok)}


# ── cells and readings ─────────────────────────────────────────────────────────
def cell(ctxs_te: list[Ctx], g: str, te: int, arm: str) -> dict:
    dan = L.amps(g, te)[2]
    if arm == "R":
        draws = [[pair(C, "base_y", f"R|{g}", dan, g) for C in ctxs_te]]
    elif arm == "N":
        draws = [[pair(C, "N|base", f"N|{g}", dan, g) for C in ctxs_te]]
    else:
        draws = [[pair(C, f"{arm}|{d}|base", f"{arm}|{d}|{g}", dan, g) for C in ctxs_te] for d in (0, 1)]
    rbars, rps, rus, dxs = [], [], [], []
    for qs in draws:
        r, rp = pmean([q["rho_u"] for q in qs])
        rbars.append(r); rps.append(rp)
        rus.append(np.concatenate([q["rho_u"] for q in qs])); dxs.append(np.concatenate([q["dx_u"] for q in qs]))
    rho_u = np.mean(rus, 0)
    dx_u = np.mean(dxs, 0)
    qs = draws[0]
    fin = np.isfinite(rho_u)
    from scipy.stats import spearmanr
    sp = {}
    for m, key in (("NDI", "ndi"), ("ODI", "odi"), ("FWF", "fwf")):
        base = np.mean([np.concatenate([q[f"u_base_{m}"] for q in d]) for d in draws], 0)
        ok = fin & np.isfinite(base)
        sp[key] = float(spearmanr(rho_u[ok], base[ok]).statistic) if ok.sum() > 2 else float("nan")
    ndrop = int(np.mean([sum(q["n_dropped"] for q in d) for d in draws]))
    nroi = sum(q["n_roi"] for q in qs)
    rbar = float(np.mean(rbars))
    res = dict(delta_an=dan, rho_bar=rbar, rho_p=list(np.mean(rps, 0)), rho_u=rho_u, dx_u=dx_u,
               rho_u_p05=float(np.nanpercentile(rho_u, 5)), rho_u_p50=float(np.nanpercentile(rho_u, 50)), rho_u_p95=float(np.nanpercentile(rho_u, 95)),
               share_u_in_band=float(np.mean((rho_u[fin] >= L.BAND_LO) & (rho_u[fin] <= L.BAND_HI))),
               n_units_without_value=int((~fin).sum()),
               rho_fit_bar=float(np.mean([pmean([q["rho_fit_u"] for q in d])[0] for d in draws])),
               alpha_bar=float(np.mean([pmean([q["alpha_u"] for q in d])[0] for d in draws])),
               dlogit_fwf_bar=float(np.mean([pmean([q["dlogit_fwf_u"] for q in d])[0] for d in draws])),
               dlogit_fwf_pred_bar=float(np.mean([pmean([q["dlogit_fwf_pred_u"] for q in d])[0] for d in draws])),
               dodi_bar=float(np.mean([pmean([q["dodi_u"] for q in d])[0] for d in draws])),
               spearman_rho_u_vs=sp, n_dropped_roi_vox=ndrop, share_dropped=ndrop / nroi,
               n_negative_meas=int(max(sum(q["n_negative_meas"] for q in d) for d in draws)),
               **{"class": L.class_label(rbar)})
    if len(draws) == 2:
        res["mc_halfdiff"] = abs(rbars[0] - rbars[1]) / 2
        res["rho_bar_draws"] = rbars
    return res


def residual_tertiles(ctxs_te: list[Ctx], cells_R: dict, cells_N: dict) -> list[float]:
    rr = np.concatenate([L.unit_median(C.pred["rel_resid"], C.labels, C.unit_labels) for C in ctxs_te])
    d = np.asarray(cells_R["rho_u"]) - np.asarray(cells_N["rho_u"])
    ok = np.isfinite(rr) & np.isfinite(d)
    order = np.argsort(rr[ok], kind="stable")
    groups = np.array_split(order, 3)
    return [float(np.mean(d[ok][gi])) for gi in groups]


def readings(cells: dict, controls: dict, F: dict) -> dict:
    prim = {f"{g}|TE{te}": cells[f"{g}|TE{te}|R"] for te in L.PRIMARY_TES for g in L.PRIMARY_P}
    failed = [k for k in ("M1", "K", "B0", "Z", "D2", "D2_m", "F", "G", "I", "M2") if not controls.get(k, {}).get("pass", controls.get(k, {}).get("caught", False))]
    drop_named = {k: v["share_dropped"] for k, v in prim.items() if v["share_dropped"] > L.DROP_NAME}
    if any(v["share_dropped"] > L.DROP_FAIL for v in prim.values()):
        failed.append("fit failures")
    classes = {}
    for cls, keys in (("diffuse", L.DIFFUSE), ("lesion", L.LESION)):
        cs = {f"{g}|TE{te}": prim[f"{g}|TE{te}"]["rho_bar"] for te in L.PRIMARY_TES for g in keys}
        cl = {k: L.classify(v) for k, v in cs.items()}
        cat = L.category(list(cl.values()))
        X, Y = min(cs.values()), max(cs.values())
        ab = [k for k, c in cl.items() if c["class"] == "above"]
        be = [k for k, c in cl.items() if c["class"] == "below"]
        op = [k for k, c in cl.items() if c["opposite"]]
        clause = L.clause_for(cat, ab, be, X, Y)
        if op:
            clause += f"; {', '.join(op)} opposite in sign to Eq. (4)"
        classes[cls] = dict(category=cat, X=X, Y=Y, X_print=L.fmt_end(X, "X"), Y_print=L.fmt_end(Y, "Y"), cells_above=ab, cells_below=be,
                            cells_opposite=op, clause=clause, inv_X=(1 / X if X > 0 else None))
    allv = [v["rho_bar"] for v in prim.values()]
    pooled = dict(X=min(allv), Y=max(allv), X_print=L.fmt_end(min(allv), "X"), Y_print=L.fmt_end(max(allv), "Y"))
    by_te = {f"TE{te}": [min(prim[f"{g}|TE{te}"]["rho_bar"] for g in L.PRIMARY_P), max(prim[f"{g}|TE{te}"]["rho_bar"] for g in L.PRIMARY_P)] for te in L.PRIMARY_TES}
    fF = {k: F["cells"][k]["rho_fit_bar"] for k in prim}
    n_diff = sum(abs(prim[k]["rho_bar"] - fF[k]) > L.ATTR_DIFF for k in prim)
    holds = all(L.ATTR_LO <= v <= L.ATTR_HI for v in fF.values()) and n_diff >= L.ATTR_N
    if failed:
        reading = f"The calibration controls failed ({', '.join(failed)}); no reading is given."
    else:
        reading = f"diffuse: ({classes['diffuse']['category']}) {classes['diffuse']['clause']}; lesion: ({classes['lesion']['category']}) {classes['lesion']['clause']}"
        if drop_named:
            reading += "; " + "; ".join(f"{k}: {100 * v:.1f} % of ROI voxels not fitted" for k, v in drop_named.items())
    return dict(classes=classes, pooled=pooled, by_te=by_te, attribution_rule=dict(holds=bool(holds), n_cells_differ=int(n_diff), rho_fit_F=fF),
                reading=reading, controls_failed=failed, dropped_named=drop_named)


def manuscript(cells: dict, rd: dict, F: dict) -> dict:
    d, l_ = rd["classes"]["diffuse"], rd["classes"]["lesion"]
    fF = list(rd["attribution_rule"]["rho_fit_F"].values())
    s2 = dict(X_d=d["X_print"], Y_d=d["Y_print"], X_l=l_["X_print"], Y_l=l_["Y_print"], clause_d=d["clause"], clause_l=l_["clause"],
              X_F=L.fmt_end(min(fF), "X"), Y_F=L.fmt_end(max(fF), "Y"), attribution=rd["attribution_rule"]["holds"])
    rR = [cells[f"{g}|TE72|R"]["rho_bar"] for g in ("P5", "P6")]
    rQ = [cells[f"{g}|TE72|Q-d"]["rho_bar"] for g in ("P5", "P6")]
    vR, vQ = L.V_FACTOR * cells["P6|TE72|R"]["rho_bar"], L.V_FACTOR * cells["P6|TE72|Q-d"]["rho_bar"]
    unc = ", uncalibrated, controls failed" if rd["controls_failed"] else ""
    s52 = dict(a_R=min(rR), b_R=max(rR), a_Q=min(rQ), b_Q=max(rQ), v_R=vR, v_Q=vQ,
               clause_R=L.clause_52(vR, "R") + unc, clause_Q=L.clause_52(vQ, "Q") + unc)
    prim = [f"{g}|TE{te}" for te in L.PRIMARY_TES for g in L.PRIMARY_P]
    rng = lambda arm: [min(cells[f"{k}|{arm}"]["rho_bar"] for k in prim), max(cells[f"{k}|{arm}"]["rho_bar"] for k in prim)]  # noqa: E731
    al = [cells[f"{k}|R"]["alpha_bar"] for k in prim]
    opening = dict(N=rng("N"), **{"Q-d": rng("Q-d"), "Q-30": rng("Q-30"), "Q-15": rng("Q-15")}, F=[min(fF), max(fF)], alpha=[min(al), max(al)])
    return dict(section2=s2, section5_2=s52, s2_7_opening=opening)


def s2_7e(cells: dict, F: dict) -> dict:
    rho = {"R": lambda g: cells[f"{g}|TE72|R"]["rho_bar"], "F": lambda g: F["cells"][f"{g}|TE72"]["rho_fit_bar"],
           "Q-d": lambda g: cells[f"{g}|TE72|Q-d"]["rho_bar"]}
    refA = {a: [f("P4") * -0.35, f("P5") * -0.87] for a, f in rho.items()}
    refB = {a: [f("P5") * -0.70, f("P6") * -1.22] for a, f in rho.items()}
    h1 = {a: {str(h): bool(min(v) <= h <= max(v)) for h in (-1.124, -1.135)} for a, v in refB.items()}
    p7 = cells["P7|TE72|R"]
    return dict(refA=refA, refB=refB, h1_within_refB=h1, p7_te72_fitted_shift=float(np.nanmean(p7["dx_u"])), p7_te72_rho_bar=p7["rho_bar"])
