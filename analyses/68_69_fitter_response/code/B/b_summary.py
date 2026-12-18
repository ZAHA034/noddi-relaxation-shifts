"""PLAN_B B1 summaries (2.3, 2.4, 2.5, 2.8) from unit-level contrasts. compute_b1() takes plain arrays, so it is tested on synthetic input;
collect() gathers them from the E2 Ctx objects (set records) and the extra records. Numbers in the readings are copied from named fields."""
from __future__ import annotations

import numpy as np

import b_lib as B
import e2_lib as L

PAIR_KEYS = [f"{a}_{b}" for a, b in B.PAIRS] + ["OLS"]


def _extrap_all(dx_t: dict, exchange: bool = False) -> dict:
    """dx_t: {te: array(81)} -> {pairkey: (d0hat array, slope array)} for the three pairs and the three-TE OLS."""
    out = {}
    for (t1, t2) in B.PAIRS:
        out[f"{t1}_{t2}"] = (B.extrap_pair(dx_t[t1], dx_t[t2], t1, t2, exchange), B.slope_pair(dx_t[t1], dx_t[t2], t1, t2))
    out["OLS"] = B.ols_fit([dx_t[t] for t in B.TES], B.TES)
    return out


def collect(ctxs: dict, extras: dict, arms_draws=(0, 1)) -> tuple[dict, dict]:
    """D[(scen, arm, te)] = dict(dx, dxL, draws_dx, draws_dxL, n_dropped, n_negative_meas); P[(key, te)] = dict(dx, dxL, wbar) (81 each)."""
    D, P = {}, {}
    for scen, sp in B.SCEN.items():
        for arm in sp["arms"]:
            for te in B.TES:
                if arm == "Q-d" and False:
                    continue
                keys = [f"{sub}|TE{te}" for sub in B.SUBJECTS]
                if not all(k in ctxs for k in keys):
                    continue
                dr = []
                try:
                    for d in (arms_draws if arm == "Q-d" else (None,)):
                        pert, base = B.set_pair(scen, arm, d)
                        qs = [B.pair_dx(ctxs[k], base, pert, extras.get(k)) for k in keys]
                        dr.append(dict(dx=np.concatenate([q["dx"] for q in qs]), dxL=np.concatenate([q["dxL"] for q in qs]),
                                       n_dropped=sum(q["n_dropped"] for q in qs), n_negative_meas=max(q["n_negative_meas"] for q in qs)))
                except FileNotFoundError:
                    continue
                D[(scen, arm, te)] = dict(dx=np.mean([x["dx"] for x in dr], 0), dxL=np.mean([x["dxL"] for x in dr], 0),
                                          draws_dx=[x["dx"] for x in dr] if arm == "Q-d" else None,
                                          draws_dxL=[x["dxL"] for x in dr] if arm == "Q-d" else None,
                                          n_dropped=int(np.mean([x["n_dropped"] for x in dr])), n_negative_meas=max(x["n_negative_meas"] for x in dr))
    for key in B.PIPE_SCEN:
        for te in B.TES:
            keys = [f"{sub}|TE{te}" for sub in B.SUBJECTS]
            if not all(k in ctxs and k in extras for k in keys):
                continue
            keep = {}
            for k in keys:                                    # keep as the matching R pair (finite fits) when it exists
                try:
                    g = {"P5": "R|P5", "P6": "R|P6", "P7": "R|P7", "H1": "H1|R", "HH": "HH|R"}[key]
                    kf = np.isfinite(ctxs[k].set("base_y")["vals"][0]) & np.isfinite(ctxs[k].set(g)["vals"][0])
                except FileNotFoundError:
                    kf = None
                keep[k] = kf
            pu = [B.pipe_units(ctxs[k], extras[k], key, keep[k]) for k in keys]
            P[(key, te)] = {f: np.concatenate([u[f] for u in pu]) for f in ("dx", "dxL", "wbar")}
    return D, P


def _shift(scen: str, te: float) -> float:
    s = B.SCEN[scen]
    return s["delta0"] + te * s["xi"]


def compute_b1(D: dict, P: dict, controls: dict | None = None, meta: dict | None = None) -> dict:
    res = dict(meta=meta or {}, plan_sha256=B.PLAN_SHA256, cells={}, extrap={}, pipe={}, attribution={}, decomposition={}, predictions={},
               controls=controls or {}, readings={})
    # per cell
    for (scen, arm, te), v in sorted(D.items()):
        sh = _shift(scen, te)
        res["cells"][f"{scen}|{arm}|TE{te}"] = dict(
            shift_signal_model=sh, dx=B.pool(v["dx"]), dxL=B.pool(v["dxL"]), n_dropped_roi_vox=v["n_dropped"], n_negative_meas=v["n_negative_meas"],
            rho_bar=(B.pool(v["dx"] / sh)["mean"] if abs(sh) > 1e-12 else None), rho_bar_L=(B.pool(v["dxL"] / sh)["mean"] if abs(sh) > 1e-12 else None))
    # per scenario × arm × pair
    for scen, sp in B.SCEN.items():
        for arm in sp["arms"]:
            if not all((scen, arm, te) in D for te in B.TES):
                continue
            ex = _extrap_all({te: D[(scen, arm, te)]["dx"] for te in B.TES})
            exL = _extrap_all({te: D[(scen, arm, te)]["dxL"] for te in B.TES})
            exd = ([_extrap_all({te: D[(scen, arm, te)]["draws_dx"][d] for te in B.TES}) for d in (0, 1)] if arm == "Q-d" else None)
            for pk in PAIR_KEYS:
                d0, sl = ex[pk]
                d0L, slL = exL[pk]
                d0t = sp["delta0"]
                m = B.pool(d0)["mean"]
                rec = dict(d0_true=d0t, d0hat=B.pool(d0), bias=m - d0t, ratio=(m / d0t if abs(d0t) > 1e-12 else None),
                           slope=B.pool(sl), slope_signal_model=sp["xi"], d0hat_L=B.pool(d0L), bias_L=B.pool(d0L)["mean"] - d0t,
                           ratio_L=(B.pool(d0L)["mean"] / d0t if abs(d0t) > 1e-12 else None), slope_L=B.pool(slL))
                if exd:
                    rec["mc_halfdiff_d0hat"] = abs(B.pool(exd[0][pk][0])["mean"] - B.pool(exd[1][pk][0])["mean"]) / 2
                    rec["mc_halfdiff_d0hat_L"] = abs(B.pool(_extrap_all({te: D[(scen, arm, te)]["draws_dxL"][0] for te in B.TES})[pk][0])["mean"]
                                                     - B.pool(_extrap_all({te: D[(scen, arm, te)]["draws_dxL"][1] for te in B.TES})[pk][0])["mean"]) / 2
                res["extrap"][f"{scen}|{arm}|{pk}"] = rec
    # pipeline-exact (fitting replaced) and the w̄ prediction
    for key in B.PIPE_SCEN:
        if not all((key, te) in P for te in B.TES):
            continue
        truth = {"P5": (0.0, B.SCEN["H0-P5"]["xi"]), "P6": (0.0, B.SCEN["H0-P6"]["xi"]), "P7": (0.0, B.SCEN["H0-P7"]["xi"]),
                 "H1": (B.DELTA_H1, 0.0), "HH": (B.DELTA_HH, B.XI7 / 2.0)}[key]
        ex = _extrap_all({te: P[(key, te)]["dx"] for te in B.TES})
        exL = _extrap_all({te: P[(key, te)]["dxL"] for te in B.TES})
        for pk in PAIR_KEYS:
            d0 = truth[0]
            rec = dict(d0_true=d0, d0hat=B.pool(ex[pk][0]), bias=B.pool(ex[pk][0])["mean"] - d0, slope=B.pool(ex[pk][1]),
                       d0hat_L=B.pool(exL[pk][0]), bias_L=B.pool(exL[pk][0])["mean"] - d0)
            if pk != "OLS":
                t1, t2 = (int(x) for x in pk.split("_"))
                pred = B.pred_d0_from_w(P[(key, t1)]["wbar"], P[(key, t2)]["wbar"], t1, t2, truth[0], truth[1])
                rec["d0hat_L_from_wbar"] = B.pool(pred)
            res["pipe"][f"{key}|{pk}"] = rec
    _decomposition(res)
    _readings(res)
    return res


def _g(res: dict, scen: str, arm: str, pk: str = "72_102", field: str = "bias"):
    r = res["extrap"].get(f"{scen}|{arm}|{pk}")
    return None if r is None else r[field]


FISO_WORDS = "(F also differs from R in apparent FISO.)"
PAIR_ORDER = ("72_102", "72_132", "102_132", "OLS")


def attribution_clause(tie_mainly: bool, share) -> str:
    """PLAN_B 2.4 attribution clause, fixed words, with the FISO sentence appended."""
    base = ("and the fitter's part comes mainly from the tie of that diffusivity to the fitted fraction (Proposition 2)" if tie_mainly
            else f"and the tie accounts for {share:.3f} of the fitter's part")
    return f"{base} {FISO_WORDS}"


def _decomposition(res: dict) -> None:
    pk = "72_102"
    for scen, pk_key, F in (("H0-P7", "P7", "F-P7"), ("HH", "HH", "F-HH")):
        bR, bF, bN, bQ = _g(res, scen, "R"), _g(res, F, "R"), _g(res, scen, "N"), _g(res, scen, "Q-d")
        pipe = res["pipe"].get(f"{pk_key}|{pk}")
        if bR is None or bF is None or pipe is None:
            continue
        out = dict(b_R=bR, b_F=bF, b_N=bN, b_Q=bQ, b_pipe=pipe["bias"], fitter_part_R=bR - pipe["bias"], fitter_part_F=bF - pipe["bias"])
        out["b_Q_mc_halfdiff_of_two_draws"] = _g(res, scen, "Q-d", pk, "mc_halfdiff_d0hat")
        out["b_Q_L_mc_halfdiff_of_two_draws"] = _g(res, scen, "Q-d", pk, "mc_halfdiff_d0hat_L")
        out["tie_share_of_fitter_part"] = (1.0 - out["fitter_part_F"] / out["fitter_part_R"]) if abs(out["fitter_part_R"]) > 1e-12 else None
        out["tie_mainly"] = bool(abs(out["fitter_part_F"]) <= 0.25 * abs(out["fitter_part_R"]))
        bRL, bFL = _g(res, scen, "R", pk, "bias_L"), _g(res, F, "R", pk, "bias_L")
        out.update(b_R_L=bRL, b_F_L=bFL, b_pipe_L=pipe["bias_L"], fitter_part_R_L=bRL - pipe["bias_L"], fitter_part_F_L=bFL - pipe["bias_L"])
        out["tie_share_of_fitter_part_L"] = (1.0 - out["fitter_part_F_L"] / out["fitter_part_R_L"]) if abs(out["fitter_part_R_L"]) > 1e-12 else None
        out["tie_mainly_L"] = bool(abs(out["fitter_part_F_L"]) <= 0.25 * abs(out["fitter_part_R_L"]))
        out["F_differs_from_R_also_in_apparent_FISO"] = True
        res["decomposition"][scen] = out
    # attribution (PLAN_B 2.3): b with the F sets against b with the R sets, share 1 - b_F/b_R, every pair and the three-TE OLS
    for scen, F in (("H0-P5", "F-P5"), ("H0-P6", "F-P6"), ("H0-P7", "F-P7"), ("HH", "F-HH")):
        rec = {}
        for pkk in PAIR_ORDER:
            r, f = res["extrap"].get(f"{scen}|R|{pkk}"), res["extrap"].get(f"{F}|R|{pkk}")
            if r is None or f is None:
                continue
            rec[pkk] = dict(b_R=r["bias"], b_F=f["bias"], share_1_minus_bF_over_bR=(1.0 - f["bias"] / r["bias"]) if abs(r["bias"]) > 1e-12 else None,
                            b_R_L=r["bias_L"], b_F_L=f["bias_L"],
                            share_L_1_minus_bF_over_bR=(1.0 - f["bias_L"] / r["bias_L"]) if abs(r["bias_L"]) > 1e-12 else None)
        if rec:
            res["attribution"][scen] = rec
    # H0 bias beside the pair (72, 102): the other pairs and the OLS, arms R, N, Q-d and F (PLAN_B 2.3 pairs)
    h0 = {}
    for scen, F in (("H0-P5", "F-P5"), ("H0-P6", "F-P6"), ("H0-P7", "F-P7")):
        rec = {}
        for arm, key in (("R", scen), ("N", scen), ("Q-d", scen), ("F", F)):
            a = "R" if arm == "F" else arm
            v = {pkk: res["extrap"][f"{key}|{a}|{pkk}"]["bias"] for pkk in PAIR_ORDER if f"{key}|{a}|{pkk}" in res["extrap"]}
            if v:
                rec[arm] = v
        mc = {pkk: res["extrap"][f"{scen}|Q-d|{pkk}"]["mc_halfdiff_d0hat"] for pkk in PAIR_ORDER if f"{scen}|Q-d|{pkk}" in res["extrap"]}
        if mc:
            rec["Q-d_mc_halfdiff_of_two_draws"] = mc
        if rec:
            h0[scen] = rec
    res["h0_bias_by_pair"] = h0
    _predictions(res)


def _predictions(res: dict) -> None:
    """PLAN_B 2.5: the 0.90-1.10 window only for H1 in arms R and N; Q-d: direction per pair (further from zero than delta0, fitted response falls with TE);
    H1/2: |d0hat(H1/2) - half-sum| against 0.05 (descriptive). Ratios of the other entries are stored under ratios_descriptive (no prediction attached)."""
    pr = res["predictions"]
    for arm in ("R", "N"):
        r = res["extrap"].get(f"H1|{arm}|72_102")
        if r:
            pr[f"H1|{arm}"] = dict(ratio=r["ratio"], prediction="ratio d0hat/d0 within 0.90-1.10", within_0_90_1_10=bool(0.90 <= r["ratio"] <= 1.10))
    d0t = B.DELTA_H1
    qd = {}
    for pkk in PAIR_ORDER:
        r = res["extrap"].get(f"H1|Q-d|{pkk}")
        if r:
            m = r["d0hat"]["mean"]
            qd[pkk] = dict(d0hat=m, ratio=r["ratio"], further_from_zero_than_delta0=bool(abs(m) > abs(d0t)))
    cells = [res["cells"].get(f"H1|Q-d|TE{te}") for te in B.TES]
    if qd and all(cells):
        dxm = [c["dx"]["mean"] for c in cells]
        qd["delta0"] = d0t
        qd["fitted_dx_mean_by_TE"] = dict(zip([str(t) for t in B.TES], dxm))
        qd["fitted_response_falls_with_TE"] = bool(all(abs(dxm[i + 1]) < abs(dxm[i]) for i in range(len(dxm) - 1)))
    if qd:
        pr["H1|Q-d_direction"] = qd
    desc = {}
    for scen, arm in (("H1", "Q-d"), ("HH", "R"), ("HH", "N"), ("HH", "Q-d")):
        r = res["extrap"].get(f"{scen}|{arm}|72_102")
        if r:
            desc[f"{scen}|{arm}"] = r["ratio"]
    if desc:
        res["ratios_descriptive"] = dict(values=desc, note="ratio d0hat/d0 at pair 72_102; no PLAN_B 2.5 prediction attaches to these entries")
    a, b, c = (res["extrap"].get(k) for k in ("H1|R|72_102", "H0-P7|R|72_102", "HH|R|72_102"))
    if a and b and c:
        ad = abs(c["d0hat"]["mean"] - 0.5 * (a["d0hat"]["mean"] + b["d0hat"]["mean"]))
        pr["HH_vs_half_sum"] = dict(d0hat_HH=c["d0hat"]["mean"], half_sum=0.5 * (a["d0hat"]["mean"] + b["d0hat"]["mean"]), absdiff=ad,
                                    threshold=0.05, absdiff_below_threshold=bool(ad < 0.05), note="descriptive; not tested formally (PLAN_B 2.5)")


REQUIRED_CONTROLS = (("C0_before_result", "C0 before"), ("C0_after_result", "C0 after"), ("K", "K"), ("B0", "B0"), ("S", "S"), ("Sm", "S-m"),
                     ("Z", "Z"), ("XB", "X-B"), ("XBm", "X-B-m"), ("XBalpha", "X-B-\u03b1"))   # X-pre is descriptive and not required


def gather_controls(ctl_dir) -> dict:
    """Control records found in a controls folder (a folder given explicitly, so that tests can use a copy)."""
    import json
    import pathlib
    d = pathlib.Path(ctl_dir)
    names = [k for k, _ in REQUIRED_CONTROLS if not k.startswith("C0")] + [k for k, _ in REQUIRED_CONTROLS if k.startswith("C0")]
    return {n: json.loads((d / f"{n}.json").read_text()) for n in names if (d / f"{n}.json").exists()}


def read_counts(work_dirs: dict) -> tuple[dict, dict]:
    """work_dirs: {series key: path of its work folder}. Copies the per-set clip counts (sets/*.clip.json) and the X-B partial-clipping counts
    (extra.json 'counts', per series and scenario key) as plain numbers. Counts only: no map or voxel value is opened."""
    import json
    import pathlib
    clip, part = {}, {}
    for k, wd in work_dirs.items():
        wd = pathlib.Path(wd)
        sets = {}
        for p in sorted((wd / "sets").glob("*.clip.json")):
            c = json.loads(p.read_text())
            sets[c.get("name", p.name[: -len(".clip.json")])] = {f: c[f] for f in ("n_D", "n_clip_low", "n_clip_high", "n_nonfinite") if f in c}
        if sets:
            clip[k] = sets
        ep = wd / "extra.json"
        if ep.exists():
            part[k] = {g: {f: v[f] for f in ("n_D", "n_exact", "n_partial", "n_unshifted", "shift") if f in v} for g, v in json.loads(ep.read_text())["counts"].items()}
    return clip, part


def _readings(res: dict) -> None:
    ctl = res["controls"]
    shown = dict(REQUIRED_CONTROLS)
    missing = [shown[k] for k, _ in REQUIRED_CONTROLS if not (isinstance(ctl.get(k), dict) and "pass" in ctl[k])]
    failed = [shown.get(k, k) for k, v in ctl.items() if isinstance(v, dict) and "pass" in v and not v["pass"]]
    if failed:
        res["readings"]["all"] = f"The controls failed ({', '.join(failed)}); no reading."
        return
    if missing:
        res["readings"]["all"] = f"incomplete ({', '.join(missing)})"
        return
    d = res["decomposition"].get("H0-P7")
    if not d:
        res["readings"]["all"] = "incomplete: the cells for the reading are not all computed"
        return
    f = lambda x: f"{x:+.3f}"  # noqa: E731
    r = res["readings"]
    r["H0"] = (f"Fitted at each TE, a relaxation-only difference of deficit size extrapolated to {f(d['b_R'])} at zero TE ({f(d['b_N'])} without the residual, "
               f"{f(d['b_Q'])} with a noise floor that followed the change), against 0 in the signal model; with the extra-neurite diffusivity following the "
               f"apparent fraction it extrapolated to {f(d['b_F'])}.")
    r["decomposition"] = (f"Of this, {f(d['b_pipe'])} came from averaging NDI over the region before the logit; averaging logit NDI instead gave {f(d['b_R_L'])}.")
    r["attribution"] = attribution_clause(d["tie_mainly"], d["tie_share_of_fitter_part"])
    r["attribution_fitter_part_logit_first"] = attribution_clause(d["tie_mainly_L"], d["tie_share_of_fitter_part_L"])
    h1, hh = res["extrap"]["H1|R|72_102"], res["extrap"]["HH|R|72_102"]
    r["H1"] = (f"A fraction-only difference of the same size extrapolated to {f(h1['d0hat']['mean'])} (ratio {h1['ratio']:.3f}), and half of each to "
               f"{f(hh['d0hat']['mean'])} (ratio {hh['ratio']:.3f}).")
    h0 = res["extrap"]["H0-P7|R|72_102"]
    r["separation"] = f"the fitted extrapolations under relaxation alone and under fraction alone differed by {f(h0['d0hat']['mean'] - h1['d0hat']['mean'])}"
