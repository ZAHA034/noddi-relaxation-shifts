"""PLAN §5-7: outcomes per variant, control (i)(b), reading. -> out/outcomes.json, out/control_i_roi.json, out/reading.json
Run with dmri_cov/.venv python (uses ../mte/mte_lib.py pure functions + the repo judge code read-only)."""
import json, math, sys, pathlib, time
import numpy as np
from scipy.stats import spearmanr
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent.parent / "mte"))
import nflib as L, nfplan as P
import mte_lib as M
mods = M.repo_modules(); JW, JT, lib, ROI, MT = mods
OUT = L.HERE / "out"
TE = np.array(L.TES, float); TC = 97.0
CENTRAL_SLOPE = (1 / 52.0 - 1 / 82.5)           # per ms
B = 2000

def own_dir(sub, s):
    own = set(json.loads(L.logread(L.WORK / "wong" / sub / "DONE.json", "own list").read_text(encoding="utf-8"))["따로_정합"])
    return L.WORK / "wong" / sub / (f"own_{s}" if s in own else "")

def load_set(name):
    r = {}
    for sb in L.SUBJECTS:
        r[sb] = {}
        for s in L.SERIES:
            if name == "ORIGINAL_stored":
                p = L.logread(own_dir(sb, s) / f"roi_{s}.json", "stored ORIGINAL ROI")
            elif name == "COMMON_stored":
                p = L.logread(L.MTE / "out" / "roi_COMMON" / sb / f"roi_{s}.json", "stored COMMON ROI")
            else:
                p = OUT / f"roi_{name}" / sb / f"roi_{s}.json"
            r[sb][s] = json.loads(p.read_text(encoding="utf-8"))
    return r

def slopes(roi):
    """{sub: {unit: (slope_x, slope_y, slope_odi)}} over the 8 TEs (units present in all 8)."""
    data = {sb: {s: JT.unit_coords(r) for s, r in ser.items()} for sb, ser in roi.items()}
    out = {}
    for sb, ser in data.items():
        units = sorted(set.intersection(*[set(ser[f"TE{t}"]) for t in L.TES]))
        out[sb] = {}
        for u in units:
            v = np.array([ser[f"TE{int(t)}"][u] for t in TE])
            out[sb][u] = tuple(float(np.polyfit(TE - TC, v[:, k], 1)[0]) for k in range(3))
    return out

def pooled(sl, k, units_sel=None):
    allv = [v[k] for sb in sl for v in sl[sb].values()]
    return float(np.mean(allv))

def summarize(roi, sigma, usig):
    sl = slopes(roi)
    res = {"n_units": {sb: len(sl[sb]) for sb in sl}}
    for k, nm in enumerate(("x", "y", "odi")):
        res[f"slope_{nm}"] = dict(pooled_per_ms=pooled(sl, k), by_participant_per_ms={sb: float(np.mean([v[k] for v in sl[sb].values()])) for sb in sl},
                                  between_unit_sd_per_ms=float(np.sqrt(np.mean([(v[k] - np.mean([w[k] for w in sl[sb].values()])) ** 2 for sb in sl for v in sl[sb].values()]))),
                                  n_positive_units=int(sum(v[k] > 0 for sb in sl for v in sl[sb].values())))
    res["apparent_dR2_s-1"] = 1000 * res["slope_x"]["pooled_per_ms"]
    res["apparent_dR2_over_central"] = res["slope_x"]["pooled_per_ms"] / CENTRAL_SLOPE
    # Spearman slope_x vs unit SNR (uncorrected signal)
    sp = {}
    for nm, (ser, key, den_series) in {"snr_b2000_TE132": (("TE132", "TE132R2"), "raw_S2000", ("TE132", "TE132R2")), "snr_b0_TE62": (("TE62", "TE62R2"), "raw_S0", ("TE62", "TE62R2"))}.items():
        sp[nm] = {}
        for sb in sl:
            us = sorted(sl[sb]); den = np.mean([sigma[sb][s]["sigma_E2"] for s in den_series])
            snr = np.array([np.mean([usig[sb][s][u][key] for s in ser]) / den for u in us])
            r = spearmanr(snr, [sl[sb][u][0] for u in us])
            sp[nm][sb] = dict(rho=float(r.statistic), p=float(r.pvalue), n=len(us))
        sp[nm]["mean_rho"] = float(np.mean([sp[nm][sb]["rho"] for sb in sl]))
    res["spearman_slope_x_vs_snr"] = sp
    an = M.analyze(roi, mods, B=B)
    res["linear_share"] = {c: dict(share=an["linearity"][c]["share"], n_linear=an["linearity"][c]["n_linear"], n=an["linearity"][c]["n"],
                                   by_subject={sb: v["share"] for sb, v in an["linearity"][c]["by_subject"].items()},
                                   s_rt={sb: v["s_rt"] for sb, v in an["linearity"][c]["by_subject"].items()}) for c in ("x", "y")}
    res["shift_62_132"] = {k: an["pairs"]["TE62-TE132"][k] for k in ("raw_ndi", "x", "n_units")}
    return res, sl, an

def boot_ratio(sl_a, sl_b, k=0, seed=0):
    """unit-level bootstrap within participant; same unit indices in both variants."""
    rng = np.random.default_rng(seed)
    subs = sorted(sl_a)
    va = {sb: np.array([sl_a[sb][u][k] for u in sorted(sl_a[sb])]) for sb in subs}
    vb = {sb: np.array([sl_b[sb][u][k] for u in sorted(sl_a[sb])]) for sb in subs}
    assert all(set(sl_a[sb]) == set(sl_b[sb]) for sb in subs)
    rho, ba, bb = [], [], []
    for _ in range(B):
        ia = {sb: rng.integers(0, len(va[sb]), len(va[sb])) for sb in subs}
        A = np.mean(np.concatenate([va[sb][ia[sb]] for sb in subs])); Bv = np.mean(np.concatenate([vb[sb][ia[sb]] for sb in subs]))
        ba.append(A); bb.append(Bv); rho.append(Bv / A)
    q = lambda a: [float(np.percentile(a, 2.5)), float(np.percentile(a, 97.5))]
    return dict(rho_ci95=q(rho), raw_ci95=q(ba), corrected_ci95=q(bb))

def category(r):
    """PLAN §7 for one corrected variant: rho, participant slopes."""
    bp = list(r["by_participant"].values())
    if r["rho"] < 0.25 or r["pooled"] <= 0 or sum(b <= 0 for b in bp) >= 2: return "not separable from the noise floor"
    if r["rho"] >= 0.5 and all(b > 0 for b in bp): return "survives"
    return "partly attributable (intermediate)"

if __name__ == "__main__":
    t0 = time.time()
    sigma = json.loads((OUT / "sigma.json").read_text(encoding="utf-8"))["series"]
    usig = json.loads((OUT / "unit_signal.json").read_text(encoding="utf-8"))
    sets = ["ORIGINAL_stored", "COMMON_stored"] + list(P.VARIANTS)
    S, SL, AN = {}, {}, {}
    for nm in sets:
        S[nm], SL[nm], AN[nm] = summarize(load_set(nm), sigma, usig)
        print(nm, round(S[nm]["slope_x"]["pooled_per_ms"], 6), S[nm]["linear_share"]["x"]["share"], flush=True)
    # ---- control (i)(b)
    worst = 0.0
    raw_roi, com_roi = load_set("raw"), load_set("COMMON_stored")
    for sb in L.SUBJECTS:
        for s in L.SERIES:
            for u, row in com_roi[sb][s]["주"].items():
                for f in ("NDI", "FWF", "ODI"):
                    a, b = raw_roi[sb][s]["주"][u][f], row[f]
                    if (a is None) != (b is None): worst = float("inf")
                    elif a is not None: worst = max(worst, abs(a - b) / max(abs(b), 1e-12))
    keys = [("slope_x", "pooled_per_ms"), ("slope_y", "pooled_per_ms")]
    dd = max(abs(S["raw"][a][b] - S["COMMON_stored"][a][b]) / abs(S["COMMON_stored"][a][b]) for a, b in keys)
    sm = max(abs(S["raw"]["spearman_slope_x_vs_snr"]["snr_b2000_TE132"]["mean_rho"] - S["COMMON_stored"]["spearman_slope_x_vs_snr"]["snr_b2000_TE132"]["mean_rho"]), 0)
    ls = max(abs(S["raw"]["linear_share"][c]["share"] - S["COMMON_stored"]["linear_share"][c]["share"]) for c in ("x", "y"))
    stored_common = json.loads(L.logread(L.MTE / "out" / "analysis_COMMON.json", "stored COMMON analysis").read_text(encoding="utf-8"))
    stored_orig = json.loads(L.logread(L.MTE / "out" / "orig_analysis.json", "stored orig analysis").read_text(encoding="utf-8"))
    d_common = max(abs(AN["raw"]["linearity"][c]["share"] - stored_common["linearity"][c]["share"]) for c in ("x", "y", "odi"))
    d_common_p = max(abs(AN["raw"]["pairs"]["TE62-TE132"][k] - stored_common["pairs"]["TE62-TE132"][k]) for k in ("raw_ndi", "x"))
    d_orig = max(abs(AN["ORIGINAL_stored"]["linearity"][c]["share"] - stored_orig["linearity"][c]["share"]) for c in ("x", "y", "odi"))
    ci = dict(roi_max_rel_diff_raw_vs_stored_COMMON=worst, tol_roi=1e-5,
              pooled_slope_rel_diff_raw_vs_stored_COMMON=dd, spearman_abs_diff=sm, linear_share_abs_diff=ls, tol_outcomes=1e-8,
              analysis_linear_share_raw_vs_stored_COMMON_max_abs=d_common, analysis_pair_62_132_raw_vs_stored_COMMON_max_abs=d_common_p,
              ORIGINAL_linear_share_x=AN["ORIGINAL_stored"]["linearity"]["x"]["share"], ORIGINAL_linear_share_y=AN["ORIGINAL_stored"]["linearity"]["y"]["share"],
              ORIGINAL_vs_stored_orig_analysis_max_abs=d_orig, stored_judge_x=0.8148, stored_judge_y=0.9012)
    ci["ok"] = bool(worst <= 1e-5 and dd <= 1e-8 and sm <= 1e-8 and ls <= 1e-8 and d_common <= 1e-9 and d_common_p <= 1e-9 and d_orig <= 1e-9
                    and abs(ci["ORIGINAL_linear_share_x"] - 0.8148) < 1e-4 and abs(ci["ORIGINAL_linear_share_y"] - 0.9012) < 1e-4)
    (OUT / "control_i_roi.json").write_text(json.dumps(ci, indent=1), encoding="utf-8")
    # ---- reading
    synth = json.loads((OUT / "synthetic_control.json").read_text(encoding="utf-8"))
    ctl_i = bool(ci["ok"] and json.loads((OUT / "control_i_voxel.json").read_text(encoding="utf-8"))["ok"])
    ctl_ii = bool(synth["pass_all"])
    R = {"control_i_pass": ctl_i, "control_ii_pass": ctl_ii, "variants": {}}
    for v in P.VARIANTS:
        if v == "raw": continue
        r = dict(rho=S[v]["slope_x"]["pooled_per_ms"] / S["raw"]["slope_x"]["pooled_per_ms"], pooled=S[v]["slope_x"]["pooled_per_ms"],
                 pooled_raw=S["raw"]["slope_x"]["pooled_per_ms"], by_participant=S[v]["slope_x"]["by_participant_per_ms"],
                 by_participant_raw=S["raw"]["slope_x"]["by_participant_per_ms"])
        r["category"] = category(r); r.update(boot_ratio(SL["raw"], SL[v]))
        R["variants"][v] = r
    prim = R["variants"][P.PRIMARY]["category"]
    R["primary_category"] = prim
    cats = {v: R["variants"][v]["category"] for v in R["variants"]}
    R["depends_on_sigma"] = bool(cats["kb_L1"] != cats["kb_L1_s08"] or cats["kb_L1"] != cats["kb_L1_s125"])
    R["final_reading"] = ("no reading - reproduction failed" if not ctl_i else "no reading - correction not validated" if not ctl_ii
                          else (prim + (" (but depends on sigma within +-25 %)" if R["depends_on_sigma"] else "")))
    (OUT / "reading.json").write_text(json.dumps(R, indent=1), encoding="utf-8")
    (OUT / "outcomes.json").write_text(json.dumps(S, indent=1, default=float), encoding="utf-8")
    (OUT / "runtime_step5.json").write_text(json.dumps(dict(wall_s=time.time() - t0)), encoding="utf-8")
    print(R["final_reading"], json.dumps(cats, indent=1))
