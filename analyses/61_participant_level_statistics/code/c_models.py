"""(c) mixed-effects models — post hoc · exploratory."""
import sys, json, math, warnings, time; sys.dont_write_bytecode=True
sys.path.insert(0, __file__.rsplit('/',1)[0])
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, loaders as L
import statsmodels.formula.api as smf
from scipy.stats import chi2, f as fdist
rng = np.random.default_rng(20261128)
OUT = "analyses/61_participant_level_statistics/out/c_results.json"
allu, X, RP, data, own = L.wong_arrays()
res = {"multite": {}, "negctrl": {}}

def vc_fit(df, fixed, vc, reml=True, maxiter=400):
    md = smf.mixedlm(fixed, df, groups=np.ones(len(df)), re_formula="0", vc_formula=vc)
    best = None
    for meth in (["lbfgs"], ["powell"], ["nm"]):
        try:
            r = md.fit(reml=reml, method=meth, maxiter=maxiter)
            if best is None or r.llf > best.llf: best = r
            if r.converged: break
        except Exception as e:
            continue
    return best

def comps(r, names):
    return {n: float(v) for n, v in zip(r.model.exog_vc.names, np.asarray(r.vcomp))} | {"residual": float(r.scale)}

# ---------- multi-TE ----------
rows = []
for p in range(3):
    for j in range(8):
        for u in range(27):
            rows.append((p, u, (L.TES[j] - 97) / 30.0) + tuple(X[p, j, u]))
D = pd.DataFrame(rows, columns=["part", "roi", "TEc", "x", "y", "ODI"])
D["pr"] = D.part * 100 + D.roi
for c in ("part", "roi", "pr"): D[c] = D[c].astype(str)
VC_M1 = {"p0": "0+C(part)", "p1": "0+C(part):TEc", "r0": "0+C(roi)"}
VC_M3 = {"p0": "0+C(part)", "p1": "0+C(part):TEc", "r0": "0+C(roi)", "r1": "0+C(roi):TEc", "pr0": "0+C(pr)", "pr1": "0+C(pr):TEc"}
VC_M3_nop1 = {k: v for k, v in VC_M3.items() if k != "p1"}
VC_M1_nop1 = {k: v for k, v in VC_M1.items() if k != "p1"}
def lrt_mix(l1, l0):
    d = max(2 * (l1 - l0), 0.0); return d, 0.5 * (chi2.sf(d, 1) if d > 0 else 1.0) + (0.5 if d == 0 else 0.0)
for co in ("x", "y", "ODI"):
    t0 = time.time(); out = {}
    for name, vc, vc0 in (("M1", VC_M1, VC_M1_nop1), ("M3", VC_M3, VC_M3_nop1)):
        r = vc_fit(D, f"{co} ~ TEc", vc, reml=True)
        ml1 = vc_fit(D, f"{co} ~ TEc", vc, reml=False)
        ml0 = vc_fit(D, f"{co} ~ TEc", vc0, reml=False)
        stat, p = lrt_mix(ml1.llf, ml0.llf)
        cv = comps(r, None)
        out[name] = dict(fixed_intercept=float(r.fe_params["Intercept"]), fixed_slope_per30ms=float(r.fe_params["TEc"]), se_slope=float(r.bse_fe["TEc"]),
                         variance_components=cv, sd_components={k: math.sqrt(max(v, 0)) for k, v in cv.items()},
                         LRT_part_slope_var=dict(stat=stat, p_mixture=p, llf_full_ML=float(ml1.llf), llf_reduced_ML=float(ml0.llf)),
                         converged=bool(r.converged))
    # two-stage: per-unit OLS slope (per 30 ms) → participant effect, ROI blocks
    tc = (np.array(L.TES) - 97) / 30.0
    slope = np.array([[np.polyfit(tc, X[p, :, u, ["x", "y", "ODI"].index(co)], 1)[0] for u in range(27)] for p in range(3)])  # (3,27)
    def msp(S):
        gm = S.mean(); pm = S.mean(1); rm = S.mean(0)
        ssp = 27 * ((pm - gm) ** 2).sum(); ssr = 3 * ((rm - gm) ** 2).sum(); sst = ((S - gm) ** 2).sum(); ssi = sst - ssp - ssr
        return ssp / 2, ssi / 52
    mp, mi = msp(slope); F = mp / mi
    Fp = []
    for _ in range(20000):
        S = np.take_along_axis(slope, np.argsort(rng.random((3, 27)), axis=0), axis=0)
        a, b = msp(S); Fp.append(a / b)
    Fp = np.array(Fp)
    out["two_stage"] = dict(participant_slope_means=slope.mean(1).tolist(), F=float(F), df=[2, 52], p_F=float(fdist.sf(F, 2, 52)), p_perm_within_ROI=float((np.sum(Fp >= F) + 1) / (len(Fp) + 1)),
                            sd_between_unit_slopes_within_participant=float(slope.std(1, ddof=1).mean()), unit_slope_sd_pooled=float(slope.std(ddof=1)))
    # reproduce the original method: common ROI mean → per-participant slope + line-fit SE → Q test of equal slopes
    mean_ts = X[:, :, :, ["x", "y", "ODI"].index(co)].mean(2)      # (3,8)
    te = np.array(L.TES, float)
    b, se = [], []
    for p in range(3):
        c, cov = np.polyfit(te, mean_ts[p], 1, cov=True); b.append(c[0]); se.append(math.sqrt(cov[0, 0]))
    b, se = np.array(b), np.array(se); w = 1 / se ** 2; bw = (w * b).sum() / w.sum(); Q = float((w * (b - bw) ** 2).sum())
    out["paper_style_Q_linefit_SE"] = dict(slopes_per_ms=b.tolist(), se_per_ms=se.tolist(), Q=Q, p=float(chi2.sf(Q, 2)))
    res["multite"][co] = out
    print(co, round(time.time() - t0), "s", flush=True)
# Q from only the numbers printed in the original article (retest SE) — for comparison
b = np.array([9.06, 8.20, 7.80]); 
for lab, se in (("line_fit_SE_quoted", [0.67, 0.63, 0.67]), ("repeat_SE_quoted_assuming_same_units", [0.17, 0.07, 0.21])):
    se = np.array(se); w = 1 / se ** 2; bw = (w * b).sum() / w.sum(); Q = float((w * (b - bw) ** 2).sum())
    res["multite"].setdefault("paper_quoted_Q", {})[lab] = dict(Q=Q, p=float(chi2.sf(Q, 2)))

# ---------- negative control ----------
units, V, REP = L.load_tong()
rows = [(p, c, u) + tuple(V[p, c, u]) for p in range(3) for c in range(10) for u in range(27) if np.isfinite(V[p, c, u]).all()]
N = pd.DataFrame(rows, columns=["part", "cen", "roi", "x", "y", "ODI"])
N["pr"] = N.part * 100 + N.roi; N["cp"] = N.cen * 100 + N.part; N["cr"] = N.cen * 1000 + N.roi
for c in ("part", "cen", "roi", "pr", "cp", "cr"): N[c] = N[c].astype(str)
VC_N = {"p": "0+C(part)", "r": "0+C(roi)", "pr": "0+C(pr)", "c": "0+C(cen)", "cp": "0+C(cp)", "cr": "0+C(cr)"}
s_ret = np.sqrt(np.nanmean(np.nanvar(REP, axis=1, ddof=1), axis=0))   # (27,3)
for k, co in enumerate(("x", "y", "ODI")):
    r = vc_fit(N, f"{co} ~ 1", VC_N, reml=True)
    full = vc_fit(N, f"{co} ~ 1", VC_N, reml=False)
    out = dict(n_rows=len(N), intercept=float(r.fe_params["Intercept"]), variance_components=comps(r, None), converged=bool(r.converged))
    out["sd_components"] = {a: math.sqrt(max(v, 0)) for a, v in out["variance_components"].items()}
    vcn = out["variance_components"]
    cen_tot = math.sqrt(max(vcn["c"], 0) + max(vcn["cp"], 0) + max(vcn["cr"], 0))
    out["center_total_sd"] = cen_tot
    out["median_retest_sd_c10_repeats"] = float(np.median(s_ret[:, k]))
    out["center_total_sd_over_median_retest_sd"] = cen_tot / out["median_retest_sd_c10_repeats"]
    out["center_common_sd_over_median_retest_sd"] = math.sqrt(max(vcn["c"], 0)) / out["median_retest_sd_c10_repeats"]
    out["residual_sd_over_median_retest_sd"] = math.sqrt(vcn["residual"]) / out["median_retest_sd_c10_repeats"]
    lr = {}
    for drop in (("c",), ("cp",), ("cr",), ("c", "cp", "cr")):
        red = vc_fit(N, f"{co} ~ 1", {a: b for a, b in VC_N.items() if a not in drop}, reml=False)
        d = max(2 * (full.llf - red.llf), 0.0)
        pm = 0.5 * chi2.sf(d, 1) if d > 0 and len(drop) == 1 else (chi2.sf(d, len(drop)) if d > 0 else 1.0)   # single component: 0.5 mixture · all three at once: χ²₃ (conservative)
        lr["+".join(drop)] = dict(stat=d, p=float(pm))
    out["LRT_drop"] = lr
    res["negctrl"][co] = out
    print("neg", co, flush=True)
json.dump(res, open(OUT, "w"), ensure_ascii=False, indent=1)
