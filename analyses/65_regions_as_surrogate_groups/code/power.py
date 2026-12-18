"""Power simulation — runs before the plan is frozen. Uses: multi-TE slopes (independent data) · ON-H session list (metadata) · Tong variance components from stats/out/c_results.json.
Does not read the ROI result values of ON-H · Tong (except the list of ROI unit names)."""
import common as C, numpy as np, json, itertools
rng = np.random.default_rng(C.SEED)
cr = C.read_json(C.X15 / "stats/out/c_results.json", "Tong variance components (x)")["negctrl"]["x"]["sd_components"]
SD_CR, SD_RES = cr["cr"], cr["residual"]
S, _ = C.wong_slopes("COMMON")
beta = S.mean(0)
eps_sd = float(np.sqrt(np.nanmean(np.nanvar(S, 0, ddof=1)) / 3))      # per-unit error SD of the 3-participant mean slope (between-participant variance / 3)
by = C.onh_design(); subs = sorted(set().union(*by.values())); sidx = {s: i for i, s in enumerate(subs)}
pt = C.pair_table(by)
def subsets(pt):
    a = [p for p in pt if p["dTE"] > 0]
    b = [p for p in pt if p["dTE"] >= 4 and p["same_vendor"]]
    return dict(a_all=a, b_within_vendor=b)
SUB = subsets(pt)
def simulate(pairs, a_true, k_cr, scen, nsim=400, nperm=500):
    bs, ps = [], []
    for _ in range(nsim):
        tau = a_true * (beta + (rng.normal(0, eps_sd, 27) if scen == "B_truth_differs_from_estimate" else 0))
        c = {q: rng.normal(0, SD_CR * k_cr, 27) for q in C.ACQS}
        A = {q: np.full((len(subs), 27), np.nan) for q in C.ACQS}
        for q in C.ACQS:
            for s in by[q]:
                A[q][sidx[s]] = C.ACQ_TE[q] * tau + c[q] + rng.normal(0, SD_RES, 27)
        Delta = []; dTE = []
        for p in pairs:
            Delta.append(C.pair_delta(A[p["long"]], A[p["short"]], np.ones(len(subs)))); dTE.append(p["dTE"])
        Delta = np.array(Delta); dTE = np.array(dTE)
        b = C.slope_b(Delta, dTE, beta)
        null = C.perm_slopes(Delta, dTE, C.perm_betas(beta, nperm, rng))
        bs.append(b); ps.append(C.pvalue_upper(b, null))
    bs = np.array(bs); ps = np.array(ps)
    return dict(mean_b=float(bs.mean()), sd_b=float(bs.std(ddof=1)), power_p05=float((ps < 0.05).mean()),
                frac_interval_excludes_0_and_includes_1=float(((bs - 1.96 * bs.std(ddof=1) > 0) & (bs + 1.96 * bs.std(ddof=1) > 1) & (bs - 1.96 * bs.std(ddof=1) < 1)).mean()))
out = dict(inputs=dict(sd_cr_tong_x=SD_CR, sd_res_tong_x=SD_RES, between_unit_sd_slope_per_ms=float(beta.std(ddof=1)), slope_estimate_error_sd=eps_sd,
                       n_pairs={k: len(v) for k, v in SUB.items()}, pairs={k: [(p["long"], p["short"], p["dTE"], p["n_common"]) for p in v] for k, v in SUB.items()}), results={})
for name, pairs in SUB.items():
    for k_cr in (1.0, 2.0):
        for scen in ("A_truth_equals_estimate", "B_truth_differs_from_estimate"):
            for a in (0.0, 1.0):
                key = f"{name}|k_cr={k_cr}|{scen}|a={a}"
                out["results"][key] = simulate(pairs, a, k_cr, scen)
                print(key, out["results"][key], flush=True)
(C.OUT / "power.json").write_text(json.dumps(out, indent=1, ensure_ascii=False))
