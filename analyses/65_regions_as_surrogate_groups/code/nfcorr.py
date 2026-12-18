"""A5 — sensitivity of the slopes to noise-floor correction (exploratory). out/nfcorr_results.json. Reads only the corrected ROI tables (derived values) in nf/out/roi_<variant>."""
import common as C, pipeline as P, numpy as np, json, time
from scipy import stats as sps
rng = np.random.default_rng(C.SEED + 5)
NF = C.X15 / "nf" / "out"
VAR = {"raw": None, "kb_L1_primary": "roi_kb_L1", "kb_L1_s125": "roi_kb_L1_s125", "kb_L1_s08": "roi_kb_L1_s08", "kb_L4": "roi_kb_L4"}
def slopes(dirname):
    S = np.full((3, 27), np.nan)
    for i, sb in enumerate(C.R.WONG_SUBJECTS):
        for j, u in enumerate(C.units()):
            v = []
            for t in C.JW.TES:
                p = (C.X15 / "mte/out/roi_COMMON" / sb / f"roi_TE{t}.json") if dirname is None else NF / dirname / sb / f"roi_TE{t}.json"
                d = C.roi_vals(C.read_json(p, f"A5 slope {dirname} {sb} TE{t}"))
                v.append(d[u][0] if u in d else np.nan)
            if np.isfinite(v).all(): S[i, j] = np.polyfit(C.TES_W - 97.0, v, 1)[0]
    return S
S = {k: slopes(d) for k, d in VAR.items()}
beta = {k: v.mean(0) for k, v in S.items()}
# ROI unit level · SNR
Sx0, Wc = C.wong_slopes("COMMON", 0)
level_x = np.array([np.mean([np.mean([Wc[sb][t][u][0] for t in C.JW.TES]) for sb in C.R.WONG_SUBJECTS]) for u in C.units()])
level_ndi = np.array([np.mean([np.mean([Wc[sb][t][u][1] for t in C.JW.TES]) for sb in C.R.WONG_SUBJECTS]) for u in C.units()])
us = C.read_json(NF / "unit_signal.json", "unit signal"); sg = C.read_json(NF / "sigma.json", "sigma")["series"]
snr = np.zeros(27)
for sb in C.R.WONG_SUBJECTS:
    s2 = np.array([np.mean([us[sb][s][u]["raw_S2000"] for s in ("TE132", "TE132R2")]) for u in C.units()])
    sig = np.mean([sg[sb][s]["sigma_E1"] for s in ("TE132", "TE132R2")])
    snr += s2 / sig / 3
out = dict(slope_summary={k: dict(pooled_mean=float(np.nanmean(v)), between_unit_sd=float(beta[k].std(ddof=1)), by_participant_mean=[float(np.nanmean(r)) for r in S[k]]) for k, v in S.items()})
def cor(a, b): return dict(pearson=float(np.corrcoef(a, b)[0, 1]), spearman=float(sps.spearmanr(a, b)[0]))
out["correlations"] = {k: dict(with_uncorrected_raw=cor(beta[k], beta["raw"]), with_level_ndi=cor(beta[k], level_ndi), with_level_x=cor(beta[k], level_x), with_snr=cor(beta[k], snr)) for k in beta}
out["raw_vs_stored_COMMON_beta_max_abs_diff"] = float(np.abs(beta["raw"] - Sx0.mean(0)).max())
subs, A = C.load_onh((0,)); by = C.onh_design(); pt = C.pair_table(by); nsub = len(subs)
tup = lambda p: (p["long"], p["short"], p["dTE"], p["n_common"])
SUB = dict(b=[tup(p) for p in pt if p["dTE"] >= 4 and p["same_vendor"]], a=[tup(p) for p in pt if p["dTE"] > 0])
res = {}; t0 = time.time()
for k in beta:
    for sn, pairs in SUB.items():
        r = P.run(A[0], pairs, beta[k], rng, nsub, S_wong=S[k], level=level_x)
        r.pop("b_pairs_check", None); res[f"{k}|{sn}"] = r
        print(k, sn, round(r["b"], 3), r["boot_b_ci95"], r["perm_p_b_onesided"], round(time.time() - t0), flush=True)
out["onh"] = res
# Tong placebo (x values, each slope vector)
T, _ = C.load_tong((0,)); ONH_TES = np.array(sorted(C.ACQ_TE.values()))
import itertools
pz = [(j, i, 0.0, 3) for i, j in itertools.combinations(range(10), 2)]
Dl = P.deltas({c: T[0][:, c, :] for c in range(10)}, pz, np.ones(3)); pl = {}
for k in beta:
    n_, sxy, sxx = P.sxy_sxx(Dl, beta[k]); bp = []
    for _ in range(2000):
        te = rng.choice(ONH_TES, 10, replace=True); t = np.array([te[p[0]] - te[p[1]] for p in pz], float)
        if (t != 0).any(): bp.append(P.b_from(n_, sxy, sxx, t))
    pl[k] = dict(sd=float(np.std(bp)), q=[float(np.percentile(bp, 2.5)), float(np.percentile(bp, 97.5))])
out["tong_placebo"] = pl
(C.OUT / "nfcorr_results.json").write_text(json.dumps(out, indent=1, default=float))
