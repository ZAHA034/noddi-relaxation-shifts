"""(d) ON-Harmony pair tests — participant-level aggregation · participant bootstrap · leave one participant out. Post hoc · exploratory. Seed 20261128."""
import sys, json, math, warnings; sys.dont_write_bytecode=True
sys.path.insert(0, __file__.rsplit('/',1)[0])
warnings.filterwarnings("ignore")
import numpy as np, loaders as L
import analysis as AN, delta_tau as DT, fiso_sign as FS, rconfig as R
rng = np.random.default_rng(20261128)
OUT = "analyses/61_participant_level_statistics/out/d_results.json"
ref = json.load(open(L.WORK / "onharmony/pairs/onh_pairs.json"))
dropped = set(ref["sessions"]["dropped"]); excl = {f"{a}_{b}" for a, b in R.MAIN_EXCLUDE_ONH}
sess = [(a, b) for a, b in R.onh_sessions() if f"{a}_{b}" not in dropped and f"{a}_{b}" not in excl]
units = None; F = {d: {} for d in DT.DEVICES}; O = {d: {} for d in DT.DEVICES}
for sub, ses in sess:
    wd = L.WORK / "onharmony" / f"{sub}_{ses}"
    assert (wd / "DONE.json").exists()
    roi = json.loads((wd / "roi.json").read_text(encoding="utf-8"))
    dev = R.device_of(ses)
    F[dev][sub] = AN.unit_values(roi, "FWF", "logit", "주"); O[dev][sub] = AN.unit_values(roi, "ODI", "raw", "주")
    if units is None: units = list(roi["주"])
cnt = AN.common_counts(R.onh_sessions())
keep0 = [k for k, (i, j) in enumerate(DT.PAIRS) if cnt[frozenset((DT.DEVICES[i], DT.DEVICES[j]))]["judgeable"]]
rows = FS.device_rows(cnt)
s_design = DT.design_signs(cnt)
x1 = DT.magnitude_vector(rows, "fiso_max_abs_dlogit_L1")
x_odi = DT.pair_predictions_weighted(cnt, "L1")
s_ref = ref["s_ref_F2"]["by_unit"]
idx = DT.device_perm_index(); orient = DT.device_perm_orient()
SIGNMAT = s_design[idx] * orient            # (5040, 21) predicted signs under each permutation

def pair_vals(Fd, Od, subs_weight=None):
    """Fd[dev][sub] = {unit: val}. subs_weight: {sub: multiplicity} → for each ROI unit, instead of a weighted median, replicate by the multiplicity and take the median."""
    fv, ov = [], []
    for i, j in DT.PAIRS:
        a, b = DT.DEVICES[i], DT.DEVICES[j]
        subs = sorted(set(Fd[a]) & set(Fd[b]))
        if subs_weight is not None:
            subs_rep = [s for s in subs for _ in range(subs_weight.get(s, 0))]
        else:
            subs_rep = subs
        out = []
        for D, store in ((Fd, fv), (Od, ov)):
            by = {}
            for u in units:
                d = [D[b][s][u] - D[a][s][u] for s in subs_rep if u in D[a][s] and u in D[b][s]]
                by[u] = float(np.median(d)) if d else None
            vals = [v for v in by.values() if v is not None]
            store.append(dict(value=float(np.median(vals)) if vals else None, by_unit=by, n_sub=len(set(subs_rep))))
    return fv, ov

def stats_from(fv, ov, keep_ok=None):
    """Main statistics — keep = pairs that have a value (judgeable in the main analysis)."""
    keep = [k for k in keep0 if fv[k]["value"] is not None and (keep_ok is None or fv[k]["n_sub"] >= 1)]
    o = np.array([np.sign(v["value"]) if v["value"] is not None else np.nan for v in fv])
    yf = np.array([abs(v["value"]) if v["value"] is not None else np.nan for v in fv])
    S = DT.sign_perm_stats(s_design, o, keep)
    both = [k for k in keep if s_design[k] != 0 and o[k] != 0]
    agree = sum(1 for k in both if s_design[k] == o[k])
    sel = [k for k in keep if s_design[k] != 0]
    tau_f = DT.tau_b(x1[sel], yf[sel]) if len(sel) >= 2 else float("nan")
    yo = np.array([abs(v["value"]) if v["value"] is not None else np.nan for v in ov])
    tau_o = DT.tau_b(x_odi[keep], yo[keep])
    nlev = sum(AN.retest_level(ov[k]["by_unit"], s_ref)["retest_level"] for k in keep)
    return dict(S=float(S[0]), p_S=float((S >= S[0]).mean()), agree=agree, n_pred=len(both), tau_fiso=tau_f, tau_odi=tau_o, n_retest_level=int(nlev), n_pairs=len(keep))

res = {}
fv, ov = pair_vals(F, O)
# reproduction
ref_m = ref["main"]
base = stats_from(fv, ov)
res["reproduce"] = dict(mine=base, paper=dict(S=ref_m["fiso_sign"]["S"], p=ref_m["fiso_sign"]["p"], agree=ref_m["fiso_sign"]["agree"], n_pred=ref_m["fiso_sign"]["n_pairs"],
                                              tau_fiso=ref_m["fiso_tau_L1"]["tau"], tau_odi=ref_m["odi_a"]["tau"], n_retest_level=ref_m["odi_b"]["n_retest_level"]),
                        max_abs_pair_value_diff_fiso=float(max(abs(a["value"] - b["fiso"]) for a, b in zip(fv, ref_m["pairs"]) if a["value"] is not None)))
print(res["reproduce"], flush=True)
# participant-level signs
subs_all = sorted({s for d in F.values() for s in d})
pred_pairs = [k for k in keep0 if s_design[k] != 0]
per_part = {}
S_part_mat = np.full((len(subs_all), 21), np.nan)   # per-participant observed sign (when that participant has both scanners)
for si, sub in enumerate(subs_all):
    for k, (i, j) in enumerate(DT.PAIRS):
        a, b = DT.DEVICES[i], DT.DEVICES[j]
        if sub in F[a] and sub in F[b]:
            d = [F[b][sub][u] - F[a][sub][u] for u in units if u in F[a][sub] and u in F[b][sub]]
            S_part_mat[si, k] = np.sign(np.median(d))
obar = np.nanmean(S_part_mat, axis=0)         # mean participant sign per pair (−1..1)
keep = [k for k in keep0 if np.isfinite(obar[k])]
Sp = SIGNMAT[:, keep] @ obar[keep]
res["participant_level_sign"] = dict(S_part=float(Sp[0]), p_perm=float((Sp >= Sp[0]).mean()), n_perm=len(Sp),
                                     mean_agreement_over_8_predicted_pairs=float(np.mean([(np.nanmean(S_part_mat[:, k] == s_design[k]) if np.isfinite(S_part_mat[:, k]).any() else np.nan) for k in pred_pairs])),
                                     per_pair_participant_agreement={f"{DT.DEVICES[DT.PAIRS[k][0]]}~{DT.DEVICES[DT.PAIRS[k][1]]}": dict(pred=float(s_design[k]), n_part=int(np.isfinite(S_part_mat[:, k]).sum()),
                                                                     frac_agree=float(np.nanmean(S_part_mat[:, k] == s_design[k])), mean_obs_sign=float(obar[k])) for k in pred_pairs})
# agreement on the pairs each participant has (all participants · pairs): participant-level aggregation of the participant × pair scores
agr = np.array([[ (S_part_mat[si, k] == s_design[k]) if np.isfinite(S_part_mat[si, k]) else np.nan for k in pred_pairs] for si in range(len(subs_all))], float)
per_sub_rate = np.nanmean(agr, axis=1)
res["participant_level_sign"]["per_participant_agreement_rate_over_predicted_pairs"] = {s: (None if np.isnan(r) else float(r)) for s, r in zip(subs_all, per_sub_rate)}
ok = ~np.isnan(per_sub_rate)
from scipy.stats import binomtest, wilcoxon
res["participant_level_sign"]["participants_with_any_predicted_pair"] = int(ok.sum())
res["participant_level_sign"]["mean_of_participant_rates"] = float(per_sub_rate[ok].mean())
res["participant_level_sign"]["participants_rate_gt_0_5"] = int((per_sub_rate[ok] > 0.5).sum())
res["participant_level_sign"]["participants_rate_lt_0_5"] = int((per_sub_rate[ok] < 0.5).sum())
res["participant_level_sign"]["sign_test_p_one_sided_rate_gt_0_5"] = float(binomtest(int((per_sub_rate[ok] > 0.5).sum()), int((per_sub_rate[ok] != 0.5).sum()), 0.5, alternative="greater").pvalue)
# participant bootstrap
B = 4000; boot = []
for _ in range(B):
    draw = rng.integers(0, len(subs_all), len(subs_all)); w = {}
    for d_ in draw: w[subs_all[d_]] = w.get(subs_all[d_], 0) + 1
    a, b = pair_vals(F, O, w); boot.append(stats_from(a, b))
    if len(boot) % 500 == 0: print("boot", len(boot), flush=True)
def q(key): 
    v = np.array([b[key] for b in boot], float); v = v[np.isfinite(v)]; return dict(lo=float(np.quantile(v, .025)), hi=float(np.quantile(v, .975)), median=float(np.median(v)), n=len(v))
res["participant_bootstrap"] = dict(B=B, S=q("S"), agree_rate=None, tau_fiso=q("tau_fiso"), tau_odi=q("tau_odi"), n_retest_level=q("n_retest_level"),
                                    p_S_frac_below_0_05=float(np.mean([b["p_S"] < 0.05 for b in boot])), p_S_median=float(np.median([b["p_S"] for b in boot])),
                                    agree_frac=q_agree if False else None)
ar = np.array([b["agree"] / b["n_pred"] for b in boot if b["n_pred"] > 0]); res["participant_bootstrap"]["agree_rate"] = dict(lo=float(np.quantile(ar, .025)), hi=float(np.quantile(ar, .975)), median=float(np.median(ar)))
res["participant_bootstrap"]["n_retest_level_max"] = int(max(b["n_retest_level"] for b in boot))
res["participant_bootstrap"]["frac_boot_ODI_retest_level_ge_17_of_19"] = float(np.mean([b["n_retest_level"] >= 17 for b in boot]))
# leave one participant out
loo = {}
for sub in subs_all:
    w = {s: (0 if s == sub else 1) for s in subs_all}
    a, b = pair_vals(F, O, w); st = stats_from(a, b); loo[sub] = st
res["leave_one_participant_out"] = loo
res["leave_one_out_summary"] = dict(S_range=[min(v["S"] for v in loo.values()), max(v["S"] for v in loo.values())], p_S_range=[min(v["p_S"] for v in loo.values()), max(v["p_S"] for v in loo.values())],
                                    agree_range=[min(v["agree"] / max(v["n_pred"], 1) for v in loo.values()), max(v["agree"] / max(v["n_pred"], 1) for v in loo.values())],
                                    n_retest_range=[min(v["n_retest_level"] for v in loo.values()), max(v["n_retest_level"] for v in loo.values())],
                                    n_participants=len(subs_all))
# participant counts
res["design"] = dict(n_participants=len(subs_all), sessions_used=len(sess), n_pairs_judgeable=len(keep0), n_pairs_predicted=len(pred_pairs),
                     common_subjects_per_pair={f"{DT.DEVICES[i]}~{DT.DEVICES[j]}": cnt[frozenset((DT.DEVICES[i], DT.DEVICES[j]))]["n"] for i, j in DT.PAIRS},
                     n_distinct_participants_in_8_predicted_pairs=len({s for k in pred_pairs for s in set(F[DT.DEVICES[DT.PAIRS[k][0]]]) & set(F[DT.DEVICES[DT.PAIRS[k][1]]])}))
json.dump(res, open(OUT, "w"), ensure_ascii=False, indent=1)
print(json.dumps({k: res[k] for k in ("participant_level_sign", "participant_bootstrap", "leave_one_out_summary", "design")}, ensure_ascii=False, indent=1)[:6000])
