"""ON-Harmony positive test (PLAN §3–§4). Result out/onh_results.json."""
import common as C, pipeline as P, numpy as np, json, time
rng = np.random.default_rng(C.SEED)
t0 = time.time()
Sx, Wc = C.wong_slopes("COMMON", 0); Sx_o, _ = C.wong_slopes("ORIGINAL", 0)
Sn, _ = C.wong_slopes("COMMON", 1)
beta = {"x_COMMON": Sx.mean(0), "x_ORIGINAL": Sx_o.mean(0), "ndi_COMMON": Sn.mean(0)}
level_x = np.array([np.mean([np.mean([Wc[sb][t][u][0] for t in C.JW.TES]) for sb in C.R.WONG_SUBJECTS]) for u in C.units()])
subs, A = C.load_onh((0, 1))
by = C.onh_design(); pt = C.pair_table(by)
def tup(p): return (p["long"], p["short"], p["dTE"], p["n_common"])
SUBS = dict(
    b=[tup(p) for p in pt if p["dTE"] >= 4 and p["same_vendor"]],
    a=[tup(p) for p in pt if p["dTE"] > 0],
    c=[tup(p) for p in pt if p["dTE"] < 4],
)
SUBS["complement_cross_vendor_dTE_ge4"] = [tup(p) for p in pt if p["dTE"] >= 4 and not p["same_vendor"]]
out = dict(design=dict(subjects=len(subs), n_by_acq={a: len(v) for a, v in by.items()}, te=C.ACQ_TE, vendor=C.ACQ_VENDOR,
                       subsets={k: v for k, v in SUBS.items()}, all_pairs=pt),
           reliability=dict(slope_corr_between_participants_COMMON=np.corrcoef(Sx).tolist(), slope_corr_between_participants_ORIGINAL=np.corrcoef(Sx_o).tolist()))
rs = [np.corrcoef(Sx)[i, j] for i in range(3) for j in range(i + 1, 3)]; rbar = float(np.mean(rs))
out["reliability"]["mean_pairwise_r_COMMON"] = rbar; out["reliability"]["spearman_brown_3_mean_COMMON"] = 3 * rbar / (1 + 2 * rbar)
out["beta_summary"] = {k: dict(sd=float(v.std(ddof=1)), mean=float(v.mean()), values=dict(zip(C.units(), map(float, v)))) for k, v in beta.items()}
out["beta_corr_COMMON_vs_ORIGINAL"] = float(np.corrcoef(beta["x_COMMON"], beta["x_ORIGINAL"])[0, 1])
out["beta_corr_x_vs_level"] = float(np.corrcoef(beta["x_COMMON"], level_x)[0, 1])
nsub = len(subs); R = {}
def go(name, k, bkey, sub, full=True, lvl=None, S_w=None):
    R[name] = P.run(A[k], SUBS[sub], beta[bkey], rng, nsub, S_wong=S_w, level=lvl, full=full)
    print(name, {kk: (round(v, 4) if isinstance(v, float) else v) for kk, v in R[name].items() if kk in ("b", "boot_b_ci95", "perm_p_b_onesided", "rho_spearman_mean", "kendall_pooled")}, round(time.time() - t0), flush=True)
# main results (x)
go("x_b_COMMON_primary", 0, "x_COMMON", "b", True, level_x, Sx)
go("x_a_COMMON", 0, "x_COMMON", "a", True, level_x, Sx)
go("x_complement_COMMON", 0, "x_COMMON", "complement_cross_vendor_dTE_ge4", True, level_x, None)
go("x_c_COMMON_descriptive", 0, "x_COMMON", "c", False)
# E1: ORIGINAL slopes
go("x_b_ORIGINAL_E1", 0, "x_ORIGINAL", "b")
go("x_a_ORIGINAL_E1", 0, "x_ORIGINAL", "a")
# secondary: raw NDI
go("ndi_b_COMMON_secondary", 1, "ndi_COMMON", "b")
go("ndi_a_COMMON_secondary", 1, "ndi_COMMON", "a")
out["results"] = R
# E4: TE label permutation (a)
Delta_a = P.deltas(A[0], SUBS["a"], np.ones(nsub))
obs, nul = P.te_label_perm(Delta_a, C.ACQ_TE, SUBS["a"], beta["x_COMMON"])
out["E4_te_label_perm_a"] = dict(b_obs=float(obs), n_perm=int(len(nul)), p_onesided=float((nul >= obs).mean()), null_sd=float(nul.std()), null_q=[float(np.percentile(nul, 2.5)), float(np.percentile(nul, 97.5))])
# (c) sign-flip placebo
Dc = P.deltas(A[0], SUBS["c"], np.ones(nsub)); n_, sxy, sxx = P.sxy_sxx(Dc, beta["x_COMMON"])
import itertools
sg = np.array([P.b_from(n_, sxy, sxx, 20.0 * np.array(s)) for s in itertools.product([-1, 1], repeat=len(SUBS["c"]))])
out["c_sign_flip_placebo"] = dict(n=len(sg), sd=float(sg.std()), q=[float(np.percentile(sg, 2.5)), float(np.percentile(sg, 97.5))], note="fictitious |dTE|=20 ms, random sign, all 2^k signs; observed c-set slope with real dTE in results.x_c_COMMON_descriptive.b")
# size of D: participant-mean D · single-participant D
sd = {}
for sname, pairs in SUBS.items():
    for k, lab in ((0, "x"), (1, "ndi")):
        Dm = P.D_entries(P.deltas(A[k], pairs, np.ones(nsub)))
        Ds = P.single_participant_D(A[k], pairs)
        pred = None
        sd[f"{lab}_{sname}"] = dict(n_pairs=len(pairs), participant_mean_D=dict(mean=float(np.concatenate(Dm).mean()), sd=float(np.concatenate(Dm).std()), rms=float(np.sqrt((np.concatenate(Dm) ** 2).mean()))),
                                    single_participant_D=dict(mean=float(Ds.mean()), sd=float(Ds.std()), rms=float(np.sqrt((Ds ** 2).mean())), n=int(len(Ds))))
out["D_scale"] = sd
out["wall_s"] = time.time() - t0
(C.OUT / "onh_results.json").write_text(json.dumps(out, indent=1, ensure_ascii=False, default=float))
