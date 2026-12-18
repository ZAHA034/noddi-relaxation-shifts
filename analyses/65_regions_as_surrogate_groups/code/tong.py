"""Tong negative control · placebo slopes · planted-effect test (PLAN §5 · §6 ii). Result out/tong_results.json."""
import common as C, pipeline as P, numpy as np, json, time, itertools
rng = np.random.default_rng(C.SEED + 1)
t0 = time.time()
T, REP = C.load_tong((0, 1))
Sx, _ = C.wong_slopes("COMMON", 0); Sn, _ = C.wong_slopes("COMMON", 1)
beta = {"x": Sx.mean(0), "ndi": Sn.mean(0)}
nsub = 3
centres = list(range(10))
TEs_fict = lambda c: 68.0 + 30.0 * c / 9.0
pairs_fict = [(j, i, TEs_fict(j) - TEs_fict(i), 3) for i, j in itertools.combinations(centres, 2)]   # (long, short) = (j, i), j > i
pairs_zero = [(j, i, 0.0, 3) for i, j in itertools.combinations(centres, 2)]
out = {}
ONH_TES = np.array(sorted(C.ACQ_TE.values()))
for k, lab in ((0, "x"), (1, "ndi")):
    A = {c: T[k][:, c, :] for c in centres}
    Delta = P.deltas(A, pairs_zero, np.ones(nsub))
    ent = np.concatenate(P.D_entries(Delta)); Ds = P.single_participant_D(A, pairs_zero)
    # placebo: assign fictitious TEs, drawn at random (with replacement) from the ON-H TE values, to the 10 centers
    n_, sxy, sxx = P.sxy_sxx(Delta, beta[lab])
    bp = []
    for _ in range(2000):
        te = rng.choice(ONH_TES, 10, replace=True)
        t = np.array([te[p[0]] - te[p[1]] for p in pairs_zero], float)
        if (t != 0).any():
            bp.append(P.b_from(n_, sxy, sxx, t))
    bp = np.array(bp)
    # also the distribution of the single-participant placebo (one at a time): each of the 3 participants
    per_sub = []
    for s in range(3):
        As = {c: T[k][s:s + 1, c, :] for c in centres}
        Dl = P.deltas(As, pairs_zero, np.ones(1)); nn, a1, a2 = P.sxy_sxx(Dl, beta[lab])
        b_s = []
        for _ in range(1000):
            te = rng.choice(ONH_TES, 10, replace=True); t = np.array([te[p[0]] - te[p[1]] for p in pairs_zero], float)
            if (t != 0).any(): b_s.append(P.b_from(nn, a1, a2, t))
        per_sub.append(dict(sd=float(np.std(b_s)), q=[float(np.percentile(b_s, 2.5)), float(np.percentile(b_s, 97.5))]))
    out[f"{lab}_negative_control"] = dict(D_participant_mean=dict(mean=float(ent.mean()), sd=float(ent.std()), rms=float(np.sqrt((ent ** 2).mean())), n=int(len(ent))),
                                         D_single_participant=dict(mean=float(Ds.mean()), sd=float(Ds.std()), rms=float(np.sqrt((Ds ** 2).mean())), n=int(len(Ds))),
                                         placebo_b=dict(n=len(bp), mean=float(bp.mean()), sd=float(bp.std()), q=[float(np.percentile(bp, 2.5)), float(np.percentile(bp, 97.5))]),
                                         placebo_b_single_participant=per_sub)
# ON-H / Tong size ratio
onh = json.loads((C.OUT / "onh_results.json").read_text())
rat = {}
for lab in ("x", "ndi"):
    tong_s = out[f"{lab}_negative_control"]["D_single_participant"]["sd"]; tong_m = out[f"{lab}_negative_control"]["D_participant_mean"]["sd"]
    for sname in ("b", "a", "c", "complement_cross_vendor_dTE_ge4"):
        d = onh["D_scale"][f"{lab}_{sname}"]
        rat[f"{lab}_{sname}"] = dict(single_participant_sd_ratio=d["single_participant_D"]["sd"] / tong_s, participant_mean_sd_ratio=d["participant_mean_D"]["sd"] / tong_m,
                                     onh_single_sd=d["single_participant_D"]["sd"], onh_mean_sd=d["participant_mean_D"]["sd"], tong_single_sd=tong_s, tong_mean_sd=tong_m)
out["sd_ratio_onh_over_tong"] = rat
# --- planted effect (x, COMMON β) ---
def pipeline_run(Aset, nperm, nboot, fulldict=False):
    return P.run(Aset, pairs_fict, beta["x"], rng, nsub, nboot=nboot, nperm=nperm, nperm_k=0, nboot_k=0)
def plant(perm=None):
    bv = beta["x"] if perm is None else beta["x"][perm]
    return {c: T[0][:, c, :] + TEs_fict(c) * bv[None, :] for c in centres}
A0 = {c: T[0][:, c, :] for c in centres}
r_noise = P.run(A0, pairs_fict, beta["x"], rng, nsub, nboot=1000, nperm=5000, nperm_k=0, nboot_k=0)
r_plant = P.run(plant(), pairs_fict, beta["x"], rng, nsub, nboot=1000, nperm=5000, nperm_k=0, nboot_k=0)
diff = r_plant["b"] - r_noise["b"]
planted = dict(b_noise=r_noise["b"], b_planted=r_plant["b"], b_diff=diff, perm_p_planted=r_plant["perm_p_b_onesided"], perm_p_noise=r_noise["perm_p_b_onesided"],
               boot_ci_planted=r_plant["boot_b_ci95"], boot_ci_noise=r_noise["boot_b_ci95"],
               pass_diff=bool(0.95 <= diff <= 1.05), pass_p=bool(r_plant["perm_p_b_onesided"] < 0.05))
# 200 shuffles
bd = []; psh = []
dTEf = np.array([p[2] for p in pairs_fict])
for i in range(200):
    pi = rng.permutation(27)
    Ap = {c: TEs_fict(c) * beta["x"][pi][None, :] * np.ones((nsub, 1)) for c in centres}       # planted part only (no noise)
    Dl = P.deltas(Ap, pairs_fict, np.ones(nsub))
    b_only = C.slope_b(Dl, dTEf, beta["x"])
    nul = C.perm_slopes(Dl, dTEf, C.perm_betas(beta["x"], 1000, rng))
    bd.append(b_only); psh.append(C.pvalue_upper(b_only, nul))
bd = np.array(bd); psh = np.array(psh)
# the change b - b_noise in the full pipeline (with noise) is the same value too (linear) — 20 runs as a check
chk = []
for i in range(20):
    pi = rng.permutation(27)
    Ap = {c: T[0][:, c, :] + TEs_fict(c) * beta["x"][pi][None, :] for c in centres}
    chk.append(C.slope_b(P.deltas(Ap, pairs_fict, np.ones(nsub)), dTEf, beta["x"]) - r_noise["b"] - C.slope_b(P.deltas({c: TEs_fict(c) * beta["x"][pi][None, :] * np.ones((nsub, 1)) for c in centres}, pairs_fict, np.ones(nsub)), dTEf, beta["x"]))
shuffle = dict(mean_b_diff=float(bd.mean()), sd_b_diff=float(bd.std(ddof=1)), frac_p_lt_05=float((psh < 0.05).mean()), linearity_residual_max_abs=float(np.max(np.abs(chk))),
               pass_mean=bool(abs(bd.mean()) <= 0.05), pass_sd=bool(0.10 <= bd.std(ddof=1) <= 0.30), pass_frac=bool((psh < 0.05).mean() <= 0.10))
out["planted_control"] = dict(planted=planted, shuffle=shuffle, all_pass=bool(planted["pass_diff"] and planted["pass_p"] and shuffle["pass_mean"] and shuffle["pass_sd"] and shuffle["pass_frac"]))
out["wall_s"] = time.time() - t0
(C.OUT / "tong_results.json").write_text(json.dumps(out, indent=1, ensure_ascii=False, default=float))
print(json.dumps(out, indent=1, default=float))
