"""PLAN §6 (i) — loader reproduction · identity checks. Result out/controls_i.json."""
import common as C, numpy as np, json, math, itertools
import delta_tau as DT, analysis as AN
out = {}
# --- Tong size-test share (x) ---
values = {}; rep = {}
JT = C.JT
for cen in C.L0.CENT:
    values[cen] = {sb: JT.unit_coords(C.read_json(C.WORK / "tong" / f"{sb}_ses-{cen}r1" / "roi.json", "repro tong")) for sb in C.L0.SUBS_T}
for sb in C.L0.SUBS_T:
    rep[sb] = [JT.unit_coords(C.read_json(C.WORK / "tong" / f"{sb}_{ses}" / "roi.json", "repro tong rep")) for ses in JT.REPEATS]
res = JT.judge(values, rep)
stored = C.read_json(C.X15 / "stats/out/ab_results.json", "stored tong")["tong_pooled_full"]
out["tong_x_ratio"] = dict(mine=res["T_B"]["x"]["ratio"], stored=stored["x"], ok=abs(round(res["T_B"]["x"]["ratio"], 5) - stored["x"]) <= 6e-6, source="stats/out/ab_results.json: tong_pooled_full.x")
# --- multi-TE linear share ---
sm = C.read_json(C.X15 / "mte/out/summary.json", "stored mte summary")
for var in ("ORIGINAL", "COMMON"):
    data = {}
    for sb in C.R.WONG_SUBJECTS:
        data[sb] = {}
        if var == "ORIGINAL":
            wd = C.WORK / "wong" / sb; own = set(C.read_json(wd / "DONE.json", "wong DONE")["따로_정합"])
        for s in C.R.WONG_SERIES:
            p = (C.X15 / "mte/out/roi_COMMON" / sb / f"roi_{s}.json") if var == "COMMON" else ((wd / f"own_{s}" if s in own else wd) / f"roi_{s}.json")
            data[sb][s] = JT.unit_coords(C.read_json(p, f"repro wong {var}"))
    w = C.JW.judge(data)
    mine = w["overall"]["x"]["linear_ratio"]; st = sm[var]["linear"]["x"]
    out[f"wong_x_linear_share_{var}"] = dict(mine=mine, n=w["overall"]["x"]["n"], stored=st["share"], stored_n_linear=st["n_linear"], ok=abs(mine - st["share"]) < 1e-9, source=f"mte/out/summary.json: {var}.linear.x.share")
# --- ON-H: FISO pair values (scanner pairs) · independent recomputation of the x array ---
ref = C.read_json(C.WORK / "onharmony/pairs/onh_pairs.json", "stored onh pairs")
sess = C.onh_session_list()
out["n_sessions_used"] = len(sess)
F = {d: {} for d in DT.DEVICES}
maxdiff = 0.0; bad_x = 0; n_x = 0
for sub, ses in sess:
    roi = C.read_json(C.WORK / "onharmony" / f"{sub}_{ses}" / "roi.json", "onh")
    dev = C.R.device_of(ses)
    F[dev][sub] = AN.unit_values(roi, "FWF", "logit", "주")
    v = C.roi_vals(roi)
    for u, row in roi["주"].items():
        if all(row.get(k) is not None and math.isfinite(row[k]) for k in ("NDI", "FWF", "ODI")):
            n = min(max(row["NDI"], 1e-4), 1 - 1e-4); x = math.log(n / (1 - n))
            n_x += 1
            if abs(x - v[u][0]) > 1e-12 or abs(row["NDI"] - v[u][1]) > 1e-12: bad_x += 1
out["onh_x_recompute"] = dict(n_units_checked=n_x, n_mismatch=bad_x, ok=bad_x == 0)
# array alignment check: whether the values from load_onh equal the values of the same session (three at random) [translation note: the code below draws 12 sessions]
subs, A = C.load_onh((0, 1))
rng = np.random.default_rng(1)
chk = 0
for sub, ses in [sess[i] for i in rng.choice(len(sess), 12, replace=False)]:
    roi = C.read_json(C.WORK / "onharmony" / f"{sub}_{ses}" / "roi.json", "onh")
    v = C.roi_vals(roi); a = C.acq_of(sub, ses)
    assert np.allclose(A[0][a][subs.index(sub)], C.vec(v, 0), equal_nan=True); chk += 1
out["onh_array_alignment_sessions_checked"] = chk
pairs_stored = ref["main"]["pairs"]
mx = 0.0; nn = 0
for k, (i, j) in enumerate(DT.PAIRS):
    a, b = DT.DEVICES[i], DT.DEVICES[j]
    subs_c = sorted(set(F[a]) & set(F[b]))
    by = []
    for u in sorted(set().union(*[set(F[a][s]) for s in F[a]])):
        d = [F[b][s][u] - F[a][s][u] for s in subs_c if u in F[a][s] and u in F[b][s]]
        if d: by.append(float(np.median(d)))
    val = float(np.median(by)) if by else None
    st = pairs_stored[k]["fiso"]
    if val is not None and st is not None:
        mx = max(mx, abs(val - st)); nn += 1
out["onh_fiso_pairs"] = dict(n_compared=nn, max_abs_diff=mx, ok=(mx < 1e-9 and nn >= 19), source="onh_pairs.json: main.pairs[*].fiso")
# --- check that the slope definitions are equivalent ---
rng = np.random.default_rng(2); Dl = rng.normal(size=(3, 27)); Dl[1, 5] = np.nan; be = rng.normal(size=27); t = np.array([5., 10., 20.])
out["slope_equivalence"] = dict(unit_form=C.slope_b(Dl, t, be), pair_form=C.slope_b_pairs(Dl, t, be), ok=abs(C.slope_b(Dl, t, be) - C.slope_b_pairs(Dl, t, be)) < 1e-9)
# permutation vectorization check
bp = C.perm_betas(be, 5, rng)
out["perm_vectorised_equals_loop"] = dict(ok=bool(np.allclose(C.perm_slopes(Dl, t, bp), [C.slope_b(Dl, t, bp[i]) for i in range(5)])))
out["all_ok"] = all(v["ok"] for v in out.values() if isinstance(v, dict) and "ok" in v)
(C.OUT / "controls_i.json").write_text(json.dumps(out, indent=1, ensure_ascii=False, default=float))
print(json.dumps(out, indent=1, default=float))
