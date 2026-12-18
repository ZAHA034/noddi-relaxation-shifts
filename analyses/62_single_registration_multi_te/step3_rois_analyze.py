"""RULES.md §3 · §4 · §5 — common mask · ROIs · analysis from wk/*.npz. Usage: python -B step3_rois_analyze.py"""
import json, sys, pathlib, time
import numpy as np
sys.dont_write_bytecode = True
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import mte_lib as L
mods = L.repo_modules(); JW, JT, lib, ROI, MT = mods
OUT = L.HERE / "out"; WK = L.HERE / "wk"
label_units = ROI.label_units(); unit_order = ROI.unit_order()
T0 = time.time()
D = {sb: {s: dict(np.load(WK / f"{sb}_{s}.npz")) for s in L.SERIES} for sb in L.SUBJECTS}
atlas = {sb: None for sb in L.SUBJECTS}
import nibabel as nib
ATL = np.asarray(nib.load(str(L.REPO / "prereg" / "artifacts" / "atlas" / "JHU-ICBM-labels-1mm.nii.gz")).dataobj).ravel()
valid = {sb: {s: L.valid_mask(D[sb][s]["brain"], D[sb][s]["f2valid"], D[sb][s]["extvalid"]) for s in L.SERIES} for sb in L.SUBJECTS}
VARIANTS = {"COMMON": dict(min_n=10), "REG_ONLY": dict(min_n=1), "COMMON_FA": dict(min_n=10), "COMMON_min1": dict(min_n=1)}
masks, rois, surv = {}, {}, {}
base = {sb: np.ones(len(D[sb]["TE62"]["idx"]), bool) for sb in L.SUBJECTS}        # the voxels in the npz are already B (skeleton ∩ label > 0)
for sb in L.SUBJECTS:
    idx = D[sb]["TE62"]["idx"]
    for s in L.SERIES: assert (D[sb][s]["idx"] == idx).all()
    lab = ATL[idx]
    C = L.common_mask(base[sb], [valid[sb][s] for s in L.SERIES])
    L.assert_is_intersection(C, base[sb], [valid[sb][s] for s in L.SERIES])
    assert (C == np.logical_and.reduce([valid[sb][s] for s in L.SERIES])).all()
    CFA = C & (D[sb]["TE62"]["dti_FA"] > 0.2)
    masks[sb] = dict(COMMON=C, COMMON_FA=CFA, COMMON_min1=C)
    for v, cfg in VARIANTS.items():
        rois.setdefault(v, {}).setdefault(sb, {})
        for s in L.SERIES:
            m = valid[sb][s] if v == "REG_ONLY" else masks[sb][v]
            cnt, means = L.label_stats({f: D[sb][s][f] for f in ("NDI", "FWF", "ODI")}, lab, m)
            rois[v][sb][s] = {"주": L.unit_table(cnt, means, label_units, unit_order, cfg["min_n"])}
    # (c) reproduction: reference series · its own valid mask · minimum 1 voxel → the stored roi_TE62.json
    wd = L.WORK / "wong" / sb
    cnt, means = L.label_stats({f: D[sb]["TE62"][f] for f in ("NDI", "FWF", "ODI")}, lab, valid[sb]["TE62"])
    mine = L.unit_table(cnt, means, label_units, unit_order, 1)
    stored = json.loads(L.logread(wd / "roi_TE62.json", "stored ROI for repro (c)").read_text(encoding="utf-8"))["주"]
    worst = 0.0
    for u in unit_order:
        assert mine[u]["화소"] == stored[u]["화소"], (sb, u)
        for f in ("NDI", "FWF", "ODI"):
            a, b = mine[u][f], stored[u][f]
            if (a is None) != (b is None): worst = float("inf")
            elif a is not None: worst = max(worst, abs(a - b) / max(1.0, abs(b)))
    surv.setdefault("repro_c", {})[sb] = dict(max_rel_diff=worst, ok=bool(worst <= 1e-6))
    # survival report
    unit_n = lambda r: sum(1 for u in unit_order if r["주"][u]["NDI"] is not None)
    surv.setdefault("by_subject", {})[sb] = dict(
        B_voxels=int(base[sb].sum()), common_voxels=int(C.sum()), common_fa_voxels=int(CFA.sum()),
        valid_voxels_by_series={s: int(valid[sb][s].sum()) for s in L.SERIES},
        original_pipeline_voxels_by_series={s: int(sum(json.loads((wd / ("own_" + s if s != "TE62" else "") / f"roi_{s}.json").read_text(encoding="utf-8"))["주"][u]["화소"] for u in unit_order)) for s in L.SERIES},
        labels_alive={v: int(sum(1 for i in range(48) if (valid[sb]["TE62"] if v == "REG_ONLY" else masks[sb][v])[(lab == i + 1)].sum() >= VARIANTS[v]["min_n"])) for v in VARIANTS},
        units_alive={v: unit_n(rois[v][sb]["TE62"]) for v in VARIANTS},
        units_per_series_REG_ONLY={s: unit_n(rois["REG_ONLY"][sb][s]) for s in L.SERIES},
        voxels_per_unit_COMMON={u: rois["COMMON"][sb]["TE62"]["주"][u]["화소"] for u in unit_order},
        removed_by_common_vs_ref_valid=int(valid[sb]["TE62"].sum() - C.sum()),
        # which series trims the common mask most: the number of voxels gained when that series is left out
        gain_if_series_dropped={s: int(np.logical_and.reduce([valid[sb][t] for t in L.SERIES if t != s]).sum() - C.sum()) for s in L.SERIES})
    # downstream alignment check B (FA) — on the common-mask voxels
    ref = D[sb]["TE62"]["FA_orig"][C]
    surv.setdefault("alignment_B_fa", {})[sb] = {s: dict(
        r_new=float(np.corrcoef(ref, D[sb][s]["FA_new"][C])[0, 1]), r_orig_route=float(np.corrcoef(ref, D[sb][s]["FA_orig"][C])[0, 1]),
        mad_new=float(np.mean(np.abs(ref - D[sb][s]["FA_new"][C]))), mad_orig_route=float(np.mean(np.abs(ref - D[sb][s]["FA_orig"][C])))) for s in L.SERIES if s != "TE62"}
if not all(v["ok"] for v in surv["repro_c"].values()):
    (OUT / "step3_survival.json").write_text(json.dumps(surv, indent=1, ensure_ascii=False)); sys.exit("⛔ 재현 (c) 실패 — RULES §1")
# save ROIs + analysis
res = {}
for v in VARIANTS:
    for sb in L.SUBJECTS:
        d = OUT / f"roi_{v}" / sb; d.mkdir(parents=True, exist_ok=True)
        for s in L.SERIES: (d / f"roi_{s}.json").write_text(json.dumps(rois[v][sb][s], ensure_ascii=False, indent=1), encoding="utf-8")
    res[v] = L.analyze(rois[v], mods)
    (OUT / f"analysis_{v}.json").write_text(json.dumps(res[v], indent=1, ensure_ascii=False, default=float), encoding="utf-8")
orig = json.loads((OUT / "orig_analysis.json").read_text(encoding="utf-8"))
(OUT / "step3_survival.json").write_text(json.dumps(surv, indent=1, ensure_ascii=False), encoding="utf-8")

# ── summary table ─────────────────────────────────────────────────────────────────
def summ(a, name):
    p = a["pairs"]; pr = p["TE62-TE132"]
    pairs = [k for k in p if k != "TE62-TE132"]
    below = [k for k in pairs if p[k]["x-raw_ndi"]["hi"] < 0]; above = [k for k in pairs if p[k]["x-raw_ndi"]["lo"] > 0]
    return dict(name=name,
        linear={c: dict(share=a["linearity"][c]["share"], n_linear=a["linearity"][c]["n_linear"], n=a["linearity"][c]["n"],
                        by_subject={sb: a["linearity"][c]["by_subject"][sb]["share"] for sb in a["linearity"][c]["by_subject"]},
                        s_rt={sb: a["linearity"][c]["by_subject"][sb]["s_rt"] for sb in a["linearity"][c]["by_subject"]}) for c in ("x", "y", "odi")},
        odi_range_over_repeat={sb: v["te_range_median"] / v["repeat_abs_diff_median"] for sb, v in a["odi_range"].items()},
        share_62_132={sc: pr[sc] for sc in L.SCALES}, n_units_62_132=pr["n_units"], x_minus_raw=pr["x-raw_ndi"], y_minus_logit_fiso=pr["y-logit_fiso"],
        other27_x_minus_raw=dict(n_below0=len(below), n_above0=len(above), n_pairs=len(pairs), diff_min=min(p[k]["x-raw_ndi"]["diff"] for k in pairs), diff_max=max(p[k]["x-raw_ndi"]["diff"] for k in pairs)),
        scale_models={sb: dict(ss_raw=v["ss_raw"], ss_logit=v["ss_logit"], raw_better=bool(v["ss_raw"] < v["ss_logit"])) for sb, v in a["scale_models_62_132"].items()},
        s_rt_corrected_x_62_132={sb: a["s_rt_corrected"]["x"][sb]["s"] for sb in a["s_rt_corrected"]["x"]})
def flips(a, b, c):
    """Original (a) → variant (b): linear ↔ curved flips within the same (participant · ROI unit)."""
    fa, fb = a["linearity"][c]["flags"], b["linearity"][c]["flags"]
    lc = cl = both = 0
    for sb in fa:
        for u in set(fa[sb]) & set(fb.get(sb, {})):
            if fa[sb][u] and not fb[sb][u]: lc += 1
            if (not fa[sb][u]) and fb[sb][u]: cl += 1
    return dict(linear_to_curved=lc, curved_to_linear=cl, n_common_units=sum(len(set(fa[sb]) & set(fb.get(sb, {}))) for sb in fa))
S = {"ORIGINAL": summ(orig, "ORIGINAL (own-FA 정합 · 계열별 마스크)")}
for v in VARIANTS:
    S[v] = summ(res[v], v); S[v]["flips_vs_original"] = {c: flips(orig, res[v], c) for c in ("x", "y", "odi")}
(OUT / "summary.json").write_text(json.dumps(S, indent=1, ensure_ascii=False, default=float), encoding="utf-8")
(OUT / "runtime_step3.json").write_text(json.dumps(dict(wall_s=time.time() - T0)), encoding="utf-8")
print(json.dumps({k: dict(lin={c: round(v["linear"][c]["share"], 4) for c in v["linear"]}, s62_132={k2: round(v["share_62_132"][k2], 4) for k2 in ("raw_ndi", "x")}, xr=v["x_minus_raw"]) for k, v in S.items()}, ensure_ascii=False, indent=1))
