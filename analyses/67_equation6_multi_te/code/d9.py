"""D9 — intra-neurite signal of Eq. (6) across TE in the public multi-TE series (plan ../PLAN.md, sha256 in ../PLAN.sha256).
    PYTHONDONTWRITEBYTECODE=1 <repo>/.venv/bin/python -I -B d9.py
Reads only the files listed in PLAN.md §2 (each read logged in ../read_log.jsonl); writes ../out/results.json and ../out/RESULTS.md.
"""
import sys
sys.dont_write_bytecode = True
import datetime, hashlib, importlib.util, json, math, pathlib

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent.parent
X15 = HERE.parents[1]
NF = X15 / "rev_v17q" / "nf"
MTE = X15 / "rev_v17q" / "mte"
WORK = pathlib.Path("data/remeasure")
REPO = pathlib.Path("<repo>")
ATLAS = REPO / "prereg" / "artifacts" / "atlas" / "JHU-ICBM-labels-1mm.nii.gz"
SERIES8 = ("TE62", "TE72", "TE82", "TE92", "TE102", "TE112", "TE122", "TE132")
TES = np.array([62, 72, 82, 92, 102, 112, 122, 132], float)
SUBJECTS = ("sub-01", "sub-02", "sub-03")
VARIANTS = ("kb_L1", "raw")
ROUTES = (("csf1500", 1500.0), ("none", None), ("csf1000", 1000.0), ("csf2000", 2000.0))
SIGNALS = ("Sin", "Sen", "St", "Siso")
READ_LOG = HERE / "read_log.jsonl"
CSF_MIN = 100


def logread(path, why=""):
    p = pathlib.Path(path)
    h = hashlib.sha256(p.read_bytes()).hexdigest()
    with open(READ_LOG, "a", encoding="utf-8") as fh:
        fh.write(json.dumps(dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
                                 path=str(p), sha256=h, why=why), ensure_ascii=False) + "\n")
    return p


def load_mte():
    sp = importlib.util.spec_from_file_location("mte_lib_ro", MTE / "mte_lib.py")
    m = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(m)
    return m


def signals(b0, ndi, fwf):
    t = b0 * (1.0 - fwf)
    return dict(Sin=t * ndi, Sen=t * (1.0 - ndi), St=t, Siso=b0 * fwf, NDI=ndi, FWF=fwf)


def slope_t2(ln_s, ln_ref, t2_ref):
    """OLS slope of ln S (optionally minus ln reference) on TE; R2 = -slope (+ 1/T2_ref when normalized); T2 = 1/R2 if R2 > 0."""
    y = ln_s - (ln_ref if ln_ref is not None else 0.0)
    b = np.polyfit(TES, y, 1)[0]
    r2 = -b + (1.0 / t2_ref if t2_ref else 0.0)
    return (1.0 / r2) if r2 > 0 else None, r2


def unit_series(M, ROI, vox, lab, C, label_units, unit_order):
    cnt, means = M.label_stats(vox, lab, C)
    return M.unit_table(cnt, means, label_units, unit_order, 10)


def csf_reference(sub, s):
    done = json.loads(logread(WORK / "wong" / sub / "DONE.json", "series folders").read_text(encoding="utf-8"))
    own = set(done["따로_정합"])
    sd = WORK / "wong" / sub / (f"own_{s}" if s in own else "")
    import nibabel as nib
    mk = np.asarray(nib.load(str(logread(sd / "nodif_brain_mask.nii.gz", "CSF ref: mask"))).dataobj) > 0
    b0 = np.asarray(nib.load(str(logread(sd / "b0_mean.nii.gz", "CSF ref: mean b0"))).dataobj, float)
    fw = np.asarray(nib.load(str(logread(sd / f"f2_{s}_FWF.nii.gz", "CSF ref: FWF"))).dataobj, float)
    sel = mk & (fw >= 0.9) & (b0 > 0) & np.isfinite(b0)
    n = int(sel.sum())
    return (float(np.median(b0[sel])) if n >= CSF_MIN else None), n


def analyse(units_by_sub, csf_by_sub):
    """units_by_sub[sub][series][unit] -> dict of signal means; csf_by_sub[sub][series] -> S_csf or None. Returns T2 tables per route."""
    out = {}
    for route, t2ref in ROUTES:
        tab = {k: [] for k in SIGNALS}
        per_sub = {sub: {k: [] for k in SIGNALS} for sub in units_by_sub}
        nodecay = {k: 0 for k in SIGNALS}
        ratio = []
        na_subs = []
        for sub, U in units_by_sub.items():
            if t2ref:
                ref = [csf_by_sub[sub].get(s) for s in SERIES8]
                if any(r is None for r in ref):
                    na_subs.append(sub)
                    continue
                lref = np.log(np.array(ref))
            else:
                lref = None
            for u in U[SERIES8[0]]:
                vals = {k: [U[s][u].get(k) for s in SERIES8] for k in SIGNALS}
                if any(v is None or not np.isfinite(v) or v <= 0 for k in SIGNALS for v in vals[k]):
                    continue
                t2s = {}
                for k in SIGNALS:
                    t2, r2 = slope_t2(np.log(np.array(vals[k])), lref, t2ref)
                    t2s[k] = t2
                    if t2 is None:
                        nodecay[k] += 1
                    else:
                        tab[k].append(t2)
                        per_sub[sub][k].append(t2)
                if t2s["Sin"] and t2s["Sen"]:
                    ratio.append(t2s["Sin"] / t2s["Sen"])
        def q(a):
            a = np.asarray(a, float)
            return dict(n=int(a.size), median=float(np.median(a)) if a.size else None,
                        q1=float(np.percentile(a, 25)) if a.size else None, q3=float(np.percentile(a, 75)) if a.size else None)
        out[route] = dict(pooled={k: q(v) for k, v in tab.items()}, nodecay=nodecay, ratio_in_en=q(ratio),
                          per_participant={sub: {k: q(v)["median"] for k, v in d.items()} for sub, d in per_sub.items()},
                          na_participants=na_subs)
    return out


def synthetic(M):
    """C2: exact signal-model units, known T2; a planted gain x1.2 at TE 102 in brain and CSF."""
    rng = np.random.default_rng(0)
    t2in, t2en, t2iso, t2csf = 82.5, 52.0, 1000.0, 1500.0
    res = {}
    for planted in (False, True):
        U = {s: {} for s in SERIES8}
        csf = {}
        nus, fs = rng.uniform(0.4, 0.7, 27), rng.uniform(0.02, 0.15, 27)
        for s, te in zip(SERIES8, TES):
            g = 1.2 if (planted and te == 102) else 1.0
            csf[s] = g * math.exp(-te / t2csf)
            for u in range(27):
                wi, we, wo = math.exp(-te / t2in), math.exp(-te / t2en), math.exp(-te / t2iso)
                nu, f = nus[u], fs[u]
                b0 = g * ((1 - f) * (nu * wi + (1 - nu) * we) + f * wo)
                ndi = nu * wi / (nu * wi + (1 - nu) * we)
                fwf = f * wo / (f * wo + (1 - f) * (nu * wi + (1 - nu) * we))
                U[s][f"u{u}"] = signals(b0, ndi, fwf)
        a = analyse({"syn": U}, {"syn": csf})
        res["planted_gain" if planted else "clean"] = dict(
            csf1500_in=a["csf1500"]["pooled"]["Sin"]["median"], csf1500_en=a["csf1500"]["pooled"]["Sen"]["median"],
            none_in=a["none"]["pooled"]["Sin"]["median"], none_en=a["none"]["pooled"]["Sen"]["median"])
    c = res["clean"]; p = res["planted_gain"]
    ok = (abs(c["csf1500_in"] - t2in) <= 0.5 and abs(c["csf1500_en"] - t2en) <= 0.5 and abs(c["none_in"] - t2in) <= 0.5
          and abs(p["csf1500_in"] - t2in) <= 0.5 and abs(p["none_in"] - t2in) > 0.5)
    res["ok"] = bool(ok)
    return res


def main():
    M = load_mte()
    syn = synthetic(M)
    if not syn["ok"]:
        sys.exit(f"C2 synthetic control failed: {syn}")
    JW, JT, lib, ROI, MT = M.repo_modules()
    label_units, unit_order = ROI.label_units(), ROI.unit_order()
    import nibabel as nib
    ATL = np.asarray(nib.load(str(logread(ATLAS, "JHU labels"))).dataobj).ravel()
    units = {v: {} for v in VARIANTS}
    csf = {}
    c1_worst = 0.0
    for sub in SUBJECTS:
        D = {s: dict(np.load(logread(NF / "wk" / f"std_{sub}_{s}.npz", "voxel arrays"))) for s in SERIES8}
        N = {s: dict(np.load(logread(MTE / "wk" / f"{sub}_{s}.npz", "valid masks"))) for s in
             ("TE62", "TE72", "TE82", "TE92", "TE102", "TE112", "TE122", "TE132", "TE62R2", "TE132R2")}
        idx = D["TE62"]["idx"]
        assert all((D[s]["idx"] == idx).all() for s in SERIES8)
        valid = [M.valid_mask(N[s]["brain"], N[s]["f2valid"], N[s]["extvalid"]) for s in N]
        C = M.common_mask(np.ones(len(idx), bool), valid)
        lab = ATL[idx]
        csf[sub] = {}
        for s in SERIES8:
            ref, n = csf_reference(sub, s)
            csf[sub][s] = ref
            csf.setdefault("_n", {})[f"{sub}/{s}"] = n
        for v in VARIANTS:
            units[v][sub] = {}
            for s in SERIES8:
                vox = signals(D[s]["raw_S0"].astype(float), D[s][f"{v}_NDI"].astype(float), D[s][f"{v}_FWF"].astype(float))
                ut = unit_series(M, ROI, vox, lab, C, label_units, unit_order)
                units[v][sub][s] = ut
                stored = json.loads(logread(NF / "out" / f"roi_{v}" / sub / f"roi_{s}.json", "C1 stored ROI").read_text(encoding="utf-8"))["주"]
                for u, row in ut.items():
                    for k in ("NDI", "FWF"):
                        a, b = row.get(k), stored[u].get(k)
                        if a is None and b is None:
                            continue
                        c1_worst = max(c1_worst, abs(a - b))
    c1_ok = c1_worst <= 1e-6
    if not c1_ok:
        sys.exit(f"C1 failed: largest difference {c1_worst}")
    csf_n = csf.pop("_n")
    res = {v: analyse(units[v], csf) for v in VARIANTS}
    prim = res["kb_L1"]["csf1500"]
    route = "csf1500"
    if len(prim["na_participants"]) > 1:
        route = "none"
        prim = res["kb_L1"]["none"]
    tin, ten = prim["pooled"]["Sin"]["median"], prim["pooled"]["Sen"]["median"]
    reading = ("consistent with Eq. (6)" if (tin is not None and ten is not None and 60 <= tin <= 110 and ten < tin)
               else "not consistent")
    out = dict(plan_sha256=(HERE / "PLAN.sha256").read_text().split()[0], controls=dict(C1_max_abs_diff=c1_worst, C1_ok=c1_ok, C2=syn),
               csf_voxels=csf_n, csf_reference=csf, results=res, primary=dict(variant="kb_L1", route=route, T2_in=tin, T2_en=ten, reading=reading))
    (HERE / "out").mkdir(exist_ok=True)
    (HERE / "out" / "results.json").write_text(json.dumps(out, indent=1, default=float), encoding="utf-8")
    L = [f"# D9 results (plan sha256 {out['plan_sha256'][:12]}…)", "",
         f"Controls: C1 largest difference of unit NDI/FWF against the stored ROI tables {c1_worst:.2e} (ok {c1_ok}); "
         f"C2 synthetic {'passed' if syn['ok'] else 'FAILED'} (clean: T2,in {syn['clean']['csf1500_in']:.2f}, T2,en {syn['clean']['csf1500_en']:.2f} ms; "
         f"planted gain: normalized {syn['planted_gain']['csf1500_in']:.2f}, not normalized {syn['planted_gain']['none_in']:.2f} ms).",
         f"CSF reference voxels per participant × series: min {min(csf_n.values())}, max {max(csf_n.values())}.", "",
         f"**PRIMARY (kb_L1, {route}): T2,in {tin:.1f} ms, T2,en {ten:.1f} ms → {reading}.**", "",
         "| variant | route | T2,in median [IQR] | T2,en median [IQR] | T2,t | T2,iso | T2,in/T2,en | no decay (in/en/t/iso) | per participant T2,in |",
         "|---|---|---|---|---|---|---|---|---|"]
    for v in VARIANTS:
        for r, _ in ROUTES:
            a = res[v][r]
            pq = lambda k: (f"{a['pooled'][k]['median']:.1f} [{a['pooled'][k]['q1']:.1f}, {a['pooled'][k]['q3']:.1f}]"
                            if a['pooled'][k]['median'] is not None else "NA")
            pp = " · ".join(f"{x:.0f}" if x else "NA" for x in (a["per_participant"].get(s, {}).get("Sin") for s in SUBJECTS))
            rr = f"{a['ratio_in_en']['median']:.2f}" if a['ratio_in_en']['median'] else "NA"
            L.append(f"| {v} | {r} | {pq('Sin')} | {pq('Sen')} | {pq('St')} | {pq('Siso')} | {rr} | "
                     f"{a['nodecay']['Sin']}/{a['nodecay']['Sen']}/{a['nodecay']['St']}/{a['nodecay']['Siso']} | {pp} |")
    (HERE / "out" / "RESULTS.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
