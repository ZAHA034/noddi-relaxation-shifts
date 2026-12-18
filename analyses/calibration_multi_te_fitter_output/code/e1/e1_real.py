"""E1r on the participants' data (PLAN Section 4; phase 2 only: every participant file goes through e1lib.logread, which
refuses before the owner's approval line exists in read_log.jsonl).

Stages:  python -I -B e1_real.py gate [sub ...]   E1-L, E1-B, E1-S, E1-0, E1-m -> out/e1_gate.json, out/e1_synthetic.json
         python -I -B e1_real.py pilot            timing on sub-01 without any real-data joint fit -> out/e1_pilot.log
         python -I -B e1_real.py main             gate again, then (only if it passes) prep, model means and joint fits,
                                                  S-d, warps, summary -> out/e1_results.json, out/e1_runtime.json
Pools: spawn context, 3 processes, maxtasksperchild 1.
"""
from __future__ import annotations

import json
import math
import multiprocessing as mp
import pathlib
import resource
import shutil
import sys
import time

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402

import e1lib as L  # noqa: E402

NPROC = 3
CHUNK = 3000
MAPS = ("NDI", "FWF", "ODI")


def nib():
    import nibabel
    return nibabel


def jdump(obj, path):
    pathlib.Path(path).write_text(json.dumps(obj, indent=1, ensure_ascii=False, default=float), encoding="utf-8")


def jload(path, why):
    return json.loads(L.logread(path, why).read_text(encoding="utf-8"))


def peak_mb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def pool():
    return mp.get_context("spawn").Pool(NPROC, maxtasksperchild=1)


# ── inputs ──────────────────────────────────────────────────────────────────────
def dwi_paths(sub, s):
    base = L.W / sub / "dwi" / f"{sub}_acq-{s}_dwi"
    return pathlib.Path(str(base) + ".nii.gz"), pathlib.Path(str(base) + ".bval"), pathlib.Path(str(base) + ".bvec")


def load_scheme(sub, s):
    _, pb, pg = dwi_paths(sub, s)
    b = np.loadtxt(L.logread(pb, f"{sub} {s} bval")).ravel()
    g = L.norm_bvecs(np.loadtxt(L.logread(pg, f"{sub} {s} bvec")))
    L.shells(b)
    return b, g


def load_dwi(sub, s):
    pd = dwi_paths(sub, s)[0]
    img = nib().load(str(L.logread(pd, f"{sub} {s} DWI")))
    return np.asarray(img.dataobj, dtype=np.float32), img.affine


def sigma_table():
    return jload(L.P / "64_noise_floor_correction/out/sigma.json", "sigma_E2 and s0_wm_median per series")["series"]


def te62_not_own(sub):
    own = set(jload(L.M / sub / "DONE.json", f"{sub} DONE.json (TE62 folder)")["따로_정합"])
    if "TE62" in own:
        raise RuntimeError(f"{sub}: TE62 registered on its own FA; PLAN Section 2 assumes it is not")


# ── E1-L ────────────────────────────────────────────────────────────────────────
def roi_setup(sub, atl):
    ML = L.mtelib()
    N = {s: dict(np.load(L.logread(L.Q / "mte/wk" / f"{sub}_{s}.npz", f"{sub} {s} COMMON arrays"))) for s in L.ALL_SERIES}
    idx = N["TE62"]["idx"]
    for s in L.ALL_SERIES:
        assert (N[s]["idx"] == idx).all(), (sub, s)
    C = ML.common_mask(np.ones(len(idx), bool), [ML.valid_mask(N[s]["brain"], N[s]["f2valid"], N[s]["extvalid"]) for s in L.ALL_SERIES])
    return idx, C, atl[idx]


def std_arrays(sub, idx):
    D = {}
    for s in L.SERIES:
        d = dict(np.load(L.logread(L.Q / "nf/wk" / f"std_{sub}_{s}.npz", f"{sub} {s} single-TE maps at template voxels")))
        assert (d["idx"] == idx).all(), (sub, s)
        D[s] = d
    return D


def obs_tables(D, variant, lab, mask, lu, uo):
    return {s: L.unit_table({m: D[s][f"{variant}_{m}"] for m in MAPS}, lab, mask, lu, uo) for s in L.SERIES}


def table_diff(a, b):
    worst = 0.0
    for u in b:
        for m in MAPS:
            x, y = a[u].get(m), b[u].get(m)
            if x is None and y is None:
                continue
            if x is None or y is None:
                return float("inf")
            worst = max(worst, abs(x - y))
    return worst


def e1l_compute(setup, stored_tables, stored_slopes, lu, uo):
    """setup {sub: (idx, C, lab, D)}; stored_tables {(variant, sub, series): table "주"}; stored_slopes {variant: {pooled_mean,
    by_participant_mean}}. Pass: unit diff <= 1e-6 and pooled slope diff <= 1e-9 (E1-A1 item 12)."""
    out = dict(by={}, slopes={})
    worst = 0.0
    for v in ("kb_L1", "raw"):
        S, bp = [], []
        for sub, (idx, C, lab, D) in setup.items():
            tabs = obs_tables(D, v, lab, C, lu, uo)
            for s in L.SERIES:
                d = table_diff(tabs[s], stored_tables[(v, sub, s)])
                out["by"][f"{v}|{sub}|{s}"] = d
                worst = max(worst, d)
            sl = L.unit_slopes(tabs, uo, L.obs_x)
            S += list(sl.values())
            bp.append(float(np.nanmean(list(sl.values()))))
        pooled = float(np.nanmean(S))
        st = stored_slopes[v]
        out["slopes"][v] = dict(pooled_mean=pooled, stored=st["pooled_mean"], diff=abs(pooled - st["pooled_mean"]),
                                by_participant=bp, stored_by_participant=st["by_participant_mean"])
    out["max_abs_unit_diff"] = worst
    out["pooled_slope_diff"] = max(v["diff"] for v in out["slopes"].values())
    out["pass"] = bool(worst <= 1e-6 and out["pooled_slope_diff"] <= 1e-9)
    return out


def e1l(setup):
    ROI = L.roimod()
    nfc = jload(L.P / "65_regions_as_surrogate_groups/out/nfcorr_results.json", "stored pooled slopes")["slope_summary"]
    stored = {(v, sub, s): jload(L.P / "64_noise_floor_correction/out" / f"roi_{v}" / sub / f"roi_{s}.json", f"{sub} {s} stored ROI table {v}")["주"]
              for v in ("kb_L1", "raw") for sub in setup for s in L.SERIES}
    return e1l_compute(setup, stored, {"kb_L1": nfc["kb_L1_primary"], "raw": nfc["raw"]}, ROI.label_units(), ROI.unit_order())


# ── E1-B (TE62 refit) and E1-S / E1-0 / E1-m ─────────────────────────────────────────────
def e1b_compare(refit, stored, brain):
    d = {m: float(np.abs(refit[m].astype(np.float64) - stored[m].astype(np.float64))[brain].max()) for m in ("NDI", "ODI", "FWF")}
    mx = max(d.values())
    return dict(by_map=d, max_abs_diff=mx, pass_=bool(mx <= 1e-6))


def task_e1b(sub):
    t0 = time.time()
    te62_not_own(sub)
    wk = L.WORK / sub
    wk.mkdir(parents=True, exist_ok=True)
    b, g = load_scheme(sub, "TE62")
    data, aff = load_dwi(sub, "TE62")
    mi = nib().load(str(L.logread(L.M / sub / "nodif_brain_mask.nii.gz", f"{sub} TE62 brain mask")))
    brain = np.asarray(mi.dataobj) > 0
    r = L.amico_fit(wk / "amico_te62", "refit", data, brain, mi.affine, b, g, nthreads=2)
    del data
    stored = {m: np.asarray(nib().load(str(L.logread(L.M / sub / f"f2_TE62_{m}.nii.gz", f"{sub} stored TE62 {m}"))).dataobj)
              for m in ("NDI", "ODI", "FWF", "f2valid")}
    res = e1b_compare(r, stored, brain)
    dom = brain & (stored["f2valid"] > 0.5)
    np.savez(wk / "te62_refit.npz", NDI=r["NDI"], ODI=r["ODI"], FWF=r["FWF"], DIR=r["DIR"], domain=dom, affine=aff,
             bvals=b, bvecs=g, shape=np.array(brain.shape))
    shutil.rmtree(wk / "amico_te62", ignore_errors=True)
    res.update(n_domain=int(dom.sum()), n_brain=int(brain.sum()), wall_s=time.time() - t0, peak_rss_mb=peak_mb())
    return sub, res


def task_synth(sub):
    import e1_synth as S
    p = L.SUBJECTS.index(sub) + 1
    sg = sigma_table()[sub]
    b, g = load_scheme(sub, "TE62")
    sig = [float(sg[s]["sigma_E2"]) for s in L.SERIES]
    s0 = float(sg["TE62"]["s0_wm_median"])
    study = L.WORK / sub / "synth"
    shutil.rmtree(study, ignore_errors=True)
    r = S.run_setting(b, g, sig, s0, p, study)
    shutil.rmtree(study, ignore_errors=True)
    r.update(sigma_E2=sig, s0_wm_median=s0, peak_rss_mb=peak_mb())
    return sub, r


def gate(subs=L.SUBJECTS):
    t0 = time.time()
    atl = np.asarray(nib().load(str(L.logread(L.R / "prereg/artifacts/atlas/JHU-ICBM-labels-1mm.nii.gz", "atlas"))).dataobj).ravel()
    setup = {}
    for sub in subs:
        idx, C, lab = roi_setup(sub, atl)
        setup[sub] = (idx, C, lab, std_arrays(sub, idx))
    loader = e1l(setup)
    print("E1-L", loader["pass"], loader["max_abs_unit_diff"], loader["pooled_slope_diff"], flush=True)
    with pool() as pl:
        rb = dict(pl.map(task_e1b, subs))
    print("E1-B", {k: v["max_abs_diff"] for k, v in rb.items()}, flush=True)
    with pool() as pl:
        rs = dict(pl.map(task_synth, subs))
    syn = dict(cells={}, by_participant_noise={}, criteria={}, timing_s={})
    for sub, r in rs.items():
        for part in ("S", "0"):
            for k, v in r[part]["cells"].items():
                syn["cells"][f"{sub}|E1-{part}|{k}"] = v
        c = r["criteria"]
        syn["by_participant_noise"][sub] = dict(pooled_ratio=c["E1-S"]["i_ratio"], pearson=c["E1-S"]["ii_pearson"],
                                                share_at_bound=c["E1-S"]["iii_share_at_bound"], zero_mean_xi_hat=c["E1-0"]["mean_xi_hat"],
                                                mutation_ratio=c["E1-m"]["R_mutated"], mutation_clean_R=c["E1-m"]["R_clean"],
                                                zero_tol=c["E1-0"]["tol"], sigma_E2=r["sigma_E2"], s0_wm_median=r["s0_wm_median"],
                                                n_failed=dict(S=r["S"]["n_failed"], Z=r["0"]["n_failed"]), m_n_voxels=r["m"]["n_voxels"])
        syn["criteria"][sub] = c
        syn["timing_s"][sub] = r["timing_s"]
    syn["E1-S_pass"] = all(c["E1-S"]["pass"] for c in syn["criteria"].values())
    syn["E1-0_pass"] = all(c["E1-0"]["pass_"] for c in syn["criteria"].values())
    syn["E1-m_pass"] = all(c["E1-m"]["pass_"] for c in syn["criteria"].values())
    syn["pass"] = bool(syn["E1-S_pass"] and syn["E1-0_pass"] and syn["E1-m_pass"])
    failed = [n for n, ok in (("E1-L", loader["pass"]), ("E1-B", all(v["pass_"] for v in rb.values())), ("E1-S", syn["E1-S_pass"]),
                              ("E1-0", syn["E1-0_pass"]), ("E1-m", syn["E1-m_pass"])) if not ok]
    g = dict(loader=loader, te62_refit=dict(by=rb, max_abs_diff=max(v["max_abs_diff"] for v in rb.values()),
                                            pass_=all(v["pass_"] for v in rb.values())),
             synthetic_pass=syn["pass"], failed=failed, pass_=not failed, subjects=list(subs), wall_s=time.time() - t0, finished_utc=L.utc_now())
    if tuple(subs) == L.SUBJECTS:
        jdump(syn, L.OUT / "e1_synthetic.json")
        jdump(g, L.OUT / "e1_gate.json")
    print("gate", "pass" if not failed else f"failed {failed}", round(time.time() - t0), "s", flush=True)
    return g, setup, syn


# ── real-data preparation and fits (only after the gate) ─────────────────────────────────
def task_prep(sub):
    t0 = time.time()
    wk = L.WORK / sub
    rf = np.load(wk / "te62_refit.npz")
    dom = rf["domain"]
    sg = sigma_table()[sub]
    ref = L.logread(L.M / sub / "b0_mean.nii.gz", f"{sub} TE62 mean b0 (reference grid)")
    refimg = nib().load(str(ref))
    assert tuple(refimg.shape[:3]) == tuple(dom.shape)
    Y = {v: np.full((int(dom.sum()), len(L.SERIES), 3), np.nan) for v in ("kb_L1", "raw")}
    tmp = wk / "prep_tmp"
    tmp.mkdir(exist_ok=True)
    for si, s in enumerate(L.SERIES):
        b, g = load_scheme(sub, s)
        idx = L.shells(b)
        data, aff = load_dwi(sub, s)
        mat = None if s == "TE62" else L.logread(L.Q / "mte/wk" / sub / f"{s}_to_ref.mat", f"{sub} {s} rigid to TE62")
        for v in ("kb_L1", "raw"):
            sm = L.shell_means(L.adjust(data, float(sg[s]["sigma_E2"]), v), idx).astype(np.float32)
            for j in range(3):
                if mat is None:
                    vol = sm[..., j]
                else:
                    src, dst = tmp / f"{v}_{s}_{j}.nii.gz", tmp / f"{v}_{s}_{j}_ref.nii.gz"
                    nib().save(nib().Nifti1Image(sm[..., j], aff), str(src))
                    L.flirt_apply(src, ref, mat, dst)
                    vol = np.asarray(nib().load(str(dst)).dataobj, np.float32)
                    src.unlink()
                    dst.unlink()
                Y[v][:, si, j] = vol[dom]
        del data
    np.savez(wk / "Y.npz", **Y)
    shutil.rmtree(tmp, ignore_errors=True)
    return sub, dict(wall_s=time.time() - t0, peak_rss_mb=peak_mb(), n_domain=int(dom.sum()))


def task_chunk(arg):
    sub, k = arg
    t0 = time.time()
    wk = L.WORK / sub
    rf = np.load(wk / "te62_refit.npz")
    dom = rf["domain"]
    sel = slice(k * CHUNK, (k + 1) * CHUNK)
    odi, dirs = rf["ODI"][dom][sel].astype(float), rf["DIR"][dom][sel].astype(float)
    nu0 = np.nan_to_num(rf["NDI"][dom][sel].astype(float), nan=0.5)
    f0 = np.nan_to_num(rf["FWF"][dom][sel].astype(float), nan=0.0)
    sy = L.Synth(rf["bvals"], rf["bvecs"])
    n = len(odi)
    EI = np.full((n, len(sy.E_iso)), np.nan)
    EIN, EEN = np.full((n, 3), np.nan), np.full((n, len(L.NU_GRID), 3), np.nan)
    okm = np.zeros(n, bool)
    for i in range(n):
        if np.isfinite(odi[i]) and 0 < odi[i] < 1 and np.linalg.norm(dirs[i]) > 0:
            EI[i], EIN[i], EEN[i] = sy.voxel(L.odi_to_kappa(odi[i]), dirs[i] / np.linalg.norm(dirs[i]))
            okm[i] = True
    tm = {"model_means": time.time() - t0}
    Yall = np.load(wk / "Y.npz")
    out = dict(EI=EI.astype(np.float32), okm=okm)
    for v, var in L.VARIANTS.items():
        t1 = time.time()
        Y = Yall[var["adjust"]][sel]
        good = okm & np.all(np.isfinite(Y), axis=(1, 2))
        r = L.fit_block(Y[good], EIN[good], EEN[good], sy.ebar_iso, nu0[good], f0[good], L.TES, var)
        for key in ("par", "gains", "cost", "status", "at_bound", "success"):
            full = np.zeros((n,) + r[key].shape[1:], r[key].dtype)
            if full.dtype.kind == "f":
                full[:] = np.nan
            full[good] = r[key]
            out[f"{v}_{key}"] = full
        tm[v] = time.time() - t1
    np.savez(wk / f"fit_{k:03d}.npz", **out)
    return sub, k, dict(n=n, timing_s=tm, peak_rss_mb=peak_mb())


def gather(sub, nchunk):
    parts = [dict(np.load(L.WORK / sub / f"fit_{k:03d}.npz")) for k in range(nchunk)]
    return {key: np.concatenate([p[key] for p in parts]) for key in parts[0]}


def task_sd(sub):
    """S-d: noise-free directional signals of the primary joint fit at each TE, fitted with the paper's fitter."""
    t0 = time.time()
    wk = L.WORK / sub
    rf = np.load(wk / "te62_refit.npz")
    dom, aff = rf["domain"], rf["affine"]
    G = gather(sub, int(math.ceil(dom.sum() / CHUNK)))
    par, ok = G["kb_L1_par"], G["kb_L1_success"]
    dirs, odi = rf["DIR"][dom].astype(float), rf["ODI"][dom].astype(float)
    sy = L.Synth(rf["bvals"], rf["bvecs"])
    ii = np.where(ok)[0]
    EE = np.zeros((len(ii), len(sy.E_iso)))
    for q, i in enumerate(ii):
        EE[q] = sy.e_en(par[i, 1], L.odi_to_kappa(odi[i]), dirs[i] / np.linalg.norm(dirs[i]))
    EI = G["EI"][ii].astype(float)
    S0, nu, f, ti, te, tiso = (par[ii, j][:, None] for j in range(6))
    mask = np.zeros(dom.shape, bool)
    lin = np.flatnonzero(dom)[ii]
    mask.ravel()[lin] = True
    out = {}
    for si, TE in enumerate(L.TES):
        S = S0 * ((1 - f) * (nu * np.exp(-TE / ti) * EI + (1 - nu) * np.exp(-TE / te) * EE) + f * np.exp(-TE / tiso) * sy.E_iso[None])
        vol = np.zeros(dom.shape + (len(sy.E_iso),), np.float32)
        vol.reshape(-1, vol.shape[-1])[lin] = S
        r = L.amico_fit(wk / "amico_sd", f"TE{TE}", vol, mask, aff, rf["bvals"], rf["bvecs"], nthreads=2, regenerate=(si == 0))
        out[f"TE{TE}"] = r["NDI"]
    np.savez(wk / "sd_ndi.npz", mask=mask, **out)
    shutil.rmtree(wk / "amico_sd", ignore_errors=True)
    return sub, dict(wall_s=time.time() - t0, peak_rss_mb=peak_mb(), n_fit=int(len(ii)))


def task_warp(sub):
    t0 = time.time()
    wk = L.WORK / sub
    rf = np.load(wk / "te62_refit.npz")
    dom, aff = rf["domain"], rf["affine"]
    G = gather(sub, int(math.ceil(dom.sum() / CHUNK)))
    SD = np.load(wk / "sd_ndi.npz")
    warp = L.logread(L.M / sub / "fa2std_warp.nii.gz", f"{sub} TE62 warp")
    idx = np.load(L.logread(L.Q / "mte/wk" / f"{sub}_TE62.npz", f"{sub} template index"))["idx"]
    tmp = wk / "warp_tmp"
    tmp.mkdir(exist_ok=True)

    def to_std(vals_dom=None, vol=None):
        if vol is None:
            vol = np.zeros(dom.shape, np.float32)
            vol[dom] = vals_dom
        src, dst = tmp / "m.nii.gz", tmp / "m_std.nii.gz"
        nib().save(nib().Nifti1Image(vol.astype(np.float32), aff), str(src))
        L.warp_std(src, warp, dst)
        return np.asarray(nib().load(str(dst)).dataobj, dtype=np.float32).ravel()[idx]
    out = {}
    for v in L.VARIANTS:
        par, ok = G[f"{v}_par"], G[f"{v}_success"]
        out[f"{v}_success"] = to_std(ok.astype(np.float32))
        xi = np.where(ok, L.xi_of(par), 0.0)
        NP = np.where(ok[:, None], np.nan_to_num(L.pred_nu_maps(par), nan=0.0), 0.0)
        for i, TE in enumerate(L.TES):
            out[f"{v}_nupred_TE{TE}"] = to_std(NP[:, i].astype(np.float32))
        out[f"{v}_T2in"] = to_std(np.where(ok, par[:, 3], 0.0))
        out[f"{v}_T2en"] = to_std(np.where(ok, par[:, 4], 0.0))
        out[f"{v}_xi"] = to_std(xi)
    for TE in L.TES:
        out[f"S_d_ndi_TE{TE}"] = to_std(vol=SD[f"TE{TE}"])
    out["S_d_success"] = to_std(vol=SD["mask"].astype(np.float32))
    np.savez(wk / "std_maps.npz", idx=idx, **out)
    shutil.rmtree(tmp, ignore_errors=True)
    return sub, dict(wall_s=time.time() - t0, peak_rss_mb=peak_mb())


# ── summary ────────────────────────────────────────────────────────────────────
def unit_voxel_median(vals, lab, mask, lu, uo):
    out = {}
    for u in uo:
        labs = [i for i, nm in enumerate(lu, start=1) if nm == u]
        keep = [i for i in labs if int((mask & (lab == i)).sum()) >= L.MIN_LABEL_VOX]
        sel = mask & np.isin(lab, keep)
        out[u] = float(np.median(vals[sel])) if sel.any() else float("nan")
    return out


def summary(setup, nchunks):
    ROI = L.roimod()
    lu, uo = ROI.label_units(), ROI.unit_order()
    res = dict(slopes={}, voxels={}, t2={}, sensitivity={})
    for v in list(L.VARIANTS) + ["S_d"]:
        obs, pred = {}, {}
        tv = {}
        for sub in L.SUBJECTS:
            idx, C, lab, D = setup[sub]
            SM = dict(np.load(L.WORK / sub / "std_maps.npz"))
            assert (SM["idx"] == idx).all()
            succ = SM["S_d_success"] if v == "S_d" else SM[f"{v}_success"]
            if v == "S_d":
                succ = np.minimum(succ, SM["kb_L1_success"])
            mask = C & (succ >= 0.99)
            ov = "raw" if v == "S_a" else "kb_L1"
            om = {s: {m: D[s][f"{ov}_{m}"] for m in MAPS} for s in L.SERIES}
            key = "S_d_ndi_TE{}" if v == "S_d" else v + "_nupred_TE{}"
            so, sp = L.slopes_obs_pred(om, {s: SM[key.format(t)] for s, t in zip(L.SERIES, L.TES)}, lab, mask, lu, uo)
            res["slopes"].setdefault(v, {})[sub] = {u: dict(obs=so[u], pred=sp[u]) for u in uo}
            for u in uo:
                obs[(sub, u)], pred[(sub, u)] = so[u], sp[u]
            if v != "S_d":
                tv[sub] = {u: dict(t2_in_median=a, t2_en_median=b_, xi_median=c) for u, a, b_, c in zip(
                    uo, *(unit_voxel_median(SM[f"{v}_{m}"], lab, mask, lu, uo).values() for m in ("T2in", "T2en", "xi")))}
        Rv, keys = L.ratio(obs, pred)
        Rp = {sub: L.ratio({k: x for k, x in obs.items() if k[0] == sub}, pred)[0] for sub in L.SUBJECTS}
        ent = dict(R=Rv, R_p=Rp, n_units=len(keys), class_=L.classify_R(Rv),
                   n_participants_within=int(sum(L.classify_R(x) == "within" for x in Rp.values())))
        if v in ("kb_L1",):
            po = {sub: [obs[k] for k in keys if k[0] == sub] for sub in L.SUBJECTS}
            pp = {sub: [pred[k] for k in keys if k[0] == sub] for sub in L.SUBJECTS}
            ent.update(pearson_p={s: L.pearson(po[s], pp[s]) for s in L.SUBJECTS},
                       pearson_pooled=L.pearson([obs[k] for k in keys], [pred[k] for k in keys]),
                       origin_slope_p={s: L.origin_slope(po[s], pp[s]) for s in L.SUBJECTS},
                       origin_slope_pooled=L.origin_slope([obs[k] for k in keys], [pred[k] for k in keys]))
            ent["reading"] = L.reading_E1(Rv)
            res["primary"] = ent
        else:
            res["sensitivity"][v] = ent
        if tv:
            allu = [x for sub in tv for x in tv[sub].values()]
            res["t2"][v] = dict(by=tv, pooled={k: float(np.nanmedian([a[k] for a in allu])) for k in ("t2_in_median", "t2_en_median", "xi_median")},
                                by_participant={sub: {k: float(np.nanmedian([a[k] for a in tv[sub].values()])) for k in ("t2_in_median", "t2_en_median", "xi_median")}
                                                for sub in tv})
    for v in L.VARIANTS:
        res["voxels"][v] = {}
        for sub in L.SUBJECTS:
            G = gather(sub, nchunks[sub])
            ok, atb = G[f"{v}_success"], G[f"{v}_at_bound"] & G[f"{v}_success"]
            res["voxels"][v][sub] = dict(n_domain=int(len(ok)), n_fit=int(ok.sum()), n_at_bound=int(atb.sum()),
                                         share_at_bound=float(atb.sum() / max(ok.sum(), 1)), n_status0=int(((G[f"{v}_status"] == 0) & ok).sum()))
    return res


def meta(t0, started):
    import amico
    fv = (L.F / "etc/fslversion")
    return dict(plan_sha256=L.sha256(L.CAL / "PLAN.md"), code_sha256={p.name: L.sha256(p) for p in sorted(HERE.glob("*.py"))},
                module_sha256={k: L.sha256(p) for k, p in L.MODULE_PATHS.items()}, amico_version=getattr(amico, "__version__", "?"),
                fsl_version=fv.read_text().strip() if fv.exists() else "?", started_utc=started, finished_utc=L.utc_now(),
                wall_s=time.time() - t0, n_processes=NPROC, threads_per_process=2,
                seeds={"E1-S, E1-m": [[L.SEED0, 2, p, 0, 0, 0] for p in (1, 2, 3)], "E1-0": [[L.SEED0, 3, p, 0, 0, 0] for p in (1, 2, 3)]})


def build_setup():
    atl = np.asarray(nib().load(str(L.logread(L.R / "prereg/artifacts/atlas/JHU-ICBM-labels-1mm.nii.gz", "atlas"))).dataobj).ravel()
    setup = {}
    for sub in L.SUBJECTS:
        idx, C, lab = roi_setup(sub, atl)
        setup[sub] = (idx, C, lab, std_arrays(sub, idx))
    return setup


def gate_done():
    p = L.OUT / "e1_gate.json"
    if not p.exists():
        return None
    g = json.loads(p.read_text(encoding="utf-8"))
    ok = g.get("pass_") and all((L.WORK / s / "te62_refit.npz").exists() for s in L.SUBJECTS)
    return g if ok else None


def pilot():
    """After the gate passed (out/e1_gate.json): prep of sub-01 (shell means only), model-mean and joint-fit timing of all four
    variants on synthetic voxels with sub-01's TE62 scheme and sigma (no real-data joint fit), one applywarp with the real warp;
    E1-B and E1-S/E1-0/E1-m times from the gate. Stop rule (E1-A1 item 1): < 6 h wall and < 10 GB."""
    import e1_synth as S
    g = gate_done()
    if g is None:
        sys.exit("pilot: the gate has not passed")
    syn = json.loads((L.OUT / "e1_synthetic.json").read_text(encoding="utf-8"))
    tm = dict(E1_B_s=g["te62_refit"]["by"]["sub-01"]["wall_s"], E1_S_0_m_s=syn["timing_s"]["sub-01"]["total"])
    t = time.time()
    _, rp = task_prep("sub-01")
    tm["prep_s"] = time.time() - t
    n_dom = rp["n_domain"]
    rf = np.load(L.WORK / "sub-01" / "te62_refit.npz")
    sy = L.Synth(rf["bvals"], rf["bvecs"])
    sg = sigma_table()["sub-01"]
    sig = [float(sg[s]["sigma_E2"]) for s in L.SERIES]
    rng = np.random.default_rng(0)
    X = S.make_signals(sy, S.CELLS_S[::6], float(sg["TE62"]["s0_wm_median"]), sig, rng).reshape(-1, len(L.TES), len(sy.E_iso))[:150]
    C8 = L.cfg().FIBRE_DIRS
    t = time.time()
    E = [sy.voxel(L.odi_to_kappa(0.2), C8[i % 8]) for i in range(len(X))]
    tm["model_means_per_voxel_s"] = (time.time() - t) / len(X)
    EIN, EEN = np.array([e[1] for e in E]), np.array([e[2] for e in E])
    for v, var in L.VARIANTS.items():
        Y = S.shells_adjusted(sy, X, sig, var["adjust"])
        t = time.time()
        L.fit_block(Y, EIN, EEN, sy.ebar_iso, np.full(len(X), 0.6), np.full(len(X), 0.05), L.TES, var)
        tm[f"joint_per_voxel_s_{v}"] = (time.time() - t) / len(X)
    warp = L.logread(L.M / "sub-01" / "fa2std_warp.nii.gz", "sub-01 TE62 warp (pilot timing)")
    tmp = L.WORK / "sub-01" / "pilot_tmp"
    tmp.mkdir(exist_ok=True)
    nib().save(nib().Nifti1Image(rf["domain"].astype(np.float32), rf["affine"]), str(tmp / "d.nii.gz"))
    t = time.time()
    L.warp_std(tmp / "d.nii.gz", warp, tmp / "d_std.nii.gz")
    tm["applywarp_s"] = time.time() - t
    shutil.rmtree(tmp, ignore_errors=True)
    fit_s = n_dom * (tm["model_means_per_voxel_s"] + sum(tm[f"joint_per_voxel_s_{v}"] for v in L.VARIANTS))
    per_sub = tm["prep_s"] + fit_s + 8 * tm["E1_B_s"] + 56 * tm["applywarp_s"]
    est = dict(n_domain_sub01=n_dom, fit_process_s_per_participant=fit_s, process_s_per_participant=per_sub,
               wall_h_after_gate=(3 * per_sub / NPROC + 600) / 3600, peak_rss_mb_pilot=peak_mb(), limit_h=6.0, limit_mb=10240)
    est["pass"] = bool(est["wall_h_after_gate"] < 6.0 and NPROC * est["peak_rss_mb_pilot"] + 1024 < 10240)
    print("PILOT", json.dumps(dict(timing=tm, extrapolation=est)), flush=True)
    jdump(dict(timing=tm, extrapolation=est, finished_utc=L.utc_now()), L.OUT / "e1_pilot.json")
    return tm, est


def main():
    t0, started = time.time(), L.utc_now()
    g = gate_done()
    if g is None:
        g, setup, syn = gate()
    else:
        setup = build_setup()
        print("gate reused from out/e1_gate.json", flush=True)
    rt = dict(gate_wall_s=g["wall_s"])
    if not g["pass_"]:
        rt["stopped"] = f"gate failed: {g['failed']}"
        jdump(rt, L.OUT / "e1_runtime.json")
        print("E1 not run:", g["failed"], flush=True)
        return
    with pool() as pl:
        rt["prep"] = dict(pl.map(task_prep, L.SUBJECTS))
    nch = {sub: int(math.ceil(np.load(L.WORK / sub / "te62_refit.npz")["domain"].sum() / CHUNK)) for sub in L.SUBJECTS}
    tasks = [(sub, k) for sub in L.SUBJECTS for k in range(nch[sub])]
    rt["chunks"] = {}
    with pool() as pl:
        for sub, k, r in pl.imap_unordered(task_chunk, tasks):
            rt["chunks"][f"{sub}|{k}"] = r
            print("chunk", sub, k, {a: round(b) for a, b in r["timing_s"].items()}, f"{time.time() - t0:.0f}s", flush=True)
    with pool() as pl:
        rt["sd"] = dict(pl.map(task_sd, L.SUBJECTS))
    with pool() as pl:
        rt["warp"] = dict(pl.map(task_warp, L.SUBJECTS))
    res = summary(setup, nch)
    res["loader"] = dict(max_abs_unit_diff=g["loader"]["max_abs_unit_diff"], pooled_slope_diff=g["loader"]["pooled_slope_diff"],
                         pass_=g["loader"]["pass"])
    res["te62_refit"] = dict(max_abs_diff=g["te62_refit"]["max_abs_diff"], pass_=g["te62_refit"]["pass_"])
    res["meta"] = meta(t0, started)
    jdump(res, L.OUT / "e1_results.json")
    rt["wall_s"] = time.time() - t0
    jdump(rt, L.OUT / "e1_runtime.json")
    print("done", round(time.time() - t0), "s; R =", res["primary"]["R"], flush=True)


if __name__ == "__main__":
    L.OUT.mkdir(exist_ok=True)
    L.WORK.mkdir(parents=True, exist_ok=True)
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "gate":
        gate(tuple(sys.argv[2:]) or L.SUBJECTS)
    elif cmd == "pilot":
        pilot()
    elif cmd == "main":
        main()
    else:
        sys.exit(__doc__)
