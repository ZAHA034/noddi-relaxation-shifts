"""Phase-1 tests of E1-L and E1-B on synthetic inputs (clean and planted fault) and the pilot timing on stand-in data.
No participant file. -> code/e1/phase1/controls_tests.json, code/e1/phase1/timing.json
Planted faults: E1-L - COMMON mask built from the 8 TE series only (repeats left out);
E1-B - refit run on the noise-floor-adjusted DWI instead of the unadjusted DWI."""
from __future__ import annotations

import json
import math
import pathlib
import shutil
import subprocess
import sys
import time

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402

import e1lib as L  # noqa: E402
import e1_real as ER  # noqa: E402
import test_e1 as T  # noqa: E402

OUTD = HERE / "phase1"
RES = {}


def independent_tables(maps, lab, mask, lu, uo):
    """Independent re-implementation of 64's ROI table (label means with zeros, labels >= 10 voxels, unit = mean of labels)."""
    out = {}
    for u in uo:
        labs = [i for i, nm in enumerate(lu, start=1) if nm == u]
        row = {}
        for m, v in maps.items():
            vals = []
            for i in labs:
                sel = mask & (lab == i)
                if sel.sum() >= 10:
                    vals.append(float(v[sel].mean()))
            row[m] = float(np.mean(vals)) if vals else None
        out[u] = row
    return out


def test_e1l():
    ROI = L.roimod()
    lu, uo = ROI.label_units(), ROI.unit_order()
    rng = np.random.default_rng(5)
    nvox = 6000
    setup, setup_fault, stored, slopes = {}, {}, {}, {"kb_L1": dict(pooled_mean=None, by_participant_mean=[]), "raw": dict(pooled_mean=None, by_participant_mean=[])}
    allS = {"kb_L1": [], "raw": []}
    for sub in L.SUBJECTS:
        idx = np.arange(nvox)
        lab = rng.integers(1, 49, nvox)
        N = {s: dict(brain=(rng.random(nvox) > 0.02).astype(float), f2valid=np.where(rng.random(nvox) > 0.03, 1.0, 0.5),
                     extvalid=np.ones(nvox)) for s in L.ALL_SERIES}
        ML = L.mtelib()
        valid = {s: ML.valid_mask(N[s]["brain"], N[s]["f2valid"], N[s]["extvalid"]) for s in L.ALL_SERIES}
        C = ML.common_mask(np.ones(nvox, bool), [valid[s] for s in L.ALL_SERIES])
        C8 = ML.common_mask(np.ones(nvox, bool), [valid[s] for s in L.SERIES])
        base = rng.uniform(0.3, 0.8, nvox)
        D = {}
        for t, s in zip(L.TES, L.SERIES):
            d = {}
            for v, k in (("kb_L1", 0.004), ("raw", 0.007)):
                ndi = 1 / (1 + np.exp(-(np.log(base / (1 - base)) + k * (t - 62) + rng.normal(0, 0.05, nvox))))
                d[f"{v}_NDI"] = ndi.astype(np.float32)
                d[f"{v}_FWF"] = rng.uniform(0, 0.2, nvox).astype(np.float32)
                d[f"{v}_ODI"] = rng.uniform(0.1, 0.4, nvox).astype(np.float32)
            D[s] = d
        setup[sub] = (idx, C, lab, D)
        setup_fault[sub] = (idx, C8, lab, D)
        for v in ("kb_L1", "raw"):
            tabs = {}
            for s in L.SERIES:
                tabs[s] = independent_tables({m: D[s][f"{v}_{m}"] for m in ER.MAPS}, lab, C, lu, uo)
                stored[(v, sub, s)] = tabs[s]
            Sp = []
            for u in uo:
                x = []
                for s in L.SERIES:
                    n = tabs[s][u]["NDI"]
                    x.append(math.log(min(max(n, 1e-4), 1 - 1e-4) / (1 - min(max(n, 1e-4), 1 - 1e-4))) if n is not None else float("nan"))
                Sp.append(np.polyfit(np.array(L.TES, float) - 97.0, x, 1)[0] if np.isfinite(x).all() else np.nan)
            allS[v] += Sp
            slopes[v]["by_participant_mean"].append(float(np.nanmean(Sp)))
    for v in allS:
        slopes[v]["pooled_mean"] = float(np.nanmean(allS[v]))
    clean = ER.e1l_compute(setup, stored, slopes, lu, uo)
    fault = ER.e1l_compute(setup_fault, stored, slopes, lu, uo)
    RES["E1-L"] = dict(clean=dict(max_abs_unit_diff=clean["max_abs_unit_diff"], pooled_slope_diff=clean["pooled_slope_diff"], pass_=clean["pass"]),
                       planted_common_from_8_series=dict(max_abs_unit_diff=fault["max_abs_unit_diff"],
                                                          pooled_slope_diff=fault["pooled_slope_diff"], pass_=fault["pass"]))
    print("E1-L", RES["E1-L"], flush=True)


def synth_volume(sy, shape, rng, sigma=16.0, s0=900.0, n_states=400):
    C = L.cfg()
    nS = len(sy.E_iso)
    lib = []
    for _ in range(n_states):
        nu, odi, f = rng.uniform(0.3, 0.8), rng.uniform(0.05, 0.5), rng.uniform(0, 0.3)
        n = rng.standard_normal(3)
        n /= np.linalg.norm(n)
        kap = L.odi_to_kappa(odi)
        lib.append(sy.signal(s0, nu, f, 82.5, 52.0, L.T2ISO, 62.0, kap, n))
    lib = np.array(lib)
    nv = int(np.prod(shape))
    S = lib[rng.integers(0, n_states, nv)]
    M = L.rician(S, sigma, rng.standard_normal(S.shape), rng.standard_normal(S.shape))
    del C
    return M.reshape(shape + (nS,)).astype(np.float32)


def test_e1b():
    b, g = T.standin_scheme(7)
    sy = L.Synth(b, g)
    rng = np.random.default_rng(7)
    shape = (14, 12, 6)
    dwi = synth_volume(sy, shape, rng)
    brain = np.ones(shape, bool)
    brain[:2] = False
    wk = L.WORK / "phase1" / "e1b"
    shutil.rmtree(wk, ignore_errors=True)
    stored = L.amico_fit(wk / "stored", "s", dwi, brain, np.eye(4), b, g, nthreads=4)
    refit = L.amico_fit(wk / "refit", "s", dwi, brain, np.eye(4), b, g, nthreads=2)
    bad = L.amico_fit(wk / "bad", "s", L.adjust(dwi, 16.0, "kb_L1"), brain, np.eye(4), b, g, nthreads=2)
    c, f = ER.e1b_compare(refit, stored, brain), ER.e1b_compare(bad, stored, brain)
    RES["E1-B"] = dict(clean=c, planted_refit_on_adjusted_dwi=f, n_voxels=int(brain.sum()))
    print("E1-B", RES["E1-B"], flush=True)
    shutil.rmtree(wk, ignore_errors=True)


def timing():
    """Pilot timing on stand-in data at the real geometry (84 x 84 x 48 x 64, 2.5 mm; template 1 mm)."""
    tm = {}
    b, g = T.standin_scheme(11)
    sy = L.Synth(b, g)
    rng = np.random.default_rng(11)
    wk = L.WORK / "phase1" / "timing"
    shutil.rmtree(wk, ignore_errors=True)
    wk.mkdir(parents=True)
    shape = (84, 84, 48)
    t = time.time()
    dwi = synth_volume(sy, shape, rng, n_states=300)
    tm["make_volume_s"] = time.time() - t
    mask = np.zeros(shape, bool)
    mask[12:72, 12:72, 6:44] = True                       # 136,800 voxels (more than the 94,331 of the stored fit)
    tm["n_mask"] = int(mask.sum())
    aff = np.diag([2.5, 2.5, 2.5, 1.0])
    aff[:3, 3] = (-105, -105, -60)
    t = time.time()
    for v in ("kb_L1", "raw"):
        L.shell_means(L.adjust(dwi, 16.0, v), sy.idx)
    tm["adjust_and_shell_means_2_variants_per_series_s"] = time.time() - t
    t = time.time()
    L.amico_fit(wk / "amico", "a", dwi, mask, aff, b, g, nthreads=2, regenerate=True)
    tm["amico_kernels_and_fit_s"] = time.time() - t
    t = time.time()
    L.amico_fit(wk / "amico", "b", dwi, mask, aff, b, g, nthreads=2, regenerate=False)
    tm["amico_fit_only_s"] = time.time() - t
    import nibabel as nib
    src = wk / "m.nii.gz"
    nib.save(nib.Nifti1Image(dwi[..., 0], aff), str(src))
    ident = wk / "ident.mat"
    np.savetxt(ident, np.eye(4), fmt="%.6f")
    t = time.time()
    L.flirt_apply(src, src, ident, wk / "m_ref.nii.gz")
    tm["flirt_applyxfm_s"] = time.time() - t
    t = time.time()
    L.run([L.F / "bin/convertwarp", f"--ref={L.STD}", f"--premat={ident}", f"--out={wk / 'warp.nii.gz'}"])
    tm["convertwarp_s"] = time.time() - t
    t = time.time()
    L.warp_std(src, wk / "warp.nii.gz", wk / "m_std.nii.gz")
    tm["applywarp_s"] = time.time() - t
    del dwi
    # model shell means and joint fits per voxel (noisy stand-in voxels, all four variants)
    C = L.cfg()
    nvox = 150
    Ys = {v: [] for v in ("kb_L1", "raw")}
    E = []
    t = time.time()
    for i in range(nvox):
        nu, odi, f = rng.uniform(0.4, 0.8), rng.uniform(0.08, 0.35), rng.uniform(0, 0.15)
        n = C.FIBRE_DIRS[i % 8]
        kap = L.odi_to_kappa(odi)
        E.append(sy.voxel(kap, n))
        X = np.stack([L.rician(sy.signal(650.0, nu, f, 82.5, 52.0, L.T2ISO, TE, kap, n), 16.0, rng.standard_normal(64), rng.standard_normal(64))
                      for TE in L.TES])
        for v in Ys:
            Ys[v].append(np.stack([L.shell_means(L.adjust(X[s][None], 16.0, v), sy.idx)[0] for s in range(8)]))
    tm["model_means_per_voxel_s"] = None
    t = time.time()
    for i in range(nvox):
        sy.voxel(L.odi_to_kappa(0.2), C.FIBRE_DIRS[i % 8])
    tm["model_means_per_voxel_s"] = (time.time() - t) / nvox
    EIN = np.array([e[1] for e in E])
    EEN = np.array([e[2] for e in E])
    for v, var in L.VARIANTS.items():
        Y = np.array(Ys[var["adjust"]])
        t = time.time()
        r = L.fit_block(Y, EIN, EEN, sy.ebar_iso, np.full(nvox, 0.6), np.full(nvox, 0.05), L.TES, var)
        tm[f"joint_fit_per_voxel_s_{v}"] = (time.time() - t) / nvox
        tm[f"joint_fit_share_at_bound_{v}"] = float(r["at_bound"].mean())
    shutil.rmtree(wk, ignore_errors=True)
    RES["timing"] = tm
    print("timing", json.dumps(tm), flush=True)


if __name__ == "__main__":
    OUTD.mkdir(exist_ok=True)
    t0 = time.time()
    test_e1l()
    test_e1b()
    timing()
    RES["wall_s"] = time.time() - t0
    (OUTD / "controls_tests.json").write_text(json.dumps(RES, indent=1, default=float), encoding="utf-8")
