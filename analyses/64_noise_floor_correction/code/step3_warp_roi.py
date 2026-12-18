"""Control (i)(a) voxel-level reproduction; resample all variant maps once (premat + TE62 warp, as ../mte/step2); extract skeleton x label
voxels; ROI tables on the COMMON mask of ../mte (min 10 voxels per label, 27 units). -> wk/std_*.npz, out/roi_<variant>/<sub>/roi_<series>.json, out/control_i_voxel.json
Run with dmri_cov/.venv python. FSL single-threaded, 4 processes."""
import json, os, subprocess, sys, pathlib, shutil, time
import numpy as np, nibabel as nib
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent.parent / "mte"))
import nflib as L, nfplan as P
import mte_lib as M                       # pure functions only (its logread is NOT used)
from concurrent.futures import ProcessPoolExecutor
ENV = dict(os.environ, FSLDIR=str(L.FSLDIR), FSLOUTPUTTYPE="NIFTI_GZ", OMP_NUM_THREADS="1", CUDA_VISIBLE_DEVICES="", PATH=f"{L.FSLDIR/'bin'}:{os.environ['PATH']}")
STD = L.FSLDIR / "data" / "standard" / "FMRIB58_FA_1mm.nii.gz"
ATLAS = L.REPO / "prereg" / "artifacts" / "atlas" / "JHU-ICBM-labels-1mm.nii.gz"
SKEL = L.FSLDIR / "data" / "standard" / "FMRIB58_FA-skeleton_1mm.nii.gz"
MAPS = ("NDI", "FWF", "ODI")
VARS = list(P.VARIANTS)

def sdir(sub, s):
    own = set(json.loads((L.WORK / "wong" / sub / "DONE.json").read_text(encoding="utf-8"))["따로_정합"])
    return L.WORK / "wong" / sub / (f"own_{s}" if s in own else "")

def job(a):
    sub, s = a
    t0 = time.time()
    wk = L.HERE / "wk" / f"{sub}_{s}"
    ref = L.WORK / "wong" / sub
    warp = L.logread(ref / "fa2std_warp.nii.gz", "TE62 warp")
    premat = None if s == "TE62" else L.MTE / "wk" / sub / f"{s}_to_ref.mat"
    idx = np.load(L.MTE / "wk" / f"{sub}_{s}.npz")["idx"]
    tmp = wk / "tmp"; tmp.mkdir(exist_ok=True)
    out = {"idx": idx}
    todo = [(f"{v}_{m}", wk / f"{v}_{m}.nii.gz") for v in VARS for m in MAPS] + [("raw_S0", wk / "raw_S0.nii.gz"), ("raw_S2000", wk / "raw_S2000.nii.gz")]
    for name, src in todo:
        o = tmp / f"{name}.nii.gz"
        argv = [str(L.FSLDIR / "bin" / "applywarp"), "-i", str(src), "-r", str(STD), "-w", str(warp), "-o", str(o), "--interp=trilinear"]
        if premat is not None: argv.append(f"--premat={premat}")
        r = subprocess.run(argv, env=ENV, capture_output=True, text=True)
        if r.returncode: raise RuntimeError(r.stderr[-500:])
        out[name] = np.asarray(nib.load(str(o)).dataobj, dtype=np.float32).ravel()[idx]
        o.unlink()
    np.savez_compressed(L.HERE / "wk" / f"std_{sub}_{s}.npz", **out)
    shutil.rmtree(tmp, ignore_errors=True)
    return sub, s, time.time() - t0

def voxel_control():
    res = {}; worst = 0.0
    for sub in L.SUBJECTS:
        for s in L.SERIES:
            sd = sdir(sub, s); wk = L.HERE / "wk" / f"{sub}_{s}"
            mk = np.asarray(nib.load(str(L.logread(sd / "nodif_brain_mask.nii.gz", "control i voxel: mask"))).dataobj) > 0
            row = {}
            for m in MAPS:
                a = np.asarray(nib.load(str(wk / f"raw_{m}.nii.gz")).dataobj, np.float64)
                b = np.asarray(nib.load(str(L.logread(sd / f"f2_{s}_{m}.nii.gz", "control i voxel: stored map"))).dataobj, np.float64)
                row[m] = float(np.abs(a - b)[mk].max()); worst = max(worst, row[m])
            res[f"{sub}/{s}"] = row
    return dict(max_abs_diff=worst, tolerance=1e-6, ok=bool(worst <= 1e-6), by_series=res)

if __name__ == "__main__":
    T0 = time.time()
    OUT = L.HERE / "out"
    vc = voxel_control(); (OUT / "control_i_voxel.json").write_text(json.dumps(vc, indent=1), encoding="utf-8")
    print("voxel control", vc["ok"], vc["max_abs_diff"], flush=True)
    if not vc["ok"]: sys.exit("control (i)(a) failed")
    todo = [(sb, s) for sb in L.SUBJECTS for s in L.SERIES if not (L.HERE / "wk" / f"std_{sb}_{s}.npz").exists()]
    with ProcessPoolExecutor(max_workers=4) as ex:
        for sb, s, dt in ex.map(job, todo): print(sb, s, f"{dt:.0f}s", flush=True)
    # ROI tables on the COMMON mask
    mods = M.repo_modules(); JW, JT, lib, ROI, MT = mods
    label_units = ROI.label_units(); unit_order = ROI.unit_order()
    import nibabel as nib2
    ATL = np.asarray(nib.load(str(ATLAS)).dataobj).ravel()
    rois = {v: {} for v in VARS}; snr = {}; surv = {}
    for sb in L.SUBJECTS:
        D = {s: dict(np.load(L.HERE / "wk" / f"std_{sb}_{s}.npz")) for s in L.SERIES}
        N = {s: dict(np.load(L.MTE / "wk" / f"{sb}_{s}.npz")) for s in L.SERIES}
        idx = D["TE62"]["idx"]
        for s in L.SERIES: assert (D[s]["idx"] == idx).all() and (N[s]["idx"] == idx).all()
        valid = {s: M.valid_mask(N[s]["brain"], N[s]["f2valid"], N[s]["extvalid"]) for s in L.SERIES}
        C = M.common_mask(np.ones(len(idx), bool), [valid[s] for s in L.SERIES])
        lab = ATL[idx]
        surv[sb] = dict(common_voxels=int(C.sum()))
        for v in VARS:
            rois[v][sb] = {}
            for s in L.SERIES:
                arr = {m: D[s][f"{v}_{m}"] for m in MAPS}
                bad = int((~np.isfinite(np.stack(list(arr.values()))[:, C])).sum())
                assert bad == 0, (sb, s, v, bad)
                cnt, means = M.label_stats(arr, lab, C)
                rois[v][sb][s] = {"주": M.unit_table(cnt, means, label_units, unit_order, 10)}
        snr[sb] = {}
        for s in L.SERIES:
            cnt, means = M.label_stats({k: D[s][k] for k in ("raw_S0", "raw_S2000")}, lab, C)
            snr[sb][s] = M.unit_table(cnt, means, label_units, unit_order, 10)
    for v in VARS:
        for sb in L.SUBJECTS:
            d = OUT / f"roi_{v}" / sb; d.mkdir(parents=True, exist_ok=True)
            for s in L.SERIES: (d / f"roi_{s}.json").write_text(json.dumps(rois[v][sb][s], ensure_ascii=False, indent=1), encoding="utf-8")
    (OUT / "unit_signal.json").write_text(json.dumps(snr, ensure_ascii=False, indent=1), encoding="utf-8")
    (OUT / "step3_survival.json").write_text(json.dumps(surv, indent=1), encoding="utf-8")
    (OUT / "runtime_step3.json").write_text(json.dumps(dict(wall_s=time.time() - T0)), encoding="utf-8")
    print("done", time.time() - T0)
