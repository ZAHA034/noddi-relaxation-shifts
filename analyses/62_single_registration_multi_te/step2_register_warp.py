"""RULES.md §2 — rigid registration of each series b0 → TE62 b0 (flirt 6 dof) · controls · checks; then standard-space maps from a single resampling (premat + the fa2std_warp of TE62),
sampled at the skeleton ∩ label voxels (B) and saved to wk/<sub>_<series>.npz. Usage: python -B step2_register_warp.py [subject …]
FSL single-threaded · 4 parallel processes.
"""
import json, os, sys, time, pathlib, subprocess, shutil
import numpy as np
sys.dont_write_bytecode = True
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import mte_lib as L
from concurrent.futures import ProcessPoolExecutor

HERE = L.HERE
WK = HERE / "wk"; WK.mkdir(exist_ok=True)
ENV = dict(os.environ, FSLDIR=str(L.FSLDIR), FSLOUTPUTTYPE="NIFTI_GZ", OMP_NUM_THREADS="1", CUDA_VISIBLE_DEVICES="",
           PATH=f"{L.FSLDIR / 'bin'}:{os.environ.get('PATH', '')}")
STD = L.FSLDIR / "data" / "standard" / "FMRIB58_FA_1mm.nii.gz"
ATLAS = L.REPO / "prereg" / "artifacts" / "atlas" / "JHU-ICBM-labels-1mm.nii.gz"
SKEL = L.FSLDIR / "data" / "standard" / "FMRIB58_FA-skeleton_1mm.nii.gz"
FEATS = ("NDI", "FWF", "ODI")


def sh(argv, cwd=None):
    r = subprocess.run([str(a) for a in argv], env=ENV, capture_output=True, text=True, cwd=cwd)
    if r.returncode != 0:
        raise RuntimeError(f"{argv[:3]} -> {r.returncode}\n{r.stdout[-800:]}{r.stderr[-800:]}")


def fsl(x): return str(L.FSLDIR / "bin" / x)


def sdir(sub, s):
    wd = L.WORK / "wong" / sub
    own = set(json.loads((wd / "DONE.json").read_text(encoding="utf-8"))["따로_정합"])
    return wd / f"own_{s}" if s in own else wd


def fsl_coords(img, ijk):
    pix = np.asarray(img.header.get_zooms()[:3], float)
    ijk = ijk.astype(float).copy()
    if np.linalg.det(img.affine[:3, :3]) > 0:
        ijk[:, 0] = img.shape[0] - 1 - ijk[:, 0]
    return ijk * pix


def max_disp(mat, pts):
    P = np.c_[pts, np.ones(len(pts))]
    return float(np.linalg.norm((P @ mat.T)[:, :3] - pts, axis=1).max())


def flirt(src, ref, omat, refw, cwd):
    sh([fsl("flirt"), "-in", src, "-ref", ref, "-dof", 6, "-cost", "normmi", "-searchcost", "normmi", "-nosearch", "-refweight", refw, "-omat", omat], cwd)
    return np.loadtxt(omat)


def ncc(a, b, m):
    a, b = a[m], b[m]
    return float(np.corrcoef(a, b)[0, 1])


def prepare_ref(sub):
    """Shared files on the reference (TE62) side — dilated mask · controls (C1 · C2)."""
    import nibabel as nib
    out = WK / sub; out.mkdir(exist_ok=True)
    rd = sdir(sub, L.REF)
    b0 = L.logread(rd / "b0_mean.nii.gz", "ref b0"); mk = L.logread(rd / "nodif_brain_mask.nii.gz", "ref mask")
    sh([fsl("fslmaths"), mk, "-dilM", out / "ref_mask_dil.nii.gz"])
    img = nib.load(str(b0)); mimg = nib.load(str(mk))
    pts = fsl_coords(mimg, np.argwhere(np.asarray(mimg.dataobj) > 0))
    vox = float(min(img.header.get_zooms()[:3]))
    m1 = flirt(b0, b0, out / "ctrl_self.mat", out / "ref_mask_dil.nii.gz", out)
    d1 = max_disp(m1, pts) / vox
    a = np.asarray(img.dataobj, dtype=np.float32); sh2 = np.zeros_like(a); sh2[2:] = a[:-2]
    p2 = out / "ctrl_shift2.nii.gz"; nib.save(nib.Nifti1Image(sh2, img.affine, img.header), str(p2))
    m2 = flirt(p2, b0, out / "ctrl_shift2.mat", out / "ref_mask_dil.nii.gz", out)
    d2 = max_disp(m2, pts) / float(img.header.get_zooms()[0])
    c = dict(C1_self_max_disp_vox=d1, C1_pass=bool(d1 <= 0.25), C2_shift2_max_disp_vox=d2,
             C2_pass=bool(abs(d2 - 2.0) <= 0.25 and not d2 <= 0.5), voxel_mm=vox)
    c["pass"] = bool(c["C1_pass"] and c["C2_pass"])
    return c


def job(args):
    sub, s = args
    import nibabel as nib
    t0 = time.time()
    out = WK / sub; out.mkdir(exist_ok=True)
    rd, sd = sdir(sub, L.REF), sdir(sub, s)
    ref_b0, ref_mask = L.logread(rd / "b0_mean.nii.gz", "ref b0"), rd / "nodif_brain_mask.nii.gz"
    warp = L.logread(rd / "fa2std_warp.nii.gz", "ref warp")
    reg = {}
    premat = None
    if s != L.REF:
        b0 = L.logread(sd / "b0_mean.nii.gz", f"{s} b0")
        smask = sd / "nodif_brain_mask.nii.gz"
        premat = out / f"{s}_to_ref.mat"
        M = flirt(b0, ref_b0, premat, out / "ref_mask_dil.nii.gz", out)
        mimg = nib.load(str(ref_mask)); pts = fsl_coords(mimg, np.argwhere(np.asarray(mimg.dataobj) > 0))
        vox = float(min(nib.load(str(ref_b0)).header.get_zooms()[:3]))
        # A2 inverse transform: reference → series (weighted by that series' dilated mask)
        sh([fsl("fslmaths"), smask, "-dilM", out / f"{s}_mask_dil.nii.gz"])
        Mi = flirt(ref_b0, b0, out / f"{s}_from_ref.mat", out / f"{s}_mask_dil.nii.gz", out)
        inc = max_disp(Mi @ M, pts) / vox
        # A3 NCC: before registration (identity) · after
        sh([fsl("flirt"), "-in", b0, "-ref", ref_b0, "-applyxfm", "-init", premat, "-out", out / f"{s}_b0_reg.nii.gz", "-interp", "trilinear"])
        a_ref = np.asarray(nib.load(str(ref_b0)).dataobj, float); a_id = np.asarray(nib.load(str(b0)).dataobj, float)
        a_reg = np.asarray(nib.load(str(out / f"{s}_b0_reg.nii.gz")).dataobj, float)
        md = np.asarray(nib.load(str(out / "ref_mask_dil.nii.gz")).dataobj) > 0
        reg = dict(max_disp_mm=max_disp(M, pts), max_disp_vox=max_disp(M, pts) / vox, translation_mm=M[:3, 3].tolist(), mat=M.tolist(),
                   inverse_consistency_max_disp_vox=inc, A2_pass=bool(inc <= 0.25),
                   ncc_identity=ncc(a_ref, a_id, md), ncc_registered=ncc(a_ref, a_reg, md))
        reg["A3_pass"] = bool(reg["ncc_registered"] >= reg["ncc_identity"])
        Path_ = out / f"{s}_b0_reg.nii.gz"; Path_.unlink(missing_ok=True)
    # to standard space — a single resampling
    atlas = np.asarray(nib.load(str(ATLAS)).dataobj); skel = np.asarray(nib.load(str(SKEL)).dataobj)
    B = (skel >= 2000) & (atlas > 0)
    idx = np.flatnonzero(B.ravel())
    tmp = out / f"tmp_{s}"; tmp.mkdir(exist_ok=True)

    def wp(name, src, interp="trilinear", use_pre=True, wfile=warp):
        o = tmp / f"{name}.nii.gz"
        argv = [fsl("applywarp"), "-i", L.logread(src, f"{s} {name}"), "-r", STD, "-w", wfile, "-o", o, f"--interp={interp}"]
        if use_pre and premat is not None:
            argv.append(f"--premat={premat}")
        sh(argv)
        v = np.asarray(nib.load(str(o)).dataobj, dtype=np.float32).ravel()[idx]
        o.unlink()
        return v
    vec = {f: wp(f, sd / f"f2_{s}_{f}.nii.gz") for f in FEATS}
    vec["FA_new"] = wp("FA", sd / f"f2_{s}_FA.nii.gz")
    vec["f2valid"] = wp("f2valid", sd / f"f2_{s}_f2valid.nii.gz")
    vec["extvalid"] = wp("extvalid", sd / f"f2_{s}_extvalid.nii.gz")
    vec["brain"] = wp("brain", sd / "nodif_brain_mask.nii.gz", interp="nn")
    vec["FA_orig"] = wp("FAo", sd / f"f2_{s}_FA.nii.gz", use_pre=False, wfile=L.logread(sd / "fa2std_warp.nii.gz", f"{s} own warp"))
    if s == L.REF:
        vec["dti_FA"] = wp("dtiFA", rd / "dti_FA.nii.gz")
    np.savez_compressed(WK / f"{sub}_{s}.npz", idx=idx, **vec)
    shutil.rmtree(tmp, ignore_errors=True)
    return sub, s, reg, time.time() - t0


if __name__ == "__main__":
    subs = sys.argv[1:] or list(L.SUBJECTS)
    T0 = time.time()
    res = {sb: {"controls": prepare_ref(sb), "series": {}} for sb in subs}
    print("controls:", json.dumps({sb: res[sb]["controls"] for sb in subs}), flush=True)
    jobs = [(sb, s) for sb in subs for s in L.SERIES]
    times = {}
    with ProcessPoolExecutor(max_workers=4) as ex:
        for sb, s, reg, dt in ex.map(job, jobs):
            res[sb]["series"][s] = reg; times[f"{sb}/{s}"] = dt
            print(sb, s, f"{dt:.0f}s", {k: reg.get(k) for k in ("max_disp_vox", "inverse_consistency_max_disp_vox", "ncc_identity", "ncc_registered")}, flush=True)
    name = "registration.json" if len(subs) == 3 else f"registration_{'_'.join(subs)}.json"
    (HERE / "out" / name).write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")
    (HERE / "out" / f"runtime_step2_{'_'.join(subs)}.json").write_text(json.dumps(dict(wall_s=time.time() - T0, per_job_s=times), indent=1), encoding="utf-8")
    print("wall", time.time() - T0)
