"""Diagnostic E4 (added before any outcome; see AMENDMENTS.md): sigma from the difference of repeated series (TE62 vs TE62R2, TE132 vs TE132R2),
mean-b0 images (4 b0 volumes each) after the rigid series->TE62 transform of ../mte. sigma_E4 = SD(diff)*sqrt(2) with SD = 1.4826 MAD (WM voxels)."""
import json, os, subprocess, sys, pathlib
import numpy as np, nibabel as nib
sys.dont_write_bytecode = True
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import nflib as L
ENV = dict(os.environ, FSLDIR=str(L.FSLDIR), FSLOUTPUTTYPE="NIFTI_GZ", OMP_NUM_THREADS="1", PATH=f"{L.FSLDIR/'bin'}:{os.environ['PATH']}")
res = {}
for sub in L.SUBJECTS:
    wd = L.WORK / "wong" / sub; ref = L.logread(wd / "b0_mean.nii.gz", "E4 ref b0_mean")
    fa = np.asarray(nib.load(str(L.logread(wd / "f2_TE62_FA.nii.gz", "E4 ref FA"))).dataobj)
    mk = np.asarray(nib.load(str(L.logread(wd / "nodif_brain_mask.nii.gz", "E4 ref mask"))).dataobj) > 0
    wm = mk & (fa >= 0.4)
    def inref(s):
        if s == "TE62": return np.asarray(nib.load(str(ref)).dataobj, float)
        src = L.logread(wd / f"own_{s}" / "b0_mean.nii.gz", f"E4 {s} b0_mean")
        out = L.HERE / "wk" / "diag" / f"{sub}_{s}_inref.nii.gz"
        subprocess.run([str(L.FSLDIR / "bin" / "flirt"), "-in", str(src), "-ref", str(ref), "-applyxfm", "-init", str(L.MTE / "wk" / sub / f"{s}_to_ref.mat"), "-out", str(out), "-interp", "trilinear"], env=ENV, check=True)
        r = np.asarray(nib.load(str(out)).dataobj, float); out.unlink(); return r
    res[sub] = {}
    for a, b in (("TE62", "TE62R2"), ("TE132", "TE132R2")):
        da = inref(a) - inref(b)
        sd = 1.4826 * np.median(np.abs(da[wm] - np.median(da[wm])))
        res[sub][f"{a}_vs_{b}"] = dict(sd_diff=float(sd), sigma_E4=float(sd * np.sqrt(2)), n=int(wm.sum()), median_diff=float(np.median(da[wm])))
        print(sub, a, b, res[sub][f"{a}_vs_{b}"], flush=True)
(L.HERE / "out" / "sigma_E4_diagnostic.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
