"""Phase 1: a synthetic participant (no participant file is read). Native grid 84 × 84 × 48, 2.5 mm, 64 measurements on the
reviewer's synthetic scheme (4 b0, 30 directions at b 700, 30 rotated at b 2000). Tissue states follow the FMRIB58 FA template
resampled to the native grid by world coordinates; signals from AMICO's synthesis classes; Rician noise SNR 25 at S0 1000.
The «stored» fit is made with the repository's remeasure/fit_f2.py (the paper's fitter code), the warp is an affine from the
headers (flirt -usesqform → convertwarp) and the «stored» ROI table with roi.extract, as remeasure to_std_and_roi.
Writes work/synth/sub-syn/... and work/synth/src.json.
"""
from __future__ import annotations

import json
import math
import os
import pathlib
import subprocess
import sys
import time

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402

import e2_lib as L  # noqa: E402
import e2_phase1_unit as U  # noqa: E402

ROOT = L.WORK / "synth"
SUB = "sub-syn"
TE = 72
SIGMA = 40.0


def main():
    import nibabel as nib
    from scipy.ndimage import map_coordinates
    t0 = time.time()
    wd = ROOT / SUB / f"own_TE{TE}"
    wd.mkdir(parents=True, exist_ok=True)
    stem = ROOT / SUB / f"{SUB}_acq-TE{TE}_dwi"
    bvals, bvecs = U.reviewer_scheme()
    np.savetxt(str(stem) + ".bval", bvals[None, :], fmt="%g")
    np.savetxt(str(stem) + ".bvec", bvecs.T, fmt="%.6f")
    shape, vox = (84, 84, 48), 2.5
    ctr = np.array([0.0, -18.0, 18.0])
    aff = np.diag([-vox, vox, vox, 1.0])
    aff[:3, 3] = ctr - aff[:3, :3] @ ((np.array(shape) - 1) / 2)
    tpl = nib.load(str(L.TEMPLATE_NOEXT) + ".nii.gz")
    ijk = np.indices(shape).reshape(3, -1)
    world = aff[:3, :3] @ ijk + aff[:3, 3:4]
    tv = np.linalg.inv(tpl.affine)[:3, :3] @ world + np.linalg.inv(tpl.affine)[:3, 3:4]
    fa_t = map_coordinates(np.asarray(tpl.dataobj, float), tv, order=1, mode="constant").reshape(shape) / 10000.0
    mask = fa_t > 0.02
    fa = np.clip(fa_t, 0, 0.85)
    nu = 0.30 + 0.55 * fa
    odi = np.clip(0.45 - 0.45 * fa, 0.04, 0.9)
    fiso = 0.02 + 0.5 * np.clip(0.15 - fa, 0, None)
    x, y, z = world.reshape(3, *shape)
    th = 0.9 + 0.7 * np.sin(x / 25.0)
    ph = 1.1 * np.cos(y / 30.0) + z / 40.0
    dirs = np.stack([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)], -1)
    S0 = 1000.0 * (1 + 0.15 * np.sin(z / 35.0))
    comp = L.Comp(bvals, bvecs)
    idx = np.flatnonzero(mask.ravel())
    sig = np.zeros((mask.size, 64))
    for n, i in enumerate(idx):
        k = L.odi_to_kappa(odi.ravel()[i])
        d = dirs.reshape(-1, 3)[i]
        sig[i] = S0.ravel()[i] * comp.noddi(nu.ravel()[i], k, fiso.ravel()[i], d)
    rng = np.random.default_rng(20261211)
    noisy = np.hypot(sig + rng.standard_normal(sig.shape) * SIGMA, rng.standard_normal(sig.shape) * SIGMA)
    noisy[~mask.ravel()] = np.hypot(rng.standard_normal(((~mask).sum(), 64)) * SIGMA, rng.standard_normal(((~mask).sum(), 64)) * SIGMA)
    nib.save(nib.Nifti1Image(noisy.reshape(*shape, 64).astype(np.float32), aff), str(stem) + ".nii.gz")
    nib.save(nib.Nifti1Image(mask.astype(np.uint8), aff), str(wd / "nodif_brain_mask.nii.gz"))
    nib.save(nib.Nifti1Image((fa_t * 10000).astype(np.float32), aff), str(wd / "native_fa_tpl.nii.gz"))
    t_sig = time.time() - t0
    # «stored» fit with the repository's fit_f2.py (reference environment, 2 threads)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS="2", MKL_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", CUDA_VISIBLE_DEVICES="")
    env.pop("VIRTUAL_ENV", None)
    py = L.REPO / "envs" / "reference" / ".venv" / "bin" / "python"
    r = subprocess.run([str(py), "-I", "-B", str(L.REPO / "decomp" / "remeasure" / "fit_f2.py"), str(wd), str(stem) + ".nii.gz", str(stem) + ".bval",
                        str(stem) + ".bvec", str(wd / "nodif_brain_mask.nii.gz"), "700", f"f2_TE{TE}", "2"], cwd=str(wd), env=env, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(r.stdout[-2000:] + r.stderr[-2000:])
    # affine warp from the headers
    fenv = L.fsl_env()
    fenv["FSLOUTPUTTYPE"] = "NIFTI_GZ"
    subprocess.run([str(L.FSLDIR / "bin" / "flirt"), "-in", str(wd / "native_fa_tpl.nii.gz"), "-ref", str(L.TEMPLATE_NOEXT), "-applyxfm", "-usesqform",
                    "-omat", str(wd / "nat2std.mat"), "-out", str(wd / "tmp_flirt")], env=fenv, check=True)
    (wd / "tmp_flirt.nii.gz").unlink(missing_ok=True)
    subprocess.run([str(L.FSLDIR / "bin" / "convertwarp"), f"--ref={L.TEMPLATE_NOEXT}", f"--premat={wd / 'nat2std.mat'}", f"--out={wd / 'fa2std_warp'}", "--relout"],
                   env=fenv, check=True)
    # «stored» ROI table (as remeasure to_std_and_roi; NDI, FWF, ODI only — the unit NDI does not depend on the other maps)
    R = L.roi_module()
    tmp = wd / "tmp"
    tmp.mkdir(exist_ok=True)
    std = {}
    for f in ("NDI", "FWF", "ODI"):
        std[f] = L.applywarp(wd / f"f2_TE{TE}_{f}.nii.gz", tmp / f"std_{f}", wd / "fa2std_warp.nii.gz")
    aux = [L.applywarp(wd / "nodif_brain_mask.nii.gz", tmp / "std_mask", wd / "fa2std_warp.nii.gz", "nn")]
    for v in ("extvalid", "f2valid"):
        aux.append(L.applywarp(wd / f"f2_TE{TE}_{v}.nii.gz", tmp / f"std_{v}", wd / "fa2std_warp.nii.gz"))
    res = R.extract(std, *aux)
    (wd / f"roi_TE{TE}.json").write_text(json.dumps(res, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    # check of the synthetic warp: warped native template-FA against the template
    wfa = np.asarray(nib.load(str(L.applywarp(wd / "native_fa_tpl.nii.gz", tmp / "std_fa", wd / "fa2std_warp.nii.gz"))).dataobj, float)
    t = np.asarray(tpl.dataobj, float)
    sel = (t > 2000) & (wfa > 0)
    warp_r = float(np.corrcoef(t[sel], wfa[sel])[0, 1])
    for p in tmp.iterdir():
        p.unlink()
    tmp.rmdir()
    src = dict(mode="synth", sub=SUB, te=TE, series=f"TE{TE}", p=1, read_log=str(ROOT / "read_log_synth.jsonl"),
               dwi=str(stem) + ".nii.gz", bval=str(stem) + ".bval", bvec=str(stem) + ".bvec", mask=str(wd / "nodif_brain_mask.nii.gz"),
               stored={k: str(wd / f"f2_TE{TE}_{k}.nii.gz") for k in ("NDI", "ODI", "FWF", "FA", "f2valid", "extvalid")},
               warp=str(wd / "fa2std_warp.nii.gz"), roi_table=str(wd / f"roi_TE{TE}.json"), work=str(ROOT / f"{SUB}_TE{TE}"), load_fa=True,
               sigma={"Q-d": SIGMA, "Q-30": float("nan"), "Q-15": float("nan")})
    (ROOT / "src.json").write_text(json.dumps(src, indent=1))
    info = dict(n_mask=int(mask.sum()), t_signals_s=t_sig, wall_s=time.time() - t0, warp_check_r=warp_r,
                n_units_stored=sum(v["NDI"] is not None for v in res["주"].values()))
    (ROOT / "synth_subject.json").write_text(json.dumps(info, indent=1))
    print(info, flush=True)


if __name__ == "__main__":
    main()
