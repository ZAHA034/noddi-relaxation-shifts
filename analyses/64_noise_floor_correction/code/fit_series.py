"""AMICO NODDI fit of one participant x series for several noise-floor variants (same settings as decomp/remeasure/fit_f2.py:
AMICO 2.1.1, dPar 1.7e-3, dIso 3.0e-3, b0_thr 10, series' own brain mask, bvec/bval of the provider's dwi file).
Run with the reference environment (read-only): envs/reference/.venv/bin/python -B fit_series.py <sub> <series> <variant>...
Variant names are defined in nfplan.VARIANTS (method, L, sigma key, sigma multiplier)."""
import json, os, pathlib, shutil, sys, time
import numpy as np
sys.dont_write_bytecode = True
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import nflib as L
import nfcorr
import nfplan as P

def main():
    import nibabel as nib, amico
    sub, s, variants = sys.argv[1], sys.argv[2], sys.argv[3:]
    nth = int(os.environ.get("NF_AMICO_THREADS", "4"))
    base = L.dwi_base(sub, s)
    bvals = np.loadtxt(L.logread(str(base) + ".bval", f"{sub} {s} bval")).ravel()
    bvecs = np.loadtxt(L.logread(str(base) + ".bvec", f"{sub} {s} bvec"))
    bvecs = bvecs.T if bvecs.shape[0] == 3 else bvecs
    dwi_p = L.logread(str(base) + ".nii.gz", f"{sub} {s} DWI for AMICO fits (variants {variants})")
    img = nib.load(str(dwi_p)); data = np.asarray(img.dataobj, dtype=np.float32)
    own = set(json.loads((L.WORK / "wong" / sub / "DONE.json").read_text(encoding="utf-8"))["따로_정합"])
    mk_p = L.logread(L.WORK / "wong" / sub / (f"own_{s}" if s in own else "") / "nodif_brain_mask.nii.gz", f"{sub} {s} brain mask")
    msk_img = nib.load(str(mk_p)); msk = np.asarray(msk_img.dataobj) > 0
    sigma = json.loads((L.HERE / "out" / "sigma.json").read_text(encoding="utf-8")) if any(P.VARIANTS[v]["method"] for v in variants) else None
    wk = L.HERE / "wk" / f"{sub}_{s}"; wk.mkdir(parents=True, exist_ok=True)
    g = bvecs.copy(); nrm = np.linalg.norm(g, axis=1); g[nrm > 0] /= nrm[nrm > 0, None]
    scheme = np.c_[g, bvals]
    study = wk / "amico"; amico.setup()
    # maps independent of the variant (signal levels for per-unit SNR)
    nib.save(nib.Nifti1Image(data[..., bvals <= 10].mean(-1).astype(np.float32), img.affine), str(wk / "raw_S0.nii.gz"))
    nib.save(nib.Nifti1Image(data[..., bvals > 1500].mean(-1).astype(np.float32), img.affine), str(wk / "raw_S2000.nii.gz"))
    t0 = time.time(); first = True
    for v in variants:
        cfg = P.VARIANTS[v]
        d = data
        if cfg["method"]:
            sg = sigma["series"][sub][s][cfg["sigma"]] * cfg["mult"]
            d = nfcorr.correct(np.maximum(data, 0), sg, cfg["method"], cfg["L"]).astype(np.float32)
        subj = study / v; subj.mkdir(parents=True, exist_ok=True)
        nib.save(nib.Nifti1Image(d, img.affine), str(subj / "DWI.nii.gz"))
        nib.save(nib.Nifti1Image(msk.astype(np.uint8), msk_img.affine), str(subj / "mask.nii.gz"))
        np.savetxt(subj / "DWI.scheme", scheme, fmt="%.6f", header="VERSION: BVECTOR", comments="")
        ae = amico.Evaluation(str(study), v)
        ae.set_config("nthreads", nth); ae.set_config("BLAS_nthreads", 1)
        ae.load_data(dwi_filename="DWI.nii.gz", scheme_filename="DWI.scheme", mask_filename="mask.nii.gz", b0_thr=P.AMICO_B0_THR)
        ae.set_model("NODDI"); ae.model.set(dPar=P.DPAR, dIso=P.DISO)
        ae.generate_kernels(regenerate=first); ae.load_kernels(); first = False
        ae.fit(); ae.save_results()
        o = subj / "AMICO" / "NODDI"
        for nm in ("NDI", "FWF", "ODI"):
            shutil.copyfile(o / f"fit_{nm}.nii.gz", wk / f"{v}_{nm}.nii.gz")
        shutil.rmtree(subj)
        print(sub, s, v, f"{time.time()-t0:.0f}s", flush=True)
    shutil.rmtree(study, ignore_errors=True)

if __name__ == "__main__":
    main()
