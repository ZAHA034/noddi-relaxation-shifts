"""PLAN Section 1, last item: noise-free expectation on a scheme (no voxel value is opened).
State grid ν 0.30, 0.45, 0.60, 0.75, 0.85 × ODI 0.05, 0.12, 0.25, 0.45 × FISO 0, 0.05, 0.15 × fibre directions 0 and 3 of
config.FIBRE_DIRS; S0 1000; grid points P1–P7 at the scheme's TE; fitted with the paper's fitter (compact one-row volume).
baseline_tie: extra-neurite d⊥ kept at the baseline fraction (as E2); apparent_tie: d⊥ follows the apparent fraction.
"""
from __future__ import annotations

import math
import os
import pathlib
import shutil

for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_k] = "2"
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import numpy as np  # noqa: E402

import e2_lib as L  # noqa: E402

NUS = (0.30, 0.45, 0.60, 0.75, 0.85)
ODIS = (0.05, 0.12, 0.25, 0.45)
FS = (0.0, 0.05, 0.15)
FDIRS = (0, 3)
S0 = 1000.0


def fit_rows(study: pathlib.Path, bvals, bvecs, rows: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    import amico
    import nibabel as nib
    from amico.util import set_verbose
    set_verbose(0)
    shutil.rmtree(study, ignore_errors=True)
    (study / "subj").mkdir(parents=True)
    np.savetxt(study / "subj" / "DWI.scheme", L.scheme_table(bvals, bvecs), fmt="%.6f", header="VERSION: BVECTOR", comments="")
    n = len(rows)
    nib.save(nib.Nifti1Image(rows.reshape(n, 1, 1, -1).astype(np.float32), np.eye(4)), str(study / "subj" / "DWI.nii"))
    nib.save(nib.Nifti1Image(np.ones((n, 1, 1), np.uint8), np.eye(4)), str(study / "subj" / "mask.nii"))
    amico.setup()
    ae = amico.Evaluation(str(study), "subj")
    ae.set_config("nthreads", L.AMICO_NTHREADS)
    ae.set_config("BLAS_nthreads", 1)
    ae.load_data(dwi_filename="DWI.nii", scheme_filename="DWI.scheme", mask_filename="mask.nii", b0_thr=L.B0_THR)
    ae.set_model("NODDI")
    ae.model.set(dPar=L.DPAR * 1e-3, dIso=L.DISO * 1e-3)
    ae.generate_kernels(regenerate=True)
    ae.load_kernels()
    ae.fit()
    names = list(ae.model.maps_name)
    out = ae.RESULTS["MAPs"].reshape(n, -1).astype(float)
    shutil.rmtree(study, ignore_errors=True)
    return out[:, names.index("NDI")], out[:, names.index("ODI")], out[:, names.index("FWF")]


def expectation(bvals, bvecs, te: float, study: pathlib.Path, keys=tuple(L.GRID)) -> dict:
    cfg = L.load_module("config", L.MODULE_PATHS["config.py"])
    comp = L.Comp(bvals, bvecs)
    states = [(nu, odi, f, fd) for nu in NUS for odi in ODIS for f in FS for fd in FDIRS]
    rows, tags = [], []
    for s, (nu, odi, f, fd) in enumerate(states):
        k, d = cfg.odi_to_kappa(odi), cfg.FIBRE_DIRS[fd]
        ei, ee = comp.e_in(k, d), comp.e_en(nu, k, d)
        rows.append(S0 * ((1 - f) * (nu * ei + (1 - nu) * ee) + f * comp.e_iso)); tags.append(("base", s, None))
        for g in keys:
            ai, ae, _ = L.amps(g, te)
            rows.append(S0 * ((1 - f) * (ai * nu * ei + ae * (1 - nu) * ee) + f * comp.e_iso)); tags.append(("BT", s, g))
            Wt = (1 - f) * (ai * nu + ae * (1 - nu)) + f
            nua = ai * nu / (ai * nu + ae * (1 - nu))
            fa = f / Wt
            rows.append(S0 * Wt * comp.noddi(nua, k, fa, d)); tags.append(("AT", s, g))
    ndi, _, _ = fit_rows(study, bvals, bvecs, np.array(rows))
    ix = {t: i for i, t in enumerate(tags)}
    out = {}
    for g in keys:
        dan = L.amps(g, te)[2]
        res = {}
        for nm, lab in (("BT", "baseline_tie"), ("AT", "apparent_tie")):
            r = np.array([(L.logit(ndi[ix[(nm, s, g)]]) - L.logit(ndi[ix[("base", s, None)]])) / dan for s in range(len(states))])
            res[lab] = dict(median=float(np.median(r)), p05=float(np.percentile(r, 5)), p95=float(np.percentile(r, 95)),
                            mean=float(r.mean()), min=float(r.min()), max=float(r.max()))
        out[g] = res
    base_err = np.array([abs(float(L.logit(ndi[ix[("base", s, None)]])) - float(L.logit(st[0]))) for s, st in enumerate(states)])
    out["_baseline_recovery"] = dict(median_abs_dlogit=float(np.median(base_err)), max_abs_dlogit=float(base_err.max()))
    return out
