"""fitter — AMICO 2.1.1 NODDI fit (reference environment only). Copied from rev_v18/bias_compare/code/fitter.py
(itself a copy of rev_v17q/sim/code/fitter.py) with one change: `amico.setup()` is not called, because it only precomputes
rotation matrices that already exist in the AMICO cache (~/.dipy, ndirs 500 present); this keeps every write inside this
folder. Fit settings unchanged: d∥ 1.7, d_iso 3.0 µm²/ms, b0 threshold 10, nthreads 1, BLAS 1, no Rician debiasing.
Note (AMICO 2.1.1 core.fit): negative normalised signals are set to 0 before fitting.
"""
from __future__ import annotations

import os
import pathlib
import shutil

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
import nibabel as nib  # noqa: E402
import numpy as np  # noqa: E402
import amico  # noqa: E402
from amico.util import set_verbose  # noqa: E402

set_verbose(0)


class Fitter:
    def __init__(self, lib, root: str):
        self.lib = lib
        self.study = pathlib.Path(root) / f"amico_{lib.name}"
        shutil.rmtree(self.study, ignore_errors=True)
        (self.study / "subj").mkdir(parents=True)
        g = lib.bvecs.copy()
        nr = np.linalg.norm(g, axis=1)
        g[nr > 0] /= nr[nr > 0, None]
        np.savetxt(self.study / "subj" / "DWI.scheme", np.c_[g, lib.bvals], fmt="%.6f", header="VERSION: BVECTOR", comments="")
        self.first = True

    def fit(self, data: np.ndarray) -> np.ndarray:
        """data (N, nS) -> (N, 3) = NDI, ODI, FWF."""
        n = len(data)
        sub = self.study / "subj"
        nib.save(nib.Nifti1Image(data.reshape(n, 1, 1, -1).astype(np.float32), np.eye(4)), str(sub / "DWI.nii"))
        nib.save(nib.Nifti1Image(np.ones((n, 1, 1), np.uint8), np.eye(4)), str(sub / "mask.nii"))
        ae = amico.Evaluation(str(self.study), "subj")
        ae.set_config("nthreads", 1)
        ae.set_config("BLAS_nthreads", 1)
        ae.load_data(dwi_filename="DWI.nii", scheme_filename="DWI.scheme", mask_filename="mask.nii", b0_thr=10)
        ae.set_model("NODDI")
        ae.model.set(dPar=1.7e-3, dIso=3.0e-3)
        ae.generate_kernels(regenerate=self.first)
        self.first = False
        ae.load_kernels()
        ae.fit()
        names = list(ae.model.maps_name)
        out = ae.RESULTS["MAPs"].reshape(n, -1)
        return out[:, [names.index("NDI"), names.index("ODI"), names.index("FWF")]].astype(np.float64)
