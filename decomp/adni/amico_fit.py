"""AMICO 2.1.1 NODDI fit of one session, with the manuscript's settings (decomp/remeasure/fit_f2.py, rconfig.py).

    python -I -B amico_fit.py <dwi.nii.gz> <bvals> <bvecs> <mask.nii.gz> <outdir> [nthreads]

Writes NDI.nii.gz, ODI.nii.gz and FWF.nii.gz into outdir and removes AMICO's study folder. Runs in the environment
that has dmri-amico 2.1.1 (the server's envs/reference, or the local .venv). Prints no path.
"""
import os
import pathlib
import shutil
import sys

DPAR, DISO, AMICO_B0_THR = 1.7e-3, 3.0e-3, 10


def scheme(bvals, bvecs):
    """AMICO scheme (gx gy gz b): directions made unit length, zero vectors kept, as in the manuscript's fit."""
    import numpy as np
    g = bvecs.copy()
    nrm = np.linalg.norm(g, axis=1)
    g[nrm > 0] /= nrm[nrm > 0, None]
    return np.c_[g, bvals]


def main(argv=None):
    import numpy as np
    dwi, bval_f, bvec_f, mask_f, outdir = (argv or sys.argv[1:])[:5]
    nth = int((argv or sys.argv[1:])[5]) if len(argv or sys.argv[1:]) > 5 else 4
    out = pathlib.Path(outdir).resolve()
    bvals = np.loadtxt(bval_f).ravel()
    bvecs = np.loadtxt(bvec_f)
    bvecs = bvecs.T if bvecs.shape[0] == 3 else bvecs
    study = out / "amico_study"
    subj = study / "subj"
    subj.mkdir(parents=True, exist_ok=True)
    for src, dst in ((dwi, "DWI.nii.gz"), (mask_f, "mask.nii.gz")):
        if not (subj / dst).exists():
            os.symlink(os.path.abspath(src), subj / dst)
    np.savetxt(subj / "DWI.scheme", scheme(bvals, bvecs), fmt="%.6f", header="VERSION: BVECTOR", comments="")
    import amico
    amico.setup()
    ae = amico.Evaluation(str(study), "subj")
    ae.set_config("nthreads", nth)
    ae.set_config("BLAS_nthreads", 1)
    ae.load_data(dwi_filename="DWI.nii.gz", scheme_filename="DWI.scheme", mask_filename="mask.nii.gz",
                 b0_thr=AMICO_B0_THR)
    ae.set_model("NODDI")
    ae.model.set(dPar=DPAR, dIso=DISO)
    ae.generate_kernels(regenerate=True)
    ae.load_kernels()
    ae.fit()
    ae.save_results()
    o = subj / "AMICO" / "NODDI"
    for nm in ("NDI", "FWF", "ODI"):
        shutil.copyfile(o / f"fit_{nm}.nii.gz", out / f"{nm}.nii.gz")
    shutil.rmtree(study)
    print("AMICO NODDI fit finished.", flush=True)


if __name__ == "__main__":
    main()
