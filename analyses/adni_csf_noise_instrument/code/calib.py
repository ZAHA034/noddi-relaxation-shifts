"""CSF noise-floor instrument calibration (plan ../PLAN.md; sha256 in ../PLAN.sha256).
    <repo>/envs/reference/.venv/bin/python -I -B calib.py
Uses the scheme, the compartment library and the AMICO fitter of ../../lesion_snr_sim/code (read-only imports); writes ../out/calibration.json.
"""
from __future__ import annotations

import json
import os
import pathlib
import shutil
import sys
import time

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent.parent
SIM = HERE.parent / "lesion_snr_sim" / "code"
sys.path.insert(0, str(SIM))
import numpy as np  # noqa: E402

import lesion_lib as L  # noqa: E402
from fitter import Fitter  # noqa: E402

SNRS = (4.0, 5.7, 8.0, 11.3, 16.0, 22.6, 32.0, 45.3, 64.0, 90.5, 128.0, 181.0)
N = 2000
S0 = 1000.0
SEED = 20261203
DISO = 3.0e-3


def phi_of(data, ffit, b0mask):
    b0v = data[:, b0mask].mean(axis=1)
    return float(np.mean(b0v * (1.0 - ffit)) / np.mean(b0v))


def main():
    global SNRS, SEED
    a1 = "--a1" in sys.argv
    if a1:                                   # AMENDMENTS.md A1: finer grid around the saturation, next seed
        SNRS, SEED = (16.0, 18.0, 20.0, 22.6, 25.4, 28.5, 32.0), 20261204
    t0 = time.time()
    bvals, bvecs = L.adni_scheme()
    lib = L.Library("ADNI", bvals, bvecs)
    work = HERE / "wk"
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir()
    fit = Fitter(lib, str(work))
    b0mask = bvals <= 10
    csf = S0 * np.exp(-bvals * DISO)
    # secondary: 3 % white-matter-like tissue (nu 0.6, ODI 0.2, fibre along x, dpar 1.7, T2 82.5/52 ms) + 97 % CSF (T2 1500 ms), TE 71 ms
    fd = 0
    w_in, w_en, w_csf = np.exp(-L.TE / 82.5), np.exp(-L.TE / 52.0), np.exp(-L.TE / 1500.0)
    tissue = 0.6 * w_in * lib.e_ic(1.7, 0.2, fd) + 0.4 * w_en * lib.e_ec(1.7, 0.6, 0.2, fd)
    mix = 0.03 * tissue + 0.97 * w_csf * lib.e_iso()
    mix = S0 * mix / mix[b0mask].mean()
    rng = np.random.default_rng(SEED)
    out = dict(plan_sha256=(HERE / "PLAN.sha256").read_text().split()[0], scheme="7 b0, 6 x 500, 48 x 1000, 60 x 2000", n_per_level=N,
               snr=list(SNRS), phi=[], phi_pv3=[])
    for name, sig in (("nf", csf), ("nf_pv3", mix)):
        f = fit.fit(np.tile(sig, (2, 1)).astype(np.float32))[:, 2]
        out[f"phi_{name}"] = phi_of(np.tile(sig, (2, 1)), f, b0mask)
    for snr in SNRS:
        for key, sig in (("phi", csf), ("phi_pv3", mix)):
            z = rng.standard_normal((2, N, bvals.size))
            sd = S0 / snr
            data = np.sqrt((sig + z[0] * sd) ** 2 + (z[1] * sd) ** 2).astype(np.float32)
            ffit = fit.fit(data)[:, 2]
            out[key].append(phi_of(data.astype(np.float64), ffit, b0mask))
    p = np.array(out["phi"])
    out["monotone_decreasing"] = bool(np.all(np.diff(p) < 0))
    out["wall_s"] = time.time() - t0
    (HERE / "out").mkdir(exist_ok=True)
    (HERE / "out" / ("calibration_A1.json" if a1 else "calibration.json")).write_text(json.dumps(out, indent=1), encoding="utf-8")
    shutil.rmtree(work, ignore_errors=True)
    print(json.dumps({k: out[k] for k in ("phi_nf", "phi_nf_pv3", "monotone_decreasing", "wall_s")}, indent=1))
    for s, a, b in zip(SNRS, out["phi"], out["phi_pv3"]):
        print(f"SNR {s:6.1f}  phi {a:.4f}  phi(3 % tissue) {b:.4f}")


if __name__ == "__main__":
    main()
