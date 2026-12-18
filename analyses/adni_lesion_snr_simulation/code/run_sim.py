"""run_sim — fits one noise arm (PLAN.md section 3) in ONE process and writes <outdir>/arm_<arm>.npz + arm_<arm>_meta.json.
    python -I -B run_sim.py <arm> <outdir> <workdir> [--pilot]
arm: nf (noise-free, 1 voxel per type, groups + EQ) | R12 | R6 | R4 (Rician) | G6 (Gaussian real channel).
--pilot: n = 50 per type, groups A and L2 only; prints timing only (outputs are deleted unread).
"""
from __future__ import annotations

import json
import os
import pathlib
import resource
import shutil
import sys
import time

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402

import lesion_lib as L  # noqa: E402
from fitter import Fitter  # noqa: E402

ARMS = {"nf": ("none", float("inf")), "R12": ("rician", 12.0), "R6": ("rician", 6.0), "R4": ("rician", 4.0), "G6": ("gauss", 6.0)}
N_PER_TYPE = 2000


def rss_mb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def main():
    arm, out, work = sys.argv[1], pathlib.Path(sys.argv[2]), pathlib.Path(sys.argv[3])
    pilot = "--pilot" in sys.argv
    noise, snr = ARMS[arm]
    out.mkdir(parents=True, exist_ok=True)
    work = work / arm
    work.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    bvals, bvecs = L.adni_scheme()
    lib = L.Library("ADNI", bvals, bvecs)
    fit = Fitter(lib, str(work))
    nS, nT = bvals.size, len(L.TYPES)
    if noise == "none":
        n, groups = 1, list(L.GROUPS) + list(L.NF_EXTRA)
    else:
        n = 50 if pilot else N_PER_TYPE
        groups = ["A", "L2"] if pilot else list(L.GROUPS)
        # common random numbers: the same standard-normal draws for every group and every noisy arm (main stream),
        # an independent stream for the L0 copy of NAWM (null check)
        rz = np.random.default_rng(np.random.SeedSequence([L.SEED, 1]))
        z_main = (rz.standard_normal((nT * n, nS)), rz.standard_normal((nT * n, nS)))
        rn = np.random.default_rng(np.random.SeedSequence([L.SEED, 2]))
        z_null = (rn.standard_normal((nT * n, nS)), rn.standard_normal((nT * n, nS)))
    print(f"[{arm}] ready {time.time()-t0:.1f}s n/type {n} rss {rss_mb():.0f} MB", flush=True)
    store, timing = {}, {}
    for g in groups:
        t1 = time.time()
        S = L.signals(lib, g)
        z = None if noise == "none" else (z_null if g == "L0" else z_main)
        d = L.make_data(S, n, snr, z, noise)
        r = fit.fit(d)
        if not np.isfinite(r).all():
            sys.exit(f"[{arm}] non-finite fit output in group {g}")
        for j, nm in enumerate(("ndi", "odi", "fwf")):
            store[f"{g}__{nm}"] = r[:, j].reshape(nT, n).astype(np.float32)
        timing[g] = time.time() - t1
        print(f"[{arm}] {g}: {len(d)} voxels in {timing[g]:.1f}s rss {rss_mb():.0f} MB", flush=True)
    tag = f"pilot_{arm}" if pilot else f"arm_{arm}"
    np.savez_compressed(out / f"{tag}.npz", **store)
    json.dump(dict(arm=arm, noise=noise, snr=snr, n_per_type=n, groups=groups, seed=L.SEED, te=L.TE, n_volumes=int(nS),
                   wall_s=time.time() - t0, peak_rss_mb=rss_mb(), group_seconds=timing),
              open(out / f"{tag}_meta.json", "w"), indent=1)
    shutil.rmtree(work, ignore_errors=True)
    print(f"[{arm}] DONE wall {time.time()-t0:.0f}s peak rss {rss_mb():.0f} MB", flush=True)


if __name__ == "__main__":
    main()
