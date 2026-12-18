"""run_bias — fits every scenario (PLAN.md) in ONE process and writes out/results_raw.json (+ per-voxel NDI npz).
    python -I -B run_bias.py <outdir> <workdir> [--pilot]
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

import bias_lib as B  # noqa: E402
from fitter import Fitter  # noqa: E402


def scenarios():
    """key -> (params, pair-with key). Group A keys have pair None."""
    S = {}
    A0 = B.base()
    S["A0"] = (A0, None)
    S["T2_both"] = (B.base(t2in=B.T2_IN * B.LEN_T2, t2en=B.T2_EN * B.LEN_T2), "A0")
    S["T2_en"] = (B.base(t2en=B.T2_EN * B.LEN_T2), "A0")
    S["T2_in"] = (B.base(t2in=B.T2_IN * B.LEN_T2), "A0")
    for k, f in (("DPAR_m10", 0.9), ("DPAR_m20", 0.8), ("DPAR_p10", 1.1)):
        S[k] = (B.base(dpar=round(B.DPAR0 * f, 6)), "A0")
    S["PD_5"] = (B.base(rho_en=1.05), "A0")
    S["PD_10"] = (B.base(rho_en=1.10), "A0")
    S["DISO_25"] = (B.base(diso=2.5), "A0")
    for TR in B.TRS:
        for r in B.RATIOS:
            t1in, t1en = B.t1_pair(r)
            tag = f"TR{int(TR)}_r{r:.3f}"
            S[f"A_T1_{tag}"] = (B.base(TR=TR, t1in=t1in, t1en=t1en), None)
            S[f"T1_both_{tag}"] = (B.base(TR=TR, t1in=t1in * B.LEN_T1, t1en=t1en * B.LEN_T1), f"A_T1_{tag}")
            S[f"T1_en_{tag}"] = (B.base(TR=TR, t1in=t1in, t1en=t1en * B.LEN_T1), f"A_T1_{tag}")
    return S


def rss_mb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def fit_set(fit, data):
    r = fit.fit(data)
    return r[:, 0]


def main():
    out = pathlib.Path(sys.argv[1])
    work = pathlib.Path(sys.argv[2])
    pilot = "--pilot" in sys.argv
    out.mkdir(parents=True, exist_ok=True)
    work.mkdir(parents=True, exist_ok=True)
    N = 25 if pilot else 300
    NNULL = 25 if pilot else 1000
    snr = 20.0
    sc = scenarios()
    if pilot:
        keep = {"A0", "T2_both", "T2_en", "DPAR_m10", "PD_5", "A_T1_TR3600_r1.000", "T1_en_TR3600_r1.000"}
        sc = {k: v for k, v in sc.items() if k in keep}
    t0 = time.time()
    lib = B.Library("P2b")
    fit = Fitter(lib, str(work))
    print(f"library+fitter ready {time.time()-t0:.1f}s rss {rss_mb():.0f} MB", flush=True)
    res = dict(meta=dict(N=N, NNULL=NNULL, snr=snr, pilot=pilot, seed=B.SEED, types=B.TYPES, tes=B.TES), noisefree={}, snr20={}, null={}, algebra={})
    store = {}
    ntype = len(B.TYPES)
    for te in B.TES:
        # fixed noise draws per TE (paired across scenarios); independent draws for the null copy
        z = np.random.default_rng(np.random.SeedSequence([B.SEED, int(te), 1]))
        zz = (z.standard_normal((ntype * N, lib.bvals.size)), z.standard_normal((ntype * N, lib.bvals.size)))
        # noise-free: all scenarios in one fit
        keys = list(sc)
        Sg = {k: B.signals(lib, sc[k][0], te) for k in keys}
        data = np.concatenate([B.make_data(Sg[k], te, sc[k][0]["TR"], float("inf"), 1, None) for k in keys])
        nd = fit.fit(data)[:, 0].reshape(len(keys), ntype)
        for i, k in enumerate(keys):
            store[f"nf|{te:g}|{k}"] = nd[i]
        print(f"TE {te:g} noise-free done {time.time()-t0:.1f}s rss {rss_mb():.0f} MB", flush=True)
        # SNR 20, paired noise
        for k in keys:
            p = sc[k][0]
            d = B.make_data(Sg[k], te, p["TR"], snr, N, zz)
            store[f"n20|{te:g}|{k}"] = fit.fit(d)[:, 0].reshape(ntype, N)
            print(f"TE {te:g} {k} done {time.time()-t0:.1f}s rss {rss_mb():.0f} MB", flush=True)
        # null: two independent noisy copies of A0
        nn = {}
        for c in (0, 1):
            zr = np.random.default_rng(np.random.SeedSequence([B.SEED, int(te), 2, c]))
            z2 = (zr.standard_normal((ntype * NNULL, lib.bvals.size)), zr.standard_normal((ntype * NNULL, lib.bvals.size)))
            d = B.make_data(Sg["A0"], te, B.INF, snr, NNULL, z2)
            nn[c] = fit.fit(d)[:, 0].reshape(ntype, NNULL)
        store[f"null0|{te:g}"], store[f"null1|{te:g}"] = nn[0], nn[1]
        print(f"TE {te:g} null done {time.time()-t0:.1f}s rss {rss_mb():.0f} MB", flush=True)
    np.savez_compressed(out / "voxel_ndi.npz", **{k.replace("|", "__"): v.astype(np.float32) for k, v in store.items()})
    json.dump(dict(meta=res["meta"], wall_s=time.time() - t0, peak_rss_mb=rss_mb(), scenarios={k: dict(params=v[0], pair=v[1]) for k, v in sc.items()}),
              open(out / "run_meta.json", "w"), indent=1, default=str)
    shutil.rmtree(work, ignore_errors=True)
    print("DONE", f"wall {time.time()-t0:.0f}s peak rss {rss_mb():.0f} MB", flush=True)


if __name__ == "__main__":
    main()
