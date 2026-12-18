"""stage1 — fitter-level generation · fit (reference environment). One job = one (cell, repetition) → out/stage1/<cell>/rep_<r>.npz. Skipped if the file already exists (resumable).
    python -I -B stage1.py <out> --procs 16 [--only A_S2e_...] [--reps N] [--group main|check|all] [--pilot]
"""
from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import os
import pathlib
import sys
import time

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402

import cells as CL  # noqa: E402
import common as K  # noqa: E402
from design_sim import model as M  # noqa: E402

_LIB, _FIT = {}, {}
TE_D1 = np.array([M.TE_D1[a] for a in M.ACQ])


def _get(name, work):
    if name not in _LIB:
        from fitter import Fitter
        _sweep(work)
        _LIB[name] = K.Library(name)
        _FIT[name] = Fitter(_LIB[name], f"{work}/w{os.getpid()}")
    return _LIB[name], _FIT[name]


def _sweep(work):
    """Delete the work folders of dead workers (w<pid>) — workers are replaced periodically, so this keeps the folders from piling up (2026-11-28 restart)."""
    import shutil
    for q in pathlib.Path(work).glob("w*"):
        try:
            os.kill(int(q.name[1:]), 0)
        except (ValueError, ProcessLookupError):
            shutil.rmtree(q, ignore_errors=True)
        except PermissionError:
            pass


def series_plan(c, d):
    """For each series: (ser number, per-subject TE)."""
    site = d["site"]
    if c["kind"] == "A":
        return [(0, TE_D1[site])]
    base = np.full(len(site), c["base"])
    return [(0, base)] + [(j + 1, base + dte) for j, dte in enumerate(K.DTES)]


def run_job(args):
    c, rep, out, work = args
    p = pathlib.Path(out) / "stage1" / c["id"] / f"rep_{rep:04d}.npz"
    if p.exists():
        return c["id"], rep, 0.0, "skip"
    t0 = time.time()
    d = K.gen_design(c["scen"], c["v"], rep)
    rng = np.random.default_rng(np.random.SeedSequence([K.SEED, 2, c["seed"], rep]))
    plan = series_plan(c, d)
    n = len(d["site"])
    ndi = np.zeros((len(plan), n, K.N_ROI), np.float32)
    fwf = np.zeros_like(ndi)
    tes = np.zeros((len(plan), n))
    for scheme in ("P2a", "P2b"):
        idx = np.flatnonzero([K.SCHEME_OF[M.ACQ[s]] == scheme for s in d["site"]])
        lib, fit = _get(scheme, work)
        X = [K.voxel_signals(lib, d, idx, te[idx], ser, c["snr"], rng, c["pv"]) for ser, te in plan]
        r = fit.fit(np.concatenate(X))
        step = len(idx) * K.N_ROI * K.V_VOX
        for j in range(len(plan)):
            blk = r[j * step:(j + 1) * step]
            ndi[j, idx] = blk[:, 0].reshape(len(idx), K.N_ROI, K.V_VOX).mean(-1)
            fwf[j, idx] = blk[:, 2].reshape(len(idx), K.N_ROI, K.V_VOX).mean(-1)
    for j, (_, te) in enumerate(plan):
        tes[j] = te
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(p.name + ".tmp.npz")
    np.savez_compressed(tmp, ndi=ndi, fwf=fwf, te=tes, site=d["site"], g=d["g"], theta=d["theta"], r2in=d["r2in"], r2en=d["r2en"],
                        m_in=d["m_in"], m_en=d["m_en"])
    os.replace(tmp, p)
    return c["id"], rep, time.time() - t0, "ok"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--procs", type=int, default=16)
    ap.add_argument("--only", default="")
    ap.add_argument("--reps", type=int, default=0)
    ap.add_argument("--group", default="all")
    ap.add_argument("--start", type=int, default=0)
    ap.add_argument("--work", default="/dev/shm/dmrisim")
    ap.add_argument("--maxtasks", type=int, default=40)  # workers are restarted periodically because their memory grows (tens of MB per job)
    a = ap.parse_args()
    if a.procs > 16:
        raise SystemExit("프로세스는 16 개 이하")
    cs = [c for c in CL.all_cells() if (a.group == "all" or c["group"] == a.group) and (not a.only or a.only in c["id"])]
    jobs = []
    R = max(c["reps"] for c in cs)
    for r in range(a.start, R):
        for c in cs:
            if r < c["reps"] and (not a.reps or r < a.reps):
                jobs.append((c, r, a.out, a.work))
    n_all = len(jobs)
    # Jobs already finished are not put in the pool (on a restart, workers that only skipped jobs were replaced so fast that the run stalled once · 2026-11-28).
    jobs = [j for j in jobs if not (pathlib.Path(j[2]) / "stage1" / j[0]["id"] / f"rep_{j[1]:04d}.npz").exists()]
    print(json.dumps(dict(n_all=n_all, already_done=n_all - len(jobs))), flush=True)
    pathlib.Path(a.out).mkdir(parents=True, exist_ok=True)
    print(json.dumps(dict(n_cells=len(cs), n_jobs=len(jobs), procs=a.procs, start=time.strftime("%F %T"))), flush=True)
    t0 = time.time()
    done = 0
    with mp.get_context("spawn").Pool(a.procs, maxtasksperchild=a.maxtasks) as pool:
        for cid_, rep, sec, st in pool.imap_unordered(run_job, jobs, chunksize=1):
            done += 1
            print(f"{time.strftime('%F %T')} {done}/{len(jobs)} {cid_} rep{rep} {st} {sec:.1f}s", flush=True)
    print("DONE", time.strftime("%F %T"), f"wall {time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
