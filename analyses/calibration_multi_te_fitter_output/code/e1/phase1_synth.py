"""Phase-1 tests of E1-S, E1-0 and E1-m on stand-in schemes and noise levels (AMENDMENTS E1-A1 item 18): each control on
clean synthetic input and on a planted fault. No participant file. -> code/e1/phase1/synth_tests.json
Planted faults: E1-S - data shells in the order (b0, 2000, 700) against the model's (b0, 700, 2000);
E1-0 - noise-floor adjustment omitted; E1-m - a fitter that sorts the TEs it is given (so a reversed TE order goes unnoticed)."""
from __future__ import annotations

import json
import multiprocessing as mp
import pathlib
import resource
import shutil
import sys
import time

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import e1lib as L  # noqa: E402

SETTINGS = {1: dict(sigma=14.5, s0=400.0, seed=1), 2: dict(sigma=16.0, s0=400.0, seed=2), 3: dict(sigma=17.5, s0=400.0, seed=3)}
OUTD = HERE / "phase1"


def fit_sorted_te(Y, EIN, EEN, eiso, nu0, f0, TE, var):
    return L.fit_block(Y, EIN, EEN, eiso, nu0, f0, tuple(sorted(TE)), var)


def task(arg):
    p, fault = arg
    import e1_synth as S
    import test_e1 as T
    st = SETTINGS[p]
    b, g = T.standin_scheme(st["seed"])
    study = L.WORK / "phase1" / f"p{p}_{fault}"
    shutil.rmtree(study, ignore_errors=True)
    kw = dict(bvals=b, bvecs=g, sigmas=[st["sigma"]] * 8, s0_wm=st["s0"], p_index=p, study=study)
    if fault == "clean":
        r = S.run_setting(**kw)
    elif fault == "S_shell_order":
        r = S.run_setting(**kw, shell_perm=(0, 2, 1), do=("S",))
    elif fault == "0_no_adjustment":
        r = S.run_setting(**kw, adjust_method="raw", do=("0",))
    elif fault == "m_te_sorted":
        r = S.run_setting(**kw, fitter=fit_sorted_te, do=("m",))
    shutil.rmtree(study, ignore_errors=True)
    r["peak_rss_mb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
    return p, fault, r


if __name__ == "__main__":
    t0 = time.time()
    OUTD.mkdir(exist_ok=True)
    tasks = [(p, f) for f in ("clean", "S_shell_order", "0_no_adjustment", "m_te_sorted") for p in SETTINGS]
    res = {}
    with mp.get_context("spawn").Pool(3, maxtasksperchild=1) as pool:
        for p, f, r in pool.imap_unordered(task, tasks):
            res[f"standin{p}|{f}"] = r
            print(p, f, json.dumps(r.get("criteria")), f"{r['timing_s']['total']:.0f}s", flush=True)
    out = dict(note="stand-in schemes and noise levels (E1-A1 item 18); code tests, not E1-S", settings=SETTINGS,
               results=res, wall_s=time.time() - t0)
    (OUTD / "synth_tests.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    print("wall", round(time.time() - t0), "s")
