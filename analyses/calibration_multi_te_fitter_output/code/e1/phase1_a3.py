"""Re-check after AMENDMENTS E1-A3 on stand-in settings (no participant file): E1-0 with fresh draws (d = 1), clean and planted
(adjustment left out); new E1-m clean (mutation must flip the sign of R) and planted fault (predicted-slope step that drops the
sign of xi). -> code/e1/phase1/a3_tests.json"""
from __future__ import annotations

import json
import multiprocessing as mp
import pathlib
import shutil
import sys
import time

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402

import e1lib as L  # noqa: E402
from phase1_synth import SETTINGS  # noqa: E402


def pred_abs_xi(par):
    """Planted fault: predicted-slope step with |xi| (sign of xi dropped)."""
    par = np.asarray(par, float)
    xi = np.abs(L.xi_of(par))
    return np.stack([L.nu_pred(par[:, 1], xi, TE) for TE in L.TES], 1)


def task(arg):
    p, case = arg
    import e1_synth as S
    import test_e1 as T
    st = SETTINGS[p]
    b, g = T.standin_scheme(st["seed"])
    study = L.WORK / "phase1" / f"a3_p{p}_{case}"
    shutil.rmtree(study, ignore_errors=True)
    kw = dict(bvals=b, bvecs=g, sigmas=[st["sigma"]] * 8, s0_wm=st["s0"], p_index=p, study=study)
    if case == "0_clean_d1":
        r = S.run_setting(**kw, do=("0",), draw0=1)
    elif case == "0_no_adjustment_d1":
        r = S.run_setting(**kw, do=("0",), draw0=1, adjust_method="raw")
    elif case == "m_clean":
        r = S.run_setting(**kw, do=("m",))
    elif case == "m_planted_abs_xi":
        r = S.run_setting(**kw, do=("m",), pred_fn=pred_abs_xi)
    shutil.rmtree(study, ignore_errors=True)
    return p, case, r


if __name__ == "__main__":
    t0 = time.time()
    tasks = [(p, c) for c in ("m_clean", "m_planted_abs_xi", "0_clean_d1", "0_no_adjustment_d1") for p in SETTINGS]
    res = {}
    with mp.get_context("spawn").Pool(3, maxtasksperchild=1) as pool:
        for p, c, r in pool.imap_unordered(task, tasks):
            res[f"standin{p}|{c}"] = dict(criteria=r["criteria"], timing_s=r["timing_s"])
            print("RES", p, c, json.dumps(r["criteria"]), flush=True)
    out = dict(note="AMENDMENTS E1-A3 re-check on stand-in settings (code tests, not the participants' controls)",
               e1_0_tol=L.E1_0_TOL, results=res, wall_s=time.time() - t0)
    (HERE / "phase1" / "a3_tests.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    print("wall", round(time.time() - t0), flush=True)
