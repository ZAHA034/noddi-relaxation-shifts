"""E2-A4 tests (no participant file): (1) mutation (iii) overflows without the clip and is finite with it; (2) a dead worker stops the
pool (StopRun «worker died») instead of hanging. Output: test_results/phase1_a4.json."""
from __future__ import annotations

import json
import math
import pathlib
import sys
import tempfile
import time
import warnings

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402

import e2_lib as L  # noqa: E402

if __name__ == "__main__":
    import e2_phase1_unit as U
    import e2_run as R
    out = {}
    bvals, bvecs = U.reviewer_scheme()
    comp = L.Comp(bvals, bvecs)
    d = np.array([[0.0, 0.0, 1.0]])
    y = np.ones((1, len(bvals)))
    res = {}
    for odi in (0.5, 0.99, 0.9995):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            kr = math.tan(odi * math.pi / 2.0)
            raw = np.concatenate([comp.e_in(kr, L.unit_dirs(d)[0], L.DPAR), comp.e_en(0.6, kr, L.unit_dirs(d)[0], L.DPAR)])
        E_in, E_en, S0 = L.split(comp, y, np.array([0.6]), np.array([odi]), np.array([0.1]), d, wrong_kappa=True)
        res[str(odi)] = dict(unclipped_finite=bool(np.isfinite(raw).all()), clipped_finite=bool(np.isfinite(E_in).all() and np.isfinite(E_en).all()),
                             clipped_equals_unclipped=bool(np.isfinite(raw).all() and np.allclose(raw, np.concatenate([E_in[0], E_en[0]]))))
    out["clip"] = dict(by_odi=res, pass_=bool(res["0.9995"]["clipped_finite"] and not res["0.9995"]["unclipped_finite"]
                                              and res["0.5"]["clipped_equals_unclipped"] and res["0.99"]["clipped_equals_unclipped"]))
    tmpd = pathlib.Path(tempfile.mkdtemp(prefix="e2a4_", dir=sys.argv[1]))
    L.DISK_LOG, L.GATE_FILE = tmpd / "disk.log", tmpd / "disk_gate.closed"
    w = R.Watcher(tmpd / "mem.log")
    w.start()
    t0 = time.time()
    try:
        if "--clean" in sys.argv:
            raise R.StopRun("skipped")
        R.run_pool([("job_test_sleep", dict(s=3)), ("job_test_die", dict(s=2)), ("job_test_sleep", dict(s=60))], w, "test dead worker")
        outcome = "returned"
    except R.StopRun as e:
        outcome = f"StopRun: {e}"
    dt = time.time() - t0
    w.stop_ev.set()
    if "--clean" not in sys.argv:
        out["dead_worker"] = dict(outcome=outcome, seconds=round(dt, 1), pass_=bool("worker died" in outcome and dt < 50))
    if "--clean" in sys.argv:
        clean = R.run_pool([("job_test_sleep", dict(s=2)), ("job_test_sleep", dict(s=1))], w, "test clean")
        out = dict(clean_pool=dict(result=clean, pass_=bool([c["slept"] for c in clean] == [2, 1])))
    out["all_pass"] = all(v["pass_"] for v in out.values() if isinstance(v, dict))
    L.jdump(out, HERE / "test_results" / ("phase1_a4_clean.json" if "--clean" in sys.argv else "phase1_a4.json"))
    print(json.dumps({k: (v.get("pass_"), v.get("outcome")) if isinstance(v, dict) else v for k, v in out.items()}, indent=1), flush=True)
    import os
    os._exit(0)
