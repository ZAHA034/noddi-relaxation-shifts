"""check_signal — signal-model limit check (main environment). With the fitter, noise floor and partial volume removed, checks whether this simulation's generator (common.gen_design),
run through the same analysis code (analyze.py), recovers the matching cells of the 288-cell design_sim result (repository results/design_sim/cells).
Reference cells: design D1 (ON-Harmony) · H0 · balanced · V ∈ {0, 0.10} · five scenarios. Pass: |diff| ≤ 4 × √(MCSE_this ² + MCSE_ref ²) + 0.003 (bias · coverage · rejection rate).
Failure controls: (f1) generation without the relaxation term — the M2 bias of S2e must move away from −0.145 and fail; (f2) SE halved — coverage must fail.
    python -I -B check_signal.py <out> [--reps 300] [--procs 16]
"""
from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import os
import pathlib
import sys

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402

import analyze as AN  # noqa: E402
import common as K  # noqa: E402
from design_sim import analyses as A  # noqa: E402
from design_sim import model as M  # noqa: E402

REF = K.REPO / "decomp" / "results" / "design_sim" / "cells"
KEYS = ("M1", "M1c", "M2", "M3_te0", "M5a", "M5b")
TE_S = np.array([M.TE_D1[a] for a in M.ACQ])


def y_signal(d, te_term=True):
    te = TE_S[d["site"]]
    y = d["lognu"] + (te * (d["r2en"] - d["r2in"]))[:, None] * (1.0 if te_term else 0.0)
    return y + d["dl"][d["site"]] * M.SD_EPS * d["eps"], te


def one(args):
    scen, v, rep, fault = args
    d = K.gen_design(scen, v, rep)
    y, te = y_signal(d, te_term=(fault != "f1"))
    g, site = d["g"], d["site"]
    th = d["theta"]
    est = {"M1": A.m1(y, g, site), "M1c": A.m1c(y, g, site), "M2": A.m2(y, g, site, AN.NK),
           "M5a": A.m5(y, g, site, AN.NK, te, (d["r2in"], d["r2en"])), "M5b": A.m5(y, g, site, AN.NK, te, (d["m_in"], d["m_en"]))}
    est["M3_te0"] = A.m3(y, g, site, AN.NK, te, M.TE_C)["te0"]
    if fault == "f2":
        for e in est.values():
            e["se"] = e["se"] / 2
    return {k: (float((e["est"] - th).mean()), float(A.covered(e, th).mean()), float(A.rejected(e).mean())) for k, e in est.items()}


def ref_cell(scen, v):
    c = [c for c in M.cells() if c["D"] == "D1" and c["S"] == scen and c["V"] == v and c["H"] == "H0" and c["N"] == "bal"][0]
    return json.loads((REF / f"cell_{c['idx']:03d}.json").read_text())["metrics"], c["idx"]


def compare(scen, v, recs):
    ref, idx = ref_cell(scen, v)
    R = len(recs)
    rows, ok = [], True
    for k in KEYS:
        a = np.array([r[k] for r in recs])           # (R, 3): bias, cov, rej
        for j, (nm, rk, rm) in enumerate((("bias", "bias", "bias_mcse"), ("coverage", "coverage", "coverage_mcse"), ("reject", "reject", "reject_mcse"))):
            mine, mine_se = float(a[:, j].mean()), float(a[:, j].std(ddof=1) / np.sqrt(R))
            r_, r_se = ref[k][rk], ref[k][rm]
            tol = 4 * np.hypot(mine_se, r_se) + 0.003
            good = abs(mine - r_) <= tol
            ok &= good
            rows.append(dict(analysis=k, metric=nm, mine=mine, mine_mcse=mine_se, ref=r_, ref_mcse=r_se, diff=mine - r_, tol=float(tol), ok=bool(good)))
    return dict(cell=f"D1_{scen}_V{v}_H0_bal", ref_idx=idx, reps=R, ok=bool(ok), rows=rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--reps", type=int, default=300)
    ap.add_argument("--procs", type=int, default=16)
    a = ap.parse_args()
    res = dict(main=[], faults={})
    with mp.get_context("fork").Pool(a.procs) as pool:
        for scen in ("S0", "S1b", "S1e", "S2b", "S2e"):
            for v in (0.0, 0.10):
                recs = pool.map(one, [(scen, v, r, "") for r in range(a.reps)], chunksize=5)
                res["main"].append(compare(scen, v, recs))
                print(res["main"][-1]["cell"], res["main"][-1]["ok"], flush=True)
        for fault in ("f1", "f2"):
            recs = pool.map(one, [("S2e", 0.0, r, fault) for r in range(a.reps)], chunksize=5)
            res["faults"][fault] = compare("S2e", 0.0, recs)
            print(fault, "의도한 실패(ok=False 여야)", res["faults"][fault]["ok"], flush=True)
    res["pass_main"] = all(c["ok"] for c in res["main"])
    res["pass_faults_detected"] = all(not f["ok"] for f in res["faults"].values())
    pathlib.Path(a.out).mkdir(parents=True, exist_ok=True)
    (pathlib.Path(a.out) / "check_signal.json").write_text(json.dumps(res, indent=1, default=float))
    print("main pass", res["pass_main"], "faults detected", res["pass_faults_detected"])


if __name__ == "__main__":
    main()
