"""analyze — stage 2 (main environment): fit results (ROI-mean NDI) → site adjustment · readout → per-cell metrics. Uses the analysis functions of design_sim.analyses unchanged.
    python -I -B analyze.py <out> [--only string] [--procs 4]
"""
from __future__ import annotations

import argparse
import json
import math
import multiprocessing as mp
import os
import pathlib
import sys

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_k] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
from scipy import stats  # noqa: E402

import cells as CL  # noqa: E402
import common as K  # noqa: E402
from design_sim import analyses as A  # noqa: E402
from design_sim import model as M  # noqa: E402

NK = len(M.ACQ)
CLIP = (0.005, 0.995)


def logit(p):
    p = np.clip(p, *CLIP)
    return np.log(p / (1 - p))


def tcrit(df):
    return stats.t.ppf(1 - A.ALPHA / 2, df)


def rec_of(e, tgt, tgt_cal):
    t = tcrit(e["df"])
    return dict(est=e["est"], se=e["se"], width=2 * t * e["se"], cov=A.covered(e, tgt), cov_cal=A.covered(e, tgt_cal), rej=A.rejected(e))


def analyses_a(z, cal):
    y = logit(z["ndi"][0].astype(float))
    g, site, te = z["g"], z["site"], z["te"][0]
    te_s = np.array([M.TE_D1[a] for a in M.ACQ])
    out = {"M1": A.m1(y, g, site), "M1c": A.m1c(y, g, site), "M2": A.m2(y, g, site, NK),
           "M5a": A.m5(y, g, site, NK, te, (z["r2in"], z["r2en"])), "M5b": A.m5(y, g, site, NK, te, (z["m_in"], z["m_en"]))}
    m3 = A.m3(y, g, site, NK, te, M.TE_C)
    out["M3_te0"], out["M3_tec"] = m3["te0"], m3["tec"]
    return out


def analyses_b(z, cal):
    y1 = logit(z["ndi"][0].astype(float))
    g, site, te1 = z["g"], z["site"], z["te"][0]
    out = {"M2_firstTE": A.m2(y1, g, site, NK)}
    for j, dte in enumerate(K.DTES, start=1):
        y2 = logit(z["ndi"][j].astype(float))
        assert np.allclose(z["te"][j] - te1, dte)
        y0 = y1 - te1[:, None] * (y2 - y1) / dte
        out[f"X{int(dte)}"] = A.m2(y0, g, site, NK)
    return out


def summarize(recs: list[dict]) -> dict:
    R = len(recs)
    out = {}
    for key in recs[0]["r"]:
        est = np.array([r["r"][key]["est"] for r in recs])
        se = np.array([r["r"][key]["se"] for r in recs])
        wd = np.array([r["r"][key]["width"] for r in recs])
        tg = np.array([r["tgt"] for r in recs])
        tc = np.array([r["tgt_cal"] for r in recs])
        cov = np.array([r["r"][key]["cov"] for r in recs], float).mean(1)
        cvc = np.array([r["r"][key]["cov_cal"] for r in recs], float).mean(1)
        rej = np.array([r["r"][key]["rej"] for r in recs], float).mean(1)
        err = (est - tg[:, None]).mean(1)
        errc = (est - tc[:, None]).mean(1)
        sd = lambda x: float(x.std(ddof=1) / math.sqrt(R)) if R > 1 else float("nan")  # noqa: E731
        empsd = est.std(0, ddof=1).mean() if R > 1 else float("nan")
        out[key] = dict(bias=float(err.mean()), bias_mcse=sd(err), bias_cal=float(errc.mean()), bias_cal_mcse=sd(errc),
                        coverage=float(cov.mean()), coverage_mcse=sd(cov), coverage_cal=float(cvc.mean()), coverage_cal_mcse=sd(cvc),
                        reject=float(rej.mean()), reject_mcse=sd(rej), mean_se=float(se.mean()), mean_width=float(wd.mean()),
                        width_mcse=sd(wd.mean(1)), width_by_rep=[round(float(x), 6) for x in wd.mean(1)], empsd=float(empsd), se_over_empsd=float(se.mean() / empsd) if R > 1 else float("nan"),
                        rmse=float(np.sqrt(((est - tg[:, None]) ** 2).mean())))
    return out


def run_cell(args):
    c, out, cal = args
    d = pathlib.Path(out) / "stage1" / c["id"]
    files = sorted(d.glob("rep_*.npz"))
    if not files:
        return c["id"], 0
    recs = []
    for f in files:
        z = dict(np.load(f))
        th = float(z["theta"])
        r = (analyses_a if c["kind"] == "A" else analyses_b)(z, cal)
        recs.append(dict(r={k: rec_of(e, th, cal[c["scen"]]["theta_cal"]) for k, e in r.items()}, tgt=th, tgt_cal=cal[c["scen"]]["theta_cal"]))
    res = dict(cell=c, reps=len(recs), metrics=summarize(recs))
    p = pathlib.Path(out) / "stage2" / f"{c['id']}.json"
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
    return c["id"], len(recs)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--only", default="")
    ap.add_argument("--procs", type=int, default=4)
    a = ap.parse_args()
    cal = json.loads((pathlib.Path(a.out) / "cal.json").read_text())
    cs = [c for c in CL.all_cells() if a.only in c["id"]]
    with mp.get_context("fork").Pool(a.procs) as pool:
        for cid_, n in pool.imap_unordered(run_cell, [(c, a.out, cal) for c in cs]):
            print(cid_, n, flush=True)


if __name__ == "__main__":
    main()
