"""E2-A2 on synthetic data only: D2 extended (D2-dir, D2-odi) and the three D2-m mutations (dPar units, n̂ rotated 90°,
κ via tan). Tolerances = 1.5 × the clean synthetic value, rounded up to one significant figure; each must lie below the
matching planted-fault value. Output: code/e2/test_results/phase1_d2ext.json
"""
from __future__ import annotations

import decimal
import json
import math
import pathlib
import sys
import time

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import e2_lib as L  # noqa: E402
import e2_run as RUN  # noqa: E402
import e2_summary as S  # noqa: E402


def ceil1(x: float) -> float:
    d = decimal.Decimal(repr(float(x)))
    e = d.adjusted()
    q = decimal.Decimal(1).scaleb(e)
    return float((d / q).to_integral_value(rounding=decimal.ROUND_CEILING) * q)


def main():
    t0 = time.time()
    src = json.loads((L.WORK / "synth" / "src.json").read_text())
    w = RUN.Watcher(L.WORK / "synth" / "mem_d2ext.log")
    w.start()
    res = RUN.run_pool([("job_sets", dict(src=src, job="d2a", names=["N|base", "D2m"])),
                        ("job_sets", dict(src=src, job="d2b", names=["D2wk"])),
                        ("job_sets", dict(src=src, job="d2c", names=["D2wu"]))], w, "D2 extended (synthetic)")
    w.stop_ev.set()
    C = S.Ctx(src)
    clean = S.d2_stats(C, "N|base")
    tol_angle, tol_odi = ceil1(1.5 * clean["angle_med"]), ceil1(1.5 * clean["odi_med"])
    out = dict(clean=clean, rule="tol = 1.5 × clean value, rounded up to one significant figure",
               tol_angle_deg=tol_angle, tol_odi=tol_odi, tol_ndi=L.TOL_D2,
               D2_clean=S.control_D2({"sub-syn|TE72": C}, tol_angle=tol_angle, tol_odi=tol_odi),
               D2m=S.control_D2m(C, tol_angle=tol_angle, tol_odi=tol_odi),
               D2m_planted_D2_reads_refit_of_S_hat=S.control_D2m(C, tol_angle=tol_angle, tol_odi=tol_odi, read_stored_instead=True))
    m = out["D2m"]["mutations"]
    out["tol_below_fault"] = dict(ndi=bool(L.TOL_D2 < m["dpar_units"]["median_abs_dx"]), angle=bool(tol_angle < m["rot90"]["angle_med"]),
                                  odi=bool(tol_odi < m["kappa_tan"]["odi_med"]))
    out["each_mutation_fails_D2"] = {k: not S.d2_case_pass(v, tol_angle, tol_odi) for k, v in m.items()}
    out["ndi_stat_same_as_phase1_e2e"] = clean["median_abs_dx"]
    out["jobs"] = res
    out["wall_s"] = time.time() - t0
    L.jdump(out, L.HERE / "test_results" / "phase1_d2ext.json")
    print(json.dumps({k: out[k] for k in ("clean", "tol_angle_deg", "tol_odi", "tol_below_fault", "each_mutation_fails_D2")}, indent=1, default=float))
    print("D2 clean pass:", out["D2_clean"]["pass"], "| D2-m caught:", out["D2m"]["caught"],
          {k: (round(v[v["statistic"]], 4), v["caught"], round(v["rel_resid_median"], 4)) for k, v in m.items()},
          "| planted (reads refit of S-hat) caught:", out["D2m_planted_D2_reads_refit_of_S_hat"]["caught"], flush=True)


if __name__ == "__main__":
    main()
