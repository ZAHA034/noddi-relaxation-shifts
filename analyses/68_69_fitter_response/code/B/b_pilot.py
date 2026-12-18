"""Assemble out/B1_pilot.json from the pilot's records (controls, task timings, watcher log) and project the full run (PLAN_B 2.7).
Reads control values and timings only; no set output is opened. Run: <python> -I -B b_pilot.py [--tests PATH]"""
from __future__ import annotations

import json
import pathlib
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import b_shim  # noqa: E402

F, WB = b_shim.F, b_shim.WB
CTL = WB / "controls"
import b_lib as B  # noqa: E402
import e2_lib as L  # noqa: E402

N_PROC = 3


def jl(p):
    return json.loads(pathlib.Path(p).read_text())


def main():
    tests_path = pathlib.Path(sys.argv[sys.argv.index("--tests") + 1]) if "--tests" in sys.argv else WB / "tests_output.txt"
    tasks = [json.loads(x) for x in (WB / "logs" / "tasks.jsonl").read_text().splitlines()]
    pilot_tasks = tasks
    split = [t for t in pilot_tasks if t["task"] == "split"]
    sets = [t for t in pilot_tasks if t["task"] == "sets"]
    extra = [t for t in pilot_tasks if t["task"] == "extra"]
    plain_names = ("R|P7", "N|base", "N|P7", "RM|P7", "Z")
    plain = [v for t in sets for k, v in (t["times"] or {}).items() if k in plain_names]
    gen = [v for t in sets for k, v in (t["times"] or {}).items() if k.startswith(("H1|", "HH|", "F|", "FHH|"))]
    ovh = [t["wall_s"] - sum((t["times"] or {}).values()) for t in sets if t["times"]]
    mean = lambda v: (sum(v) / len(v)) if v else None  # noqa: E731
    t_split, t_plain, t_ovh = mean([t["wall_s"] for t in split]), mean(plain), mean(ovh)
    t_gen_job = mean(gen)
    t_gen = (t_gen_job - t_plain) if (t_gen_job and t_plain) else None
    t_extra = mean([t["wall_s"] for t in extra])
    # full run: per series 7 set jobs with 27 fits and 6 shifted-e_en generations; Z job and the S-m set (TE72) are counted separately
    n_series = 9
    counts = dict(split_jobs=n_series, set_jobs=7 * n_series + n_series + 3, fits=27 * n_series + n_series + 3, B0_refits=n_series, gens=6 * n_series, extra_jobs=n_series)
    proc_s = None
    if all(x is not None for x in (t_split, t_plain, t_ovh, t_gen)):
        proc_s = (counts["split_jobs"] * t_split + counts["fits"] * t_plain + counts["gens"] * t_gen + counts["set_jobs"] * t_ovh
                  + counts["extra_jobs"] * (t_extra or 0.0))
    st = jl(WB / "state.json") if (WB / "state.json").exists() else {}
    peak = max([v.get("peak_rss_total_mb", 0) for v in st.values()] + [0])
    min_free = min([v.get("min_free_gb", 1e9) for v in st.values()] + [1e9])
    ctl = {p.stem: jl(p) for p in sorted(CTL.glob("*.json")) if not p.stem.startswith("C0_before") or p.stem.endswith("result")}
    out = dict(
        plan_sha256=B.PLAN_SHA256, plan_sha256_file=L.sha256_file(F / "PLAN_B.md"),
        code_sha256={p.name: L.sha256_file(p) for p in sorted(HERE.glob("*.py"))},
        tests_output=(tests_path.read_text().splitlines()[-25:] if tests_path.exists() else None),
        controls={k: {kk: vv for kk, vv in v.items() if kk not in ("values", "by", "cases", "diff_vs_controller")} if isinstance(v, dict) else v for k, v in ctl.items()},
        controls_detail_files=str(CTL),
        timing=dict(t_split_job_s=t_split, t_plain_fit_s=t_plain, t_shifted_gen_extra_s=t_gen, t_set_job_overhead_s=t_ovh, t_extra_job_s=t_extra,
                    n_split_obs=len(split), n_plain_obs=len(plain), n_gen_obs=len(gen)),
        full_run_counts=counts,
        projection=dict(process_h=(proc_s / 3600 if proc_s else None), wall_h_at_3_procs=(proc_s / 3600 / N_PROC if proc_s else None),
                        peak_rss_total_mb_observed=peak, mem_gb_limit=12, threshold_wall_h=6.0,
                        passes=(bool(proc_s / 3600 / N_PROC < 6.0 and peak / 1024 < 12.0) if proc_s else None)),
        min_free_gb_observed=(None if min_free > 1e8 else min_free), steps=st,
        note=("Controls B0, K, C0, Z are full (all 9 participant × TE where stated); S and S-m cover the cells listed in controls.S.n_compared "
              "(TE 72, P7, arms R and N, three participants); X-B, X-B-m, X-B-alpha, X-pre use no fit. H1|R output deleted unread."))
    L.jdump(out, F / "out" / "B1_pilot.json")
    print(json.dumps({k: out[k] for k in ("timing", "projection", "full_run_counts")}, indent=1, default=float))


if __name__ == "__main__":
    main()
