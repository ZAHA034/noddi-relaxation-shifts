"""Analysis A orchestrator (PLAN_A Sections 3.12, 4, 7). Every step is foreground, resumable, and holds F/work/pool.lock while it reads
participant data or runs a pool.

  a_run.py c0 before|after      C0: calib manifest vs the controller's manifest (before) / vs the first manifest (after)
  a_run.py k                    K: lesion values, Table S1 (b) values
  a_run.py approval             approval line present in read_log.jsonl
  a_run.py base                 B0 + base states (reads participant data; pool of 3)
  a_run.py x                    X and X-m (no fits)
  a_run.py z_d2                 Z, D2-G (pool of 3) and D2-G-m (sub-01)
  a_run.py nlseq                NLS-eq (pool of 3)
  a_run.py anchor               Section 3.5
  a_run.py pilot                timed pilot arms (outputs deleted unread)
  a_run.py cells [--drop ...]   full grid of cells (resumable; use --limit-jobs N to bound a step)
  a_run.py invert|confirm|summary
"""
from __future__ import annotations

import contextlib
import fcntl
import json
import os
import pathlib
import sys
import threading
import time

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import a_shim  # noqa: E402

a_shim.apply()

import multiprocessing as mp  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402

import numpy as np  # noqa: E402

import a_core as C  # noqa: E402
import e2_lib as L  # noqa: E402

WORK = pathlib.Path(L.WORK)
CTL = WORK / "controls"


class StopRun(RuntimeError):
    pass


@contextlib.contextmanager
def pool_lock(timeout_s: float = 480.0):
    """Exclusive flock on F/work/pool.lock, polled (the other implementer may hold it for one step)."""
    a_shim.POOL_LOCK.parent.mkdir(parents=True, exist_ok=True)
    fh = open(a_shim.POOL_LOCK, "a+")
    t0 = time.time()
    while True:
        try:
            fcntl.flock(fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
            break
        except BlockingIOError:
            if time.time() - t0 > timeout_s:
                fh.close()
                raise TimeoutError("pool.lock is held by another step; retry later")
            time.sleep(5)
    try:
        fh.seek(0)
        fh.truncate()
        fh.write(f"A pid {os.getpid()} {L.now_utc()}\n")
        fh.flush()
        yield
    finally:
        fcntl.flock(fh, fcntl.LOCK_UN)
        fh.close()


class Watcher(threading.Thread):
    """Every 30 s: summed RSS of this process tree -> work/A/mem.log; kills the own pool above MEM_LIMIT_MB."""

    def __init__(self, log: pathlib.Path, every: float = 30.0):
        super().__init__(daemon=True)
        import psutil
        self.ps = psutil
        self.log, self.every = log, every
        self.peak_mb, self.tripped, self.stop_ev, self.reason = 0.0, False, threading.Event(), None
        log.parent.mkdir(parents=True, exist_ok=True)

    def sample(self, note: str = "") -> float:
        me = self.ps.Process()
        tot, n = 0, 0
        for p in [me] + me.children(recursive=True):
            try:
                tot += p.memory_info().rss
                n += 1
            except self.ps.Error:
                pass
        mb = tot / 2 ** 20
        self.peak_mb = max(self.peak_mb, mb)
        with open(self.log, "a") as fh:
            fh.write(f"{L.now_utc()}\t{mb:.0f} MB\t{n} proc\tfree {L.free_gb():.1f} GB\t{note}\n")
        if mb > a_shim.MEM_LIMIT_MB and not self.tripped:
            self.tripped, self.reason = True, f"summed RSS {mb:.0f} MB > {a_shim.MEM_LIMIT_MB} MB"
            with open(self.log, "a") as fh:
                fh.write(f"{L.now_utc()}\tLIMIT ({self.reason}) - killing own pool\n")
            self.kill_children()
        return mb

    def kill_children(self):
        for c in self.ps.Process().children(recursive=True):
            try:
                c.kill()
            except self.ps.Error:
                pass

    def run(self):
        while not self.stop_ev.wait(self.every):
            self.sample()


def run_pool(tasks: list[tuple], w: Watcher, label: str, n_proc: int | None = None, on_done=None) -> list:
    """tasks: (function name in a_jobs, kwargs). Spawn context, maxtasksperchild=1, worker_init redirects E2 paths in every worker."""
    n_proc = min(n_proc or a_shim.N_PROC, max(len(tasks), 1))
    t_start = time.time()
    ctx = mp.get_context("spawn")
    res: list = [None] * len(tasks)
    ex = ProcessPoolExecutor(max_workers=n_proc, mp_context=ctx, max_tasks_per_child=1, initializer=a_shim.worker_init)
    try:
        futs = {ex.submit(_call, fn, kw): i for i, (fn, kw) in enumerate(tasks)}
        w.sample(f"after submit of {label} ({len(tasks)} tasks)")
        time.sleep(15)
        w.sample(f"15 s after submit of {label}")                 # RSS check once after the pool starts
        for f in as_completed(futs):
            if w.tripped:
                raise StopRun(w.reason)
            i = futs[f]
            res[i] = f.result()
            if on_done:
                on_done(i, res[i])
    except Exception:
        w.kill_children()
        ex.shutdown(wait=False, cancel_futures=True)
        raise
    ex.shutdown(wait=True)
    w.sample(f"end of {label}")
    with open(WORK / "runs.jsonl", "a") as fh:
        fh.write(json.dumps(dict(utc=L.now_utc(), label=label, n_tasks=len(tasks), n_proc=n_proc, wall_s=time.time() - t_start, peak_rss_mb=w.peak_mb)) + "\n")
    return res


def _call(fn, kw):
    import a_jobs
    return a_jobs.call(fn, kw)


def now() -> str:
    return L.now_utc()


def ctl_write(name: str, obj) -> None:
    C.jdump(obj, CTL / f"{name}.json")


def ctl_read(name: str):
    p = CTL / f"{name}.json"
    return json.loads(p.read_text()) if p.exists() else None


# ── controls without participant data ────────────────────────────────────────────
CALIB = a_shim.E2
CONTROLLER_MANIFEST = a_shim.F / "work" / "calib_manifest_controller_before.json"


def mode_c0(which: str) -> dict:
    cur = C.manifest(CALIB)
    ref_path = CONTROLLER_MANIFEST if which == "before" else CTL / "c0_before.json"
    ref = json.loads(ref_path.read_text())
    if which == "after":
        ref = ref["manifest"]
    ref_d = {r[0]: (r[1], r[2]) for r in ref}
    cur_d = {r[0]: (r[1], r[2]) for r in cur}
    diff = [k for k in sorted(set(ref_d) | set(cur_d)) if ref_d.get(k) != cur_d.get(k)]
    writable = os.access(CALIB, os.W_OK) or os.access(CALIB / "work", os.W_OK) or os.access(CALIB / "code" / "e2", os.W_OK)
    out = dict(which=which, utc=now(), n_files=len(cur), n_files_ref=len(ref), n_diff=len(diff), diff=diff[:20], dir_writable_by_me=bool(writable),
               ref=str(ref_path), pass_=bool(not diff and not writable))
    if which == "before":
        out["manifest"] = cur
    ctl_write(f"c0_{which}", out)
    return out


def mode_k() -> dict:
    p = "analyses/lesion_relaxation_values/lesion_pred.py"
    l19, l20, sha = C.load_lesion_constants(p)
    out = dict(lesion_pred_sha256=sha, L19=l19, L20=l20)
    b = C.b_values(*C.CENTER, l19, (l20[0][0], l20[1][0]))
    out["b"] = b
    expect = dict(near=-0.70, far=-1.22, mean=-1.03, en_near=-0.58, en_far=-1.10, both_near=-0.66, both_far=-1.18)
    got = dict(near=b["B_near"], far=b["B_far"], mean=b["L20_mean"], en_near=b["longer_en"]["near"], en_far=b["longer_en"]["far"],
               both_near=b["longer_both"]["near"], both_far=b["longer_both"]["far"])
    out["expected"], out["got"] = expect, got
    out["print_ok"] = {k: bool(abs(got[k] - expect[k]) <= 0.005) for k in expect}
    kk = L.control_K()
    out["multipliers"] = kk
    out["multipliers_ok"] = bool(abs(kk["values"]["P5"] - (-0.698)) <= 0.0006 and abs(kk["values"]["P6"] - (-1.221)) <= 0.0006)
    out["pass_"] = bool(all(out["print_ok"].values()) and out["multipliers_ok"])
    ctl_write("K", out)
    return out


def mode_approval() -> dict:
    ok = L.approval_present(L.READ_LOG)
    out = dict(approval_first_line=bool(ok), read_log=str(L.READ_LOG), pass_=bool(ok))
    ctl_write("approval", out)
    return out


# ── data steps ───────────────────────────────────────────────────────────────────
def mode_base() -> dict:
    todo = [s for s in L.SUBJECTS if not (WORK / "base" / f"{s}.json").exists()]
    out = {}
    if todo:
        w = Watcher(WORK / "mem.log")
        w.start()
        t0 = time.time()
        res = run_pool([("job_base", dict(sub=s)) for s in todo], w, "base")
        w.stop_ev.set()
        print(f"base: {len(todo)} jobs {time.time() - t0:.0f} s, peak RSS {w.peak_mb:.0f} MB", flush=True)
    for s in L.SUBJECTS:
        out[s] = json.loads((WORK / "base" / f"{s}.json").read_text())
    b0 = {s: dict(max_abs_map_diff=out[s]["B0"]["max_abs_map_diff"], flat_max_abs=out[s]["B0"]["flat_max_abs"], flat_dir_deg=out[s]["B0"]["flat_max_abs_dir_angle_deg"],
                  pass_=bool(out[s]["B0"]["max_abs_map_diff"] <= L.TOL_B0)) for s in out}
    ctl_write("B0", dict(by=b0, tol=L.TOL_B0, pass_=all(v["pass_"] for v in b0.values())))
    ctl_write("counts", {s: out[s]["counts"] for s in out})
    return out


def load_base(sub):
    import a_jobs
    return a_jobs.load_base(sub)


def solver_name() -> str:
    return os.environ.get("A_SOLVER", "scipy")


def mode_x() -> dict:
    solver = solver_name()
    tasks = []
    for sub in L.SUBJECTS:
        for part in (C.GRID12[:4], C.GRID12[4:8], C.GRID12[8:]):
            tasks.append(("job_x", dict(sub=sub, truths=[list(t) for t in part])))
        tasks.append(("job_x", dict(sub=sub, truths=[list(C.CENTER)], swap=True)))
    w = Watcher(WORK / "mem.log")
    w.start()
    res = run_pool(tasks, w, "x")
    w.stop_ev.set()
    by = {s: {} for s in L.SUBJECTS}
    xm = {}
    for r in res:
        if r["swap"]:
            xm[r["sub"]] = r["by"][f"{C.CENTER[0]},{C.CENTER[1]}"]
        else:
            by[r["sub"]].update(r["by"])
    ctl_write("X", dict(by=by, solver=solver, pass_=all(v["pass_"] for s in by.values() for v in s.values())))
    caught = {s: bool((not v["pass_"]) and v["mean_delta"] * C.dr2_star(*C.CENTER) < 0) for s, v in xm.items()}
    ctl_write("X-m", dict(by=xm, caught=caught, solver=solver, pass_=all(caught.values())))
    print(f"x: peak RSS {w.peak_mb:.0f} MB", flush=True)
    return dict(X=ctl_read("X")["pass_"], Xm=ctl_read("X-m")["pass_"])


def mode_z_d2() -> dict:
    w = Watcher(WORK / "mem.log")
    w.start()
    tasks = [("job_ctl72", dict(sub=s)) for s in L.SUBJECTS] + [("job_d2gm", dict(sub="sub-01"))]
    res = run_pool(tasks, w, "z_d2")
    w.stop_ev.set()
    z = {r["sub"]: r["Z"] for r in res[:3]}
    d2 = {r["sub"]: r["D2G"] for r in res[:3]}
    ctl_write("Z", dict(by=z, solver=solver_name(), pass_=all(v["median_abs_delta"] <= v["tol_median"] and v["p99_abs_delta"] <= v["tol_p99"] for v in z.values())))
    ctl_write("D2-G", dict(by=d2, pass_=all(v["median_abs_dlogit_ndi"] <= L.TOL_D2 and v["median_angle_deg"] <= L.TOL_D2_ANGLE for v in d2.values()),
                           timing=[r["t_fit_s"] for r in res[:3]]))
    ctl_write("D2-G-m", dict(res=res[3], caught=res[3]["caught"], pass_=res[3]["caught"]))
    print(f"z_d2: peak RSS {w.peak_mb:.0f} MB", flush=True)
    return dict(Z=ctl_read("Z")["pass_"], D2G=ctl_read("D2-G")["pass_"], D2Gm=ctl_read("D2-G-m")["pass_"])


def mode_nlseq() -> dict:
    w = Watcher(WORK / "mem.log")
    w.start()
    res = run_pool([("job_nlseq", dict(sub=s)) for s in L.SUBJECTS], w, "nlseq")
    w.stop_ev.set()
    ok = all(v["pass_"] for r in res for v in r["sets"].values())
    ctl_write("NLS-eq", dict(by={r["sub"]: r["sets"] for r in res}, pass_=bool(ok)))
    print(f"nlseq: pass={ok} peak RSS {w.peak_mb:.0f} MB", flush=True)
    return dict(pass_=ok)


def mode_anchor() -> dict:
    w = Watcher(WORK / "mem.log")
    w.start()
    res = run_pool([("job_anchor", dict(sub="sub-01"))], w, "anchor")[0]
    w.stop_ev.set()
    C.jdump(res, WORK / "anchor.json")
    print(f"anchor done {res['wall_s']:.0f} s peak {w.peak_mb:.0f} MB", flush=True)
    return res


# ── cell specs (PLAN_A 3.4, 4) ──────────────────────────────────────────────────
def parse_drop(s: str | None) -> set:
    return set(s.split(",")) if s else set()


def specs_for(ti: int, scheme: str, drop: set) -> list:
    tr = C.TRUTHS13[ti]
    out = []
    for arm, a in C.ARMS.items():
        if a["scheme"] != scheme or arm in drop:
            continue
        for conv in a["convs"]:
            if f"{arm}:{conv}" in drop:
                continue
            sv = bool(tr == C.CENTER and ((arm == "G-50") or (arm == "G-N")) and conv in ("T72", "T0"))
            out.append(dict(arm=arm, conv=conv, ti=ti, truth=list(tr), tag="main", save_vox=sv))
    return out


def cell_tasks(drop: set) -> list:
    tasks = []
    for sub in L.SUBJECTS:
        for ti in range(len(C.TRUTHS13)):
            for sch in ("G", "W"):
                sp = specs_for(ti, sch, drop)
                if sp:
                    tasks.append(("job_cells", dict(sub=sub, specs=sp)))
    return tasks


def n_pending(task) -> int:
    import a_jobs
    kw = task[1]
    n = 0
    for sp in kw["specs"]:
        a = C.ARMS[sp["arm"]]
        for d in sp.get("draws", range(a["draws"])):
            if not a_jobs.cell_path(kw["sub"], sp["arm"], sp["tag"], sp["conv"], sp["ti"], d).exists():
                n += 1
    return n


def mode_cells(drop: set, limit_jobs: int | None, budget_s: float | None) -> dict:
    tasks = [t for t in cell_tasks(drop) if n_pending(t) > 0]
    tasks.sort(key=lambda t: (t[0] != "job_cells", -sum(1 for sp in t[1]["specs"] for _ in range(C.ARMS[sp["arm"]]["draws"]))))
    total = len(tasks)
    if limit_jobs:
        tasks = tasks[:limit_jobs]
    print(f"cells: {total} jobs pending, running {len(tasks)}", flush=True)
    if not tasks:
        return dict(pending=0)
    w = Watcher(WORK / "mem.log")
    w.start()
    t0 = time.time()
    res = run_pool(tasks, w, "cells")
    w.stop_ev.set()
    print(f"cells: {len(tasks)} jobs {time.time() - t0:.0f} s, peak RSS {w.peak_mb:.0f} MB", flush=True)
    C.jdump(dict(n_jobs=len(tasks), wall_s=time.time() - t0, peak_rss_mb=w.peak_mb, res=[{k: v for k, v in r.items() if k != "t_synth"} for r in res]),
            WORK / "cells_run_last.json")
    return dict(pending=total - len(tasks))


# ── pilot (PLAN_A 4) ──────────────────────────────────────────────────────────────
def mode_pilot(parts: str = "ab") -> dict:
    """(a) the plan's pilot: sub-01, truth (82.5, 52), G-50 T72 (one draw) and G-N T72, all 7 TEs, one process (timed with /usr/bin/time -v by the
    caller). (b) the same on all three participants plus scheme W arms, six processes at once, for the per-fit time under load. Outputs deleted unread;
    timings only."""
    import shutil
    ti = C.TRUTHS13.index(C.CENTER)
    out = json.loads((CTL / "pilot_timing.json").read_text()) if (CTL / "pilot_timing.json").exists() else {}
    for part in parts:
        root = WORK / f"pilot_cells_{part}"
        shutil.rmtree(root, ignore_errors=True)
        sg = [dict(arm="G-50", conv="T72", ti=ti, truth=list(C.CENTER), tag="pilot", draws=[0]), dict(arm="G-N", conv="T72", ti=ti, truth=list(C.CENTER), tag="pilot")]
        sw = [dict(arm="W-N", conv="T72", ti=ti, truth=list(C.CENTER), tag="pilot"), dict(arm="W-Q", conv="T72", ti=ti, truth=list(C.CENTER), tag="pilot")]
        if part == "a":
            tasks = [("job_cells", dict(sub="sub-01", specs=sg, root=str(root), timing=True))]
        else:
            tasks = [("job_cells", dict(sub=s, specs=sp, root=str(root), timing=True)) for s in L.SUBJECTS for sp in (sg, sw)]
        w = Watcher(WORK / "mem.log")
        w.start()
        t0 = time.time()
        res = run_pool(tasks, w, f"pilot arms {part}")
        wall = time.time() - t0
        w.stop_ev.set()
        shutil.rmtree(root, ignore_errors=True)
        fits = [f for r in res for f in r["t_fit"]]
        firsts = [r["t_fit"][0] for r in res if r["t_fit"]]
        rest = [f for r in res for f in r["t_fit"][1:]]
        out[part] = dict(n_jobs=len(tasks), wall_s=wall, peak_rss_mb=w.peak_mb, n_fits=len(fits), per_fit_median_s=float(np.median(rest)), per_fit_mean_s=float(np.mean(rest)),
                         first_fit_s=float(np.mean(firsts)), kernel_gen_s=float(np.mean(firsts) - np.median(rest)),
                         nls_vec_s_per_cell=float(np.mean([x for r in res for x in r["t_nls_vec"]])) if any(r["t_nls_vec"] for r in res) else None,
                         nls_scipy_s_per_cell=float(np.mean([x for r in res for x in r["t_nls_scipy"]])) if any(r["t_nls_scipy"] for r in res) else None,
                         synth_s_per_set=float(np.mean([x for r in res for x in r["t_synth"]])), job_wall_s=[r["wall_s"] for r in res])
    ctl_write("pilot_timing", out)
    return out


def mode_pilot_out() -> dict:
    """F/out/A_pilot.json: control values read at the pilot and the projection of PLAN_A 4 (timings only)."""
    pt = json.loads((CTL / "pilot_timing.json").read_text())
    controls = {p.stem: json.loads(p.read_text()) for p in sorted(CTL.glob("*.json")) if p.stem not in ("pilot_timing", "c0_before")}
    b = pt["b"]
    n_cells_per_p = 130
    fits_total = 2730 + 84 + 42
    nproc = a_shim.N_PROC
    per_fit = b["per_fit_median_s"]
    nls_cell = b["nls_scipy_s_per_cell"] or 0.0
    t_fit_h = fits_total * per_fit / 3600
    t_nls_h = (3 * 130 + 6 + 3) * nls_cell / 3600
    kern_h = (78 + 6 + 1) * b["kernel_gen_s"] / 3600
    base_h = 0.0
    proc_h = t_fit_h + t_nls_h + kern_h
    out = dict(controls=controls, timing=pt, projection=dict(fits_total=fits_total, per_fit_s_at_6_processes=per_fit, nls_scipy_s_per_cell=nls_cell,
               fit_process_h=t_fit_h, nls_process_h=t_nls_h, kernel_process_h=kern_h, total_process_h=proc_h, wall_h_at_6_processes=proc_h / nproc,
               limit_wall_h=8.0, limit_rss_gb=24.0, peak_rss_gb_6_processes=b["peak_rss_mb"] / 1024,
               meets=bool(proc_h / nproc < 8.0 and b["peak_rss_mb"] / 1024 < 24.0)))
    C.jdump(out, a_shim.OUT_F / "A_pilot.json")
    return out['projection']


# ── inversion, confirmation, summary ──────────────────────────────────────────────
def lesions():
    p = "analyses/lesion_relaxation_values/lesion_pred.py"
    l19, l20, sha = C.load_lesion_constants(p)
    return l19, (l20[0][0], l20[1][0]), sha


def mode_invert() -> dict:
    import a_summary as S
    cells = S.load_cells(WORK / "cells")
    inv = S.invert_all(cells)
    out = {}
    for conv in ("T72", "T0"):
        e = inv.get(f"G-50|{conv}|mean")
        if e is None:
            raise RuntimeError(f"cells for G-50|{conv} incomplete")
        sol = e["pooled"]["solutions"]["82.5,52.0"]
        out[conv] = dict(x=sol["x"], reached=sol["reached"], inside=sol["inside"], rms=e["pooled"]["rms"], adequate=e["pooled"]["adequate"])
    C.jdump(out, WORK / "inversions_primary.json")
    return out


def mode_confirm() -> dict:
    inv = json.loads((WORK / "inversions_primary.json").read_text())
    tasks = []
    for sub in L.SUBJECTS:
        for conv in ("T72", "T0"):
            x = inv[conv]["x"]
            sp = dict(arm="G-50", conv=conv, ti="conf", truth=list(x), tag="conf", a_noise=C.A_NOISE_CONFIRM, a_nls=C.A_NLS_CONFIRM, draws=[0, 1], save_vox=False)
            tasks.append(("job_cells", dict(sub=sub, specs=[sp])))
    w = Watcher(WORK / "mem.log")
    w.start()
    run_pool(tasks, w, "confirm")
    w.stop_ev.set()
    return dict(n=len(tasks), peak_rss_mb=w.peak_mb)


def mode_summary() -> dict:
    import hashlib
    import a_summary as S
    cells = S.load_cells(WORK / "cells")
    conf = {k: v for k, v in S.load_cells(WORK / "cells").items() if k[3] == "conf"}
    main = {k: v for k, v in cells.items() if k[3] == "main"}
    controls = {p.stem: json.loads(p.read_text()) for p in sorted(CTL.glob("*.json")) if p.stem not in ("pilot_timing",)}
    counts = controls.pop("counts", {})
    anchor = json.loads((WORK / "anchor.json").read_text()) if (WORK / "anchor.json").exists() else None
    l19, l20m, sha = lesions()
    runs = [json.loads(x) for x in (WORK / "runs.jsonl").read_text().splitlines()] if (WORK / "runs.jsonl").exists() else []
    code = {p.name: C.sha256_file(p) for p in sorted(HERE.glob("*.py"))}
    meta = dict(plan_sha256=C.PLAN_SHA256, plan_sha256_file=C.sha256_file(a_shim.F / "PLAN_A.md"), code_sha256=code,
                e2_module_sha256={n: C.sha256_file(a_shim.E2CODE / n) for n in ("e2_lib.py", "e2_jobs.py", "e2_run.py", "e2_summary.py")},
                lesion_pred_sha256=sha, amico_version=__import__("amico").__version__, seeds=dict(root=C.SEED_ROOT, noise="[root,1,p,te,a,d]", nls="[root,2,p,a,d]",
                noise_arm_index=dict(G50=1, G100=2, WQ=4, confirm=11, anchor=12), nls_arm_index=dict(G50=1, G100=2, WQ=4, GN=5, WN=6, X=8, Xm=9, Z=10, confirm=11, anchor=12)),
                runs=runs, wall_s_total=sum(r["wall_s"] for r in runs), peak_rss_mb_max=max([r["peak_rss_mb"] for r in runs] or [0]),
                processes=a_shim.N_PROC, threads_per_process=2, nls_solver=solver_name(), utc=L.now_utc())
    res = S.build_results(main, controls, counts, anchor, l19, l20m, conf, meta)
    C.jdump(res, a_shim.OUT_F / "A_results.json")
    # voxel files for G-50 draw 0 and G-N at (82.5, 52), T72 and T0
    for sub in L.SUBJECTS:
        arrs = {}
        for p in sorted((WORK / "vox").glob(f"{sub}__*__main__*.npz")) if (WORK / "vox").exists() else []:
            parts = p.stem.split("__")                        # sub, arm, tag, conv, t<ti>, d<d>
            z = np.load(p)
            for k in z.files:
                arrs[f"{parts[1]}|{parts[3]}|{parts[5]}|{k}"] = z[k]
        if arrs:
            np.savez_compressed(a_shim.OUT_F / f"A_voxels_{sub}.npz", **arrs)
    return dict(controls_failed=res["controls_failed"], reading=res["reading_final"])


def main(argv: list[str]) -> None:
    mode = argv[1]
    arg = argv[2] if len(argv) > 2 else None
    flags = {a.split("=")[0]: (a.split("=")[1] if "=" in a else True) for a in argv[2:] if a.startswith("--")}
    t0 = time.time()
    with contextlib.ExitStack() as st:
        if mode in ("base", "x", "z_d2", "nlseq", "anchor", "pilot", "cells", "confirm", "summary", "invert"):
            st.enter_context(pool_lock())
        if mode == "c0":
            r = mode_c0(arg)
        elif mode == "k":
            r = mode_k()
        elif mode == "approval":
            r = mode_approval()
        elif mode == "base":
            r = mode_base()
        elif mode == "x":
            r = mode_x()
        elif mode == "z_d2":
            r = mode_z_d2()
        elif mode == "nlseq":
            r = mode_nlseq()
        elif mode == "anchor":
            r = mode_anchor()
        elif mode == "pilot":
            r = mode_pilot(arg or "ab")
        elif mode == "pilot_out":
            r = mode_pilot_out()
        elif mode == "invert":
            r = mode_invert()
        elif mode == "confirm":
            r = mode_confirm()
        elif mode == "summary":
            r = mode_summary()
        elif mode == "cells":
            r = mode_cells(parse_drop(flags.get("--drop")), int(flags["--limit-jobs"]) if "--limit-jobs" in flags else None, None)
        else:
            sys.exit(f"unknown mode {mode}")
    print(json.dumps(r, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))[:3000])
    print(f"[{mode}] {time.time() - t0:.0f} s", flush=True)
    sys.stdout.flush()
    os._exit(0)


if __name__ == "__main__":
    main(sys.argv)
