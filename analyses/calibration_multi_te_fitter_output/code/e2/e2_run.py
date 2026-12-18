"""E2 orchestrator (PLAN Sections 3.9 order, 5, 8).

  e2_run.py expect            out/e2_expectation.json on the participants' TE 72 and 102 schemes (no voxel value opened)
  e2_run.py pilot [--synth]   sub-01 TE 72: K, B0, Z and one grid point (R, N, one Q-d draw); arm outputs deleted unread
  e2_run.py full              stages A (split, B0) → B (Z, D2, D2-m) → C (F, G, I, M2, arms R, N, Q) → summary

Limits (task, stricter than PLAN 8; see AMENDMENTS.md): ≤ 5 worker processes, maxtasksperchild=1, 2 threads each, nice 10,
memory watcher every 30 s on the summed RSS of this process tree (work/mem.log), pool killed above 28 GB.
Run: unset VIRTUAL_ENV; PYTHONDONTWRITEBYTECODE=1 nice -n 10 <envs/reference>/.venv/bin/python -I -B e2_run.py <mode>
"""
from __future__ import annotations

import os
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_k] = "2"
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import json  # noqa: E402
import multiprocessing as mp  # noqa: E402
import shutil  # noqa: E402
import threading  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402

import e2_jobs as J  # noqa: E402
import e2_lib as L  # noqa: E402
import e2_summary as S  # noqa: E402

N_PROC = 5
MEM_LIMIT_MB = 28 * 1024
SYNTH_SRC = L.WORK / "synth" / "src.json"


class StopRun(RuntimeError):
    pass


class Watcher(threading.Thread):
    """Every 10 s: summed RSS of this process tree (kill above 28 GB) and free space of <server-path> (E2-A3: gate close < 10 GB,
    open ≥ 12 GB, hard floor 5 GB, wait limit 60 min in total). work/mem.log every 30 s and at every event."""

    def __init__(self, log: pathlib.Path, every: float = 10.0):
        super().__init__(daemon=True)
        import psutil
        self.ps = psutil
        self.log, self.every = log, every
        self.peak_mb, self.tripped, self.stop_ev, self.reason = 0.0, False, threading.Event(), None
        self.min_free_gb = 1e9
        self.run_id = f"{L.now_utc()}_{os.getpid()}"
        os.environ["E2_RUN"] = self.run_id                    # inherited by spawned workers (disk.log records)
        self.n = 0
        log.parent.mkdir(parents=True, exist_ok=True)
        if L.GATE_FILE.exists():                              # stale gate of an earlier stopped run
            L.GATE_FILE.unlink(missing_ok=True)
            L.disk_event(event="stale_gate_removed")
        L.disk_event(event="run_start", log=log.name, free_gb=round(L.free_gb(), 2))

    def total_mb(self) -> tuple[float, int]:
        me = self.ps.Process()
        procs = [me] + me.children(recursive=True)
        tot = 0
        for p in procs:
            try:
                tot += p.memory_info().rss
            except self.ps.Error:
                pass
        return tot / 2 ** 20, len(procs)

    def kill_children(self):
        for c in self.ps.Process().children(recursive=True):
            try:
                c.kill()
            except self.ps.Error:
                pass

    def sample(self, note=""):
        mb, n = self.total_mb()
        free = L.gate_close_if_low("watcher")
        if L.GATE_FILE.exists():
            free = L.gate_open_if_high("watcher")
        self.peak_mb = max(self.peak_mb, mb)
        self.min_free_gb = min(self.min_free_gb, free)
        wait_s = L.disk_summary(self.run_id)["disk_wait_total_s"] if (L.GATE_FILE.exists() or note) else 0.0
        why = None
        if mb > MEM_LIMIT_MB:
            why = "memory"
        elif free < L.FLOOR_GB:
            why = "disk floor"
        elif wait_s > L.WAIT_LIMIT_S:
            why = "disk wait limit"
        self.n += 1
        if note or why or L.GATE_FILE.exists() or self.n % 3 == 0:
            with open(self.log, "a") as fh:
                fh.write(f"{L.now_utc()}\t{mb:.0f} MB\t{n} proc\tfree {free:.1f} GB\tgate {'closed' if L.GATE_FILE.exists() else 'open'}"
                         f"\twait {wait_s:.0f} s\t{note}\n")
        if why and not self.tripped:
            self.tripped, self.reason = True, why
            with open(self.log, "a") as fh:
                fh.write(f"{L.now_utc()}\tLIMIT ({why}: {mb:.0f} MB, free {free:.1f} GB, wait {wait_s:.0f} s) — killing own pool\n")
            L.disk_event(event="stop", why=why, free_gb=round(free, 2), rss_mb=round(mb))
            self.kill_children()
        return mb

    def run(self):
        while not self.stop_ev.wait(self.every):
            self.sample()


def run_pool(tasks: list[tuple], watcher: Watcher, label: str, on_done=None) -> list:
    """tasks: (function name in e2_jobs, kwargs). Fresh process per task (maxtasksperchild=1). At most N_PROC tasks in flight; the
    disk gate (E2-A3 2) is passed before each task is handed to the pool. on_done(i, result) runs in this process as each task returns."""
    ctx = mp.get_context("spawn")
    res: list = [None] * len(tasks)
    pending = list(range(len(tasks)))
    running: dict = {}
    pool = ctx.Pool(processes=N_PROC, maxtasksperchild=1)
    checked = False
    mdir = L.WORK / "tasks"
    mdir.mkdir(parents=True, exist_ok=True)
    tag = f"{os.getpid()}_{time.time_ns()}"
    markers = {i: mdir / f"{tag}_{i}.pid" for i in range(len(tasks))}
    dead_since: dict = {}

    def stop():
        watcher.kill_children()                               # no pool.terminate() (it can hang on killed workers)
        raise StopRun(f"{watcher.reason}: watcher tripped during {label}")

    while pending or running:
        while pending and len(running) < N_PROC:
            if watcher.tripped:
                stop()
            try:
                L.disk_gate(f"launch {label} #{pending[0]}", stop_check=lambda: watcher.tripped)
            except RuntimeError:
                stop()
            i = pending.pop(0)
            fn, kw = tasks[i]
            running[i] = pool.apply_async(_call, (fn, kw, str(markers[i])))
        if not checked:
            time.sleep(10)
            watcher.sample(f"after launch of {label} ({len(tasks)} tasks)")   # RSS right after launch
            checked = True
        done = [i for i, a in running.items() if a.ready()]
        if not done:
            time.sleep(2)
            if watcher.tripped:
                stop()
            for i, a in running.items():                      # E2-A4 3: a worker that ended without a result
                m = markers[i]
                if m.exists() and not a.ready() and not watcher.ps.pid_exists(int(m.read_text() or 0)):
                    dead_since.setdefault(i, time.time())
                    if time.time() - dead_since[i] > 15 and not a.ready():
                        watcher.reason = f"worker died (task {i}: {tasks[i][0]} {tasks[i][1].get('job', '')})"
                        L.disk_event(event="stop", why="worker died", task=i)
                        with open(watcher.log, "a") as fh:
                            fh.write(f"{L.now_utc()}\tSTOP ({watcher.reason}) — killing own pool\n")
                        watcher.tripped = True
                        stop()
            continue
        for i in done:
            res[i] = running.pop(i).get()
            markers[i].unlink(missing_ok=True)
            if on_done is not None:
                on_done(i, res[i])
    pool.close()
    pool.join()
    watcher.sample(f"end of {label}")
    return res


def _call(fn, kw, marker=None):
    if marker is not None:                                    # E2-A4 3: pid of the worker that runs this task
        pathlib.Path(marker).write_text(str(os.getpid()))
    return getattr(J, fn)(**kw)


# ── sources ────────────────────────────────────────────────────────────────────
def sources(synth: bool) -> dict:
    if synth:
        s = json.loads(SYNTH_SRC.read_text())
        return {f"{s['sub']}|TE{s['te']}": s}
    out = {}
    for sub in L.SUBJECTS:
        for te in L.TES:
            s = J.real_src(sub, te)
            s["load_fa"] = te == 72
            out[f"{sub}|TE{te}"] = s
    return out


def meta_common() -> dict:
    import amico
    return dict(plan_sha256=L.sha256_file(L.CALIB / "PLAN.md"), plan_sha256_fixed=L.PLAN_SHA256,
                code_sha256={p.name: L.sha256_file(p) for p in sorted(HERE.glob("*.py"))}, module_sha256=L.module_hashes(),
                uv_lock_sha256=L.sha256_file(L.UV_LOCK), amico_version=amico.__version__,
                fsl_version=(L.FSLDIR / "etc" / "fslversion").read_text().strip(), stored_fit_threads=8,
                n_processes=N_PROC, threads_per_process=2)


# ── expectation ───────────────────────────────────────────────────────────────
def mode_expect():
    import e2_expect  # noqa: F401
    t0 = time.time()
    w = Watcher(L.WORK / "mem.log")
    w.start()
    tasks = []
    for sub in L.SUBJECTS:
        for te in L.PRIMARY_TES:
            tasks.append(("job_expect", dict(src=J.real_src(sub, te))))
    res = run_pool(tasks, w, "expectation")
    out = {f"{r['sub']}|TE{r['te']}": r["exp"] for r in res}
    L.jdump(out, L.OUT / "e2_expectation.json")
    w.stop_ev.set()
    print(f"expectation: {len(out)} schemes, {time.time() - t0:.0f} s, peak {w.peak_mb:.0f} MB", flush=True)


# ── pilot ──────────────────────────────────────────────────────────────────────
PILOT_SETS = ["Z", "R|P1", "N|base", "N|P1", "Q-d|0|base", "Q-d|0|P1"]


def mode_pilot(synth: bool):
    t0 = time.time()
    srcs = sources(synth)
    key = next(iter(srcs)) if synth else "sub-01|TE72"
    src = dict(srcs[key])
    src["work"] = str(pathlib.Path(src["work"]).parent / ("pilot_" + pathlib.Path(src["work"]).name))
    w = Watcher(L.WORK / ("mem_pilot_synth.log" if synth else "mem.log"))
    dest = (L.HERE / "test_results" / "pilot_synth.json") if synth else (L.OUT / "pilot.json")
    free0 = L.free_gb()
    pre = dict(estimate_gb=DISK_EST_A2_GB, free_gb=free0, margin_gb=10.0, ok=bool(DISK_EST_A2_GB + 10.0 <= free0))
    if not pre["ok"]:
        L.jdump(dict(mode="synthetic" if synth else "real", stopped="disk: estimate + 10 GB exceeds free space", disk_precheck=pre), dest)
        print("pilot not started: disk precheck", flush=True)
        return
    w.start()
    K = L.control_K()
    try:
        r1 = run_pool([("job_split", dict(src=src))], w, "pilot split")[0]
        if not synth:
            src["sigma"] = {"Q-d": sigma_d(src), "Q-30": float("nan"), "Q-15": float("nan")}
        r2 = run_pool([("job_sets", dict(src=src, job="pilot", names=PILOT_SETS))], w, "pilot sets")[0]
    except StopRun as e:
        shutil.rmtree(src["work"], ignore_errors=True)
        L.jdump(dict(mode="synthetic" if synth else "real", stopped=str(e), wall_s=time.time() - t0, min_free_gb=w.min_free_gb, peak_rss_mb=w.peak_mb,
                     disk_precheck=pre, **L.disk_summary(w.run_id)), dest)
        print(f"pilot stopped: {e}", flush=True)
        return
    C = S.Ctx(src)
    B0 = S.control_B0({key: C})
    Z = S.control_Z({key: C})
    w.stop_ev.set()
    n_fits = 1 + len(PILOT_SETS)
    per_fit = (r2["wall_s"]) / len(PILOT_SETS)
    split_extra = r1["wall_s"] - r1["t_fit_s"]
    # full-run counts (PLAN 3.4, 3.9): per participant TE72: split + Z, D2, (D2-m) + R7 N7 + F6 G I M2×2 + Q 48; TE102 same without
    # M2 and D2-m; TE132: split + Z, D2 + R7 N7
    n72 = 2 + 14 + 6 + 2 + 2 + 48
    n102 = 2 + 14 + 6 + 2 + 48
    n132 = 2 + 14
    fits = 3 * (n72 + n102 + n132) + 1
    proc_s = fits * per_fit + 9 * r1["wall_s"] + 9 * 120
    est = dict(per_fit_s=per_fit, split_job_s=r1["wall_s"], split_compute_s=split_extra, n_fit_total=fits,
               process_h=proc_s / 3600, wall_h_at_5=proc_s / 3600 / N_PROC, peak_rss_mb=w.peak_mb,
               mem_extrapolated_gb=w.peak_mb / 1024 * N_PROC)
    out = dict(mode="synthetic" if synth else "real", K=K, B0=B0, Z=Z, t_split=r1, t_sets=r2, estimate=est, wall_s=time.time() - t0,
               disk_precheck=pre, min_free_gb=w.min_free_gb, **L.disk_summary(w.run_id),
               stop_rule=dict(max_h=6, max_gb=40, passes=bool(est["wall_h_at_5"] < 6 and est["mem_extrapolated_gb"] < 40),
                              task_limit_gb=28, within_task_limit=bool(est["mem_extrapolated_gb"] < 28)))
    wdp = pathlib.Path(src["work"])
    sz = lambda f: f.stat().st_size / 2 ** 30 if f.exists() else 0.0  # noqa: E731
    split_gb, yfull_gb = sz(wdp / "split.npz"), sz(wdp / "y_full.npy")
    sets = [f for f in (wdp / "sets").glob("*.npz")]
    per_set_gb = sum(sz(f) for f in sets) / max(len(sets), 1)
    job_gb = (r2.get("job_dir_mb") or 0) / 1024
    est["disk_gb"] = dict(split_npz_gb=split_gb, y_full_gb=yfull_gb, per_set_gb=per_set_gb, job_dir_gb=job_gb,
                          total_gb=9 * (split_gb + yfull_gb) + 0.4 * split_gb + 490 * per_set_gb + N_PROC * (job_gb + 0.3),
                          rule="9 × (split.npz + y_full.npy) + 0.4 × split.npz (D2-m unit signals) + 490 sets + 5 × (job folder + 0.3 GB margin)")
    # pilot arm outputs deleted unread (PLAN 8); control values (K, B0, Z) are kept
    shutil.rmtree(src["work"], ignore_errors=True)
    L.jdump(out, dest)
    print(json.dumps(dict(K=K["pass"], B0=B0["pass"], Z=Z["pass"], estimate=est, stop_rule=out["stop_rule"]), indent=1), flush=True)


def sigma_d(src: dict) -> float:
    p = pathlib.Path(src["sigma_json"])
    L.logread(p, "noise levels (sigma_E2, arm Q-d)", pathlib.Path(src["read_log"]), True)
    return float(json.loads(p.read_text())["series"][src["sub"]][src["series"]]["sigma_E2"])


# ── full run ───────────────────────────────────────────────────────────────────
DISK_EST_A2_GB = 4.4                                          # E2-A2 addendum 4
SMALL_SPLIT_KEYS = ("idx", "shape", "roi_flat", "roi_labels", "pred_vals", "pred_names", "u_stored", "bvals", "bvecs", "base_vals")


def shrink_series(src: dict) -> None:
    """E2-A3 6: delete y_full.npy and rewrite split.npz with only the small fields the summary reads (files written by E2 code)."""
    wd = pathlib.Path(src["work"])
    sp_path = wd / "split.npz"
    if not sp_path.exists():
        return
    with np.load(sp_path) as sp:
        if "E_in" not in sp.files:
            (wd / "y_full.npy").unlink(missing_ok=True)
            return
        small = {k: sp[k] for k in SMALL_SPLIT_KEYS if k in sp.files}
    before = sp_path.stat().st_size + ((wd / "y_full.npy").stat().st_size if (wd / "y_full.npy").exists() else 0)
    tmp = wd / "split_small.tmp.npz"
    np.savez(tmp, **small)
    tmp.replace(sp_path)
    (wd / "y_full.npy").unlink(missing_ok=True)
    L.disk_event(event="footprint", series=wd.name, freed_mb=round((before - sp_path.stat().st_size) / 2 ** 20, 1))


def runtime_rec(started, t0, w) -> dict:
    return dict(started_utc=started, finished_utc=L.now_utc(), wall_s=time.time() - t0, peak_rss_total_mb=w.peak_mb, min_free_gb=w.min_free_gb,
                **L.disk_summary(w.run_id))


def mode_full():
    t0, started = time.time(), L.now_utc()
    srcs = sources(False)
    w = Watcher(L.WORK / "mem.log")
    w.start()
    controls = {"M1": L.control_M1(), "K": L.control_K()}
    stop = None

    def finish(stop_reason, cells=None, extra=None):
        for s in srcs.values():                               # E2-A3 6 at any stop (no-op for series already shrunk)
            shrink_series(s)
        stop_keys = ("M1", "K", "B0", "Z", "D2", "D2_m")
        sealed_keys = ("F", "G", "I", "M2")
        controls["stop_reason"] = stop_reason
        out = {k: v for k, v in controls.items() if k not in sealed_keys}          # E2-A5: stop controls only in out/
        out["stop_controls_pass"] = all(controls.get(k, {}).get("pass", False) for k in stop_keys)
        out["sealed_outputs_written"] = any(k in controls for k in sealed_keys)
        L.jdump(out, L.OUT / "e2_controls.json")
        if out["sealed_outputs_written"]:
            controls["all_pass"] = all(controls.get(k, {}).get("pass", controls.get(k, {}).get("caught", False))
                                       for k in stop_keys + sealed_keys)
            L.jdump(controls, L.SEALED / "e2_controls.json")
        L.jdump(runtime_rec(started, t0, w), L.OUT / "runtime.json")

    if not (controls["M1"]["pass"] and controls["K"]["pass"]):
        return finish("M1 or K failed")
    est_pilot = json.loads((L.OUT / "pilot.json").read_text())["estimate"]["disk_gb"]["total_gb"]
    est = max(DISK_EST_A2_GB, est_pilot)                      # E2-A3 1
    free = L.free_gb()
    controls["disk_precheck"] = dict(estimate_gb=est, estimate_pilot_gb=est_pilot, estimate_a2_gb=DISK_EST_A2_GB, free_gb=free, margin_gb=10.0,
                                     ok=bool(est + 10.0 <= free))
    if not controls["disk_precheck"]["ok"]:
        return finish("disk: estimate + 10 GB exceeds free space")
    w.min_free_gb = 1e9
    try:
        return _full_stages(srcs, controls, finish, w, started, t0)
    except StopRun as e:
        return finish(f"stopped: {e}")
    except Exception as e:                                    # a worker error: stop own pool, record, re-raise
        import traceback
        traceback.print_exc()
        w.kill_children()
        finish(f"error: {type(e).__name__}: {e}")
        raise


def _full_stages(srcs, controls, finish, w, started, t0):
    # stage A
    resA = run_pool([("job_split", dict(src=s, d2m=(k == "sub-01|TE72"))) for k, s in srcs.items()], w, "stage A (split, B0)")
    ctxs = {k: S.Ctx(s) for k, s in srcs.items()}
    controls["B0"] = S.control_B0(ctxs)
    if not controls["B0"]["pass"]:
        return finish("B0 failed")
    # sigma levels for arm Q (s_ref at TE 72 of the participant; Q-d from sigma.json)
    for sub in L.SUBJECTS:
        s_ref = ctxs[f"{sub}|TE72"].split["diag"]["s_ref"]
        for te in L.TES:
            s = srcs[f"{sub}|TE{te}"]
            s["sigma"] = {"Q-d": sigma_d(s) if te in L.PRIMARY_TES else float("nan"), "Q-30": s_ref / 30.0, "Q-15": s_ref / 15.0}
            s["s_ref"] = s_ref
    # stage B
    tasks = [("job_sets", dict(src=srcs["sub-01|TE72"], job="d2m", names=["D2wu", "D2m", "D2wk"]))]      # longest job first (E2-A4 4)
    tasks += [("job_sets", dict(src=s, job="zd", names=["Z", "N|base"])) for k, s in srcs.items()]
    run_pool(tasks, w, "stage B (Z, D2, D2-m)")
    ctxs = {k: S.Ctx(s) for k, s in srcs.items()}
    controls["Z"] = S.control_Z(ctxs)
    controls["D2"] = S.control_D2(ctxs)
    controls["D2_m"] = S.control_D2m(ctxs["sub-01|TE72"])
    controls["D2_m"]["pass"] = controls["D2_m"]["caught"]
    controls["D2_m"]["n_odi_clipped_kappa_tan"] = int(ctxs["sub-01|TE72"].set("D2wk")["n_odi_clipped"])          # E2-A4 1
    controls["D2_m"]["n_domain_vox_sub01_te72"] = int(ctxs["sub-01|TE72"].split["diag"]["n_domain_vox"])
    for nm in ("Z", "D2", "D2_m"):
        if not controls[nm]["pass"]:
            return finish(f"{nm} failed")
    # stage C
    tasks = []
    for k, s in srcs.items():
        te = s["te"]
        tasks.append(("job_sets", dict(src=s, job="armR", names=[f"R|{g}" for g in L.GRID])))
        tasks.append(("job_sets", dict(src=s, job="armN", names=[f"N|{g}" for g in L.GRID])))
        if te in L.PRIMARY_TES:
            ctl = [f"F|{g}" for g in L.PRIMARY_P] + ["G", "I"] + (["M2|P1", "M2|P6"] if te == 72 else [])
            tasks.append(("job_sets", dict(src=s, job="ctl", names=ctl)))
            for arm in L.Q_LEVELS:
                for d in (0, 1):
                    tasks.append(("job_sets", dict(src=s, job=f"q_{arm}_{d}", names=[f"{arm}|{d}|base"] + [f"{arm}|{d}|{g}" for g in L.GRID])))
    tasks.sort(key=lambda t: -len(t[1]["names"]) - (5 if t[1]["job"] == "ctl" else 0))
    left = {}
    for _, kw in tasks:
        left[kw["src"]["work"]] = left.get(kw["src"]["work"], 0) + 1

    def done_c(i, r):
        wk = tasks[i][1]["src"]["work"]
        left[wk] -= 1
        if left[wk] == 0:                                    # E2-A3 6: last set job of this series has written its record
            shrink_series(tasks[i][1]["src"])
    run_pool(tasks, w, "stage C (controls F, G, I, M2; arms R, N, Q)", on_done=done_c)
    ctxs = {k: S.Ctx(s) for k, s in srcs.items()}
    cellsF = [(g, te) for te in L.PRIMARY_TES for g in L.PRIMARY_P]
    controls["F"] = S.control_F(ctxs, cellsF)
    controls["G"] = S.control_G(ctxs)
    controls["I"] = S.control_I(ctxs)
    controls["M2"] = S.control_M2(ctxs)
    finish(None)
    summarize(srcs, controls, resA, started, t0, w)
    seal_records(srcs)
    w.stop_ev.set()


def summarize(srcs, controls, resA, started, t0, w):
    ctxs = {k: S.Ctx(s) for k, s in srcs.items()}
    cells = {}
    for te in L.TES:
        cte = [ctxs[f"{sub}|TE{te}"] for sub in L.SUBJECTS]
        for g in L.GRID:
            for arm in L.ARMS:
                if arm.startswith("Q") and te not in L.PRIMARY_TES:
                    continue
                cells[f"{g}|TE{te}|{arm}"] = S.cell(cte, g, te, arm)
    tert = {}
    for te in L.TES:
        cte = [ctxs[f"{sub}|TE{te}"] for sub in L.SUBJECTS]
        for g in L.GRID:
            tert[f"{g}|TE{te}"] = S.residual_tertiles(cte, cells[f"{g}|TE{te}|R"], cells[f"{g}|TE{te}|N"])
    rd = S.readings(cells, controls, controls["F"])
    exp = json.loads((L.OUT / "e2_expectation.json").read_text())
    ev = {f"{g}|TE{te}": dict(rho_N_bar=cells[f"{g}|TE{te}|N"]["rho_bar"],
                              expectation_baseline_tie_median={sub: exp[f"{sub}|TE{te}"][g]["baseline_tie"]["median"] for sub in L.SUBJECTS})
          for te in L.PRIMARY_TES for g in L.PRIMARY_P}
    seeds = [[20261211, 1, L.SUBJECTS.index(sub) + 1, te, l, d] for sub in L.SUBJECTS for te in L.PRIMARY_TES for l in (0, 1, 2) for d in (0, 1)]
    meta = meta_common()
    meta.update(kernel_sha256={f"{r['sub']}|TE{r['te']}": r["kernel_sha256"] for r in resA}, started_utc=started, finished_utc=L.now_utc(),
                wall_s=time.time() - t0, peak_rss_total_mb=w.peak_mb, seeds=seeds)
    decomp = {}
    for k, C in ctxs.items():
        d = dict(C.split["diag"])
        d["sigma"] = srcs[k]["sigma"]
        d["s_ref"] = srcs[k]["s_ref"]
        decomp[k] = d
    res = dict(meta=meta, grid={g: L.grid_point(g) for g in L.GRID}, decomposition=decomp, cells=cells, residual_tertiles=tert,
               classes=rd["classes"], pooled=rd["pooled"], by_te=rd["by_te"], attribution_rule=rd["attribution_rule"], reading=rd["reading"],
               controls_failed=rd["controls_failed"], dropped_named=rd["dropped_named"],
               manuscript=S.manuscript(cells, rd, controls["F"]), s2_7e=S.s2_7e(cells, controls["F"]), expectation_vs_N=ev)
    L.jdump(res, L.SEALED / "e2_results.json")                # E2-A5: sealed; nothing printed
    L.jdump(runtime_rec(started, t0, w), L.OUT / "runtime.json")


def seal_records(srcs) -> None:
    """E2-A5: RESULTS_E2.md into sealed/ (errors to sealed/report_error.log), then a tar of the work records of all series into
    sealed/work_records.tar and deletion of work/<sub>_TE<te>/ (only files written by E2 code). Nothing printed."""
    import tarfile
    import traceback
    try:
        import e2_report
        e2_report.main(quiet=True)
    except Exception:
        (L.SEALED / "report_error.log").write_text(traceback.format_exc())
        L.disk_event(event="report_error")
    tar = L.SEALED / "work_records.tar"
    with tarfile.open(tar, "w") as tf:
        for s in srcs.values():
            wd = pathlib.Path(s["work"])
            tf.add(wd, arcname=wd.name)
    for s in srcs.values():
        shutil.rmtree(s["work"], ignore_errors=True)
    L.disk_event(event="sealed", tar_mb=round(tar.stat().st_size / 2 ** 20, 1))


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "expect":
        mode_expect()
    elif mode == "pilot":
        mode_pilot("--synth" in sys.argv)
    elif mode == "full":
        mode_full()
    else:
        sys.exit(f"unknown mode {mode}")
    sys.stdout.flush()
    sys.stderr.flush()
    os._exit(0)                                       # no pool finalizer at exit (a killed pool can hang there)
