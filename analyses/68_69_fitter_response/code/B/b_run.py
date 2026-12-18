"""PLAN_B B1 driver. Every data step holds F/work/pool.lock; every step is resumable (finished jobs and sets are skipped).

  b_run.py c0 before|after            manifest of calib_2026-12-11 (path, size, sha256) and comparison
  b_run.py k                          control K and the approval line
  b_run.py splits [--series ..]       E2 split job (B0 refit + decomposition) for the series that lack it
  b_run.py b0                         control B0 over the split records
  b_run.py sets --groups g1,g2 [--series ..] | --names a,b --job NAME
  b_run.py extra [--series ..]        pipeline-exact maps (no fit)
  b_run.py ctl S|Sm|Z|XB|XBm|XBalpha|Xpre [--series ..]
  b_run.py b1                         out/B1_results.json from the records
  b_run.py full                       every stage in the PLAN_B 2.6 order, stopping at a failed control
Series: "all" or "sub-01:72,sub-02:102". Limits (PLAN_B 2.7): 3 workers, 12 GB watcher, pause below 30 GB free.
Run: unset VIRTUAL_ENV; PYTHONDONTWRITEBYTECODE=1 CUDA_VISIBLE_DEVICES= OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 nice -n 15 <envs/reference>/.venv/bin/python -I -B b_run.py <mode>
"""
from __future__ import annotations

import sys

import pathlib

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import argparse  # noqa: E402
import fcntl  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import multiprocessing as mp  # noqa: E402
import os  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402

import b_shim  # noqa: E402

b_shim.apply(import_run=True)

import b_jobs  # noqa: E402
import b_lib as B  # noqa: E402
import b_summary as BS  # noqa: E402
import e2_jobs as J  # noqa: E402
import e2_lib as L  # noqa: E402
import e2_run as RUN  # noqa: E402
import e2_summary as S  # noqa: E402

F = b_shim.F
E2 = b_shim.E2
WB = b_shim.WB
CTL = WB / "controls"
LOGS = WB / "logs"
for _d in (CTL, LOGS):
    _d.mkdir(parents=True, exist_ok=True)
ALL_SERIES = [f"{s}|TE{t}" for s in L.SUBJECTS for t in L.TES]


# ── locking, state, helpers ───────────────────────────────────────────────────
class PoolLock:
    def __init__(self, wait_s: float = 480.0):
        self.path, self.wait_s, self.fd = b_shim.POOL_LOCK, wait_s, None

    def __enter__(self):
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.fd = open(self.path, "a+")
        t0 = time.time()
        while True:
            try:
                fcntl.flock(self.fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
                break
            except BlockingIOError:
                if time.time() - t0 > self.wait_s:
                    raise SystemExit(f"pool.lock busy for {self.wait_s:.0f} s (held by the other implementer); nothing started")
                time.sleep(5)
        self.waited = time.time() - t0
        return self

    def __exit__(self, *a):
        fcntl.flock(self.fd, fcntl.LOCK_UN)
        self.fd.close()


def jload(p):
    return json.loads(pathlib.Path(p).read_text(encoding="utf-8"))


def state_update(name: str, **kw) -> None:
    p = WB / "state.json"
    st = jload(p) if p.exists() else {}
    st.setdefault(name, {}).update(kw)
    L.jdump(st, p)


def parse_series(spec: str | None) -> list[str]:
    if not spec or spec == "all":
        return list(ALL_SERIES)
    out = []
    for tok in spec.split(","):
        sub, te = tok.split(":")
        out.append(f"{sub}|TE{int(te)}")
    return out


def sources(keys: list[str], sigma: bool = False) -> dict:
    out = {}
    for k in keys:
        sub, te = k.split("|TE")
        s = J.real_src(sub, int(te))
        s["load_fa"] = False
        if sigma:
            s["sigma"] = {"Q-d": RUN.sigma_d(s), "Q-30": float("nan"), "Q-15": float("nan")}
        out[k] = s
    return out


def load_ctxs(keys: list[str]) -> dict:
    out = {}
    for k in keys:
        sub, te = k.split("|TE")
        s = J.real_src(sub, int(te))
        if (pathlib.Path(s["work"]) / "split.json").exists():
            out[k] = S.Ctx(s)
    return out


def load_extras(keys: list[str]) -> dict:
    out = {}
    for k in keys:
        sub, te = k.split("|TE")
        s = J.real_src(sub, int(te))
        if (pathlib.Path(s["work"]) / "extra.npz").exists():
            out[k] = B.load_extra(s)
    return out


def set_done(wd: pathlib.Path, name: str) -> bool:
    p = wd / "sets" / (name.replace("|", "_") + ".npz")
    if not p.exists():
        return False
    try:
        with np.load(p) as z:
            for f in z.files:
                z[f]
        return True
    except Exception:
        p.unlink(missing_ok=True)
        return False


def sha256_text(p) -> str:
    return L.sha256_file(pathlib.Path(p))


# ── the pool ──────────────────────────────────────────────────────────────────
def run_pool(tasks: list[tuple], watcher, label: str, budget_s: float | None = None) -> list:
    """tasks: (function name in b_jobs, kwargs). Spawn context, maxtasksperchild=1, ≤ N_PROC in flight, the shim applied in every worker
    (Pool initializer and at import of b_jobs). Stops launching after budget_s. Returns results (None for tasks not launched)."""
    ctx = mp.get_context("spawn")
    res: list = [None] * len(tasks)
    pending, running = list(range(len(tasks))), {}
    pool = ctx.Pool(processes=b_shim.N_PROC, maxtasksperchild=1, initializer=b_jobs.init_worker)
    checked = False
    mdir = L.WORK / "tasks"
    mdir.mkdir(parents=True, exist_ok=True)
    tag = f"{os.getpid()}_{time.time_ns()}"
    markers = {i: mdir / f"{tag}_{i}.pid" for i in range(len(tasks))}
    dead_since: dict = {}
    t0 = time.time()

    def stop():
        watcher.kill_children()
        raise RUN.StopRun(f"{watcher.reason}: watcher tripped during {label}")

    while pending or running:
        while pending and len(running) < b_shim.N_PROC and not (budget_s and time.time() - t0 > budget_s):
            if watcher.tripped:
                stop()
            try:
                L.disk_gate(f"launch {label} #{pending[0]}", stop_check=lambda: watcher.tripped)
            except RuntimeError:
                stop()
            i = pending.pop(0)
            fn, kw = tasks[i]
            running[i] = pool.apply_async(b_jobs.call, (fn, kw, str(markers[i])))
        if budget_s and time.time() - t0 > budget_s and pending and not running:
            break
        if not checked and running:
            time.sleep(10)
            watcher.sample(f"after launch of {label} ({len(tasks)} tasks)")
            checked = True
        done = [i for i, a in running.items() if a.ready()]
        if not done:
            time.sleep(2)
            if watcher.tripped:
                stop()
            for i, a in running.items():
                m = markers[i]
                if m.exists() and not a.ready() and not watcher.ps.pid_exists(int(m.read_text() or 0)):
                    dead_since.setdefault(i, time.time())
                    if time.time() - dead_since[i] > 15 and not a.ready():
                        watcher.reason = f"worker died (task {i}: {tasks[i][0]})"
                        L.disk_event(event="stop", why="worker died", task=i)
                        watcher.tripped = True
                        stop()
            continue
        for i in done:
            res[i] = running.pop(i).get()               # a worker exception is raised here
            markers[i].unlink(missing_ok=True)
            with open(LOGS / "tasks.jsonl", "a") as fh:
                fh.write(json.dumps(dict(utc=L.now_utc(), label=label, task=tasks[i][0], series=f"{res[i].get('sub')}|TE{res[i].get('te')}",
                                         job=res[i].get("job"), wall_s=res[i].get("wall_s"), times=res[i].get("times")), default=float) + "\n")
    pool.close()
    pool.join()
    watcher.sample(f"end of {label}")
    return res


class Session:
    """Watcher + lock for one data step."""

    def __init__(self, label: str, lock_wait: float = 480.0):
        self.label, self.lock, self.t0 = label, PoolLock(lock_wait), time.time()

    def __enter__(self):
        self.lock.__enter__()
        self.w = RUN.Watcher(WB / "mem.log")
        self.w.start()
        L.disk_event(event="step_start", label=self.label, waited_lock_s=round(self.lock.waited, 1), free_gb=round(L.free_gb(), 2))
        return self

    def __exit__(self, *a):
        self.w.stop_ev.set()
        state_update(self.label.replace(" ", "_"), wall_s=time.time() - self.t0, peak_rss_total_mb=self.w.peak_mb, min_free_gb=self.w.min_free_gb,
                     end_utc=L.now_utc())
        self.lock.__exit__()


# ── controls bookkeeping ──────────────────────────────────────────────────────
def save_ctl(name: str, d: dict) -> None:
    L.jdump(dict(d, written_utc=L.now_utc()), CTL / f"{name}.json")
    print(f"{name}: pass={d.get('pass', d.get('caught'))}", flush=True)


def manifest() -> list:
    out = []
    for p in sorted(E2.rglob("*")):
        if p.is_file():
            out.append([str(p.relative_to(E2)), p.stat().st_size, L.sha256_file(p)])
    return out


def mode_c0(which: str) -> dict:
    m = manifest()
    L.jdump(dict(utc=L.now_utc(), manifest=m), CTL / f"C0_{which}.json")
    ctrl = jload(F / "work" / "calib_manifest_controller_before.json")
    ctrl = {r[0]: (r[1], r[2]) for r in ctrl}
    mine = {r[0]: (r[1], r[2]) for r in m}
    out = dict(n_files=len(m), same_as_controller_manifest=bool(mine == ctrl))
    if which == "after":
        bef = jload(CTL / "C0_before.json")["manifest"]
        out["identical_to_before"] = bool(bef == m)
        out["pass"] = out["identical_to_before"] and out["same_as_controller_manifest"]
    else:
        out["pass"] = out["same_as_controller_manifest"]
    out["diff_vs_controller"] = sorted(set(mine) ^ set(ctrl)) + [k for k in mine if k in ctrl and mine[k] != ctrl[k]]
    save_ctl(f"C0_{which}_result", out)
    return out


def mode_k() -> dict:
    k = L.control_K()
    out = dict(K=k, approval_present=bool(L.approval_present(b_shim.READ_LOG)), **{"pass": bool(k["pass"] and L.approval_present(b_shim.READ_LOG))})
    save_ctl("K", out)
    return out


def mode_b0(keys: list[str]) -> dict:
    ctxs = load_ctxs(keys)
    out = S.control_B0(ctxs)
    out["n_cases"] = len(ctxs)
    out["pass"] = bool(out["pass"] and len(ctxs) == len(keys))
    save_ctl("B0", out)
    return out


# ── modes with data ───────────────────────────────────────────────────────────
def mode_splits(keys: list[str], budget_s=None):
    todo = [k for k in keys if not (pathlib.Path(J.real_src(*_ks(k))["work"]) / "split.json").exists()]
    print(f"splits: {len(todo)} to run of {len(keys)}", flush=True)
    if not todo:
        return
    with Session("splits") as s:
        srcs = sources(todo)
        res = run_pool([("split", dict(src=srcs[k])) for k in todo], s.w, "split", budget_s)
        state_update("splits", jobs={k: dict(wall_s=r["wall_s"], t_fit_s=r["t_fit_s"], t_split_s=r["t_split_s"]) for k, r in zip(todo, res) if r})


def _ks(k: str):
    sub, te = k.split("|TE")
    return sub, int(te)


def parse_spec(spec: str) -> list:
    """'jobA=n1,n2@sub-01:72/sub-02:72;jobB=n3' -> [(job, names, series keys or None)]"""
    out = []
    for item in spec.split(";"):
        jn, rest = item.split("=")
        nm, _, ser = rest.partition("@")
        out.append((jn, nm.split(","), [f"{t.split(':')[0]}|TE{int(t.split(':')[1])}" for t in ser.split("/")] if ser else None))
    return out


def mode_sets(keys: list[str], groups: list[str] | None, names: list[str] | None, job: str | None, budget_s=None, delete_after: list[str] | None = None,
              spec_str: str | None = None):
    srcs_all = {k: J.real_src(*_ks(k)) for k in keys}
    jobs = []
    if spec_str:
        spec3 = parse_spec(spec_str)
        keys = sorted({k for _, _, ks in spec3 for k in (ks or keys)}, key=ALL_SERIES.index)
        srcs_all = {k: J.real_src(*_ks(k)) for k in keys}
    elif names:
        spec3 = [(job or "custom", names, None)]
    else:
        spec3 = [(g, B.JOB_GROUPS[g], None) for g in groups]
    spec = [(jn, nm) for jn, nm, _ in spec3]
    only = {jn: ks for jn, _, ks in spec3}
    for k in keys:
        wd = pathlib.Path(srcs_all[k]["work"])
        if not (wd / "split.json").exists():
            print(f"{k}: no split record, skipped", flush=True)
            continue
        for jn, nm in spec:
            if jn == "RM" and not k.endswith("TE72"):
                continue
            if only.get(jn) and k not in only[jn]:
                continue
            miss = [n for n in nm if not set_done(wd, n)]
            if miss:
                jobs.append((k, jn, miss))
    print(f"sets: {len(jobs)} jobs ({sum(len(m) for _, _, m in jobs)} fits)", flush=True)
    if not jobs:
        return
    need_sigma = any(any(n.startswith(("Q-d", "H1|Q", "HH|Q")) for n in m) for _, _, m in jobs)
    with Session("sets " + ",".join(g for g, _ in spec)) as s:
        srcs = sources(keys, sigma=need_sigma)
        tasks = [("sets", dict(src=srcs[k], job=jn, names=m)) for k, jn, m in jobs]
        res = run_pool(tasks, s.w, "sets", budget_s)
        rec = {f"{k}|{jn}": dict(wall_s=r["wall_s"], times=r["times"], n=r["n"]) for (k, jn, _), r in zip(jobs, res) if r}
        state_update("sets_" + (job or ",".join(g for g, _ in spec)), jobs=rec)
        for k in keys:
            for n in (delete_after or []):
                tag = n.replace("|", "_")
                for suf in (".npz", ".clip.json"):
                    (pathlib.Path(srcs_all[k]["work"]) / "sets" / (tag + suf)).unlink(missing_ok=True)


def mode_extra(keys: list[str], budget_s=None):
    todo = []
    for k in keys:
        wd = pathlib.Path(J.real_src(*_ks(k))["work"])
        if (wd / "split.json").exists() and not (wd / "extra.npz").exists():
            todo.append(k)
    print(f"extra: {len(todo)} jobs", flush=True)
    if not todo:
        return
    with Session("extra") as s:
        srcs = sources(todo)
        res = run_pool([("extra", dict(src=srcs[k])) for k in todo], s.w, "extra", budget_s)
        state_update("extra", jobs={k: r["wall_s"] for k, r in zip(todo, res) if r})


def mode_ctl(name: str, keys: list[str]) -> dict:
    ctxs = load_ctxs(keys)
    with PoolLock():
        sres, sctl = B.load_sealed()
        if name == "S":
            out = B.control_S(ctxs, sres, sctl)
        elif name == "Sm":
            out = B.control_Sm(ctxs, sres)
        elif name == "Z":
            out = S.control_Z(ctxs)
            out["n_cases"] = len(ctxs)
        else:
            ex = load_extras(keys)
            if name == "XB":
                out = B.control_XB(ctxs, ex)
            elif name == "XBm":
                out = B.control_XB(ctxs, ex, exchange=True)
            elif name == "XBalpha":
                out = B.control_XBalpha(ctxs, ex, sres)
            elif name == "Xpre":
                out = B.control_Xpre(ctxs, ex)
            else:
                raise SystemExit(f"unknown control {name}")
    save_ctl(name, out)
    return out


def mode_sigma(keys: list[str]) -> dict:
    """Noise levels of arm Q-d for every series (E2's sigma_d; the read is logged). Fails if a series has no entry (e.g. TE 132)."""
    out = {}
    with PoolLock():
        for k in keys:
            sub, te = _ks(k)
            try:
                out[k] = RUN.sigma_d(J.real_src(sub, te))
            except Exception as e:
                out[k] = f"MISSING: {type(e).__name__}: {e}"
    res = dict(sigma=out, **{"pass": bool(all(isinstance(v, float) for v in out.values()))})
    save_ctl("sigma", res)
    print(out, flush=True)
    return res


def mode_b1(keys: list[str]) -> dict:
    ctxs, ex = load_ctxs(keys), load_extras(keys)
    D, P = BS.collect(ctxs, ex)
    controls = BS.gather_controls(CTL)
    st = jload(WB / "state.json") if (WB / "state.json").exists() else {}
    meta = dict(plan_sha256=B.PLAN_SHA256, plan_sha256_file=sha256_text(F / "PLAN_B.md"),
                code_sha256={p.name: L.sha256_file(p) for p in sorted(HERE.glob("*.py"))},
                e2_module_sha256={p.name: L.sha256_file(p) for p in sorted((b_shim.E2CODE).glob("e2_*.py"))},
                seeds=dict(q_d="[20261211, 1, p, te, 0, d] (E2)", new=f"[{B.SEED_NEW}, 3, ...] (none drawn in B1)"),
                timing=st, utc=L.now_utc(), n_series=len(ctxs), n_extra=len(ex))
    res = BS.compute_b1(D, P, controls, meta)
    res["set_clip_counts_n_clip_low_n_clip_high_n_D"], res["xb_partial_clipping_counts_n_exact_n_partial_n_unshifted"] = BS.read_counts(
        {k: J.real_src(*_ks(k))["work"] for k in keys if k in ctxs})
    L.jdump(res, b_shim.OUT / "B1_results.json")
    print(f"B1_results.json written; cells {len(res['cells'])}, extrap {len(res['extrap'])}", flush=True)
    return res


def mode_full(keys: list[str]):
    """All stages in PLAN_B 2.6 order. Stops (exit code 3) at a failed control. Resumable."""
    def need(r, name):
        if not r.get("pass", r.get("caught", False)):
            print(f"STOP: control {name} failed", flush=True)
            raise SystemExit(3)
    need(mode_c0("before") if not (CTL / "C0_before.json").exists() else jload(CTL / "C0_before_result.json"), "C0 before")
    need(mode_k(), "K")
    mode_splits(keys)
    need(mode_b0(keys), "B0")
    mode_sets(keys, ["P5", "P6", "P7", "base", "F"], None, None)
    mode_sets(keys, ["RM"], None, None)
    need(mode_ctl("S", keys), "S")
    need(mode_ctl("Sm", keys), "S-m")
    mode_sets(keys, ["Z"], None, None)
    need(mode_ctl("Z", keys), "Z")
    mode_sets(keys, ["H1", "HH"], None, None)
    mode_extra(keys)
    need(mode_ctl("XB", keys), "X-B")
    need(mode_ctl("XBm", keys), "X-B-m")
    need(mode_ctl("XBalpha", keys), "X-B-alpha")
    mode_ctl("Xpre", keys)
    mode_b1(keys)
    need(mode_c0("after"), "C0 after")
    mode_b1(keys)                                # again, so that C0 after is inside the results
    print("full: done", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode")
    ap.add_argument("arg", nargs="?")
    ap.add_argument("--series", default="all")
    ap.add_argument("--groups", default=None)
    ap.add_argument("--names", default=None)
    ap.add_argument("--job", default=None)
    ap.add_argument("--budget-s", type=float, default=None)
    ap.add_argument("--delete-after", default=None)
    ap.add_argument("--spec", default=None)
    a = ap.parse_args()
    keys = parse_series(a.series)
    if a.mode == "c0":
        mode_c0(a.arg)
    elif a.mode == "k":
        mode_k()
    elif a.mode == "splits":
        mode_splits(keys, a.budget_s)
    elif a.mode == "b0":
        mode_b0(keys)
    elif a.mode == "sets":
        mode_sets(keys, a.groups.split(",") if a.groups else None, a.names.split(",") if a.names else None, a.job, a.budget_s,
                  a.delete_after.split(",") if a.delete_after else None, a.spec)
    elif a.mode == "extra":
        mode_extra(keys, a.budget_s)
    elif a.mode == "ctl":
        mode_ctl(a.arg, keys)
    elif a.mode == "sigma":
        mode_sigma(keys)
    elif a.mode == "b1":
        mode_b1(keys)
    elif a.mode == "full":
        mode_full(keys)
    elif a.mode == "paths":
        ctx = mp.get_context("spawn")
        with ctx.Pool(1, initializer=b_jobs.init_worker, maxtasksperchild=1) as p:
            print(json.dumps(p.apply(b_jobs.call, ("paths", {})), indent=1))
    else:
        sys.exit(f"unknown mode {a.mode}")
    sys.stdout.flush()
    os._exit(0)


if __name__ == "__main__":
    main()
