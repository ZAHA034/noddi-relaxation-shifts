"""Shim for analysis A: redirect every E2 write path to F/work/A (PLAN_A 3.12 C0, Section 7) and fix limits.
Import this module first in the parent AND in every spawned worker (Pool initializer = a_shim.apply). The calib folder is
read-only; any write there raises."""
from __future__ import annotations

import os
import pathlib
import sys
import time

for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_k] = "2"
os.environ["CUDA_VISIBLE_DEVICES"] = ""
sys.dont_write_bytecode = True

HERE = pathlib.Path(__file__).resolve().parent
F = HERE.parents[1]                       # fitresp_2026-12-15
REV = F.parent
E2 = REV / "calib_2026-12-11"
E2CODE = E2 / "code" / "e2"
WORK_A = F / "work" / "A"
OUT_F = F / "out"
READ_LOG = F / "read_log.jsonl"
POOL_LOCK = F / "work" / "pool.lock"
MIN_FREE_GB = 30.0
PAUSE_STEP_S = 300.0
PAUSE_LIMIT_S = 7200.0
N_PROC = 6
MEM_LIMIT_MB = 24 * 1024

if str(E2CODE) not in sys.path:
    sys.path.insert(0, str(E2CODE))
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))


def _disk_gate(who: str, stop_check=None) -> float:
    """Plan 7: before each fit, free space on <server-path> >= 30 GB; below it wait, checking every 5 min, up to 2 h, then stop."""
    import e2_lib as L
    free = L.free_gb()
    if free >= MIN_FREE_GB:
        return 0.0
    t0 = time.time()
    L.disk_event(event="pause_start", who=who, free_gb=round(free, 2))
    while L.free_gb() < MIN_FREE_GB:
        if time.time() - t0 > PAUSE_LIMIT_S:
            L.disk_event(event="pause_limit_stop", who=who, free_gb=round(L.free_gb(), 2))
            raise RuntimeError("disk pause limit (2 h) reached: stop; a restart resumes")
        time.sleep(PAUSE_STEP_S)
    L.disk_event(event="pause_end", who=who, free_gb=round(L.free_gb(), 2), waited_s=round(time.time() - t0, 1))
    return time.time() - t0


def apply() -> None:
    """Idempotent. Redirects all E2 module constants that bind a write path (or a limit)."""
    import e2_lib as L
    import e2_jobs  # noqa: F401  (binds L at import; real_src reads L.WORK / L.READ_LOG at call time)
    import e2_run as R
    WORK_A.mkdir(parents=True, exist_ok=True)
    L.OUT = OUT_F
    L.WORK = WORK_A
    L.READ_LOG = READ_LOG
    L.SEALED = WORK_A / "sealed_unused"
    L.GATE_FILE = WORK_A / "disk_gate.closed"
    L.DISK_LOG = WORK_A / "disk.log"
    L.disk_gate = _disk_gate
    R.N_PROC = N_PROC
    R.MEM_LIMIT_MB = MEM_LIMIT_MB
    R.SYNTH_SRC = WORK_A / "synth" / "src.json"
    os.environ.setdefault("E2_RUN", "A")


def paths() -> dict:
    import e2_lib as L
    import e2_run as R
    return dict(OUT=str(L.OUT), WORK=str(L.WORK), READ_LOG=str(L.READ_LOG), SEALED=str(L.SEALED), GATE_FILE=str(L.GATE_FILE),
                DISK_LOG=str(L.DISK_LOG), SYNTH_SRC=str(R.SYNTH_SRC), N_PROC=R.N_PROC, MEM_LIMIT_MB=R.MEM_LIMIT_MB,
                disk_gate=L.disk_gate.__module__ + "." + L.disk_gate.__name__)


def worker_init() -> None:
    apply()


def worker_paths(_=None) -> dict:
    apply()
    return paths()
