"""Path and limit shim for PLAN_B (PLAN_B 2.1, control C0). Imports the E2 modules read-only and redirects every
path they write to into F/work/B (and F/read_log.jsonl), plus the limits of PLAN_B 2.7. apply() is idempotent and is
called in the parent and, as the Pool initializer and at import of b_worker, in every spawned worker.
Nothing here opens a participant file."""
from __future__ import annotations

import os
import pathlib
import sys

for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_k] = "2"
os.environ["CUDA_VISIBLE_DEVICES"] = ""
sys.dont_write_bytecode = True

HERE = pathlib.Path(__file__).resolve().parent
F = HERE.parents[1]                                   # .../fitresp_2026-12-15
E2 = F.parent / "calib_2026-12-11"
E2CODE = E2 / "code" / "e2"
WB = F / "work" / "B"
WORK = WB / "w"
OUT_E2 = WB / "e2_out"
SEALED_E2 = WB / "e2_sealed"          # E2 modules' SEALED path; B reads the sealed JSONs from E2/sealed directly
READ_LOG = F / "read_log.jsonl"
POOL_LOCK = F / "work" / "pool.lock"
OUT = F / "out"

N_PROC = 3
MEM_LIMIT_MB = 12 * 1024
GATE_LOW_GB, GATE_HIGH_GB, GATE_STEP_S, WAIT_LIMIT_S, FLOOR_GB = 30.0, 32.0, 300.0, 7200.0, 5.0

_applied = False


def apply(import_run: bool = False) -> dict:
    """Redirect E2's paths and limits; install the B build/warp wrappers. Returns the resulting paths (for the worker path test)."""
    global _applied
    if str(HERE) not in sys.path:
        sys.path.insert(0, str(HERE))
    if str(E2CODE) not in sys.path:
        sys.path.insert(0, str(E2CODE))
    import e2_jobs as J
    import e2_lib as L
    WORK.mkdir(parents=True, exist_ok=True)
    OUT_E2.mkdir(parents=True, exist_ok=True)
    SEALED_E2.mkdir(parents=True, exist_ok=True)
    L.OUT, L.WORK, L.READ_LOG, L.SEALED = OUT_E2, WORK, READ_LOG, SEALED_E2
    L.GATE_FILE, L.DISK_LOG = WORK / "disk_gate.closed", WORK / "disk.log"
    L.GATE_LOW_GB, L.GATE_HIGH_GB, L.GATE_STEP_S, L.WAIT_LIMIT_S, L.FLOOR_GB = GATE_LOW_GB, GATE_HIGH_GB, GATE_STEP_S, WAIT_LIMIT_S, FLOOR_GB
    paths = dict(OUT=str(L.OUT), WORK=str(L.WORK), READ_LOG=str(L.READ_LOG), SEALED=str(L.SEALED), GATE_FILE=str(L.GATE_FILE),
                 DISK_LOG=str(L.DISK_LOG), GATE_LOW_GB=L.GATE_LOW_GB, GATE_STEP_S=L.GATE_STEP_S, pid=os.getpid())
    if import_run or "e2_run" in sys.modules:
        import e2_run as R
        R.N_PROC, R.MEM_LIMIT_MB = N_PROC, MEM_LIMIT_MB
        R.SYNTH_SRC = WORK / "synth" / "src.json"
        paths.update(N_PROC=R.N_PROC, MEM_LIMIT_MB=R.MEM_LIMIT_MB, SYNTH_SRC=str(R.SYNTH_SRC))
    if not _applied:
        import b_lib as B
        J._b_orig_build, J._b_orig_warp_take, L._b_orig_split = J.build, J.warp_take, L.split
        J.build = B.make_build(J._b_orig_build)
        J.warp_take = B.make_warp_take(J._b_orig_warp_take)
        L.split = B.make_split(L._b_orig_split)
        _applied = True
    paths["build_patched"] = bool(getattr(J.build, "_is_b", False))
    return paths
