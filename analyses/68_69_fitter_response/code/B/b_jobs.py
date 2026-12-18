"""Worker-side tasks of PLAN_B (run in spawned workers; the shim is applied at import, so every worker has E2's paths redirected).
Tasks: split (E2 job_split, unchanged but for the skipped control-G unit signals), sets (E2 job_sets with the B wrappers), extra
(pipeline-exact maps, no fit), paths (worker path test)."""
from __future__ import annotations

import os
import pathlib
import sys
import time

import b_shim  # noqa: E402

b_shim.apply()

import numpy as np  # noqa: E402

import b_lib as B  # noqa: E402
import e2_jobs as J  # noqa: E402
import e2_lib as L  # noqa: E402


def init_worker():
    b_shim.apply()


def call(fn: str, kw: dict, marker: str | None = None):
    if marker is not None:
        pathlib.Path(marker).write_text(str(os.getpid()))
    return globals()["task_" + fn](**kw)


def task_paths(import_run: bool = False) -> dict:
    d = b_shim.apply(import_run)
    d["e2_jobs_build_patched"] = bool(getattr(J.build, "_is_b", False))
    d["e2_jobs_warp_patched"] = J.warp_take.__module__ == "b_lib"
    d["real_src_work"] = J.real_src("sub-01", 72)["work"]
    d["real_src_read_log"] = J.real_src("sub-01", 72)["read_log"]
    return d


def task_split(src: dict) -> dict:
    return J.job_split(src, d2m=False)


def task_sets(src: dict, job: str, names: list, keep_native: tuple = ("base_y", "Z")) -> dict:
    return J.job_sets(src, job, names, keep_native=keep_native)


def task_extra(src: dict) -> dict:
    """Pipeline-exact NDI maps (E2's Δ^pipe construction) for the five pipe scenarios, the logit-first maps and the weight maps,
    warped with the series' warp and reduced to the ROI voxels. No fit. Reads only the job's own work files and the logged warp."""
    t0 = time.time()
    wd = pathlib.Path(src["work"])
    sp = np.load(wd / "split.npz")
    if src["mode"] == "real":
        J._log(src, src["warp"], "stored warp to FMRIB58 (applywarp, extra job)")
    shape3 = tuple(int(x) for x in sp["shape"])[:3]
    names, maps, counts = B.make_extra_maps(shape3, sp["mask"], sp["idx"], sp["base_ndi_native"], sp["ndi"], src["te"])
    roi = L.RoiIndex.__new__(L.RoiIndex)
    roi.flat, roi.labels = sp["roi_flat"], sp["roi_labels"]
    tmp = wd / "extra_tmp"
    try:
        vals = J.warp_take(maps, sp["affine"], src["warp"], tmp, roi, sp["hdr_bytes"])
    finally:
        import shutil
        shutil.rmtree(tmp, ignore_errors=True)
    tmp_npz = wd / "extra.tmp.npz"
    np.savez(tmp_npz, vals=vals, names=np.array(names))
    tmp_npz.replace(wd / "extra.npz")
    L.jdump(dict(counts=counts, wall_s=time.time() - t0), wd / "extra.json")
    return dict(kind="extra", sub=src["sub"], te=src["te"], wall_s=time.time() - t0)
