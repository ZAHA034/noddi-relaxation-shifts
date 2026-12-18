"""White-matter hyperintensity (WMH) segmentation of the kept FLAIR of every processed session, on CPU.

Run in the data zone. Tool: segcsvd_WMH (Gibson et al., Hum Brain Mapp 2024; GPL-3.0; the code and the 15 network weights
come from the authors' container segcsvd_rc03.sif, run here natively without a container) with SynthSeg 2.0 (Billot et al.,
Med Image Anal 2023; the FreeSurfer 7.4.1 weights) as its second input. Installation: WMH_ENV.md.
This stage does not read NODDI values, so it may run before the analysis plan is frozen.

Per key folder results/<key>/ (input flair.nii.gz; the T1 is not needed):
  1. SynthSeg 2.0 on the FLAIR (TensorFlow, CPU, --threads).
  2. segcsvd_WMH: reslice to 1 mm, brain mask and bias correction from the SynthSeg output, ensemble of 15 networks x the
     patch sizes (default 96 and 128), probability map, binarised at 0.35 (the authors' setting).
  Written inside results/<key>/wmh/: synthseg.nii.gz, wmh_prob.nii.gz (0-1, FLAIR space), wmh_flair.nii.gz (binary),
  segment.json (status, seconds and peak memory of each step, WMH and intracranial volume in ml, parameters).
Stop: make the file <results>/_analysis/STOP; running sessions finish, no new one starts; delete it and run again to go on.
Resumable: a key whose segment.json says done is skipped; a failed one is tried again (--no-retry to leave it). Stale
temporary folders of an interrupted run are removed first. Parallel: --workers sessions at once, --threads threads each.
Group-level output only outside the data zone: counts, time and memory medians (cells of 1 to 4 read <5), through the output
check. The terminal gets counts. Per-session status stays in results/_analysis/wmh_segment_status.csv (key, status, step,
seconds), inside the zone.

    python wmh_segment.py <results folder> --tools <adni_tools folder> [--workers 16 --threads 4] [--out <share>/wmh_segment_summary.md]
    python wmh_segment.py --selftest
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import csv
import dataclasses
import json
import os
import pathlib
import shutil
import statistics
import subprocess
import sys
import tempfile
import threading
import time

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import adni_common as C  # noqa: E402

THR = 0.35                    # binarisation of the probability map (segcsvd_WMH default)
PATCHES = "96,128"            # patch sizes of the sliding window (README setting)
TOOL_NAME = "segcsvd_WMH rc03 + SynthSeg 2.0"
TIME_BIN = shutil.which("time") or "/usr/bin/time"


@dataclasses.dataclass
class Tools:
    root: pathlib.Path                    # adni_tools folder

    @property
    def segcsvd(self):
        return self.root / "wmh_tools" / "segcsvd_rc03"

    @property
    def wmh_py(self):
        return self.root / "wmh_env" / "bin" / "python"

    @property
    def synthseg_py(self):
        return self.root / "synthseg_env" / "bin" / "python"

    @property
    def synthseg_script(self):
        return self.root / "src_dl" / "SynthSeg" / "scripts" / "commands" / "SynthSeg_predict.py"

    def missing(self) -> list:
        need = [self.segcsvd / "seg" / "tools" / "segment_wmh_native", self.wmh_py, self.synthseg_py, self.synthseg_script,
                self.root / "src_dl" / "SynthSeg" / "models" / "synthseg_2.0.h5"]
        return [p.name for p in need if not p.exists()]


def _timed(argv, env, log: list, name: str, cwd=None) -> dict:
    """Run a command under /usr/bin/time for its peak memory. Raises RuntimeError(name) on failure (no message kept)."""
    with tempfile.NamedTemporaryFile("r", suffix=".mem") as tf:
        cmd = ([TIME_BIN, "-f", "%M", "-o", tf.name] if os.path.exists(TIME_BIN) else []) + [str(a) for a in argv]
        t0 = time.monotonic()
        r = subprocess.run(cmd, env=env, cwd=cwd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        sec = round(time.monotonic() - t0, 1)
        try:
            peak = int(tf.read().strip().splitlines()[-1]) // 1024
        except (ValueError, IndexError):
            peak = None
    log.append(dict(step=name, seconds=sec, peak_mb=peak, rc=r.returncode))
    if r.returncode != 0:
        raise RuntimeError(name)
    return log[-1]


def real_runner(tools: Tools, threads: int, patches: str = PATCHES, thr: float = THR, synthseg_slots: int = 4):
    """The runner for the real tool: (flair path, work dir) -> (prob path, binary path, synthseg path, step log).
    SynthSeg needs about 13 GB of memory on a 1 mm head volume (measured), the network step about 2 GB, so at most
    synthseg_slots SynthSeg runs go at once however many workers there are."""
    slots = threading.BoundedSemaphore(max(1, synthseg_slots))

    def run(flair, wd: pathlib.Path, log: list):
        env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", CUDA_VISIBLE_DEVICES="-1", OMP_NUM_THREADS=str(threads),
                   MKL_NUM_THREADS=str(threads), OPENBLAS_NUM_THREADS=str(threads), TF_CPP_MIN_LOG_LEVEL="3",
                   SEGCSVD_ROOT=str(tools.segcsvd), SEGCSVD_PY=str(tools.wmh_py))
        env.pop("VIRTUAL_ENV", None)
        with slots:
            _timed([tools.synthseg_py, "-B", tools.synthseg_script, "--i", flair, "--o", wd / "synthseg.nii.gz", "--cpu",
                    "--threads", threads, "--qc", wd / "synthseg_qc.csv"], env, log, "synthseg")
        _timed([tools.segcsvd / "seg" / "tools" / "segment_wmh_native", flair, wd / "synthseg.nii.gz", wd / "seg_wmh.nii.gz",
                1, patches, thr, 1, "false", "true"], env, log, "segcsvd")
        return wd / "seg_wmh.nii.gz", wd / "thr_seg_wmh.nii.gz", wd / "synthseg.nii.gz"
    return run


def read_qc(path) -> dict:
    """SynthSeg --qc csv (header: subject, then one column per structure group) -> {column name: score}; {} when unreadable."""
    import csv
    try:
        with open(path, newline="", encoding="utf-8") as fh:
            rows = list(csv.reader(fh))
        return {h.strip().lower(): float(v) for h, v in zip(rows[0][1:], rows[1][1:])}
    except (OSError, ValueError, IndexError):
        return {}


def volumes(prob, binary, synthseg) -> dict:
    import nibabel as nib
    import numpy as np
    b = nib.load(str(binary))
    vox = float(np.prod(b.header.get_zooms()[:3]))
    out = dict(wmh_ml=round(float((b.get_fdata() > 0.5).sum()) * vox / 1000.0, 3))
    s = nib.load(str(synthseg))
    out["icv_ml"] = round(float((s.get_fdata() > 0).sum()) * float(np.prod(s.header.get_zooms()[:3])) / 1000.0, 1)
    return out


def segment_session(sess, runner, retry: bool = True, params: dict = None) -> dict:
    """One key folder. Returns {"status": "done"|"skipped"|"failed", "step": ..., "seconds": ...}. Nothing identifying."""
    sess = pathlib.Path(sess)
    out = sess / "wmh"
    rec = C.read_json(out / "segment.json")
    if rec and rec.get("status") == "done" and (out / "wmh_prob.nii.gz").exists():
        return dict(status="skipped", seconds=rec.get("seconds"), step_log=rec.get("steps", []))
    if rec and rec.get("status") == "failed" and not retry:
        return dict(status="skipped", seconds=None, step_log=[])
    if not (sess / "flair.nii.gz").exists():
        return dict(status="failed", step="no flair", seconds=0.0, step_log=[])
    out.mkdir(exist_ok=True)
    for stale in out.glob("tmp_*"):
        shutil.rmtree(stale, ignore_errors=True)
    log, t0, step = [], time.monotonic(), "start"
    try:
        wd = pathlib.Path(tempfile.mkdtemp(prefix="tmp_", dir=out))
        try:
            prob, binary, syn = runner(str(sess / "flair.nii.gz"), wd, log)
            step = "outputs"
            vols = volumes(prob, binary, syn)
            vols["synthseg_qc"] = read_qc(wd / "synthseg_qc.csv")        # empty for a runner that writes none
            shutil.move(str(prob), out / "wmh_prob.nii.gz")
            shutil.move(str(binary), out / "wmh_flair.nii.gz")
            shutil.move(str(syn), out / "synthseg.nii.gz")
        finally:
            shutil.rmtree(wd, ignore_errors=True)
    except Exception as e:                                   # noqa: BLE001 — recorded as a failure, never echoed
        step = log[-1]["step"] if log and e.args and e.args[0] == log[-1]["step"] else step
        res = dict(status="failed", step=step, error=type(e).__name__, seconds=round(time.monotonic() - t0, 1), steps=log)
        C.atomic_write(out / "segment.json", json.dumps(res, indent=1))
        return dict(res, step_log=log)
    res = dict(status="done", seconds=round(time.monotonic() - t0, 1), steps=log, tool=TOOL_NAME, thr=THR, **vols,
               params=params or {})
    C.atomic_write(out / "segment.json", json.dumps(res, indent=1))
    return dict(res, step_log=log)


def run(results, runner, workers: int = 4, retry: bool = True, limit: int = None, params: dict = None) -> dict:
    keys = [d for d in C.session_dirs(results) if (d / "flair.nii.gz").exists() or (d / "wmh").exists()]
    if limit:
        keys = keys[:limit]
    counts = dict(sessions=len(keys), done=0, skipped=0, failed=0, deferred=0, by_step={}, seconds=[], peak_mb=[])
    rows = []

    def one(k):
        if C.stop_requested(results):                      # a STOP file: finish what runs, start nothing new
            return dict(status="deferred", step="", seconds="", step_log=[])
        return segment_session(k, runner, retry, params)
    with cf.ThreadPoolExecutor(max_workers=max(1, workers)) as ex:
        for d, res in zip(keys, ex.map(one, keys)):
            counts[res["status"]] += 1
            if res["status"] == "failed":
                counts["by_step"][res.get("step", "?")] = counts["by_step"].get(res.get("step", "?"), 0) + 1
            if res["status"] == "done":
                counts["seconds"].append(res["seconds"])
                counts["peak_mb"] += [s["peak_mb"] for s in res["step_log"] if s.get("peak_mb")]
            rows.append((d.name, res["status"], res.get("step", ""), res.get("seconds", "")))
    d = C.inside_zone(pathlib.Path(results) / "_analysis", results)
    d.mkdir(parents=True, exist_ok=True)
    with open(d / "wmh_segment_status.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["key", "status", "step", "seconds"])
        w.writerows(rows)
    counts["_keys"] = [r[0] for r in rows]
    return counts


def report(counts, k: int = C.K_MIN, threads=None, workers=None) -> str:
    sec = sorted(counts["seconds"])
    out = ["# WMH segmentation: group-level run summary", "",
           f"Made by wmh_segment.py, sha256 starts {C.script_id(__file__)}. Tool: {TOOL_NAME}; probability cut {THR}; patch sizes "
           f"{PATCHES}. Cells of 1 to 4 sessions read <5.", "",
           f"Sessions: {C.cell(counts['sessions'], k)}; done in this run {C.cell(counts['done'], k)}; skipped (done before) "
           f"{C.cell(counts['skipped'], k)}; failed {C.cell(counts['failed'], k)}; not started (stop file) {C.cell(counts['deferred'], k)}.", ""]
    if counts["by_step"]:
        out += ["Failed by step: " + "; ".join(f"{s}: {C.cell(n, k)}" for s, n in sorted(counts["by_step"].items())) + ".", ""]
    if len(sec) >= k:
        mem = sorted(counts["peak_mb"])
        out += [f"Time per session (s), done in this run: median {statistics.median(sec):.0f}, quartiles "
                f"{statistics.quantiles(sec, n=4)[0]:.0f} to {statistics.quantiles(sec, n=4)[2]:.0f}" + (f"; peak memory of one step (MB): median "
                f"{statistics.median(mem):.0f}, upper quartile {statistics.quantiles(mem, n=4)[2]:.0f}." if len(mem) >= 2 else "."), ""]
    return "\n".join(out)


# ---------------------------------------------------------------- synthetic data and self test
def fake_runner(fail_on=None):
    """A stand-in tool for tests: the 'WMH' is the brightest 1 % of the nonzero FLAIR voxels. Writes the three files."""
    def run(flair, wd, log):
        import nibabel as nib
        import numpy as np
        img = nib.load(flair)
        a = img.get_fdata()
        if fail_on and fail_on(flair):
            log.append(dict(step="segcsvd", seconds=0.1, peak_mb=1, rc=1))
            raise RuntimeError("segcsvd")
        cut = np.percentile(a[a > 0], 99)
        prob = (a >= cut).astype("float32")
        nib.save(nib.Nifti1Image(prob, img.affine), str(wd / "seg_wmh.nii.gz"))
        nib.save(nib.Nifti1Image((prob > 0.35).astype("uint8"), img.affine), str(wd / "thr_seg_wmh.nii.gz"))
        nib.save(nib.Nifti1Image((a > 0).astype("uint8"), img.affine), str(wd / "synthseg.nii.gz"))
        log.append(dict(step="synthseg", seconds=0.1, peak_mb=10, rc=0))
        log.append(dict(step="segcsvd", seconds=0.2, peak_mb=20, rc=0))
        return wd / "seg_wmh.nii.gz", wd / "thr_seg_wmh.nii.gz", wd / "synthseg.nii.gz"
    return run


def make_synthetic(results, n: int = 6) -> list:
    import nibabel as nib
    import numpy as np
    rng = np.random.default_rng(1)
    root, keys = pathlib.Path(results), []
    for i in range(n):
        d = root / f"{i * 4099 % 99991:05x}{i:03x}cd"
        d.mkdir(parents=True)
        a = np.zeros((20, 20, 20), "float32")
        a[3:17, 3:17, 3:17] = rng.uniform(0.2, 1.0, (14, 14, 14))
        nib.save(nib.Nifti1Image(a, np.eye(4)), str(d / "flair.nii.gz"))
        (d / "main.json").write_text("{}")
        keys.append(d)
    return keys


def selftest() -> None:
    with tempfile.TemporaryDirectory() as td:
        res = pathlib.Path(td) / "results"
        res.mkdir()
        keys = make_synthetic(res)
        bad = keys[1].name
        c = run(res, fake_runner(lambda f: bad in f), workers=3)
        assert (c["done"], c["failed"], c["skipped"]) == (5, 1, 0) and c["by_step"] == {"segcsvd": 1}, c
        c2 = run(res, fake_runner(), workers=2, retry=False)
        assert (c2["done"], c2["skipped"]) == (0, 6), c2
        c3 = run(res, fake_runner(), workers=2)
        assert (c3["done"], c3["skipped"], c3["failed"]) == (1, 5, 0), c3
        assert (keys[0] / "wmh" / "wmh_prob.nii.gz").exists() and C.read_json(keys[0] / "wmh" / "segment.json")["wmh_ml"] > 0
        text = report(c)
        C.write_group_report(text, pathlib.Path(td) / "share" / "s.md", res, keys=c["_keys"])
    print("selftest passed: failure recorded, resumed, retry rule and report checked on synthetic FLAIR volumes.")


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results", nargs="?")
    ap.add_argument("--tools", help="the adni_tools folder (holds wmh_env, synthseg_env, wmh_tools, src_dl)")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--threads", type=int, default=4, help="threads of each worker")
    ap.add_argument("--patches", default=PATCHES)
    ap.add_argument("--synthseg-slots", type=int, default=4, help="most SynthSeg runs at once (about 13 GB each)")
    ap.add_argument("--no-retry", action="store_true")
    ap.add_argument("--limit", type=int, help="only the first N key folders (for a trial)")
    ap.add_argument("--out")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args(argv)
    if a.selftest:
        selftest()
        return
    if not a.results or not a.tools:
        ap.error("give the results folder and --tools, or --selftest")
    tools = Tools(pathlib.Path(a.tools))
    if tools.missing():
        raise SystemExit("Stopped: the WMH tool is not complete (missing: " + ", ".join(tools.missing()) + "); see WMH_ENV.md.")
    try:
        counts = run(a.results, real_runner(tools, a.threads, a.patches, THR, a.synthseg_slots), a.workers, not a.no_retry, a.limit,
                     dict(threads=a.threads, patches=a.patches))
        if a.out:
            C.write_group_report(report(counts), a.out, a.results, keys=counts["_keys"])
    except SystemExit:
        raise
    except Exception as e:                                   # never echo the message: it may contain a path
        raise SystemExit(f"Stopped with an internal error of type {type(e).__name__}.") from None
    print(f"WMH segmentation: sessions {counts['sessions']}, done {counts['done']}, skipped {counts['skipped']}, "
          f"failed {counts['failed']}, not started {counts['deferred']}.")


if __name__ == "__main__":
    main()
