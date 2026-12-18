"""End-to-end dry run of the ADNI analysis code on the synthetic cohort (adni_synth_cohort.py), in the order of RUNBOOK_analysis.md.

The only real tool that runs is FSL (flirt, bet, ...) on the phantoms and the plan's own code. The WMH tool is the stand-in of
adni_synth_cohort (SynthSeg, segcsvd and TrUE-Net are not run). The freeze check is passed only by the synthetic-cohort rule of
adni_common.is_synthetic_root: the environment variable ADNI_SYNTHETIC_DRYRUN has the value «synthetic-data-only», the folder is
inside a folder named synthetic_dryrun, results/SYNTHETIC_COHORT.json says synthetic, and every key folder name starts with «syn».
Real data fails the last two conditions even when the first one is set by mistake.

    python adni_dryrun.py <root inside synthetic_dryrun> [--n 64] [--workers 3]      prints the time and peak memory of every step
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import pathlib
import subprocess
import sys
import time

HERE = pathlib.Path(__file__).resolve().parent
A = HERE.parent / "decomp" / "adni"
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(A))
import adni_synth_cohort as SC  # noqa: E402

TIME_BIN = "/usr/bin/time"


def env_for(fsldir: str, threads: int = 2) -> dict:
    e = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", ADNI_SYNTHETIC_DRYRUN="synthetic-data-only", FSLDIR=fsldir,
             OMP_NUM_THREADS=str(threads), OPENBLAS_NUM_THREADS=str(threads), MKL_NUM_THREADS=str(threads), FSLOUTPUTTYPE="NIFTI_GZ")
    e.pop("VIRTUAL_ENV", None)
    return e


def step(name, argv, env, timings, check=True) -> str:
    """Run one command as its own process under nice and /usr/bin/time; record seconds and peak resident memory (MB)."""
    tf = pathlib.Path(env["_TMPDIR"]) / f"{name}.time"
    cmd = ["nice", "-n", "10", TIME_BIN, "-f", "%e %M", "-o", str(tf), sys.executable, "-I", "-B"] + [str(a) for a in argv]
    t0 = time.monotonic()
    r = subprocess.run(cmd, env={k: v for k, v in env.items() if k != "_TMPDIR"}, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    sec, mb = None, None
    try:
        s, kb = tf.read_text().strip().splitlines()[-1].split()
        sec, mb = float(s), int(kb) // 1024
    except (OSError, ValueError, IndexError):
        sec = round(time.monotonic() - t0, 1)
    timings.append(dict(step=name, seconds=sec, peak_mb=mb, rc=r.returncode))
    if check and r.returncode != 0:
        raise RuntimeError(f"dry-run step {name} failed (rc {r.returncode}): {r.stdout[-400:]}")
    return r.stdout


def mock_wmh(results) -> None:
    """Stand-in for the WMH step: wmh_segment.run with the mock runner of the synthetic cohort, then TrUE-Net's output from the truth."""
    import wmh_segment as WS
    truth = json.loads((pathlib.Path(results).parent / "truth.json").read_text())
    c = WS.run(results, SC.mock_wmh_runner(truth["low_qc"]), workers=2)
    SC.write_truenet_stand_in(results)
    print(f"mock WMH step: done {c['done']}, failed {c['failed']}")


def run(root, n: int = 64, workers: int = 3, fsldir: str = None, wmh_mode: str = "union", method: str = "normmi") -> dict:
    root = pathlib.Path(root).resolve()
    fsldir = fsldir or os.environ.get("FSLDIR") or ""
    truth = SC.build(root, n)
    res, share = root / "results", root / "share"
    share.mkdir()
    tmp = root / "_time"
    tmp.mkdir()
    env = dict(env_for(fsldir), _TMPDIR=str(tmp))
    py = lambda m, *a: [A / m, *a]  # noqa: E731
    T = []
    t_all = time.monotonic()
    step("1 tier", py("analyze.py", "tier", res, "--out", share / "tier_summary.md"), env, T)
    step("2 wmh (mock)", [pathlib.Path(__file__), "--mock-wmh", res], env, T)
    step("3 register", py("analyze.py", "register", res, "--fsldir", fsldir, "--method", method, "--workers", workers,
                          "--min-dice", 0.7, "--out", share / "wmh_register_summary.md"), env, T)
    step("4 masks", py("analyze.py", "masks", res, "--wmh-mode", wmh_mode, "--workers", workers, "--out", share / "roi_masks_summary.md"),
         env, T)
    step("5 dx", py("analyze.py", "dx", res, "--keymap", root / "manifests" / "keymap.json", "--dxsum", root / "tables" / "DXSUM.csv",
                    "--ptdemog", root / "tables" / "PTDEMOG.csv", "--search-csv", root / "tables" / "search.csv",
                    "--out", share / "dx_match_summary.md"), env, T)
    step("6 roi", py("analyze.py", "roi", res), env, T)
    step("7 qc", py("analyze.py", "qc", res, "--out", share / "qc_summary.md", "--keymap", root / "manifests" / "keymap.json",
                    "--ucd", root / "tables" / "UCD.csv"), env, T)
    flags = json.loads((res / "_analysis" / "reg_flags.json").read_text())
    with open(root / "eye_check.csv", "w", newline="") as fh:                  # the author's text file: pass = 0 for the wrong ones
        w = csv.writer(fh)
        w.writerow(["key", "pass"])
        for k in sorted(set(flags["flagged"]) | set(flags["random"])):
            w.writerow([k, 0 if k in truth["bad_reg"] else 1])
    step("8 qc-record", py("analyze.py", "qc-record", res, "--decisions", root / "eye_check.csv"), env, T)
    step("9 results", py("analyze.py", "results", res, "--out", share / "results.md"), env, T)
    out = dict(timings=T, total_seconds=round(time.monotonic() - t_all, 1), n=n)
    (root / "timings.json").write_text(json.dumps(out, indent=1))
    return out


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("root", nargs="?")
    ap.add_argument("--mock-wmh")
    ap.add_argument("--n", type=int, default=64)
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--wmh-mode", default="union")
    ap.add_argument("--method", default="normmi")
    a = ap.parse_args(argv)
    if a.mock_wmh:
        mock_wmh(a.mock_wmh)
        return
    out = run(a.root, a.n, a.workers, wmh_mode=a.wmh_mode, method=a.method)
    for t in out["timings"]:
        print(f"{t['step']:<16} {t['seconds']:>8} s  {t['peak_mb']} MB")
    print(f"total {out['total_seconds']} s")


if __name__ == "__main__":
    main()
