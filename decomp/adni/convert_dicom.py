"""Convert an ADNI DICOM download in place with dcm2niix; print counts only.

Every folder that directly holds DICOM files (*.dcm) is converted into itself with anonymized sidecars:
    dcm2niix -ba y -z y -f %p_%s -o <folder> <folder>
A folder that already holds a .json sidecar is skipped, so the run can be repeated after an interruption. The terminal
shows only counts (converted, skipped, failed). Folder paths and dcm2niix messages contain participant IDs and dates;
they go only to the private log given by --log, which must never be shared.

    python3 convert_dicom.py <ADNI folder> --log <private log file> [--jobs 4] [--dcm2niix dcm2niix]
    python3 convert_dicom.py --selftest

Python 3.8 or later, standard library only.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import os
import shutil
import subprocess
import sys
import tempfile

DCM2NIIX_ARGS = ("-ba", "y", "-z", "y", "-f", "%p_%s")


def dicom_folders(root: str):
    for dirpath, dirnames, filenames in os.walk(os.path.abspath(root)):
        dirnames.sort()
        if any(f.lower().endswith(".dcm") for f in filenames):
            yield dirpath, any(f.lower().endswith(".json") for f in filenames)


def convert_one(tool: str, folder: str):
    r = subprocess.run([tool, *DCM2NIIX_ARGS, "-o", folder, folder], capture_output=True, text=True)
    return folder, r.returncode, (r.stdout or "") + (r.stderr or "")


def run(root: str, log: str, jobs: int = 4, tool: str = "dcm2niix") -> dict:
    exe = shutil.which(tool) or (tool if os.path.isfile(tool) and os.access(tool, os.X_OK) else None)
    if exe is None:
        raise SystemExit("Stopped: dcm2niix was not found. Install it first (see LOCAL_RUN.md); nothing was converted.")
    todo, counts = [], dict(converted=0, skipped=0, failed=0)
    for folder, done in dicom_folders(root):
        if done:
            counts["skipped"] += 1
        else:
            todo.append(folder)
    with open(log, "a", encoding="utf-8") as lg, concurrent.futures.ThreadPoolExecutor(max_workers=max(1, jobs)) as ex:
        for folder, rc, msg in ex.map(lambda f: convert_one(exe, f), todo):
            ok = rc == 0 and any(x.lower().endswith(".json") for x in os.listdir(folder))
            counts["converted" if ok else "failed"] += 1
            lg.write(f"{'OK' if ok else 'FAILED'} rc={rc} {folder}\n{msg}\n")
    return counts


def _stub(path: str, fail_word: str = "BROKEN") -> None:
    """A stand-in for dcm2niix used by the self-test: writes a sidecar unless the folder name contains fail_word."""
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("#!/usr/bin/env python3\nimport sys, os\nd = sys.argv[-1]\n"
                 f"if '{fail_word}' in d:\n    print('cannot read', d); sys.exit(2)\n"
                 "open(os.path.join(d, 'x_1.json'), 'w').write('{}')\nprint('converted', d)\n")
    os.chmod(path, 0o755)


def selftest() -> None:
    with tempfile.TemporaryDirectory() as td:
        root = os.path.join(td, "ADNI")
        for sub in ("941_S_1001/Axial_MB_DTI/2024-01-11_10_00_00.0/I700001",
                    "941_S_1002/Axial_MB_DTI/2024-02-12_10_00_00.0/I700002",
                    "941_S_1003/BROKEN/2024-03-13_10_00_00.0/I700003"):
            os.makedirs(os.path.join(root, sub))
            open(os.path.join(root, sub, "a.dcm"), "w").close()
        open(os.path.join(root, "941_S_1002/Axial_MB_DTI/2024-02-12_10_00_00.0/I700002", "old.json"), "w").close()
        stub, log = os.path.join(td, "fake_dcm2niix"), os.path.join(td, "private.log")
        _stub(stub)
        c = run(root, log, jobs=2, tool=stub)
        assert c == dict(converted=1, skipped=1, failed=1), c
        assert "941_S_1003" in open(log, encoding="utf-8").read()            # paths go to the private log only
        assert run(root, log, jobs=2, tool=stub) == dict(converted=0, skipped=2, failed=1)   # a rerun resumes
    print("selftest passed: conversion counts correct; paths only in the private log.")


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("root", nargs="?")
    ap.add_argument("--log")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--dcm2niix", default="dcm2niix")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args(argv)
    if a.selftest:
        selftest()
        return
    if not a.root or not a.log:
        ap.error("give the ADNI folder and --log <private log file>, or --selftest")
    try:
        c = run(a.root, a.log, a.jobs, a.dcm2niix)
    except SystemExit:
        raise
    except Exception as e:                                   # never echo the message: it may contain a path
        raise SystemExit(f"Stopped with an internal error of type {type(e).__name__}.") from None
    print(f"Folders converted: {c['converted']}; skipped (already converted): {c['skipped']}; failed: {c['failed']}.")
    if c["failed"]:
        print("Some folders failed. Do not share the log; tell A only the count, or the dcm2niix message with IDs "
              "and paths masked.")


if __name__ == "__main__":
    main()
