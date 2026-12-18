"""Compare two processing runs of the same ADNI sessions (for example the Mac eddy_cpu pilot and the server eddy_cuda pilot).
Group level only.

Run it where both result trees are (the data zone), from a terminal:

    $PY compare_runs.py --a <results of run A> --b <results of run B> --out <share folder>/compare_runs.md

Sessions are matched by their folder key (a hash of participant and scan date, the same on every machine). For each matched
session it computes

- the Dice overlap of the two brain masks;
- inside the intersection of the two masks: the median of FA, MD, NDI, ODI and FWF in each run, and the voxelwise Pearson r of
  each map between the runs;
- inside white matter (FA of run A above pipeline.WM_FA, inside both masks): the median of NDI, ODI and FWF in each run.

The tolerances below are fixed in this file before any comparison is run. The report gives session counts (1 to 4 shown as <5),
for each quantity whether every matched session met its tolerance and the smallest fixed band that holds the largest difference,
and one overall line. No per-session value, key or path is printed, and the report passes the same output check as the protocol
summary before it is written.
"""
from __future__ import annotations

import argparse
import hashlib
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pipeline as PL  # noqa: E402
import protocol_summary as P  # noqa: E402

MAPS = ("FA", "MD", "NDI", "ODI", "FWF")
WM_MAPS = ("NDI", "ODI", "FWF")
# Fixed 2026-11-26, before any comparison. Both runs use the same options and AMICO 2.1.1; they differ in the eddy build
# (eddy_cpu or eddy_cuda), the FSL patch release (6.0.7.24 or 6.0.7.23) and the processor. These bounds are a judgement: well
# inside what two runs of the same pipeline should give, so a failure points to a processing difference worth finding.
TOL_DICE = 0.95                 # mask Dice >= this
TOL_R = 0.95                    # voxelwise Pearson r >= this, every map
TOL_MEDIAN = 0.01               # absolute median difference <= this: FA, NDI, ODI, FWF, white-matter NDI/ODI/FWF (all unitless 0-1)
TOL_MD_REL = 0.02               # absolute MD median difference divided by the MD median of run A <= this
BANDS = (0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2)
K_CELL = 5


def cell(n: int) -> str:
    return f"<{K_CELL}" if 0 < n < K_CELL else f"{n:,}"


def band(x: float) -> str:
    for b in BANDS:
        if x < b:
            return f"< {b:g}"
    return f">= {BANDS[-1]:g}"


def script_id() -> str:
    h = hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest()[:16]
    return "-".join(h[i:i + 4] for i in range(0, 16, 4))


def sessions(root: pathlib.Path) -> set:
    return {d.name for d in root.iterdir() if d.is_dir() and (d / "mask.nii.gz").exists()} if root.is_dir() else set()


def compare_one(a: pathlib.Path, b: pathlib.Path) -> dict:
    """Differences for one session. Keys: quantity name -> (difference to put in a band, within tolerance)."""
    import nibabel as nib
    import numpy as np
    load = lambda d, n: np.asarray(nib.load(str(d / f"{n}.nii.gz")).dataobj, dtype=np.float64)  # noqa: E731
    ma, mb = load(a, "mask") > 0, load(b, "mask") > 0
    if ma.shape != mb.shape:
        raise ValueError("grids differ")
    both = ma & mb
    if not both.any():
        raise ValueError("masks do not overlap")
    dice = 2 * both.sum() / (ma.sum() + mb.sum())
    out = {"mask: 1 - Dice": (1 - dice, dice >= TOL_DICE)}
    fa_a = load(a, "FA")
    wm = both & (fa_a > PL.WM_FA)
    for n in MAPS:
        va, vb = (fa_a if n == "FA" else load(a, n))[both], load(b, n)[both]
        if not (np.isfinite(va).all() and np.isfinite(vb).all()):
            raise ValueError(f"{n} not finite")
        r = float(np.corrcoef(va, vb)[0, 1]) if va.std() > 0 and vb.std() > 0 else float("nan")
        out[f"{n}: 1 - voxelwise r"] = (1 - r if r == r else 1.0, r == r and r >= TOL_R)
        d = abs(float(np.median(va)) - float(np.median(vb)))
        if n == "MD":
            rel = d / abs(float(np.median(va))) if np.median(va) != 0 else float("inf")
            out["MD: relative median difference"] = (rel, rel <= TOL_MD_REL)
        else:
            out[f"{n}: absolute median difference"] = (d, d <= TOL_MEDIAN)
        if n in WM_MAPS:
            if wm.any():
                dw = abs(float(np.median(load(a, n)[wm])) - float(np.median(load(b, n)[wm])))
                out[f"white-matter {n}: absolute median difference"] = (dw, dw <= TOL_MEDIAN)
            else:
                out[f"white-matter {n}: absolute median difference"] = (1.0, False)
    return out


TOLERANCE_TEXT = {"mask: 1 - Dice": f"Dice >= {TOL_DICE:g}", "MD: relative median difference": f"<= {TOL_MD_REL:g}"}


def tolerance_text(q: str) -> str:
    if q in TOLERANCE_TEXT:
        return TOLERANCE_TEXT[q]
    return f"r >= {TOL_R:g}" if "voxelwise r" in q else f"<= {TOL_MEDIAN:g}"


def report(root_a, root_b) -> str:
    root_a, root_b = pathlib.Path(root_a), pathlib.Path(root_b)
    sa, sb = sessions(root_a), sessions(root_b)
    matched = sorted(sa & sb)
    results, unreadable = [], 0
    for k in matched:
        try:
            results.append(compare_one(root_a / k, root_b / k))
        except (OSError, ValueError, KeyError):
            unreadable += 1
    lines = ["# Run comparison (group level only)", "",
             f"Script compare_runs.py, sha256 starts {script_id()}. Counts from 1 to {K_CELL - 1} are shown as <{K_CELL}.", "",
             f"Sessions in run A: {cell(len(sa))}; in run B: {cell(len(sb))}; matched: {cell(len(matched))}; "
             f"only in A: {cell(len(sa - sb))}; only in B: {cell(len(sb - sa))}; matched but unreadable: {cell(unreadable)}.", "",
             "Tolerances were fixed in the script before the comparison was run.", "",
             "| quantity | tolerance | every compared session within | largest difference |", "|---|---|---|---|"]
    quantities = list(results[0]) if results else []
    all_ok = bool(results) and unreadable == 0
    for q in quantities:
        diffs = [res[q][0] for res in results]
        ok = all(res[q][1] for res in results)
        all_ok &= ok
        lines.append(f"| {q} | {tolerance_text(q)} | {'yes' if ok else 'no'} | {band(max(diffs))} |")
    if not results:
        lines.append("| (no matched session could be compared) | | no | |")
    lines += ["", f"All matched sessions within every tolerance: {'yes' if all_ok else 'no'}.", ""]
    return "\n".join(lines) + "\n"


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--a", required=True, help="results folder of run A (one sub-folder per session key)")
    ap.add_argument("--b", required=True, help="results folder of run B")
    ap.add_argument("--out", required=True, help="report file (in the share folder)")
    a = ap.parse_args(argv)
    text = report(a.a, a.b)
    bad = P.output_problems(text)
    if bad:
        raise SystemExit("report not written: it contains " + ", ".join(bad))
    pathlib.Path(a.out).write_text(text)
    print(next(ln for ln in text.splitlines() if ln.startswith("All matched")))


if __name__ == "__main__":
    main()
