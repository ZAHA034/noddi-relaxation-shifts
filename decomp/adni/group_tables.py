"""Group-level summary tables (masked) from the participant-level tables of roi_extract.py and dx_match.py.

Run in the data zone; the statistics themselves belong to the analysis plan. This module only turns the participant-level
table (results/_analysis/roi_values.csv, optionally dx_match.csv) into the tables that may leave the zone: per scanner
group, and per diagnosis inside a group, the number of participants, the mean and SD of the within-participant contrast
(WMH minus NAWM) of each map, and the number of participants whose contrast has the sign the model predicts (a count).
Cells of 1 to 4 participants read <5, and so do the means and SDs of a cell with fewer than 5 participants. The text goes
through the output check (protocol_summary.output_problems and the key check); otherwise nothing is written.
THIS STAGE READS NODDI VALUES: it refuses to run before the analysis plan is frozen (pipeline.plan_frozen()).

MD is shown in units of 10^-3 mm^2/s, values with four significant figures, so that no number of six or more digits appears.

    python group_tables.py <results folder> --out <share folder>/roi_group_summary.md [--min-cell 5]
"""
from __future__ import annotations

import argparse
import csv
import math
import pathlib
import statistics
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import adni_common as C  # noqa: E402

MAPS = ("NDI", "ODI", "FWF", "FA", "MD")
DX = {"1": "CN", "2": "MCI", "3": "Dementia"}
PREDICTED_SIGN = {"NDI": -1, "ODI": +1, "FWF": +1, "FA": -1, "MD": +1}     # placeholder: the plan fixes the predicted directions
SCALE = {"MD": 1000.0}


def _f(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def read_table(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def contrast(row, m):
    a, b = _f(row.get(f"WMH_{m}")), _f(row.get(f"NAWM_{m}"))
    return None if a is None or b is None else (a - b) * SCALE.get(m, 1.0)


def cell_stats(rows, k: int) -> list:
    """One table row of cells: n, then per map mean ± SD of the contrast and the count with the predicted sign."""
    n = len(rows)
    out = [C.cell(n, k)]
    for m in MAPS:
        v = [c for c in (contrast(r, m) for r in rows) if c is not None]
        if len(v) < k:
            out += ["<5", "<5"]
            continue
        sd = statistics.stdev(v) if len(v) > 1 else 0.0
        pos = sum(1 for c in v if c * PREDICTED_SIGN[m] > 0)
        out += [f"{statistics.mean(v):.4g} ± {sd:.4g}", C.cell(pos, k)]
    return out


def tables(rows, dx_rows, k: int = C.K_MIN) -> str:
    ok = [r for r in rows if r.get("status") == "ok"]
    dx = {r["key"]: r for r in dx_rows} if dx_rows else {}
    groups = sorted({r["group"] for r in rows if r.get("group")}, key=lambda g: int(g[1:]))
    why = {}
    for r in rows:
        if r.get("status") != "ok":
            why[r.get("status")] = why.get(r.get("status"), 0) + 1
    left_out = "; ".join(f"{s}: {C.cell(n, k)}" for s, n in sorted(why.items()))
    head = ["participants with both ROIs"] + [x for m in MAPS for x in (f"{m} WMH - NAWM (mean ± SD)", f"{m} predicted sign")]
    out = ["# WMH versus NAWM: group-level contrast", "",
           f"Made by group_tables.py, sha256 starts {C.script_id(__file__)}. Cells of 1 to 4 participants read <5. MD in 10^-3 "
           "mm^2/s. 'Predicted sign' counts participants whose contrast has the sign that is set as predicted in the code "
           "(placeholder: " + ", ".join(f"{m} {'+' if s > 0 else '-'}" for m, s in PREDICTED_SIGN.items()) + ").", "",
           f"Sessions in the table: {C.cell(len(rows), k)}; usable (both ROIs, registration QC passed): {C.cell(len(ok), k)}.", "",
           "Left out, by reason: " + (left_out or "none") + ".", ""]
    out += ["## Per scanner group", "", "| group | " + " | ".join(head) + " |", "|" + "---|" * (len(head) + 1)]
    for g in groups:
        out.append(f"| {g} | " + " | ".join(cell_stats([r for r in ok if r["group"] == g], k)) + " |")
    if dx:
        out += ["", "## Per scanner group and diagnosis", "",
                "| group | diagnosis | " + " | ".join(head) + " |", "|" + "---|" * (len(head) + 2)]
        for g in groups:
            for code, name in DX.items():
                sel = [r for r in ok if r["group"] == g and dx.get(r["key"], {}).get("diagnosis") == code]
                out.append(f"| {g} | {name} | " + " | ".join(cell_stats(sel, k)) + " |")
            none = [r for r in ok if r["group"] == g and not dx.get(r["key"], {}).get("diagnosis")]
            out.append(f"| {g} | no diagnosis | " + " | ".join([C.cell(len(none), k)] + ["-"] * (len(head) - 1)) + " |")
    return "\n".join(out) + "\n"


def run(results, out, k: int = C.K_MIN, check_freeze: bool = True) -> dict:
    if check_freeze:
        C.require_frozen(results)
    a = pathlib.Path(results) / "_analysis"
    rows = read_table(a / "roi_values.csv")
    dx_rows = read_table(a / "dx_match.csv") if (a / "dx_match.csv").exists() else []
    text = tables(rows, dx_rows, k)
    C.write_group_report(text, out, results, keys=[r["key"] for r in rows])
    return dict(sessions=len(rows))


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results")
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-cell", type=int, default=C.K_MIN)
    a = ap.parse_args(argv)
    C.require_frozen(a.results)
    try:
        info = run(a.results, a.out, a.min_cell)
    except SystemExit:
        raise
    except Exception as e:                                   # never echo the message: it may contain a path or a value
        raise SystemExit(f"Stopped with an internal error of type {type(e).__name__}; nothing was written.") from None
    print(f"Group tables written. sessions {info['sessions']}.")


if __name__ == "__main__":
    main()
