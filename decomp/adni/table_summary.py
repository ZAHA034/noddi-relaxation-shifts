"""ADNI study tables: structure and group counts only, never a row.

Run on the computer that holds the ADNI tables (the CSV files and gradient-table zips downloaded from IDA). For each
CSV it prints the file name, the number of rows and columns, the column names, and the number of distinct RID values.
Category counts are printed only for a fixed list of coded columns (study phase, diagnosis, visit code), with counts
from 1 to 4 shown as <5. For the data dictionary it prints the definition of a fixed list of fields. For each zip it
prints member names, their size in rows and columns, and the distinct values of one-row or one-column numeric files
(b-values), rounded to 50. Before writing, the report is checked for the form of a subject ID, an image ID, a date,
a long number or a path; if any appears, nothing is written and the run stops.

    python3 table_summary.py <tables folder> --out table_summary.md [--min-cell 5]
    python3 table_summary.py --selftest

Python 3.8 or later, standard library only. Needs protocol_summary.py in the same folder (for the output check).
"""
from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import io
import os
import re
import sys
import tempfile
import zipfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from protocol_summary import output_problems  # noqa: E402

CATEGORY_COLUMNS = ("PHASE", "COLPROT", "ORIGPROT", "DIAGNOSIS", "DXCHANGE", "DXCURREN", "VISCODE2")
CROSS_BY = ("PHASE", "COLPROT")                    # first of these present is crossed with DIAGNOSIS
DICT_FIELDS = (("DXSUM", "DIAGNOSIS"), ("DXSUM", "DXCHANGE"), ("DXSUM", "DXCURREN"), ("DXSUM", "VISCODE2"),
               ("DXSUM", "EXAMDATE"), ("UCD_WMH", "VISCODE2"), ("PTDEMOG", "PTGENDER"), ("PTDEMOG", "PTDOBYY"))
CODE_OK = re.compile(r"^[A-Za-z0-9 ._+\-]{1,24}$")
NAME_OK = re.compile(r"^[A-Za-z0-9 ._+()/\-]{1,120}$")
TEXT_OK = re.compile(r"^[A-Za-z0-9 ._+()/\-=;:,'%<>|]{1,240}$")
TOP_VALUES = 20


def script_id() -> str:
    """sha256 of this file in groups of four, so that no group can look like a long number or a date."""
    h = hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest()[:16]
    return "-".join(h[i:i + 4] for i in range(0, 16, 4))


def cell(n: int, k: int) -> str:
    return f"<{k}" if 0 < n < k else f"{n:,}"


def name(v: str) -> str:
    """File, member and column names; a name that looks like a date, an ID or a path is withheld."""
    return v if NAME_OK.match(v) and not output_problems(v) else "[withheld]"


def code(v: str) -> str:
    v = v.strip()
    if v == "":
        return "(empty)"
    return v if CODE_OK.match(v) else "[withheld]"


def text(v: str) -> str:
    v = " ".join(v.split())
    return v if TEXT_OK.match(v) and not output_problems(v) else "[withheld]"


def read_csv(path: str):
    with open(path, encoding="utf-8-sig", errors="replace", newline="") as fh:
        rows = list(csv.reader(fh))
    return (rows[0], rows[1:]) if rows else ([], [])


def col(header, wanted):
    up = [h.strip().upper() for h in header]
    return up.index(wanted) if wanted in up else None


def summarize_csv(rel: str, header, rows, k: int) -> list:
    out = [f"## {name(rel)}", "", f"Rows: {len(rows):,}; columns: {len(header):,}.", "",
           "Columns: " + ", ".join(name(h.strip()) for h in header), ""]
    i_rid = col(header, "RID")
    if i_rid is not None:
        out += [f"Distinct RID: {len({r[i_rid] for r in rows if len(r) > i_rid and r[i_rid].strip()}):,}.", ""]
    for c in CATEGORY_COLUMNS:
        i = col(header, c)
        if i is None:
            continue
        cnt = collections.Counter(code(r[i]) if len(r) > i else "(missing)" for r in rows)
        top = cnt.most_common(TOP_VALUES)
        rest = sum(cnt.values()) - sum(n for _, n in top)
        out += [f"{c}: " + "; ".join(f"{v} {cell(n, k)}" for v, n in sorted(top))
                + (f"; other values {cell(rest, k)}" if rest else ""), ""]
    i_dx = col(header, "DIAGNOSIS")
    by = next((c for c in CROSS_BY if col(header, c) is not None), None)
    if i_dx is not None and by is not None:
        i_by = col(header, by)
        ct = collections.Counter((code(r[i_by]), code(r[i_dx])) for r in rows if len(r) > max(i_by, i_dx))
        dxs = sorted({d for _, d in ct})
        out += [f"| {by} | " + " | ".join(f"DIAGNOSIS {d}" for d in dxs) + " |", "|---|" + "---|" * len(dxs)]
        for p in sorted({p for p, _ in ct}):
            out.append(f"| {p} | " + " | ".join(cell(ct[(p, d)], k) for d in dxs) + " |")
        out.append("")
    return out


def summarize_dictionary(rel: str, header, rows) -> list:
    i_t, i_f = col(header, "TBLNAME"), col(header, "FLDNAME")
    if i_t is None or i_f is None:
        return []
    keep = {c for c in ("TEXT", "CODE", "TYPE", "UNITS") if col(header, c) is not None}
    out = [f"### Data dictionary entries ({name(rel)})", ""]
    for tbl, fld in DICT_FIELDS:
        hits = [r for r in rows if len(r) > max(i_t, i_f) and r[i_t].strip().upper() == tbl
                and r[i_f].strip().upper() == fld]
        if not hits:
            out.append(f"- {tbl}.{fld}: not in dictionary")
            continue
        r = hits[0]
        parts = [f"{c} = {text(r[col(header, c)])}" for c in ("TYPE", "UNITS", "TEXT", "CODE")
                 if c in keep and len(r) > col(header, c) and r[col(header, c)].strip()]
        out.append(f"- {tbl}.{fld} ({len(hits)} entries): " + "; ".join(parts))
    return out + [""]


def summarize_zip(rel: str, path: str) -> list:
    out = [f"## {name(rel)} (zip)", "", "| member | rows | columns | distinct values (rounded to 50) |", "|---|---|---|---|"]
    with zipfile.ZipFile(path) as z:
        for m in sorted(z.namelist()):
            if m.endswith("/"):
                continue
            raw = z.read(m)
            try:
                lines = [ln.split() for ln in io.StringIO(raw.decode("utf-8", errors="replace")).read().splitlines()
                         if ln.strip()]
            except Exception:                                   # noqa: BLE001 — a binary member is only named
                lines = []
            ncol = max((len(ln) for ln in lines), default=0)
            vals = ""
            if lines and (len(lines) == 1 or ncol == 1):
                try:
                    nums = [float(x) for ln in lines for x in ln]
                    vals = ", ".join(f"{int(v):,}" for v in sorted({round(x / 50.0) * 50 for x in nums}))
                except ValueError:
                    vals = "(not numeric)"
            out.append(f"| {name(m)} | {len(lines):,} | {ncol:,} | {vals} |")
    return out + [""]


def run(root: str, k: int = 5) -> str:
    root = os.path.abspath(root)
    lines = ["# ADNI tables: structure and group counts (no rows)", "",
             f"Script table_summary.py, sha256 starts {script_id()}. Counts from 1 to {k - 1} are shown as <{k}. "
             "Only column names, counts and the coded columns " + ", ".join(CATEGORY_COLUMNS) + " are summarized.", ""]
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames.sort()
        for fn in sorted(filenames):
            p = os.path.join(dirpath, fn)
            rel = os.path.relpath(p, root).replace(os.sep, "/")
            if fn.lower().endswith(".csv"):
                header, rows = read_csv(p)
                lines += summarize_csv(rel, header, rows, k)
                if fn.upper().startswith("DATADIC"):
                    lines += summarize_dictionary(rel, header, rows)
            elif fn.lower().endswith(".zip"):
                lines += summarize_zip(rel, p)
            elif not fn.startswith("."):
                lines += [f"## {name(rel)}", "", "Not read (not a CSV or zip).", ""]
    rep = "\n".join(lines) + "\n"
    bad = output_problems(rep)
    if bad:
        raise SystemExit(f"Stopped: the report would contain the form of a {', '.join(bad)}; nothing was written.")
    return rep


def make_synthetic(root: str) -> None:
    """Fake tables with fake IDs and dates in the rows; none of those may reach the report."""
    os.makedirs(os.path.join(root, "Diagnostic_Summary"))
    os.makedirs(os.path.join(root, "Gradient"))
    with open(os.path.join(root, "Diagnostic_Summary", "DXSUM_25Nov2026.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["PHASE", "PTID", "RID", "VISCODE", "VISCODE2", "EXAMDATE", "DIAGNOSIS", "DXNOTES"])
        for i in range(40):
            w.writerow(["ADNI3" if i < 30 else "ADNI4", f"{100 + i % 9:03d}_S_{6000 + i:04d}", 6000 + i,
                        "init" if i % 2 else "y1", "bl" if i % 2 else "m12", f"2021-0{1 + i % 9}-1{i % 9}",
                        1 + i % 3 if i < 38 else "", f"seen by Dr X on 2021-03-0{1 + i % 9}"])
    with open(os.path.join(root, "DATADIC_25Nov2026.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["PHASE", "TBLNAME", "FLDNAME", "TYPE", "TEXT", "CODE"])
        w.writerow(["ADNI3", "DXSUM", "DIAGNOSIS", "N", "Specify diagnostic category", "1=CN; 2=MCI; 3=Dementia"])
        w.writerow(["ADNI3", "DXSUM", "EXAMDATE", "D", "Examination Date", ""])
    with zipfile.ZipFile(os.path.join(root, "Gradient", "ADNI3_diffusion_gradients_Siemens.zip"), "w") as z:
        z.writestr("Prisma_126dir.bval", " ".join(["0"] * 13 + ["500"] * 6 + ["1000"] * 48 + ["2005"] * 60))
        z.writestr("Prisma_126dir.bvec", "\n".join(" ".join(["0.1"] * 127) for _ in range(3)))


def selftest() -> None:
    with tempfile.TemporaryDirectory() as td:
        make_synthetic(td)
        rep = run(td)
        assert not output_problems(rep)
        assert "## Diagnostic_Summary/DXSUM_25Nov2026.csv" in rep and "Distinct RID: 40." in rep
        assert "| ADNI3 | 0 | 10 | 10 | 10 |" in rep and "| ADNI4 | <5 | <5 | <5 | <5 |" in rep
        assert "seen by Dr X" not in rep and "6001" not in rep
        assert "DXSUM.DIAGNOSIS (1 entries): TYPE = N; TEXT = Specify diagnostic category; CODE = 1=CN; 2=MCI; 3=Dementia" in rep
        assert "| Prisma_126dir.bval | 1 | 127 | 0, 500, 1,000, 2,000 |" in rep
    print("selftest passed: synthetic tables summarized with no ID, date or row in the report.")


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("root", nargs="?")
    ap.add_argument("--out")
    ap.add_argument("--min-cell", type=int, default=5)
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args(argv)
    if a.selftest:
        selftest()
        return
    if not a.root:
        ap.error("give the folder that holds the ADNI tables, or --selftest")
    try:
        rep = run(a.root, a.min_cell)
    except SystemExit:
        raise
    except Exception as e:                                   # never echo the message: it may contain a path or a value
        raise SystemExit(f"Stopped with an internal error of type {type(e).__name__}; nothing was written.") from None
    if a.out:
        with open(a.out, "w", encoding="utf-8") as fh:
            fh.write(rep)
        print("Summary written.")
    else:
        sys.stdout.write(rep)


if __name__ == "__main__":
    main()
