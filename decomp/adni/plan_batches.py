"""Split the IDA Advanced Image Search result list (CSV Download) into download batches of whole participants.

Run in the data zone, from a terminal (the CSV holds subject IDs and image IDs; it never leaves the data zone):

    $PY plan_batches.py <search_results.csv> --out <data zone>/plan [--size 25] [--share <share folder>]

For every participant it takes the earliest scan date that has a target diffusion series (ADNI4 Prisma «Axial MB DTI PA
(MSV21)» or Advanced Skyra XA50 «Axial MB Level 2 dMRI PA (MSV25)») and a FLAIR on the same date (GROUPING_RULE.md 2: one
session per participant, the earliest with a diffusion scan and a FLAIR; the shell check is left to orchestrate.py prepare,
which reads the sidecars). From that date it keeps the target series, its reverse phase-encoding partner (AP), the MPRAGE
and the FLAIR. Participants are ordered by subject ID and cut into batches of --size.

Written to --out (private): imageids_NNN.txt (the batch's image IDs, comma separated, to paste into the Image ID box of
Advanced Image Search), subjects_NNN.txt (the batch's subject IDs, one per line) and batches.json.
Printed (and written to --share as plan_batches_summary.md): counts only, 1 to 4 shown as <5, the CSV column names used,
and the protocol names of diffusion series that looked like targets but did not match exactly.
Replication sample of plan section 19 (opt-in, the default is unchanged): --families adni3 looks only for the ADNI3 «Axial MB DTI»
series, keeps the field maps of the chosen date, and --exclude-subjects drops the participants of the given subject lists before
batching; its summary goes to plan_batches_summary_adni3.md. The summary passes the
protocol summary's output check before it is shown.
"""
from __future__ import annotations

import argparse
import collections
import csv
import datetime
import json
import pathlib
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import protocol_summary as P  # noqa: E402

FAMILIES = {                                 # family: (main diffusion series, reverse phase-encoding series)
    "ADNI4 Prisma": ("Axial MB DTI PA (MSV21)", "Axial MB DTI AP (MSV21)"),
    "ADNI4 Advanced Skyra XA50": ("Axial MB Level 2 dMRI PA (MSV25)", "Axial MB Level 2 dMRI AP (MSV25)"),
}
# Replication sample of plan section 19 only (--families adni3): the ADNI3 advanced multi-shell series of the same TE and scheme
# family, which has no reverse phase-encoding series (ADNI3 Prisma records a «Field Mapping» instead; GROUPING_RULE.md 1).
# The name also occurs on other vendors; the processing stages keep only the scanner models of the plan from the sidecars.
EXTRA_FAMILIES = {"adni3": {"ADNI3 Axial MB DTI": ("Axial MB DTI", None)}}
COLUMNS = {                                  # role: accepted CSV header names (first found wins, case-insensitive)
    "image": ("Image Data ID", "Image ID", "ImageID", "Image Id", "IMAGEUID", "Image UID", "LONI Image ID"),
    "subject": ("Subject", "Subject ID", "SubjectID", "PTID", "Subject Id"),
    "date": ("Acq Date", "Study Date", "Acquisition Date", "Scan Date", "Date"),
    "description": ("Description", "Series Description", "Image Description", "SERIES_DESCRIPTION"),
    "type": ("Type", "Image Type"),
}
DATE_FORMATS = ("%m/%d/%Y", "%Y-%m-%d", "%m/%d/%y", "%Y/%m/%d", "%d-%b-%Y", "%Y%m%d")
K_CELL = 5


def norm(s: str) -> str:
    return re.sub(r"\s+", " ", (s or "").strip()).lower()


def parse_date(s: str):
    s = (s or "").strip().split(" ")[0]
    for f in DATE_FORMATS:
        try:
            return datetime.datetime.strptime(s, f).date()
        except ValueError:
            pass
    return None


def find_columns(header) -> dict:
    low = {norm(h): h for h in header}
    cols = {role: next((low[norm(c)] for c in cands if norm(c) in low), None) for role, cands in COLUMNS.items()}
    missing = [r for r in ("image", "subject", "date", "description") if not cols[r]]
    if missing:
        raise SystemExit("Stopped: the CSV lacks a column for " + ", ".join(missing) + ". Columns found: "
                         + ", ".join(header))
    return cols


def kind(desc: str, families=None, fieldmap: bool = False):
    """('main'|'rev', family) for the target series, ('t1'|'flair', None) for structural scans, ('fmap', None) for a field map when
    fieldmap is set, else None. families: the families to look for (FAMILIES when None)."""
    d = norm(desc)
    for fam, (main, rev) in (families or FAMILIES).items():
        if d == norm(main):
            return "main", fam
        if rev and d == norm(rev):
            return "rev", fam
    if fieldmap and re.search(r"field[ _-]?map", d):
        return "fmap", None
    if "flair" in d:
        return "flair", None
    if "mprage" in d or "mp-rage" in d:
        return "t1", None
    return None


def near_miss(desc: str, families=None) -> bool:
    d = norm(desc)
    if families:                             # replication families: a variant of a target name («Axial MB DTI NEW»), not a derived map
        return (kind(desc, families) is None and any(d.startswith(norm(main)) for main, _ in families.values())
                and not re.search(r"(_adc|_fa|_tracew|_tensor|_colfa|b0 (ap|pa))", d))
    return kind(desc) is None and bool(re.search(r"\b(dti|dmri)\b", d)) and bool(re.search(r"\b(pa|ap)\b", d))


def plan(rows, cols, size=25, families=None, fieldmap: bool = False, exclude=frozenset()):
    """exclude: subject IDs left out before batching (counted, never printed)."""
    by_subject = collections.defaultdict(list)
    counts = collections.Counter()
    misses = collections.Counter()
    for r in rows:
        counts["rows"] += 1
        if cols["type"] and norm(r.get(cols["type"], "")) not in ("", "original"):
            counts["rows not original"] += 1
            continue
        d = parse_date(r.get(cols["date"], ""))
        if d is None:
            counts["rows without a readable date"] += 1
            continue
        k = kind(r.get(cols["description"], ""), families, fieldmap)
        if k is None:
            if near_miss(r.get(cols["description"], ""), families):
                misses[r[cols["description"]].strip()] += 1
            continue
        by_subject[r[cols["subject"]].strip()].append((d, k, r[cols["image"]].strip()))
    chosen = {}
    fam_counts = collections.Counter()
    for subj, items in by_subject.items():
        if subj in exclude:
            if any(what == "main" for _, (what, _), _ in items):
                fam_counts["participants with a target diffusion series left out (listed in --exclude-subjects)"] += 1
            continue
        dates = sorted({d for d, (what, _), _ in items if what == "main"})
        if dates:
            fam_counts["participants with a target diffusion series"] += 1
        for d in dates:
            same = [(what, fam, iid) for dd, (what, fam), iid in items if dd == d]
            if not any(what == "flair" for what, _, _ in same):
                continue
            fam = next(f for what, f, _ in same if what == "main")
            keep = [(what, iid) for what, f, iid in same if (what in ("main", "rev") and f == fam)
                    or what in ("t1", "flair", "fmap")]
            chosen[subj] = dict(date=d.isoformat(), family=fam, images=keep)
            fam_counts[f"selected: {fam}"] += 1
            fam_counts[f"selected with reverse phase-encoding series: {fam}"] += any(w == "rev" for w, _ in keep)
            fam_counts[f"selected with MPRAGE: {fam}"] += any(w == "t1" for w, _ in keep)
            if fieldmap:
                fam_counts[f"selected with a field map: {fam}"] += any(w == "fmap" for w, _ in keep)
            break
        else:
            if dates:
                fam_counts["participants without a FLAIR on any target date"] += 1
    subjects = sorted(chosen)
    batches = [subjects[i:i + size] for i in range(0, len(subjects), size)]
    return chosen, batches, counts, fam_counts, misses


def cell(n: int) -> str:
    return f"<{K_CELL}" if 0 < n < K_CELL else f"{n:,}"


def summary(cols, chosen, batches, counts, fam_counts, misses, size) -> str:
    lines = ["# Download batches from the IDA search list (counts only)", "",
             f"Counts from 1 to {K_CELL - 1} are shown as <{K_CELL}. Batch size: {size} participants.", "",
             "Columns used: " + "; ".join(f"{role} = {name}" for role, name in cols.items() if name) + ".", "",
             "| item | count |", "|---|---|"]
    lines += [f"| {k} | {cell(v)} |" for k, v in sorted(counts.items())]
    lines += [f"| {k} | {cell(v)} |" for k, v in sorted(fam_counts.items())]
    lines += [f"| batches | {cell(len(batches))} |", ""]
    if batches:
        lines += ["| batch | participants | images |", "|---|---|---|"]
        for i, b in enumerate(batches, 1):
            lines.append(f"| {i:03d} | {cell(len(b))} | {cell(sum(len(chosen[s]['images']) for s in b))} |")
        lines.append("")
    lines += ["Diffusion series that look like targets but did not match a target name exactly: "
              + ("; ".join(f"{name} ({cell(n)})" for name, n in sorted(misses.items())) if misses else "none") + ".", ""]
    return "\n".join(lines) + "\n"


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv", help="CSV Download of the Advanced Image Search results")
    ap.add_argument("--out", required=True, help="private output folder in the data zone")
    ap.add_argument("--size", type=int, default=25, help="participants per batch")
    ap.add_argument("--share", help="share folder for plan_batches_summary.md")
    ap.add_argument("--families", choices=tuple(EXTRA_FAMILIES), help="the replication sample of plan section 19: look only for these "
                    "families (and keep field maps of the chosen date); default: the target families of the plan")
    ap.add_argument("--exclude-subjects", nargs="*", default=[], help="files with subject IDs (one per line) to leave out, e.g. the "
                    "subjects_*.txt of the original plan")
    a = ap.parse_args(argv)
    families = EXTRA_FAMILIES[a.families] if a.families else None
    exclude = set()
    for fn in a.exclude_subjects:
        exclude |= {ln.strip() for ln in open(fn, encoding="utf-8") if ln.strip()}
    with open(a.csv, newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        cols = find_columns(reader.fieldnames or [])
        chosen, batches, counts, fam_counts, misses = plan(reader, cols, a.size, families, bool(a.families), frozenset(exclude))
    out = pathlib.Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    tag = f"_{a.families}" if a.families else ""             # replication lists never share a file name with the original lists
    if a.families and any(out.glob(f"*{tag}_*.txt")) or (a.families and (out / f"batches{tag}.json").exists()):
        raise SystemExit(f"Stopped: the output folder already holds {a.families} batch files; nothing was written.")
    for i, b in enumerate(batches, 1):
        (out / f"imageids{tag}_{i:03d}.txt").write_text(",".join(iid for s in b for _, iid in chosen[s]["images"]) + "\n")
        (out / f"subjects{tag}_{i:03d}.txt").write_text("\n".join(b) + "\n")
    (out / f"batches{tag}.json").write_text(json.dumps({f"batch_{i:03d}": {s: chosen[s] for s in b}
                                                        for i, b in enumerate(batches, 1)}, indent=1))
    text = summary(cols, chosen, batches, counts, fam_counts, misses, a.size)
    bad = P.output_problems(text)
    if bad:
        print(f"Batch files written ({len(batches)} batches); summary withheld: it contains " + ", ".join(bad))
        return
    if a.share:
        pathlib.Path(a.share, f"plan_batches_summary_{a.families}.md" if a.families else "plan_batches_summary.md").write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
