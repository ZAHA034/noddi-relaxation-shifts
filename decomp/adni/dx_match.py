"""Diagnosis matching under GROUPING_RULE.md section 5 (fixed before any diagnosis value was seen).

Run in the data zone. Inputs: the results folder, the staging record manifests/keymap.json (key -> participant, session
date; private), the DXSUM table that the author downloaded (CSV path), and optionally the IDA search CSV that holds the
visit of each image (column «Visit», «Visit Code» or «VISCODE»).

For each key (one participant, the session chosen at staging) one diagnosis is matched:
  1. DXSUM rows of the same RID whose VISCODE2 equals the image's visit code; several -> the one with EXAMDATE nearest to
     the scan date (tie: the earlier).
  2. Otherwise the DXSUM rows of the same RID with EXAMDATE within +-90 days (DX_WINDOW_DAYS) of the scan date; the nearest
     (tie: the earlier).
  3. Otherwise no diagnosis: the participant is kept for the within-participant contrast and left out of group comparisons.
Only DIAGNOSIS codes 1 (CN), 2 (MCI) and 3 (dementia) count. A row with a blank or another value is treated as absent, and
no other row is skipped because of it. Without a visit column in the search CSV, step 1 cannot be applied and every
participant goes through step 2; the report says so.

Participant-level output: <results>/_analysis/dx_match.csv (key, group label, diagnosis, route, |days|); inside the data
zone only. Terminal and share report: group-level counts, 1 to 4 shown as <5, output check as in protocol_summary. This
stage reads no NODDI value, so it may run before the plan is frozen; the analysis that uses the diagnoses waits for it.

    python dx_match.py <results folder> --keymap <ADNI_run>/manifests/keymap.json --dxsum <DXSUM csv> \\
        [--search-csv <IDA search csv>] --out <share folder>/dx_match_summary.md
    python dx_match.py --selftest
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
import tempfile

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import adni_common as C  # noqa: E402
import adni_tier as T  # noqa: E402

DX_WINDOW_DAYS = 90                      # GROUPING_RULE.md, «진단 짝짓기 고정 값»
DX_CODES = {1: "CN", 2: "MCI", 3: "Dementia"}
DATE_FORMATS = ("%Y-%m-%d", "%m/%d/%Y", "%Y/%m/%d", "%m/%d/%y", "%d-%b-%Y", "%Y%m%d")
VISIT_COLS = ("visit", "visit code", "viscode", "viscode2")
SUBJECT_COLS = ("subject", "subject id", "ptid")
DATE_COLS = ("acq date", "study date", "acquisition date", "scan date", "date")
OUT_NAME = "dx_match.csv"


def parse_date(s):
    s = (s or "").strip().split(" ")[0].split("T")[0]
    for f in DATE_FORMATS:
        try:
            return datetime.datetime.strptime(s, f).date()
        except ValueError:
            pass
    return None


def rid_of(ptid: str):
    m = re.fullmatch(r"\d{3}_S_(\d{4,5})", (ptid or "").strip())
    return int(m.group(1)) if m else None


def _col(header, names):
    low = {re.sub(r"\s+", " ", h.strip().lower()): h for h in header}
    return next((low[n] for n in names if n in low), None)


def read_dxsum(path):
    """rid -> list of (viscode2 lower, exam date, diagnosis 1/2/3). Rows with a blank or other diagnosis are not kept."""
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rd = csv.DictReader(fh)
        h = rd.fieldnames or []
        miss = [c for c in ("RID", "VISCODE2", "EXAMDATE", "DIAGNOSIS") if c not in h]
        if miss:
            raise SystemExit("Stopped: the DXSUM table lacks the column(s) " + ", ".join(miss) + ".")
        out, dropped = collections.defaultdict(list), collections.Counter()
        for r in rd:
            try:
                rid, dx = int(float(r["RID"])), int(float(r["DIAGNOSIS"]))
            except (TypeError, ValueError):
                dropped["blank or non-numeric RID or DIAGNOSIS"] += 1
                continue
            d = parse_date(r["EXAMDATE"])
            if dx not in DX_CODES or d is None:
                dropped["diagnosis not 1/2/3 or no usable date"] += 1
                continue
            out[rid].append(((r["VISCODE2"] or "").strip().lower(), d, dx))
    return out, dropped


SEX_COLS = ("ptgender", "sex", "gender")
DOB_Y_COLS, DOB_M_COLS, DOB_COLS = ("ptdobyy", "dob year", "birth year"), ("ptdobmm", "dob month", "birth month"), ("ptdob", "dob")
RID_COLS = ("rid",)


def read_demog(path):
    """rid -> (sex 0 male / 1 female, birth year, birth month) from the demographics table (PTDEMOG). The column names are
    aliases (PTGENDER 1 / 2 or Male / Female; PTDOBYY + PTDOBMM, or one PTDOB column «MM/YYYY» or «YYYY-MM...»); the author checks
    them against the header line. Stops with the missing names when nothing fits."""
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rd = csv.DictReader(fh)
        h = rd.fieldnames or []
        c_rid, c_sex = _col(h, RID_COLS), _col(h, SEX_COLS)
        c_y, c_m, c_d = _col(h, DOB_Y_COLS), _col(h, DOB_M_COLS), _col(h, DOB_COLS)
        if not (c_rid and c_sex and ((c_y and c_m) or c_d)):
            raise SystemExit("Stopped: the demographics table lacks RID, a sex column (PTGENDER) or birth year and month "
                             "(PTDOBYY and PTDOBMM, or PTDOB).")
        out = {}
        for r in rd:
            try:
                rid = int(float(r[c_rid]))
                sv = (r[c_sex] or "").strip().lower()
                sex = 0 if sv in ("1", "m", "male") else 1 if sv in ("2", "f", "female") else None
                if c_y and c_m:
                    y, m = int(float(r[c_y])), int(float(r[c_m]))
                else:
                    t = re.split(r"[/-]", (r[c_d] or "").strip().split(" ")[0])
                    y, m = (int(t[1]), int(t[0])) if len(t[0]) <= 2 else (int(t[0]), int(t[1]))
                if sex is None or not (1850 < y < 2100 and 1 <= m <= 12):
                    continue
            except (TypeError, ValueError, IndexError):
                continue
            out.setdefault(rid, (sex, y, m))
    return out


def covariates(keymap, keys, demog) -> dict:
    """key -> (age in years at the scan date, sex, centre = first three digits of the participant ID). Missing -> ''."""
    km = C.read_json(keymap) or {}
    out = {}
    for k in keys:
        e = km.get(k) or {}
        ptid, d = e.get("subject") or "", parse_date(e.get("date"))
        rid = rid_of(ptid)
        centre = ptid.split("_")[0] if re.fullmatch(r"\d{3}_S_\d{4,5}", ptid.strip()) else ""
        dm = demog.get(rid) if demog else None
        age = round((d - datetime.date(dm[1], dm[2], 15)).days / 365.25, 3) if dm and d else ""
        out[k] = (age, dm[0] if dm else "", centre)
    return out


def read_visits(path):
    """(rid, scan date) -> visit code, from the IDA search CSV; {} when the file has no visit column."""
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rd = csv.DictReader(fh)
        h = rd.fieldnames or []
        cv, cs, cd = _col(h, VISIT_COLS), _col(h, SUBJECT_COLS), _col(h, DATE_COLS)
        if not (cv and cs and cd):
            return {}
        out = {}
        for r in rd:
            rid, d = rid_of(r[cs]), parse_date(r[cd])
            if rid is not None and d is not None and (r[cv] or "").strip():
                out[(rid, d)] = r[cv].strip().lower()
    return out


def match_one(rows, scan_date, visit=None):
    """(diagnosis or None, route 1/2/None, |days| or None) for one participant's DXSUM rows."""
    if visit:
        same = [x for x in rows if x[0] == visit]
        if same:
            best = min(same, key=lambda x: (abs((x[1] - scan_date).days), x[1]))
            return best[2], 1, abs((best[1] - scan_date).days)
    near = [x for x in rows if abs((x[1] - scan_date).days) <= DX_WINDOW_DAYS]
    if near:
        best = min(near, key=lambda x: (abs((x[1] - scan_date).days), x[1]))
        return best[2], 2, abs((best[1] - scan_date).days)
    return None, None, None


def match_all(results, keymap, dxsum, visits=None) -> list:
    recs, _ = T.load_records(results)
    groups = T.assign_groups(recs)["label"]
    km = C.read_json(keymap)
    if not isinstance(km, dict):
        raise SystemExit("Stopped: the staging record (keymap.json) is not readable.")
    table = []
    for key in sorted(groups):
        e = km.get(key)
        rid, d = (rid_of(e.get("subject")), parse_date(e.get("date"))) if e else (None, None)
        if rid is None or d is None:
            table.append((key, groups[key], "", "", "", "no key record"))
            continue
        dx, route, days = match_one(dxsum.get(rid, []), d, (visits or {}).get((rid, d)))
        table.append((key, groups[key], dx if dx else "", route if route else "", days if days is not None else "",
                      "" if dx else "no diagnosis"))
    return table


def write_participant_table(results, table, cov=None) -> pathlib.Path:
    d = C.inside_zone(pathlib.Path(results) / "_analysis", results)
    d.mkdir(parents=True, exist_ok=True)
    p = d / OUT_NAME
    tmp = p.with_name(p.name + ".tmp")
    with open(tmp, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["key", "group", "diagnosis", "route", "abs_days", "note", "age", "sex", "centre"])
        w.writerows(tuple(r) + tuple((cov or {}).get(r[0], ("", "", ""))) for r in table)
    tmp.replace(p)
    return p


def report(table, groups, dropped, have_visits, k: int = C.K_MIN) -> str:
    by = collections.defaultdict(list)
    for r in table:
        by[r[1]].append(r)
    out = ["# ADNI diagnosis matching (GROUPING_RULE.md section 5)", "",
           f"Made by dx_match.py, sha256 starts {C.script_id(__file__)}. Window {DX_WINDOW_DAYS} days; diagnosis codes 1, 2, 3 "
           "only; cells of 1 to 4 participants read <5.", "",
           "Visit codes of the images: " + ("read from the search table, so step 1 (same visit code) was applied."
                                            if have_visits else "not available, so every participant went through step 2 "
                                            "(nearest examination within the window)."), "",
           "DXSUM rows not used: " + ("; ".join(f"{n}: {C.cell(c, k)}" for n, c in sorted(dropped.items())) or "none") + ".", "",
           "| group | TE (ms) | participants | step 1 | step 2 | no diagnosis | CN | MCI | dementia |",
           "|---|---|---|---|---|---|---|---|---|"]
    tot = collections.Counter()
    for g in groups:
        rows = by.get(g["label"], [])
        c = collections.Counter(r[3] for r in rows)
        d = collections.Counter(r[2] for r in rows)
        vals = (len(rows), c[1], c[2], len(rows) - c[1] - c[2], d[1], d[2], d[3])
        out.append(f"| {g['label']} | {g['te']:g} | " + " | ".join(C.cell(v, k) for v in vals) + " |")
        tot.update(dict(zip("n s1 s2 none cn mci dem".split(), vals)))
    out += ["", f"All groups: participants {C.cell(tot['n'], k)}; step 1 {C.cell(tot['s1'], k)}; step 2 {C.cell(tot['s2'], k)}; "
            f"no diagnosis {C.cell(tot['none'], k)}.", ""]
    return "\n".join(out)


def run(results, keymap, dxsum_path, out, search_csv=None, k: int = C.K_MIN, ptdemog=None) -> dict:
    recs, _ = T.load_records(results)
    assigned = T.assign_groups(recs)
    dxsum, dropped = read_dxsum(dxsum_path)
    visits = read_visits(search_csv) if search_csv else {}
    table = match_all(results, keymap, dxsum, visits)
    cov = covariates(keymap, [r[0] for r in table], read_demog(ptdemog)) if ptdemog else None
    write_participant_table(results, table, cov)
    text = report(table, assigned["groups"], dropped, bool(visits), k)
    C.write_group_report(text, out, results, keys=[r[0] for r in table])
    n_dx = sum(1 for r in table if r[2] != "")
    return dict(participants=len(table), with_diagnosis=n_dx)


# ---------------------------------------------------------------- synthetic data and self test
def make_synthetic(root) -> dict:
    """results + keymap + DXSUM + search csv under root; returns the planted truth {key: (dx, route)}."""
    root = pathlib.Path(root)
    res = root / "results"
    res.mkdir(parents=True)
    T.make_synthetic(res)
    keys = sorted(d.name for d in res.iterdir())
    km, rows, vis, truth = {}, [], [], {}
    base = datetime.date(2025, 3, 1)
    for i, k in enumerate(keys):
        ptid = f"{100 + i // 9:03d}_S_{1000 + i:04d}"
        scan = base + datetime.timedelta(days=i)
        km[k] = dict(subject=ptid, date=scan.isoformat(), batch="b")
        rid = 1000 + i
        plan = i % 6
        if plan == 0:        # same visit code, exam date far from the scan: step 1
            rows.append((rid, "m12", scan + datetime.timedelta(days=200), 2)); vis.append((ptid, scan, "m12")); truth[k] = (2, 1)
        elif plan == 1:      # no visit match, exam 40 days away: step 2
            rows.append((rid, "m06", scan + datetime.timedelta(days=40), 1)); vis.append((ptid, scan, "m12")); truth[k] = (1, 2)
        elif plan == 2:      # two rows in the window, the earlier one on a tie
            rows.append((rid, "x1", scan - datetime.timedelta(days=10), 3)); rows.append((rid, "x2", scan + datetime.timedelta(days=10), 1))
            vis.append((ptid, scan, "m24")); truth[k] = (3, 2)
        elif plan == 3:      # 91 days away: none
            rows.append((rid, "m06", scan + datetime.timedelta(days=91), 2)); vis.append((ptid, scan, "m12")); truth[k] = (None, None)
        elif plan == 4:      # nearest row has diagnosis 10 (not a code) -> skipped, the farther valid row is used
            rows.append((rid, "x1", scan + datetime.timedelta(days=3), 10)); rows.append((rid, "x2", scan + datetime.timedelta(days=60), 2))
            vis.append((ptid, scan, "m12")); truth[k] = (2, 2)
        else:                # no DXSUM row at all
            vis.append((ptid, scan, "m12")); truth[k] = (None, None)
    (root / "manifests").mkdir()
    (root / "manifests" / "keymap.json").write_text(json.dumps(km))
    with open(root / "DXSUM.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["PHASE", "RID", "VISCODE2", "EXAMDATE", "DIAGNOSIS"])
        for rid, vc, d, dx in rows:
            w.writerow(["ADNI4", rid, vc, d.isoformat(), dx])
        w.writerow(["ADNI4", 1000, "m60", "2030-01-01", ""])           # blank diagnosis
    with open(root / "search.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Subject ID", "Acq Date", "Visit"])
        for ptid, d, v in vis:
            w.writerow([ptid, d.strftime("%m/%d/%Y"), v])
    return truth


def selftest() -> None:
    with tempfile.TemporaryDirectory() as td:
        root = pathlib.Path(td)
        truth = make_synthetic(root)
        res = root / "results"
        info = run(res, root / "manifests" / "keymap.json", root / "DXSUM.csv", root / "share" / "dx.md", root / "search.csv")
        got = {r["key"]: (int(r["diagnosis"]) if r["diagnosis"] else None, int(r["route"]) if r["route"] else None)
               for r in csv.DictReader(open(res / "_analysis" / OUT_NAME))}
        assert got == truth, "matching differs from the planted truth"
        assert info["participants"] == len(truth) and info["with_diagnosis"] == sum(1 for v in truth.values() if v[0])
        txt = (root / "share" / "dx.md").read_text()
        assert "step 1 (same visit code) was applied" in txt and "_S_" not in txt
    print("selftest passed: planted visit-code, window, tie, invalid-code and 91-day cases matched as expected.")


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results", nargs="?")
    ap.add_argument("--keymap")
    ap.add_argument("--dxsum")
    ap.add_argument("--search-csv")
    ap.add_argument("--ptdemog", help="demographics table (PTDEMOG): adds age, sex and centre to the participant-level table")
    ap.add_argument("--out")
    ap.add_argument("--min-cell", type=int, default=C.K_MIN)
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args(argv)
    if a.selftest:
        selftest()
        return
    if not (a.results and a.keymap and a.dxsum and a.out):
        ap.error("give the results folder, --keymap, --dxsum and --out, or --selftest")
    try:
        info = run(a.results, a.keymap, a.dxsum, a.out, a.search_csv, a.min_cell, a.ptdemog)
    except SystemExit:
        raise
    except Exception as e:                                   # never echo the message: it may contain a path or a row
        raise SystemExit(f"Stopped with an internal error of type {type(e).__name__}; nothing was written.") from None
    print(f"Diagnosis matching done. participants {info['participants']}, with a diagnosis {info['with_diagnosis']}.")


if __name__ == "__main__":
    main()
