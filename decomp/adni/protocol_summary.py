"""ADNI protocol summary: counts aggregated over scans, nothing per subject.

Run on the computer that holds the ADNI data, after dcm2niix has written anonymized sidecars (.json, option -ba y) and
.bval files inside the folders of an ADNI download (ADNI/<participant>/<series>/<date_time>/<image>/). It prints only
counts and group-level values: never a subject ID, a file name, a path, a date or a per-scan row. Counts below
--min-cell are shown as "<k". Free text taken from the headers (model, series name, software version) is printed only
if it looks like a protocol name and contains no path component; otherwise it is replaced by "[withheld]". Before
writing, the whole report is checked twice: against every path component under the root, and against the forms of a
subject ID, an image ID, a date and a path. If either check finds anything, nothing is written and the run stops.

Sections 8 and 9 apply the grouping rule and the feasibility rule of GROUPING_RULE.md. Their numbers and the gradient
scheme table are the constants below; they were fixed before any summary of this data was computed and change only
through that document's record.

    python3 protocol_summary.py <ADNI download root> [--out summary.md] [--subject-depth 1] [--session-depth 3]
                                [--min-cell 5]
    python3 protocol_summary.py --selftest          # synthetic data only; run this first on the new computer

Python 3.8 or later, standard library only.
"""
from __future__ import annotations

import argparse
import collections
import hashlib
import json
import math
import os
import re
import statistics
import sys
import tempfile

TIMING_KEYS = ("DiffusionGradientDuration", "DiffusionGradientSeparation", "SmallDelta", "BigDelta", "LittleDelta",
               "DiffusionTime", "GradientDuration", "GradientSeparation", "DiffusionGradientTiming")
PII_KEYS = ("PatientName", "PatientID", "PatientBirthDate", "PatientSex", "PatientAge", "PatientWeight", "AccessionNumber",
            "InstitutionName", "InstitutionAddress", "ReferringPhysicianName", "OperatorsName", "StudyDate",
            "AcquisitionDateTime", "SeriesInstanceUID", "StudyInstanceUID", "DeviceSerialNumber", "StationName")
SITE_KEYS = ("InstitutionName", "InstitutionAddress", "DeviceSerialNumber", "StationName")  # scanner site, not participant;
# dcm2niix -ba y does not remove them (2026-11-26 pilot: present in every sidecar of a -ba y conversion)
TEXT_OK = re.compile(r"^[A-Za-z0-9 ._+()/\-]{1,64}$")
LOOKS_LIKE_ID = re.compile(r"\d{3}_S_\d{4}|\d{6,}|(19|20)\d{2}[-_]?\d{2}[-_]?\d{2}")
SENSITIVE = re.compile(r"\d{3,}")         # path pieces with three or more digits in a row: IDs, dates, image numbers
DATE_PREFIX = re.compile(r"^(\d{4}-\d{2}-\d{2})")   # ADNI session folders start with the scan date; time is dropped
FLAIR = re.compile(r"flair", re.I)
FIELDMAP = re.compile(r"field ?map", re.I)
PE_OK = re.compile(r"^([ijk])(-?)$")
PE_TOKEN = re.compile(r"(?<![A-Za-z])(AP|PA)(?![A-Za-z])")   # direction written in a series name
B0_MAX = 50.0
SHELL_STEP = 50.0

# Forms that must never appear in a report (GROUPING_RULE.md section 3). A match stops the run before anything is written.
OUTPUT_FORBIDDEN = (
    ("subject ID", re.compile(r"\d{3}_S_\d{4,5}")),
    ("date", re.compile(r"(?<!\d)(19|20)\d{2}[-_./]\d{1,2}[-_./]\d{1,2}(?!\d)|(?<!\d)(19|20)\d{6}(?!\d)")),
    ("image ID", re.compile(r"(?<![A-Za-z0-9])I\d{5,}")),
    ("number of six or more digits", re.compile(r"\d{6,}")),
    ("path", re.compile(r"(?:^|[\s(|\"'=])(?:~?/|\./|\.\./|[A-Za-z]:[\\/])[^\s|]*|\\")),
)

# Fixed in GROUPING_RULE.md («고정 값» line) before any summary of the data was computed. A test compares the two.
TE_SPLIT = 5.0          # ms: a group is split only when the TE range inside it exceeds this
MIN_SHELLS = 2          # nonzero shells in an eligible diffusion scan
MIN_B_HIGH = 1500.0     # one of them at or above this b (s/mm2)
MIN_GROUP = 20          # participants in a group before the group enters any analysis
MIN_TE_LEVELS = 3       # tier A: distinct TE levels among those groups
MIN_TE_SPAN = 15.0      # tier A: highest minus lowest group TE (ms)
MIN_TE_SD = 7.5         # tier A: participant-weighted SD of the groups' TE (ms)
MIN_PAIR_DIFF = 15.0    # tier B: TE difference of the two-level contrast (ms)

# Gradient scheme by protocol (GROUPING_RULE.md section 1-1, read from the ADNI protocol documents). Rows are read top
# to bottom; a row matches when each non-empty pattern is contained, ignoring case, in the scan's manufacturer, model,
# series name and software version. A test compares this table with the document's.
SCHEME_TABLE = (
    ("", "prisma", "axial mb dti", "", "monopolar"),
    ("", "skyra", "axial mb level 2", "", "monopolar"),
    ("", "vida", "", "xa50", "monopolar"),
    ("", "vida", "", "va50", "monopolar"),
    ("", "vida", "", "xa20", "bipolar"),
    ("", "vida", "", "va20", "bipolar"),
    ("ge medical", "", "hb dmri", "", "monopolar"),
    ("philips", "", "axial mb", "", "monopolar"),
)
TIERS = {"A": "TE meta-regression across groups",
         "B": "two-level TE contrast inside one manufacturer and gradient scheme (direction only)",
         "C": "within-group analysis only (direction check at each group's TE)",
         "D": "no group large enough: the ADNI branch leaves G2 (counts only)"}


def _num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def te_raw_ms(sc: dict):
    te = _num(sc.get("EchoTime"))
    if te is None:
        return None
    return round(te * 1000.0 if te < 1.0 else te, 3)       # 0.001 ms: removes float noise such as 83.49999...


def te_ms(sc: dict):
    te = te_raw_ms(sc)
    return None if te is None else int(round(te))


def shell_values(bvals) -> list:
    return sorted({int(round(b / SHELL_STEP) * SHELL_STEP) for b in bvals if b >= B0_MAX})


def shells(bvals) -> tuple[str, int, str]:
    """(shell list, number of b0 volumes, volumes per shell) with b rounded to the nearest 50 s/mm2."""
    b0 = sum(1 for b in bvals if b < B0_MAX)
    per = collections.Counter(int(round(b / SHELL_STEP) * SHELL_STEP) for b in bvals if b >= B0_MAX)
    keys = sorted(per)
    return ("0," + ",".join(str(k) for k in keys) if keys else "0"), b0, "/".join(f"{k}:{per[k]}" for k in keys)


def read_bval(path: str):
    with open(path, encoding="utf-8") as fh:
        return [float(x) for x in fh.read().split()]


def scan_tree(root: str, subject_depth: int = 1, session_depth: int = 3):
    """Walk the tree; return (scans, errors, tokens). A scan is a dict of protocol fields plus internal keys (subject,
    session, order) that are never printed; tokens holds every path component, file name and file stem that contains
    three or more digits in a row (IDs, dates, image numbers), for the text filter and the final leak check."""
    scans, errors, tokens = [], collections.Counter(), set()
    root = os.path.abspath(root)
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames.sort()
        rel = os.path.relpath(dirpath, root)
        parts = [] if rel == "." else rel.split(os.sep)
        tokens.update(p for p in parts if SENSITIVE.search(p))
        for fn in sorted(filenames):
            tokens.update(x for x in (fn, fn.split(".")[0]) if SENSITIVE.search(x))
            if not fn.endswith(".json"):
                continue
            stem = fn[:-5]
            try:
                with open(os.path.join(dirpath, fn), encoding="utf-8") as fh:
                    sc = json.load(fh)
                if not isinstance(sc, dict):
                    raise ValueError
            except (OSError, ValueError, UnicodeDecodeError):
                errors["unreadable sidecar"] += 1
                continue
            subj = parts[subject_depth - 1] if len(parts) >= subject_depth else None
            sess = parts[session_depth - 1] if len(parts) >= session_depth else None
            if sess is not None:
                m = DATE_PREFIX.match(sess)
                sess = m.group(1) if m else sess
            series = sc.get("SeriesDescription") or sc.get("ProtocolName")
            rec = dict(_subject=subj, _session=(subj, sess) if subj is not None and sess is not None else None,
                       _order=(sess or "", stem), _path=os.path.join(dirpath, fn), manufacturer=sc.get("Manufacturer"),
                       model=sc.get("ManufacturersModelName") or sc.get("ManufacturerModelName"),
                       software=sc.get("SoftwareVersions"), series=series,
                       te=te_ms(sc), te_raw=te_raw_ms(sc), scheme=sc.get("DiffusionScheme"),
                       mb=sc.get("MultibandAccelerationFactor"), pe=sc.get("PhaseEncodingDirection"),
                       pe_axis=sc.get("PhaseEncodingAxis"),
                       flair=bool(FLAIR.search(str(series or ""))),
                       timing={k: sc[k] for k in TIMING_KEYS if k in sc}, pii=[k for k in PII_KEYS if k in sc],
                       keys=sorted(sc.keys()), diffusion=False, nz=[], n_dw=0)
            if rec["te"] is None:
                errors["sidecar without EchoTime"] += 1
            bv = os.path.join(dirpath, stem + ".bval")
            if os.path.exists(bv):
                try:
                    b = read_bval(bv)
                    rec["shells"], rec["n_b0"], rec["per_shell"] = shells(b)
                    rec["nz"], rec["n_dw"] = shell_values(b), sum(1 for x in b if x >= B0_MAX)
                    rec["diffusion"] = True
                except (OSError, ValueError):
                    errors["unreadable bval"] += 1
            scans.append(rec)
    return scans, errors, tokens


def eligible(s: dict) -> bool:
    """Diffusion scan usable for NODDI under GROUPING_RULE.md section 2."""
    return (s["diffusion"] and s["te_raw"] is not None and len(s["nz"]) >= MIN_SHELLS
            and max(s["nz"]) >= MIN_B_HIGH)


def table_scheme(s: dict):
    """Scheme from SCHEME_TABLE, or None when no row matches."""
    fields = [str(s.get(f) or "").lower() for f in ("manufacturer", "model", "series", "software")]
    for row in SCHEME_TABLE:
        if all(p in f for p, f in zip(row[:4], fields)):
            return row[4]
    return None


def scheme_of(s: dict) -> str:
    """The table decides; the header value is used only when no row matches; a header that disagrees with the table
    gives 'conflict'. Neither gives 'unknown'. Only monopolar and bipolar can enter the two-level contrast."""
    tab = table_scheme(s)
    hdr = str(s.get("scheme") or "").strip().lower() or None
    if tab is None:
        return hdr or "unknown"
    return "conflict" if hdr and hdr != tab else tab


def select_participants(scans):
    """Per participant, the earliest session (folder date) that holds an eligible diffusion scan and a FLAIR; in it, the
    eligible scan with the most diffusion-weighted volumes (ties: first sidecar name). Returns (chosen scans, number of
    participants with an eligible scan but no FLAIR in any such session)."""
    flair_sessions = {s["_session"] for s in scans if s["flair"] and s["_session"]}
    by_subj = collections.defaultdict(list)
    for s in scans:
        if s["_session"] and eligible(s):
            by_subj[s["_subject"]].append(s)
    chosen, no_flair = [], 0
    for subj in sorted(by_subj):
        ok = [s for s in by_subj[subj] if s["_session"] in flair_sessions]
        if not ok:
            no_flair += 1
            continue
        first = min(s["_session"][1] for s in ok)
        cand = sorted((s for s in ok if s["_session"][1] == first), key=lambda s: (-s["n_dw"], s["_order"]))
        chosen.append(cand[0])
    return chosen, no_flair


def pe_axis(s: dict):
    """Phase-encoding axis (i, j or k) from PhaseEncodingDirection, else from PhaseEncodingAxis; None when absent."""
    m = PE_OK.match(str(s.get("pe") or ""))
    if m:
        return m.group(1)
    a = str(s.get("pe_axis") or "")
    return a if a in ("i", "j", "k") else None


def name_direction(s: dict):
    """«AP» or «PA» written in the series name, else None."""
    m = PE_TOKEN.search(str(s.get("series") or ""))
    return m.group(1) if m else None


def reverse_pe_partner(main: dict, scans):
    """The diffusion series of the main series' session with the reverse phase-encoding direction on the same axis, and
    where its polarity came from: ('sidecar') both PhaseEncodingDirection values are opposite, whatever the names;
    ('series name') a polarity is missing from the sidecars, the axes agree and the names say AP against PA. Fewest
    volumes first. Without a partner: (None, 'unknown') when a polarity needed for the decision is missing, else
    (None, 'none')."""
    others = [s for s in scans if s is not main and s["diffusion"] and s["_session"] == main["_session"]]
    m = PE_OK.match(str(main.get("pe") or ""))
    pick = lambda c: min(c, key=lambda s: (s.get("n_dw", 0), s.get("_order", ())))  # noqa: E731
    if m:
        side = [s for s in others if (lambda o: o is not None and o.group(1) == m.group(1) and o.group(2) != m.group(2))(
            PE_OK.match(str(s.get("pe") or "")))]
        if side:
            return pick(side), "sidecar"
    ax, tok = pe_axis(main), name_direction(main)
    if ax and tok:
        both = lambda s: m is not None and PE_OK.match(str(s.get("pe") or "")) is not None  # noqa: E731
        named = [s for s in others if pe_axis(s) == ax and name_direction(s) not in (None, tok) and not both(s)]
        if named:
            return pick(named), "series name"
    missing = m is None or any(PE_OK.match(str(s.get("pe") or "")) is None for s in others)
    return None, ("unknown" if missing else "none")


def reverse_pe_status(main: dict, scans) -> str:
    """'yes' when reverse_pe_partner finds a partner; otherwise 'unknown' (a polarity is missing) or 'no'."""
    partner, src = reverse_pe_partner(main, scans)
    return "yes" if partner is not None else ("unknown" if src == "unknown" else "no")


def has_fieldmap(main: dict, scans) -> bool:
    """A field-map series (series name containing «field map», «fieldmap» or «Field Mapping») in the same session."""
    return any(s["_session"] == main["_session"] and FIELDMAP.search(str(s.get("series") or "")) for s in scans)


def norm_model(model):
    """Spelling normalisation of the scanner model for the grouping key only (GROUPING_RULE.md section 8, 2026-11-30): lower case, a leading
    «magnetom» removed, «_» and repeated spaces turned into one space. «Prisma_fit» and «MAGNETOM Prisma Fit» both give «prisma fit»;
    «Prisma» stays «prisma», and «Skyra fit» stays «skyra fit» (different models are not merged)."""
    if model is None:
        return None
    m = re.sub(r"\s+", " ", str(model).lower().replace("_", " ")).strip()
    return re.sub(r"^magnetom\s+", "", m)


def protocol_key(s: dict) -> tuple:
    """GROUPING_RULE.md section 1: manufacturer, model (spelling normalised, see norm_model), series name, shell set, DW volumes, scheme.
    Software and TE do not enter the key; TE splits a group only through split_by_te."""
    return (s["manufacturer"], norm_model(s["model"]), s["series"], s["shells"], s["n_dw"], scheme_of(s))


def split_by_te(rows):
    """Rows sorted by TE. While a part's TE range exceeds TE_SPLIT, cut it at its largest gap between neighbouring TEs
    (ties: the lowest TE gap). A range of TE_SPLIT or less is never cut, so 69.8 and 70.2 ms stay together."""
    tes = [r["te_raw"] for r in rows]
    if tes[-1] - tes[0] <= TE_SPLIT:
        return [rows]
    gap, neg_i = max((tes[i + 1] - tes[i], -i) for i in range(len(tes) - 1))
    i = -neg_i
    return split_by_te(rows[:i + 1]) + split_by_te(rows[i + 1:])


def groups_of(chosen):
    """One row per group: key fields, median TE, participant count and the rounded-TE range inside the group."""
    pre = collections.defaultdict(list)
    for s in chosen:
        pre[protocol_key(s)].append(s)
    out = []
    for k, rows in pre.items():
        for part in split_by_te(sorted(rows, key=lambda s: (s["te_raw"], s["_order"]))):
            tes = [s["te_raw"] for s in part]
            out.append(dict(key=k, man=k[0], model=k[1], series=k[2], shells=k[3], n_dw=k[4], scheme=k[5],
                            te=round(statistics.median(tes), 1), te_min=int(round(min(tes))),
                            te_max=int(round(max(tes))), n=len(part),
                            raw_models=collections.Counter(str(s["model"]) for s in part),
                            n_rev=sum(1 for s in part if s.get("_rev") == "yes"),
                            n_fmap=sum(1 for s in part if s.get("_fmap"))))
    return sorted(out, key=lambda g: (-g["n"], repr(g["key"]), g["te"]))


def count_levels(tes) -> int:
    """Distinct TE levels among group TEs: from the lowest, a new level starts at a TE more than TE_SPLIT above the
    first TE of the current level."""
    n, anchor = 0, None
    for t in sorted(tes):
        if anchor is None or t - anchor > TE_SPLIT:
            n, anchor = n + 1, t
    return n


def feasibility(groups) -> dict:
    """Tier of the ADNI branch from group TEs and counts (GROUPING_RULE.md section 4).

    The intercept of a weighted TE regression has standard error sqrt(1 + (m / s)^2) times that of the weighted mean,
    m and s being the participant-weighted mean and population SD of the groups' TEs."""
    big = [g for g in groups if g["n"] >= MIN_GROUP]
    out = dict(n_groups=len(big), pair=None, checks={})
    if not big:
        out["tier"] = "D"
        return out
    tes = sorted(g["te"] for g in big)
    w = sum(g["n"] for g in big)
    m = sum(g["n"] * g["te"] for g in big) / w
    sd = math.sqrt(sum(g["n"] * (g["te"] - m) ** 2 for g in big) / w)
    out.update(tes=tes, n_levels=count_levels(tes), span=tes[-1] - tes[0], mean=m, sd=sd,
               inflation=math.sqrt(1.0 + (m / sd) ** 2) if sd > 0 else math.inf)
    out["checks"] = {f"distinct TE levels >= {MIN_TE_LEVELS}": out["n_levels"] >= MIN_TE_LEVELS,
                     f"TE span >= {MIN_TE_SPAN:g} ms": out["span"] >= MIN_TE_SPAN,
                     f"weighted SD of TE >= {MIN_TE_SD:g} ms": sd >= MIN_TE_SD}
    pairs = [(abs(a["te"] - b["te"]), min(a["n"], b["n"]), repr(sorted([a["key"], b["key"]], key=repr)), a, b)
             for i, a in enumerate(big) for b in big[i + 1:]
             if a["man"] == b["man"] and a["scheme"] == b["scheme"] and a["scheme"] in ("monopolar", "bipolar")
             and abs(a["te"] - b["te"]) >= MIN_PAIR_DIFF]
    if pairs:
        best = max(pairs, key=lambda p: p[:3])
        out["pair"] = tuple(sorted((best[3], best[4]), key=lambda g: g["te"]))
    out["tier"] = "A" if all(out["checks"].values()) else ("B" if pairs else "C")
    return out


def safe_text(v, tokens) -> str:
    if v is None or v == "":
        return "not recorded"
    s = v if isinstance(v, str) else json.dumps(v)
    if not TEXT_OK.match(s) or LOOKS_LIKE_ID.search(s):
        return "[withheld]"
    if any(len(t) >= 5 and t in s for t in tokens):
        return "[withheld]"
    return s


def cell(n: int, k: int) -> str:
    return f"<{k}" if 0 < n < k else f"{n:,}"


def script_id() -> str:
    """sha256 of this file in groups of four, so that no group can look like a long number or a date."""
    h = hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest()[:16]
    return "-".join(h[i:i + 4] for i in range(0, 16, 4))


def count(rows, keyf):
    """key -> [scans, sessions (set), participants (set)]"""
    st = collections.defaultdict(lambda: [0, set(), set()])
    for s in rows:
        e = st[keyf(s)]
        e[0] += 1
        if s["_session"] is not None:
            e[1].add(s["_session"])
        if s["_subject"] is not None:
            e[2].add(s["_subject"])
    return st


def table(title, header, stats, k, cols=("scans", "participants"), note=None):
    idx = {"scans": lambda e: e[0], "sessions": lambda e: len(e[1]), "participants": lambda e: len(e[2])}
    out = [f"## {title}", ""]
    if note:
        out += [note, ""]
    out += ["| " + " | ".join(list(header) + list(cols)) + " |", "|" + "---|" * (len(header) + len(cols))]
    for key in sorted(stats, key=lambda x: (-stats[x][0], str(x))):
        key_t = key if isinstance(key, tuple) else (key,)
        out.append("| " + " | ".join(str(x) for x in key_t) + " | "
                   + " | ".join(cell(idx[c](stats[key]), k) for c in cols) + " |")
    return out + [""]


def summarize(scans, errors, tokens, k: int = 5) -> str:
    T = lambda v: safe_text(v, tokens)  # noqa: E731
    dwi = [s for s in scans if s["diffusion"]]
    lines = ["# ADNI protocol summary (counts only)", "",
             f"Script protocol_summary.py, sha256 starts {script_id()}.", "",
             f"Sidecars read: {len(scans):,}; diffusion scans (sidecar with .bval): {len(dwi):,}; "
             f"participants with any scan: {cell(len({s['_subject'] for s in scans if s['_subject']}), k)}.",
             f"Counts from 1 to {k - 1} are shown as <{k}. No ID, path, file name or date is printed.", ""]
    if errors:
        lines += ["Problems (counts only): " + "; ".join(f"{e}: {n:,}" for e, n in sorted(errors.items())), ""]
    lines += table("0. Diffusion protocols: scanner x series x TE x shells x volumes x timing",
                   ["manufacturer", "model", "series name", "TE (ms)", "shells (s/mm2)", "DW volumes",
                    "timing in sidecar"],
                   count(dwi, lambda s: (T(s["manufacturer"]), T(s["model"]), T(s["series"]), s["te"], s["shells"],
                                         s["n_dw"], "yes" if s["timing"] else "no")), k,
                   cols=("sessions", "participants"),
                   note=f"DW volumes = volumes with b >= {int(B0_MAX)}. A session is one participant on one scan date.")
    lines += table("1. Scanner and series name (all sidecars)", ["manufacturer", "model", "series name"],
                   count(scans, lambda s: (T(s["manufacturer"]), T(s["model"]), T(s["series"]))), k)
    lines += table("2. TE of diffusion scans (ms, rounded)", ["manufacturer", "model", "TE"],
                   count(dwi, lambda s: (T(s["manufacturer"]), T(s["model"]), s["te"])), k)
    lines += table("3. b-value combinations of diffusion scans", ["shells (s/mm2)", "b0 volumes", "volumes per shell"],
                   count(dwi, lambda s: (s["shells"], s["n_b0"], s["per_shell"])), k,
                   note=f"b rounded to the nearest {int(SHELL_STEP)}; b < {int(B0_MAX)} counted as b0.")
    lines += table("4. Diffusion timing in the sidecar", ["manufacturer", "model", "timing keys present"],
                   count(dwi, lambda s: (T(s["manufacturer"]), T(s["model"]),
                                         ",".join(sorted(s["timing"])) if s["timing"] else "none")), k,
                   note="Keys looked for: " + ", ".join(TIMING_KEYS) + ".")
    tv = [s for s in dwi if s["timing"]]
    if tv:
        lines += table("4b. Diffusion timing values recorded", ["manufacturer", "model", "values"],
                       count(tv, lambda s: (T(s["manufacturer"]), T(s["model"]),
                                            ";".join(f"{k2}={_fmt(v)}" for k2, v in sorted(s["timing"].items())))), k)
    lines += table("5. Gradient scheme (header and rule), multiband, phase encoding, software (diffusion scans)",
                   ["manufacturer", "model", "scheme in header", "scheme by rule", "multiband", "phase encoding",
                    "software"],
                   count(dwi, lambda s: (T(s["manufacturer"]), T(s["model"]), T(s["scheme"]), scheme_of(s), T(s["mb"]),
                                         T(s["pe"]), T(s["software"]))), k)
    kc = collections.Counter(k2 for s in dwi for k2 in s["keys"])
    lines += ["## 6. Sidecar keys present in diffusion scans (names only)", "",
              ", ".join(f"{k2} ({cell(n, k)})" for k2, n in sorted(kc.items())) or "none", ""]
    pc = collections.Counter(k2 for s in scans for k2 in s["pii"])
    lines += ["## 7. Identifying keys present in sidecars (warning)", "",
              (", ".join(f"{k2} ({cell(n, k)})" for k2, n in sorted(pc.items()))
               + (" — scanner-site keys, which dcm2niix -ba y does not remove; their values are never printed here. "
                  "Do not share the sidecar files themselves." if set(pc) <= set(SITE_KEYS) else
                  " — participant keys present: the conversion was not anonymized. Rerun dcm2niix with -ba y before "
                  "sharing anything.")) if pc else "none", ""]
    lines += grouping_sections(scans, T, k)
    return "\n".join(lines) + "\n"


def grouping_sections(scans, T, k) -> list:
    chosen, no_flair = select_participants(scans)
    for s in chosen:
        partner, src = reverse_pe_partner(s, scans)
        s["_rev"] = "yes" if partner is not None else ("unknown" if src == "unknown" else "no")
        s["_rev_src"], s["_fmap"] = src, has_fieldmap(s, scans)
    groups = groups_of(chosen)
    dist = collections.Counter(("reverse-PE dMRI, polarity in sidecars" if s["_rev_src"] == "sidecar"
                                else "reverse-PE dMRI, polarity from series names") if s["_rev"] == "yes"
                               else "field map only" if s["_fmap"]
                               else "polarity unknown" if s["_rev"] == "unknown" else "neither" for s in chosen)
    n_elig = len({s["_subject"] for s in scans if s["_session"] and eligible(s)})
    out = ["## 8. Scanner groups under the fixed grouping rule", "",
           f"Eligible diffusion scan: >= {MIN_SHELLS} nonzero shells, one at b >= {MIN_B_HIGH:g}. Each participant "
           f"enters once: the earliest session with an eligible scan and a FLAIR. A group is one protocol (model, series "
           f"name, shells, DW volumes, gradient scheme by rule); it is split only where its TE range exceeds "
           f"{TE_SPLIT:g} ms. Group TE = median. Groups need >= {MIN_GROUP} participants.", "",
           f"Participants with an eligible diffusion scan: {cell(n_elig, k)}; of these, without a FLAIR in any "
           f"eligible session: {cell(no_flair, k)}; entered: {cell(len(chosen), k)}.", "",
           "Distortion-correction input in the entered session (a reverse phase-encoding diffusion series is found by "
           "session and phase-encoding polarity; the AP/PA of series names is used only when a sidecar lacks the "
           "polarity): " + "; ".join(f"{name} {cell(dist[name], k)}" for name in
           ("reverse-PE dMRI, polarity in sidecars", "reverse-PE dMRI, polarity from series names", "field map only",
            "polarity unknown", "neither")) + ".", "",
           "| manufacturer | model | series name | shells (s/mm2) | DW volumes | scheme by rule | median TE (ms) "
           f"| rounded TE range | participants | >= {MIN_GROUP} | with reverse-PE dMRI | with field map |",
           "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for g in groups:
        rng = f"{g['te_min']}-{g['te_max']}" if g["n"] >= k else f"<{k} participants"
        out.append(f"| {T(g['man'])} | {T(g['model'])} | {T(g['series'])} | {g['shells']} | {g['n_dw']} | "
                   f"{g['scheme']} | {g['te']:g} | {rng} | {cell(g['n'], k)} | {'yes' if g['n'] >= MIN_GROUP else 'no'} | "
                   f"{cell(g['n_rev'], k)} | {cell(g['n_fmap'], k)} |")
    f = feasibility(groups)
    out += ["", "## 9. Feasibility of the ADNI branch (rule fixed before this summary)", "",
            f"Groups with >= {MIN_GROUP} participants: {f['n_groups']}."]
    if f["n_groups"]:
        out += [f"Median TEs of those groups (ms): {', '.join(f'{x:g}' for x in f['tes'])}; distinct TE levels "
                f"{f['n_levels']}; span {f['span']:g} ms; participant-weighted mean {f['mean']:.1f} ms, SD "
                f"{f['sd']:.2f} ms; intercept SE inflation sqrt(1 + (mean/SD)^2) = {f['inflation']:.2f}.", ""]
        out += [f"- {name}: {'pass' if ok else 'fail'}" for name, ok in f["checks"].items()]
        if f["pair"]:
            a, b = f["pair"]
            out += [f"- two-level contrast (same manufacturer, same known scheme, TE difference >= "
                    f"{MIN_PAIR_DIFF:g} ms): {T(a['model'])} {a['te']:g} ms ({cell(a['n'], k)}) vs "
                    f"{T(b['model'])} {b['te']:g} ms ({cell(b['n'], k)})"]
        else:
            out += ["- two-level contrast: no qualifying pair"]
    out += ["", f"Tier {f['tier']}: {TIERS[f['tier']]}.", ""]
    return out


def _fmt(v) -> str:
    x = _num(v)
    return f"{x:g}" if x is not None else "[text]"


def leak_check(report: str, tokens) -> list:
    """Sensitive path components and file stems (five or more characters) that appear in the report."""
    return sorted(t for t in tokens if len(t) >= 5 and t in report)


def output_problems(report: str) -> list:
    """Names of the forbidden forms (subject ID, date, image ID, long number, path) found in the report."""
    return [name for name, rx in OUTPUT_FORBIDDEN if rx.search(report)]


def run(root: str, subject_depth: int = 1, k: int = 5, session_depth: int = 3) -> str:
    scans, errors, tokens = scan_tree(root, subject_depth, session_depth)
    rep = summarize(scans, errors, tokens, k)
    if leak_check(rep, tokens):
        raise SystemExit("Stopped: a path component would have appeared in the report; nothing was written.")
    bad = output_problems(rep)
    if bad:
        raise SystemExit(f"Stopped: the report would contain the form of a {', '.join(bad)}; nothing was written.")
    return rep


def _write(d, stem, sc, bvals=None):
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, stem + ".json"), "w", encoding="utf-8") as fh:
        json.dump(sc, fh)
    if bvals is not None:
        with open(os.path.join(d, stem + ".bval"), "w", encoding="utf-8") as fh:
            fh.write(" ".join(str(b) for b in bvals))


def make_synthetic(root: str) -> None:
    """Synthetic tree laid out like a converted ADNI download, with fake IDs, dates and image numbers in paths and file
    names. Plans: (manufacturer, model, series, software, TE list (s), header scheme, b-values, participants,
    participants without FLAIR). One Prisma participant has a second, later session; GE uses nearby TEs (minimum-TE
    setting); the Vida plan has no scheme in its header, so the rule table decides."""
    multi = [0] * 4 + [500] * 6 + [1000] * 48 + [2000] * 60
    two = [0] * 4 + [1000] * 48 + [2000] * 60
    plans = [("SIEMENS", "Prisma", "Axial MB DTI", "syngo MR XA30", [0.071], "Monopolar", multi, 24, 0),
             ("SIEMENS", "Skyra", "Axial MB Level 2 dMRI", "syngo MR XA50", [0.091], None, two, 23, 2),
             ("GE", "SIGNA Premier", "Axial HB dMRI", "MR30.1", [0.0835, 0.0851, 0.0851], None,
              [5] * 3 + [995] * 48 + [2005] * 60, 3, 0),
             ("SIEMENS", "MAGNETOM Vida", "Axial MB DTI", "syngo MR XA20", [0.091], None, multi, 3, 0),
             ("SIEMENS", "Skyra", "Axial DTI", "syngo MR E11", [0.087], "Monopolar", [0] * 5 + [1000] * 41, 4, 0)]
    n = 0
    for man, model, series, sw, tes, scheme, bvals, n_subj, n_noflair in plans:
        for i in range(n_subj):
            n += 1
            sid = f"{900 + n % 7:03d}_S_{1000 + n:04d}"
            sessions = [f"2024-0{1 + n % 9}-1{n % 9}"] + (["2025-03-14"] if (model == "Prisma" and i == 0) else [])
            for j, day in enumerate(sessions):
                d = os.path.join(root, sid, series.replace(" ", "_"), f"{day}_10_00_00.0", f"I{700000 + 10 * n + j}")
                sc = dict(Manufacturer=man, ManufacturersModelName=model, SeriesDescription=series,
                          EchoTime=tes[i % len(tes)], PhaseEncodingDirection="j-", SoftwareVersions=sw,
                          MultibandAccelerationFactor=3)
                if scheme:
                    sc["DiffusionScheme"] = scheme
                if n == 2:
                    sc["PatientName"] = sid
                _write(d, f"{sid}_{series.replace(' ', '_')}_{day.replace('-', '')}{j}", sc, bvals)
                ap = {"Prisma": ("Axial MB DTI AP", 20), "Skyra": ("Axial MB DTI AP (MSV21)", 10)}.get(model)
                if ap and j == 0 and i < ap[1] and series.startswith("Axial MB"):
                    apd = os.path.join(root, sid, ap[0].replace(" ", "_"), f"{day}_10_08_00.0", f"I{750000 + 10 * n}")
                    _write(apd, f"{sid}_AP_{day.replace('-', '')}", dict(sc, SeriesDescription=ap[0],
                                                                         PhaseEncodingDirection="j"),
                           [0] * 1 + [2000] * 6)
                if model == "MAGNETOM Vida" and j == 0:
                    fm = os.path.join(root, sid, "Field_Mapping", f"{day}_10_20_00.0", f"I{760000 + 10 * n}")
                    _write(fm, f"{sid}_FM_{day.replace('-', '')}", dict(Manufacturer=man, ManufacturersModelName=model,
                                                                        SeriesDescription="Field Mapping", EchoTime=0.00492))
                if i >= n_noflair:
                    fl = os.path.join(root, sid, "Sagittal_3D_FLAIR", f"{day}_10_35_12.0", f"I{800000 + 10 * n + j}")
                    _write(fl, f"{sid}_FLAIR_{day.replace('-', '')}", dict(
                        Manufacturer=man, ManufacturersModelName=model, SeriesDescription="Sagittal 3D FLAIR",
                        EchoTime=0.39))
    bad = os.path.join(root, "998_S_0001", "broken")
    os.makedirs(bad, exist_ok=True)
    with open(os.path.join(bad, "998_S_0001_broken.json"), "w", encoding="utf-8") as fh:
        fh.write("{not json")


def selftest() -> None:
    with tempfile.TemporaryDirectory() as td:
        data, out = os.path.join(td, "ADNI"), os.path.join(td, "summary.md")
        make_synthetic(data)
        main([data, "--out", out])
        with open(out, encoding="utf-8") as fh:
            rep = fh.read()
        _, _, tokens = scan_tree(data)
        assert not leak_check(rep, tokens) and not output_problems(rep), "leak"
        assert "| SIEMENS | Prisma | 71 | 45 | 24 |" in rep, "TE table"
        assert "| SIEMENS | Prisma | Axial MB DTI | 71 | 0,500,1000,2000 | 114 | no | 25 | 24 |" in rep, "cross-tab"
        assert "| GE | SIGNA Premier | 84 | <5 | <5 |" in rep, "small cell"
        assert "PatientName (<5)" in rep and "unreadable sidecar: 1" in rep
        assert ("| SIEMENS | skyra | Axial MB Level 2 dMRI | 0,1000,2000 | 108 | monopolar | 91 | 91-91 | 21 | yes |"
                in rep), "group table"
        assert "| vida | Axial MB DTI | 0,500,1000,2000 | 114 | bipolar | 91 |" in rep, "scheme by rule"
        assert "Tier B:" in rep and "prisma 71 ms (24) vs skyra 91 ms (21)" in rep, "feasibility"
    print("selftest passed: synthetic tree summarized with no ID, path, file name or date in the report.")


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("root", nargs="?")
    ap.add_argument("--out")
    ap.add_argument("--subject-depth", type=int, default=1)
    ap.add_argument("--session-depth", type=int, default=3)
    ap.add_argument("--min-cell", type=int, default=5)
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args(argv)
    if a.selftest:
        selftest()
        return
    if not a.root:
        ap.error("give the ADNI download root, or --selftest")
    try:
        rep = run(a.root, a.subject_depth, a.min_cell, a.session_depth)
    except SystemExit:
        raise
    except Exception as e:                                   # never echo the message: it may contain a path
        raise SystemExit(f"Stopped with an internal error of type {type(e).__name__}; nothing was written.") from None
    if a.out:
        with open(a.out, "w", encoding="utf-8") as fh:
            fh.write(rep)
        print("Summary written.")
    else:
        sys.stdout.write(rep)


if __name__ == "__main__":
    main()
