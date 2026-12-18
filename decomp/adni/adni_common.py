"""Shared helpers of the ADNI analysis modules (adni_tier, wmh_segment, wmh_register, roi_extract, dx_match, group_tables).

Rules kept here so that every module follows them the same way:

- Participant-level files (masks, tables with one row per participant) are written only inside the data zone, that is
  inside the results folder that is given on the command line (inside_zone). A path outside it is refused.
- Everything written outside the data zone is a group-level report: cells of 1-4 participants read «<5», and the text
  must pass protocol_summary.output_problems (no subject ID, date, image ID, number of six or more digits, or path) and
  must not contain a session key. Otherwise nothing is written (write_group_report).
- Terminal output carries counts only, never a key, a path or a value of one participant.
- Stages that read NODDI values (roi_extract and the statistics) refuse to run before the analysis plan is frozen
  (require_frozen). Segmentation and registration do not read NODDI values and may run earlier.

Python 3.9 or later; nibabel and numpy are needed only by the modules that read images (not by this file).
"""
from __future__ import annotations

import hashlib
import json
import os
import pathlib
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pipeline as PL  # noqa: E402
import protocol_summary as P  # noqa: E402

K_MIN = 5                           # cells of 1 to 4 participants read «<5»
KEY_FORM = re.compile(r"[0-9a-f]{8,}")   # session keys are hashes; a long hex word in a report would be a key


def cell(n: int, k: int = K_MIN) -> str:
    return P.cell(int(n), k)


def script_id(path) -> str:
    h = hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()[:16]
    return "-".join(h[i:i + 4] for i in range(0, 16, 4))


def session_dirs(results) -> list:
    """Key folders directly under the results root, sorted. A folder counts when it holds session.json (written by
    orchestrate.finish for a finished session) or main.json."""
    root = pathlib.Path(results)
    if not root.is_dir():
        raise SystemExit("Stopped: the results folder does not exist.")
    return sorted(d for d in root.iterdir()
                  if d.is_dir() and ((d / "session.json").exists() or (d / "main.json").exists()))


def inside_zone(path, results) -> pathlib.Path:
    """A participant-level output path must lie inside the results folder; otherwise stop before writing."""
    p, r = pathlib.Path(path).resolve(), pathlib.Path(results).resolve()
    if r != p and r not in p.parents:
        raise SystemExit("Stopped: a participant-level file may be written only inside the results folder.")
    return p


def outside_zone(path, results) -> pathlib.Path:
    """A group-level report must lie outside the results folder (the share folder)."""
    p, r = pathlib.Path(path).resolve(), pathlib.Path(results).resolve()
    if r == p or r in p.parents:
        raise SystemExit("Stopped: a group-level report must be written outside the results folder.")
    return p


def report_problems(text: str, keys=()) -> list:
    bad = list(P.output_problems(text))
    if KEY_FORM.search(text):
        bad.append("long hexadecimal word")
    if any(k and k in text for k in keys):
        bad.append("session key")
    return bad


def write_group_report(text: str, path, results, keys=()) -> None:
    """Write a group-level report to the share folder after the output check; refuse otherwise (nothing is written)."""
    bad = report_problems(text, keys)
    if bad:
        raise SystemExit(f"Stopped: the report would contain the form of a {', '.join(bad)}; nothing was written.")
    out = outside_zone(path, results)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(text, encoding="utf-8")


SYNTH_MARKER = "SYNTHETIC_COHORT.json"
SYNTH_ENV = "ADNI_SYNTHETIC_DRYRUN"
SYNTH_ENV_VALUE = "synthetic-data-only"
SYNTH_DIR = "synthetic_dryrun"
SYNTH_PREFIX = "syn"


def is_synthetic_root(results) -> bool:
    """True only for the synthetic cohort of the end-to-end dry run (requested by the author as a test-only way through the
    freeze check). All of these must hold, so that real data cannot match by accident: the environment variable
    ADNI_SYNTHETIC_DRYRUN has the exact value «synthetic-data-only»; the results folder lies inside a folder named
    «synthetic_dryrun» and not inside a folder named ADNI_run; it holds the marker file SYNTHETIC_COHORT.json that says
    «synthetic»; and EVERY key folder name starts with «syn» (real keys are hexadecimal hashes)."""
    if results is None or os.environ.get(SYNTH_ENV) != SYNTH_ENV_VALUE:
        return False
    root = pathlib.Path(results).resolve()
    if SYNTH_DIR not in root.parts or "ADNI_run" in root.parts:
        return False
    mk = read_json(root / SYNTH_MARKER)
    if not isinstance(mk, dict) or mk.get("synthetic") is not True:
        return False
    names = [d.name for d in root.iterdir() if d.is_dir() and not d.name.startswith("_")]
    return bool(names) and all(n.startswith(SYNTH_PREFIX) for n in names)


def require_frozen(results=None) -> None:
    """Value-reading stages (ROI values, statistics) wait for the frozen analysis plan (pipeline.plan_frozen). The only other
    way through is the synthetic dry run (is_synthetic_root); every other folder always meets the real plan check."""
    if not (PL.plan_frozen() or is_synthetic_root(results)):
        raise SystemExit("Stopped: this stage reads NODDI values and waits for the frozen analysis plan; nothing was run.")


def resolve_choice(results, name: str, cli_value=None) -> str:
    """An open author choice (WMH_MODE, REG_METHOD) from the plan's constants line. A value on the command line is accepted only
    for the synthetic dry run (is_synthetic_root); on any other folder it is refused, so that nobody can choose by accident."""
    import adni_constants as K
    f = {"WMH_MODE": K.wmh_mode, "REG_METHOD": K.reg_method}[name]
    if cli_value is not None:
        if not is_synthetic_root(results):
            raise SystemExit(f"Stopped: {name} is read from the plan's constants line; a value on the command line is accepted "
                             "only for the synthetic dry run; nothing was run.")
        return f(override=cli_value)
    return f()


def read_json(path):
    try:
        with open(path, encoding="utf-8") as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return None


def atomic_write(path, text: str) -> None:
    p = pathlib.Path(path)
    tmp = p.with_name(p.name + ".tmp")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, p)


def masked_table(header, rows, k: int = K_MIN, count_cols=()) -> list:
    """Markdown table lines; the columns listed in count_cols hold participant counts and are masked below k."""
    out = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    for r in rows:
        out.append("| " + " | ".join(cell(v, k) if i in count_cols else str(v) for i, v in enumerate(r)) + " |")
    return out


STOP_NAME = "STOP"


def stop_requested(results) -> bool:
    """True when the author has made the file <results>/_analysis/STOP: running sessions finish, no new session starts."""
    return (pathlib.Path(results) / "_analysis" / STOP_NAME).exists()
