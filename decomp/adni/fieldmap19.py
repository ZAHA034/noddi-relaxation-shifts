"""Field-map diagnostic of plan 19-5, with the rules of plan 19-6: the replication sample as session keys, the sign pilot, the sign
check and the fixed reading of the field-map run.

Run in the data zone, from a terminal. The terminal gets counts only (no key, path or value); participant-level files stay inside
the results folder they come from; the reading report goes to the share folder after the output check.

    python fieldmap19.py sample    <replication results> --out <replication results>/_analysis/fmap19_sample.json
    python fieldmap19.py pilot     <sample json> [--out <same folder>/fmap19_pilot.json]
    python fieldmap19.py imageids  <sample json> --plan <replication batch plan json> [--out <same folder>/fmap19_imageids.txt]
    python fieldmap19.py signcheck --pilot <pilot json> --plus <pilot root, sign +1> --minus <pilot root, sign -1>
    python fieldmap19.py signcheck <root or results folder>
    python fieldmap19.py branch    <field-map results> --out <share>/fmap19_branch.md

sample     The replication sample of plan 19-4 (the people of the S19-c reading), made by the same functions in the same order as
           replication.analyse: the frozen-plan check, the QC record and the tables it needs, load_rows, session_facts with E2
           waived (has_rev true), exclusion_steps, the positive control, protocol_ok. Keys are session_key hashes (participant and
           scan date), so the same people downloaded again get the same keys (orchestrate.py prepare --only-keys). The list also
           holds each key's processing batch and the phase-encoding direction of its diffusion sidecar.
pilot      PILOT_N keys drawn from the sorted sample keys with the plan's SEED (numpy default_rng, as the eye-check draw of
           adni_analysis.flag_registration), written beside the sample list with the expected field sign
           (pipeline.expected_field_sign of the pilot sessions' phase-encoding directions; it must be one value).
imageids   One IDA image-ID list for the whole field-map run (one collection, one download that every root links from with
           orchestrate.py --zips-keep): the image IDs that the replication's batch plan holds for the sample sessions, in the
           format of its imageids lists (comma separated, one line), written beside the sample list. Keys are rebuilt from
           participant and scan date; a sample key without an entry, or an ID outside the lists, stops it (nothing is guessed).
signcheck  With --pilot, --plus and --minus: the pilot rule of plan 19-6. The pilot people are processed in two new roots, one
           with each sign and the same eddy and FSL version (manifests/fieldmap19.json of each root); for each person nmi_mag_corr
           of the +1 root (registration of the corrected mean b0 to the field-map magnitude) is compared with that of the -1
           root. Only when one sign is higher for every pilot person and that sign is the expected one is it fixed; the sign
           record (pipeline.FMAP_SIGN_RECORD, with the eddy and the FSL version) is then written beside the pilot list, where
           orchestrate.py looks for it before the main run. Everything else stops without choosing: a split, a tie, a pilot
           session missing or failed, of the other sign or not on the field-map path, the two roots on another eddy or FSL
           version, or all higher for the sign opposite to the expected one. The rule reads nmi_mag_corr only; the counts closer
           than uncorrected are printed beside it as description, never as a gate.
           With one root (the main run; descriptive only): sessions by correction method (topup, field map) and, on the
           field-map path, those whose corrected mean b0 is closer to the magnitude than the uncorrected one.
branch     The fixed reading of the field-map run (plan 19-6): replication.analyse unchanged on the field-map results (the four
           readings and criteria of 19-4; it stops without the QC record, so exclusions are fixed before any diagnostic value);
           branch 1 when J and R1 both agree, 2 when the core contrast is readable otherwise, 3 when it is below N_CORE; the
           condition sentence only in branch 1 and only when the 95 % interval of log R_in of the negative control includes zero.
           Only on the main root (main_root): prepared from the sample list and processed with the sign the pilot fixed; a pilot
           root stops. Branch 0 (no main run) has no command: its two fixed sentences are NOT_RUN.
           The report holds the pre-written sentence with its numbers and the core-contrast n by correction method; the S19-c
           label and the abstract, highlight and conclusion wording do not change.
"""
from __future__ import annotations

import argparse
import collections
import json
import math
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import adni_analysis as A  # noqa: E402
import adni_common as C  # noqa: E402
import adni_constants as K  # noqa: E402
import adni_report as R  # noqa: E402
import pipeline as PL  # noqa: E402
import posthoc_checks as PC  # noqa: E402
import orchestrate as O  # noqa: E402
import replication as RE  # noqa: E402
import roi_plan as RP  # noqa: E402

PILOT_N = 3
SAMPLE_NAME, PILOT_NAME, IMAGEIDS_NAME = "fmap19_sample.json", "fmap19_pilot.json", "fmap19_imageids.txt"
ID_KINDS = {"main": "dwi", "rev": "dwi", "fmap": "field map", "t1": "t1", "flair": "flair"}   # plan_batches.kind → printed kind
SCRIPTS = ("fieldmap19.py", "replication.py", "adni_analysis.py", "posthoc_checks.py", "pipeline.py", "orchestrate.py")
METHODS = ("topup", "field map", "no correction")
SENTENCE = {
    1: "With field-map correction, the core values in the same participants were {d} ({lo} to {hi}) with an intra-neurite ratio "
       "of {rin}, and the core readings agreed with the first sample (exploratory).",
    2: "With field-map correction, the core values in the same participants were {d} ({lo} to {hi}) with an intra-neurite ratio "
       "of {rin}; the core readings still did not agree with the first sample (exploratory).",
    3: "Too few participants remained after field-map correction to read the diagnostic ({n}).",
}
CONDITION = ("This suggests that the b0 equation needs a distortion-corrected b0, which a lesion-free contrast can check "
             "(exploratory).")
NOT_RUN = {   # plan 19-6, branch 0: no main field-map run, so no corrected value is read; one of these two, nothing else
    "pilot rule": "The field-map diagnostic was not run: a pilot of three participants, under a rule fixed before processing, "
                  "did not settle the sign of the field map (exploratory).",
    "check": "The field-map diagnostic was not run: it stopped at a check fixed before processing, before any corrected value "
             "was seen (exploratory).",
}


def _finite(x) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)


def method_of(sess_dir) -> str:
    """Correction method of a finished session: «field map» (session.json fieldmap_path), «topup» (a reverse series, from
    session.json or ready.json), else «no correction»."""
    sj = C.read_json(pathlib.Path(sess_dir) / "session.json")
    sj = sj if isinstance(sj, dict) else {}
    if sj.get("fieldmap_path"):
        return "field map"
    rd = C.read_json(pathlib.Path(sess_dir) / "ready.json")
    has_rev = sj.get("has_rev") if "has_rev" in sj else (rd if isinstance(rd, dict) else {}).get("has_rev")
    return "topup" if has_rev else "no correction"


# ------------------------------------------------------------------------------------------------ sample and pilot
def sample_rows(results) -> tuple:
    """replication.analyse lines up to the protocol filter, unchanged in content and order: (kept rows, sample rows with their
    scanner model, protocol-filter counts, session folders by key)."""
    C.require_frozen(results)
    qcd = A.qc_decisions(results)
    if not qcd:
        raise SystemExit("Stopped: this stage needs the QC record (_analysis/QC_DONE.json); nothing was written.")
    an = pathlib.Path(results) / "_analysis"
    for name, stage in ((RP.OUT_NAME, "roi"), ("dx_match.csv", "dx"), (PC.OUT_NAME, "posthoc-checks session")):
        if not (an / name).exists():
            raise SystemExit(f"Stopped: the table of the {stage} stage does not exist yet; nothing was written.")
    rows = A.load_rows(results)
    facts = A.session_facts(results)
    for f in facts.values():                  # plan 19: E2 waived for the replication series, as replication.analyse
        f["has_rev"] = True
    _, kept = A.exclusion_steps(rows, facts, qcd)
    pc = A.positive_control([r for r in kept if RE._f(r.get("WMH_vox")) >= K.MIN_WMH_VOX])
    if not pc["passed"]:
        raise SystemExit("Stopped: the positive control failed (median MD of WMH is not above NAWM); nothing was written.")
    sess = {d.name: d for d in C.session_dirs(results)}
    filt, out = collections.Counter(), []
    for r in kept:
        ok, why = RE.protocol_ok(sess[r["key"]])
        if not ok:
            filt[why] += 1
            continue
        out.append(dict(r, model=why))
    return kept, out, filt, sess


def _pe(sess_dir) -> str:
    try:
        return PL.main_polarity(C.read_json(pathlib.Path(sess_dir) / "main.json") or {})
    except ValueError:
        return "unknown"


def sample(results) -> dict:
    """The replication sample (plan 19-4) as sorted session keys, with the counts the replication report gives, the processing
    batch and the phase-encoding direction (diffusion sidecar) of each key."""
    kept, rows, filt, sess = sample_rows(results)
    keys = sorted(r["key"] for r in rows)
    models = collections.Counter(r["model"] for r in rows)
    batch = {k: (C.read_json(sess[k] / "session.json") or {}).get("batch") for k in keys}
    return dict(keys=keys, n_kept=len(kept), n_sample=len(keys), models=dict(sorted(models.items())),
                filtered=dict(sorted(filt.items())), batch=batch, pe={k: _pe(sess[k]) for k in keys})


def pilot(keys, n: int = PILOT_N, seed: int = None) -> list:
    """n keys drawn from the sorted keys with the fixed seed; the same list gives the same draw."""
    import numpy as np
    keys = sorted(set(keys))
    if len(keys) < n:
        raise SystemExit("Stopped: the sample holds fewer keys than the pilot needs; nothing was written.")
    rng = np.random.default_rng(K.SEED if seed is None else seed)
    return sorted(rng.choice(keys, size=n, replace=False).tolist())


def expected_sign(pes) -> int:
    """The expected field sign of the pilot (pipeline.expected_field_sign of every phase-encoding direction); stops when a
    direction is unknown or the directions do not give one value."""
    try:
        signs = {PL.expected_field_sign(pe) for pe in pes}
    except ValueError:
        raise SystemExit("Stopped: a pilot session has no known phase-encoding direction; nothing was written.") from None
    if len(signs) != 1:
        raise SystemExit("Stopped: the pilot sessions do not give one expected field sign; nothing was written.")
    return signs.pop()


def imageids(keys, batch_plan) -> dict:
    """The IDA image IDs of the sample sessions, for one download of the whole field-map run (plan 19-6). Source: the replication's
    batch plan (plan_batches.py batches<tag>.json: batch, participant, scan date and the image IDs by kind) and the imageids lists
    beside it (imageids<tag>_NNN.txt). A participant's session key is rebuilt as orchestrate.session_key does (participant and
    scan date); every image ID of a sample session is kept, in the order of the batch lists: the diffusion series, the field-map
    series, the MPRAGE and the FLAIR (prepare needs the FLAIR to choose the session, the analysis chain needs both). Stops, with
    counts only, when a sample key has no entry in the plan or a kept ID is in none of the lists: the mapping is not guessed."""
    src = pathlib.Path(batch_plan)
    plan = C.read_json(src)
    if not src.name.startswith("batches") or not isinstance(plan, dict) or not plan:
        raise SystemExit("Stopped: the batch plan (plan_batches.py batches json) could not be read; nothing was written.")
    tag = src.stem[len("batches"):]
    lists = sorted(src.parent.glob(f"imageids{tag}_[0-9][0-9][0-9].txt"))
    if not lists:
        raise SystemExit("Stopped: no imageids list lies beside the batch plan; nothing was written.")
    listed = {x.strip() for f in lists for x in f.read_text(encoding="utf-8").split(",") if x.strip()}
    want, found, ids, seen, kinds, no_fmap = set(keys), set(), [], set(), collections.Counter(), 0
    for b in sorted(plan):
        for subj, rec in (plan[b] or {}).items():
            key = O.session_key(dict(_subject=subj, _session=(subj, (rec or {}).get("date"))))
            if key not in want or key in found:
                continue
            found.add(key)
            imgs = [(str(w), str(i).strip()) for w, i in rec.get("images") or []]
            no_fmap += not any(w == "fmap" for w, _ in imgs)
            for w, i in imgs:
                if i not in seen:
                    seen.add(i)
                    ids.append(i)
                    kinds[ID_KINDS.get(w, "other")] += 1
    if want - found:
        raise SystemExit(f"Stopped: {len(want - found)} of {len(want)} sample sessions have no entry in the batch plan (participant "
                         "and scan date); the image-ID list cannot be rebuilt; nothing was written.")
    unlisted = sum(1 for i in ids if i not in listed)
    if unlisted:
        raise SystemExit(f"Stopped: {unlisted} image IDs of the batch plan are in none of its imageids lists; nothing was written.")
    return dict(ids=ids, sessions=len(found), kinds={k: kinds[k] for k in ("dwi", "field map", "t1", "flair", "other")},
                without_fieldmap=no_fmap)


# ------------------------------------------------------------------------------------------------ sign check
def _results_dir(root) -> pathlib.Path:
    root = pathlib.Path(root)
    res = root / "results" if (root / "results").is_dir() else root
    if not res.is_dir():
        raise SystemExit("Stopped: the folder does not exist.")
    return res


def _root_mark(root) -> dict:
    res = _results_dir(root)
    rec = C.read_json(res.parent / "manifests" / PL.FMAP_MARK)
    return rec if isinstance(rec, dict) else {}


def main_root(results) -> dict:
    """Plan 19-6: the reading is made only on the main field-map root, the one prepared from the sample list (fieldmap19.py
    sample) and processed with --fieldmap and the sign the pilot fixed (the sign record beside the list, with the same eddy and
    FSL version). A pilot root, a root without the mark, or a sign, eddy or FSL version that differs from the record stops."""
    rec = _root_mark(results)
    keys = rec.get("keys") or {}
    lst = pathlib.Path(keys["list"]) if keys.get("list") else None
    lj = C.read_json(lst) if lst else None
    sr = C.read_json(lst.parent / PL.FMAP_SIGN_RECORD) if lst else None
    ok = (keys.get("role") == "main" and isinstance(lj, dict) and "n_sample" in lj and rec.get("field_sign") in (1, -1)
          and isinstance(sr, dict) and sr.get("field_sign") == rec.get("field_sign")
          and (sr.get("eddy"), sr.get("fsl_version")) == (rec.get("eddy"), rec.get("fsl_version")))
    if not ok:
        raise SystemExit("Stopped: the reading needs the main field-map root (prepared from the sample list and processed with "
                         "the sign the pilot fixed); nothing was written.")
    return rec


def signcheck(root) -> dict:
    """Descriptive counts of one root (the main run): finished sessions by correction method, those on the field-map path with
    both NMI values and, of these, those whose corrected mean b0 is closer to the field-map magnitude than the uncorrected one,
    and the field signs. Not a gate."""
    res = _results_dir(root)
    seen, n, closer, signs, by = 0, 0, 0, collections.Counter(), collections.Counter()
    for d in sorted(p for p in res.iterdir() if p.is_dir() and not p.name.startswith("_")):
        sj = C.read_json(d / "session.json")
        if not isinstance(sj, dict):
            continue
        seen += 1
        by[method_of(d)] += 1
        if sj.get("fieldmap"):
            signs[sj.get("field_sign")] += 1
        q = sj.get("qc") or {}
        if sj.get("fieldmap_path") and _finite(q.get("nmi_mag_uncorr")) and _finite(q.get("nmi_mag_corr")):
            n += 1
            closer += q["nmi_mag_corr"] > q["nmi_mag_uncorr"]
    return dict(sessions=seen, by_method={m: by[m] for m in METHODS}, fieldmap_path=n, closer=closer, signs=dict(signs))


def pilot_values(root, keys, sign: int) -> dict:
    """nmi_mag_corr of each pilot key in a pilot root processed with `sign`, or why it has none: «missing» (not finished or
    failed), «other sign», «wrong path» (not on the field-map path, e.g. topup), «no value». Reads nothing else of the QC."""
    res = _results_dir(root)
    out = {}
    for k in sorted(set(keys)):
        sj = C.read_json(res / k / "session.json")
        if not isinstance(sj, dict) or sj.get("status") != "done":
            out[k] = "missing"
        elif sj.get("fieldmap") is not True or sj.get("field_sign") != sign:
            out[k] = "other sign"
        elif sj.get("fieldmap_path") is not True:
            out[k] = "wrong path"
        else:
            c = (sj.get("qc") or {}).get("nmi_mag_corr")
            out[k] = c if _finite(c) else "no value"
    return out


def pair_rule(plus: dict, minus: dict, expected: int) -> dict:
    """Plan 19-6 pilot rule from pilot_values of the +1 root and of the -1 root. The sign that is higher (nmi_mag_corr) for every
    pilot key is fixed only when it is the expected sign; a tie is not higher. Each other outcome stops without choosing and is
    named: pilot sessions without a value (missing, other sign, wrong path, no value), a tie, a split, no pilot key, all higher
    for the sign opposite to the expected one. No threshold and no majority."""
    keys = sorted(set(plus) | set(minus))
    why = collections.Counter(v for d in (plus, minus) for k in keys for v in [d.get(k, "missing")] if not _finite(v))
    usable = [k for k in keys if _finite(plus.get(k)) and _finite(minus.get(k))]
    hp = sum(1 for k in usable if plus[k] > minus[k])
    hm = sum(1 for k in usable if minus[k] > plus[k])
    out = dict(pilot=len(keys), expected_sign=expected, plus_higher=hp, minus_higher=hm, ties=len(usable) - hp - hm,
               **{w.replace(" ", "_"): why[w] for w in ("missing", "other sign", "wrong path", "no value")})
    if expected not in (1, -1):
        out["rule"] = "stop and report (no expected sign)"
    elif not keys:
        out["rule"] = "stop and report (no pilot key)"
    elif len(usable) < len(keys):
        out["rule"] = "stop and report (pilot sessions without a value: " + "; ".join(
            f"{w} {why[w]}" for w in ("missing", "other sign", "wrong path", "no value") if why[w]) + ")"
    elif hp == len(keys) or hm == len(keys):
        s = 1 if hp == len(keys) else -1
        out["rule"] = (f"sign {s:+d} fixed (the expected sign)" if s == expected else
                       f"stop and report (sign {s:+d} higher for every pilot person, opposite to the expected sign {expected:+d})")
        out["fixed"] = s if s == expected else None
    elif out["ties"]:
        out["rule"] = f"stop and report (a tie: +1 higher {hp}, -1 higher {hm}, equal {out['ties']})"
    else:
        out["rule"] = f"stop and report (a split: +1 higher {hp}, -1 higher {hm})"
    out.setdefault("fixed", None)
    return out


def signpair(keys, plus_root, minus_root, expected: int) -> dict:
    """The pilot rule on the two pilot roots (same eddy and FSL version required), with the descriptive closer-than-uncorrected
    counts of each root beside it."""
    if _results_dir(plus_root).resolve() == _results_dir(minus_root).resolve():
        raise SystemExit("Stopped: --plus and --minus name the same root.")
    mp, mm = _root_mark(plus_root), _root_mark(minus_root)
    if mp.get("field_sign") != 1 or mm.get("field_sign") != -1:
        raise SystemExit("Stopped: --plus must be the root processed with +1 and --minus the one with -1 (manifests/"
                         f"{PL.FMAP_MARK}).")
    if not mp.get("eddy") or (mp.get("eddy"), mp.get("fsl_version")) != (mm.get("eddy"), mm.get("fsl_version")):
        raise SystemExit("Stopped: the two pilot roots were processed with another eddy or FSL version; the pilot is not read.")
    out = pair_rule(pilot_values(plus_root, keys, 1), pilot_values(minus_root, keys, -1), expected)
    out.update(eddy=mp["eddy"], fsl_version=mp.get("fsl_version"))
    for tag, root in (("plus", plus_root), ("minus", minus_root)):
        res, n, closer = _results_dir(root), 0, 0
        for k in sorted(set(keys)):
            sj = C.read_json(res / k / "session.json")
            q = (sj.get("qc") or {}) if isinstance(sj, dict) else {}
            if isinstance(sj, dict) and sj.get("fieldmap_path") and _finite(q.get("nmi_mag_uncorr")) \
                    and _finite(q.get("nmi_mag_corr")):
                n += 1
                closer += q["nmi_mag_corr"] > q["nmi_mag_uncorr"]
        out[f"{tag}_closer"], out[f"{tag}_measured"] = closer, n
    return out


# ------------------------------------------------------------------------------------------------ fixed reading (branch)
def branch(res: dict) -> dict:
    """Branch of plan 19-6 from replication.analyse's result: 3 when the core contrast is too few to read, 1 when J and R1 both
    agree, else 2; the condition sentence only in branch 1 when the negative control's log R_in 95 % interval includes zero."""
    rd = res.get("readings") or {}
    j, r1 = rd.get("J") or {}, rd.get("R1") or {}
    if j.get("value", "too few to read") == "too few to read":
        b = 3
    elif j.get("agrees") is True and r1.get("agrees") is True:
        b = 1
    else:
        b = 2
    neg = ((res.get("contrasts") or {}).get("negctrl") or {}).get("q", {}).get("lRin")
    cond = bool(b == 1 and neg and _finite(neg.get("lo")) and _finite(neg.get("hi")) and neg["lo"] <= 0.0 <= neg["hi"])
    return dict(branch=b, condition=cond)


def core_by_method(results) -> dict:
    """The participants of the core contrast of replication.analyse (the same selection: posthoc-checks session row «ok», a
    centre, at least MIN_WMH_VOX core voxels, contrast values) counted by correction method."""
    _, rows, _, sess = sample_rows(results)
    pt = {r["key"]: r for r in PC.read_table(results)}
    w, n = RE.CONTRASTS["core"]
    by = collections.Counter()
    for r in rows:
        p = pt.get(r["key"])
        if not p or p.get("status") != "ok" or not r.get("centre") or RE._f(p.get(f"{w}_vox")) < K.MIN_WMH_VOX:
            continue
        if PC.contrast_values(p, w, n) is None:
            continue
        by[method_of(sess[r["key"]])] += 1
    return {m: by[m] for m in METHODS}


def sentence(res: dict, br: dict) -> str:
    core = (res.get("contrasts") or {}).get("core") or {}
    if br["branch"] == 3:
        return SENTENCE[3].format(n=R.cnt(core.get("n", 0)))
    d, r = core["q"]["delta"], core["q"]["lRin"]
    return SENTENCE[br["branch"]].format(d=R.num(d["mean"]), lo=R.num(d["lo"]), hi=R.num(d["hi"]), rin=R.num(math.exp(r["mean"])))


def render(res: dict, br: dict, by_method: dict = None) -> str:
    sid = "; ".join(f"{n} {C.script_id(HERE / n)}" for n in SCRIPTS if (HERE / n).exists())
    rd = res.get("readings") or {}
    yn = {True: "yes", False: "no", None: "not read"}
    neg = ((res.get("contrasts") or {}).get("negctrl") or {}).get("q", {}).get("lRin")
    n_core = ((res.get("contrasts") or {}).get("core") or {}).get("n", 0)
    out = ["# ADNI field-map diagnostic of the replication (plan 19-5; reading fixed in plan 19-6; exploratory)", "",
           f"Scripts (sha256 starts): {sid}.", "",
           "The replication readings of plan 19-4 were computed unchanged (replication.py) on the results of the same participants "
           "processed with field-map distortion correction. The S19-c label of the replication and the wording of the abstract, "
           "highlights and conclusion do not change, and this diagnostic is not used to raise the lesion-core claim again. "
           "Its values go to the supplement and one main-text sentence only, never into a figure.", "",
           f"Field-map sample {R.cnt(res.get('n_sample', 0))}; core contrast {R.cnt(n_core)}."]
    out += [""] + R.table(["reading", "agrees with the original sample"],
                          [(k, yn[(rd.get(k) or {}).get("agrees")]) for k in ("J", "R1", "R3", "R4")])
    if neg:
        out += [f"Negative control log R_in, 95 % interval {R.iv(neg['lo'], neg['hi'])}; includes zero: "
                f"{'yes' if _finite(neg['lo']) and _finite(neg['hi']) and neg['lo'] <= 0 <= neg['hi'] else 'no'}.", ""]
    out += [f"Branch {br['branch']} of plan 19-6.", "", f"Pre-written sentence: {sentence(res, br)}", ""]
    if by_method is not None:
        out += [f"Core contrast n {R.cnt(n_core)} by correction method: topup {R.cnt(by_method['topup'])}; field map "
                f"{R.cnt(by_method['field map'])}" + (f"; no correction {R.cnt(by_method['no correction'])}"
                                                      if by_method["no correction"] else "") + ".", ""]
    out += [f"Condition sentence: {CONDITION if br['condition'] else 'not used (branch 1 with the negative-control interval including zero only).'}",
            ""]
    return "\n".join(out) + "\n"


# ------------------------------------------------------------------------------------------------ command line
def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=("sample", "pilot", "imageids", "signcheck", "branch"))
    ap.add_argument("path", nargs="?")
    ap.add_argument("--out")
    ap.add_argument("--plan", help="imageids: the replication's batch plan (plan_batches.py batches json, its imageids lists beside it)")
    ap.add_argument("--pilot", help="signcheck: the pilot key list (fieldmap19.py pilot); needs --plus and --minus")
    ap.add_argument("--plus", help="signcheck: the pilot root processed with --field-sign +1")
    ap.add_argument("--minus", help="signcheck: the pilot root processed with --field-sign -1")
    a = ap.parse_args(argv)
    pair = a.command == "signcheck" and any(x is not None for x in (a.pilot, a.plus, a.minus))
    if pair and (a.path is not None or None in (a.pilot, a.plus, a.minus)):
        ap.error("the pilot rule takes --pilot, --plus and --minus (both pilot roots) and no folder")
    if not pair and a.path is None:
        ap.error(f"{a.command} needs a folder or file")
    try:
        if a.command == "sample":
            if not a.out:
                ap.error("sample needs --out inside the results folder")
            out = C.inside_zone(a.out, a.path)
            s = sample(a.path)
            s["scripts"] = {n: C.script_id(HERE / n) for n in SCRIPTS if (HERE / n).exists()}
            out.parent.mkdir(parents=True, exist_ok=True)
            C.atomic_write(out, json.dumps(s, indent=1))
            print(f"sample {s['n_sample']}" + (" (" + "; ".join(f"{m} {c}" for m, c in s["models"].items()) + ")" if s["models"] else "")
                  + (f"; left out by the protocol filter: " + "; ".join(f"{w} {c}" for w, c in s["filtered"].items())
                     if s["filtered"] else ""))
        elif a.command == "pilot":
            src = pathlib.Path(a.path)
            d = C.read_json(src)
            keys = d.get("keys") if isinstance(d, dict) else None
            if not keys:
                raise SystemExit("Stopped: the sample list holds no key; nothing was written.")
            out = C.inside_zone(a.out or src.parent / PILOT_NAME, src.parent)
            pick = pilot(keys)
            pes = [(d.get("pe") or {}).get(k, "unknown") for k in pick]
            exp = expected_sign(pes)
            batches = sorted({(d.get("batch") or {}).get(k) for k in pick} - {None})
            C.atomic_write(out, json.dumps(dict(keys=pick, n=len(pick), seed=K.SEED, sample_n=len(set(keys)), batches=batches,
                                                expected_sign=exp, pe=dict(collections.Counter(pes))), indent=1))
            print(f"pilot {len(pick)} (from {len(batches)} processing batches of the replication run); expected field sign "
                  f"{exp:+d} (plan 19-6)")
        elif a.command == "imageids":
            if not a.plan:
                ap.error("imageids needs --plan (the replication's batch plan)")
            src = pathlib.Path(a.path)
            d = C.read_json(src)
            keys = d.get("keys") if isinstance(d, dict) else None
            if not keys:
                raise SystemExit("Stopped: the sample list holds no key; nothing was written.")
            out = C.inside_zone(a.out or src.parent / IMAGEIDS_NAME, src.parent)
            r = imageids(keys, a.plan)
            C.atomic_write(out, ",".join(r["ids"]) + "\n")
            kd = r["kinds"]
            print(f"image ids {len(r['ids'])} (dwi {kd['dwi']}; field map {kd['field map']}; t1 {kd['t1']}; flair {kd['flair']}"
                  + (f"; other {kd['other']}" if kd["other"] else "") + f"); sessions {r['sessions']}; sessions without a "
                  f"field-map id {r['without_fieldmap']}")
        elif a.command == "signcheck" and pair:
            pk = C.read_json(a.pilot)
            keys = set(pk.get("keys") or []) if isinstance(pk, dict) else set()
            if not keys:
                raise SystemExit("Stopped: the pilot list holds no key.")
            if pk.get("expected_sign") not in (1, -1):
                raise SystemExit("Stopped: the pilot list holds no expected sign (fieldmap19.py pilot writes it).")
            c = signpair(keys, a.plus, a.minus, pk["expected_sign"])
            print(f"signcheck (pilot pair, {c['eddy']}): pilot participants {c['pilot']}; expected sign {c['expected_sign']:+d}; "
                  f"+1 higher {c['plus_higher']}; -1 higher {c['minus_higher']}; ties {c['ties']}; missing or failed "
                  f"{c['missing']}; other sign {c['other_sign']}; not on the field-map path {c['wrong_path']}; no value "
                  f"{c['no_value']}.")
            print(f"descriptive only: closer than uncorrected {c['plus_closer']} of {c['plus_measured']} with +1, "
                  f"{c['minus_closer']} of {c['minus_measured']} with -1.")
            print(f"pilot rule (plan 19-6): {c['rule']}.")
            if c["fixed"] in (1, -1):
                rec = pathlib.Path(a.pilot).parent / PL.FMAP_SIGN_RECORD
                C.atomic_write(rec, json.dumps(dict(field_sign=c["fixed"], expected_sign=c["expected_sign"], eddy=c["eddy"],
                                                    fsl_version=c["fsl_version"], pilot_n=c["pilot"], rule=c["rule"]), indent=1))
                print("sign record written beside the pilot list.")
        elif a.command == "signcheck":
            c = signcheck(a.path)
            sg = "; ".join(f"field sign {s:+d} {n}" if isinstance(s, int) else f"field sign unknown {n}"
                           for s, n in sorted(c["signs"].items(), key=lambda x: str(x[0]))) or "no field-map session"
            bm = c["by_method"]
            print(f"signcheck: sessions {c['sessions']}; by correction method topup {bm['topup']}, field map {bm['field map']}"
                  + (f", no correction {bm['no correction']}" if bm["no correction"] else "")
                  + f"; on the field-map path with both NMI values {c['fieldmap_path']}; corrected b0 closer to the magnitude "
                  f"{c['closer']}; {sg} (descriptive only).")
        else:
            if not a.out:
                ap.error("branch needs --out in the share folder")
            C.require_frozen(a.path)
            C.outside_zone(a.out, a.path)
            main_root(a.path)                            # the main root only: not a pilot root, the sign the pilot fixed
            res = RE.analyse(a.path, True)             # stops without the QC record (eye check and qc-record come first)
            br = branch(res)
            R.write(render(res, br, core_by_method(a.path)), a.out, a.path, keys=[d.name for d in C.session_dirs(a.path)])
            print(f"Field-map diagnostic written: branch {br['branch']}; condition sentence {'yes' if br['condition'] else 'no'}.")
    except SystemExit:
        raise
    except Exception as e:                                   # never echo the message: it may contain a path or a value
        raise SystemExit(f"Stopped with an internal error of type {type(e).__name__}; nothing was written.") from None


if __name__ == "__main__":
    main()
