"""Analysis stages of the plan after ROI values: registration flags, QC record, exclusions, the families H1-H6, sensitivities
S1-S9, exploration, and the result dictionary that adni_report.py turns into the tables T1-T9 (ANALYSIS_PLAN sections 3, 5, 9-12).

Everything here is participant-level and stays in the data zone; the result dictionary holds group numbers only (n below K_CELL are
masked by adni_report). The stages that read values (qc_values, results) refuse before the freeze (adni_common.require_frozen);
the results stage also needs the QC record (QC_DONE.json) and a passed positive control (plan 5-4).

Files read (inside results/): <key>/{b0,mask,NDI,ODI,FWF,FA,MD,flair,t1}.nii.gz, main.json, ready.json, qc.json, segment.json (wmh/),
register_qc.json (wmh/), roi/roi_masks.json; _analysis/{roi_table.csv, dx_match.csv, QC_DONE.json, reg_flags.json}.
"""
from __future__ import annotations

import csv
import json
import math
import pathlib
import statistics
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import adni_common as C  # noqa: E402
import adni_constants as K  # noqa: E402
import adni_stats as S  # noqa: E402
import adni_tier as T  # noqa: E402
import protocol_summary as P  # noqa: E402
import roi_plan as RP  # noqa: E402

import numpy as np  # noqa: E402

DX_NAME = {1: "CN", 2: "MCI", 3: "Dementia", 0: "no diagnosis"}
FILES_E1 = ("b0.nii.gz", "mask.nii.gz", "NDI.nii.gz", "ODI.nii.gz", "FWF.nii.gz", "FA.nii.gz", "MD.nii.gz", "flair.nii.gz",
            "t1.nii.gz", "main.json", "ready.json")
SYNTHSEG_WM_COL = "general white matter"            # QC item of SynthSeg (plan E4; the column name is checked in plan section 16)
FAMILIES = {"H1": ("within", "x", -1, "primary"), "H2": ("Dementia", "x", -1, "primary"), "H3": ("within", "lf", +1, "secondary"),
            "H4": ("Dementia", "lf", +1, "secondary"), "H5": ("MCI", "x", -1, "secondary"), "H6": ("MCI", "lf", +1, "secondary")}
LEVEL = {"primary": K.CI_PRIMARY, "secondary": K.CI_SECONDARY}


def _f(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return float("nan")
    return v


def _read_csv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


# ------------------------------------------------------------------------------------------------ per-session facts and exclusions
def session_facts(results) -> dict:
    """key -> flags and numbers that the exclusions E1-E7 need. No value is printed anywhere."""
    out = {}
    for d in C.session_dirs(results):
        rd, qc = C.read_json(d / "ready.json") or {}, C.read_json(d / "qc.json") or {}
        seg, rq = C.read_json(d / "wmh" / "segment.json") or {}, C.read_json(d / "wmh" / "register_qc.json") or {}
        rm = C.read_json(d / "roi" / "roi_masks.json") or {}
        sw = (C.read_json(d / "main.json") or {}).get("SoftwareVersions", "")
        qwm = (seg.get("synthseg_qc") or {}).get(SYNTHSEG_WM_COL)
        out[d.name] = dict(files=all((d / f).exists() for f in FILES_E1), has_rev=bool(rd.get("has_rev")),
                           motion=qc.get("motion_rel_mean"), seg_done=seg.get("status") == "done", qc_wm=qwm,
                           masks_done=rm.get("status") == "done", reg_pass=bool(rq.get("pass")) and rq.get("status") == "done",
                           reg_cost=reg_cost(rq), software=str(sw))
    return out


def reg_cost(rq: dict):
    """The automatic registration metric of plan 5-3: the BBR cost; for a normmi-only run 2 - NMI (lower is better)."""
    if not rq or rq.get("status") != "done":
        return None
    return rq["bbr_cost"] if "bbr_cost" in rq else 2.0 - rq["nmi"]


def qc_decisions(results) -> dict:
    return C.read_json(pathlib.Path(results) / "_analysis" / "QC_DONE.json") or {}


def exclusion_steps(rows, facts, qcd) -> tuple:
    """Plan 3-2 in order. rows: roi_table rows (dicts) with .dx added. Returns (steps, kept rows); a step is
    (code, text, {dx name: remaining count}). Each rule is applied to what the earlier rules left."""
    failed_eye = set(qcd.get("failed_keys", []))
    rules = [("E1", "failed, or an input file missing", lambda r, f: f["files"]),
             ("E2", "no reverse phase-encoding series", lambda r, f: f["has_rev"]),
             ("E3", f"mean relative motion above {K.MOTION_REL_MAX:g} mm",
              lambda r, f: f["motion"] is not None and f["motion"] <= K.MOTION_REL_MAX),
             ("E4", f"SynthSeg failed or white-matter QC score below {K.SYNTHSEG_QC_MIN:g}",
              lambda r, f: f["seg_done"] and f["qc_wm"] is not None and f["qc_wm"] >= K.SYNTHSEG_QC_MIN),
             ("E5", "WMH tool output missing or grids differ", lambda r, f: f["masks_done"]),
             ("E6", "registration QC failed", lambda r, f: f["reg_pass"] and r["key"] not in failed_eye),
             ("E7", f"brain mask covers under {K.MASK_COVER_MIN:g} of the carried white matter",
              lambda r, f: _f(r.get("cover_wm")) >= K.MASK_COVER_MIN),
             ("E8", f"NAWM under {K.MIN_NAWM_VOX} diffusion voxels", lambda r, f: _f(r.get("NAWM_vox")) >= K.MIN_NAWM_VOX)]
    steps, cur = [], list(rows)
    count = lambda rs: {n: sum(1 for r in rs if r["dx"] == c) for c, n in DX_NAME.items()}  # noqa: E731
    steps.append(("start", "sessions in the results folder", count(cur)))
    for code, text, ok in rules:
        cur = [r for r in cur if ok(r, facts.get(r["key"], {}))]
        steps.append((code, text, count(cur)))
    return steps, cur


def load_rows(results) -> list:
    """roi_table rows with the diagnosis table joined (dx 0 = none) and the covariates; all participant-level, in the zone."""
    rows = _read_csv(pathlib.Path(results) / "_analysis" / RP.OUT_NAME)
    dxp = pathlib.Path(results) / "_analysis" / "dx_match.csv"
    dx = {r["key"]: r for r in _read_csv(dxp)} if dxp.exists() else {}
    for r in rows:
        e = dx.get(r["key"], {})
        r["dx"] = int(e["diagnosis"]) if e.get("diagnosis") else 0
        r["age"], r["sex"], r["centre"] = _f(e.get("age")), _f(e.get("sex")), e.get("centre", "") or ""
    return rows


# ------------------------------------------------------------------------------------------------ registration flags and QC record
def flag_registration(rows, facts, seed: int = None) -> dict:
    """Plan 5-3 (1) and the random sample of (2): per scanner group, a session is flagged when its cost exceeds the group median
    plus REG_FLAG_Z times 1.4826 MAD; then REG_RANDOM_N unflagged sessions are drawn with the fixed SEED (sorted keys, so the draw
    does not depend on the order of the folders). No diagnosis enters. Returns {"flagged": [...], "random": [...]}."""
    seed = K.SEED if seed is None else seed
    flagged = []
    by = {}
    for r in rows:
        c = facts.get(r["key"], {}).get("reg_cost")
        if c is not None:
            by.setdefault(r.get("group", ""), []).append((r["key"], c))
    for lst in by.values():
        v = np.array([c for _, c in lst])
        med = float(np.median(v))
        mad = float(np.median(np.abs(v - med))) * 1.4826
        flagged += [k for k, c in lst if c > med + K.REG_FLAG_Z * mad and mad > 0]
    rest = sorted(k for lst in by.values() for k, _ in lst if k not in set(flagged))
    rng = np.random.default_rng(seed)
    pick = sorted(rng.choice(rest, size=min(K.REG_RANDOM_N, len(rest)), replace=False).tolist()) if rest else []
    return dict(flagged=sorted(flagged), random=pick)


def record_eye_check(results, decisions_csv) -> dict:
    """Make _analysis/QC_DONE.json from the author's eye-check table (columns key, pass with 1 or 0; text only, no screen capture).
    Every key of reg_flags.json must be there. The record holds counts and the keys that failed (zone only)."""
    flags = C.read_json(pathlib.Path(results) / "_analysis" / "reg_flags.json")
    if not flags:
        raise SystemExit("Stopped: _analysis/reg_flags.json does not exist yet; run the qc stage first.")
    dec = {r["key"]: r["pass"].strip() for r in _read_csv(decisions_csv)}
    need = set(flags["flagged"]) | set(flags["random"])
    if not need <= set(dec) or any(v not in ("0", "1") for v in dec.values()):
        raise SystemExit("Stopped: the eye-check table must give pass = 1 or 0 for every flagged and every random key.")
    rand_fail = sum(1 for k in flags["random"] if dec[k] == "0")
    prev = (C.read_json(pathlib.Path(results) / "_analysis" / "QC_DONE.json") or {}).get("rounds", [])
    rec = dict(eye_checked=len(need), flagged=len(flags["flagged"]), random_checked=len(flags["random"]), random_fail=rand_fail,
               method_failed=rand_fail > K.REG_RANDOM_FAIL_MAX, failed_keys=sorted(k for k in need if dec[k] == "0"),
               rounds=prev + [dict(random_checked=len(flags["random"]), random_fail=rand_fail)])
    C.atomic_write(pathlib.Path(results) / "_analysis" / "QC_DONE.json", json.dumps(rec, indent=1))
    return {k: v for k, v in rec.items() if k != "failed_keys"}


# ------------------------------------------------------------------------------------------------ positive control and UCD agreement
def positive_control(rows) -> dict:
    """Plan 5-4: median within-person MD difference WMH - NAWM; at or below zero means a registration or ROI error."""
    d = [_f(r.get("WMH_MD")) - _f(r.get("NAWM_MD")) for r in rows]
    d = [x for x in d if math.isfinite(x)]
    med = float(np.median(d)) if d else float("nan")
    return dict(n=len(d), median_md_diff=med, passed=bool(d) and med > 0)


UCD_DATE = ("examdate", "scandate", "visdate", "acq date", "date")
UCD_VOL = ("total_wmh", "total wmh")


def read_ucd(path) -> dict:
    """(rid, date) -> TOTAL_WMH from the UC Davis table (column names are aliases; the author checks them against the header)."""
    import dx_match as D
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rd = csv.DictReader(fh)
        h = rd.fieldnames or []
        cr, cd, cv = D._col(h, ("rid",)), D._col(h, UCD_DATE), D._col(h, UCD_VOL)
        if not (cr and cd and cv):
            raise SystemExit("Stopped: the UC Davis table lacks RID, a scan date column or TOTAL_WMH.")
        out = {}
        for r in rd:
            try:
                out[(int(float(r[cr])), D.parse_date(r[cd]))] = float(r[cv])
            except (TypeError, ValueError):
                pass
    return out


def ucd_check(rows, keymap, ucd) -> dict:
    """Plan 4-2: tool volumes against TOTAL_WMH for the sessions with a matching row (same participant and scan date); the fixed
    rule for the roles of the tools. Returns a dict of group-level numbers only."""
    import dx_match as D
    km = C.read_json(keymap) or {}
    a, b, ref = [], [], []
    for r in rows:
        e = km.get(r["key"]) or {}
        v = ucd.get((D.rid_of(e.get("subject")), D.parse_date(e.get("date"))))
        if v is not None and math.isfinite(_f(r.get("wmh_flair_ml"))):
            a.append(_f(r["wmh_flair_ml"]))
            b.append(_f(r.get("wmh_other_flair_ml")))
            ref.append(v)
    out = dict(n_matched=len(ref))
    if len(ref) < 20:
        out["verdict"] = "agreement cannot be checked"
        return out
    out["main"] = S.ucd_agreement(a, ref)
    other_ok = all(math.isfinite(x) for x in b) and any(x > 0 for x in b)
    out["other"] = S.ucd_agreement(b, ref) if other_ok else None
    m = out["main"]["rho"]
    o = out["other"]["rho"] if out["other"] else float("nan")
    if m >= K.UCD_RHO_MIN:
        out["verdict"] = "keep roles"
    elif o >= K.UCD_RHO_MIN:
        out["verdict"] = "swap roles of the two tools"
    else:
        out["verdict"] = "WMH analyses (H1, H3, WMH exploration) become exploratory"
    return out


# ------------------------------------------------------------------------------------------------ one batch of the results stage
def _est(res: dict, level: float, pred: int, boot=None) -> dict:
    lo, hi = S.t_interval(res["est"], res["se"], res["df"], level)
    lo95, hi95 = S.t_interval(res["est"], res["se"], res["df"], K.CI_OTHER)
    out = dict(est=res["est"], se=res["se"], lo=lo, hi=hi, lo95=lo95, hi95=hi95, p=res.get("p", float("nan")), n=res["n"],
               G=res["G"], level=level, reading=S.direction_reading(lo, hi, pred))
    if boot:
        out["boot"] = boot
    return out


def _within(rows, wmh: str, nawm: str, key: str, min_vox: int, level: float, pred: int, boot: bool = False):
    """Contrast WMH - NAWM of coordinate `key` (x, lf, y, xv, lfv, or a map name) for the rows with at least min_vox WMH voxels."""
    sel = [r for r in rows if _f(r.get(f"{wmh}_vox")) >= min_vox and math.isfinite(_f(r.get(f"{wmh}_{key}")))
           and math.isfinite(_f(r.get(f"{nawm}_{key}"))) and r["centre"]]
    if len(sel) < K.K_CELL:
        return None
    d = np.array([_f(r[f"{wmh}_{key}"]) - _f(r[f"{nawm}_{key}"]) for r in sel])
    cl = np.array([r["centre"] for r in sel])
    res = S.mean_with_cr1(d, cl, level)
    out = _est(res, level, pred)
    out.update(median=res["median"], q1=res["q1"], q3=res["q3"], frac_neg=res["frac_neg"])
    if boot:
        out["boot"] = S.bootstrap_mean(d, cl, level)
    return out


def _group(rows, nawm: str, key: str, level: float, extra=None, centre_fe: bool = True, boot: bool = False) -> dict:
    """NAWM value of `key` on the group model; returns {"MCI": est dict, "Dementia": est dict} or {} when too few are complete."""
    sel = [r for r in rows if r["dx"] in (1, 2, 3) and all(math.isfinite(_f(r.get(c))) for c in (f"{nawm}_{key}", "age", "sex"))
           and r["centre"]]
    cnt = {c: sum(1 for r in sel if r["dx"] == c) for c in (1, 2, 3)}
    if len(sel) < K.K_CELL or cnt[1] < 1:
        return {}
    v = np.array([_f(r[f"{nawm}_{key}"]) for r in sel])
    age = np.array([_f(r["age"]) for r in sel])
    age = age - age.mean()
    sex = np.array([_f(r["sex"]) for r in sel])
    dx = np.array([r["dx"] for r in sel])
    cl = np.array([r["centre"] for r in sel])
    ex = np.column_stack([e(sel) for e in extra]) if extra else None
    res = S.group_contrasts(v, dx, age, sex, cl, ex, level, centre_fe)
    out = {}
    for name, c in (("MCI", 2), ("Dementia", 3)):
        if cnt[c] < K.K_CELL:
            continue
        xs = key in ("x", "xv")
        pred = FAMILIES["H5" if xs else "H6"][2] if name == "MCI" else FAMILIES["H2" if xs else "H4"][2]
        out[name] = _est(res[name], level, pred)
        out[name]["n_group"] = cnt[c]
    if boot and out:
        bb = S.bootstrap_group(v, dx, age, sex, cl, level)
        for name in out:
            out[name]["boot"] = bb[name]
    return out


def reference_table(te: float) -> dict:
    d = S.d_ref_table(te)
    return dict(H1={"lesion-level (T2,en x2.1 to x3.4, T2,in x1.02 to x0.77)": (d["lesion_small"], d["lesion_large"])},
                H2={"diffuse, extra-neurite compartment only": (d["diffuse_outer"], None),
                    "diffuse, both compartments": (d["diffuse_both"], None)})


def relaxation_rows(fam: dict, te: float, bulk_refs: dict = None) -> dict:
    """Plan 10-4 for H1, H2, H5: sensitivity value at the estimate and at both ends of the family interval, the size readings,
    and the alternative control-T2 values. Only for the x contrasts; nothing for FWF."""
    refs = reference_table(te)
    refs["H5"] = refs["H2"]
    out = {}
    for h in ("H1", "H2", "H5"):
        e = fam.get(h)
        if not e:
            continue
        sens = {name: S.sensitivity_value(v, te) for name, v in (("estimate", e["est"]), ("interval end far", min(e["lo"], e["hi"])),
                                                                  ("interval end near", max(e["lo"], e["hi"])))}
        rf = dict(refs[h])
        if bulk_refs and bulk_refs.get(h) is not None:
            pct = bulk_refs[h]
            rf["reported bulk T2 change (both compartments)"] = (S.d_for_scaling(te, 1 + pct / 100, 1 + pct / 100), None)
            a = S.bulk_to_outer_scaling(pct, K.TE_RANGE_FOR_BULK[0])
            rf["reported bulk T2 change (extra-neurite only)"] = (S.d_for_scaling(te, a, 1.0), None)
        ro = S.reading_for_contrast(e["lo"], e["hi"], FAMILIES[h][2], rf)
        row = dict(sens=sens, readings=ro, ratio_to_refs={k: (v[0] / e["est"] if e["est"] else float("nan")) for k, v in rf.items()},
                   alt=S.alt_assumptions(e["est"], te), has_bulk_ref=bool(bulk_refs and bulk_refs.get(h) is not None))
        if ro["direction"] == S.DISAGREE:
            row["inner_t2_ms"] = sens["estimate"]["inner_t2"]
        out[h] = row
    return out


def analyse_batch(rows, te: float, bulk_refs=None, boot: bool = True) -> dict:
    """rows: the sessions of one scanner group that passed E1-E8. Returns the plan's families, relaxation readings, sensitivities
    and exploration as nested dicts of numbers."""
    fam = {}
    for h, (kind, key, pred, family) in FAMILIES.items():
        lv = LEVEL[family]
        if kind == "within":
            e = _within(rows, "WMH", "NAWM", key, K.MIN_WMH_VOX, lv, pred, boot)
        else:
            e = _group(rows, "NAWM", key, lv, boot=False).get(kind)
        if e:
            fam[h] = e
    # descriptive companions on the raw scale (plan 9-1, 9-2): apparent NDI for the x contrasts, apparent FWF for the lf contrasts; the readings stay on the logit scale
    for h, e in fam.items():
        kind, key, pred, family = FAMILIES[h]
        rk = "NDI" if key == "x" else "FWF"
        r = (_within(rows, "WMH", "NAWM", rk, K.MIN_WMH_VOX, LEVEL[family], pred) if kind == "within"
             else _group(rows, "NAWM", rk, LEVEL[family]).get(kind))
        if r:
            e["raw"] = dict(var=rk, est=r["est"], lo=r["lo"], hi=r["hi"], n=r["n"])
    if boot:
        for key, hs in (("x", ("H5", "H2")), ("lf", ("H6", "H4"))):
            g = _group(rows, "NAWM", key, LEVEL["primary"] if key == "x" else LEVEL["secondary"], boot=True)
            for h, name in zip(hs, ("MCI", "Dementia")):
                if h in fam and name in g and "boot" in g[name]:
                    fam[h]["boot"] = g[name]["boot"]
    out = dict(te=te, n_rows=len(rows), families=fam, relaxation=relaxation_rows(fam, te, bulk_refs))
    if "H1" in fam:                                   # the point for the manuscript's nomogram (group level): TE, mean apparent NDI in NAWM and in WMH, logit difference
        used = [r for r in rows if _f(r.get("WMH_vox")) >= K.MIN_WMH_VOX and math.isfinite(_f(r.get("WMH_NDI"))) and math.isfinite(_f(r.get("NAWM_NDI")))]
        if len(used) >= K.K_CELL:
            h1 = fam["H1"]
            out["nomogram"] = dict(te=te, n=len(used), ndi_nawm_mean=float(np.mean([_f(r["NAWM_NDI"]) for r in used])),
                                   ndi_wmh_mean=float(np.mean([_f(r["WMH_NDI"]) for r in used])),
                                   d_logit=dict(est=h1["est"], lo=h1["lo"], hi=h1["hi"], level=h1["level"]))
    if "H1" in fam:                                   # plan 10-5 (draft 2): the band reading of the existing H1 interval; no FWF reading
        band = S.lesion_band(te)
        out["lesion_band"] = dict(band=band, reading=S.band_reading(fam["H1"]["lo"], fam["H1"]["hi"], band))

    # ---- sensitivities S1-S9 at the 95 % level; a flip of the direction reading is marked
    sens = []

    def add(code, h, e, note=""):
        if e:
            rd = S.direction_reading(e["lo95"], e["hi95"], FAMILIES[h][2])
            flipped = h in fam and {rd, fam[h]["reading"]} == {S.AGREE, S.DISAGREE}
            sens.append(dict(code=code, h=h, est=e["est"], lo=e["lo95"], hi=e["hi95"], n=e["n"], reading95=rd, flipped=bool(flipped),
                             note=note))
    for h in ("H1", "H3"):
        key = FAMILIES[h][1]
        for code, w, n, mv in (("S1", "WMH_alt", "NAWM", K.MIN_WMH_VOX), ("S2", "WMH_inter", "NAWM", K.MIN_WMH_VOX),
                               ("S3", "WMH", "NAWM6", K.MIN_WMH_VOX), ("S4", "WMH_core", "NAWM", K.MIN_WMH_VOX),
                               ("S9", "WMH", "NAWM", K.MIN_WMH_VOX_SENS)):
            add(code, h, _within(rows, w, n, key, mv, K.CI_OTHER, FAMILIES[h][2]))
        add("S5 periventricular", h, _within(rows, "WMH_pv", "NAWM_pv", key, K.MIN_WMH_VOX, K.CI_OTHER, FAMILIES[h][2]))
        add("S5 deep", h, _within(rows, "WMH_deep", "NAWM_deep", key, K.MIN_WMH_VOX, K.CI_OTHER, FAMILIES[h][2]))
        add("S7", h, _within(rows, "WMH", "NAWM", key + "v", K.MIN_WMH_VOX, K.CI_OTHER, FAMILIES[h][2]) if key in ("x", "lf") else None)
    mot = lambda rs: [_f(r.get("motion_rel")) for r in rs]  # noqa: E731
    lwmh = lambda rs: [math.log1p(max(_f(r.get("wmh_flair_ml")), 0.0)) for r in rs]  # noqa: E731
    for h in ("H2", "H4", "H5", "H6"):
        key, name = FAMILIES[h][1], FAMILIES[h][0]
        ok = [r for r in rows if math.isfinite(_f(r.get("motion_rel")))]
        add("S3", h, _group(rows, "NAWM6", key, K.CI_OTHER).get(name))
        add("S6", h, _group(ok, "NAWM", key, K.CI_OTHER, extra=[mot]).get(name))
        add("S7", h, _group(rows, "NAWM", key + "v", K.CI_OTHER).get(name) if key in ("x", "lf") else None)
        add("S8 log WMH volume", h, _group(rows, "NAWM", key, K.CI_OTHER, extra=[lwmh]).get(name))
        sw = sorted({r.get("software", "") for r in rows})
        if len(sw) > 1:
            cols = [(lambda rs, s=s: [1.0 if r.get("software", "") == s else 0.0 for r in rs]) for s in sw[1:]]
            add("S8 software version instead of centre", h, _group(rows, "NAWM", key, K.CI_OTHER, extra=cols, centre_fe=False).get(name))
    out["sensitivity"] = sens

    # ---- exploration (95 % intervals, no claim)
    exp = []
    for key in ("ODI", "FA", "MD", "y"):
        e = _within(rows, "WMH", "NAWM", key, K.MIN_WMH_VOX, K.CI_OTHER, 1)
        if e:
            exp.append(dict(what=f"WMH - NAWM, {key}", est=e["est"], lo=e["lo95"], hi=e["hi95"], n=e["n"]))
        for name, g in _group(rows, "NAWM", key, K.CI_OTHER).items():
            exp.append(dict(what=f"NAWM {key}, {name} - CN", est=g["est"], lo=g["lo95"], hi=g["hi95"], n=g["n"]))
    for key in ("x", "lf"):
        wrows = [r for r in rows if _f(r.get("WMH_vox")) >= K.MIN_WMH_VOX]
        for name, g in _group(wrows, "WMH", key, K.CI_OTHER).items():
            exp.append(dict(what=f"WMH {key} (WMH >= {K.MIN_WMH_VOX} voxels), {name} - CN", est=g["est"], lo=g["lo95"], hi=g["hi95"],
                            n=g["n"]))
        for dxc in (1, 2, 3):
            e = _within([r for r in rows if r["dx"] == dxc], "WMH", "NAWM", key, K.MIN_WMH_VOX, K.CI_OTHER, 1)
            if e:
                exp.append(dict(what=f"WMH - NAWM, {key}, within {DX_NAME[dxc]}", est=e["est"], lo=e["lo95"], hi=e["hi95"], n=e["n"]))
    vol = {}
    for dxc in (1, 2, 3):
        v = [_f(r.get("wmh_flair_ml")) for r in rows if r["dx"] == dxc and math.isfinite(_f(r.get("wmh_flair_ml")))]
        if len(v) >= K.K_CELL:
            vol[DX_NAME[dxc]] = dict(n=len(v), median=float(np.median(v)), q1=float(np.percentile(v, 25)), q3=float(np.percentile(v, 75)))
    out["exploration"] = exp
    out["wmh_volume_by_dx"] = vol
    return out


def roi_size_summary(rows) -> dict:
    """T5: ROI voxel counts (quartiles) and the number of ROI means touched by the clip."""
    out = {}
    for r_ in ("WMH", "NAWM"):
        v = [_f(r.get(f"{r_}_vox")) for r in rows]
        v = [x for x in v if math.isfinite(x)]
        if len(v) >= K.K_CELL:
            out[r_] = dict(n=len(v), median=float(np.median(v)), q1=float(np.percentile(v, 25)), q3=float(np.percentile(v, 75)))
        out[r_ + "_clipped"] = sum(1 for r in rows if _f(r.get(f"{r_}_clip")) == 1)
    return out


def exclusion_by_group(steps, k: int = None, threshold_pp: float = None) -> dict:
    """Plan 3-2 (draft 2): the share of each diagnostic group (CN, MCI, Dementia; not «no diagnosis») that the rules E1-E8 removed, from the first
    and the last row of the inclusion flow. A share is shown only when the starting count is at least K_CELL and the removed count is 0 or at
    least K_CELL (otherwise it would reveal a cell of 1-4). When two shares can be computed and the largest difference is EXCL_DIFF_PP
    percentage points or more, the proportions are said to differ; this is reported, not tested."""
    k = K.K_CELL if k is None else k
    thr = K.EXCL_DIFF_PP if threshold_pp is None else threshold_pp
    start, last = steps[0][2], steps[-1][2]
    rates, hidden = {}, []
    for g in ("CN", "MCI", "Dementia"):
        n0, n1 = start.get(g, 0), last.get(g, 0)
        gone = n0 - n1
        if n0 >= k and (gone == 0 or gone >= k):
            rates[g] = 100.0 * gone / n0
        else:
            hidden.append(g)
    diff = (max(rates.values()) - min(rates.values())) if len(rates) >= 2 else None
    differs = bool(diff is not None and diff >= thr - 1e-9)
    fmt = lambda r: f"{r:.1f}"  # noqa: E731
    shares = ", ".join(f"{g} {fmt(r)} %" for g, r in rates.items())
    if diff is None:
        text = ("The share of participants excluded could not be compared between the diagnostic groups because fewer than two groups have "
                "cell counts that may be shown.")
    elif differs:
        text = (f"The proportion of participants excluded by the rules differed between diagnostic groups by {thr:g} percentage points or more "
                f"(largest difference {fmt(diff)} points; {shares}); counts are in the inclusion flow. This is reported, not tested; a difference in "
                "who is excluded may bias the group contrasts.")
    else:
        text = (f"The proportion of participants excluded by the rules differed between diagnostic groups by less than {thr:g} percentage points "
                f"(largest difference {fmt(diff)} points; {shares}); counts are in the inclusion flow.")
    if hidden and diff is not None:
        text += " For " + ", ".join(hidden) + " the share is not shown because a count is below five."
    return dict(rates=rates, hidden=hidden, max_diff_pp=diff, differs=differs, threshold_pp=thr, text=text)


def snr_by_diagnosis(rows) -> dict:
    """Group-level median and quartiles of the b0 SNR proxy by diagnostic group (n of 5 or more only)."""
    out = {}
    for c in (1, 2, 3):
        v = [_f(r.get("snr_b0")) for r in rows if r["dx"] == c]
        v = [x for x in v if math.isfinite(x)]
        if len(v) >= K.K_CELL:
            out[DX_NAME[c]] = dict(n=len(v), median=float(np.median(v)), q1=float(np.percentile(v, 25)), q3=float(np.percentile(v, 75)))
    return out


def eligible_groups(results) -> list:
    recs, _ = T.load_records(results)
    return [g["label"] for g in T.assign_groups(recs)["groups"] if g["n"] >= P.MIN_GROUP], T.assign_groups(recs)["groups"]


def results_stage(results, bulk_refs=None, boot: bool = True, keymap=None, ucd_csv=None) -> dict:
    """The whole results stage: needs the freeze (or the synthetic dry run), QC_DONE with a method that did not fail, and the
    positive control. Returns the result dictionary (group numbers only)."""
    C.require_frozen(results)
    if bulk_refs is None:                              # draft 2, 10-4: the reported bulk T2 difference for the NAWM contrasts (Brandhofe 2021, derived 9.84 %)
        bulk_refs = {"H2": K.BULK_SVD_PCT, "H5": K.BULK_SVD_PCT}
    qcd = qc_decisions(results)
    if not qcd:
        raise SystemExit("Stopped: the results stage needs the QC record (_analysis/QC_DONE.json); nothing was run.")
    rows = load_rows(results)
    facts = session_facts(results)
    for r in rows:
        f = facts.get(r["key"], {})
        r["motion_rel"], r["software"] = f.get("motion"), f.get("software", "")
    steps, kept = exclusion_steps(rows, facts, qcd)
    pc = positive_control([r for r in kept if _f(r.get("WMH_vox")) >= K.MIN_WMH_VOX])
    if not pc["passed"]:
        raise SystemExit("Stopped: the positive control failed (median MD of WMH is not above NAWM); no NODDI result is produced.")
    labels, groups = eligible_groups(results)
    ucd = ucd_check(kept, keymap, read_ucd(ucd_csv)) if keymap and ucd_csv else None
    mo = [r["motion_rel"] for r in kept if r.get("motion_rel") is not None]
    qcs = {}
    if len(mo) >= K.K_CELL:
        qcs["relative motion (mm), median and quartiles"] = (f"{np.median(mo):.3f} [{np.percentile(mo, 25):.3f}, "
                                                             f"{np.percentile(mo, 75):.3f}]")
    qcs["eye check: sessions looked at"] = C.cell(qcd.get("eye_checked", 0), K.K_CELL)
    # the count of failures among the randomly drawn sessions decides the fallback rule (threshold REG_RANDOM_FAIL_MAX + 1) and is printed exactly (0 to 20)
    for i, rd in enumerate(qcd.get("rounds") or [dict(random_checked=qcd.get("random_checked", 0), random_fail=qcd.get("random_fail", 0))], 1):
        qcs[f"eye check: random sample failures, round {i}"] = f"{int(rd['random_fail'])} of {int(rd['random_checked'])}"
    wmh_expl = bool(qcd.get("method_failed"))        # plan 5-3 (3): 3 or more failures among the 20 random sessions -> the within-person WMH analyses are exploratory, no other method is tried
    res = dict(wmh_exploratory=wmh_expl, registration_random_fail=int(qcd.get("random_fail", 0)), steps=steps, exclusion=exclusion_by_group(steps), snr=snr_by_diagnosis(kept), positive_control=pc, groups=[], qc=qcs, ucd=ucd, tier_groups=[dict(label=g["label"], n=g["n"], te=g["te"]) for g in groups])
    for lab in labels:
        sub = [r for r in kept if r.get("group") == lab]
        te = statistics.median(_f(r["te_ms"]) for r in sub) if sub else float("nan")
        if len(sub) < K.K_CELL:
            continue
        b = analyse_batch(sub, te, bulk_refs, boot)
        b.update(label=lab, roi_size=roi_size_summary(sub), n_kept=len(sub),
                 dx_counts={DX_NAME[c]: sum(1 for r in sub if r["dx"] == c) for c in (1, 2, 3, 0)})
        res["groups"].append(b)
    return res


def qc_stage(results, keymap=None, ucd_csv=None, wmh_min_vox: int = None) -> dict:
    """The qc stage (plan 14 step 3): flags and random sample for the eye check (written to _analysis/reg_flags.json), the inclusion
    flow without diagnosis, the positive control and the agreement with the external WMH volume. Reads MD values: needs the freeze."""
    C.require_frozen(results)
    rows = load_rows(results)
    facts = session_facts(results)
    for r in rows:
        r["dx"] = 0                                          # the qc stage is blind to the diagnosis (plan 3-3, 14)
    flags = flag_registration(rows, facts)
    C.atomic_write(pathlib.Path(results) / "_analysis" / "reg_flags.json", json.dumps(flags))
    steps, kept = exclusion_steps(rows, facts, qc_decisions(results))
    min_vox = K.MIN_WMH_VOX if wmh_min_vox is None else wmh_min_vox
    pc = positive_control([r for r in kept if _f(r.get("WMH_vox")) >= min_vox])
    res = dict(steps=[(c, t, n["no diagnosis"]) for c, t, n in steps], positive_control=pc, n_flagged=len(flags["flagged"]),
               n_random=len(flags["random"]))
    if keymap and ucd_csv:
        res["ucd"] = ucd_check(kept, keymap, read_ucd(ucd_csv))
    return res
