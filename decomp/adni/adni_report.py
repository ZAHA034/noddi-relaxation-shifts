"""Group-level tables T1-T9 of the analysis plan (section 13) from the result dictionary of adni_analysis.py, and the output check.

Rules kept here: 1-4 participants read «<5»; a statistic from fewer than 5 participants is not printed («-»); no minimum, maximum or
single point; numbers with at most four decimals, thousands separated by commas, p as «<0.001» or three significant digits; the
header carries the sha256 start of the scripts. The text goes through adni_common.write_group_report (participant ID, date, image
ID, numbers of six or more digits, path, session key) and nothing is written if any of them appears.

The text avoids a slash after a space or bracket because the output check reads that as the start of a path.
"""
from __future__ import annotations

import math
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import adni_common as C  # noqa: E402
import adni_constants as K  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
SCRIPTS = ("adni_constants.py", "adni_stats.py", "adni_analysis.py", "adni_report.py", "roi_masks.py", "roi_plan.py")
DASH = "-"


def num(x) -> str:
    """At most four decimals; very small values in scientific form with three significant digits."""
    if x is None or not isinstance(x, (int, float)) or not math.isfinite(x):
        return DASH
    if x != 0 and abs(x) < 1e-3:
        return f"{x:.2e}"
    s = f"{x:.4f}".rstrip("0").rstrip(".")
    return "0" if s in ("-0", "") else s


def pval(p) -> str:
    if p is None or not math.isfinite(p):
        return DASH
    return "<0.001" if p < 1e-3 else f"{p:.3g}"


def cnt(n, k: int = K.K_CELL) -> str:
    return C.cell(int(n), k)


def iv(lo, hi) -> str:
    return f"[{num(lo)}, {num(hi)}]"


def scripts_id() -> str:
    return "; ".join(f"{n} {C.script_id(HERE / n)}" for n in SCRIPTS if (HERE / n).exists())


def table(header, rows) -> list:
    return ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)] + ["| " + " | ".join(str(c) for c in r) + " |" for r in rows] + [""]


def t1(res, tier_text: str = "") -> list:
    rows = [(g["label"], f"{g['te']:g}", cnt(g["n"]), "yes" if g["n"] >= 20 else "no") for g in res["tier_groups"]]
    return ["## T1. Scanner groups", ""] + ([tier_text, ""] if tier_text else []) + table(
        ["group", "median TE (ms)", "participants", "20 or more"], rows)


def t2(res) -> list:
    names = list(res["steps"][0][2])
    rows = [(code, text, *[cnt(c[n]) for n in names]) for code, text, c in res["steps"]]
    ex = res.get("exclusion")
    tail = []
    if ex:
        tail = ["Share excluded by diagnostic group (reported, not tested): " + ex["text"], ""]
    return ["## T2. Inclusion flow (participants left after each rule, by diagnosis)", ""] + table(["rule", "text", *names], rows) + tail


def t3(res) -> list:
    q = res.get("qc", {})
    out = ["## T3. Quality control", ""]
    out += [f"Positive control: median MD difference WMH minus NAWM {num(res['positive_control']['median_md_diff'])} mm2 per s "
            f"({cnt(res['positive_control']['n'])} participants); passed: {'yes' if res['positive_control']['passed'] else 'no'}.", ""]
    for k, v in q.items():
        out.append(f"- {k}: {v}")
    sn = res.get("snr")
    if sn:
        out += ["", "Session SNR proxy of the kept mean b0 (median NAWM b0 divided by the noise sigma of the background; not a temporal SNR), by diagnosis:", ""]
        out += table(["diagnosis", "n", "median", "quartiles"], [(d, cnt(v["n"]), num(v["median"]), iv(v["q1"], v["q3"])) for d, v in sn.items()])
    return out + [""]


def t4(res) -> list:
    out = ["## T4. WMH volume and agreement with the external volume", ""]
    u = res.get("ucd")
    if u:
        out.append(f"Matched with the external table: {cnt(u['n_matched'])}; verdict by the fixed rule: {u['verdict']}.")
        for name in ("main", "other"):
            a = u.get(name)
            if a and a["n"] >= K.K_CELL:
                out.append(f"- {name} tool: Spearman rho {num(a['rho'])}; Lin concordance of log volume {num(a['ccc_log'])}; ratio "
                           f"tool to reference, median {num(a['ratio_median'])} (quartiles {iv(a['ratio_q1'], a['ratio_q3'])}).")
        out.append("")
    for g in res["groups"]:
        rows = [(d, cnt(v["n"]), num(v["median"]), iv(v["q1"], v["q3"])) for d, v in g["wmh_volume_by_dx"].items()]
        if rows:
            out += [f"Group {g['label']}: WMH volume (ml) by diagnosis", ""] + table(["diagnosis", "n", "median", "quartiles"], rows)
    return out


def t5(res) -> list:
    rows = []
    for g in res["groups"]:
        for roi in ("WMH", "NAWM"):
            s = g["roi_size"].get(roi)
            rows.append((g["label"], roi, cnt(s["n"]) if s else "<5", num(s["median"]) if s else DASH,
                         iv(s["q1"], s["q3"]) if s else DASH, cnt(g["roi_size"].get(roi + "_clipped", 0))))
    return ["## T5. ROI size (diffusion voxels) and means touched by the clip", ""] + table(
        ["group", "ROI", "n", "median", "quartiles", "means clipped"], rows)


def t6(res) -> list:
    out = ["## T6. Primary and secondary results", ""]
    for g in res["groups"]:
        rows = []
        for h, e in g["families"].items():
            lo, hi = e.get("boot", (None, None))
            rw = e.get("raw")
            rows.append((h, num(e["est"]), f"{e['level'] * 100:g} %", iv(e["lo"], e["hi"]), iv(e["lo95"], e["hi95"]),
                         iv(lo, hi) if lo is not None else DASH, pval(e["p"]), cnt(e["n"]), cnt(e["G"]), e["reading"],
                         (f"{rw['var']} {num(rw['est'])} {iv(rw['lo'], rw['hi'])}" if rw else DASH)))
        out += [f"Group {g['label']} (median TE {g['te']:g} ms)", ""] + table(
            ["hypothesis", "estimate (logit)", "family level", "family interval", "95 % interval", "bootstrap interval", "p", "n", "centres",
             "direction reading", "raw-scale difference (descriptive companion, same level and method)"], rows)
    if res.get("wmh_exploratory"):
        out.append(f"Registration check: {res.get('registration_random_fail')} of 20 randomly inspected registrations failed (3 or more), so the within-person "
                   "WMH analyses (H1, H3, the WMH exploration and the band reading of plan 10-5) are reported as exploratory; no other registration "
                   "method was tried.")
    out.append("The last column is a descriptive companion on the raw scale (apparent NDI for H1, H2, H5; apparent FWF for H3, H4, H6): the same "
               "contrast and interval method on the unchanged maps. The readings rest on the logit result only.")
    out.append("Agreement in direction is not evidence for either explanation, since relaxation and a change in fractions predict the same sign; "
               "the only reading that separates them to some degree is the size reading against the band (T7).")
    out.append("Readings of H3, H4 and H6 are at the level of the signal model (the fitted free-water fraction did not follow it in "
               "the manuscript). Direction agreement of H1, H2 and H5 does not separate relaxation from a change of fraction.")
    return out + [""]


def t7(res) -> list:
    out = ["## T7. Relaxation sensitivity value and size reading (x contrasts)", ""]
    for g in res["groups"]:
        for h, r in g["relaxation"].items():
            s = r["sens"]["estimate"]
            fmt = lambda v: num(v) if v is not None else "no lengthening is enough"  # noqa: E731
            out.append(f"Group {g['label']}, {h}: d = {num(s['d'])}; sensitivity value {num(s['s'])} per s; extra-neurite T2 would "
                       f"be {fmt(s['outer_t2'])} ms (control {K.T2_EN_MS:g}); both compartments would be multiplied by {fmt(s['both_k'])}; "
                       f"bulk equivalent of the extra-neurite lengthening "
                       f"{iv(*s['outer_bulk_pct']) if s['outer_bulk_pct'] else DASH} %.")
            ro = r["readings"]
            out.append(f"  direction: {ro['direction']}")
            for lab, rd in ro["size"].items():
                out.append(f"  - reference {lab}: {rd}; ratio of the reference d to the observed d {num(r['ratio_to_refs'][lab])}")
            if "inner_t2_ms" in r:
                out.append(f"  - direction disagrees: intra-neurite T2 that would give the observed d: {fmt(r['inner_t2_ms'])} ms")
            if not r["has_bulk_ref"]:
                out.append("  - no reported T2 change was entered for comparison")
            for name, a in r["alt"].items():
                out.append(f"  - control assumption {name}: extra-neurite lengthening {fmt(a['outer_pct'])} %")
    for g in res["groups"]:
        lb = g.get("lesion_band")
        if lb:
            b = lb["band"]
            out += [f"Group {g['label']}, exploratory band from reported lesion compartment T2 (plan 10-5): band for the within-person difference in "
                    f"logit NDI at the bundle TE {b['te']:.1f} ms (constants of 71 ms scaled by TE/71) is {iv(b['H'], b['L'])} (pure lesions {num(b['pure_min'])} to {num(b['pure_max'])}, times a "
                    f"partial-volume factor of {num(b['pv'][0])} to {num(b['pv'][1])} that is an assumption from a synthetic phantom); more extreme "
                    f"reference value {num(b['ref_b'])}. H1 interval is read against it: {lb['reading']['text']}.",
                    "  No reading is attached to the free-water direction from this prediction."]
    return out + [""]


def t8(res) -> list:
    out = ["## T8. Sensitivity analyses (95 % intervals, no adjustment; direction reading changed to the other side is marked)", ""]
    for g in res["groups"]:
        rows = [(s["code"], s["h"], num(s["est"]), iv(s["lo"], s["hi"]), cnt(s["n"]), s["reading95"],
                 "not robust to this change" if s["flipped"] else "") for s in g["sensitivity"]]
        out += [f"Group {g['label']}", ""] + table(["analysis", "hypothesis", "estimate", "95 % interval", "n", "reading", "mark"], rows)
    return out


def t9(res) -> list:
    out = ["## T9. Exploration (95 % intervals, no claim)", ""]
    for g in res["groups"]:
        rows = [(e["what"], num(e["est"]), iv(e["lo"], e["hi"]), cnt(e["n"])) for e in g["exploration"]]
        out += [f"Group {g['label']}", ""] + table(["contrast", "estimate", "95 % interval", "n"], rows)
    return out


def t10(res) -> list:
    out = ["## T10. Point for the nomogram (within-person WMH minus NAWM; group level)", ""]
    rows = []
    for g in res["groups"]:
        n = g.get("nomogram")
        if n:
            rows.append((g["label"], f"{n['te']:.1f}", cnt(n["n"]), num(n["ndi_nawm_mean"]), num(n["ndi_wmh_mean"]), num(n["d_logit"]["est"]),
                         iv(n["d_logit"]["lo"], n["d_logit"]["hi"]), f"{n['d_logit']['level'] * 100:g} %"))
    return out + table(["group", "TE (ms)", "n", "mean apparent NDI in NAWM", "mean apparent NDI in WMH", "logit difference", "interval", "level"], rows)


def render(res, tier_text: str = "") -> str:
    head = ["# ADNI analysis: group-level results", "",
            f"Scripts (sha256 starts): {scripts_id()}. Cells of 1 to 4 participants read <5; statistics from fewer than 5 participants "
            f"are not shown. Interval levels: primary {K.CI_PRIMARY * 100:g} %, secondary {K.CI_SECONDARY * 100:g} %, other "
            f"{K.CI_OTHER * 100:g} %; bootstrap {K.BOOT:,} draws of centres, seed {K.SEED}.", ""]
    return "\n".join(head + t1(res, tier_text) + t2(res) + t3(res) + t4(res) + t5(res) + t6(res) + t7(res) + t8(res) + t9(res) + t10(res)) + "\n"


def render_qc(res_qc) -> str:
    """Stage qc (no diagnosis): inclusion flow without diagnosis (T2), QC (T3) and WMH agreement (T4), positive control."""
    out = ["# ADNI analysis: quality-control stage (no diagnosis)", "",
           f"Scripts (sha256 starts): {scripts_id()}. Cells of 1 to 4 sessions read <5.", "", "## T2. Inclusion flow", ""]
    out += table(["rule", "text", "left"], [(c, t, cnt(n)) for c, t, n in res_qc["steps"]])
    pc = res_qc["positive_control"]
    out += ["## T3. Quality control", "",
            f"Registration flags: {cnt(res_qc['n_flagged'])} flagged, {cnt(res_qc['n_random'])} drawn at random for the eye check.",
            f"Positive control: median MD difference WMH minus NAWM {num(pc['median_md_diff'])} mm2 per s ({cnt(pc['n'])} participants); "
            f"passed: {'yes' if pc['passed'] else 'no'}.", ""]
    u = res_qc.get("ucd")
    out += ["## T4. Agreement with the external WMH volume", "", (f"Matched: {cnt(u['n_matched'])}; verdict: {u['verdict']}." if u else
                                                              "No external table was given."), ""]
    if u:
        for name in ("main", "other"):
            a = u.get(name)
            if a and a["n"] >= K.K_CELL:
                out.append(f"- {name} tool: Spearman rho {num(a['rho'])}; Lin concordance of log volume {num(a['ccc_log'])}.")
        out.append("")
    return "\n".join(out) + "\n"


def write(text: str, path, results, keys=()) -> None:
    C.write_group_report(text, path, results, keys=keys)
