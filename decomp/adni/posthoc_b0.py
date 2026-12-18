"""Post hoc, exploratory: compartment signals from the kept mean b0 and their within-person ratios, WMH against NAWM.

Defined after the results stage and before any b0 ratio was computed; not in the frozen analysis plan (its record is plan section
18-4). It changes no pre-specified reading of the plan.

Why. The apparent NDI and FWF of NODDI are signal fractions at the bundle TE. The kept mean b0 (no diffusion weighting) is weighted
by T2 at that TE, by T1 at the TR, by proton density and by the receive field. With it the b0 signal of a ROI splits into compartment
signals, voxel by voxel, then averaged over the ROI (plain mean, the voxel rules of plan section 6):

    tissue S_t = b0 (1 - FWF)        intra-neurite S_in = S_t NDI        extra-neurite S_en = S_t (1 - NDI)

Within a person, WMH against NAWM: log R_t = log(S_t,WMH over S_t,NAWM), and log R_in, log R_en in the same way (natural logarithm).
Delta = logit NDI_WMH - logit NDI_NAWM with the ROI means first and the clip of plan section 7 (the coordinate of H1). If Delta came
only from a longer extra-neurite T2, with proton density, T1 and receive field unchanged, the intra-neurite signal would not change:

    R_t,pred = NDI_NAWM + (1 - NDI_NAWM) exp(-Delta)          which equals NDI_NAWM over NDI_WMH

k = R_t,obs over R_t,pred is the factor that relaxation alone would need from proton density (raises the lesion signal), T1 at the
TR (lowers it) and the receive field (cancels approximately within one distance band). At the level of ROI means
log k = log R_in = log R_en + Delta, since the apparent NDI is S_in over S_t; the values in the table differ from these identities
only by the gap between the mean of a voxel-wise product and the product of the means. A change of the true neurite fraction alone
gives k = the ratio of the true fractions (below 1 for a loss).

Stages (both read NODDI values: they wait for the frozen plan, adni_common.require_frozen; the command also needs the QC record):
  session  every key folder with done ROI masks (roi/roi_masks.json, roi/f_roi.nii.gz from roi_masks.py) and b0, NDI, FWF, mask:
           the ROIs WMH, WMH_core, WMH_pv, WMH_deep, NAWM, NAWM_pv, NAWM_deep by roi_plan.roi_voxels; per ROI the voxel count, the
           number of voxels where b0, NDI and FWF are all finite, and the means of b0, S_t, S_in, S_en, NDI and FWF over those
           voxels; the TR of the kept diffusion sidecar (main.json, RepetitionTime). One participant-level table
           <results>/_analysis/posthoc_b0.csv (data zone only, never printed). Resumable: rows with status ok are kept unless
           --force; the STOP file of the other stages stops new sessions (the group stage then does not run).
  group    the same kept participants and scanner groups as the results stage (adni_analysis.exclusion_steps E1-E8 with the QC
           record, the positive control, eligible_groups); per group and contrast (main = the ROIs of H1; WMH core as S4;
           periventricular and deep bands as S5), participants with at least MIN_WMH_VOX voxels in the WMH-side ROI (as H1 and the
           results stage's sensitivities) and a centre: n, mean and centre-bootstrap 95 % interval (BOOT draws, SEED) of log R_t,
           log R_in, log R_en, Delta, log R_t,pred and log k; median TE and median TR of the group. Group-level report to the share
           folder through the output check of adni_common (cells of 1-4 read <5; no statistic from fewer than 5).

    python posthoc_b0.py <results folder> --out <share folder>/posthoc_b0.md [--force] [--no-boot]
    python posthoc_b0.py --selftest
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import pathlib
import statistics
import sys
import tempfile

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import adni_analysis as A  # noqa: E402
import adni_common as C  # noqa: E402
import adni_constants as K  # noqa: E402
import adni_report as R  # noqa: E402
import adni_stats as S  # noqa: E402
import roi_masks as RM  # noqa: E402
import roi_plan as RP  # noqa: E402

OUT_NAME = "posthoc_b0.csv"
ROIS = ("WMH", "WMH_core", "WMH_pv", "WMH_deep", "NAWM", "NAWM_pv", "NAWM_deep")
VALUES = ("b0", "St", "Sin", "Sen", "NDI", "FWF")
MAPS = ("b0", "NDI", "FWF")
# (name in the report, WMH-side ROI, NAWM-side ROI, text)
CONTRASTS = (("main", "WMH", "NAWM", "WMH (f_WMH at least 0.5) against NAWM, the ROIs of H1"),
             ("core", "WMH_core", "NAWM", "WMH core (f_WMH at least 0.9) against NAWM, as sensitivity S4"),
             ("periventricular band", "WMH_pv", "NAWM_pv", "periventricular WMH against periventricular NAWM, as S5"),
             ("deep band", "WMH_deep", "NAWM_deep", "deep WMH against deep NAWM, as S5"))
QUANTITIES = (("lRt", "log R_t (tissue)"), ("lRin", "log R_in (intra-neurite)"), ("lRen", "log R_en (extra-neurite)"),
              ("delta", "Delta (logit NDI, WMH minus NAWM)"), ("lRt_pred", "log R_t,pred (relaxation only)"),
              ("lk", "log k (log R_t minus log R_t,pred)"))
SCRIPTS = ("posthoc_b0.py", "adni_analysis.py", "adni_stats.py", "adni_constants.py", "adni_report.py", "roi_plan.py", "roi_masks.py")
SAVE_EVERY = 20                 # the table is rewritten after this many new sessions, so a stopped run keeps its work
NDI_TOL = 1e-9                  # agreement of the ROI means of NDI with the ROI table of the results stage


def _f(x) -> float:
    return A._f(x)


# ------------------------------------------------------------------------------------------------ session stage
def tr_ms(sidecar) -> float:
    """RepetitionTime of a sidecar in ms (BIDS sidecars give seconds; a value of 100 or more is taken as ms); NaN when absent."""
    v = _f((sidecar or {}).get("RepetitionTime"))
    if not math.isfinite(v) or v <= 0:
        return float("nan")
    return v * 1000.0 if v < 100.0 else v


def compartment_maps(b0, ndi, fwf):
    """Voxel-wise compartment signals (S_t, S_in, S_en) from the mean b0 and the NODDI signal fractions."""
    st = b0 * (1.0 - fwf)
    return st, st * ndi, st * (1.0 - ndi)


def session_row(sess) -> dict:
    """One key folder -> a row of the participant-level table. No message, path or value leaves this function except the row."""
    import nibabel as nib
    import numpy as np
    sess = pathlib.Path(sess)
    row = dict(key=sess.name, status="ok", tr_ms=tr_ms(C.read_json(sess / "main.json")))
    rec = C.read_json(sess / RM.OUT_DIR / RM.OUT_JSON)
    if not rec or rec.get("status") != "done":
        row["status"] = "roi masks missing"
        return row
    need = [sess / f"{m}.nii.gz" for m in MAPS] + [sess / "mask.nii.gz", sess / RM.OUT_DIR / RM.OUT_F]
    if not all(f.exists() for f in need):
        row["status"] = "input missing"
        return row
    fr = np.asarray(nib.load(str(sess / RM.OUT_DIR / RM.OUT_F)).dataobj)
    brain = np.asarray(nib.load(str(sess / "mask.nii.gz")).dataobj) > 0
    m = {n: np.asarray(nib.load(str(sess / f"{n}.nii.gz")).dataobj, dtype=np.float64) for n in MAPS}
    if fr.shape[:3] != brain.shape[:3] or any(a.shape[:3] != brain.shape[:3] for a in m.values()):
        row["status"] = "grids differ"
        return row
    f = {n: fr[..., i] for i, n in enumerate(rec["names"])}
    st, sin, sen = compartment_maps(m["b0"], m["NDI"], m["FWF"])
    vals = dict(b0=m["b0"], St=st, Sin=sin, Sen=sen, NDI=m["NDI"], FWF=m["FWF"])
    fin = np.isfinite(m["b0"]) & np.isfinite(m["NDI"]) & np.isfinite(m["FWF"])
    for name in ROIS:
        sel = RP.roi_voxels(f, brain, name)
        use = sel & fin
        row[f"{name}_vox"] = int(sel.sum())
        row[f"{name}_nfin"] = int(use.sum())
        if use.any():
            for v, a in vals.items():
                row[f"{name}_{v}"] = float(a[use].mean())
    return row


def columns() -> list:
    cols = ["key", "status", "tr_ms"]
    for r in ROIS:
        cols += [f"{r}_vox", f"{r}_nfin"] + [f"{r}_{v}" for v in VALUES]
    return cols


def table_path(results) -> pathlib.Path:
    return pathlib.Path(results) / "_analysis" / OUT_NAME


def read_table(results) -> list:
    p = table_path(results)
    if not p.exists():
        return []
    with open(p, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def write_table(results, rows) -> None:
    out_dir = C.inside_zone(pathlib.Path(results) / "_analysis", results)
    out_dir.mkdir(parents=True, exist_ok=True)
    f = out_dir / OUT_NAME
    tmp = f.with_name(f.name + ".tmp")
    with open(tmp, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=columns(), extrasaction="ignore", restval="")
        w.writeheader()
        w.writerows(rows)
    tmp.replace(f)


def session_stage(results, force: bool = False) -> dict:
    """Fill _analysis/posthoc_b0.csv. Rows with status ok are kept unless force; the others are computed again. Returns counts."""
    C.require_frozen(results)
    dirs = C.session_dirs(results)
    table = {} if force else {r["key"]: r for r in read_table(results) if r.get("status") == "ok"}
    table = {d.name: table[d.name] for d in dirs if d.name in table}
    counts = dict(sessions=len(dirs), computed=0, skipped=len(table), deferred=0)
    new = 0
    for d in dirs:
        if d.name in table and not force:
            continue
        if C.stop_requested(results):
            counts["deferred"] += 1
            continue
        try:
            r = session_row(d)
        except Exception as e:                               # noqa: BLE001 — recorded as a failure, never echoed
            r = dict(key=d.name, status="failed", error=type(e).__name__)
        table[d.name] = r
        counts["computed"] += 1
        new += 1
        if new % SAVE_EVERY == 0:
            write_table(results, [table[x.name] for x in dirs if x.name in table])
    write_table(results, [table[x.name] for x in dirs if x.name in table])
    counts["status"] = {}
    for r in table.values():
        counts["status"][r["status"]] = counts["status"].get(r["status"], 0) + 1
    return counts


# ------------------------------------------------------------------------------------------------ group stage
def roi_means(row: dict, roi: str) -> dict:
    return {v: _f(row.get(f"{roi}_{v}")) for v in ("St", "Sin", "Sen", "NDI")}


def contrast_values(w: dict, n: dict):
    """The six quantities of one participant from the ROI means of the WMH side (w) and the NAWM side (n): dicts with St, Sin, Sen,
    NDI. None when a mean is missing or a signal is not positive."""
    sig = [w["St"], w["Sin"], w["Sen"], n["St"], n["Sin"], n["Sen"]]
    if not all(math.isfinite(x) for x in sig + [w["NDI"], n["NDI"]]) or min(sig) <= 0:
        return None
    lrt, lrin, lren = math.log(w["St"] / n["St"]), math.log(w["Sin"] / n["Sin"]), math.log(w["Sen"] / n["Sen"])
    xw, _ = RP.clipped_logit(w["NDI"])
    xn, _ = RP.clipped_logit(n["NDI"])
    delta = xw - xn
    pn = min(max(n["NDI"], K.CLIP), 1 - K.CLIP)
    lrt_pred = math.log(pn + (1 - pn) * math.exp(-delta))
    return dict(lRt=lrt, lRin=lrin, lRen=lren, delta=delta, lRt_pred=lrt_pred, lk=lrt - lrt_pred)


def summarise(vals: list, centres: list, boot: bool = True) -> dict:
    """n, centres and, from K_CELL participants on, the mean and the centre-bootstrap interval (CI_OTHER, BOOT, SEED) of each quantity."""
    import numpy as np
    out = dict(n=len(vals), G=len(set(centres)), q={})
    if len(vals) < K.K_CELL:
        return out
    cl = np.asarray(centres)
    for qn, _ in QUANTITIES:
        d = np.array([v[qn] for v in vals], dtype=float)
        lo, hi = S.bootstrap_mean(d, cl, K.CI_OTHER) if boot else (float("nan"), float("nan"))
        out["q"][qn] = dict(mean=float(d.mean()), lo=lo, hi=hi)
    return out


def _require_tables(results) -> None:
    an = pathlib.Path(results) / "_analysis"
    for name, stage in ((RP.OUT_NAME, "roi"), ("dx_match.csv", "dx"), (OUT_NAME, "posthoc-b0 session")):
        if not (an / name).exists():
            raise SystemExit(f"Stopped: the table of the {stage} stage does not exist yet; nothing was written.")


def group_stage(results, boot: bool = True) -> dict:
    """Group numbers only (n below K_CELL are masked by render). Needs the freeze, the QC record and a passed positive control."""
    C.require_frozen(results)
    qcd = A.qc_decisions(results)
    if not qcd:
        raise SystemExit("Stopped: this stage needs the QC record (_analysis/QC_DONE.json); nothing was written.")
    _require_tables(results)
    rows = A.load_rows(results)
    facts = A.session_facts(results)
    steps, kept = A.exclusion_steps(rows, facts, qcd)
    pc = A.positive_control([r for r in kept if _f(r.get("WMH_vox")) >= K.MIN_WMH_VOX])
    if not pc["passed"]:
        raise SystemExit("Stopped: the positive control failed (median MD of WMH is not above NAWM); nothing was written.")
    labels, _ = A.eligible_groups(results)
    pt = {r["key"]: r for r in read_table(results)}
    status = {}
    for r in pt.values():
        status[r.get("status", "")] = status.get(r.get("status", ""), 0) + 1
    res = dict(n_kept=len(kept), table_status=status, groups=[])
    for lab in labels:
        sub = [r for r in kept if r.get("group") == lab]
        if len(sub) < K.K_CELL:
            continue
        te = statistics.median(_f(r["te_ms"]) for r in sub)
        trs = [_f((pt.get(r["key"]) or {}).get("tr_ms")) for r in sub]
        trs = [t for t in trs if math.isfinite(t)]
        g = dict(label=lab, n_kept=len(sub), te=te, tr_n=len(trs),
                 tr_median=float(statistics.median(trs)) if len(trs) >= K.K_CELL else float("nan"), contrasts=[])
        mism = set()
        for name, wroi, nroi, text in CONTRASTS:
            vals, cl = [], []
            for r in sub:
                p = pt.get(r["key"])
                if not p or p.get("status") != "ok" or _f(r.get(f"{wroi}_vox")) < K.MIN_WMH_VOX or not r.get("centre"):
                    continue
                q = contrast_values(roi_means(p, wroi), roi_means(p, nroi))
                if q is None:
                    continue
                vals.append(q)
                cl.append(r["centre"])
                for roi in (wroi, nroi):                     # the same voxels and the same NDI means as the ROI table of the results stage
                    if (_f(p.get(f"{roi}_vox")) != _f(r.get(f"{roi}_vox"))
                            or not abs(_f(p.get(f"{roi}_NDI")) - _f(r.get(f"{roi}_NDI"))) <= NDI_TOL):
                        mism.add((r["key"], roi))
            e = summarise(vals, cl, boot)
            e.update(name=name, text=text)
            g["contrasts"].append(e)
        g["mismatch"] = len(mism)
        res["groups"].append(g)
    return res


# ------------------------------------------------------------------------------------------------ report
def _exp(x):
    return math.exp(x) if isinstance(x, (int, float)) and math.isfinite(x) else float("nan")


def render(res) -> str:
    sid = "; ".join(f"{n} {C.script_id(HERE / n)}" for n in SCRIPTS if (HERE / n).exists())
    st = res["table_status"]
    out = ["# ADNI analysis: compartment signals from the mean b0, WMH against NAWM (post hoc, exploratory)", "",
           "Post hoc (defined after the results stage), exploratory; not in the frozen plan (its record is plan section 18-4). "
           "No test and no adjustment for multiplicity; it changes no reading of the plan.", "",
           f"Scripts (sha256 starts): {sid}. Cells of 1 to 4 participants read <5; statistics from fewer than 5 participants are not "
           f"shown. Intervals: centre bootstrap, {K.BOOT:,} draws of centres, seed {K.SEED}, {K.CI_OTHER * 100:g} % percentile "
           "interval.", "",
           "## Definitions", "",
           "- Per diffusion voxel, from the kept mean b0 (no diffusion weighting: weighted by T2 at the bundle TE, by T1 at the TR, by "
           "proton density and by the receive field) and the NODDI signal fractions: tissue S_t = b0 (1 - FWF), intra-neurite "
           "S_in = S_t NDI, extra-neurite S_en = S_t (1 - NDI). Each ROI value is the plain mean over the ROI voxels (voxel rules of "
           "plan section 6) where b0, NDI and FWF are finite.",
           "- Within a person, WMH against NAWM (natural logarithm): log R_t = log of S_t in WMH over S_t in NAWM; log R_in and "
           "log R_en in the same way.",
           "- Delta = logit NDI in WMH minus logit NDI in NAWM, ROI means first, clipped as in plan section 7 (the coordinate of H1).",
           "- Relaxation only: if Delta came only from a longer extra-neurite T2 with proton density, T1 and receive field unchanged, the "
           "intra-neurite signal would not change (log R_in = 0, log R_en = minus Delta) and R_t,pred = NDI_NAWM + (1 - NDI_NAWM) "
           "exp(-Delta), which equals NDI_NAWM over NDI_WMH.",
           "- k = R_t,obs over R_t,pred: the factor that relaxation alone would need from proton density (raises the lesion signal), T1 "
           "at the TR (lowers it) and the receive field (cancels approximately within one distance band). A change of the true neurite "
           "fraction alone gives k = the ratio of the true fractions (below 1 for a loss).",
           "- At the level of ROI means the quantities are tied: log k = log R_in = log R_en + Delta, because the apparent NDI is S_in "
           "over S_t. The values below differ from these identities only by the gap between the mean of a voxel-wise product and "
           "the product of the means.",
           "- Participants: those kept by the exclusions E1 to E8 of the results stage in a scanner group of 20 or more, with at least "
           f"{K.MIN_WMH_VOX} diffusion voxels in the WMH-side ROI of the contrast and a centre.", "",
           "## Sessions", "",
           "Sessions in the participant-level table by status: " + "; ".join(f"{k} {R.cnt(v)}" for k, v in sorted(st.items())) + ". "
           f"Participants left after E1 to E8: {R.cnt(res['n_kept'])}.", "",
           "## Results", ""]
    for g in res["groups"]:
        tr = (f"median TR {R.num(g['tr_median'])} ms from the kept diffusion sidecars ({R.cnt(g['tr_n'])} sessions)"
              if math.isfinite(g["tr_median"]) else "median TR not shown (fewer than 5 kept sidecars give a TR)")
        out += [f"Group {g['label']} (median TE {g['te']:g} ms; {tr}; participants kept {R.cnt(g['n_kept'])})", ""]
        rows = []
        for e in g["contrasts"]:
            if e["q"]:
                for qn, qtext in QUANTITIES:
                    q = e["q"][qn]
                    rows.append((e["name"], R.cnt(e["n"]), R.cnt(e["G"]), qtext, R.num(q["mean"]), R.iv(q["lo"], q["hi"])))
                q = e["q"]["lk"]
                rows.append((e["name"], R.cnt(e["n"]), R.cnt(e["G"]), "k (exp of the mean log k)", R.num(_exp(q["mean"])),
                             R.iv(_exp(q["lo"]), _exp(q["hi"]))))
            else:
                rows.append((e["name"], R.cnt(e["n"]), R.DASH, "(fewer than 5 participants: not shown)", R.DASH, R.DASH))
        out += R.table(["contrast", "n", "centres", "quantity", "mean", "95 % bootstrap interval"], rows)
        out += ["Contrasts: " + "; ".join(f"{e['name']} = {e['text']}" for e in g["contrasts"]) + ".",
                f"Participant ROIs whose voxel count or mean NDI differs from the ROI table of the results stage: {R.cnt(g['mismatch'])}.", ""]
    if not res["groups"]:
        out += ["No scanner group with 20 or more participants and 5 or more kept participants.", ""]
    return "\n".join(out) + "\n"


# ------------------------------------------------------------------------------------------------ self test (synthetic only)
def _signals(nu, t2_in, t2_en, te=71.0, pd=1000.0, f_iso=0.1, t2_iso=1500.0, gain=1.0):
    """Forward signal model of one voxel: (b0, NDI, FWF, S_in, S_en)."""
    s_in = gain * pd * (1 - f_iso) * nu * math.exp(-te / t2_in)
    s_en = gain * pd * (1 - f_iso) * (1 - nu) * math.exp(-te / t2_en)
    s_iso = gain * pd * f_iso * math.exp(-te / t2_iso)
    b0 = s_in + s_en + s_iso
    return b0, s_in / (s_in + s_en), s_iso / b0, s_in, s_en


def _toy_session(path, lesion: dict, shape=(10, 10, 10)) -> None:
    """A key folder with a NAWM block and a WMH block whose maps follow _signals; the WMH half nearer to x = 0 is periventricular."""
    import nibabel as nib
    import numpy as np
    s = pathlib.Path(path)
    (s / RM.OUT_DIR).mkdir(parents=True)
    aff = np.diag([2.0, 2.0, 2.0, 1.0])
    f = np.zeros(shape + (len(RM.NAMES),), np.float32)
    nawm, wmh, pv = (np.zeros(shape, bool) for _ in range(3))
    nawm[:, :, :4] = True
    wmh[2:8, 2:8, 6:9] = True
    pv[:5] = True
    for n, mk in (("NAWM", nawm), ("WMH", wmh), ("WMH_pv", wmh & pv), ("WMH_deep", wmh & ~pv), ("NAWM_pv", nawm & pv),
                  ("NAWM_deep", nawm & ~pv), ("WM", nawm | wmh)):
        f[..., RM.NAMES.index(n)] = mk
    nib.save(nib.Nifti1Image(f, aff), str(s / RM.OUT_DIR / RM.OUT_F))
    (s / RM.OUT_DIR / RM.OUT_JSON).write_text(json.dumps(dict(status="done", names=list(RM.NAMES))))
    base = dict(nu=0.5, t2_in=82.5, t2_en=52.0)
    vn, vw = _signals(**base), _signals(**{**base, **lesion})
    for i, m in enumerate(MAPS):
        a = np.where(nawm, vn[i], 0.0)
        a = np.where(wmh, vw[i], a)
        nib.save(nib.Nifti1Image(a.astype("float32"), aff), str(s / f"{m}.nii.gz"))
    nib.save(nib.Nifti1Image(np.ones(shape, "uint8"), aff), str(s / "mask.nii.gz"))
    (s / "main.json").write_text(json.dumps(dict(EchoTime=0.071, RepetitionTime=3.4)))


def selftest() -> None:
    base = dict(nu=0.5, t2_in=82.5, t2_en=52.0)

    def means(v):                                       # S_t = b0 (1 - FWF) = S_in + S_en
        return dict(St=v[3] + v[4], Sin=v[3], Sen=v[4], NDI=v[1])

    def q_of(lesion):
        return contrast_values(means(_signals(**{**base, **lesion})), means(_signals(**base)))
    relax, frac, gain = q_of(dict(t2_en=120.0)), q_of(dict(nu=0.3)), q_of(dict(gain=1.2))
    assert abs(relax["lk"]) < 1e-9 and abs(relax["lRin"]) < 1e-9 and relax["delta"] < 0                 # relaxation only: k = 1
    assert abs(frac["lk"] - math.log(0.3 / 0.5)) < 1e-9                                                  # fraction only: k = ratio
    assert abs(gain["lk"] - math.log(1.2)) < 1e-9 and abs(gain["delta"]) < 1e-9                         # a common factor: k = factor
    with tempfile.TemporaryDirectory() as td:
        _toy_session(pathlib.Path(td) / "syn_0001", dict(t2_en=120.0))
        row = session_row(pathlib.Path(td) / "syn_0001")
        assert row["status"] == "ok" and row["WMH_vox"] == 108 and row["NAWM_vox"] == 400 and row["tr_ms"] == 3400.0
        q = contrast_values(roi_means(row, "WMH"), roi_means(row, "NAWM"))
        assert abs(q["lk"]) < 1e-5 and abs(q["lRin"]) < 1e-5 and abs(q["lRen"] + q["delta"]) < 1e-5
    res = dict(n_kept=30, table_status={"ok": 30}, groups=[dict(label="G1", n_kept=30, te=71.0, tr_n=30, tr_median=3400.0, mismatch=0,
               contrasts=[dict(name="main", text="t", n=4, G=2, q={})])])
    text = render(res)
    assert not C.report_problems(text) and "| <5 |" in text and "post hoc" in text
    print("selftest passed: relaxation only gives k = 1, a fraction change gives the ratio, a common factor gives itself; a toy "
          "session is read back; the report passes the output check and masks a small cell.")


# ------------------------------------------------------------------------------------------------ command line
def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results", nargs="?")
    ap.add_argument("--out", help="group-level report in the share folder (outside the results folder)")
    ap.add_argument("--force", action="store_true", help="compute every session again")
    ap.add_argument("--no-boot", action="store_true", help="skip the bootstrap (for a quick look only)")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args(argv)
    if a.selftest:
        selftest()
        return
    if not a.results or not a.out:
        ap.error("give the results folder and --out, or --selftest")
    C.require_frozen(a.results)
    if not A.qc_decisions(a.results):
        raise SystemExit("Stopped: this stage needs the QC record (_analysis/QC_DONE.json); nothing was run.")
    C.outside_zone(a.out, a.results)
    try:
        info = session_stage(a.results, a.force)
        line = (f"Post hoc b0 table: sessions {info['sessions']}, computed {info['computed']}, kept from before {info['skipped']}, "
                f"not started {info['deferred']}; by status " + ", ".join(f"{k} {v}" for k, v in sorted(info["status"].items())) + ".")
        if info["deferred"]:
            print(line + " The stop file is set: the group stage did not run and no report was written.")
            return
        res = group_stage(a.results, not a.no_boot)
        R.write(render(res), a.out, a.results, keys=[d.name for d in C.session_dirs(a.results)])
    except SystemExit:
        raise
    except Exception as e:                                   # never echo the message: it may contain a path or a value
        raise SystemExit(f"Stopped with an internal error of type {type(e).__name__}; no report was written.") from None
    print(line)
    print(f"Post hoc b0 report written: groups {len(res['groups'])}, participants kept {res['n_kept']}.")


if __name__ == "__main__":
    main()
