"""Post hoc, exploratory: further checks of the within-person lesion contrasts (plan section 18-5).

Defined after the results of plan section 18-4 and before any value of these checks was computed; its rules and readings are written in
plan section 18-5 and committed with this code. It changes no pre-specified reading of the plan and no result of 18-4.

What it adds to 18-4 (decomp/relaxsens holds every formula of the readings):
  D2  lesion cores within one distance band: WMH_core_pv = f[WMH_pv] >= F_WMH_CORE and WMH_core_deep = f[WMH_deep] >= F_WMH_CORE (with
      the CSF rule), against NAWM of the same band. Joint reading of relaxation alone (relaxsens.joint_region) for every contrast:
      does any control setting inside the prior reach the 95 % upper ends of Delta and of R_in at once?
  D3  free water: R_in divided by the true tissue-fraction ratio implied by the apparent FWF of the two ROIs for every pair of
      water-to-tissue weights (k_L, k_N) of relaxsens.K_GRID, then the joint reading again.
  D4  a noise-floor instrument: in pure CSF (f[CSF] >= 0.95, one voxel eroded) the fitted non-isotropic share phi = mean(b0 (1 - FWF)) /
      mean(b0) rises with the noise floor; csf_calibration.json (simulation, fixed before this code ran on data) turns phi into a CSF
      SNR, and the NAWM SNR is that times the NAWM-to-CSF b0 ratio. A validity gate (lower SNR -> higher NAWM NDI) comes before any
      reading of the regressions of Delta, log R_in and NAWM NDI on log SNR (with age and log core voxels).
  D5  receive gain: prescan normalize (NORM in the ImageType of the kept sidecar) and receive coil names, counted; a negative control
      NAWM_pv against NAWM_deep (Delta, log R_in, log b0), whose |mean log R_in| is added to the upper end of R_in of the contrasts that
      use the whole NAWM (main, core) before their joint reading.
  AD  descriptive: axial diffusivity from FA and MD under axial symmetry, AD = MD (1 + 2 FA / sqrt(3 - 2 FA^2)), lesion over reference
      (not a compartmental diffusivity).

Stages (both read NODDI values: they wait for the frozen plan; the command also needs the QC record):
  session  every key folder with done ROI masks: per ROI the voxel count and the means of b0, S_t, S_in, S_en, NDI, FWF and AD; the CSF
           values; the TR, the NORM flag and the receive coil name of the kept sidecar. One participant-level table
           <results>/_analysis/posthoc_checks.csv (data zone only, never printed). Resumable; the STOP file stops new sessions.
  group    the kept participants and scanner groups of the results stage; group-level report to the share folder through the output
           check (cells of 1-4 read <5; no statistic from fewer than 5).

    python posthoc_checks.py <results folder> --out <share folder>/posthoc_checks.md [--force] [--no-boot]
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import pathlib
import re
import statistics
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "relaxsens"))
import adni_analysis as A  # noqa: E402
import adni_common as C  # noqa: E402
import adni_constants as K  # noqa: E402
import adni_report as R  # noqa: E402
import adni_stats as S  # noqa: E402
import posthoc_b0 as PB  # noqa: E402
import roi_masks as RM  # noqa: E402
import roi_plan as RP  # noqa: E402
import relaxsens as RS  # noqa: E402

OUT_NAME = "posthoc_checks.csv"
NEW_ROIS = {"WMH_core_pv": "WMH_pv", "WMH_core_deep": "WMH_deep"}
ROIS = PB.ROIS + tuple(NEW_ROIS)
VALUES = ("b0", "St", "Sin", "Sen", "NDI", "FWF", "AD")
MAPS = ("b0", "NDI", "FWF", "FA", "MD")
CSF_FRAC = 0.95
CONTRASTS = (("core_pv", "WMH_core_pv", "NAWM_pv", "WMH core (f >= 0.9) in the periventricular band against periventricular NAWM"),
             ("core_deep", "WMH_core_deep", "NAWM_deep", "WMH core in the deep band against deep NAWM"),
             ("main", "WMH", "NAWM", "WMH (f >= 0.5) against NAWM, the ROIs of H1"),
             ("core", "WMH_core", "NAWM", "WMH core (f >= 0.9) against NAWM, as S4"),
             ("pv", "WMH_pv", "NAWM_pv", "periventricular WMH against periventricular NAWM, as S5"),
             ("deep", "WMH_deep", "NAWM_deep", "deep WMH against deep NAWM, as S5"))
NEGCTRL = ("negctrl", "NAWM_pv", "NAWM_deep", "negative control: periventricular NAWM against deep NAWM")
WHOLE_NAWM = ("main", "core")
D3_CONTRASTS = ("core_pv", "core_deep", "main", "core")
N_READ = 20
CALIB = HERE / "csf_calibration.json"
SIM_SNR_REACH = 6.0          # NAWM SNR at which relaxation alone reached the core deficit in the fitter-level simulation (plan 18-5 D4)
SCRIPTS = ("posthoc_checks.py", "posthoc_b0.py", "adni_analysis.py", "adni_stats.py", "adni_constants.py", "adni_report.py",
           "roi_plan.py", "roi_masks.py")
SAVE_EVERY = 20
QN = ("delta", "lRin", "lb0", "lT", "lAD")
QTEXT = dict(delta="Delta (logit NDI)", lRin="log R_in (intra-neurite)", lb0="log b0 ratio", lT="log (1 - FWF) ratio", lAD="log AD ratio")


def _f(x) -> float:
    return PB._f(x)


# ------------------------------------------------------------------------------------------------ session stage
def axial_diffusivity(fa, md):
    import numpy as np
    fa = np.asarray(fa, dtype=np.float64)
    md = np.asarray(md, dtype=np.float64)
    return md * (1.0 + 2.0 * fa / np.sqrt(3.0 - 2.0 * fa ** 2))


def roi_voxels(f, brain, name: str):
    if name in NEW_ROIS:
        return (f[NEW_ROIS[name]] >= K.F_WMH_CORE) & brain & (f["CSF"] <= K.F_CSF_MAX)
    return RP.roi_voxels(f, brain, name)


def csf_voxels(f, brain):
    from scipy import ndimage as ndi
    m = (f["CSF"] >= CSF_FRAC) & brain
    return ndi.binary_erosion(m, iterations=1)


def sidecar_facts(sc) -> dict:
    sc = sc or {}
    it = sc.get("ImageType")
    words = it if isinstance(it, list) else re.split(r"[\\\s,]+", str(it)) if it is not None else []
    norm = "" if it is None else int(any(str(x).strip().upper() == "NORM" for x in words))
    return dict(tr_ms=PB.tr_ms(sc), norm=norm, coil=clean_coil(sc.get("ReceiveCoilName")))


def clean_coil(name) -> str:
    """Receive coil name for the group report: letters, digits, spaces, '-' and '_' only; runs of four or more digits masked."""
    t = re.sub(r"[^A-Za-z0-9 _-]", " ", str(name or "")).strip()
    return re.sub(r"\d{4,}", "#", " ".join(t.split()))


def session_row(sess) -> dict:
    """One key folder -> a row of the participant-level table. No message, path or value leaves this function except the row."""
    import nibabel as nib
    import numpy as np
    sess = pathlib.Path(sess)
    row = dict(key=sess.name, status="ok", **sidecar_facts(C.read_json(sess / "main.json")))
    rec = C.read_json(sess / RM.OUT_DIR / RM.OUT_JSON)
    if not rec or rec.get("status") != "done":
        row["status"] = "roi masks missing"
        return row
    need = [sess / f"{m}.nii.gz" for m in MAPS] + [sess / "mask.nii.gz", sess / RM.OUT_DIR / RM.OUT_F]
    if not all(p.exists() for p in need):
        row["status"] = "input missing"
        return row
    fr = np.asarray(nib.load(str(sess / RM.OUT_DIR / RM.OUT_F)).dataobj)
    brain = np.asarray(nib.load(str(sess / "mask.nii.gz")).dataobj) > 0
    m = {n: np.asarray(nib.load(str(sess / f"{n}.nii.gz")).dataobj, dtype=np.float64) for n in MAPS}
    if fr.shape[:3] != brain.shape[:3] or any(a.shape[:3] != brain.shape[:3] for a in m.values()):
        row["status"] = "grids differ"
        return row
    f = {n: fr[..., i] for i, n in enumerate(rec["names"])}
    st, sin, sen = PB.compartment_maps(m["b0"], m["NDI"], m["FWF"])
    with np.errstate(invalid="ignore"):
        ad = axial_diffusivity(m["FA"], m["MD"])
    vals = dict(b0=m["b0"], St=st, Sin=sin, Sen=sen, NDI=m["NDI"], FWF=m["FWF"], AD=ad)
    fin = np.isfinite(m["b0"]) & np.isfinite(m["NDI"]) & np.isfinite(m["FWF"])
    for name in ROIS:
        sel = roi_voxels(f, brain, name)
        use = sel & fin
        row[f"{name}_vox"] = int(sel.sum())
        row[f"{name}_nfin"] = int(use.sum())
        if use.any():
            for v, a in vals.items():
                x = a[use]
                x = x[np.isfinite(x)]
                if x.size:
                    row[f"{name}_{v}"] = float(x.mean())
    cs = csf_voxels(f, brain) & np.isfinite(m["b0"]) & np.isfinite(m["FWF"])
    row["CSF_vox"] = int(cs.sum())
    if cs.any():
        row["CSF_b0"] = float(m["b0"][cs].mean())
        row["CSF_St"] = float(st[cs].mean())
    return row


def columns() -> list:
    return (["key", "status", "tr_ms", "norm", "coil", "CSF_vox", "CSF_b0", "CSF_St"]
            + [f"{r}_{s}" for r in ROIS for s in ("vox", "nfin") + VALUES])


def table_path(results) -> pathlib.Path:
    return C.inside_zone(pathlib.Path(results) / "_analysis" / OUT_NAME, results)


def read_table(results) -> list:
    p = table_path(results)
    if not p.exists():
        return []
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh))


def write_table(results, rows) -> None:
    import io
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=columns(), extrasaction="ignore")
    w.writeheader()
    for r in sorted(rows, key=lambda r: r["key"]):
        w.writerow(r)
    p = table_path(results)
    p.parent.mkdir(parents=True, exist_ok=True)
    C.atomic_write(p, buf.getvalue())


def session_stage(results, force: bool = False) -> dict:
    C.require_frozen(results)
    old = {} if force else {r["key"]: r for r in read_table(results) if r.get("status") == "ok"}
    rows, done, deferred, n_new = dict(old), 0, 0, 0
    for sess in C.session_dirs(results):
        if sess.name in old:
            continue
        if C.stop_requested(results):
            deferred += 1
            continue
        try:
            rows[sess.name] = session_row(sess)
        except Exception as e:                               # noqa: BLE001 — recorded as a failure, never echoed
            rows[sess.name] = dict(key=sess.name, status="failed", error=type(e).__name__)
        n_new += 1
        if n_new % SAVE_EVERY == 0:
            write_table(results, list(rows.values()))
    write_table(results, list(rows.values()))
    status = {}
    for r in rows.values():
        status[r.get("status", "")] = status.get(r.get("status", ""), 0) + 1
    return dict(sessions=len(C.session_dirs(results)), computed=n_new, skipped=len(old), deferred=deferred, status=status)


# ------------------------------------------------------------------------------------------------ group stage
def contrast_values(p: dict, wroi: str, nroi: str):
    """Delta, log R_in, log b0 ratio, log (1 - FWF) ratio, log AD ratio and the two FWF means of one participant; None if a mean is missing."""
    w = {v: _f(p.get(f"{wroi}_{v}")) for v in VALUES}
    n = {v: _f(p.get(f"{nroi}_{v}")) for v in VALUES}
    base = PB.contrast_values({k: w[k] for k in ("St", "Sin", "Sen", "NDI")}, {k: n[k] for k in ("St", "Sin", "Sen", "NDI")})
    if base is None or not all(math.isfinite(x) and x > 0 for x in (w["b0"], n["b0"])) or not all(
            math.isfinite(x) and 0 <= x < 1 for x in (w["FWF"], n["FWF"])):
        return None
    lad = math.log(w["AD"] / n["AD"]) if all(math.isfinite(x) and x > 0 for x in (w["AD"], n["AD"])) else float("nan")
    return dict(delta=base["delta"], lRin=base["lRin"], lb0=math.log(w["b0"] / n["b0"]),
                lT=math.log((1 - w["FWF"]) / (1 - n["FWF"])), lAD=lad, fwf_w=w["FWF"], fwf_n=n["FWF"],
                ndi_n=n["NDI"], core_vox=_f(p.get(f"{wroi}_vox")))


def summarise(vals: list, centres: list, boot: bool = True) -> dict:
    import numpy as np
    out = dict(n=len(vals), G=len(set(centres)), q={}, jack={})
    if len(vals) < K.K_CELL:
        return out
    cl = np.asarray(centres)
    for qn in QN:
        d = np.array([v[qn] for v in vals], dtype=float)
        ok = np.isfinite(d)
        if ok.sum() < K.K_CELL:
            continue
        lo, hi = S.bootstrap_mean(d[ok], cl[ok], K.CI_OTHER) if boot else (float("nan"), float("nan"))
        out["q"][qn] = dict(mean=float(d[ok].mean()), lo=lo, hi=hi)
        if qn in ("delta", "lRin"):
            means = [float(d[ok & (cl != c)].mean()) for c in sorted(set(cl[ok])) if (ok & (cl != c)).sum() >= K.K_CELL]
            out["jack"][qn] = (min(means), max(means)) if means else (float("nan"), float("nan"))
    if "delta" in out["q"] and "lRin" in out["q"] and len(set(cl)) >= 2:
        dd = np.array([v["delta"] for v in vals], float)
        rr = np.array([v["lRin"] for v in vals], float)
        pairs = []
        for c in sorted(set(cl)):
            keep = cl != c
            if keep.sum() >= K.K_CELL:
                pairs.append((float(dd[keep].mean() - dd.mean()), float(rr[keep].mean() - rr.mean())))
        out["jack_pairs"] = pairs
    return out


def joint_status(e: dict, te: float, tr: float, rin_shift: float = 0.0, q_override=None) -> str:
    """Joint reading of one contrast (the 95 % upper ends of Delta and R_in); 'too few' under N_READ participants; 'undecided' when
    leaving out one centre would change the reading."""
    if e["n"] < N_READ or "delta" not in e["q"] or "lRin" not in e["q"]:
        return "too few"
    if not math.isfinite(e["q"]["delta"]["hi"]):
        return "not computed (no bootstrap)"
    lrin = q_override if q_override is not None else e["q"]["lRin"]
    d_hi, r_hi = e["q"]["delta"]["hi"], lrin["hi"] + rin_shift
    st = RS.joint_region(d_hi, math.exp(r_hi), te, tr)["lenient"]
    if q_override is None:                         # leaving out one centre: the paired shifts of both means (fewer than 2 centres: none)
        for sd, sr in e.get("jack_pairs", []):
            if RS.joint_region(d_hi + sd, math.exp(r_hi + sr), te, tr)["lenient"] != st:
                return "undecided (one centre changes it)"
    return st


BEYOND = ("outside prior only", "not reached")


def combine(statuses: list) -> str:
    """Reading over the scanner groups (plan 18-5): the groups with a reading (not 'too few') must agree; one such group gives its
    reading (marked); none gives 'too few'; disagreement gives 'undecided (groups differ)'. 'not computed' wins."""
    if any(s and s.startswith("not computed") for s in statuses):
        return "not computed"
    read = [s for s in statuses if s and s != "too few"]
    if not read:
        return "too few"
    if any(s.startswith("undecided") for s in read):
        return "undecided (one centre changes it)"
    if len(set(read)) > 1:
        return "undecided (groups differ)"
    return read[0] + (" (one group)" if len(read) < len(statuses) else "")


def d2_label(core_pv: str, core_deep: str) -> str:
    """The pre-written D2 sentence of plan 18-5 from the combined readings of the two core-in-band contrasts."""
    base = lambda s: s.replace(" (one group)", "")  # noqa: E731
    pv, dp = base(core_pv), base(core_deep)
    if pv in ("not computed", "too few"):
        return f"D2: periventricular cores {pv}"
    if pv.startswith("undecided") or (pv in BEYOND and dp.startswith("undecided")):
        return "D2 (e): undecided"
    if pv == "within prior":
        return "D2 (d): periventricular cores within prior"
    if dp in BEYOND:
        return "D2 (a): both bands beyond"
    if dp == "too few":
        return "D2 (b): periventricular beyond, deep too few"
    return "D2 (c): periventricular beyond, deep within prior"


def spearman(x, y) -> float:
    import numpy as np
    from scipy import stats as st
    if len(x) < 3:
        return float("nan")
    return float(st.spearmanr(np.asarray(x), np.asarray(y)).correlation)


def cluster_boot(fn, n: int, centres, boot: bool):
    """Percentile interval (CI_OTHER) of fn(idx) over centre resamples (BOOT, SEED)."""
    import numpy as np
    if not boot:
        return float("nan"), float("nan")
    cl = np.asarray(centres)
    ids = sorted(set(cl))
    members = {c: np.flatnonzero(cl == c) for c in ids}
    rng = np.random.default_rng(K.SEED)
    vals = []
    for _ in range(K.BOOT):
        pick = rng.choice(len(ids), size=len(ids), replace=True)
        idx = np.concatenate([members[ids[i]] for i in pick])
        v = fn(idx)
        if math.isfinite(v):
            vals.append(v)
    a = (1 - K.CI_OTHER) / 2
    return (float(np.quantile(vals, a)), float(np.quantile(vals, 1 - a))) if vals else (float("nan"), float("nan"))


def load_calibration():
    c = C.read_json(CALIB)
    if not c or "snr" not in c or "phi" not in c:
        return None
    return c


def snr_from_phi(phi: float, calib):
    """(kind, CSF SNR): ('value', s) by log-log interpolation inside the calibrated range (phi falls as SNR rises); ('bound', s_lb) when
    phi is at or below phi_at_bound (the instrument saturates: only SNR >= s_lb is known); ('outside', nan) above the largest phi."""
    import numpy as np
    s, p = np.asarray(calib["snr"], float), np.asarray(calib["phi"], float)
    if not math.isfinite(phi):
        return "outside", float("nan")
    if phi <= calib["phi_at_bound"]:
        return "bound", float(calib["snr_lower_bound"])
    if phi > p.max():
        return "outside", float("nan")
    o = np.argsort(p)
    return "value", float(np.exp(np.interp(np.log(phi), np.log(p[o]), np.log(s[o]))))


def ols_slope(y, X):
    import numpy as np
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    return float(b[1])


def d4(sub_rows, pt, calib, boot: bool) -> dict:
    """The CSF noise-floor instrument and its readings (plan 18-5 D4)."""
    import numpy as np
    out = dict(calibrated=calib is not None, n=0, n_bound=0, outside=0, no_csf=0, label="D4: no calibration file")
    if calib is None:
        return out
    recs, bounds = [], []
    for r in sub_rows:
        p = pt.get(r["key"])
        if not p or p.get("status") != "ok" or not r.get("centre"):
            continue
        b0c, stc, b0n, ndin = (_f(p.get(k)) for k in ("CSF_b0", "CSF_St", "NAWM_b0", "NAWM_NDI"))
        if not all(math.isfinite(x) and x > 0 for x in (b0c, b0n, ndin)) or not math.isfinite(stc):
            out["no_csf"] += 1
            continue
        kind, s_csf = snr_from_phi(stc / b0c, calib)
        if kind == "outside":
            out["outside"] += 1
            continue
        if kind == "bound":
            bounds.append(s_csf * b0n / b0c)
            continue
        q = contrast_values(p, "WMH_core", "NAWM") if _f(r.get("WMH_core_vox")) >= K.MIN_WMH_VOX else None
        recs.append(dict(snr=s_csf * b0n / b0c, ndi_n=ndin, centre=r["centre"], age=_f(r.get("age")),
                         delta=q["delta"] if q else float("nan"), lRin=q["lRin"] if q else float("nan"),
                         core_vox=q["core_vox"] if q else float("nan")))
    out["n"], out["n_bound"] = len(recs), len(bounds)
    denom = len(recs) + len(bounds) + out["outside"]           # participants with a CSF reference
    out["n_ref"] = denom
    if len(bounds) >= K.K_CELL:
        out["bound_median"], out["bound_q1"] = float(np.median(bounds)), float(np.percentile(bounds, 25))
    out["share_bound"] = len(bounds) / denom if denom >= K.K_CELL else float("nan")
    if math.isfinite(out["share_bound"]) and out["share_bound"] >= 0.8 and out.get("bound_median", 0.0) > SIM_SNR_REACH:
        out["label"] = "D4 (a): a floor of the simulated size excluded for most participants"
        return out
    if len(recs) < N_READ:
        out["label"] = "D4: too few participants with an SNR value"
        return out
    snr = np.array([x["snr"] for x in recs])
    out["snr_median"], out["snr_q1"], out["snr_q3"] = (float(np.median(snr)), float(np.percentile(snr, 25)), float(np.percentile(snr, 75)))
    if not boot:
        out["label"] = "D4: not computed (no bootstrap)"
        return out
    ls, ndi, cl = np.log(snr), np.array([x["ndi_n"] for x in recs]), [x["centre"] for x in recs]
    out["gate_rho"] = spearman(ls, ndi)
    out["gate_lo"], out["gate_hi"] = cluster_boot(lambda i: spearman(ls[i], ndi[i]), len(recs), cl, boot)
    out["gate"] = bool(math.isfinite(out["gate_hi"]) and out["gate_hi"] < 0)
    out["slopes"] = {}
    if not out["gate"]:
        out["label"] = "D4 (c): the instrument is uninformative"
        return out
    sel = [i for i, x in enumerate(recs) if all(math.isfinite(x[k]) for k in ("delta", "lRin", "age", "core_vox"))]
    if len(sel) < N_READ:
        out["label"] = "D4: gate passed, too few participants with a core contrast"
        return out
    X = np.column_stack([np.ones(len(sel)), ls[sel], np.array([recs[i]["age"] for i in sel]),
                         np.log([recs[i]["core_vox"] for i in sel])])
    csel = [cl[i] for i in sel]
    for y in ("delta", "lRin", "ndi_n"):
        Y = np.array([recs[i][y] for i in sel])
        lo, hi = cluster_boot(lambda j: ols_slope(Y[j], X[j]), len(sel), csel, boot)
        out["slopes"][y] = dict(n=len(sel), slope=ols_slope(Y, X), lo=lo, hi=hi)
    sl = out["slopes"]
    floor_like = sl["delta"]["lo"] > 0 and sl["lRin"]["hi"] < 0 and sl["ndi_n"]["hi"] < 0
    out["label"] = ("D4 (b): consistent with a noise-floor contribution" if floor_like
                    else "D4 (b2): the core values did not change with SNR as a noise floor would make them")
    return out


def group_stage(results, boot: bool = True) -> dict:
    C.require_frozen(results)
    qcd = A.qc_decisions(results)
    if not qcd:
        raise SystemExit("Stopped: this stage needs the QC record (_analysis/QC_DONE.json); nothing was written.")
    an = pathlib.Path(results) / "_analysis"
    for name, stage in ((RP.OUT_NAME, "roi"), ("dx_match.csv", "dx"), (OUT_NAME, "posthoc-checks session")):
        if not (an / name).exists():
            raise SystemExit(f"Stopped: the table of the {stage} stage does not exist yet; nothing was written.")
    rows = A.load_rows(results)
    facts = A.session_facts(results)
    steps, kept = A.exclusion_steps(rows, facts, qcd)
    pc = A.positive_control([r for r in kept if _f(r.get("WMH_vox")) >= K.MIN_WMH_VOX])
    if not pc["passed"]:
        raise SystemExit("Stopped: the positive control failed (median MD of WMH is not above NAWM); nothing was written.")
    labels, _ = A.eligible_groups(results)
    pt = {r["key"]: r for r in read_table(results)}
    pb = {r["key"]: r for r in PB.read_table(results)} if (an / PB.OUT_NAME).exists() else {}
    calib = load_calibration()
    status = {}
    for r in pt.values():
        status[r.get("status", "")] = status.get(r.get("status", ""), 0) + 1
    res = dict(n_kept=len(kept), table_status=status, groups=[], calibrated=calib is not None)
    for lab in labels:
        sub = [r for r in kept if r.get("group") == lab]
        if len(sub) < K.K_CELL:
            continue
        te = statistics.median(_f(r["te_ms"]) for r in sub)
        trs = [_f((pt.get(r["key"]) or {}).get("tr_ms")) for r in sub]
        trs = [t for t in trs if math.isfinite(t)]
        tr = float(statistics.median(trs)) if len(trs) >= K.K_CELL else float("nan")
        g = dict(label=lab, n_kept=len(sub), te=te, tr=tr, tr_n=len(trs), contrasts={}, mismatch_18_4=0)
        mism = set()
        for name, wroi, nroi, text in CONTRASTS + (NEGCTRL,):
            vals, cl = [], []
            for r in sub:
                p = pt.get(r["key"])
                need_n = K.MIN_WMH_VOX if name == "negctrl" else 0
                if (not p or p.get("status") != "ok" or not r.get("centre") or _f(p.get(f"{wroi}_vox")) < K.MIN_WMH_VOX
                        or _f(p.get(f"{nroi}_vox")) < need_n):
                    continue
                q = contrast_values(p, wroi, nroi)
                if q is None:
                    continue
                vals.append(q)
                cl.append(r["centre"])
                q4 = pb.get(r["key"])
                if q4 and wroi in PB.ROIS:
                    for roi in (wroi, nroi):
                        if abs(_f(q4.get(f"{roi}_Sin")) - _f(p.get(f"{roi}_Sin"))) > 1e-6 * max(1.0, abs(_f(p.get(f"{roi}_Sin")))):
                            mism.add((r["key"], roi))
            e = summarise(vals, cl, boot)
            e.update(name=name, text=text, vals=vals, centres=cl)
            g["contrasts"][name] = e
        g["mismatch_18_4"] = len(mism)
        neg = g["contrasts"]["negctrl"]
        shift = abs(neg["q"]["lRin"]["mean"]) if "lRin" in neg["q"] else float("nan")
        g["negctrl_shift"] = shift
        g["joint"] = {}
        if math.isfinite(tr):
            for name, *_ in CONTRASTS:
                e = g["contrasts"][name]
                sh = shift if name in WHOLE_NAWM else 0.0
                g["joint"][name] = "negative control missing" if (name in WHOLE_NAWM and not math.isfinite(sh)) else joint_status(e, te, tr, sh)
        g["water"] = {}
        if math.isfinite(tr):
            import numpy as np
            for name in D3_CONTRASTS:
                e = g["contrasts"][name]
                if e["n"] < N_READ or "delta" not in e["q"]:
                    g["water"][name] = dict(reading="too few")
                    continue
                cells = {}
                for kl in RS.K_GRID["k_l"]:
                    for kn in RS.K_GRID["k_n"]:
                        qv = np.array([v["lRin"] - math.log(RS.tissue_ratio(v["fwf_w"], v["fwf_n"], kl, kn)) for v in e["vals"]])
                        lo, hi = S.bootstrap_mean(qv, np.asarray(e["centres"]), K.CI_OTHER) if boot else (float("nan"), float("nan"))
                        sh = shift if name in WHOLE_NAWM else 0.0
                        cells[f"{kl}|{kn}"] = joint_status(e, te, tr, sh, q_override=dict(hi=hi))
                within = [k for k, s in cells.items() if s == "within prior"]
                if any(s.startswith("not computed") for s in cells.values()):
                    reading = "not computed"
                elif not within:
                    reading = "D3 (a): no (k_L, k_N) cell reaches it inside the prior"
                else:
                    reading = f"D3 (b): reached inside the prior at {len(within)} of {len(cells)} (k_L, k_N) cells"
                g["water"][name] = dict(cells=cells, reading=reading, within=within)
        g["d4"] = d4(sub, pt, calib, boot)
        kept_pt = [pt.get(r["key"]) for r in sub if pt.get(r["key"])]
        norms = [p.get("norm") for p in kept_pt if p.get("norm") in ("0", "1", 0, 1)]
        g["norm"] = dict(n=len(norms), yes=sum(int(x) for x in norms))
        coils = {}
        for p in kept_pt:
            c = p.get("coil") or "(not recorded)"
            coils[c] = coils.get(c, 0) + 1
        g["coils"] = coils
        if not math.isfinite(tr):
            g["no_tr"] = True
        for e in g["contrasts"].values():
            e.pop("vals", None)
            e.pop("centres", None)
        res["groups"].append(g)
    gs = res["groups"]
    res["combined"] = {name: combine([g["joint"].get(name, "too few") for g in gs]) for name, *_ in CONTRASTS}
    res["d2_label"] = d2_label(res["combined"]["core_pv"], res["combined"]["core_deep"])
    d3 = []
    for g in gs:
        rd = [g["water"].get(n, {}).get("reading", "too few") for n in ("core", "core_pv", "core_deep")]
        if any(x.startswith("not computed") for x in rd):
            d3.append("not computed")
        elif any(x.startswith("D3 (b)") for x in rd):
            d3.append("D3 (b)")
        elif any(x.startswith("D3 (a)") for x in rd):
            d3.append("D3 (a)")
        else:
            d3.append("too few")
    res["d3_label"] = combine(d3)
    d4s = [g["d4"]["label"] for g in gs]
    res["d4_label"] = d4s[0] if d4s and len(set(d4s)) == 1 else ("D4: groups differ (" + "; ".join(d4s) + ")" if d4s else "D4: no group")
    return res


# ------------------------------------------------------------------------------------------------ report
def _exp(x):
    return math.exp(x) if isinstance(x, (int, float)) and math.isfinite(x) else float("nan")


def render(res) -> str:
    sid = "; ".join(f"{n} {C.script_id(HERE / n)}" for n in SCRIPTS if (HERE / n).exists())
    rid = f"relaxsens.py {C.script_id(HERE.parent / 'relaxsens' / 'relaxsens.py')}"
    cal = f"csf_calibration.json {C.script_id(CALIB)}" if CALIB.exists() else "csf_calibration.json missing (D4 not run)"
    st = res["table_status"]
    out = ["# ADNI analysis: further checks of the within-person lesion contrasts (post hoc, exploratory; plan section 18-5)", "",
           "Post hoc (defined after the results of plan section 18-4), exploratory; rules and readings fixed in plan section 18-5 before "
           "any value of these checks was computed. No test and no adjustment for multiplicity; it changes no reading of the plan.", "",
           f"Scripts (sha256 starts): {sid}; {rid}; {cal}. Cells of 1 to 4 participants read <5; statistics from fewer than 5 "
           f"participants are not shown. Intervals: centre bootstrap, {K.BOOT:,} draws of centres, seed {K.SEED}, "
           f"{K.CI_OTHER * 100:g} % percentile interval; jackknife: the range of the mean when one centre is left out.", "",
           "Readings (plan 18-5): joint = does relaxation alone, at any control setting of the prior, reach the 95 % upper ends of Delta "
           f"and R_in at once (within prior, outside prior only or not reached); too few under {N_READ} participants; undecided when "
           "leaving out one centre changes the reading. For main and core the |mean log R_in| of the negative control is added to the "
           "upper end of R_in first.", "",
           "## Sessions", "",
           "Sessions in the participant-level table by status: " + "; ".join(f"{k} {R.cnt(v)}" for k, v in sorted(st.items())) + ". "
           f"Participants left after E1 to E8: {R.cnt(res['n_kept'])}.", ""]
    for g in res["groups"]:
        tr = f"median TR {R.num(g['tr'])} ms ({R.cnt(g['tr_n'])} sidecars)" if math.isfinite(g["tr"]) else "median TR not shown"
        out += [f"## Group {g['label']} (median TE {g['te']:g} ms; {tr}; participants kept {R.cnt(g['n_kept'])})", ""]
        rows = []
        for name, e in g["contrasts"].items():
            if not e["q"]:
                rows.append((name, R.cnt(e["n"]), R.DASH, "(fewer than 5 participants: not shown)", R.DASH, R.DASH, R.DASH))
                continue
            for qn in QN:
                if qn not in e["q"]:
                    continue
                q = e["q"][qn]
                jk = e["jack"].get(qn)
                rows.append((name, R.cnt(e["n"]), R.cnt(e["G"]), QTEXT[qn], R.num(q["mean"]), R.iv(q["lo"], q["hi"]),
                             R.iv(*jk) if jk else R.DASH))
        out += R.table(["contrast", "n", "centres", "quantity", "mean", "95 % bootstrap interval", "jackknife range"], rows)
        out += ["Contrasts: " + "; ".join(f"{e['name']} = {e['text']}" for e in g["contrasts"].values()) + ".",
                f"Participant ROIs whose S_in differs from the table of plan 18-4: {R.cnt(g['mismatch_18_4'])}.", "",
                f"Negative control |mean log R_in| added for main and core: {R.num(g['negctrl_shift'])}.", ""]
        if g.get("no_tr"):
            out += ["Fewer than 5 kept sidecars give a TR: the joint readings (D2, D3) are not computed for this group.", ""]
        out += R.table(["contrast", "joint reading (D2)"], [(k, v) for k, v in g["joint"].items()])
        out += [""]
        wrows = []
        for name, w in g["water"].items():
            cells = w.get("cells", {})
            wrows.append((name, w["reading"], "; ".join(f"k_L {k.split('|')[0]}, k_N {k.split('|')[1]}: {v}" for k, v in cells.items()) or R.DASH))
        out += R.table(["contrast", "free-water grid reading (D3)", "cells"], wrows) + [""]
        d = g["d4"]
        if not d.get("calibrated"):
            out += ["D4: no calibration file; not run.", ""]
        else:
            line = (f"D4: participants with a CSF reference {R.cnt(d.get('n_ref', 0))} (without one {R.cnt(d.get('no_csf', 0))}): "
                    f"with an SNR value {R.cnt(d['n'])}, with only a lower bound (instrument saturated) {R.cnt(d.get('n_bound', 0))}, "
                    f"above the calibrated range {R.cnt(d.get('outside', 0))}; share with only a bound {R.num(d.get('share_bound', float('nan')))}.")
            if "bound_median" in d:
                line += (f" Lower bound of the effective NAWM SNR: median {R.num(d['bound_median'])}, first quartile {R.num(d['bound_q1'])} "
                         f"(the simulated floor reached the core deficit at SNR {SIM_SNR_REACH:g}).")
            if "snr_median" in d:
                line += (f" Effective NAWM SNR where a value is given: median {R.num(d['snr_median'])} (quartiles {R.num(d['snr_q1'])}, "
                         f"{R.num(d['snr_q3'])}).")
            if "gate_rho" in d:
                line += (f" Validity gate: Spearman of NAWM NDI on log SNR {R.num(d['gate_rho'])} {R.iv(d['gate_lo'], d['gate_hi'])} -> "
                         f"{'passed' if d['gate'] else 'not passed'}.")
            out += [line, f"Reading: {d['label']}.", ""]
            if d.get("slopes"):
                out += R.table(["outcome", "n", "slope on log SNR (age, log core voxels)", "95 % bootstrap interval"],
                               [(k, R.cnt(v["n"]), R.num(v["slope"]), R.iv(v["lo"], v["hi"])) for k, v in d["slopes"].items()]) + [""]
        out += [f"D5: sidecars with NORM in ImageType {R.cnt(g['norm']['yes'])} of {R.cnt(g['norm']['n'])}; receive coils: "
                + "; ".join(f"{k} {R.cnt(v)}" for k, v in sorted(g["coils"].items())) + ".", ""]
    if not res["groups"]:
        out += ["No scanner group with 20 or more participants and 5 or more kept participants.", ""]
    else:
        out += ["## Over the scanner groups (plan 18-5)", ""]
        out += R.table(["contrast", "joint reading over the groups"], [(k, v) for k, v in res["combined"].items()]) + [""]
        out += [f"Pre-written sentences selected: {res['d2_label']}; {res['d3_label']}; {res['d4_label']}.", ""]
    return "\n".join(out) + "\n"


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results")
    ap.add_argument("--out", required=True, help="group-level report in the share folder (outside the results folder)")
    ap.add_argument("--force", action="store_true", help="compute every session again")
    ap.add_argument("--no-boot", action="store_true", help="skip the bootstrap (for a quick look only)")
    a = ap.parse_args(argv)
    C.require_frozen(a.results)
    if not A.qc_decisions(a.results):
        raise SystemExit("Stopped: this stage needs the QC record (_analysis/QC_DONE.json); nothing was run.")
    C.outside_zone(a.out, a.results)
    try:
        info = session_stage(a.results, a.force)
        line = (f"Post hoc checks table: sessions {info['sessions']}, computed {info['computed']}, kept from before {info['skipped']}, "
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
    print(f"Post hoc checks report written: groups {len(res['groups'])}, participants kept {res['n_kept']}.")


if __name__ == "__main__":
    main()
