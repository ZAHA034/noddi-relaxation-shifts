"""Participant-level ROI values of the analysis plan (sections 6 and 7) from the fraction maps of roi_masks.py.

THIS STAGE READS NODDI VALUES: it refuses to run before the analysis plan is frozen (adni_common.require_frozen; the synthetic dry
run is the only other way through). roi_extract.py (the earlier version) stays for the sensitivity sources fa and t1.

Per key folder results/<key>/ (inputs: roi/f_roi.nii.gz and roi/roi_masks.json from roi_masks.py, NDI, ODI, FWF, FA, MD, mask):
  diffusion-space rules (plan 6, constants of adni_constants.py)
    WMH       f_WMH >= F_WMH and f_CSF <= F_CSF_MAX inside the diffusion brain mask      (WMH_core: f_WMH >= F_WMH_CORE, S4)
    NAWM      f_NAWM >= F_NAWM inside the mask                                            (NAWM6: the same on the 6 mm rim map, S3)
    WMH_alt, WMH_inter, WMH_pv, WMH_deep, NAWM_pv, NAWM_deep: the same rules on their own fraction maps (S1, S2, S5)
  The maps NDI, ODI, FWF, FA, MD never choose a voxel. Each ROI value is the plain mean of the voxels that pass; the voxel count is kept.
  Coordinates (plan 7): the ROI means are changed AFTER averaging, fractions clipped to [CLIP, 1 - CLIP]: x = logit NDI,
  lf = logit FWF, y = lf - ln NDI; the number of ROI means that the clip touched is kept. The mean of the voxel-wise changed values
  (sensitivity S7) is kept for x and lf of the main ROIs (xv, lfv).
Output (participant level, inside the data zone only): <results>/_analysis/roi_table.csv. The terminal gets counts only.

    python roi_plan.py <results folder>
    python roi_plan.py --selftest      (the selftest sets the freeze check aside by monkeypatching nothing: it uses the synthetic cohort mark)
"""
from __future__ import annotations

import argparse
import csv
import math
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import adni_common as C  # noqa: E402
import adni_constants as K  # noqa: E402
import adni_tier as T  # noqa: E402
import roi_masks as RM  # noqa: E402

MAPS = ("NDI", "ODI", "FWF", "FA", "MD")
OUT_NAME = "roi_table.csv"
# ROI name -> (fraction map name, threshold constant name, CSF rule applies)
RULES = {"WMH": ("WMH", "F_WMH", True), "WMH_core": ("WMH", "F_WMH_CORE", True), "WMH_alt": ("WMH_alt", "F_WMH", True),
         "WMH_inter": ("WMH_inter", "F_WMH", True), "WMH_pv": ("WMH_pv", "F_WMH", True), "WMH_deep": ("WMH_deep", "F_WMH", True),
         "NAWM": ("NAWM", "F_NAWM", False), "NAWM6": ("NAWM6", "F_NAWM", False), "NAWM_pv": ("NAWM_pv", "F_NAWM", False),
         "NAWM_deep": ("NAWM_deep", "F_NAWM", False)}
ROIS = tuple(RULES)
VOXELWISE = ("WMH", "NAWM")


def roi_voxels(f, brain, name: str):
    """Boolean ROI from the fraction maps f (dict name -> array on the diffusion grid) and the brain mask (rules of plan 6)."""
    frac, thr, csf_rule = RULES[name]
    sel = (f[frac] >= getattr(K, thr)) & brain
    if csf_rule:
        sel &= f["CSF"] <= K.F_CSF_MAX
    return sel


def clipped_logit(p: float):
    """(value, was clipped) of logit(p) for a fraction p, clipped to [CLIP, 1 - CLIP]."""
    q = min(max(p, K.CLIP), 1 - K.CLIP)
    return math.log(q / (1 - q)), q != p


def coords(ndi: float, fwf: float):
    """(x, lf, y, clipped) of ROI means: x = logit NDI, lf = logit FWF, y = lf - ln NDI (NDI clipped before the logarithm)."""
    x, c1 = clipped_logit(ndi)
    lf, c2 = clipped_logit(fwf)
    return x, lf, lf - math.log(min(max(ndi, K.CLIP), 1 - K.CLIP)), bool(c1 or c2)


def b0_snr(b0, brain, roi, dilate: int = 10, min_bg: int = 500) -> float:
    """Spatial SNR proxy of the kept mean b0: median b0 inside a ROI (NAWM voxels) divided by the noise sigma estimated from the background
    (voxels farther than `dilate` voxels from the brain mask; the standard deviation of a noise-only magnitude image is sigma * sqrt(2 - pi/2)).
    The kept outputs hold no temporal SNR; this is a proxy. NaN when the background is smaller than min_bg voxels or the ROI is empty."""
    import numpy as np
    from scipy import ndimage as ndi
    b0 = np.asarray(b0, dtype=np.float64)
    far = ~ndi.binary_dilation(np.asarray(brain) > 0, iterations=dilate)
    bg = b0[far]
    bg = bg[np.isfinite(bg)]
    if bg.size < min_bg or not np.asarray(roi).any() or bg.std() == 0:
        return float("nan")
    return float(np.median(b0[np.asarray(roi)]) / (bg.std() / math.sqrt(2.0 - math.pi / 2.0)))


def session_row(sess) -> dict:
    import nibabel as nib
    import numpy as np
    sess = pathlib.Path(sess)
    row = dict(key=sess.name, status="ok")
    rec = C.read_json(sess / RM.OUT_DIR / RM.OUT_JSON)
    if not rec or rec.get("status") != "done":
        row["status"] = "roi masks missing"
        return row
    need = [sess / f"{m}.nii.gz" for m in MAPS] + [sess / "mask.nii.gz", sess / RM.OUT_DIR / RM.OUT_F]
    if not all(f.exists() for f in need):
        row["status"] = "input missing"
        return row
    fr = np.asarray(nib.load(str(sess / RM.OUT_DIR / RM.OUT_F)).dataobj)
    f = {n: fr[..., i] for i, n in enumerate(rec["names"])}
    brain = np.asarray(nib.load(str(sess / "mask.nii.gz")).dataobj) > 0
    maps = {m: np.asarray(nib.load(str(sess / f"{m}.nii.gz")).dataobj, dtype=np.float64) for m in MAPS}
    row["mode"] = rec["mode"]
    row["cover_wm"] = rec["cover_wm"]
    row["wmh_flair_ml"] = rec["flair_ml"]["WMH"]
    row["wmh_other_flair_ml"] = rec["flair_ml"]["WMH_alt"]
    row["mask_vox"] = int(brain.sum())
    b0f = sess / "b0.nii.gz"
    row["snr_b0"] = (b0_snr(nib.load(str(b0f)).get_fdata(), brain, roi_voxels(f, brain, "NAWM")) if b0f.exists() else float("nan"))
    for name in ROIS:
        sel = roi_voxels(f, brain, name)
        row[f"{name}_vox"] = int(sel.sum())
        if not sel.any():
            continue
        mv = {}
        for m in MAPS:
            v = maps[m][sel]
            v = v[np.isfinite(v)]
            mv[m] = float(v.mean()) if v.size else float("nan")
            row[f"{name}_{m}"] = mv[m]
        if math.isfinite(mv["NDI"]) and math.isfinite(mv["FWF"]):
            x, lf, y, cl = coords(mv["NDI"], mv["FWF"])
            row.update({f"{name}_x": x, f"{name}_lf": lf, f"{name}_y": y, f"{name}_clip": int(cl)})
        if name in VOXELWISE:
            n = maps["NDI"][sel]
            w = maps["FWF"][sel]
            ok = np.isfinite(n) & np.isfinite(w)
            if ok.any():
                n, w = np.clip(n[ok], K.CLIP, 1 - K.CLIP), np.clip(w[ok], K.CLIP, 1 - K.CLIP)
                row[f"{name}_xv"] = float(np.log(n / (1 - n)).mean())
                row[f"{name}_lfv"] = float(np.log(w / (1 - w)).mean())
    return row


def columns() -> list:
    cols = ["key", "group", "te_ms", "status", "mode", "cover_wm", "wmh_flair_ml", "wmh_other_flair_ml", "mask_vox", "snr_b0"]
    for r in ROIS:
        cols += [f"{r}_vox"] + [f"{r}_{m}" for m in MAPS] + [f"{r}_x", f"{r}_lf", f"{r}_y", f"{r}_clip"]
        if r in VOXELWISE:
            cols += [f"{r}_xv", f"{r}_lfv"]
    return cols


def run(results, check_freeze: bool = True) -> dict:
    if check_freeze:
        C.require_frozen(results)
    recs, _ = T.load_records(results)
    label = T.assign_groups(recs)["label"]
    te = {r["_subject"]: r["te"] for r in recs}
    rows = []
    for d in C.session_dirs(results):
        r = session_row(d)
        r["group"], r["te_ms"] = label.get(d.name, ""), te.get(d.name, "")
        rows.append(r)
    out_dir = C.inside_zone(pathlib.Path(results) / "_analysis", results)
    out_dir.mkdir(parents=True, exist_ok=True)
    f = out_dir / OUT_NAME
    tmp = f.with_name(f.name + ".tmp")
    with open(tmp, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=columns(), extrasaction="ignore", restval="")
        w.writeheader()
        w.writerows(rows)
    tmp.replace(f)
    counts = {}
    for r in rows:
        counts[r["status"]] = counts.get(r["status"], 0) + 1
    return dict(sessions=len(rows), status=counts)


def read_table(results) -> list:
    with open(pathlib.Path(results) / "_analysis" / OUT_NAME, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def selftest() -> None:
    """Pure checks without images: the coordinates, the clip and the voxel rules on small arrays."""
    import numpy as np
    x, lf, y, cl = coords(0.5, 0.2)
    assert abs(x) < 1e-12 and abs(y - (math.log(0.25) - math.log(0.5))) < 1e-12 and not cl
    assert coords(1.0, 0.0)[3] is True
    f = {"WMH": np.array([0.4, 0.5, 0.95]), "NAWM": np.array([0.89, 0.9, 1.0]), "CSF": np.array([0.0, 0.1, 0.11])}
    brain = np.array([True, True, True])
    assert roi_voxels(f, brain, "WMH").tolist() == [False, True, False]            # F_WMH 0.5 in, F_CSF_MAX 0.1 in, 0.11 out
    assert roi_voxels(f, brain, "NAWM").tolist() == [False, True, True]
    print("selftest passed: coordinates, clip and the voxel rules at their boundaries.")


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results", nargs="?")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args(argv)
    if a.selftest:
        selftest()
        return
    if not a.results:
        ap.error("give the results folder, or --selftest")
    C.require_frozen(a.results)
    try:
        info = run(a.results)
    except SystemExit:
        raise
    except Exception as e:                                   # never echo the message: it may contain a path or a value
        raise SystemExit(f"Stopped with an internal error of type {type(e).__name__}.") from None
    print(f"ROI table written inside the results folder. sessions {info['sessions']}; status counts "
          + ", ".join(f"{k}: {v}" for k, v in sorted(info["status"].items())) + ".")


if __name__ == "__main__":
    main()
