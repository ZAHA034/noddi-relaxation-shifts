"""Participant-level values in white-matter hyperintensities (WMH) and normal-appearing white matter (NAWM) in diffusion space.

Run in the data zone after wmh_segment.py and wmh_register.py. THIS STAGE READS NODDI VALUES: it refuses to run before the
analysis plan is frozen (pipeline.plan_frozen(), the same check as the roi stage of pipeline.run_session).

Per key folder results/<key>/ with a passing registration QC (wmh/register_qc.json, "pass": true):
  mask   = mask.nii.gz (diffusion brain mask)
  Source synthseg (default, as in the analysis plan; maps from wmh_register.py in wmh/):
  WMH    = f_wmh >= f_wmh_cut and f_csf <= f_csf_max inside the mask (f_* are partial-volume fractions of the diffusion
           voxel). Fewer than min_wmh_vox voxels -> the WMH values are left empty (status wmh_too_small) and the session
           stays out of the WMH-versus-NAWM contrast.
  NAWM   = f_wm >= f_nawm (SynthSeg cerebral white matter) inside the mask, minus every voxel whose centre lies within rim_mm
           millimetres (Euclidean, with the voxel size) of a voxel that holds any WMH (f_wmh_any > 0), so that lesion
           edges and undetected small lesions next to a detected one do not enter. Fewer than min_nawm_vox voxels ->
           status nawm_too_small.
  Sensitivity sources: fa (white matter = FA >= fa_thr; the plan does not use it because WMH lowers FA) and t1
  (wmh/wm_dwi.nii.gz from wmh_register.py --with-t1); both then use wmh_dwi.nii.gz as WMH, are eroded by wm_erode_vox voxels
  (6-connected) and keep rim_mm from the WMH voxels.
For each ROI: voxel count and the mean of NDI, ODI, FWF, FA, MD, and the logit coordinates of the ROI means as in the
manuscript's coordinates (stage1 lib.coords, CLIP 1e-4): x = logit(NDI), y = logit(FWF) - ln(NDI), z = ODI.
Output (participant level, inside the data zone only): <results>/_analysis/roi_values.csv. The terminal gets counts only.
All thresholds are parameters (RoiParams); the analysis plan fixes them before the first real session is read.

    python roi_extract.py <results folder> [--nawm-source synthseg|fa|t1] [--rim-mm 3] [--min-wmh-vox 10] ...
    python roi_extract.py --selftest      (the selftest sets the freeze check aside; it is the only place that does)
"""
from __future__ import annotations

import argparse
import csv
import dataclasses
import math
import pathlib
import sys
import tempfile

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import adni_common as C  # noqa: E402
import adni_tier as T  # noqa: E402

MAPS = ("NDI", "ODI", "FWF", "FA", "MD")
CLIP = 1e-4                       # same clip as decomp/stage1/lib.py
OUT_NAME = "roi_values.csv"


@dataclasses.dataclass
class RoiParams:
    nawm_source: str = "synthseg"  # "synthseg" (plan), or the sensitivity sources "fa" and "t1"
    fa_thr: float = 0.3           # source fa only (pipeline.WM_FA, used for QC, is 0.3)
    wm_erode_vox: int = 1         # sources fa and t1 only
    rim_mm: float = 3.0           # ANALYSIS_PLAN RIM_MM: NAWM keeps this distance from every WMH voxel
    f_wmh_cut: float = 0.5        # ANALYSIS_PLAN F_WMH
    f_nawm: float = 0.9           # ANALYSIS_PLAN F_NAWM
    f_csf_max: float = 0.1        # ANALYSIS_PLAN F_CSF_MAX
    min_wmh_vox: int = 10         # ANALYSIS_PLAN MIN_WMH_VOX
    min_nawm_vox: int = 1000      # ANALYSIS_PLAN MIN_NAWM_VOX


def logit_coords(ndi: float, fwf: float, odi: float) -> tuple:
    """(x, y, z) of an ROI mean as in decomp/stage1/lib.py coords(stage C3): x = logit(NDI), y = logit(FWF) - ln(NDI), z = ODI."""
    n = min(max(ndi, CLIP), 1 - CLIP)
    f = min(max(fwf, CLIP), 1 - CLIP)
    return math.log(n / (1 - n)), math.log(f / (1 - f)) - math.log(n), odi


def build_rois_fractions(f, mask, zooms, p: RoiParams) -> dict:
    """Source synthseg: boolean WMH and NAWM masks from the partial-volume fraction maps f (dict of arrays)."""
    import numpy as np
    from scipy import ndimage as ndi
    mask = np.asarray(mask) > 0
    wmh = (f["f_wmh"] >= p.f_wmh_cut) & (f["f_csf"] <= p.f_csf_max) & mask
    any_wmh = f["f_wmh_any"] > 0
    near = (ndi.distance_transform_edt(~any_wmh, sampling=[float(z) for z in zooms[:3]]) <= p.rim_mm
            if any_wmh.any() else np.zeros_like(any_wmh))
    return dict(WMH=wmh, NAWM=(f["f_wm"] >= p.f_nawm) & (f["f_csf"] <= p.f_csf_max) & mask & ~near)


def build_rois(fa, mask, wmh, wm_t1, zooms, p: RoiParams) -> dict:
    """Sources fa and t1: boolean WMH and NAWM masks from arrays (all in diffusion space)."""
    import numpy as np
    from scipy import ndimage as ndi
    mask, wmh = np.asarray(mask) > 0, np.asarray(wmh) > 0
    wm = (np.asarray(wm_t1) > 0) & mask if p.nawm_source == "t1" else (np.asarray(fa) >= p.fa_thr) & mask
    if p.wm_erode_vox > 0:
        wm = ndi.binary_erosion(wm, structure=ndi.generate_binary_structure(3, 1), iterations=p.wm_erode_vox)
    wmh_roi = wmh & mask
    if wmh.any():
        near = ndi.distance_transform_edt(~wmh, sampling=[float(z) for z in zooms[:3]]) <= p.rim_mm
    else:
        near = np.zeros_like(wmh)
    return dict(WMH=wmh_roi, NAWM=wm & ~near)


def roi_means(maps: dict, roi) -> dict:
    import numpy as np
    out = {}
    for name, a in maps.items():
        v = a[roi]
        v = v[np.isfinite(v)]
        out[name] = float(v.mean()) if v.size else float("nan")
    return out


def session_row(sess, p: RoiParams) -> dict:
    """One participant row (a dict) from a key folder; status explains an empty row."""
    import nibabel as nib
    import numpy as np
    sess = pathlib.Path(sess)
    row = dict(key=sess.name, status="ok")
    qc = C.read_json(sess / "wmh" / "register_qc.json")
    seg = C.read_json(sess / "wmh" / "segment.json") or {}
    row.update(reg_pass=int(bool(qc and qc.get("pass"))), wmh_flair_ml=(qc or {}).get("wmh_flair_ml", ""),
               icv_ml=seg.get("icv_ml", ""))
    if not qc or qc.get("status") != "done":
        row["status"] = "not registered"
        return row
    if not qc.get("pass"):
        row["status"] = "registration QC fail"
        return row
    fmaps = ("f_wmh", "f_wmh_any", "f_wm", "f_csf")
    need = [sess / f"{m}.nii.gz" for m in MAPS] + [sess / "mask.nii.gz"]
    need += [sess / "wmh" / f"{m}.nii.gz" for m in fmaps] if p.nawm_source == "synthseg" else [sess / "wmh" / "wmh_dwi.nii.gz"]
    if p.nawm_source == "t1":
        need.append(sess / "wmh" / "wm_dwi.nii.gz")
    if not all(f.exists() for f in need):
        row["status"] = "input missing"
        return row
    img = nib.load(str(sess / "mask.nii.gz"))
    maps = {m: nib.load(str(sess / f"{m}.nii.gz")).get_fdata() for m in MAPS}
    if p.nawm_source == "synthseg":
        rois = build_rois_fractions({m: nib.load(str(sess / "wmh" / f"{m}.nii.gz")).get_fdata() for m in fmaps}, img.get_fdata(),
                                    img.header.get_zooms(), p)
    else:
        wm_t1 = nib.load(str(sess / "wmh" / "wm_dwi.nii.gz")).get_fdata() if p.nawm_source == "t1" else None
        rois = build_rois(maps["FA"], img.get_fdata(), nib.load(str(sess / "wmh" / "wmh_dwi.nii.gz")).get_fdata(), wm_t1,
                          img.header.get_zooms(), p)
    for name, roi in rois.items():
        row[f"{name}_vox"] = int(roi.sum())
    small = []
    if row["WMH_vox"] < p.min_wmh_vox:
        small.append("wmh_too_small")
    if row["NAWM_vox"] < p.min_nawm_vox:
        small.append("nawm_too_small")
    row["status"] = "+".join(small) if small else "ok"
    for name, roi in rois.items():
        if (name == "WMH" and "wmh_too_small" in small) or (name == "NAWM" and "nawm_too_small" in small):
            continue
        mv = roi_means(maps, roi)
        row.update({f"{name}_{m}": mv[m] for m in MAPS})
        if all(math.isfinite(mv[m]) for m in ("NDI", "FWF", "ODI")):
            x, y, z = logit_coords(mv["NDI"], mv["FWF"], mv["ODI"])
            row.update({f"{name}_x": x, f"{name}_y": y, f"{name}_z": z})
    return row


def columns() -> list:
    cols = ["key", "group", "te_ms", "status", "reg_pass", "wmh_flair_ml", "icv_ml", "WMH_vox", "NAWM_vox"]
    for roi in ("WMH", "NAWM"):
        cols += [f"{roi}_{m}" for m in MAPS] + [f"{roi}_x", f"{roi}_y", f"{roi}_z"]
    return cols


def run(results, p: RoiParams = RoiParams(), check_freeze: bool = True) -> dict:
    if check_freeze:
        C.require_frozen(results)
    recs, _ = T.load_records(results)
    label = T.assign_groups(recs)["label"]
    te = {r["_subject"]: r["te"] for r in recs}
    rows = []
    for d in C.session_dirs(results):
        r = session_row(d, p)
        r["group"], r["te_ms"] = label.get(d.name, ""), te.get(d.name, "")
        rows.append(r)
    out_dir = C.inside_zone(pathlib.Path(results) / "_analysis", results)
    out_dir.mkdir(parents=True, exist_ok=True)
    f = out_dir / OUT_NAME
    tmp = f.with_name(f.name + ".tmp")
    with open(tmp, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=columns(), extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    tmp.replace(f)
    counts = {}
    for r in rows:
        counts[r["status"]] = counts.get(r["status"], 0) + 1
    return dict(sessions=len(rows), status=counts)


# ---------------------------------------------------------------- synthetic data and self test
def make_synthetic(results, n: int = 3) -> None:
    """Key folders with maps, mask, WMH in diffusion space and a passing registration record. WMH voxels have lower NDI and
    FA, higher FWF and MD than the white matter around them; the first session has a lesion, the last one none."""
    import nibabel as nib
    import numpy as np
    root = pathlib.Path(results)
    for i in range(n):
        d = root / f"{i * 7717 % 99991:05x}{i:03x}ef"
        (d / "wmh").mkdir(parents=True)
        shp = (40, 40, 40)
        g = np.stack(np.meshgrid(*[np.arange(s) - s / 2 for s in shp], indexing="ij"))
        r = np.sqrt((g[0] / 17) ** 2 + (g[1] / 17) ** 2 + (g[2] / 17) ** 2)
        mask, wm = r < 1.0, r < 0.8
        wmh = np.zeros(shp, bool)
        if i < n - 1:
            wmh[18:22, 18:22, 16:20] = True
            wmh &= wm
        far = wm & (np.sqrt(sum((g[k] - c) ** 2 for k, c in enumerate((0, 0, 0)))) > 0)
        base = dict(NDI=0.6, ODI=0.2, FWF=0.08, FA=0.55, MD=0.7e-3)
        les = dict(NDI=0.4, ODI=0.35, FWF=0.3, FA=0.3, MD=1.1e-3)
        aff = np.diag([2.0, 2.0, 2.0, 1.0])
        for m in MAPS:
            a = np.where(wm, base[m] + 0.01 * i, np.where(mask, base[m] * 0.5, 0.0))
            a = np.where(wmh, les[m], a)
            nib.save(nib.Nifti1Image(a.astype("float32"), aff), str(d / f"{m}.nii.gz"))
        nib.save(nib.Nifti1Image(mask.astype("uint8"), aff), str(d / "mask.nii.gz"))
        nib.save(nib.Nifti1Image(wmh.astype("uint8"), aff), str(d / "wmh" / "wmh_dwi.nii.gz"))
        nib.save(nib.Nifti1Image(wm.astype("uint8"), aff), str(d / "wmh" / "wm_dwi.nii.gz"))
        for name, arr in (("f_wmh", wmh), ("f_wmh_any", wmh), ("f_wm", wm), ("f_csf", np.zeros(shp, bool))):
            nib.save(nib.Nifti1Image(arr.astype("float32"), aff), str(d / "wmh" / f"{name}.nii.gz"))
        (d / "wmh" / "register_qc.json").write_text('{"status": "done", "pass": true, "wmh_flair_ml": 0.4}')
        (d / "wmh" / "segment.json").write_text('{"status": "done", "icv_ml": 1300.0}')
        (d / "main.json").write_text("{}")


def selftest() -> None:
    import numpy as np
    with tempfile.TemporaryDirectory() as td:
        res = pathlib.Path(td) / "results"
        res.mkdir()
        make_synthetic(res)
        real = C.PL.plan_frozen
        C.PL.plan_frozen = lambda: False                     # the freeze state of the repository must not change this test
        try:
            try:
                run(res)
                raise AssertionError("roi_extract ran before the freeze")
            except SystemExit:
                pass
        finally:
            C.PL.plan_frozen = real
        info = run(res, RoiParams(min_wmh_vox=5, min_nawm_vox=100), check_freeze=False)
        rows = {r["key"]: r for r in csv.DictReader(open(res / "_analysis" / OUT_NAME))}
        ok = [r for r in rows.values() if r["status"] == "ok"]
        assert len(ok) == 2 and info["status"].get("wmh_too_small") == 1, info
        for r in ok:
            assert float(r["WMH_NDI"]) < float(r["NAWM_NDI"]) - 0.1 and float(r["WMH_FWF"]) > float(r["NAWM_FWF"]) + 0.1
        x, y, z = logit_coords(0.5, 0.2, 0.3)
        assert abs(x) < 1e-12 and abs(y - (math.log(0.25) - math.log(0.5))) < 1e-12 and z == 0.3
    print("selftest passed: freeze refusal, lesion contrast, empty-lesion status and logit coordinates on synthetic maps.")


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results", nargs="?")
    ap.add_argument("--nawm-source", choices=("synthseg", "fa", "t1"), default=RoiParams.nawm_source)
    ap.add_argument("--f-wmh-cut", type=float, default=RoiParams.f_wmh_cut)
    ap.add_argument("--f-nawm", type=float, default=RoiParams.f_nawm)
    ap.add_argument("--f-csf-max", type=float, default=RoiParams.f_csf_max)
    ap.add_argument("--fa-thr", type=float, default=RoiParams.fa_thr)
    ap.add_argument("--wm-erode-vox", type=int, default=RoiParams.wm_erode_vox)
    ap.add_argument("--rim-mm", type=float, default=RoiParams.rim_mm)
    ap.add_argument("--min-wmh-vox", type=int, default=RoiParams.min_wmh_vox)
    ap.add_argument("--min-nawm-vox", type=int, default=RoiParams.min_nawm_vox)
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args(argv)
    if a.selftest:
        selftest()
        return
    if not a.results:
        ap.error("give the results folder, or --selftest")
    C.require_frozen(a.results)
    p = RoiParams(a.nawm_source, a.fa_thr, a.wm_erode_vox, a.rim_mm, a.f_wmh_cut, a.f_nawm, a.f_csf_max, a.min_wmh_vox,
                  a.min_nawm_vox)
    try:
        info = run(a.results, p)
    except SystemExit:
        raise
    except Exception as e:                                   # never echo the message: it may contain a path or a value
        raise SystemExit(f"Stopped with an internal error of type {type(e).__name__}.") from None
    print(f"ROI values written inside the results folder. sessions {info['sessions']}; status counts "
          + ", ".join(f"{k}: {v}" for k, v in sorted(info["status"].items())) + ".")


if __name__ == "__main__":
    main()
