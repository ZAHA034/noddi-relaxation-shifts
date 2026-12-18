"""ROI masks of the analysis plan (section 6), made in FLAIR space and carried to the diffusion grid as partial-volume fractions.

Run in the data zone after wmh_segment.py and wmh_register.py. This stage does not read NODDI values, so it may run before the plan
is frozen, but it needs the author's choice WMH_MODE (adni_constants.py): without it the program stops.

Per key folder results/<key>/ (inputs: flair.nii.gz, b0.nii.gz, mask.nii.gz, wmh/synthseg.nii.gz, wmh/wmh_prob.nii.gz [segcsvd],
wmh/truenet_prob.nii.gz [TrUE-Net; only the union mode and liberal-truenet need it], wmh/flair2b0.mat from wmh_register.py):

  masks in FLAIR space (plan 6; constants of adni_constants.py)
    WMH       main tool above its cut (SEGCSVD_THR or TRUENET_THR) without the SynthSeg labels cortex, ventricles, CSF, cerebellum,
              brainstem
    WMH_alt   the other tool in the same way (union mode; sensitivity S1)       WMH_inter  both tools (union mode; S2)
    EXCL      what NAWM keeps away from: union mode = the union of the two binary masks; liberal-segcsvd / liberal-truenet = the one
              tool's probability at or above its liberal cut (TRUENET_LIBERAL_THR / SEGCSVD_LIBERAL_THR from the plan's line)
    NAWM      SynthSeg cerebral white matter (2, 41) without every voxel within RIM_MM (Euclidean, voxel size respected, <=) of EXCL
    NAWM6     the same with RIM_SENS_MM (S3)
    CSF       ventricles and CSF labels                          WM   cerebral white matter (for the mask-cover check E7)
    *_pv / *_deep   WMH and NAWM split at PV_MM from the lateral ventricles (labels 4, 5, 43, 44; S5)
  Each mask becomes a fraction map on the diffusion grid: every diffusion voxel is cut into SUPERSAMPLE^3 sub-points, each is
  moved to FLAIR space with the inverse of wmh/flair2b0.mat (as a world matrix, wmh_register.world_matrix) and read by nearest
  neighbour; the fraction of sub-points inside the mask is the value.
Written inside results/<key>/roi/: f_roi.nii.gz (4-D, one volume per mask, diffusion grid), roi_masks.json (names, mode, cuts, voxel
counts in FLAIR space, E7 cover). Resumable (done keys are skipped; --force repeats), STOP file as in the other stages.
Terminal and the optional share report: counts only.

    python roi_masks.py <results folder> [--workers 4] [--out <share>/roi_masks_summary.md]
    python roi_masks.py --selftest
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import json
import pathlib
import sys
import tempfile

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import adni_common as C  # noqa: E402
import adni_constants as K  # noqa: E402
import wmh_register as W  # noqa: E402

LAT_VENT = (4, 5, 43, 44)
NAMES = ("WMH", "WMH_alt", "WMH_inter", "NAWM", "NAWM6", "CSF", "WM", "WMH_pv", "WMH_deep", "NAWM_pv", "NAWM_deep")
OUT_DIR, OUT_F, OUT_JSON = "roi", "f_roi.nii.gz", "roi_masks.json"


def _np():
    import numpy as np
    from scipy import ndimage as ndi
    return np, ndi


def edt_mm(target, zooms):
    """Euclidean distance (mm) of every voxel to the nearest True voxel of target; +inf when target is empty."""
    np, ndi = _np()
    if not target.any():
        return np.full(target.shape, np.inf)
    return ndi.distance_transform_edt(~target, sampling=[float(z) for z in zooms[:3]])


def build_flair_masks(lab, zooms, p_segcsvd, p_truenet, mode: str, liberal: float = None, main_tool: str = "segcsvd") -> dict:
    """Boolean masks (dict, names as in the module text) from the label image and the two probability maps (arrays on one grid;
    p_truenet may be None when the mode does not need it). mode: adni_constants.WMH_MODES. main_tool (union mode only):
    "segcsvd" (plan) or "truenet" (the role swap of plan 4-2). Returns the masks and, under the key "_available", which of the
    sensitivity ROIs exist in this mode."""
    np, _ = _np()
    lab = np.asarray(lab).astype(int)
    not_wmh = np.isin(lab, W.LABELS_NOT_WMH)
    seg_bin = np.asarray(p_segcsvd) >= K.SEGCSVD_THR if p_segcsvd is not None else None
    tru_bin = np.asarray(p_truenet) >= K.TRUENET_THR if p_truenet is not None else None
    avail = {"WMH_alt": False, "WMH_inter": False}
    if mode == "union":
        if seg_bin is None or tru_bin is None:
            raise ValueError("union mode needs both probability maps")
        main, other = (seg_bin, tru_bin) if main_tool == "segcsvd" else (tru_bin, seg_bin)
        excl = main | other
        avail = {"WMH_alt": True, "WMH_inter": True}
    elif mode == "liberal-segcsvd":
        main, other = seg_bin, None
        excl = np.asarray(p_segcsvd) >= liberal
    elif mode == "liberal-truenet":
        main, other = tru_bin, None
        excl = np.asarray(p_truenet) >= liberal
    else:
        raise ValueError("unknown mode")
    z = np.zeros(lab.shape, bool)
    base = np.isin(lab, W.LABELS_WM)
    dist = edt_mm(excl, zooms)
    m = dict(WMH=main & ~not_wmh,
             WMH_alt=(other & ~not_wmh) if other is not None else z, WMH_inter=(main & other & ~not_wmh) if other is not None else z,
             EXCL=excl, NAWM=base & (dist > K.RIM_MM + 1e-9), NAWM6=base & (dist > K.RIM_SENS_MM + 1e-9),
             CSF=np.isin(lab, W.LABELS_CSF), WM=base)
    pv = edt_mm(np.isin(lab, LAT_VENT), zooms) <= K.PV_MM + 1e-9
    m.update(WMH_pv=m["WMH"] & pv, WMH_deep=m["WMH"] & ~pv, NAWM_pv=m["NAWM"] & pv, NAWM_deep=m["NAWM"] & ~pv)
    m["_available"] = avail
    return m


def carry_masks(masks: dict, src_affine, w_src2ref, ref_img, ss: int = None):
    """Fractions of every mask in NAMES on the grid of ref_img: array (nx, ny, nz, len(NAMES)), float32. The masks live on one grid
    with src_affine (voxel -> world); w_src2ref is the world matrix from that grid's world to the diffusion world."""
    np, ndi = _np()
    ss = K.SUPERSAMPLE if ss is None else ss
    nx, ny, nz = ref_img.shape[:3]
    bits = np.zeros(masks["WM"].shape, np.uint16)
    for i, n in enumerate(NAMES):
        bits |= masks[n].astype(np.uint16) << i
    to_src = np.linalg.inv(src_affine) @ np.linalg.inv(w_src2ref) @ ref_img.affine
    off = (np.arange(ss) + 0.5) / ss - 0.5
    ii, jj = (np.arange(nx)[:, None] + off[None, :]).ravel(), (np.arange(ny)[:, None] + off[None, :]).ravel()
    gi, gj = np.meshgrid(ii, jj, indexing="ij")
    out = np.zeros((nx, ny, nz, len(NAMES)), np.float32)
    for k in range(nz):
        pts = np.stack([np.repeat(gi[..., None], ss, 2), np.repeat(gj[..., None], ss, 2),
                        np.broadcast_to(k + off, gi.shape + (ss,)), np.ones(gi.shape + (ss,))])
        got = ndi.map_coordinates(bits, (to_src @ pts.reshape(4, -1))[:3], order=0, mode="constant", cval=0)
        for i in range(len(NAMES)):
            out[:, :, k, i] = ((got >> i) & 1).reshape(nx, ss, ny, ss, ss).mean((1, 3, 4))
    return out


def _on(img, ref, order):
    """The image on the grid of ref (nearest or linear), unchanged when the grids already agree."""
    import nibabel as nib
    import numpy as np
    from nibabel.processing import resample_from_to
    if img.shape[:3] == ref.shape[:3] and np.allclose(img.affine, ref.affine, atol=1e-4):
        return np.asarray(img.dataobj, dtype=np.float32)
    return np.asarray(resample_from_to(img, (ref.shape[:3], ref.affine), order=order).dataobj, dtype=np.float32)


def masks_session(sess, mode: str, liberal: float = None, main_tool: str = "segcsvd", force: bool = False, ss: int = None) -> dict:
    """One key folder. Returns {"status": "done"|"skipped"|"failed", "step": ...}; no message, path or value is kept."""
    import nibabel as nib
    import numpy as np
    sess = pathlib.Path(sess)
    out = sess / OUT_DIR
    rec = C.read_json(out / OUT_JSON)
    if rec and rec.get("status") == "done" and not force:
        return dict(status="skipped")
    w = sess / "wmh"
    need = [sess / "flair.nii.gz", sess / "b0.nii.gz", sess / "mask.nii.gz", w / "synthseg.nii.gz", w / "flair2b0.mat"]
    if mode in ("union", "liberal-segcsvd"):
        need.append(w / "wmh_prob.nii.gz")
    if mode in ("union", "liberal-truenet"):
        need.append(w / "truenet_prob.nii.gz")
    if not all(f.exists() for f in need):
        return dict(status="failed", step="inputs")
    step = "start"
    try:
        out.mkdir(exist_ok=True)
        fl = nib.load(str(sess / "flair.nii.gz"))
        ref = nib.load(str(sess / "b0.nii.gz"))
        step = "masks"
        lab = _on(nib.load(str(w / "synthseg.nii.gz")), fl, 0)
        ps = _on(nib.load(str(w / "wmh_prob.nii.gz")), fl, 1) if (w / "wmh_prob.nii.gz").exists() and mode != "liberal-truenet" else None
        pt = _on(nib.load(str(w / "truenet_prob.nii.gz")), fl, 1) if mode in ("union", "liberal-truenet") else None
        zooms = fl.header.get_zooms()[:3]
        m = build_flair_masks(lab, zooms, ps, pt, mode, liberal, main_tool)
        avail = m.pop("_available")
        step = "carry"
        wm = W.world_matrix(W.read_mat(w / "flair2b0.mat"), fl, ref)
        f = carry_masks(m, fl.affine, wm, ref, ss)
        step = "write"
        nib.save(nib.Nifti1Image(f, ref.affine), str(out / OUT_F))
        brain = np.asarray(nib.load(str(sess / "mask.nii.gz")).dataobj) > 0
        fwm = f[..., NAMES.index("WM")]
        cover = float(fwm[brain].sum() / fwm.sum()) if fwm.sum() > 0 else 0.0
        vox_ml = float(np.prod(zooms)) / 1000.0
        rec = dict(status="done", mode=mode, main_tool=main_tool, names=list(NAMES), available=avail, cover_wm=round(cover, 4),
                   flair_ml={n: round(float(m[n].sum()) * vox_ml, 3) for n in ("WMH", "WMH_alt", "WMH_inter", "EXCL", "NAWM", "NAWM6")},
                   params=dict(rim_mm=K.RIM_MM, rim_sens_mm=K.RIM_SENS_MM, pv_mm=K.PV_MM, supersample=ss or K.SUPERSAMPLE,
                               segcsvd_thr=K.SEGCSVD_THR, truenet_thr=K.TRUENET_THR, liberal=liberal))
        C.atomic_write(out / OUT_JSON, json.dumps(rec, indent=1))
    except Exception as e:                                   # noqa: BLE001 — recorded as a failure, never echoed
        res = dict(status="failed", step=step, error=type(e).__name__)
        C.atomic_write(out / OUT_JSON, json.dumps(res))
        return res
    return rec


def run(results, mode: str, liberal: float = None, main_tool: str = "segcsvd", workers: int = 2, force: bool = False,
        ss: int = None) -> dict:
    keys = [d for d in C.session_dirs(results) if (d / "wmh").exists()]
    counts = dict(sessions=len(keys), done=0, skipped=0, failed=0, deferred=0, by_step={}, _keys=[d.name for d in keys])

    def one(d):
        if C.stop_requested(results):
            return dict(status="deferred")
        return masks_session(d, mode, liberal, main_tool, force, ss)
    with cf.ThreadPoolExecutor(max_workers=max(1, workers)) as ex:
        for res in ex.map(one, keys):
            counts[res["status"]] += 1
            if res["status"] == "failed":
                counts["by_step"][res.get("step", "?")] = counts["by_step"].get(res.get("step", "?"), 0) + 1
    return counts


def report(counts, mode: str, k: int = C.K_MIN) -> str:
    out = ["# ROI masks in diffusion space: group-level run summary", "",
           f"Made by roi_masks.py, sha256 starts {C.script_id(__file__)}. WMH mode: {mode}; rim {K.RIM_MM} mm (sensitivity "
           f"{K.RIM_SENS_MM} mm); periventricular band {K.PV_MM} mm; supersample {K.SUPERSAMPLE}. Cells of 1 to 4 sessions read <5.", "",
           f"Sessions: {C.cell(counts['sessions'], k)}; done now {C.cell(counts['done'], k)}; skipped (done before) "
           f"{C.cell(counts['skipped'], k)}; failed {C.cell(counts['failed'], k)}; not started (stop file) {C.cell(counts['deferred'], k)}.", ""]
    if counts["by_step"]:
        out += ["Failed by step: " + "; ".join(f"{s}: {C.cell(n, k)}" for s, n in sorted(counts["by_step"].items())) + ".", ""]
    return "\n".join(out)


# ---------------------------------------------------------------- synthetic data and self test
def _toy():
    """A 24^3 grid at 1 mm: a block of white matter, a ventricle, one lesion; probabilities 0.9 in the lesion."""
    np, _ = _np()
    lab = np.zeros((24, 24, 24), int)
    lab[2:22, 2:22, 2:22] = 3
    lab[5:19, 5:19, 5:19] = 2
    lab[10:14, 10:14, 10:14] = 4
    p = np.zeros(lab.shape, np.float32)
    p[15:17, 7:9, 7:9] = 0.9
    return lab, p


def selftest() -> None:
    np, _ = _np()
    lab, p = _toy()
    m = build_flair_masks(lab, (1, 1, 1), p, None, "liberal-segcsvd", 0.1)
    assert m["WMH"].sum() == 8 and m["NAWM"].sum() > 0 and not (m["NAWM"] & m["WMH"]).any()
    assert m["NAWM6"].sum() < m["NAWM"].sum()
    with tempfile.TemporaryDirectory() as td:
        bare = pathlib.Path(td) / "plan.md"
        bare.write_text("분석 고정 값: RIM_MM=3\n", encoding="utf-8")
        try:
            K.wmh_mode(bare)
            raise AssertionError("WMH_MODE was accepted without the author's choice")
        except SystemExit:
            pass
    print("selftest passed: toy masks (rim, bands) and the refusal without the author's WMH_MODE.")


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results", nargs="?")
    ap.add_argument("--wmh-mode", help="only for the synthetic dry run; the real mode is read from the plan's constants line")
    ap.add_argument("--main-tool", choices=("segcsvd", "truenet"), default="segcsvd", help="union mode: which tool is the main one "
                    "(plan 4-2 role swap)")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--out")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args(argv)
    if a.selftest:
        selftest()
        return
    if not a.results:
        ap.error("give the results folder, or --selftest")
    mode = C.resolve_choice(a.results, "WMH_MODE", a.wmh_mode)
    liberal = K.liberal_thr(mode) if mode.startswith("liberal") else None
    try:
        counts = run(a.results, mode, liberal, a.main_tool, a.workers, a.force)
        if a.out:
            C.write_group_report(report(counts, mode), a.out, a.results, keys=counts["_keys"])
    except SystemExit:
        raise
    except Exception as e:                                   # never echo the message: it may contain a path
        raise SystemExit(f"Stopped with an internal error of type {type(e).__name__}.") from None
    print(f"ROI masks: sessions {counts['sessions']}, done {counts['done']}, skipped {counts['skipped']}, failed {counts['failed']}, "
          f"not started {counts['deferred']}.")


if __name__ == "__main__":
    main()
