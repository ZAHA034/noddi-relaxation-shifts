"""Phase 1, end to end on the synthetic participant (work/synth/src.json): every failure control of PLAN 3.9 that needs
refits (B0, Z, D2, D2-m, F, G, I, M2) is shown passing on clean synthetic input and failing on a planted fault.
Also: 4D-stack warp = separate 3D warps (bitwise), fast ROI path = repository roi path, and arm cells R/N/Q-d at P1, P6.
Output: code/e2/test_results/phase1_e2e.json
"""
from __future__ import annotations

import json
import pathlib
import sys
import time

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402

import e2_jobs as J  # noqa: E402
import e2_lib as L  # noqa: E402
import e2_run as RUN  # noqa: E402
import e2_summary as S  # noqa: E402

RES = HERE / "test_results"


def warp_identity(src: dict) -> dict:
    """The same native maps warped one by one (3D) and as one 4D stack must give identical template values."""
    import nibabel as nib
    wd = pathlib.Path(src["work"])
    sp = np.load(wd / "split.npz")
    hdr, aff, mask = sp["hdr_bytes"], sp["affine"], sp["mask"]
    maps = []
    for k in ("NDI", "ODI", "FWF"):
        maps.append(np.asarray(nib.load(src["stored"][k]).get_fdata(), np.float32))
    tmp = wd / "tmp_wi"
    tmp.mkdir(exist_ok=True)
    roi = L.RoiIndex.__new__(L.RoiIndex)
    roi.flat, roi.labels = sp["roi_flat"], sp["roi_labels"]
    four = J.warp_take(maps, aff, src["warp"], tmp, roi, hdr)
    three = np.stack([J.warp_take([m], aff, src["warp"], tmp, roi, hdr)[0] for m in maps])
    # and the stored file itself warped as in remeasure to_std_and_roi
    orig = np.stack([roi.take(np.asarray(nib.load(str(L.applywarp(pathlib.Path(src["stored"][k]), tmp / "o", pathlib.Path(src["warp"])))).dataobj, float))
                     for k in ("NDI", "ODI", "FWF")])
    for p in tmp.iterdir():
        p.unlink()
    tmp.rmdir()
    return dict(max_abs_4d_vs_3d=float(np.nanmax(np.abs(four - three))), max_abs_rewritten_vs_stored_file=float(np.nanmax(np.abs(three - orig))),
                n_roi_vox=int(len(roi.flat)))


def main():
    t0 = time.time()
    src = json.loads((L.WORK / "synth" / "src.json").read_text())
    w = RUN.Watcher(L.WORK / "synth" / "mem_e2e.log")
    w.start()
    out = {}
    # split (clean, with D2-m unit signals) and two planted B0 faults (B0 part only)
    fsrc = dict(src, work=str(L.WORK / "synth" / "fault_b0"))
    tasks = [("job_split", dict(src=dict(src, work=str(L.WORK / "synth" / f"fault_{f}")), fault=f, b0_only=True))
             for f in ("B0_dIso", "B0_bvecs_xflip")]
    have = (pathlib.Path(src["work"]) / "split.json").exists()
    if not have:
        tasks.insert(0, ("job_split", dict(src=src, d2m=True)))
    res = RUN.run_pool(tasks, w, "split + B0 faults")
    if not have:
        res = res[1:]
    sj = json.loads((pathlib.Path(src["work"]) / "split.json").read_text())
    out["split"] = {k: sj[k] for k in ("B0", "diag", "t_fit_s", "t_split_s", "wall_s", "kernel_sha256")}
    res = [None] + res
    ctx = {"sub-syn|TE72": S.Ctx(src)}
    out["B0_clean"] = S.control_B0(ctx)
    for r in res[1:]:
        b = r["B0"]
        out[f"B0_planted_{r['fault']}"] = dict(max_abs_map_diff=b["max_abs_map_diff"], max_abs_unit_ndi_diff=b["max_abs_unit_ndi_diff"],
                                                pass_=bool(b["max_abs_map_diff"] <= L.TOL_B0 and b["max_abs_unit_ndi_diff"] <= L.TOL_B0))
    out["warp_identity"] = warp_identity(src)
    # refit jobs, clean and planted
    jobs = [("job_sets", dict(src=src, job="zd", names=["Z", "N|base", "D2m"])),
            ("job_sets", dict(src=src, job="f1", names=["F|P1", "F|P2", "F|P3"])),
            ("job_sets", dict(src=src, job="f2", names=["F|P4", "F|P5", "F|P6"])),
            ("job_sets", dict(src=src, job="gim", names=["G", "I", "M2|P1", "M2|P6"])),
            ("job_sets", dict(src=src, job="rn", names=["R|P1", "R|P6", "N|P1", "N|P6"])),
            ("job_sets", dict(src=src, job="q", names=["Q-d|0|base", "Q-d|0|P1", "Q-d|0|P6", "Q-d|1|base", "Q-d|1|P1", "Q-d|1|P6"])),
            ("job_sets", dict(src=src, job="pz", names=["Z"], fault="Z_drop_residual", fault_sets=("Z",))),
            ("job_sets", dict(src=src, job="pf", names=["F|P1", "F|P6"], fault="F_double_delta", fault_sets=("F|P1", "F|P6"))),
            ("job_sets", dict(src=src, job="pg", names=["G"], fault="G_no_change", fault_sets=("G",))),
            ("job_sets", dict(src=src, job="pi1", names=["I"], fault="I_scale_intra_only", fault_sets=("I",))),
            ("job_sets", dict(src=src, job="pi2", names=["I"], fault="I_scale_iso_not_tissue", fault_sets=("I",))),
            ("job_sets", dict(src=src, job="pm", names=["M2|P1", "M2|P6"], fault="M2_generator_swapped", fault_sets=("M2|P1", "M2|P6"))),
            ("job_sets", dict(src=src, job="pd", names=["D2wk", "D2wu"]))]
    res2 = RUN.run_pool(jobs, w, "refit sets")
    out["set_times"] = {r["job"]: r["times"] for r in res2}
    ctx = {"sub-syn|TE72": S.Ctx(src)}
    C = ctx["sub-syn|TE72"]
    out["Z_clean"] = S.control_Z(ctx)
    out["Z_planted_drop_residual"] = S.control_Z(ctx, fault="Z_drop_residual")
    out["D2_clean"] = S.control_D2(ctx)
    out["D2_planted_wrong_kappa"] = S.control_D2(ctx, name="D2wk")
    out["D2_planted_wrong_units"] = S.control_D2(ctx, name="D2wu")
    out["D2m_clean"] = S.control_D2m(C)
    out["D2m_planted_D2_reads_stored"] = S.control_D2m(C, read_stored_instead=True)
    cells = [(g, 72) for g in L.PRIMARY_P]
    out["F_clean"] = S.control_F(ctx, cells)
    out["F_planted_double_delta"] = S.control_F(ctx, [("P1", 72), ("P6", 72)], fault="F_double_delta")
    out["G_clean"] = S.control_G(ctx)
    out["G_planted_no_change"] = S.control_G(ctx, fault="G_no_change")
    out["I_clean"] = S.control_I(ctx)
    out["I_planted_intra_only"] = S.control_I(ctx, fault="I_scale_intra_only")
    out["I_planted_iso_not_tissue"] = S.control_I(ctx, fault="I_scale_iso_not_tissue")
    out["M2_clean"] = S.control_M2(ctx)
    out["M2_planted_generator_swapped"] = S.control_M2(ctx, fault="M2_generator_swapped")
    # arm cells at P1 and P6 (one synthetic participant)
    arms = {}
    for g in ("P1", "P6"):
        for arm in ("R", "N", "Q-d"):
            c = S.cell([C], g, 72, arm)
            arms[f"{g}|TE72|{arm}"] = {k: c[k] for k in ("delta_an", "rho_bar", "rho_fit_bar", "alpha_bar", "share_u_in_band", "n_dropped_roi_vox",
                                                         "n_negative_meas", "class") + (("mc_halfdiff",) if arm == "Q-d" else ())}
    out["arm_cells"] = arms
    w.stop_ev.set()
    out["peak_rss_mb"] = w.peak_mb
    out["wall_s"] = time.time() - t0
    RES.mkdir(exist_ok=True)
    L.jdump(out, RES / "phase1_e2e.json")
    flag = lambda d: d.get("pass", d.get("pass_", d.get("caught")))  # noqa: E731
    print({k: flag(v) for k, v in out.items() if isinstance(v, dict) and any(x in v for x in ("pass", "pass_", "caught"))}, flush=True)
    print(json.dumps(arms, indent=0, default=float)[:1500], flush=True)


if __name__ == "__main__":
    main()
