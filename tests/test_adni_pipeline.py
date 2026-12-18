"""ADNI session pipeline (decomp/adni/pipeline.py, amico_fit.py): stand-in FSL and AMICO programs, synthetic images only."""
import json
import os
import pathlib
import stat
import sys

import numpy as np
import pytest

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "decomp" / "adni"))
import amico_fit as AF  # noqa: E402
import pipeline as PL  # noqa: E402

STUB = r'''
import os, sys, pathlib
import numpy as np, nibabel as nib
tool = pathlib.Path(sys.argv[0]).name
a = sys.argv[1:]
aff = np.eye(4)
def save(name, data):
    name = name if name.endswith(".nii.gz") else name + ".nii.gz"
    nib.save(nib.Nifti1Image(np.asarray(data, np.float32), aff), name)
vol = np.zeros((6, 6, 6), np.float32); vol[1:5, 1:5, 1:5] = 1
if os.environ.get("FAKE_FAIL") == tool:
    print("fake failure"); sys.exit(3)
if tool == "fslroi": save(a[1], vol)
elif tool == "fslmerge": save(a[1], np.stack([vol] * (len(a) - 2), -1))
elif tool == "topup":
    save("hifi_b0", np.stack([vol, vol], -1)); save("field", vol); save("topup_res_fieldcoef", vol)
    open("topup_res_movpar.txt", "w").write("0 0 0 0 0 0\n0 0 0 0 0 0\n")
elif tool == "fslmaths": save(a[-1], vol)
elif tool == "bet": save(a[1], vol); save(a[1] + "_mask", vol)
elif tool.startswith("eddy"):
    out = [x.split("=", 1)[1] for x in a if x.startswith("--out=")][0]
    n = len(open("main.bval").read().split())
    save(out, np.stack([vol] * n, -1))
    rows = [r.split() for r in open("main.bvec").read().splitlines()]
    if os.environ.get("FAKE_NAN_B0"):                  # what real eddy writes for b0 volumes recorded as b = 5
        bv = open("main.bval").read().split()
        rows = [["-nan" if float(bv[j]) <= 50 else x for j, x in enumerate(r)] for r in rows]
    open(out + ".eddy_rotated_bvecs", "w").write("\n".join(" ".join(r) for r in rows) + "\n")
    open(out + ".eddy_movement_rms", "w").write("\n".join(["0.2 0.1"] * n) + "\n")
    open("eddy_args.txt", "w").write(" ".join(a))
elif tool == "dtifit": save("dti_FA", vol * 0.5); save("dti_MD", vol * 0.001)
elif tool == "python":
    out = pathlib.Path(a[-2]); v = float(os.environ.get("FAKE_NDI", "0.5"))
    for m in ("NDI", "ODI", "FWF"): save(str(out / m), vol * (v if m == "NDI" else 0.2))
'''


@pytest.fixture
def fsl(tmp_path):
    """A stand-in FSL folder (bin/ with every tool the pipeline calls) and a stand-in AMICO python."""
    d = tmp_path / "fsl"
    (d / "bin").mkdir(parents=True)
    (d / "etc" / "flirtsch").mkdir(parents=True)
    script = d / "stub.py"
    script.write_text(f"#!{sys.executable}\n" + STUB)
    script.chmod(script.stat().st_mode | stat.S_IEXEC)
    for t in ("fslroi", "fslmerge", "topup", "fslmaths", "bet", "eddy_cpu", "eddy_cuda", "dtifit"):
        os.symlink(script, d / "bin" / t)
    os.symlink(script, d / "python")
    return d


def _nii(path, shape):
    import nibabel as nib
    nib.save(nib.Nifti1Image(np.ones(shape, np.int16), np.eye(4)), str(path))


def _session(root, rev=True, pe="j", shape=(6, 6, 6)):
    s = root / "sess"
    s.mkdir()
    _nii(s / "main.nii.gz", shape + (5,))
    _nii(s / "rev.nii.gz", shape + (3,))
    (s / "main.json").write_text(json.dumps(dict(PhaseEncodingDirection=pe, TotalReadoutTime=0.0512)))
    (s / "main.bval").write_text("0 500 1000 2000 0")
    (s / "main.bvec").write_text("\n".join(" ".join(["0.5"] * 5) for _ in range(3)))
    if rev:
        (s / "rev.json").write_text(json.dumps(dict(PhaseEncodingDirection="j-" if pe == "j" else "j")))
        (s / "rev.bval").write_text("5 2000 2000")
    else:
        (s / "rev.nii.gz").unlink()
    return s


def test_plan_with_and_without_reverse_series():
    steps = PL.plan_commands("/F", "eddy_cpu", 4, 0, 0, "py", 4)
    assert [s for s, _ in steps] == ["b0_pair", "topup", "mask", "eddy", "bvecs", "dtifit", "amico"]
    eddy = dict(steps)["eddy"][0]
    assert "--topup=topup_res" in eddy and "--nthr=4" in eddy and "--data_is_shelled" in eddy
    cuda = dict(PL.plan_commands("/F", "eddy_cuda", 4, 0, 0, "py", 4))["eddy"][0]
    assert not any(x.startswith("--nthr") for x in cuda) and cuda[0].endswith("eddy_cuda")
    norev = PL.plan_commands("/F", "eddy_cpu", 4, 0, None, "py", 4)
    assert [s for s, _ in norev] == ["b0_pair", "mask", "eddy", "bvecs", "dtifit", "amico"]
    assert not any(x.startswith("--topup") for x in dict(norev)["eddy"][0])
    assert dict(norev)["mask"][0][1] == "b0_main"


def test_options_match_the_manuscript_processing():
    """Same topup arguments, eddy option names, bet fraction and AMICO settings as decomp/remeasure (the manuscript)."""
    rem = HERE.parent / "decomp" / "remeasure"
    if not (rem / "cmds.py").exists():
        pytest.skip("decomp/remeasure not present in this tree")
    sys.path.insert(0, str(rem))
    import cmds as M
    import rconfig as R
    ours = dict(PL.plan_commands(str(R.FSLDIR), "eddy_cpu", R.EDDY_NTHR, 0, 0, "py", 4))
    assert ours["topup"][0][1:] == M.topup()[1:]
    key = lambda argv: sorted(x.split("=")[0] for x in argv[1:])  # noqa: E731
    assert key(ours["eddy"][0]) == sorted(key(M.eddy()) + ["--data_is_shelled"])   # the one documented addition
    assert ours["mask"][1][1:] == M.mask()[1][1:]
    assert (PL.DPAR, PL.DISO, PL.AMICO_B0_THR, PL.BET_F, PL.B0_MAX_PREP, PL.TOPUP_CONFIG) == \
        (R.DPAR, R.DISO, R.AMICO_B0_THR, R.BET_F, R.B0_MAX_PREP, R.TOPUP_CONFIG)
    assert (AF.DPAR, AF.DISO, AF.AMICO_B0_THR) == (R.DPAR, R.DISO, R.AMICO_B0_THR)
    assert all(PL.PE_VEC[k] == v for k, v in R.PE_VEC.items())


def test_acqparams_and_first_b0():
    assert PL.acqparams("j", "j-", 0.0512) == "0 1 0 0.0512\n0 -1 0 0.0512\n"
    assert PL.acqparams("j-", None, 0.05) == "0 -1 0 0.05\n"
    assert PL.first_b0([1000, 5, 2000]) == 1
    with pytest.raises(ValueError):
        PL.first_b0([1000, 2000])


def test_session_runs_end_to_end_with_stand_ins(tmp_path, fsl):
    s = _session(tmp_path)
    res = PL.run_session(s, str(fsl), "eddy_cpu", 2, None, str(fsl / "python"), 2)
    assert res["status"] == "done", res
    assert sorted(p.name for p in (s / "out").iterdir()) == sorted(PL.KEEP + PL.RECORDS)      # fixture has all four records
    assert res["has_rev"] and set(res["timing"]) >= {"b0_pair", "topup", "mask", "eddy", "bvecs", "dtifit", "amico",
                                                    "total"}
    assert res["qc"]["wm_voxels"] == 64 and res["qc"]["wm_median_NDI"] == pytest.approx(0.5)
    assert (s / "work" / "acqparams.txt").read_text() == "0 1 0 0.0512\n0 -1 0 0.0512\n"
    assert "--topup=topup_res" in (s / "work" / "eddy_args.txt").read_text()
    PL.prune(s)
    assert [p.name for p in s.iterdir()] == ["out"]


def test_session_without_reverse_series_runs_without_topup(tmp_path, fsl):
    s = _session(tmp_path, rev=False)
    res = PL.run_session(s, str(fsl), "eddy_cpu", 2, None, str(fsl / "python"), 2)
    assert res["status"] == "done" and not res["has_rev"]
    assert "--topup" not in (s / "work" / "eddy_args.txt").read_text()
    assert "topup" not in res["timing"]


def test_failed_step_is_reported_by_name(tmp_path, fsl, monkeypatch):
    monkeypatch.setenv("FAKE_FAIL", "eddy_cpu")
    res = PL.run_session(_session(tmp_path), str(fsl), "eddy_cpu", 2, None, str(fsl / "python"), 2)
    assert res["status"] == "failed" and res["step"] == "eddy" and res["returncode"] == 3


def test_out_of_range_map_fails_validation(tmp_path, fsl, monkeypatch):
    """Planted fault: the NODDI fit returns NDI = 1.5. Validation must refuse the session."""
    monkeypatch.setenv("FAKE_NDI", "1.5")
    res = PL.run_session(_session(tmp_path), str(fsl), "eddy_cpu", 2, None, str(fsl / "python"), 2)
    assert res["status"] == "failed" and res["step"] == "validate" and "NDI outside [0, 1]" in res["problems"]


def test_gpu_goes_to_the_tools(tmp_path, fsl):
    env = PL.fsl_env(str(fsl), gpu=1)
    assert env["CUDA_VISIBLE_DEVICES"] == "1" and env["FSLOUTPUTTYPE"] == "NIFTI_GZ"
    assert "CUDA_VISIBLE_DEVICES" not in PL.fsl_env(str(fsl)) or os.environ.get("CUDA_VISIBLE_DEVICES") is not None


def test_roi_stage_waits_for_the_frozen_plan(tmp_path, monkeypatch):
    monkeypatch.setattr(PL, "plan_frozen", lambda: False)
    with pytest.raises(SystemExit, match="frozen analysis plan"):
        PL.run_session(tmp_path, "/F", stage="roi")


def test_plan_frozen_needs_the_marker_line(tmp_path, monkeypatch):
    plan = tmp_path / "ANALYSIS_PLAN.md"
    plan.write_text("# plan\n동결: 아니오\n", encoding="utf-8")
    monkeypatch.setattr(PL, "PLAN", plan)
    assert PL.plan_frozen() is False


def test_amico_scheme_makes_unit_directions():
    g = np.array([[0, 0, 0], [2, 0, 0], [0, 3, 4]], float)
    sch = AF.scheme(np.array([0, 1000, 2000.0]), g)
    assert np.allclose(np.linalg.norm(sch[1:, :3], axis=1), 1) and np.allclose(sch[0, :3], 0)
    assert list(sch[:, 3]) == [0, 1000, 2000]


def test_gpu_memory_of_eddy_cuda_is_measured(tmp_path, fsl, monkeypatch):
    """The peak counts only the process tree of our eddy_cuda, not other users' jobs on the same GPU."""
    monkeypatch.setattr(PL, "_tree_pids", lambda pid: {pid, 99999})
    monkeypatch.setattr(PL, "_gpu_query", lambda: {99999: 2048, 12345: 9000})
    res = PL.run_session(_session(tmp_path), str(fsl), "eddy_cuda", 2, 0, str(fsl / "python"), 2)
    assert res["status"] == "done" and res["gpu_mem_peak_mib"] == 2048
    assert json.loads((tmp_path / "sess" / "out" / "timing.json").read_text())["gpu_mem_peak_mib"] == 2048


def test_eddy_cpu_records_no_gpu_memory(tmp_path, fsl):
    res = PL.run_session(_session(tmp_path), str(fsl), "eddy_cpu", 2, None, str(fsl / "python"), 2)
    assert res["gpu_mem_peak_mib"] is None


def test_main_polarity_from_sidecar_or_name():
    assert PL.main_polarity(dict(PhaseEncodingDirection="j-")) == "j-"
    assert PL.main_polarity(dict(PhaseEncodingAxis="j", SeriesDescription="Axial MB DTI PA (MSV21)")) == "j"
    assert PL.main_polarity(dict(PhaseEncodingAxis="j", SeriesDescription="Axial MB DTI AP (MSV21)")) == "j-"
    with pytest.raises(ValueError):
        PL.main_polarity(dict(PhaseEncodingAxis="j", SeriesDescription="Axial MB DTI"))


def test_axis_only_session_gets_opposite_acqparams_lines(tmp_path, fsl):
    s = _session(tmp_path)
    (s / "main.json").write_text(json.dumps(dict(PhaseEncodingAxis="j", SeriesDescription="Axial MB DTI PA (MSV21)",
                                                 TotalReadoutTime=0.05)))
    (s / "rev.json").write_text(json.dumps(dict(PhaseEncodingAxis="j", SeriesDescription="Axial MB DTI AP (MSV21)")))
    res = PL.run_session(s, str(fsl), "eddy_cpu", 2, None, str(fsl / "python"), 2)
    assert res["status"] == "done" and (s / "work" / "acqparams.txt").read_text() == "0 1 0 0.05\n0 -1 0 0.05\n"


def test_unknown_polarity_fails_at_acqparams(tmp_path, fsl):
    s = _session(tmp_path)
    (s / "main.json").write_text(json.dumps(dict(SeriesDescription="Axial MB DTI")))
    res = PL.run_session(s, str(fsl), "eddy_cpu", 2, None, str(fsl / "python"), 2)
    assert res["status"] == "failed" and res["step"] == "acqparams"


def test_odd_grid_is_padded_for_topup_and_cut_back(tmp_path, fsl):
    """81 slices (odd) cannot go through topup with b02b0.cnf; one zero slice is added and the kept maps are cut back."""
    import nibabel as nib
    s = _session(tmp_path, shape=(6, 6, 5))
    res = PL.run_session(s, str(fsl), "eddy_cpu", 2, None, str(fsl / "python"), 2)
    assert res["status"] == "done", res
    assert nib.load(str(s / "work" / "main.nii.gz")).shape == (6, 6, 6, 5)
    assert nib.load(str(s / "work" / "rev.nii.gz")).shape == (6, 6, 6, 3)
    assert all(nib.load(str(s / "out" / f"{m}.nii.gz")).shape == (6, 6, 5) for m in ("NDI", "ODI", "FWF", "FA", "MD", "mask"))
    assert json.loads((s / "work" / "grid.json").read_text()) == dict(shape=[6, 6, 5], padded=True)


def test_even_grid_is_not_touched(tmp_path, fsl):
    s = _session(tmp_path)
    PL.run_session(s, str(fsl), "eddy_cpu", 2, None, str(fsl / "python"), 2)
    assert os.path.samefile(s / "main.nii.gz", s / "work" / "main.nii.gz")              # hard link, no rewrite
    assert json.loads((s / "work" / "grid.json").read_text())["padded"] is False


def test_nan_b0_directions_from_eddy_are_cleaned(tmp_path, fsl, monkeypatch):
    """Real eddy writes -nan for the rotated direction of b0 volumes recorded as b = 5; dtifit then gives FA = 0 and
    AMICO refuses the scheme. The bvecs step sets those b0 directions to 0 before dtifit and AMICO."""
    monkeypatch.setenv("FAKE_NAN_B0", "1")
    s = _session(tmp_path)
    (s / "main.bval").write_text("5 500 1000 2000 5")
    res = PL.run_session(s, str(fsl), "eddy_cpu", 2, None, str(fsl / "python"), 2)
    assert res["status"] == "done", res
    g = np.loadtxt(s / "work" / "bvecs_rot")
    assert np.isfinite(g).all() and np.all(g[:, [0, 4]] == 0)
    assert "b0 directions set to 0: 2" in (s / "work" / "steps.log").read_text()


def test_nan_in_a_diffusion_direction_is_an_error(tmp_path):
    w = tmp_path
    (w / "main.bval").write_text("0 1000 2000")
    (w / "eddy_out.eddy_rotated_bvecs").write_text("0 nan 0.5\n0 0.5 0.5\n0 0.5 0.7\n")
    with pytest.raises(ValueError, match="diffusion-weighted"):
        PL.clean_bvecs(w)


def test_zero_fa_fails_validation(tmp_path, fsl, monkeypatch):
    """Planted fault: FA is 0 everywhere (what NaN directions do to dtifit). Validation must refuse the session."""
    s = _session(tmp_path)
    stub = (fsl / "stub.py").read_text().replace('save("dti_FA", vol * 0.5)', 'save("dti_FA", vol * 0.0)')
    (fsl / "stub.py").write_text(stub)
    res = PL.run_session(s, str(fsl), "eddy_cpu", 2, None, str(fsl / "python"), 2)
    assert res["status"] == "failed" and res["step"] == "validate" and any("FA is zero" in p for p in res["problems"])


@pytest.mark.parametrize("rev", [True, False])
def test_structural_images_and_b0_survive_prune(tmp_path, fsl, rev):
    """The WMH analysis runs after processing (2026-11-26 decision), so FLAIR, T1 (with sidecars) and the mean b0 in
    diffusion space must stay in out/ when prune() deletes the session's inputs and work files."""
    s = _session(tmp_path, rev=rev)
    (s / "READY").write_text('{"te": 0.071}')
    _nii(s / "t1.nii.gz", (8, 8, 8))
    _nii(s / "flair.nii.gz", (8, 8, 8))
    (s / "t1.json").write_text("{}")
    (s / "flair.json").write_text("{}")
    res = PL.run_session(s, str(fsl), "eddy_cpu", 2, None, str(fsl / "python"), 2)
    assert res["status"] == "done", res
    PL.prune(s)
    kept = sorted(p.name for p in (s / "out").iterdir())
    assert {"t1.nii.gz", "t1.json", "flair.nii.gz", "flair.json", "b0.nii.gz"} <= set(kept)
    # the feasibility tier is read once after all batches (GROUPING_RULE.md 4): scanner, series, shells and TE must stay
    assert {"main.json", "main.bval", "ready.json"} <= set(kept)
    assert ("rev.json" in kept) == rev
    assert "b0.nii.gz" in PL.KEEP and (s / "out" / "flair.nii.gz").read_bytes() != b""


def test_b0_is_cropped_with_the_maps_on_a_padded_grid(tmp_path, fsl):
    s = _session(tmp_path, shape=(6, 6, 5))
    res = PL.run_session(s, str(fsl), "eddy_cpu", 2, None, str(fsl / "python"), 2)
    assert res["status"] == "done", res
    import nibabel as nib
    assert nib.load(str(s / "out" / "b0.nii.gz")).shape[:3] == nib.load(str(s / "out" / "FA.nii.gz")).shape[:3]
