"""roi_masks.py: FLAIR-space masks with the plan's constants, the carry to the diffusion grid, and the session stage."""
import json
import pathlib
import sys

import pytest

np = pytest.importorskip("numpy")
nib = pytest.importorskip("nibabel")
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "decomp" / "adni"))
import adni_constants as K  # noqa: E402
import roi_masks as RM  # noqa: E402


def _vol(shape=(30, 30, 30)):
    lab = np.zeros(shape, int)
    lab[1:-1, 1:-1, 1:-1] = 3
    lab[4:-4, 4:-4, 4:-4] = 2
    lab[13:17, 13:17, 13:17] = 4
    return lab


def test_probability_cuts_are_inclusive_at_the_plan_constants():
    lab = _vol()
    pS, pT = np.zeros(lab.shape, np.float32), np.zeros(lab.shape, np.float32)
    for i, v in enumerate((0.349, 0.35, 0.351)):
        pS[6, 6 + 3 * i, 6] = v
    for i, v in enumerate((0.499, 0.5, 0.501)):
        pT[20, 6 + 3 * i, 6] = v
    m = RM.build_flair_masks(lab, (1, 1, 1), pS, pT, "union")
    assert [bool(m["WMH"][6, 6 + 3 * i, 6]) for i in range(3)] == [False, True, True]
    assert [bool(m["WMH_alt"][20, 6 + 3 * i, 6]) for i in range(3)] == [False, True, True]
    pL = np.zeros(lab.shape, np.float32)
    for i, v in enumerate((0.099, 0.1, 0.101)):
        pL[20, 6 + 3 * i, 6] = v
    lib = RM.build_flair_masks(lab, (1, 1, 1), None, pL, "liberal-truenet", K.TRUENET_LIBERAL_THR)
    assert [bool(lib["EXCL"][20, 6 + 3 * i, 6]) for i in range(3)] == [False, True, True]


def test_rim_leaves_out_voxels_within_three_mm_and_keeps_the_ones_beyond():
    lab = np.zeros((40, 40, 40), int)
    lab[3:37, 3:37, 3:37] = 2
    p = np.zeros(lab.shape, np.float32)
    p[20, 20, 20] = 0.9
    m = RM.build_flair_masks(lab, (1, 1, 1), p, None, "liberal-segcsvd", 0.1)
    # distances 2.83 (2,2,0), 3.0 (2,2,1) and 3.16 (3,1,0) from the lesion voxel
    assert not m["NAWM"][22, 22, 20] and not m["NAWM"][22, 22, 21] and m["NAWM"][23, 21, 20]
    assert not m["NAWM6"][23, 21, 20]                                      # the 6 mm rim takes the last one too
    m2 = RM.build_flair_masks(lab, (1, 1, 2), p, None, "liberal-segcsvd", 0.1)          # 2 mm in z: one step is 2 mm, two steps 4 mm
    assert not m2["NAWM"][20, 20, 21] and m2["NAWM"][20, 20, 22]
    m0 = RM.build_flair_masks(lab, (1, 1, 1), p * 0, None, "liberal-segcsvd", 0.1)      # planted fault: no lesion, nothing is cut
    assert m0["NAWM"].sum() == (lab == 2).sum()


def test_wmh_never_includes_cortex_ventricle_or_csf_and_nawm_never_includes_wmh():
    lab = _vol()
    p = np.zeros(lab.shape, np.float32)
    p[14, 14, 14] = 0.9                      # ventricle label
    p[2, 2, 2] = 0.9                         # cortex label
    p[8, 8, 8] = 0.9                         # white matter
    m = RM.build_flair_masks(lab, (1, 1, 1), p, None, "liberal-segcsvd", 0.1)
    assert m["WMH"].sum() == 1 and m["WMH"][8, 8, 8]
    assert not (m["WMH"] & m["NAWM"]).any() and not (m["EXCL"] & m["NAWM"]).any()


def test_a_lesion_found_by_one_tool_only_is_kept_out_of_nawm_in_union_mode():
    lab = np.zeros((40, 40, 40), int)
    lab[3:37, 3:37, 3:37] = 2
    pS, pT = np.zeros(lab.shape, np.float32), np.zeros(lab.shape, np.float32)
    pS[10, 10, 10] = 0.9
    pT[30, 30, 30] = 0.9                                                    # the second tool sees another lesion
    u = RM.build_flair_masks(lab, (1, 1, 1), pS, pT, "union")
    one = RM.build_flair_masks(lab, (1, 1, 1), pS, None, "liberal-segcsvd", 0.1)
    assert not u["NAWM"][31, 30, 30] and one["NAWM"][31, 30, 30]
    assert u["WMH"][10, 10, 10] and not u["WMH"][30, 30, 30] and u["WMH_alt"][30, 30, 30] and not u["WMH_inter"].any()
    sw = RM.build_flair_masks(lab, (1, 1, 1), pS, pT, "union", main_tool="truenet")
    assert sw["WMH"][30, 30, 30] and sw["WMH_alt"][10, 10, 10]                # the role swap of plan 4-2
    with pytest.raises(ValueError):
        RM.build_flair_masks(lab, (1, 1, 1), pS, None, "union")


def test_ventricle_distance_band_splits_at_ten_mm():
    lab = np.zeros((60, 30, 30), int)
    lab[1:-1, 1:-1, 1:-1] = 2
    lab[2:5, 13:17, 13:17] = 4
    p = np.zeros(lab.shape, np.float32)
    p[14, 15, 15] = 0.9                     # 10.0 mm from the ventricle edge (x = 4): periventricular, the boundary is included
    p[15, 15, 15] = 0.9                     # 11.0 mm: deep
    m = RM.build_flair_masks(lab, (1, 1, 1), p, None, "liberal-segcsvd", 0.1)
    assert m["WMH_pv"][14, 15, 15] and not m["WMH_pv"][15, 15, 15] and m["WMH_deep"][15, 15, 15]
    assert (m["NAWM_pv"] | m["NAWM_deep"]).sum() == m["NAWM"].sum() and not (m["NAWM_pv"] & m["NAWM_deep"]).any()


def _ref(shape, zoom, origin=(0, 0, 0)):
    a = np.diag([zoom, zoom, zoom, 1.0])
    a[:3, 3] = origin
    return nib.Nifti1Image(np.zeros(shape, "float32"), a)


def test_half_space_boundary_gives_a_fraction_of_one_half_and_pure_voxels_give_zero_or_one():
    m = {n: np.zeros((24, 24, 24), bool) for n in RM.NAMES}
    m["WM"][:] = True
    m["NAWM"][:13] = True                          # FLAIR voxels 0..12 (1 mm): the plane lies at x = 12.5
    ref = _ref((10, 10, 10), 2.0, (0.0, 0.0, 0.0))        # diffusion voxel i covers x in [2i - 1, 2i + 1]
    f = RM.carry_masks(m, np.eye(4), np.eye(4), ref, 3)
    fn = f[..., RM.NAMES.index("NAWM")]
    for i in range(1, 10):
        lo = 2 * i - 1.0
        want = min(max((12.5 - lo) / 2.0, 0.0), 1.0)
        assert abs(fn[i, 5, 5] - want) <= 1 / 6 + 1e-9, (i, fn[i, 5, 5], want)
    assert set(np.unique(f[2:8, 2:8, 2:8, RM.NAMES.index("WM")]).round(6)) <= {0.0, 1.0}


def test_carry_follows_a_shift_between_the_grids():
    m = {n: np.zeros((30, 30, 30), bool) for n in RM.NAMES}
    m["WM"][:] = True
    m["WMH"][10:20, 10:20, 10:20] = True            # FLAIR x in [9.5, 19.5]
    ref = _ref((16, 16, 16), 2.0)
    w = np.eye(4)
    w[:3, 3] = [4.0, 0, 0]                          # FLAIR world to diffusion world: 4 mm along x, lesion x in [13.5, 23.5]
    f = RM.carry_masks(m, np.eye(4), w, ref, 3)[..., 0]
    assert f[10, 8, 8] > 0.99 and f[5, 8, 8] == 0 and f[13, 8, 8] == 0
    wrong = np.eye(4)                               # planted fault: no shift puts the lesion in other voxels
    f0 = RM.carry_masks(m, np.eye(4), wrong, ref, 3)[..., 0]
    assert f0[6, 8, 8] > 0.99 and f[6, 8, 8] == 0


def _session(root, key="syn_0001", with_truenet=True):
    s = root / key
    (s / "wmh").mkdir(parents=True)
    n = 24
    a = np.eye(4)
    nib.save(nib.Nifti1Image(np.zeros((n, n, n), "float32"), a), str(s / "flair.nii.gz"))
    nib.save(nib.Nifti1Image(_vol((n, n, n)).astype("int16"), a), str(s / "wmh" / "synthseg.nii.gz"))
    p = np.zeros((n, n, n), "float32")
    p[8:11, 8:11, 8:11] = 0.9
    nib.save(nib.Nifti1Image(p, a), str(s / "wmh" / "wmh_prob.nii.gz"))
    if with_truenet:
        nib.save(nib.Nifti1Image(p, a), str(s / "wmh" / "truenet_prob.nii.gz"))
    b = np.diag([2.0, 2.0, 2.0, 1.0])
    nib.save(nib.Nifti1Image(np.ones((12, 12, 12), "float32"), b), str(s / "b0.nii.gz"))
    nib.save(nib.Nifti1Image(np.ones((12, 12, 12), "uint8"), b), str(s / "mask.nii.gz"))
    (s / "wmh" / "flair2b0.mat").write_text("1 0 0 0\n0 1 0 0\n0 0 1 0\n0 0 0 1\n")
    (s / "main.json").write_text("{}")
    return s


def test_session_stage_writes_fractions_and_is_resumable(tmp_path):
    s = _session(tmp_path)
    r = RM.masks_session(s, "union")
    assert r["status"] == "done" and r["mode"] == "union" and 0 < r["cover_wm"] <= 1
    f = nib.load(str(s / "roi" / "f_roi.nii.gz"))
    assert f.shape == (12, 12, 12, len(RM.NAMES))
    assert RM.masks_session(s, "union")["status"] == "skipped" and RM.masks_session(s, "union", force=True)["status"] == "done"
    assert json.loads((s / "roi" / "roi_masks.json").read_text())["names"] == list(RM.NAMES)


def test_session_stage_fails_by_step_name_when_an_input_is_missing(tmp_path):
    s = _session(tmp_path, with_truenet=False)
    assert RM.masks_session(s, "union") == dict(status="failed", step="inputs")          # union needs both tools
    assert RM.masks_session(s, "liberal-segcsvd", 0.1)["status"] == "done"               # one tool is enough in the other mode
    s2 = _session(tmp_path, key="syn_0002")
    (s2 / "wmh" / "flair2b0.mat").write_text("not a matrix")
    assert RM.masks_session(s2, "union")["status"] == "failed"


def test_run_counts_and_stop_file(tmp_path):
    for k in ("syn_0001", "syn_0002", "syn_0003"):
        _session(tmp_path, k)
    c = RM.run(tmp_path, "union", workers=2)
    assert (c["done"], c["failed"]) == (3, 0)
    (tmp_path / "_analysis").mkdir()
    (tmp_path / "_analysis" / "STOP").write_text("")
    c2 = RM.run(tmp_path, "union", workers=2, force=True)
    assert c2["deferred"] == 3 and c2["done"] == 0


def test_the_program_refuses_without_the_authors_mode(tmp_path):
    _session(tmp_path)
    if K.plan_line().get("WMH_MODE"):
        pytest.skip("the author has written WMH_MODE in the plan")
    with pytest.raises(SystemExit):
        RM.main([str(tmp_path)])


def test_selftest(capsys):
    RM.selftest()
    assert "selftest passed" in capsys.readouterr().out
