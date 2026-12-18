"""roi_extract.py and group_tables.py: synthetic maps only; each check sits beside a planted fault."""
import csv
import math
import os
import pathlib
import sys

import pytest

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "decomp" / "adni"))
import adni_common as C  # noqa: E402
import group_tables as G  # noqa: E402
import roi_extract as R  # noqa: E402

np = pytest.importorskip("numpy")
nib = pytest.importorskip("nibabel")


@pytest.fixture
def unfrozen(monkeypatch):
    monkeypatch.setattr(C.PL, "plan_frozen", lambda: False)


@pytest.fixture
def frozen(monkeypatch):
    monkeypatch.setattr(C.PL, "plan_frozen", lambda: True)


def _res(tmp_path, n=3):
    res = tmp_path / "results"
    res.mkdir()
    R.make_synthetic(res, n)
    return res


def test_selftest_passes(capsys):
    R.selftest()
    assert "selftest passed" in capsys.readouterr().out


def test_refuses_before_the_plan_is_frozen(tmp_path, unfrozen):
    res = _res(tmp_path)
    with pytest.raises(SystemExit):
        R.run(res)
    with pytest.raises(SystemExit):
        R.main([str(res)])
    with pytest.raises(SystemExit):
        G.run(res, tmp_path / "s.md")
    assert not (res / "_analysis").exists()


def test_runs_after_the_freeze_and_writes_inside_the_zone(tmp_path, frozen):
    res = _res(tmp_path)
    info = R.run(res, R.RoiParams(min_wmh_vox=5, min_nawm_vox=100))
    assert info["sessions"] == 3 and info["status"] == {"ok": 2, "wmh_too_small": 1}
    f = res / "_analysis" / "roi_values.csv"
    assert f.exists() and set(R.columns()) >= set(next(csv.reader(open(f))))


def test_nawm_keeps_its_distance_from_the_lesion():
    """Planted fault: with rim 0 the NAWM touches the lesion; with rim 4 mm no NAWM voxel lies within 4 mm of it."""
    from scipy import ndimage as ndi
    shp = (30, 30, 30)
    mask = np.ones(shp, bool)
    wmh = np.zeros(shp, bool)
    wmh[14:16, 14:16, 14:16] = True
    fa = np.full(shp, 0.6)
    fa[wmh] = 0.2
    z = (2.0, 2.0, 2.0)
    for rim in (0.0, 4.0, 6.0):
        r = R.build_rois(fa, mask, wmh, None, z, R.RoiParams(rim_mm=rim, wm_erode_vox=0))
        d = ndi.distance_transform_edt(~wmh, sampling=z)
        assert d[r["NAWM"]].min() > rim
        assert not (r["NAWM"] & wmh).any()
    a = R.build_rois(fa, mask, wmh, None, z, R.RoiParams(rim_mm=0.0, wm_erode_vox=0))["NAWM"].sum()
    b = R.build_rois(fa, mask, wmh, None, z, R.RoiParams(rim_mm=6.0, wm_erode_vox=0))["NAWM"].sum()
    assert b < a


def test_fa_threshold_and_erosion_change_the_white_matter():
    shp = (20, 20, 20)
    mask = np.ones(shp, bool)
    fa = np.zeros(shp)
    fa[5:15, 5:15, 5:15] = 0.5
    z = (1.0, 1.0, 1.0)
    full = R.build_rois(fa, mask, np.zeros(shp), None, z, R.RoiParams(wm_erode_vox=0))["NAWM"].sum()
    eroded = R.build_rois(fa, mask, np.zeros(shp), None, z, R.RoiParams(wm_erode_vox=1))["NAWM"].sum()
    high = R.build_rois(fa, mask, np.zeros(shp), None, z, R.RoiParams(wm_erode_vox=0, fa_thr=0.6))["NAWM"].sum()
    assert full == 1000 and eroded == 512 and high == 0


def test_t1_source_uses_the_t1_white_matter(tmp_path, frozen):
    res = _res(tmp_path, 2)
    d = sorted(p for p in res.iterdir())[0]
    img = nib.load(str(d / "wmh" / "wm_dwi.nii.gz"))
    nib.save(nib.Nifti1Image(np.zeros(img.shape, "uint8"), img.affine), str(d / "wmh" / "wm_dwi.nii.gz"))
    R.run(res, R.RoiParams(nawm_source="t1", min_wmh_vox=5, min_nawm_vox=100))
    rows = {r["key"]: r for r in csv.DictReader(open(res / "_analysis" / "roi_values.csv"))}
    assert "nawm_too_small" in rows[d.name]["status"]


def test_registration_failure_keeps_the_session_out(tmp_path, frozen):
    res = _res(tmp_path, 2)
    d = sorted(res.iterdir())[0]
    (d / "wmh" / "register_qc.json").write_text('{"status": "done", "pass": false}')
    R.run(res, R.RoiParams(min_wmh_vox=5, min_nawm_vox=100))
    rows = {r["key"]: r for r in csv.DictReader(open(res / "_analysis" / "roi_values.csv"))}
    assert rows[d.name]["status"] == "registration QC fail" and rows[d.name]["WMH_NDI"] == ""


def test_logit_coordinates_equal_the_manuscript_function():
    lib = HERE.parent / "decomp" / "stage1" / "lib.py"     # present in the repository, not in the staging copy
    if not lib.exists():
        pytest.skip("manuscript lib.py not at the expected place")
    import importlib.util
    spec = importlib.util.spec_from_file_location("stage1lib", lib)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    for ndi, fwf, odi in ((0.6, 0.08, 0.2), (0.3, 0.4, 0.5), (1e-9, 0.2, 0.1), (0.5, 1.0, 0.9)):
        want = m.coords(np.array([ndi]), np.array([fwf]), np.array([odi]))[0][0]
        got = R.logit_coords(ndi, fwf, odi)
        assert np.allclose(want, got), (ndi, fwf, odi)


def test_group_tables_mask_small_cells_and_pass_the_output_check(tmp_path, frozen):
    res = _res(tmp_path, 3)
    R.run(res, R.RoiParams(min_wmh_vox=5, min_nawm_vox=100))
    rows = G.read_table(res / "_analysis" / "roi_values.csv")
    for r in rows:
        r["group"] = "G1"
    text = G.tables(rows, [])
    assert "| G1 | <5 | <5 | <5 |" in text                               # 2 usable participants: everything masked
    assert C.report_problems(text, [r["key"] for r in rows]) == []
    big = [dict(rows[0], key=f"k{i}") for i in range(6)]
    for i, r in enumerate(big):
        r["WMH_NDI"], r["NAWM_NDI"] = str(0.4 + 0.001 * i), "0.6"
    t2 = G.tables(big, [])
    assert "| G1 | 6 | -0.1975 ± 0.001871 | 6 |" in t2.replace("| G1 | 6 |", "| G1 | 6 |")


def test_group_tables_refuse_a_report_with_a_key(tmp_path, frozen):
    res = _res(tmp_path, 3)
    R.run(res, R.RoiParams(min_wmh_vox=5, min_nawm_vox=100))
    rows = G.read_table(res / "_analysis" / "roi_values.csv")
    with pytest.raises(SystemExit):
        C.write_group_report("x " + rows[0]["key"], tmp_path / "share" / "t.md", res, keys=[r["key"] for r in rows])
    assert G.run(res, tmp_path / "share" / "t.md")["sessions"] == 3


def _fr(shp=(12, 12, 12)):
    z = np.zeros(shp, "float32")
    return dict(f_wmh=z.copy(), f_wmh_any=z.copy(), f_wm=np.ones(shp, "float32"), f_csf=z.copy()), np.ones(shp, bool)


def test_fraction_cuts_are_exact_at_their_boundaries():
    """WMH needs f_wmh >= 0.5 (0.49 no, 0.5 yes); NAWM needs f_wm >= 0.9 (0.89 no, 0.9 yes) and f_csf <= 0.1 (0.11 no)."""
    f, mask = _fr()
    f["f_wmh"][2, 2, 2], f["f_wmh"][2, 2, 3], f["f_wmh"][9, 9, 9] = 0.49, 0.5, 0.5
    f["f_wmh_any"][...] = 0
    f["f_wmh_any"][2, 2, 2] = f["f_wmh_any"][2, 2, 3] = 1
    f["f_csf"][9, 9, 9] = 0.11                                      # too much CSF: not WMH
    f["f_wm"][6, 6, 6], f["f_wm"][6, 6, 7], f["f_wm"][6, 7, 6] = 0.89, 0.9, 0.9
    f["f_csf"][6, 7, 6] = 0.11
    r = R.build_rois_fractions(f, mask, (1, 1, 1), R.RoiParams(rim_mm=0.0))
    assert r["WMH"][2, 2, 3] and not r["WMH"][2, 2, 2] and not r["WMH"][9, 9, 9]
    assert not r["NAWM"][6, 6, 6] and r["NAWM"][6, 6, 7] and not r["NAWM"][6, 7, 6]


def test_rim_uses_any_wmh_even_when_the_wmh_cut_is_not_reached():
    """A voxel that holds a little WMH (f_wmh_any > 0) is not WMH ROI, but its surroundings still leave the NAWM."""
    f, mask = _fr((20, 20, 20))
    f["f_wmh"][10, 10, 10] = 0.2
    f["f_wmh_any"][10, 10, 10] = 0.2
    z = (2.0, 2.0, 2.0)
    r = R.build_rois_fractions(f, mask, z, R.RoiParams(rim_mm=3.0))
    assert not r["WMH"].any()
    assert not r["NAWM"][10, 10, 10] and not r["NAWM"][11, 10, 10] and not r["NAWM"][11, 11, 10]   # 2 and 2.83 mm away
    assert r["NAWM"][12, 10, 10] and not r["NAWM"][10, 10, 10]                                      # 4 mm away stays
    r0 = R.build_rois_fractions(f, mask, z, R.RoiParams(rim_mm=0.0))
    assert r0["NAWM"][11, 10, 10]


def test_defaults_equal_the_analysis_plan_constants():
    plan = pathlib.Path(os.environ.get("ADNI_PLAN_MD") or C.PL.PLAN)         # the committed plan, or a draft given by the author
    if not plan.exists():
        pytest.skip("analysis plan not present yet")
    import re
    line = next(x for x in plan.read_text(encoding="utf-8").splitlines() if x.startswith("분석 고정 값:"))
    c = {k: float(v) for k, v in re.findall(r"([A-Z0-9_]+)=([0-9.e-]+)", line)}
    p = R.RoiParams()
    assert (p.rim_mm, p.f_wmh_cut, p.f_nawm, p.f_csf_max, p.min_wmh_vox, p.min_nawm_vox) == (
        c["RIM_MM"], c["F_WMH"], c["F_NAWM"], c["F_CSF_MAX"], c["MIN_WMH_VOX"], c["MIN_NAWM_VOX"])
    assert R.CLIP == c["CLIP"] and C.K_MIN == c["K_CELL"]
