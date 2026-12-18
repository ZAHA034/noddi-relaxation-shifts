"""roi_plan.py, adni_analysis.py, adni_report.py, and the small additions to dx_match.py and wmh_segment.py, on arrays and tiny images
made here. Every check sits beside a planted effect or a planted fault."""
import json
import math
import pathlib
import sys

import pytest

np = pytest.importorskip("numpy")
nib = pytest.importorskip("nibabel")
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "decomp" / "adni"))
import adni_analysis as A  # noqa: E402
import adni_common as C  # noqa: E402
import adni_constants as K  # noqa: E402
import adni_report as R  # noqa: E402
import adni_stats as S  # noqa: E402
import dx_match as D  # noqa: E402
import roi_masks as RM  # noqa: E402
import roi_plan as RP  # noqa: E402
import wmh_segment as WS  # noqa: E402


@pytest.fixture
def unfrozen(monkeypatch):
    monkeypatch.setattr(C.PL, "plan_frozen", lambda: False)


@pytest.fixture
def frozen(monkeypatch):
    monkeypatch.setattr(C.PL, "plan_frozen", lambda: True)


# ------------------------------------------------------------------ roi_plan on small images
def _roi_session(root, key="syn_0001", ndi_wm=0.6, ndi_les=0.4, shape=(12, 12, 12)):
    s = root / key
    (s / "roi").mkdir(parents=True)
    aff = np.diag([2.0, 2.0, 2.0, 1.0])
    names = RM.NAMES
    f = np.zeros(shape + (len(names),), np.float32)
    nawm = np.zeros(shape, bool)
    nawm[1:11, 1:11, 1:6] = True
    wmh = np.zeros(shape, bool)
    wmh[4:8, 4:8, 7:10] = True
    f[..., names.index("NAWM")] = nawm
    f[..., names.index("WMH")] = wmh
    f[..., names.index("WMH")][2, 2, 8] = 0.45                  # below F_WMH: not in the ROI
    f[..., names.index("CSF")][4, 4, 7] = 0.2                   # above F_CSF_MAX: this lesion voxel is out
    f[..., names.index("WM")] = nawm | wmh
    nib.save(nib.Nifti1Image(f, aff), str(s / "roi" / "f_roi.nii.gz"))
    (s / "roi" / "roi_masks.json").write_text(json.dumps(dict(status="done", mode="union", names=list(names), cover_wm=0.99,
                                                              flair_ml=dict(WMH=1.5, WMH_alt=1.2, WMH_inter=1.0, EXCL=2, NAWM=40, NAWM6=30))))
    vals = dict(NDI=(ndi_wm, ndi_les), ODI=(0.2, 0.35), FWF=(0.08, 0.3), FA=(0.55, 0.3), MD=(0.7e-3, 1.1e-3))
    for m, (a, b) in vals.items():
        arr = np.where(nawm, a, 0.0)
        arr = np.where(wmh, b, arr)
        nib.save(nib.Nifti1Image(arr.astype("float32"), aff), str(s / f"{m}.nii.gz"))
    nib.save(nib.Nifti1Image(np.ones(shape, "uint8"), aff), str(s / "mask.nii.gz"))
    (s / "main.json").write_text("{}")
    return s


def test_roi_values_follow_the_plan_rules_and_the_logit_after_averaging(tmp_path):
    s = _roi_session(tmp_path)
    r = RP.session_row(s)
    assert r["status"] == "ok" and r["WMH_vox"] == 4 * 4 * 3 - 1 and r["NAWM_vox"] == 10 * 10 * 5      # the CSF voxel is out, 0.45 is out
    assert r["WMH_NDI"] == pytest.approx(0.4) and r["NAWM_NDI"] == pytest.approx(0.6)
    assert r["WMH_x"] == pytest.approx(math.log(0.4 / 0.6)) and r["NAWM_x"] == pytest.approx(math.log(0.6 / 0.4))
    assert r["WMH_lf"] - r["NAWM_lf"] == pytest.approx(math.log(0.3 / 0.7) - math.log(0.08 / 0.92), abs=1e-5)
    assert r["WMH_y"] == pytest.approx(r["WMH_lf"] - math.log(0.4))
    assert r["WMH_xv"] == pytest.approx(r["WMH_x"], abs=1e-6)                       # homogeneous ROI: the two orders of averaging agree
    assert r["WMH_MD"] - r["NAWM_MD"] > 0


def test_voxel_wise_and_mean_first_orders_differ_for_a_mixed_roi_and_the_roi_does_not_depend_on_the_maps(tmp_path):
    s = _roi_session(tmp_path)
    ndi = nib.load(str(s / "NDI.nii.gz"))
    a = np.asarray(ndi.dataobj).copy()
    a[1:11, 1:11, 1:3] = 0.9                                                         # half of the NAWM much higher
    nib.save(nib.Nifti1Image(a, ndi.affine), str(s / "NDI.nii.gz"))
    r = RP.session_row(s)
    assert r["NAWM_xv"] != pytest.approx(r["NAWM_x"], abs=1e-3) and r["NAWM_vox"] == 500       # Jensen gap; same voxel set
    for m in ("FA", "ODI"):                                                          # planted fault test: maps never choose voxels
        img = nib.load(str(s / f"{m}.nii.gz"))
        nib.save(nib.Nifti1Image(np.zeros(img.shape, "float32"), img.affine), str(s / f"{m}.nii.gz"))
    assert RP.session_row(s)["NAWM_vox"] == 500


def test_clip_is_counted_and_extreme_means_are_finite(tmp_path):
    s = _roi_session(tmp_path, ndi_wm=1.0)
    r = RP.session_row(s)
    assert r["NAWM_clip"] == 1 and math.isfinite(r["NAWM_x"]) and abs(r["NAWM_x"] - math.log((1 - 1e-4) / 1e-4)) < 1e-9 and r["WMH_clip"] == 0


def test_a_session_without_masks_or_with_an_empty_lesion_is_marked_and_the_stage_waits_for_the_freeze(tmp_path, unfrozen):
    s = _roi_session(tmp_path)
    (s / "roi" / "roi_masks.json").write_text(json.dumps(dict(status="failed")))
    assert RP.session_row(s)["status"] == "roi masks missing"
    t = _roi_session(tmp_path, key="syn_0002")
    f = nib.load(str(t / "roi" / "f_roi.nii.gz"))
    d = np.asarray(f.dataobj).copy()
    d[..., RM.NAMES.index("WMH")] = 0
    nib.save(nib.Nifti1Image(d, f.affine), str(t / "roi" / "f_roi.nii.gz"))
    r = RP.session_row(t)
    assert r["WMH_vox"] == 0 and "WMH_x" not in r and r["NAWM_vox"] == 500
    with pytest.raises(SystemExit):
        RP.run(tmp_path)
    with pytest.raises(SystemExit):
        RP.main([str(tmp_path)])
    assert not (tmp_path / "_analysis").exists()


def test_selftest_of_roi_plan(capsys):
    RP.selftest()
    assert "selftest passed" in capsys.readouterr().out


# ------------------------------------------------------------------ registration flags, exclusions, positive control
def _facts(n=40, outliers=()):
    rng = np.random.default_rng(0)
    rows, facts = [], {}
    for i in range(n):
        k = f"syn_{i:04d}"
        rows.append(dict(key=k, group="G1", dx=1 + i % 3, cover_wm=0.99, NAWM_vox=3000, WMH_vox=50))
        facts[k] = dict(files=True, has_rev=True, motion=0.3, seg_done=True, qc_wm=0.9, masks_done=True, reg_pass=True,
                        reg_cost=0.5 + (0.3 if i in outliers else rng.normal(0, 0.01)), software="x")
    return rows, facts


def test_flags_find_only_the_planted_outliers_and_the_draw_is_fixed():
    rows, facts = _facts(outliers=(3, 17))
    fl = A.flag_registration(rows, facts)
    assert fl["flagged"] == ["syn_0003", "syn_0017"]
    assert len(fl["random"]) == K.REG_RANDOM_N and not set(fl["random"]) & set(fl["flagged"])
    assert A.flag_registration(list(reversed(rows)), facts) == fl                      # does not depend on the order of the folders
    assert A.flag_registration(rows, facts, seed=K.SEED + 1)["random"] != fl["random"]
    none = A.flag_registration(*_facts())
    assert none["flagged"] == []                                                       # planted fault: no outlier, no flag


def test_cost_of_a_normmi_only_run_is_two_minus_nmi():
    assert A.reg_cost({"status": "done", "nmi": 1.3}) == pytest.approx(0.7)
    assert A.reg_cost({"status": "done", "nmi": 1.3, "bbr_cost": 0.01}) == 0.01 and A.reg_cost({"status": "failed"}) is None


def test_exclusions_apply_in_order_and_count_by_diagnosis():
    rows, facts = _facts(30)
    facts["syn_0001"]["files"] = False
    facts["syn_0002"]["has_rev"] = False
    facts["syn_0003"]["motion"] = 1.01
    facts["syn_0004"]["motion"] = 1.0                                                  # at the limit: stays
    facts["syn_0005"]["qc_wm"] = 0.649
    facts["syn_0006"]["qc_wm"] = 0.65                                                  # at the limit: stays
    facts["syn_0007"]["masks_done"] = False
    facts["syn_0008"]["reg_pass"] = False
    rows[9]["cover_wm"] = 0.949
    rows[10]["cover_wm"] = 0.95
    rows[11]["NAWM_vox"] = 999
    rows[12]["NAWM_vox"] = 1000
    facts["syn_0001"]["has_rev"] = False                                               # already out at E1: counted once
    steps, kept = A.exclusion_steps(rows, facts, {"failed_keys": ["syn_0013"]})
    left = [sum(c.values()) for _, _, c in steps]
    assert left == [30, 29, 28, 27, 26, 25, 23, 22, 21]                                # E6 takes the failed registration and the eye-check failure
    keys = {r["key"] for r in kept}
    assert {f"syn_{i:04d}" for i in (1, 2, 3, 5, 7, 8, 9, 11, 13)}.isdisjoint(keys)
    assert {f"syn_{i:04d}" for i in (4, 6, 10, 12)} <= keys                              # the values exactly at the limits stay


def test_positive_control_needs_a_positive_median():
    rows = [dict(WMH_MD=1.1e-3 + 1e-5 * i, NAWM_MD=0.7e-3) for i in range(20)]
    assert A.positive_control(rows)["passed"]
    swapped = [dict(WMH_MD=r["NAWM_MD"], NAWM_MD=r["WMH_MD"]) for r in rows]
    assert not A.positive_control(swapped)["passed"]                                   # planted fault: ROIs swapped
    assert not A.positive_control([])["passed"]


def test_eye_check_record(tmp_path):
    a = tmp_path / "_analysis"
    a.mkdir()
    flags = dict(flagged=["syn_0001", "syn_0002"], random=[f"syn_{i:04d}" for i in range(10, 30)])
    (a / "reg_flags.json").write_text(json.dumps(flags))
    import csv

    def table(fails):
        p = tmp_path / "eye.csv"
        with open(p, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["key", "pass"])
            for k in flags["flagged"] + flags["random"]:
                w.writerow([k, 0 if k in fails else 1])
        return p
    rec = A.record_eye_check(tmp_path, table({"syn_0001", "syn_0011", "syn_0012"}))
    assert rec["random_fail"] == 2 and rec["method_failed"] is False and rec["eye_checked"] == 22
    assert sorted(json.loads((a / "QC_DONE.json").read_text())["failed_keys"]) == ["syn_0001", "syn_0011", "syn_0012"]
    rec3 = A.record_eye_check(tmp_path, table({"syn_0011", "syn_0012", "syn_0013"}))
    assert rec3["random_fail"] == 3 and rec3["method_failed"] is True                  # three of the random twenty: the method fails
    bad = tmp_path / "short.csv"
    bad.write_text("key,pass\nsyn_0001,1\n")
    with pytest.raises(SystemExit):
        A.record_eye_check(tmp_path, bad)
    bad.write_text("key,pass\n" + "".join(f"{k},maybe\n" for k in flags["flagged"] + flags["random"]))
    with pytest.raises(SystemExit):
        A.record_eye_check(tmp_path, bad)


def test_results_stage_waits_for_freeze_and_the_qc_record(tmp_path, unfrozen, monkeypatch):
    with pytest.raises(SystemExit):
        A.results_stage(tmp_path)                                                      # not frozen
    monkeypatch.setattr(C.PL, "plan_frozen", lambda: True)
    with pytest.raises(SystemExit):
        A.results_stage(tmp_path)                                                      # no QC record                                                      # (a failed method no longer refuses: plan 5-3 item 3 makes the WMH analyses exploratory)


def test_ucd_rule_keep_swap_or_demote_and_too_few():
    rng = np.random.default_rng(1)
    ref = rng.lognormal(1, 0.8, 120)
    km = {f"syn_{i:04d}": dict(subject=f"100_S_{3000 + i}", date="2025-03-05") for i in range(120)}
    import datetime
    ucd = {(3000 + i, datetime.date(2025, 3, 5)): float(ref[i]) for i in range(120)}

    def rows(main, other):
        return [dict(key=f"syn_{i:04d}", wmh_flair_ml=float(main[i]), wmh_other_flair_ml=float(other[i])) for i in range(120)]
    good, bad = ref * rng.lognormal(0, 0.1, 120), rng.permutation(ref)
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        kp = pathlib.Path(td) / "k.json"
        kp.write_text(json.dumps(km))
        assert A.ucd_check(rows(good, bad), kp, ucd)["verdict"] == "keep roles"
        assert A.ucd_check(rows(bad, good), kp, ucd)["verdict"] == "swap roles of the two tools"
        assert A.ucd_check(rows(bad, rng.permutation(ref)), kp, ucd)["verdict"].startswith("WMH analyses")
        assert A.ucd_check(rows(good, good)[:10], kp, ucd)["verdict"] == "agreement cannot be checked"


# ------------------------------------------------------------------ the families on a planted data set
def _planted(n_per=22, g=8, seed=4, d_x=-0.5, d_lf=+0.6, dem_x=-0.30, dem_lf=0.5, mci_x=-0.12, mci_lf=0.2, with_sw=False):
    rng = np.random.default_rng(seed)
    rows = []
    for c in range(g):
        off = rng.normal(0, 0.05)
        for j in range(n_per):
            dx = int(rng.choice([1, 2, 3], p=[0.45, 0.3, 0.25]))
            age = rng.normal(75, 6)
            xn = 0.5 + off - 0.01 * (age - 75) + {1: 0, 2: mci_x, 3: dem_x}[dx] + rng.normal(0, 0.03)
            fn = -2.4 + 0.5 * off + {1: 0, 2: mci_lf, 3: dem_lf}[dx] + rng.normal(0, 0.05)
            r = dict(key=f"syn_{c}_{j}", group="G1", te_ms="71.2", dx=dx, age=age, sex=float(rng.integers(0, 2)), centre=f"c{c}",
                     motion_rel=0.3 + rng.normal(0, 0.02), software="a" if c % 2 else "b", wmh_flair_ml=2.0 + rng.normal(0, 0.2))
            for roi, dxv, dlf in (("NAWM", 0.0, 0.0), ("WMH", d_x + rng.normal(0, 0.1), d_lf + rng.normal(0, 0.1))):
                r.update({f"{roi}_vox": 800 if roi == "NAWM" else 60, f"{roi}_x": xn + dxv, f"{roi}_lf": fn + dlf, f"{roi}_y": fn - xn,
                          f"{roi}_xv": xn + dxv + 0.01, f"{roi}_lfv": fn + dlf + 0.01, f"{roi}_ODI": 0.2, f"{roi}_FA": 0.5,
                          f"{roi}_NDI": 1 / (1 + math.exp(-(xn + dxv))), f"{roi}_FWF": 1 / (1 + math.exp(-(fn + dlf))),
                          f"{roi}_MD": 0.7e-3 + (4e-4 if roi == "WMH" else 0)})
            for alt in ("WMH_alt", "WMH_inter", "WMH_core", "WMH_pv", "WMH_deep"):
                r.update({f"{alt}_vox": 60, f"{alt}_x": r["WMH_x"], f"{alt}_lf": r["WMH_lf"]})
            for alt in ("NAWM6", "NAWM_pv", "NAWM_deep"):
                r.update({f"{alt}_vox": 800, f"{alt}_x": r["NAWM_x"], f"{alt}_lf": r["NAWM_lf"]})
            rows.append(r)
    return rows


def test_planted_effects_come_out_with_the_right_sign_size_and_reading():
    b = A.analyse_batch(_planted(), 71.2, boot=False)
    f = b["families"]
    assert f["H1"]["est"] == pytest.approx(-0.5, abs=0.05) and f["H1"]["reading"] == S.AGREE
    assert f["H3"]["est"] == pytest.approx(0.6, abs=0.05) and f["H3"]["reading"] == S.AGREE
    assert f["H2"]["est"] == pytest.approx(-0.30, abs=0.04) and f["H2"]["reading"] == S.AGREE
    assert f["H4"]["est"] == pytest.approx(0.5, abs=0.06) and f["H4"]["reading"] == S.AGREE
    assert f["H5"]["est"] == pytest.approx(-0.12, abs=0.04) and f["H6"]["est"] == pytest.approx(0.2, abs=0.06)
    assert f["H1"]["level"] == K.CI_PRIMARY and f["H3"]["level"] == K.CI_SECONDARY
    assert (f["H1"]["hi"] - f["H1"]["lo"]) > (f["H1"]["hi95"] - f["H1"]["lo95"])        # a 97.5 % interval is wider than a 95 % one
    assert all(not s["flipped"] for s in b["sensitivity"]) and len(b["sensitivity"]) >= 20


def test_a_reversed_planted_effect_reads_as_disagreement_and_a_null_as_undecided():
    rev = A.analyse_batch(_planted(d_x=+0.5, dem_x=+0.3), 71.2, boot=False)["families"]
    assert rev["H1"]["reading"] == S.DISAGREE and rev["H2"]["reading"] == S.DISAGREE
    nul = A.analyse_batch(_planted(d_x=0.0, d_lf=0.0, dem_x=0, dem_lf=0, mci_x=0, mci_lf=0, seed=9), 71.2, boot=False)["families"]
    assert all(nul[h]["reading"] == S.UNDECIDED for h in ("H1", "H2", "H3", "H4"))


def test_relaxation_reading_for_the_planted_contrasts_and_none_for_fwf():
    b = A.analyse_batch(_planted(), 71.2, boot=False)
    rl = b["relaxation"]
    assert set(rl) == {"H1", "H2", "H5"}                                                # the FWF contrasts get no sensitivity value
    s = rl["H1"]["sens"]["estimate"]
    assert s["d"] == pytest.approx(b["families"]["H1"]["est"]) and s["s"] == pytest.approx(s["d"] / 0.0712, rel=1e-6)
    assert s["outer_t2"] is None or s["outer_t2"] > K.T2_EN_MS                           # a negative d lengthens T2
    # H2 planted at -0.30 is larger than the diffuse reference (-0.122, TE 71): more than reported is needed; H1 at -0.5 is within the
    # small end of the lesion-level reference (-0.70): relaxation alone could do it
    assert set(rl["H2"]["readings"]["size"].values()) == {"needs a larger relaxation difference than reported"}
    sz = rl["H1"]["readings"]["size"]
    assert list(sz.values()) == ["could be explained by relaxation alone"] and "lesion-level" in " ".join(sz)
    assert rl["H1"]["readings"]["direction"] == S.AGREE
    assert rl["H1"]["has_bulk_ref"] is False


def test_few_participants_in_a_diagnosis_group_give_no_contrast():
    rows = _planted(n_per=10, g=8)
    for r in rows:
        if r["dx"] == 3:
            r["dx"] = 1
    for r in rows[:3]:
        r["dx"] = 3
    f = A.analyse_batch(rows, 71.2, boot=False)["families"]
    assert "H2" not in f and "H1" in f                                                  # 3 dementia: no statistic; the within contrast stays


def test_bootstrap_intervals_are_added_and_use_the_plan_draws(monkeypatch):
    seen = []
    orig = S.bootstrap_mean
    monkeypatch.setattr(S, "bootstrap_mean", lambda *a, **k: (seen.append((k.get("boot"), k.get("seed"))), orig(*a, boot=300))[1])
    b = A.analyse_batch(_planted(g=6, n_per=15), 71.2, boot=True)
    assert seen and all(x == (None, None) for x in seen)                                 # the defaults are BOOT and SEED of the plan
    lo, hi = b["families"]["H1"]["boot"]
    assert lo < b["families"]["H1"]["est"] < hi


# ------------------------------------------------------------------ report and output check
def _mini_result():
    b = A.analyse_batch(_planted(g=6, n_per=15), 71.2, boot=False)
    b.update(label="G1", roi_size=A.roi_size_summary(_planted(g=6, n_per=15)), n_kept=90, dx_counts={})
    steps = [("start", "sessions", {"CN": 40, "MCI": 3, "Dementia": 30, "no diagnosis": 2}), ("E1", "x", {"CN": 39, "MCI": 3, "Dementia": 30, "no diagnosis": 2})]
    return dict(steps=steps, positive_control=dict(n=90, median_md_diff=4e-4, passed=True), groups=[b], tier_groups=[dict(label="G1", n=90, te=71.2)],
                qc={"eye check: sessions looked at": "22"}, ucd=None)


def test_number_formats():
    assert R.num(0.1234567) == "0.1235" and R.num(0.0000123) == "1.23e-05" and R.num(4e-4) == "4.00e-04" and R.num(float("nan")) == "-"
    assert R.pval(0.0004) == "<0.001" and R.pval(0.01234) == "0.0123" and R.num(-0.0) == "0"


def test_the_report_passes_the_output_check_and_masks_small_cells(tmp_path):
    text = R.render(_mini_result())
    assert not C.report_problems(text) and "| <5 |" in text and "| 40 |" in text
    assert "minimum" not in text.lower() and "maximum" not in text.lower()
    assert "## T9" in text and "H1" in text and "direction agrees" in text
    out = tmp_path / "share" / "r.md"
    res = tmp_path / "results"
    res.mkdir()
    R.write(text, out, res)
    assert out.exists()


def test_the_report_refuses_planted_identifiers_and_writes_nothing(tmp_path):
    res = tmp_path / "results"
    res.mkdir()
    for planted in ("100_S_1234", "2025-03-05", "I123456", "1234567", "see /home/x/y", "3fa9c20b11de"):
        out = tmp_path / "share" / "r.md"
        with pytest.raises(SystemExit):
            R.write("# t\n" + planted + "\n", out, res)
        assert not out.exists()
    with pytest.raises(SystemExit):
        R.write("# t\nsyn_0001\n", tmp_path / "share" / "k.md", res, keys=["syn_0001"])
    with pytest.raises(SystemExit):
        R.write("# t\n", res / "inside.md", res)                                        # a report may not go into the data zone


# ------------------------------------------------------------------ demographics, SynthSeg QC, status
def test_demographics_give_age_sex_and_centre(tmp_path):
    import datetime
    p = tmp_path / "d.csv"
    p.write_text("RID,PTGENDER,PTDOBYY,PTDOBMM\n3001,1,1950,6\n3002,2,1945,12\n3003,2,1990,13\n")
    dm = D.read_demog(p)
    assert set(dm) == {3001, 3002} and dm[3001] == (0, 1950, 6) and dm[3002] == (1, 1945, 12)       # month 13 is dropped
    km = tmp_path / "k.json"
    km.write_text(json.dumps({"a": dict(subject="123_S_3001", date="2025-06-15"), "b": dict(subject="123_S_3999", date="2025-06-15")}))
    cov = D.covariates(km, ["a", "b"], dm)
    assert cov["a"][0] == pytest.approx(75.0, abs=0.01) and cov["a"][1:] == (0, "123") and cov["b"] == ("", "", "123")
    p.write_text("RID,SEX\n1,1\n")
    with pytest.raises(SystemExit):
        D.read_demog(p)
    p.write_text("RID,PTGENDER,PTDOB\n3001,Male,06/1950\n")
    assert D.read_demog(p)[3001] == (0, 1950, 6)
    assert datetime.date(2025, 6, 15) > datetime.date(1950, 6, 15)


def test_synthseg_qc_csv_is_read_by_column_name(tmp_path):
    p = tmp_path / "q.csv"
    p.write_text("subject,general white matter,general grey matter\nx,0.9100,0.8000\n")
    assert WS.read_qc(p) == {"general white matter": 0.91, "general grey matter": 0.8}
    assert WS.read_qc(tmp_path / "none.csv") == {}
    p.write_text("subject,general white matter\n")
    assert WS.read_qc(p) == {}


def test_status_counts_finished_sessions(tmp_path):
    import importlib.util                                  # by path: another «analyze» module exists in the repository
    spec = importlib.util.spec_from_file_location("adni_analyze_cli", HERE.parent / "decomp" / "adni" / "analyze.py")
    analyze = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(analyze)
    s = tmp_path / "syn_0001"
    (s / "wmh").mkdir(parents=True)
    (s / "main.json").write_text("{}")
    (s / "wmh" / "segment.json").write_text("{}")
    st = analyze.status(tmp_path)
    assert st["sessions"] == 1 and st["wmh segmented"] == 1 and st["registered"] == 0
