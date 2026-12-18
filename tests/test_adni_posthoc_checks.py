"""Post hoc further checks of the within-person lesion contrasts (decomp/adni/posthoc_checks.py, plan 18-5) on the synthetic sessions of the
18-4 tests, with a pure-CSF region and sidecar ImageType added. Every check sits beside a planted alternative or fault that would make it fail."""
import importlib.util
import json
import math
import pathlib
import sys

import pytest

np = pytest.importorskip("numpy")
nib = pytest.importorskip("nibabel")
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "decomp" / "adni"))
import adni_common as C  # noqa: E402
import posthoc_checks as PC  # noqa: E402
import roi_masks as RM  # noqa: E402

_sp = importlib.util.spec_from_file_location("t184", HERE / "test_adni_posthoc_b0.py")
T = importlib.util.module_from_spec(_sp)
_sp.loader.exec_module(T)

CSF_BOX = (slice(17, 20), slice(2, 18), slice(6, 14))          # three voxels wide in x: one survives the erosion; away from WMH and NAWM


@pytest.fixture
def frozen(monkeypatch):
    monkeypatch.setattr(C.PL, "plan_frozen", lambda: True)


def add_csf_and_sidecar(res, csf_fwf=1.0, norm_every=2):
    """Put a pure-CSF region (fraction 1) into every session, with b0 twice the NAWM b0 and the given FWF; ImageType with NORM in every
    norm_every-th session, a receive coil name in all."""
    for i, s in enumerate(sorted(p for p in res.iterdir() if p.is_dir() and not p.name.startswith("_"))):
        fimg = nib.load(str(s / "roi" / "f_roi.nii.gz"))
        f = np.asarray(fimg.dataobj).copy()
        f[CSF_BOX + (RM.NAMES.index("CSF"),)] = 1.0
        nib.save(nib.Nifti1Image(f, fimg.affine), str(s / "roi" / "f_roi.nii.gz"))
        for m, val in (("b0", None), ("FWF", csf_fwf)):
            img = nib.load(str(s / f"{m}.nii.gz"))
            a = np.asarray(img.dataobj).astype("float32").copy()
            a[CSF_BOX] = 2.0 * float(a[0, 0, 0]) if m == "b0" else val
            nib.save(nib.Nifti1Image(a, img.affine), str(s / f"{m}.nii.gz"))
        sc = json.loads((s / "main.json").read_text())
        sc["ImageType"] = ["ORIGINAL", "PRIMARY", "DIFFUSION", "NONE", "ND"] + (["NORM"] if i % norm_every == 0 else [])
        sc["ReceiveCoilName"] = "HeadNeck_64"
        (s / "main.json").write_text(json.dumps(sc))


@pytest.fixture(scope="module")
def cohorts(tmp_path_factory):
    out = {}
    for kind in ("relax", "frac"):
        c = T.make_cohort(tmp_path_factory.mktemp(f"pc_{kind}"), kind)
        add_csf_and_sidecar(c["res"])
        out[kind] = c
    return out


# ------------------------------------------------------------------ pieces
def test_core_band_rois_follow_the_band_fraction_and_the_csf_rule():
    shp = (4, 1, 1)
    f = {n: np.zeros(shp) for n in RM.NAMES}
    f["WMH_pv"][:, 0, 0] = [0.95, 0.85, 0.95, 0.95]
    f["CSF"][:, 0, 0] = [0.0, 0.0, 0.2, 0.05]
    brain = np.ones(shp, bool)
    assert PC.roi_voxels(f, brain, "WMH_core_pv")[:, 0, 0].tolist() == [True, False, False, True]
    assert not PC.roi_voxels(f, brain, "WMH_core_deep").any()
    assert PC.roi_voxels(f, brain, "WMH_pv")[:, 0, 0].tolist() == [True, True, False, True]    # the 18-4 band ROI keeps f >= 0.5


def test_sidecar_norm_flag_and_coil():
    assert PC.sidecar_facts({"ImageType": ["ORIGINAL", "PRIMARY", "NORM"], "ReceiveCoilName": "HC", "RepetitionTime": 3.4}) == dict(
        tr_ms=3400.0, norm=1, coil="HC")
    assert PC.sidecar_facts({"ImageType": ["ORIGINAL", "NORMAL"]})["norm"] == 0          # a word that only starts with NORM does not count
    assert PC.sidecar_facts({})["norm"] == ""


def test_axial_diffusivity_of_a_prolate_tensor():
    l1, l2 = 1.6e-3, 0.4e-3
    md = (l1 + 2 * l2) / 3
    fa = math.sqrt(1.5) * math.sqrt((l1 - md) ** 2 + 2 * (l2 - md) ** 2) / math.sqrt(l1 ** 2 + 2 * l2 ** 2)
    assert float(PC.axial_diffusivity(fa, md)) == pytest.approx(l1)
    assert float(PC.axial_diffusivity(fa, md)) != pytest.approx(l2)


def test_calibration_file_and_the_instrument_kinds():
    c = PC.load_calibration()
    assert c is not None and all(np.diff(c["phi"]) < 0) and c["snr_lower_bound"] == max(c["snr"])
    assert c["snr_saturated"] > c["snr_lower_bound"] and len(c["source"]["plan_sha256"]) == 64
    assert PC.snr_from_phi(0.0, c) == ("bound", c["snr_lower_bound"])
    kind, s = PC.snr_from_phi(c["phi"][3], c)
    assert kind == "value" and s == pytest.approx(c["snr"][3])
    assert PC.snr_from_phi(0.99, c)[0] == "outside"


def test_joint_status_too_few_and_one_centre_changing_the_reading():
    e = dict(n=PC.N_READ - 1, q=dict(delta=dict(mean=-1.4, lo=-1.45, hi=-1.39), lRin=dict(mean=-0.49, lo=-0.5, hi=-0.47)), jack={})
    assert PC.joint_status(e, 71.0, 3400.0) == "too few"
    e["n"] = PC.N_READ
    e["jack_pairs"] = [(0.0, 0.0), (0.01, -0.01)]
    assert PC.joint_status(e, 71.0, 3400.0) == "outside prior only"
    # planted: leaving out one centre moves the mean of log R_in up by 0.3, which lets relaxation reach it inside the prior
    e["jack_pairs"] = [(0.0, 0.0), (0.0, 0.3)]
    assert PC.joint_status(e, 71.0, 3400.0).startswith("undecided")
    e["jack_pairs"] = []
    assert PC.joint_status(e, 71.0, 3400.0) == "outside prior only"
    # the negative-control shift is added to the upper end of log R_in: a large one makes the reading more lenient
    assert PC.joint_status(e, 71.0, 3400.0, rin_shift=0.3) == "within prior"
    e["q"]["delta"]["hi"] = float("nan")
    assert PC.joint_status(e, 71.0, 3400.0).startswith("not computed")


# ------------------------------------------------------------------ the group stage on the synthetic cohorts
def test_relaxation_only_lesions_read_within_prior_and_fraction_loss_does_not(cohorts, frozen):
    out = {}
    for kind, c in cohorts.items():
        PC.session_stage(c["res"])
        out[kind] = PC.group_stage(c["res"], boot=True)["groups"][0]
    rel, fra = out["relax"], out["frac"]
    for name in ("main", "pv", "core_pv"):
        assert rel["contrasts"][name]["n"] >= PC.N_READ
        assert rel["joint"][name] == "within prior", (name, rel["joint"][name])
    assert fra["joint"]["core_pv"] == "not reached", fra["joint"]["core_pv"]
    assert rel["joint"]["core_deep"] == "too few"                     # only four sessions have lesions in the deep band
    # relaxation only: R_in near 1 and log (1 - FWF) ratio near 0 in the core; a fraction loss of 40 % gives log R_in near log 0.6
    assert rel["contrasts"]["core_pv"]["q"]["lRin"]["mean"] == pytest.approx(0.0, abs=1e-6)
    assert fra["contrasts"]["core_pv"]["q"]["lRin"]["mean"] == pytest.approx(math.log(0.6), abs=1e-6)
    assert rel["contrasts"]["negctrl"]["q"]["lRin"]["mean"] == pytest.approx(0.0, abs=1e-6)     # NAWM against NAWM: nothing
    assert rel["water"]["core_pv"]["reading"].startswith("D3 (b)")                    # relaxation only: reached inside the prior
    # 40 % fewer neurites also raises the apparent FWF (lower tissue weight); D3 credits that rise to tissue loss, so some cells reach it:
    # the grid is lenient by design (plan 18-5 D3)
    assert fra["water"]["core_pv"]["reading"].startswith("D3 (b)")
    assert all(v in ("within prior", "outside prior only", "not reached") for v in fra["water"]["core_pv"]["cells"].values())
    assert abs(rel["norm"]["yes"] - rel["norm"]["n"] / 2) <= 1.5                       # NORM in every second session


def test_pure_csf_gives_only_a_lower_bound_and_partial_csf_a_value(tmp_path, cohorts, frozen):
    g = PC.group_stage(cohorts["relax"]["res"], boot=False)["groups"][0]["d4"]
    assert g["calibrated"] and g["n"] == 0 and g["n_bound"] >= PC.N_READ                       # FWF 1 in CSF: phi 0, saturated
    assert g["bound_median"] == pytest.approx(PC.load_calibration()["snr_lower_bound"] * 0.5, rel=1e-6)   # b0 of CSF twice NAWM
    c = T.make_cohort(tmp_path, "relax")
    add_csf_and_sidecar(c["res"], csf_fwf=0.9)                                                  # phi 0.1: inside the calibrated range
    PC.session_stage(c["res"])
    d = PC.group_stage(c["res"], boot=False)["groups"][0]["d4"]
    assert d["n"] >= PC.N_READ and d.get("n_bound", 0) == 0
    assert d["snr_median"] == pytest.approx(PC.snr_from_phi(0.1, PC.load_calibration())[1] * 0.5, rel=1e-6)


def test_the_report_has_no_keys_or_paths_and_the_command_line_forwards(cohorts, frozen, capsys):
    c = cohorts["relax"]
    out = c["share"] / "posthoc_checks.md"
    spec = importlib.util.spec_from_file_location("adni_analyze_cli_pc", HERE.parent / "decomp" / "adni" / "analyze.py")
    analyze = importlib.util.module_from_spec(spec)                # by path: another «analyze» module exists in the repository
    spec.loader.exec_module(analyze)
    analyze.main(["posthoc-checks", str(c["res"]), "--out", str(out), "--no-boot"])
    text = out.read_text()
    keys = [d.name for d in C.session_dirs(c["res"])]
    assert not C.report_problems(text, keys) and "syn_" not in text and str(c["res"]) not in text
    assert "plan section 18-5" in text and "joint reading (D2)" in text and "free-water grid reading (D3)" in text
    assert "D5: sidecars with NORM in ImageType" in text and "relaxsens.py" in text
    term = capsys.readouterr().out
    assert "syn_" not in term and "Post hoc checks report written: groups 1" in term
    with pytest.raises(SystemExit):
        PC.main([str(c["res"]), "--out", str(c["res"] / "inside.md")])                      # a group report may not go into the data zone
    assert not (c["res"] / "inside.md").exists()


def test_combine_groups_and_the_d2_label():
    assert PC.combine(["outside prior only", "outside prior only"]) == "outside prior only"
    assert PC.combine(["outside prior only", "within prior"]) == "undecided (groups differ)"
    assert PC.combine(["too few", "not reached"]) == "not reached (one group)"
    assert PC.combine(["too few", "too few"]) == "too few"
    assert PC.combine(["not computed (no bootstrap)", "not reached"]) == "not computed"
    assert PC.combine(["undecided (one centre changes it)", "not reached"]).startswith("undecided")
    assert PC.d2_label("not reached", "outside prior only").startswith("D2 (a)")
    assert PC.d2_label("outside prior only (one group)", "too few").startswith("D2 (b)")
    assert PC.d2_label("not reached", "within prior").startswith("D2 (c)")
    assert PC.d2_label("within prior", "not reached").startswith("D2 (d)")
    assert PC.d2_label("undecided (groups differ)", "not reached").startswith("D2 (e)")
    assert PC.d2_label("too few", "too few") == "D2: periventricular cores too few"


def _d4_rows(n, phi_of, ndi_of, delta_of, lrin_of):
    rows, pt = [], {}
    for i in range(n):
        k = f"syn_d4_{i:03d}"
        rows.append(dict(key=k, centre=f"c{i % 8}", age=70 + i % 9, WMH_core_vox=40))
        b0c, b0n = 2000.0, 1000.0
        # core contrast values from the target delta and log R_in (NAWM signals fixed)
        sin_n, sen_n = 300.0, 400.0
        ndi_w = 1 / (1 + math.exp(-(math.log(sin_n / sen_n) + delta_of(i))))
        sin_w = sin_n * math.exp(lrin_of(i))
        st_w = sin_w / ndi_w
        pt[k] = dict(status="ok", CSF_b0=b0c, CSF_St=phi_of(i) * b0c, NAWM_b0=b0n, NAWM_NDI=ndi_of(i), NAWM_St=sin_n + sen_n, NAWM_Sin=sin_n,
                     NAWM_Sen=sen_n, NAWM_FWF=0.07, WMH_core_b0=1300.0, WMH_core_St=st_w, WMH_core_Sin=sin_w, WMH_core_Sen=st_w - sin_w,
                     WMH_core_NDI=ndi_w, WMH_core_FWF=0.15, WMH_core_vox=40, NAWM_vox=5000)
    return rows, pt


def test_d4_bound_label_gate_and_the_three_signs(monkeypatch):
    c = PC.load_calibration()
    rows, pt = _d4_rows(40, lambda i: 0.0, lambda i: 0.56, lambda i: -1.4, lambda i: -0.49)
    d = PC.d4(rows, pt, c, boot=False)
    assert d["n_bound"] == 40 and d["share_bound"] == 1.0 and d["label"].startswith("D4 (a)")       # bound 22.6 x 0.5 = 11.3 > 6
    monkeypatch.setattr(PC.K, "BOOT", 300)
    snr_phi = [c["phi"][1], c["phi"][3], c["phi"][5], c["phi"][6]]                                  # values inside the range
    phi = lambda i: snr_phi[i % 4]  # noqa: E731
    rank = lambda i: (i % 4)  # noqa: E731                                     higher index = higher SNR
    rows, pt = _d4_rows(48, phi, lambda i: 0.70 - 0.04 * rank(i) + 0.005 * (i % 3), lambda i: -1.6 + 0.08 * rank(i) + 0.01 * (i % 5),
                        lambda i: -0.30 - 0.06 * rank(i) + 0.01 * (i % 7))
    d = PC.d4(rows, pt, c, boot=True)
    assert d["gate"] and d["label"].startswith("D4 (b):"), d["label"]
    assert d["slopes"]["delta"]["slope"] > 0 and d["slopes"]["lRin"]["slope"] < 0 and d["slopes"]["ndi_n"]["slope"] < 0
    rows, pt = _d4_rows(48, phi, lambda i: 0.56 + 0.01 * (i % 5), lambda i: -1.4, lambda i: -0.49)  # NDI does not follow SNR
    assert PC.d4(rows, pt, c, boot=True)["label"].startswith("D4 (c)")
    assert PC.d4(rows, pt, c, boot=False)["label"] == "D4: not computed (no bootstrap)"


def test_a_failing_session_is_recorded_and_the_stage_goes_on(tmp_path, frozen, monkeypatch):
    c = T.make_cohort(tmp_path, "relax")
    add_csf_and_sidecar(c["res"])
    real = PC.session_row
    monkeypatch.setattr(PC, "session_row", lambda s: (_ for _ in ()).throw(OSError("broken")) if s.name.endswith("0003") else real(s))
    info = PC.session_stage(c["res"])
    assert info["status"].get("failed") == 1 and info["status"]["ok"] == len(info) * 0 + info["sessions"] - 1


def test_sidecar_strings_and_coil_names():
    assert PC.sidecar_facts({"ImageType": "ORIGINAL\\PRIMARY\\DIFFUSION\\NORM"})["norm"] == 1
    assert PC.sidecar_facts({"ImageType": "ORIGINAL PRIMARY"})["norm"] == 0
    assert PC.clean_coil("HeadNeck_64 / 1234567") == "HeadNeck_64 #"
    assert PC.clean_coil(None) == ""


def test_without_the_bootstrap_nothing_is_read(cohorts, frozen):
    g = PC.group_stage(cohorts["relax"]["res"], boot=False)
    assert g["groups"][0]["joint"]["main"].startswith("not computed")
    assert g["groups"][0]["water"]["core_pv"]["reading"] == "not computed" and g["d3_label"] == "not computed"
    assert g["combined"]["main"] == "not computed"


def test_a_large_neurite_loss_is_not_reached_in_any_free_water_cell(tmp_path, frozen, monkeypatch):
    monkeypatch.setattr(T, "lesion_of", lambda kind, i, nu: dict(nu=0.3 * nu))
    c = T.make_cohort(tmp_path, "relax")
    add_csf_and_sidecar(c["res"])
    PC.session_stage(c["res"])
    g = PC.group_stage(c["res"], boot=True)
    w = g["groups"][0]["water"]["core_pv"]
    assert w["reading"].startswith("D3 (a)") and not w["within"]
    assert g["d3_label"].startswith("D3 (a)") and g["d2_label"].startswith("D2 (b)")      # deep cores: four sessions, too few
