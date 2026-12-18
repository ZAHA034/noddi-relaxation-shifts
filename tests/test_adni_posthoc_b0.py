"""Post hoc compartment signals from the mean b0 (decomp/adni/posthoc_b0.py, plan 18-4) on synthetic sessions whose b0, NDI and FWF maps
follow the signal equation with known compartment T2, proton density and fractions. Every check sits beside a planted alternative or a
planted fault that would make it fail."""
import csv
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
import adni_stats as S  # noqa: E402
import posthoc_b0 as PB  # noqa: E402
import roi_masks as RM  # noqa: E402
import roi_plan as RP  # noqa: E402

SHAPE = (20, 20, 14)
AFF = np.diag([2.0, 2.0, 2.0, 1.0])
TE = 71.0
BV = [0] * 5 + [500] * 6 + [1000] * 30 + [2000] * 60
T2_IN, T2_EN = 82.5, 52.0                     # control compartment T2 (ms) of the NAWM in these sessions
RING = 0.6                                    # WMH fraction of the lesion border voxels (in the main ROI, not in the core)
N = 24
NO_REV, EYE_FAIL = 1, 2                       # E2 and E6
DEEP = (5, 6, 7, 8)                           # the only sessions with WMH in the deep band (four: masked)
AT_LIMIT, BELOW_LIMIT = 10, 11                # WMH of exactly MIN_WMH_VOX voxels and of one voxel fewer


@pytest.fixture
def frozen(monkeypatch):
    monkeypatch.setattr(C.PL, "plan_frozen", lambda: True)


@pytest.fixture
def unfrozen(monkeypatch):
    monkeypatch.setattr(C.PL, "plan_frozen", lambda: False)


# ------------------------------------------------------------------ the forward model (written here, apart from the module)
def forward(nu, t2_in=T2_IN, t2_en=T2_EN, pd=1000.0, f_iso=0.1, t2_iso=1500.0, gain=1.0):
    """Compartment signals of one voxel at TE: proton density pd split into tissue and free water, the tissue split by the true
    neurite fraction nu, each compartment decayed by its T2; gain stands for a factor common to all compartments (proton density, T1
    at the TR, receive field)."""
    s_in = gain * pd * (1 - f_iso) * nu * math.exp(-TE / t2_in)
    s_en = gain * pd * (1 - f_iso) * (1 - nu) * math.exp(-TE / t2_en)
    s_iso = gain * pd * f_iso * math.exp(-TE / t2_iso)
    return dict(Sin=s_in, Sen=s_en, Siso=s_iso)


def observed(sig):
    """What the processing would show: b0, apparent NDI (share of the tissue signal) and apparent FWF (share of the b0 signal)."""
    b0 = sig["Sin"] + sig["Sen"] + sig["Siso"]
    return dict(b0=b0, NDI=sig["Sin"] / (sig["Sin"] + sig["Sen"]), FWF=sig["Siso"] / b0, St=sig["Sin"] + sig["Sen"], **sig)


def logit(p):
    return math.log(p / (1 - p))


def lesion_of(kind: str, i: int, nu_n: float) -> dict:
    """The planted lesion: relax = a longer extra-neurite T2 only (other T2, fractions and proton density as in NAWM); frac = a lower
    true neurite fraction only; gain = a factor common to all compartments only."""
    if kind == "relax":
        return dict(nu=nu_n, t2_en=T2_EN * (1.8 + 0.1 * (i % 5)))
    if kind == "frac":
        return dict(nu=0.6 * nu_n)
    if kind == "gain":
        return dict(nu=nu_n, gain=1.2)
    raise ValueError(kind)


def nu_nawm(i: int) -> float:
    return 0.45 + 0.01 * (i % 10)


def box_of(i: int):
    if i in DEEP:
        return (4, 16, 3, 17, 8, 12)                                       # both bands
    if i == AT_LIMIT:
        return (2, 7, 3, 5, 8, 9)                                          # 5 x 2 x 1 = 10 voxels
    if i == BELOW_LIMIT:
        return (2, 5, 3, 6, 8, 9)                                          # 3 x 3 x 1 = 9 voxels
    return (2, 9, 3, 17, 8, 12)                                            # periventricular band only


def _img(path, arr):
    nib.save(nib.Nifti1Image(np.asarray(arr, dtype="float32"), AFF), str(path))


def make_session(res, i, kind="relax", tr=3.4):
    key = f"syn_{i:04d}"
    s = res / key
    (s / "roi").mkdir(parents=True)
    (s / "wmh").mkdir()
    nawm = np.zeros(SHAPE, bool)
    nawm[:, :, 0:6] = True
    pv = np.zeros(SHAPE, bool)
    pv[:10] = True
    x0, x1, y0, y1, z0, z1 = box_of(i)
    fw = np.zeros(SHAPE, np.float32)
    if min(x1 - x0, y1 - y0, z1 - z0) >= 3:
        fw[x0:x1, y0:y1, z0:z1] = RING
        fw[x0 + 1:x1 - 1, y0 + 1:y1 - 1, z0 + 1:z1 - 1] = 1.0
    else:
        fw[x0:x1, y0:y1, z0:z1] = 1.0
    planes = dict(WMH=fw, WMH_pv=fw * pv, WMH_deep=fw * ~pv, NAWM=nawm, NAWM6=nawm, NAWM_pv=nawm & pv, NAWM_deep=nawm & ~pv,
                  WM=nawm | (fw > 0))
    f = np.zeros(SHAPE + (len(RM.NAMES),), np.float32)
    for n, a in planes.items():
        f[..., RM.NAMES.index(n)] = a
    nib.save(nib.Nifti1Image(f, AFF), str(s / "roi" / "f_roi.nii.gz"))
    (s / "roi" / "roi_masks.json").write_text(json.dumps(dict(status="done", mode="liberal-segcsvd", names=list(RM.NAMES), cover_wm=0.99,
                                                              flair_ml=dict(WMH=2.0, WMH_alt=0.0, WMH_inter=0.0, EXCL=3.0, NAWM=40.0, NAWM6=30.0))))
    nu = nu_nawm(i)
    n_sig, w_sig = forward(nu), forward(**lesion_of(kind, i, nu))
    comp = {c: np.where(fw > 0, fw * w_sig[c] + (1 - fw) * n_sig[c], n_sig[c]) for c in ("Sin", "Sen", "Siso")}   # partial volume mixes signals
    obs = observed(comp)
    for m in ("b0", "NDI", "FWF"):
        _img(s / f"{m}.nii.gz", obs[m])
    _img(s / "MD.nii.gz", np.where(fw > 0, 1.1e-3, 0.7e-3))
    for m, v in (("ODI", 0.2), ("FA", 0.5)):
        _img(s / f"{m}.nii.gz", np.full(SHAPE, v))
    nib.save(nib.Nifti1Image(np.ones(SHAPE, "uint8"), AFF), str(s / "mask.nii.gz"))
    for m in ("flair", "t1"):
        _img(s / f"{m}.nii.gz", np.zeros((2, 2, 2)))
    sc = dict(Manufacturer="Siemens", ManufacturersModelName="Prisma", SeriesDescription="Axial MB DTI PA (MSV21)",
              SoftwareVersions="syngo MR XA30", EchoTime=TE / 1000.0)
    if tr is not None:
        sc["RepetitionTime"] = tr
    (s / "main.json").write_text(json.dumps(sc))
    (s / "main.bval").write_text(" ".join(str(b) for b in BV))
    (s / "ready.json").write_text(json.dumps(dict(has_rev=i != NO_REV, rev_polarity="sidecar", has_t1=True, has_flair=True, te=71, batch="b")))
    (s / "session.json").write_text("{}")
    (s / "qc.json").write_text(json.dumps(dict(motion_rel_mean=0.3, motion_abs_mean=0.5)))
    (s / "wmh" / "segment.json").write_text(json.dumps(dict(status="done", synthseg_qc={"general white matter": 0.9})))
    (s / "wmh" / "register_qc.json").write_text(json.dumps(dict(status="done", **{"pass": True}, nmi=1.2)))
    return key, n_sig, w_sig


def make_cohort(root, kind="relax", tr=3.4) -> dict:
    """A results folder of N sessions as the stages before this one leave it (ROI masks, ROI table, diagnosis table, QC record)."""
    res = pathlib.Path(root) / "results"
    res.mkdir(parents=True)
    truth = {}
    for i in range(N):
        key, n_sig, w_sig = make_session(res, i, kind, tr)
        truth[key] = dict(i=i, n=observed(n_sig), w=observed(w_sig))
    RP.run(res, check_freeze=False)
    an = res / "_analysis"
    with open(an / "dx_match.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["key", "group", "diagnosis", "route", "abs_days", "note", "age", "sex", "centre"])
        for key, t in truth.items():
            i = t["i"]
            w.writerow([key, "G1", 1 + i % 3, 2, 10, "", 70 + i % 10, i % 2, f"{101 + i % 6}"])
    (an / "QC_DONE.json").write_text(json.dumps(dict(eye_checked=22, flagged=2, random_checked=20, random_fail=0, method_failed=False,
                                                     failed_keys=[f"syn_{EYE_FAIL:04d}"])))
    return dict(res=res, truth=truth, share=pathlib.Path(root) / "share")


def expected(t) -> dict:
    """The six quantities of a homogeneous ROI pair from the forward model."""
    n, w = t["n"], t["w"]
    lrt = math.log(w["St"] / n["St"])
    return dict(lRt=lrt, lRin=math.log(w["Sin"] / n["Sin"]), lRen=math.log(w["Sen"] / n["Sen"]), delta=logit(w["NDI"]) - logit(n["NDI"]),
                lRt_pred=math.log(n["NDI"] / w["NDI"]), lk=lrt - math.log(n["NDI"] / w["NDI"]))


def kept_keys(truth, contrast):
    out = []
    for k, t in truth.items():
        i = t["i"]
        if i in (NO_REV, EYE_FAIL) or i == BELOW_LIMIT or (contrast == "deep band" and i not in DEEP):
            continue
        out.append(k)
    return out


@pytest.fixture(scope="module")
def cohorts(tmp_path_factory):
    return {kind: make_cohort(tmp_path_factory.mktemp(kind), kind) for kind in ("relax", "frac", "gain")}


def _contrast(res, name):
    return next(e for e in res["groups"][0]["contrasts"] if e["name"] == name)


# ------------------------------------------------------------------ the pure contrast
def test_relaxation_only_gives_k_one_and_the_prediction_equals_the_ndi_ratio():
    nu = 0.5
    n = observed(forward(nu))
    means = lambda o: dict(St=o["St"], Sin=o["Sin"], Sen=o["Sen"], NDI=o["NDI"])  # noqa: E731
    relax = PB.contrast_values(means(observed(forward(nu, t2_en=110.0))), means(n))
    assert relax["delta"] < -0.3 and relax["lk"] == pytest.approx(0, abs=1e-12) and relax["lRin"] == pytest.approx(0, abs=1e-12)
    assert relax["lRt"] == pytest.approx(relax["lRt_pred"], abs=1e-12) and relax["lRen"] == pytest.approx(-relax["delta"], abs=1e-12)
    # planted alternative: a fraction change of the same NDI deficit is not relaxation only and gives k = the ratio of the true fractions
    frac = PB.contrast_values(means(observed(forward(0.3))), means(n))
    assert frac["lk"] == pytest.approx(math.log(0.3 / 0.5), abs=1e-12) and abs(frac["lk"]) > 0.4
    # a factor common to all compartments: no change of NDI, k = the factor
    gain = PB.contrast_values(means(observed(forward(nu, gain=1.3))), means(n))
    assert gain["delta"] == pytest.approx(0, abs=1e-12) and gain["lk"] == pytest.approx(math.log(1.3), abs=1e-12)
    # the closed form R_t,pred = NDI_N + (1 - NDI_N) exp(-Delta) equals NDI_N over NDI_W
    for nw, nn in ((0.3, 0.6), (0.55, 0.5), (0.02, 0.9)):
        q = PB.contrast_values(dict(St=1.0, Sin=nw, Sen=1 - nw, NDI=nw), dict(St=1.0, Sin=nn, Sen=1 - nn, NDI=nn))
        assert q["lRt_pred"] == pytest.approx(math.log(nn / nw), abs=1e-12)
    assert PB.contrast_values(dict(St=0.0, Sin=0.0, Sen=0.0, NDI=0.5), dict(St=1.0, Sin=0.5, Sen=0.5, NDI=0.5)) is None   # no log of zero
    assert PB.contrast_values(dict(St=1.0, Sin=0.5, Sen=0.5, NDI=float("nan")), dict(St=1.0, Sin=0.5, Sen=0.5, NDI=0.5)) is None


def test_tr_is_read_in_ms_from_the_sidecar():
    assert PB.tr_ms(dict(RepetitionTime=3.4)) == pytest.approx(3400.0) and PB.tr_ms(dict(RepetitionTime=3400)) == 3400.0
    assert math.isnan(PB.tr_ms({})) and math.isnan(PB.tr_ms(None)) and math.isnan(PB.tr_ms(dict(RepetitionTime="x")))


# ------------------------------------------------------------------ the session stage on images
def test_session_row_recovers_the_compartment_signals(tmp_path):
    res = tmp_path / "results"
    res.mkdir()
    key, n_sig, w_sig = make_session(res, 0, "relax")
    n, w = observed(n_sig), observed(w_sig)
    r = PB.session_row(res / key)
    assert r["status"] == "ok" and r["tr_ms"] == pytest.approx(3400.0)
    assert (r["WMH_vox"], r["WMH_core_vox"], r["NAWM_vox"], r["WMH_deep_vox"]) == (7 * 14 * 4, 5 * 12 * 2, 2400, 0)
    for v in ("b0", "St", "Sin", "Sen", "NDI", "FWF"):
        assert r[f"WMH_core_{v}"] == pytest.approx(w[v], rel=1e-5) and r[f"NAWM_{v}"] == pytest.approx(n[v], rel=1e-5)
    assert r["WMH_Sin"] == pytest.approx(n["Sin"], rel=1e-5)                       # relaxation only: the intra-neurite signal stays
    assert r["WMH_St"] != pytest.approx(w["St"], rel=1e-3)                          # the main ROI holds border voxels (partial volume)
    # planted alternative: a fraction change lowers the intra-neurite signal of the lesion
    (res / key).rename(res / "old")
    key2, n2, w2 = make_session(res, 0, "frac")
    r2 = PB.session_row(res / key2)
    assert r2["WMH_core_Sin"] == pytest.approx(w2["Sin"], rel=1e-5) and r2["WMH_core_Sin"] < 0.7 * observed(n2)["Sin"]


def test_session_row_marks_missing_masks_inputs_and_grids(tmp_path):
    res = tmp_path / "results"
    res.mkdir()
    key, _, _ = make_session(res, 0)
    s = res / key
    (s / "roi" / "roi_masks.json").write_text(json.dumps(dict(status="failed")))
    assert PB.session_row(s)["status"] == "roi masks missing"
    (s / "roi" / "roi_masks.json").write_text(json.dumps(dict(status="done", names=list(RM.NAMES))))
    assert PB.session_row(s)["status"] == "ok"
    _img(s / "b0.nii.gz", np.ones((4, 4, 4)))
    assert PB.session_row(s)["status"] == "grids differ"
    (s / "b0.nii.gz").unlink()
    assert PB.session_row(s)["status"] == "input missing"


def test_a_non_finite_b0_voxel_is_left_out_of_every_mean_of_its_roi(tmp_path):
    res = tmp_path / "results"
    res.mkdir()
    key, n_sig, _ = make_session(res, 0)
    s = res / key
    b0 = np.asarray(nib.load(str(s / "b0.nii.gz")).dataobj).copy()
    b0[0, 0, 0] = np.nan                                                            # planted fault in one NAWM voxel
    _img(s / "b0.nii.gz", b0)
    r = PB.session_row(s)
    assert (r["NAWM_vox"], r["NAWM_nfin"]) == (2400, 2399) and r["WMH_nfin"] == r["WMH_vox"]
    for v in ("b0", "St", "Sin", "Sen", "NDI", "FWF"):
        assert math.isfinite(r[f"NAWM_{v}"]) and r[f"NAWM_{v}"] == pytest.approx(observed(n_sig)[v], rel=1e-5)


# ------------------------------------------------------------------ the group stage on planted cohorts
def test_relaxation_only_lesions_give_k_one_and_the_planted_ratios(cohorts, frozen):
    c = cohorts["relax"]
    PB.session_stage(c["res"])
    res = PB.group_stage(c["res"], boot=True)
    g = res["groups"][0]
    assert res["n_kept"] == N - 2 and g["label"] == "G1" and g["mismatch"] == 0 and g["tr_median"] == pytest.approx(3400.0)
    core = _contrast(res, "core")
    keys = kept_keys(c["truth"], "core")
    assert core["n"] == len(keys) == N - 3
    for qn in ("lRt", "lRin", "lRen", "delta", "lRt_pred", "lk"):
        want = float(np.mean([expected(c["truth"][k])[qn] for k in keys]))
        assert core["q"][qn]["mean"] == pytest.approx(want, abs=1e-5), qn
    assert core["q"]["lk"]["mean"] == pytest.approx(0, abs=1e-5) and core["q"]["lRin"]["mean"] == pytest.approx(0, abs=1e-5)
    assert core["q"]["delta"]["mean"] < -0.4 and core["q"]["lRen"]["mean"] == pytest.approx(-core["q"]["delta"]["mean"], abs=1e-5)
    lo, hi = core["q"]["delta"]["lo"], core["q"]["delta"]["hi"]
    assert lo < core["q"]["delta"]["mean"] < hi                                     # people differ in lesion T2: a real interval
    main = _contrast(res, "main")                                                    # border voxels: the deficit is smaller, k stays near 1
    assert main["n"] == N - 3 and 0 > main["q"]["delta"]["mean"] > core["q"]["delta"]["mean"]
    assert main["q"]["lRin"]["mean"] == pytest.approx(0, abs=1e-5) and abs(main["q"]["lk"]["mean"]) < 0.02
    # planted alternative: the fraction-only cohort has the same kind of NDI deficit but k is far from 1
    PB.session_stage(cohorts["frac"]["res"])
    fr = _contrast(PB.group_stage(cohorts["frac"]["res"], boot=False), "core")
    assert fr["q"]["delta"]["mean"] < -0.4 and abs(fr["q"]["lk"]["mean"]) > 0.4


def test_fraction_only_and_common_factor_lesions_give_the_expected_k(cohorts, frozen):
    for kind, k_true in (("frac", 0.6), ("gain", 1.2)):
        c = cohorts[kind]
        PB.session_stage(c["res"])
        core = _contrast(PB.group_stage(c["res"], boot=True), "core")
        assert core["q"]["lk"]["mean"] == pytest.approx(math.log(k_true), abs=1e-5), kind
        assert core["q"]["lk"]["lo"] == pytest.approx(math.log(k_true), abs=1e-5) and core["q"]["lk"]["hi"] == pytest.approx(math.log(k_true), abs=1e-5)
        assert core["q"]["lk"]["mean"] == pytest.approx(core["q"]["lRin"]["mean"], abs=1e-5)     # log k = log R_in for homogeneous ROIs
    gain = _contrast(PB.group_stage(cohorts["gain"]["res"], boot=False), "core")
    assert gain["q"]["delta"]["mean"] == pytest.approx(0, abs=1e-5) and gain["q"]["lRt"]["mean"] == pytest.approx(math.log(1.2), abs=1e-5)


def test_the_participants_are_those_of_the_results_stage(cohorts, frozen):
    c = cohorts["relax"]
    PB.session_stage(c["res"])
    res = PB.group_stage(c["res"], boot=False)
    rs = A.results_stage(c["res"], boot=False)["groups"][0]
    sens = {(s["code"], s["h"]): s["n"] for s in rs["sensitivity"]}
    assert _contrast(res, "main")["n"] == rs["families"]["H1"]["n"] == N - 3          # E2, E6 and the WMH of 9 voxels are out; 10 is in
    assert _contrast(res, "core")["n"] == sens[("S4", "H1")]
    assert _contrast(res, "periventricular band")["n"] == sens[("S5 periventricular", "H1")] == N - 3
    assert _contrast(res, "deep band")["n"] == len(DEEP)                              # (the results stage gives no row below five)
    assert ("S5 deep", "H1") not in sens


def test_a_changed_roi_table_is_counted_as_a_mismatch(tmp_path, frozen):
    c = make_cohort(tmp_path, "relax")
    PB.session_stage(c["res"])
    assert PB.group_stage(c["res"], boot=False)["groups"][0]["mismatch"] == 0
    p = c["res"] / "_analysis" / RP.OUT_NAME
    rows = list(csv.DictReader(open(p, newline="")))
    rows[0]["NAWM_NDI"] = str(float(rows[0]["NAWM_NDI"]) + 1e-6)                   # planted fault: another voxel set or another map
    with open(p, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    assert PB.group_stage(c["res"], boot=False)["groups"][0]["mismatch"] == 1


def test_bootstrap_uses_the_plan_draws_and_seed_at_95_percent(cohorts, frozen, monkeypatch):
    seen = []
    orig = S.bootstrap_mean
    monkeypatch.setattr(S, "bootstrap_mean", lambda d, cl, level, **k: (seen.append((level, k.get("boot"), k.get("seed"))), orig(d, cl, level, boot=200))[1])
    PB.session_stage(cohorts["relax"]["res"])
    PB.group_stage(cohorts["relax"]["res"], boot=True)
    assert seen and all(x == (K.CI_OTHER, None, None) for x in seen)               # the defaults are BOOT and SEED of the plan
    assert len(seen) == 3 * len(PB.QUANTITIES)                                     # three contrasts with five or more; the deep band has none
    seen.clear()
    PB.group_stage(cohorts["relax"]["res"], boot=False)
    assert seen == []


# ------------------------------------------------------------------ the report: masking, no key or path, the stated status
def test_small_cells_are_masked_and_five_are_shown():
    vals = [dict(lRt=0.1 * i, lRin=0.0, lRen=0.2, delta=-0.5, lRt_pred=0.1, lk=0.0) for i in range(5)]
    four, five = PB.summarise(vals[:4], ["101", "102", "103", "104"], boot=False), PB.summarise(vals, ["101", "102", "103", "104", "105"], boot=False)
    assert four["q"] == {} and five["q"]["lRt"]["mean"] == pytest.approx(0.2)
    g = dict(label="G1", n_kept=30, te=71.0, tr_n=30, tr_median=3400.0, mismatch=0,
             contrasts=[dict(name="main", text="t", **four), dict(name="core", text="u", **five)])
    text = PB.render(dict(n_kept=30, table_status={"ok": 30}, groups=[g]))
    main_rows = [ln for ln in text.splitlines() if ln.startswith("| main |")]
    assert main_rows == ["| main | <5 | - | (fewer than 5 participants: not shown) | - | - |"]
    assert "| core | 5 | 5 | log R_t (tissue) | 0.2 |" in text
    two = dict(g, tr_n=4, tr_median=float("nan"))
    assert "median TR not shown" in PB.render(dict(n_kept=30, table_status={"ok": 3}, groups=[two]))
    assert "ok <5" in PB.render(dict(n_kept=30, table_status={"ok": 3}, groups=[two]))


def test_the_command_writes_a_checked_report_without_keys_or_paths(cohorts, frozen, capsys):
    c = cohorts["relax"]
    out = c["share"] / "posthoc_b0.md"
    PB.main([str(c["res"]), "--out", str(out)])
    text = out.read_text()
    keys = [d.name for d in C.session_dirs(c["res"])]
    assert not C.report_problems(text, keys) and "syn_" not in text and str(c["res"]) not in text
    assert "Post hoc (defined after the results stage), exploratory; not in the frozen plan" in text
    assert "median TR 3400 ms" in text and "median TE 71 ms" in text and "| deep band | <5 | - |" in text
    assert "minimum" not in text.lower() and "maximum" not in text.lower()
    assert "Participant ROIs whose voxel count or mean NDI differs from the ROI table of the results stage: 0." in text
    term = capsys.readouterr().out
    assert "syn_" not in term and "Post hoc b0 report written: groups 1" in term
    assert (c["res"] / "_analysis" / PB.OUT_NAME).exists() and not list(c["res"].glob("*.md"))
    # planted fault: a key in the report text is refused and nothing is written
    res = PB.group_stage(c["res"], boot=False)
    res["groups"][0]["label"] = keys[0]
    bad = c["share"] / "bad.md"
    with pytest.raises(SystemExit):
        PB.R.write(PB.render(res), bad, c["res"], keys=keys)
    assert not bad.exists()
    with pytest.raises(SystemExit):
        PB.main([str(c["res"]), "--out", str(c["res"] / "inside.md")])           # a group report may not go into the data zone
    assert not (c["res"] / "inside.md").exists()


def test_without_a_tr_in_the_sidecars_the_tr_is_not_shown(tmp_path, frozen):
    c = make_cohort(tmp_path, "relax", tr=None)
    PB.main([str(c["res"]), "--out", str(c["share"] / "p.md"), "--no-boot"])
    text = (c["share"] / "p.md").read_text()
    assert "median TR not shown" in text and "median TR 3400" not in text


# ------------------------------------------------------------------ refusals, resuming, the stop file, the command line
def test_it_refuses_without_the_freeze_or_the_qc_record_and_writes_nothing(tmp_path, unfrozen, monkeypatch):
    c = make_cohort(tmp_path, "relax")
    out = c["share"] / "p.md"
    for call in (lambda: PB.main([str(c["res"]), "--out", str(out)]), lambda: PB.session_stage(c["res"]), lambda: PB.group_stage(c["res"])):
        with pytest.raises(SystemExit):
            call()
    assert not (c["res"] / "_analysis" / PB.OUT_NAME).exists() and not out.exists()
    monkeypatch.setattr(C.PL, "plan_frozen", lambda: True)
    qc = c["res"] / "_analysis" / "QC_DONE.json"
    saved = qc.read_text()
    qc.unlink()
    with pytest.raises(SystemExit):
        PB.main([str(c["res"]), "--out", str(out)])
    assert not (c["res"] / "_analysis" / PB.OUT_NAME).exists() and not out.exists()
    qc.write_text(saved)                                                            # control: with the freeze and the record it runs
    PB.main([str(c["res"]), "--out", str(out), "--no-boot"])
    assert out.exists() and (c["res"] / "_analysis" / PB.OUT_NAME).exists()


def test_the_session_table_resumes_and_force_recomputes(tmp_path, frozen):
    c = make_cohort(tmp_path, "relax")
    first = PB.session_stage(c["res"])
    assert (first["computed"], first["skipped"], first["status"]) == (N, 0, {"ok": N})
    again = PB.session_stage(c["res"])
    assert (again["computed"], again["skipped"]) == (0, N)
    key = "syn_0000"
    before = next(r for r in PB.read_table(c["res"]) if r["key"] == key)["NAWM_b0"]
    img = nib.load(str(c["res"] / key / "b0.nii.gz"))
    _img(c["res"] / key / "b0.nii.gz", np.asarray(img.dataobj) * 2.0)
    PB.session_stage(c["res"])
    assert next(r for r in PB.read_table(c["res"]) if r["key"] == key)["NAWM_b0"] == before          # done rows are kept
    forced = PB.session_stage(c["res"], force=True)
    assert forced["computed"] == N
    assert float(next(r for r in PB.read_table(c["res"]) if r["key"] == key)["NAWM_b0"]) == pytest.approx(2 * float(before), rel=1e-6)
    rows = [r for r in PB.read_table(c["res"]) if r["key"] != "syn_0003"]                  # a lost row is computed again, only that one
    PB.write_table(c["res"], rows)
    part = PB.session_stage(c["res"])
    assert (part["computed"], part["skipped"]) == (1, N - 1)
    (c["res"] / "syn_0004" / "roi" / "roi_masks.json").write_text(json.dumps(dict(status="failed")))
    PB.session_stage(c["res"], force=True)
    assert PB.session_stage(c["res"])["computed"] == 1                             # a row that is not ok is tried again


def test_the_stop_file_stops_new_sessions_and_the_report(tmp_path, frozen, capsys):
    c = make_cohort(tmp_path, "relax")
    (c["res"] / "_analysis" / C.STOP_NAME).write_text("")
    out = c["share"] / "p.md"
    PB.main([str(c["res"]), "--out", str(out)])
    assert not out.exists() and "group stage did not run" in capsys.readouterr().out
    assert PB.read_table(c["res"]) == []
    (c["res"] / "_analysis" / C.STOP_NAME).unlink()
    PB.main([str(c["res"]), "--out", str(out), "--no-boot"])
    assert out.exists()


def test_the_analyze_command_line_runs_the_stage_and_forwards_force(cohorts, frozen, capsys):
    import importlib.util                                  # by path: another «analyze» module exists in the repository
    spec = importlib.util.spec_from_file_location("adni_analyze_cli_ph", HERE.parent / "decomp" / "adni" / "analyze.py")
    analyze = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(analyze)
    c = cohorts["gain"]
    out = c["share"] / "via_analyze.md"
    analyze.main(["posthoc-b0", str(c["res"]), "--out", str(out), "--no-boot", "--force"])
    term = capsys.readouterr().out
    assert out.exists() and "computed 24" in term and "syn_" not in term
    analyze.main(["posthoc-b0", str(c["res"]), "--out", str(out), "--no-boot"])
    assert "computed 0, kept from before 24" in capsys.readouterr().out
    with pytest.raises(SystemExit):
        analyze.main(["posthoc-b0", str(c["res"])])                                # --out is required


def test_selftest_of_posthoc_b0(capsys):
    PB.selftest()
    assert "selftest passed" in capsys.readouterr().out
