"""Field-map diagnostic of plan 19-6 (decomp/adni/fieldmap19.py; pipeline.py and orchestrate.py with --fieldmap), synthetic data and
stand-in tools only. The default paths (no new option) are compared with their output before this change; each new rule sits beside a
planted case that would break it."""
import importlib.util
import json
import os
import pathlib
import re
import stat
import sys

import pytest

np = pytest.importorskip("numpy")
nib = pytest.importorskip("nibabel")
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "decomp" / "adni"))
import adni_common as C  # noqa: E402
import adni_constants as K  # noqa: E402
import adni_fieldmap_synth as FS  # noqa: E402
import adni_report as R  # noqa: E402
import fieldmap19 as FM  # noqa: E402
import orchestrate as O  # noqa: E402
import pipeline as PL  # noqa: E402
import posthoc_checks as PC  # noqa: E402
import protocol_summary as P  # noqa: E402
import replication as RE  # noqa: E402

_sp = importlib.util.spec_from_file_location("t19", HERE / "test_adni_replication.py")
TR = importlib.util.module_from_spec(_sp)
_sp.loader.exec_module(TR)

# ------------------------------------------------------------------ the default plans, as the code gave them before plan 19-6
_F, _H = "F/bin/", str(PL.HERE / "amico_fit.py")
DEFAULT_WITH_REV = [
    ["b0_pair", [[_F + "fslroi", "main.nii.gz", "b0_main", "0", "1"], [_F + "fslroi", "rev.nii.gz", "b0_rev", "0", "1"],
                 [_F + "fslmerge", "-t", "b0s", "b0_main", "b0_rev"]]],
    ["topup", [[_F + "topup", "--imain=b0s", "--datain=acqparams.txt", "--config=F/etc/flirtsch/b02b0.cnf", "--out=topup_res",
                "--iout=hifi_b0", "--fout=field"]]],
    ["mask", [[_F + "fslmaths", "hifi_b0", "-Tmean", "hifi_b0_mean"], [_F + "bet", "hifi_b0_mean", "nodif_brain", "-m", "-f", "0.25"]]],
    ["eddy", [[_F + "eddy_cpu", "--imain=main.nii.gz", "--mask=nodif_brain_mask", "--acqp=acqparams.txt", "--index=index.txt",
               "--bvecs=main.bvec", "--bvals=main.bval", "--topup=topup_res", "--out=eddy_out", "--verbose", "--data_is_shelled",
               "--nthr=4"]]],
    ["bvecs", [["@clean_bvecs"]]],
    ["dtifit", [[_F + "dtifit", "-k", "eddy_out", "-o", "dti", "-m", "nodif_brain_mask", "-r", "bvecs_rot", "-b", "main.bval"]]],
    ["amico", [["py", "-I", "-B", _H, "eddy_out.nii.gz", "main.bval", "bvecs_rot", "nodif_brain_mask.nii.gz", ".", "4"]]]]
DEFAULT_NO_REV_CUDA = [
    ["b0_pair", [[_F + "fslroi", "main.nii.gz", "b0_main", "2", "1"]]],
    ["mask", [[_F + "fslmaths", "b0_main", "-Tmean", "b0_main_mean"], [_F + "bet", "b0_main_mean", "nodif_brain", "-m", "-f", "0.25"]]],
    ["eddy", [[_F + "eddy_cuda", "--imain=main.nii.gz", "--mask=nodif_brain_mask", "--acqp=acqparams.txt", "--index=index.txt",
               "--bvecs=main.bvec", "--bvals=main.bval", "--out=eddy_out", "--verbose", "--data_is_shelled"]]],
    ["bvecs", [["@clean_bvecs"]]],
    ["dtifit", [[_F + "dtifit", "-k", "eddy_out", "-o", "dti", "-m", "nodif_brain_mask", "-r", "bvecs_rot", "-b", "main.bval"]]],
    ["amico", [["py", "-I", "-B", _H, "eddy_out.nii.gz", "main.bval", "bvecs_rot", "nodif_brain_mask.nii.gz", ".", "8"]]]]


def _plain(steps):
    return [[s, c] for s, c in steps]


def test_default_plans_are_unchanged():
    assert _plain(PL.plan_commands("F", "eddy_cpu", 4, 0, 0, "py", 4)) == DEFAULT_WITH_REV
    assert _plain(PL.plan_commands("F", "eddy_cuda", 4, 2, None, "py", 8)) == DEFAULT_NO_REV_CUDA
    assert _plain(PL.plan_commands("F", "eddy_cuda", 4, 2, None, "py", 8, fieldmap=None)) == DEFAULT_NO_REV_CUDA


def test_fieldmap_plan_order_arguments_and_sign():
    steps = PL.plan_commands("F", "eddy_cpu", 4, 1, None, "py", 2, fieldmap=(2.46, 1))
    assert [s for s, _ in steps] == ["b0_pair", "mask", "fieldmap", "eddy", "bvecs", "b0c", "fmap_qc", "dtifit", "amico"]
    d = dict(steps)
    assert d["b0_pair"] == [[_F + "fslroi", "main.nii.gz", "b0_main", "1", "1"]]
    assert d["mask"] == [[_F + "fslmaths", "b0_main", "-Tmean", "b0_main_mean"],
                         [_F + "bet", "b0_main_mean", "nodif_brain", "-m", "-f", "0.25"]]
    fm = d["fieldmap"]
    assert fm[0] == [_F + "bet", "fmap_mag", "fmap_mag_brain", "-m", "-f", "0.5"]
    assert fm[1] == [_F + "fslmaths", "fmap_mag_brain_mask", "-ero", "fmap_mask_ero"]
    assert fm[2] == [_F + "fslmaths", "fmap_mag_brain", "-mas", "fmap_mask_ero", "fmap_mag_brain_ero"]
    assert fm[3] == [_F + "fsl_prepare_fieldmap", "SIEMENS", "fmap_phase", "fmap_mag_brain_ero", "fmap_rads", "2.46"]
    assert fm[4] == [_F + "fslmaths", "fmap_rads", "-div", "6.283185307179586", "-mul", "1", "fmap_hz"]
    assert fm[5] == [_F + "fslmaths", "fmap_hz"] + ["-dilM"] * 4 + ["fmap_hz_dil"] and PL.FMAP_DILATE == 4
    assert fm[6] == [_F + "flirt", "-in", "fmap_mag_brain", "-ref", "nodif_brain", "-dof", "6", "-cost", "normmi", "-omat", "fmap2b0.mat"]
    assert fm[7] == [_F + "flirt", "-in", "fmap_hz_dil", "-ref", "b0_main", "-applyxfm", "-init", "fmap2b0.mat", "-interp",
                     "trilinear", "-out", "fmap_hz_b0"]                    # onto the (padded) diffusion grid; no --field_mat for eddy
    eddy = d["eddy"][0]
    assert "--field=fmap_hz_b0" in eddy and not any(x.startswith(("--topup", "--field_mat")) for x in eddy)
    assert eddy == [_F + "eddy_cpu", "--imain=main.nii.gz", "--mask=nodif_brain_mask", "--acqp=acqparams.txt", "--index=index.txt",
                    "--bvecs=main.bvec", "--bvals=main.bval", "--field=fmap_hz_b0", "--out=eddy_out", "--verbose", "--data_is_shelled",
                    "--nthr=4"]                                    # the default eddy without a reverse series, plus --field
    assert d["b0c"] == [["@mean_b0"], [_F + "bet", "b0c_mean", "nodif_c", "-m", "-f", "0.25"]]
    assert d["fmap_qc"][0][:5] == [_F + "flirt", "-in", "fmap_mag_brain", "-ref", "b0_main_mean"]
    assert d["fmap_qc"][1][:5] == [_F + "flirt", "-in", "fmap_mag_brain", "-ref", "b0c_mean"] and d["fmap_qc"][2] == ["@fmap_qc"]
    assert all("normmi" in c and "6" in c for c in d["fmap_qc"][:2])
    assert d["dtifit"][0][d["dtifit"][0].index("-m") + 1] == "nodif_c_mask"
    assert "nodif_c_mask.nii.gz" in d["amico"][0] and "nodif_brain_mask.nii.gz" not in d["amico"][0]
    minus = dict(PL.plan_commands("F", "eddy_cuda", 4, 1, None, "py", 2, fieldmap=(2.46, -1)))
    assert minus["fieldmap"][4][-3:] == ["-mul", "-1", "fmap_hz"] and not any(x.startswith("--nthr") for x in minus["eddy"][0])


@pytest.mark.parametrize("bad", [dict(i_rev=0, fm=(2.46, 1)), dict(i_rev=None, fm=(2.46, 0)), dict(i_rev=None, fm=(2.46, 2)),
                                 dict(i_rev=None, fm=(0.0, 1)), dict(i_rev=None, fm=(-2.46, -1))])
def test_fieldmap_plan_refuses_bad_input(bad):
    with pytest.raises(ValueError):
        PL.plan_commands("F", "eddy_cpu", 4, 0, bad["i_rev"], "py", 2, fieldmap=bad["fm"])


def test_delta_te_from_sidecars():
    assert PL.fieldmap_delta_te(FS.phase_sidecar()) == 2.46
    assert PL.fieldmap_delta_te(dict(EchoTime1=4.92, EchoTime2=7.38)) == 2.46                     # ms already
    no_et = {k: v for k, v in FS.phase_sidecar().items() if k not in ("EchoTime1", "EchoTime2")}
    assert PL.fieldmap_delta_te(no_et, [FS.mag_sidecar(1), FS.mag_sidecar(2)]) == 2.46            # from the magnitude echoes
    assert PL.fieldmap_delta_te(no_et, [FS.mag_sidecar(1)]) is None                                # one echo only: incomplete
    assert PL.fieldmap_delta_te(dict(EchoTime1=0.00738, EchoTime2=0.00492)) is None                # not positive
    assert PL.echo_ms(0.071) == pytest.approx(71.0) and PL.echo_ms(None) is None


# ------------------------------------------------------------------ pipeline with stand-in tools
STUB = r'''
import os, sys, pathlib
import numpy as np, nibabel as nib
tool = pathlib.Path(sys.argv[0]).name
a = sys.argv[1:]
aff = np.eye(4)
g = np.indices((10, 10, 10)) - 4.5
vol = ((np.sqrt((g ** 2).sum(0)) < 3.6) * (1.0 + 0.1 * g[0])).astype(np.float32)
def save(name, data):
    name = name if name.endswith(".nii.gz") else name + ".nii.gz"
    nib.save(nib.Nifti1Image(np.asarray(data, np.float32), aff), name)
if os.environ.get("FAKE_FAIL") == tool:
    print("fake failure"); sys.exit(3)
open("calls.txt", "a").write(" ".join([tool] + a) + "\n")
if tool == "fslroi": save(a[1], vol)
elif tool == "fslmerge": save(a[1], np.stack([vol] * (len(a) - 2), -1))
elif tool == "topup":
    save("hifi_b0", np.stack([vol, vol], -1)); save("field", vol); save("topup_res_fieldcoef", vol)
    open("topup_res_movpar.txt", "w").write("0 0 0 0 0 0\n0 0 0 0 0 0\n")
elif tool == "fslmaths": save(a[-1], vol * (2.0 if "-Tmean" in a else 1.0))
elif tool == "bet": save(a[1], vol); save(a[1] + "_mask", vol > 0)
elif tool == "fsl_prepare_fieldmap": save(a[3], vol * 30.0)
elif tool == "flirt":
    if "-omat" in a: open(a[a.index("-omat") + 1], "w").write("1 0 0 0\n0 1 0 0\n0 0 1 0\n0 0 0 1\n")
    if "-out" in a: save(a[a.index("-out") + 1], vol)
elif tool.startswith("eddy"):
    out = [x.split("=", 1)[1] for x in a if x.startswith("--out=")][0]
    n = len(open("main.bval").read().split())
    save(out, np.stack([vol] * n, -1))
    rows = [r.split() for r in open("main.bvec").read().splitlines()]
    open(out + ".eddy_rotated_bvecs", "w").write("\n".join(" ".join(r) for r in rows) + "\n")
    open(out + ".eddy_movement_rms", "w").write("\n".join(["0.2 0.1"] * n) + "\n")
    open("eddy_args.txt", "w").write(" ".join(a))
elif tool == "dtifit": save("dti_FA", vol * 0.5); save("dti_MD", vol * 0.001)
elif tool == "python":
    out = pathlib.Path(a[-2])
    for m in ("NDI", "ODI", "FWF"): save(str(out / m), vol * (0.5 if m == "NDI" else 0.2))
'''
TOOLS = ("fslroi", "fslmerge", "topup", "fslmaths", "bet", "eddy_cpu", "eddy_cuda", "dtifit", "fsl_prepare_fieldmap", "flirt")


@pytest.fixture
def fsl(tmp_path):
    d = tmp_path / "fsl"
    (d / "bin").mkdir(parents=True)
    (d / "etc" / "flirtsch").mkdir(parents=True)
    script = d / "stub.py"
    script.write_text(f"#!{sys.executable}\n" + STUB)
    script.chmod(script.stat().st_mode | stat.S_IEXEC)
    for t in TOOLS:
        os.symlink(script, d / "bin" / t)
    os.symlink(script, d / "python")
    return d


def _session(root, fmap=True, rev=False, ready_dte=True, name="sess"):
    s = root / name
    s.mkdir()
    img = lambda p, shape: nib.save(nib.Nifti1Image(np.ones(shape, np.int16), np.eye(4)), str(p))  # noqa: E731
    img(s / "main.nii.gz", (10, 10, 10, 5))
    (s / "main.json").write_text(json.dumps(dict(PhaseEncodingDirection="j", TotalReadoutTime=0.06)))
    (s / "main.bval").write_text("0 500 1000 2000 5")
    (s / "main.bvec").write_text("\n".join(" ".join(["0.5"] * 5) for _ in range(3)))
    if rev:
        img(s / "rev.nii.gz", (10, 10, 10, 2))
        (s / "rev.json").write_text(json.dumps(dict(PhaseEncodingDirection="j-")))
        (s / "rev.bval").write_text("0 0")
    if fmap:
        img(s / "fmap_mag.nii.gz", (8, 8, 6))
        img(s / "fmap_phase.nii.gz", (8, 8, 6))
        (s / "fmap_mag.json").write_text(json.dumps(FS.mag_sidecar(1)))
        (s / "fmap_phase.json").write_text(json.dumps(FS.phase_sidecar()))
    (s / "READY").write_text(json.dumps(dict(has_rev=rev, has_fmap=fmap, fmap_dte_ms=2.46 if (fmap and ready_dte) else None)))
    return s


def _run(s, fsl, **kw):
    return PL.run_session(s, str(fsl), "eddy_cpu", 2, None, str(fsl / "python"), 2, **kw)


@pytest.mark.parametrize("sign", [1, -1])
def test_fieldmap_session_runs_with_stand_ins(tmp_path, fsl, sign):
    s = _session(tmp_path)
    res = _run(s, fsl, fieldmap=True, field_sign=sign)
    assert res["status"] == "done", res
    assert (res["fieldmap"], res["field_sign"], res["fieldmap_path"], res["has_rev"]) == (True, sign, True, False)
    assert {"fieldmap", "eddy", "b0c", "fmap_qc"} <= set(res["timing"])
    assert set(res["qc"]) >= {"nmi_mag_uncorr", "nmi_mag_corr", "field_abs_p95_hz"}
    assert np.isfinite(res["qc"]["nmi_mag_uncorr"]) and res["qc"]["field_abs_p95_hz"] > 0
    assert json.loads((s / "out" / "qc.json").read_text())["nmi_mag_corr"] == res["qc"]["nmi_mag_corr"]
    args = (s / "work" / "eddy_args.txt").read_text()
    assert "--field=fmap_hz_b0" in args and "--topup" not in args
    calls = (s / "work" / "calls.txt").read_text()
    assert "fsl_prepare_fieldmap SIEMENS fmap_phase fmap_mag_brain_ero fmap_rads 2.46" in calls
    assert f"-mul {sign} fmap_hz" in calls
    # the kept b0 is the corrected mean b0 (the stand-in fslmaths -Tmean doubles: the uncorrected mean b0 would be twice as bright)
    b0 = np.asarray(nib.load(str(s / "out" / "b0.nii.gz")).dataobj)
    unc = np.asarray(nib.load(str(s / "work" / "b0_main_mean.nii.gz")).dataobj)
    assert np.allclose(b0, np.asarray(nib.load(str(s / "work" / "b0c_mean.nii.gz")).dataobj)) and not np.allclose(b0, unc)
    assert (s / "out" / "fmap_mag.json").exists() and (s / "out" / "fmap_phase.json").exists()
    assert not PL.validate(s / "out")


def test_mean_b0_averages_only_b0_volumes(tmp_path):
    w = tmp_path
    (w / "main.bval").write_text("5 1000 0 2000")
    data = np.stack([np.full((3, 3, 3), v, np.float32) for v in (2.0, 9.0, 4.0, 7.0)], -1)
    nib.save(nib.Nifti1Image(data, np.eye(4)), str(w / "eddy_out.nii.gz"))
    assert PL.mean_b0(w) == 2
    assert np.allclose(np.asarray(nib.load(str(w / "b0c_mean.nii.gz")).dataobj), 3.0)       # (2 + 4) / 2, not the b1000 or b2000


def test_without_a_field_map_the_session_fails_and_is_not_processed_uncorrected(tmp_path, fsl):
    s = _session(tmp_path, fmap=False)
    res = _run(s, fsl, fieldmap=True, field_sign=1)
    assert res["status"] == "failed" and res["step"] == "fieldmap_missing" and res["fieldmap"] is True
    assert not (s / "work" / "calls.txt").exists() and not (s / "out").exists()


def test_reverse_series_keeps_topup_under_fieldmap(tmp_path, fsl):
    s = _session(tmp_path, rev=True)
    res = _run(s, fsl, fieldmap=True, field_sign=-1)
    assert res["status"] == "done" and res["has_rev"] and res["fieldmap_path"] is False
    assert "--topup=topup_res" in (s / "work" / "eddy_args.txt").read_text()
    assert "fsl_prepare_fieldmap" not in (s / "work" / "calls.txt").read_text() and "nmi_mag_corr" not in res["qc"]


def test_delta_te_falls_back_to_the_phase_sidecar(tmp_path, fsl):
    s = _session(tmp_path, ready_dte=False)
    res = _run(s, fsl, fieldmap=True, field_sign=1)
    assert res["status"] == "done" and "fmap_rads 2.46" in (s / "work" / "calls.txt").read_text()
    s2 = _session(tmp_path, ready_dte=False, name="s2")
    (s2 / "fmap_phase.json").write_text(json.dumps(dict(ImageType=["ORIGINAL", "PRIMARY", "P", "ND"])))   # no echo times
    assert _run(s2, fsl, fieldmap=True, field_sign=1)["step"] == "fieldmap_missing"


def test_field_sign_is_required(tmp_path, fsl):
    for bad in (None, 0, 2, "+1"):
        with pytest.raises(ValueError):
            _run(_session(tmp_path, name=f"s{bad}"), fsl, fieldmap=True, field_sign=bad)


def test_default_session_result_has_no_new_keys(tmp_path, fsl):
    s = _session(tmp_path)                                         # field-map files present, but no option: ignored
    res = _run(s, fsl)
    assert res["status"] == "done" and not ({"fieldmap", "field_sign", "fieldmap_path"} & set(res))
    assert set(res["qc"]) == {"mask_voxels", "wm_voxels", "wm_median_NDI", "wm_median_ODI", "wm_median_FWF", "motion_abs_mean",
                              "motion_rel_mean"}
    assert "fsl_prepare_fieldmap" not in (s / "work" / "calls.txt").read_text()
    assert not (s / "out" / "fmap_mag.json").exists()
    assert np.allclose(np.asarray(nib.load(str(s / "out" / "b0.nii.gz")).dataobj),
                       np.asarray(nib.load(str(s / "work" / "b0_main_mean.nii.gz")).dataobj))


# ------------------------------------------------------------------ prepare: field-map roles from dcm2niix-shaped sidecars
DTI = dict(Manufacturer="Siemens", ManufacturersModelName="Prisma_fit", SoftwareVersions="syngo MR E11", EchoTime=0.071,
           SeriesDescription="Axial MB DTI", ProtocolName="Axial MB DTI", PhaseEncodingDirection="j", TotalReadoutTime=0.06,
           ImageType=["ORIGINAL", "PRIMARY", "DIFFUSION", "NONE", "ND", "NORM"], SeriesNumber=8)
BV = [0] * 2 + [500] * 2 + [1000] * 3 + [2000] * 3


def _scan(root, sid, series, tm, img, stem, sc, bvals=None, day="2019-05-14"):
    d = root / "ADNI" / sid / series.replace(" ", "_") / f"{day}_{tm}" / img
    d.mkdir(parents=True)
    (d / f"{stem}.json").write_text(json.dumps(sc))
    shape = (6, 6, 5) + ((len(bvals),) if bvals else ())
    nib.save(nib.Nifti1Image(np.ones(shape, np.int16), np.eye(4)), str(d / f"{stem}.nii.gz"))
    if bvals:
        (d / f"{stem}.bval").write_text(" ".join(map(str, bvals)))
        (d / f"{stem}.bvec").write_text("\n".join(" ".join(["0.5"] * len(bvals)) for _ in range(3)))
    return d


def _fmap(root, sid, img, mag_sn=5, ph_sn=6, phase=True, with_e2=True, phase_json=None, day="2019-05-14"):
    base = root / "ADNI" / sid / "Field_Mapping"
    return FS.dcm2niix_fieldmap(base / f"{day}_10_20_00.0" / f"I{img}1", (base / f"{day}_10_20_30.0" / f"I{img}2") if phase else None,
                                mag_sn, ph_sn, with_e2=with_e2, phase_json=phase_json)


def make_adni3_tree(root):
    """ADNI3 Advanced Prisma: «Axial MB DTI» without a reverse series, MPRAGE, FLAIR and a «Field Mapping» series pair
    (magnitude e1 · e2, then the phase difference with the next series number), in the variants named per participant."""
    plans = {"941_S_3001": "complete", "941_S_3002": "magnitude only", "941_S_3003": "no field map", "941_S_3004": "two sets",
             "941_S_3005": "echo times from magnitudes", "941_S_3006": "no echo times", "941_S_3007": "two sets, later dti",
             "941_S_3008": "no series numbers"}
    for i, (sid, kind) in enumerate(plans.items()):
        dti = dict(DTI, SeriesNumber=11 if kind == "two sets, later dti" else 8)
        if kind == "no series numbers":
            dti.pop("SeriesNumber")
        _scan(root, sid, "Axial MB DTI", "10_10_00.0", f"I{i}0", f"Axial_MB_DTI_{dti.get('SeriesNumber', 0)}", dti, BV)
        _scan(root, sid, "Accelerated Sagittal MPRAGE", "10_00_00.0", f"I{i}1", "MPRAGE_2",
              dict(DTI, SeriesDescription="Accelerated Sagittal MPRAGE", EchoTime=0.003, SeriesNumber=2))
        _scan(root, sid, "Sagittal 3D FLAIR", "10_30_00.0", f"I{i}2", "FLAIR_3",
              dict(DTI, SeriesDescription="Sagittal 3D FLAIR", EchoTime=0.39, SeriesNumber=3))
        no_et = {k: v for k, v in FS.phase_sidecar().items() if k not in ("EchoTime1", "EchoTime2")}
        if kind in ("complete", "no series numbers"):
            f = _fmap(root, sid, f"9{i}")
            if kind == "no series numbers":
                for p in f.values():
                    sc = json.loads(p.read_text())
                    sc.pop("SeriesNumber")
                    p.write_text(json.dumps(sc))
        elif kind == "magnitude only":
            _fmap(root, sid, f"9{i}", phase=False)
        elif kind in ("two sets", "two sets, later dti"):
            _fmap(root, sid, f"9{i}", 5, 6)
            base = root / "ADNI" / sid / "Field_Mapping"
            FS.dcm2niix_fieldmap(base / "2019-05-14_10_40_00.0" / f"I8{i}1", base / "2019-05-14_10_40_30.0" / f"I8{i}2", 12, 13)
        elif kind == "echo times from magnitudes":
            _fmap(root, sid, f"9{i}", phase_json=no_et)
        elif kind == "no echo times":
            _fmap(root, sid, f"9{i}", with_e2=False, phase_json=no_et)
    return plans


def _keys_by_kind(root, plans):
    scans, _, _ = P.scan_tree(str(root / "images" / "batch_001" / "ADNI"))
    chosen, _ = P.select_participants(scans)
    return {plans[s["_subject"]]: O.session_key(s) for s in chosen}


@pytest.fixture
def adni3(tmp_path):
    root, raw = tmp_path / "zone", tmp_path / "raw"
    O.init(root)
    raw.mkdir()
    plans = make_adni3_tree(raw)
    O.adopt(root, 1, raw / "ADNI")
    return root, plans


def _klist(root, plans, role="pilot", kinds=None, name=None):
    """A key list beside the root: «pilot» (with the expected sign, as fieldmap19.py pilot writes it) or «main» (a sample list)."""
    keys = _keys_by_kind(root, plans)
    pick = sorted(keys[k] for k in (kinds or keys))
    f = root.parent / "lists" / (name or f"{role}.json")
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(dict(keys=pick, n=len(pick), seed=K.SEED, expected_sign=1) if role == "pilot"
                            else dict(keys=pick, n_sample=len(pick))))
    return f


def test_prepare_places_the_field_map_by_its_sidecars(adni3):
    root, plans = adni3
    lst = _klist(root, plans)
    c = O.prepare(root, 1, target="all", convert=False, fieldmap=True, keys_from=lst)
    assert (c["staged"], c["with_reverse_pe"], c["with_fieldmap"], c["fieldmap_incomplete"], c["not_in_sample"]) == (8, 0, 5, 2, 0)
    mark = json.loads((root / "manifests" / O.FMAP_MARK).read_text())
    assert mark == dict(keys=dict(list=str(lst.resolve()), role="pilot", n=8))
    keys = _keys_by_kind(root, plans)
    sd = lambda kind: root / "sessions" / "batch_001" / keys[kind]  # noqa: E731
    rd = lambda kind: json.loads((sd(kind) / "READY").read_text())  # noqa: E731
    for kind in ("complete", "two sets", "echo times from magnitudes", "two sets, later dti", "no series numbers"):
        r = rd(kind)
        assert r["has_fmap"] is True and r["fmap_dte_ms"] == 2.46, kind
        mag, ph = (json.loads((sd(kind) / f"fmap_{x}.json").read_text()) for x in ("mag", "phase"))
        assert mag["EchoNumber"] == 1 and "M" in mag["ImageType"] and "P" in ph["ImageType"], kind
        assert (sd(kind) / "fmap_mag.nii.gz").exists() and (sd(kind) / "fmap_phase.nii.gz").exists()
    for kind in ("magnitude only", "no echo times", "no field map"):
        assert rd(kind)["has_fmap"] is False and rd(kind)["fmap_dte_ms"] is None and not (sd(kind) / "fmap_mag.nii.gz").exists()
    # two sets: the phase difference nearest the main series (by series number) and the magnitude series just before it
    for kind, (m_sn, p_sn) in (("two sets", (5, 6)), ("two sets, later dti", (12, 13))):
        assert json.loads((sd(kind) / "fmap_mag.json").read_text())["SeriesNumber"] == m_sn
        assert json.loads((sd(kind) / "fmap_phase.json").read_text())["SeriesNumber"] == p_sn


def test_default_prepare_is_unchanged_on_the_same_tree(adni3):
    root, plans = adni3
    c = O.prepare(root, 1, target="all", convert=False)
    assert list(c) == ["converted", "conversion_failed", "entered", "target", "staged", "with_reverse_pe", "without_t1",
                       "without_flair", "in_earlier_batch"]
    for s in O._sessions(root, 1):
        assert list(json.loads((s / "READY").read_text())) == ["has_rev", "rev_polarity", "has_t1", "has_flair", "te", "batch"]
        assert not list(s.glob("fmap_*"))


def test_only_keys_stages_the_listed_sessions(adni3, tmp_path):
    root, plans = adni3
    keys = _keys_by_kind(root, plans)
    lst = tmp_path / "keys.json"
    lst.write_text(json.dumps(dict(keys=[keys["complete"], keys["two sets"], "0" * 12])))   # one key not in this batch
    c = O.prepare(root, 1, target="all", convert=False, fieldmap=True, keys_from=lst)
    assert (c["staged"], c["not_in_sample"], c["with_fieldmap"]) == (2, 6, 2)
    assert sorted(s.name for s in O._sessions(root, 1)) == sorted([keys["complete"], keys["two sets"]])
    assert set(json.loads((root / "manifests" / "keymap.json").read_text())) == {keys["complete"], keys["two sets"]}
    assert "with_fieldmap" not in O.prepare(root, 1, target="all", convert=False, only_keys={keys["complete"]})


def test_read_keys_accepts_a_list_or_an_object_and_refuses_empty(tmp_path):
    f = tmp_path / "k.json"
    f.write_text(json.dumps(["a1", "b2"]))
    assert O.read_keys(f) == {"a1", "b2"}
    f.write_text(json.dumps(dict(keys=["a1"], n=1)))
    assert O.read_keys(f) == {"a1"}
    for bad in ("[]", "{}", '{"keys": []}', "not json", '[1, 2]'):
        f.write_text(bad)
        with pytest.raises(SystemExit, match="nothing was prepared"):
            O.read_keys(f)


@pytest.mark.parametrize("it,expected", [(["ORIGINAL", "PRIMARY", "P", "ND"], True), (["ORIGINAL", "PRIMARY", "M", "ND", "NORM"], False),
                                         (["ORIGINAL", "PRIMARY", "PHASE"], True), ("ORIGINAL\\PRIMARY\\P\\ND", True),
                                         ("ORIGINAL\\PRIMARY\\M\\ND", False), (["DERIVED", "PRIMARY"], False)])
def test_phase_is_told_by_image_type_items_not_letters(it, expected):
    assert O.is_phase(dict(ImageType=it)) is expected                               # «PRIMARY» holds a P but is no phase item
    assert O.is_phase(dict(EchoTime1=0.00492, EchoTime2=0.00738)) is True           # no ImageType: the phase-difference echo times
    assert O.is_phase(dict(EchoTime=0.00492, EchoNumber=1)) is False


# ------------------------------------------------------------------ process: the sign is required and fixed per root
def _runner(record, qc=None, path=True):
    def run(sd, fsldir, eddy, nthr, gpu, py, th, **kw):
        record.append(kw)
        (sd / "out").mkdir()
        q = dict(motion_abs_mean=0.3, motion_rel_mean=0.2)
        if kw.get("fieldmap") and path:
            q.update(qc or dict(nmi_mag_uncorr=1.18, nmi_mag_corr=1.19, field_abs_p95_hz=30.0))
        res = dict(status="done", timing=dict(eddy=10.0, total=20.0), disk_peak=1e8, has_rev=False, eddy=eddy, qc=q,
                   gpu_mem_peak_mib=None)
        if kw.get("fieldmap"):
            res.update(fieldmap=True, field_sign=kw["field_sign"], fieldmap_path=path)
        return res
    return run


def test_process_needs_the_sign_and_keeps_one_sign_per_root(adni3):
    root, plans = adni3
    lst = _klist(root, plans)
    O.prepare(root, 1, target="all", convert=False, fieldmap=True, keys_from=lst)
    rec = []
    with pytest.raises(SystemExit, match="needs --field-sign"):
        O.process(root, 1, "F", runner=_runner(rec), fieldmap=True)
    with pytest.raises(SystemExit, match="only with --fieldmap"):
        O.process(root, 1, "F", runner=_runner(rec), field_sign=1)
    assert rec == [] and "field_sign" not in json.loads((root / "manifests" / O.FMAP_MARK).read_text())
    c = O.process(root, 1, "F", runner=_runner(rec), workers=1, fieldmap=True, field_sign=-1)
    assert c["done"] == 8 and all(k == dict(fieldmap=True, field_sign=-1) for k in rec)
    assert json.loads((root / "manifests" / O.FMAP_MARK).read_text()) == dict(
        keys=dict(list=str(lst.resolve()), role="pilot", n=8), field_sign=-1, eddy="eddy_cpu", fsl_version="unknown")
    with pytest.raises(SystemExit, match="other field sign"):
        O.process(root, 1, "F", runner=_runner(rec), fieldmap=True, field_sign=1)
    with pytest.raises(SystemExit, match="another eddy or FSL version"):
        O.process(root, 1, "F", eddy="eddy_cuda", runner=_runner(rec), fieldmap=True, field_sign=-1)
    with pytest.raises(SystemExit, match="prepared or processed with --fieldmap"):
        O.process(root, 1, "F", runner=_runner(rec))
    sj = json.loads(next((root / "results").iterdir()).joinpath("session.json").read_text())
    assert sj["field_sign"] == -1 and sj["fieldmap_path"] is True


def test_default_process_passes_no_new_argument(adni3):
    root, _ = adni3
    O.prepare(root, 1, target="all", convert=False)
    seen = []

    def seven(sd, fsldir, eddy, nthr, gpu, py, th):                # the runner signature before plan 19-6
        seen.append(1)
        (sd / "out").mkdir()
        return dict(status="done", timing=dict(total=1.0), disk_peak=1, has_rev=False, eddy=eddy, qc={})
    assert O.process(root, 1, "F", runner=seven)["done"] == 8 and len(seen) == 8
    assert not (root / "manifests" / O.FMAP_MARK).exists()
    assert "Field-map" not in O.batch_summary(root, 1)


def test_command_line_checks_the_sign_before_anything_runs(adni3, capsys):
    root, plans = adni3
    for argv, msg in ((["process", "--fieldmap"], "needs --field-sign"), (["process", "--field-sign", "-1"], "only with --fieldmap"),
                      (["run", "--fieldmap", "--share", "S", "--batches", "1"], "needs --field-sign")):
        with pytest.raises(SystemExit, match=msg):
            O.main(argv + ["--root", str(root), "--batch", "1", "--fsldir", "F"])
    assert not (root / "manifests" / O.FMAP_MARK).exists()
    with pytest.raises(SystemExit):
        O.main(["process", "--root", str(root), "--batch", "1", "--fieldmap", "--field-sign", "3"])
    with pytest.raises(SystemExit, match="needs --only-keys"):
        O.main(["prepare", "--root", str(root), "--batch", "1", "--target", "all", "--no-convert", "--fieldmap"])
    with pytest.raises(SystemExit, match="needs --only-keys"):
        O.prepare(root, 1, target="all", convert=False, fieldmap=True)
    assert not (root / "manifests" / O.FMAP_MARK).exists()
    O.main(["prepare", "--root", str(root), "--batch", "1", "--target", "all", "--no-convert", "--fieldmap", "--only-keys",
            str(_klist(root, plans))])
    out = capsys.readouterr().out
    assert out.strip().endswith("with_fieldmap 5; fieldmap_incomplete 2") and not re.search(r"\d{3}_S_\d{4}|[0-9a-f]{12}", out)


def test_batch_summary_counts_closer_sessions_with_masking(adni3, tmp_path):
    root, plans = adni3
    O.prepare(root, 1, target="all", convert=False, fieldmap=True, keys_from=_klist(root, plans))
    vals = iter([dict(nmi_mag_uncorr=1.18, nmi_mag_corr=1.19 if i % 4 else 1.17, field_abs_p95_hz=20.0 + i) for i in range(8)])
    rec = []

    def runner(sd, *a, **kw):
        return _runner(rec, qc=next(vals))(sd, *a, **kw)
    O.process(root, 1, "F", runner=runner, workers=1, fieldmap=True, field_sign=1)
    rep = O.batch_summary(root, 1)
    assert ("Field-map correction (plan 19-6), field sign +1: sessions by correction method: topup 0, field map 8; sessions on "
            "the field-map path with both NMI values 8; corrected mean b0 closer to the field-map magnitude than the uncorrected "
            "one (NMI): 6 of 8.") in rep
    assert "| nmi_mag_uncorr | 1.18 [1.18, 1.18] |" in rep and "| nmi_mag_corr |" in rep and "| field_abs_p95_hz |" in rep
    assert P.output_problems(rep) == [] and not C.report_problems(rep, [s.name for s in O._sessions(root, 1)])
    small = O.batch_summary(root, 1, k_cell=9)
    assert "topup 0, field map <9; sessions on the field-map path with both NMI values <9; corrected" in small
    assert "uncorrected one (NMI): <9 of <9." in small
    assert "| nmi_mag_corr |" not in small


def _edit_fmap(root, sid, pattern, **kv):
    for f in (root / "images" / "batch_001" / "ADNI" / sid / "Field_Mapping").rglob(pattern):
        sc = json.loads(f.read_text())
        sc.update(kv)
        f.write_text(json.dumps(sc))


@pytest.mark.parametrize("edit,why", [
    (("941_S_3001", "*_ph.json", dict(EchoTime2=0.0075)), "echo times 1"),                 # TE2 7.50 ms
    (("941_S_3001", "*_ph.json", dict(EchoTime1=0.00495)), "echo times 1"),                # TE1 4.95 ms
    (("941_S_3005", "*_e2.json", dict(EchoTime=0.0074)), "echo times 1"),                  # from the magnitudes: 7.40 ms
    (("941_S_3004", "*_e1.json", dict(Manufacturer="GE")), "manufacturer 1"),
    (("941_S_3001", "*_ph.json", dict(Manufacturer=None)), "manufacturer 1"),
])
def test_prepare_stops_when_a_field_map_of_the_list_differs_from_the_protocol(adni3, edit, why):
    root, plans = adni3
    _edit_fmap(root, *edit[:2], **edit[2])
    with pytest.raises(SystemExit, match="differ from the protocol") as e:
        O.prepare(root, 1, target="all", convert=False, fieldmap=True, keys_from=_klist(root, plans))
    assert why in str(e.value) and not re.search(r"\d{3}_S_\d{4}|[0-9a-f]{12}", str(e.value))
    assert not O._sessions(root, 1) and not (root / "manifests" / "keymap.json").exists()        # nothing staged


def test_echo_times_within_the_tolerance_and_sessions_outside_the_list_do_not_stop(adni3):
    root, plans = adni3
    _edit_fmap(root, "941_S_3001", "*_ph.json", EchoTime1=0.004925, EchoTime2=0.007375)    # 0.005 ms off
    _edit_fmap(root, "941_S_3004", "*_e1.json", Manufacturer="GE")                          # not in the list
    lst = _klist(root, plans, kinds=["complete", "two sets, later dti"])
    c = O.prepare(root, 1, target="all", convert=False, fieldmap=True, keys_from=lst)
    assert (c["staged"], c["with_fieldmap"], c["not_in_sample"]) == (2, 2, 6)
    assert O.FMAP_TE_MS == (4.92, 7.38) and O.FMAP_TE_TOL_MS == 0.01


def test_equal_distance_takes_the_field_map_acquired_before_the_dwi(tmp_path):
    root, raw = tmp_path / "zone", tmp_path / "raw"
    O.init(root)
    sid = "941_S_3101"
    _scan(raw, sid, "Axial MB DTI", "10_10_00.0", "I10", "Axial_MB_DTI_8", DTI, BV)
    _scan(raw, sid, "Sagittal 3D FLAIR", "10_30_00.0", "I12", "FLAIR_3",
          dict(DTI, SeriesDescription="Sagittal 3D FLAIR", EchoTime=0.39, SeriesNumber=3))
    _fmap(raw, sid, "91", 5, 6)                                                        # phase 6: two before the DWI (8)
    base = raw / "ADNI" / sid / "Field_Mapping"
    FS.dcm2niix_fieldmap(base / "2019-05-14_10_40_00.0" / "I811", base / "2019-05-14_10_40_30.0" / "I812", 9, 10)  # two after
    O.adopt(root, 1, raw / "ADNI")
    scans, _, _ = P.scan_tree(str(root / "images" / "batch_001" / "ADNI"))
    (main,), _ = P.select_participants(scans)
    lst = tmp_path / "pilot.json"
    lst.write_text(json.dumps(dict(keys=[O.session_key(main)], expected_sign=1)))
    O.prepare(root, 1, target="all", convert=False, fieldmap=True, keys_from=lst)
    sd = root / "sessions" / "batch_001" / O.session_key(main)
    assert json.loads((sd / "fmap_phase.json").read_text())["SeriesNumber"] == 6
    assert json.loads((sd / "fmap_mag.json").read_text())["SeriesNumber"] == 5
    mag, ph, dte, st, info = O.fieldmap_roles(main, scans)
    assert st == "ok" and info["te"] == pytest.approx((4.92, 7.38)) and info["manufacturers"] == ["siemens"]


def _sign_record(lst, **kv):
    rec = dict(field_sign=1, expected_sign=1, eddy="eddy_cpu", fsl_version="unknown", pilot_n=3, rule="sign +1 fixed")
    rec.update(kv)
    (lst.parent / PL.FMAP_SIGN_RECORD).write_text(json.dumps(rec))


def test_the_main_run_takes_the_sign_eddy_and_fsl_of_the_pilot(adni3, tmp_path):
    root, plans = adni3
    lst = _klist(root, plans, role="main", name="fmap19_sample.json")
    O.prepare(root, 1, target="all", convert=False, fieldmap=True, keys_from=lst)
    assert json.loads((root / "manifests" / O.FMAP_MARK).read_text())["keys"]["role"] == "main"
    rec = []
    with pytest.raises(SystemExit, match="needs the sign the pilot fixed"):
        O.process(root, 1, "F", runner=_runner(rec), fieldmap=True, field_sign=1)
    _sign_record(lst, field_sign=-1)
    with pytest.raises(SystemExit, match="differs from the one the pilot fixed"):
        O.process(root, 1, "F", runner=_runner(rec), fieldmap=True, field_sign=1)
    _sign_record(lst, eddy="eddy_cuda")
    with pytest.raises(SystemExit, match="eddy and FSL version of the pilot"):
        O.process(root, 1, "F", runner=_runner(rec), fieldmap=True, field_sign=1)
    fsl = tmp_path / "fsl"
    (fsl / "etc").mkdir(parents=True)
    (fsl / "etc" / "fslversion").write_text("6.0.7.22:abcdef\n")
    _sign_record(lst, fsl_version="6.0.7.23")
    with pytest.raises(SystemExit, match="eddy and FSL version of the pilot"):
        O.process(root, 1, str(fsl), runner=_runner(rec), fieldmap=True, field_sign=1)
    assert rec == []
    (fsl / "etc" / "fslversion").write_text("6.0.7.23:abcdef\n")
    assert O.process(root, 1, str(fsl), runner=_runner(rec), workers=1, fieldmap=True, field_sign=1)["done"] == 8
    m = json.loads((root / "manifests" / O.FMAP_MARK).read_text())
    assert (m["field_sign"], m["eddy"], m["fsl_version"]) == (1, "eddy_cpu", "6.0.7.23")
    with pytest.raises(SystemExit, match="another key list"):                       # one key list per root
        O.prepare(root, 1, target="all", convert=False, fieldmap=True, keys_from=_klist(root, plans, name="other.json"))


def test_batch_summary_gives_n_by_correction_method(adni3):
    root, plans = adni3
    O.prepare(root, 1, target="all", convert=False, fieldmap=True, keys_from=_klist(root, plans))
    n = iter(range(8))
    rec = []

    def runner(sd, *a, **kw):                                      # five on the field-map path, three with a reverse series
        i = next(n)
        res = _runner(rec, path=i < 5)(sd, *a, **kw)
        res["has_rev"] = i >= 5
        return res
    O.process(root, 1, "F", runner=runner, workers=1, fieldmap=True, field_sign=1)
    rep = O.batch_summary(root, 1, k_cell=3)
    assert "sessions by correction method: topup 3, field map 5; sessions on the field-map path with both NMI values 5;" in rep
    c = FM.signcheck(root)
    assert c["by_method"] == {"topup": 3, "field map": 5, "no correction": 0} and c["fieldmap_path"] == 5


# ------------------------------------------------------------------ fieldmap19: sample, pilot, signcheck, branch
@pytest.fixture
def frozen(monkeypatch):
    monkeypatch.setattr(C.PL, "plan_frozen", lambda: True)


def _loss(tmp_path, monkeypatch):
    c = TR.cohort(tmp_path, monkeypatch, lambda kind, i, nu: dict(nu=0.3 * nu))
    ss = sorted(d for d in c["res"].iterdir() if d.is_dir() and not d.name.startswith("_"))
    TR._sc(ss[4], EchoTime=0.091)                                   # left out by the protocol filter
    TR._sc(ss[12], ManufacturersModelName="Prisma_fit")             # the second scanner model
    for i, d in enumerate(ss):                                      # phase encoding of the diffusion sidecars (P>>A or A>>P)
        TR._sc(d, PhaseEncodingDirection="j" if i % 3 else "j-")
    PC.session_stage(c["res"])
    return c


def test_sample_is_the_replication_sample(tmp_path, monkeypatch, frozen, capsys):
    monkeypatch.setattr(RE, "N_CORE", 10)
    monkeypatch.setattr(RE, "N_DEEP", 3)
    monkeypatch.setattr(K, "BOOT", 300)
    c = _loss(tmp_path, monkeypatch)
    seen, orig = [], RE.protocol_ok

    def spy(sess):
        r = orig(sess)
        if r[0]:
            seen.append(pathlib.Path(sess).name)
        return r
    monkeypatch.setattr(RE, "protocol_ok", spy)
    rep = RE.analyse(c["res"], boot=True)
    rep_keys = sorted(seen)
    seen.clear()
    s = FM.sample(c["res"])
    assert s["keys"] == rep_keys and s["n_sample"] == rep["n_sample"] and s["n_kept"] == rep["n_kept"]
    assert s["models"] == dict(sorted(rep["models"].items())) == {"prisma": s["n_sample"] - 1, "prisma fit": 1}
    assert s["filtered"] == rep["filtered"] == {"echo time": 1}
    # E2 waived: a session without a reverse series is in the sample (as in the replication)
    no_rev = [d.name for d in C.session_dirs(c["res"]) if not (C.read_json(d / "ready.json") or {}).get("has_rev", True)]
    assert no_rev and set(no_rev) <= set(s["keys"])
    out = c["res"] / "_analysis" / FM.SAMPLE_NAME
    FM.main(["sample", str(c["res"]), "--out", str(out)])
    printed = capsys.readouterr().out
    assert printed.startswith(f"sample {s['n_sample']} (prisma {s['n_sample'] - 1}; prisma fit 1)")
    assert not any(k in printed for k in s["keys"]) and str(tmp_path) not in printed
    assert json.loads(out.read_text())["keys"] == s["keys"]
    with pytest.raises(SystemExit):                                  # a participant-level list never leaves the results folder
        FM.main(["sample", str(c["res"]), "--out", str(c["share"] / "sample.json")])
    # pilot: three keys, sorted and seeded; written beside the sample list
    assert set(s["pe"].values()) == {"j", "j-"}
    FM.main(["pilot", str(out)])
    pk = json.loads((out.parent / FM.PILOT_NAME).read_text())
    assert pk["keys"] == FM.pilot(s["keys"]) and len(pk["keys"]) == 3 and set(pk["keys"]) <= set(s["keys"])
    assert pk["expected_sign"] == 1 and sum(pk["pe"].values()) == 3 and set(pk["pe"]) <= {"j", "j-"}
    printed = capsys.readouterr().out
    assert printed.startswith("pilot 3 ") and "expected field sign +1 (plan 19-6)" in printed


def test_the_expected_sign_comes_from_the_acqparams_convention():
    assert {PL.expected_field_sign(pe) for pe in PL.PE_VEC} == {1}       # polarity is carried by the acqparams vector
    assert PL.acqparams("j", None, 0.05).startswith("0 1 0") and PL.acqparams("j-", None, 0.05).startswith("0 -1 0")
    with pytest.raises(ValueError):
        PL.expected_field_sign("unknown")
    assert FM.expected_sign(["j", "j-", "j"]) == 1
    with pytest.raises(SystemExit, match="no known phase-encoding"):
        FM.expected_sign(["j", "unknown", "j"])


def test_sample_waits_for_the_qc_record_and_the_frozen_plan(tmp_path, monkeypatch):
    c = TR.cohort(tmp_path, monkeypatch, lambda kind, i, nu: dict(nu=0.3 * nu))
    with pytest.raises(SystemExit, match="posthoc-checks session"):
        FM.sample(c["res"])
    PC.session_stage(c["res"])
    with monkeypatch.context() as m:                                # a folder that is not the synthetic dry run
        m.setattr(C, "is_synthetic_root", lambda results=None: False)
        m.setattr(C.PL, "plan_frozen", lambda: False)
        with pytest.raises(SystemExit, match="frozen analysis plan"):
            FM.sample(c["res"])
    assert FM.sample(c["res"])["n_sample"] > 0
    (c["res"] / "_analysis" / "QC_DONE.json").unlink()
    with pytest.raises(SystemExit, match="QC record"):
        FM.sample(c["res"])


def test_pilot_is_deterministic_from_sorted_keys_and_the_seed():
    keys = [f"{i:012x}" for i in range(40)]
    a = FM.pilot(keys)
    assert a == FM.pilot(list(reversed(keys))) == FM.pilot(keys + keys[:5])        # order and repeats do not matter
    assert a == sorted(np.random.default_rng(K.SEED).choice(sorted(keys), size=3, replace=False).tolist())
    assert FM.pilot(keys, seed=K.SEED + 1) != a                                     # the seed decides
    with pytest.raises(SystemExit):
        FM.pilot(keys[:2])


def _results(root, rows):
    res = root / "results"
    for i, (path, sign, u, c) in enumerate(rows):
        d = res / f"{i:012x}"
        d.mkdir(parents=True)
        q = dict(motion_abs_mean=0.3) if u is None else dict(nmi_mag_uncorr=u, nmi_mag_corr=c, field_abs_p95_hz=20.0)
        (d / "session.json").write_text(json.dumps(dict(status="done", fieldmap=True, field_sign=sign, fieldmap_path=path, qc=q)))
    return res


@pytest.mark.parametrize("rows,closer", [
    ([(True, 1, 1.18, 1.19)] * 3, 3),
    ([(True, 1, 1.18, 1.17)] * 3, 0),
    ([(True, 1, 1.18, 1.19)] * 2 + [(False, 1, None, None)], 2),                  # one not on the field-map path
    ([(True, 1, 1.18, 1.18)] * 3, 0),                                              # equal is not closer
])
def test_signcheck_of_one_root_counts_only(tmp_path, rows, closer, capsys):
    res = _results(tmp_path, rows)
    c = FM.signcheck(tmp_path)
    assert c["closer"] == closer and c["sessions"] == 3 and "rule" not in c
    assert FM.signcheck(res)["closer"] == closer                                    # the root or its results folder
    FM.main(["signcheck", str(tmp_path)])
    out = capsys.readouterr().out
    assert f"corrected b0 closer to the magnitude {closer}; field sign +1 3 (descriptive only)." in out
    assert "pilot rule" not in out and not re.search(r"[0-9a-f]{12}", out)


PILOT = ["0a" * 6, "0b" * 6, "0c" * 6]


def _pilot_roots(tmp_path, plus, minus, uncorr=1.18, eddy=("eddy_cuda", "eddy_cuda"), fsl=("6.0.7.23", "6.0.7.23")):
    """Two pilot roots with their manifests; plus / minus: per pilot key nmi_mag_corr, or a dict of session.json fields to
    change, or None (missing)."""
    roots = {}
    for (tag, sign, vals), e, v in zip((("plus", 1, plus), ("minus", -1, minus)), eddy, fsl):
        root = tmp_path / tag
        (root / "results").mkdir(parents=True)
        (root / "manifests").mkdir()
        (root / "manifests" / PL.FMAP_MARK).write_text(json.dumps(dict(keys=dict(list="x", role="pilot", n=3), field_sign=sign,
                                                                        eddy=e, fsl_version=v)))
        for k, val in zip(PILOT, vals):
            if val is None:
                continue
            sj = dict(status="done", fieldmap=True, field_sign=sign, fieldmap_path=True, has_rev=False,
                      qc=dict(nmi_mag_uncorr=uncorr, nmi_mag_corr=1.17, field_abs_p95_hz=20.0))
            if isinstance(val, dict):
                sj.update(val)
            else:
                sj["qc"]["nmi_mag_corr"] = val
            (root / "results" / k).mkdir()
            (root / "results" / k / "session.json").write_text(json.dumps(sj))
        roots[tag] = root
    return roots


HI, LO = [1.19, 1.20, 1.18], [1.15, 1.16, 1.17]


@pytest.mark.parametrize("plus,minus,expected,rule,counts", [
    (HI, LO, 1, "sign +1 fixed (the expected sign)", (3, 0, 0)),                                   # +1 higher for 3/3
    (LO, HI, -1, "sign -1 fixed (the expected sign)", (0, 3, 0)),                                  # -1 higher for 3/3, -1 expected
    (LO, HI, 1, "stop and report (sign -1 higher for every pilot person, opposite to the expected sign +1)", (0, 3, 0)),  # (a)
    (HI, LO, -1, "stop and report (sign +1 higher for every pilot person, opposite to the expected sign -1)", (3, 0, 0)),  # (b)
    ([1.19, 1.20, 1.15], LO, 1, "stop and report (a split: +1 higher 2, -1 higher 1)", (2, 1, 0)),  # (c) 2/1, no majority
    ([1.14, 1.20, 1.19], LO, 1, "stop and report (a split: +1 higher 2, -1 higher 1)", (2, 1, 0)),
    ([1.19, 1.20, 1.17], LO, 1, "stop and report (a tie: +1 higher 2, -1 higher 0, equal 1)", (2, 0, 1)),
    (LO, LO, 1, "stop and report (a tie: +1 higher 0, -1 higher 0, equal 3)", (0, 0, 3)),
])
def test_pilot_rule_compares_the_two_signs(tmp_path, plus, minus, expected, rule, counts):
    r = _pilot_roots(tmp_path, plus, minus)
    c = FM.signpair(PILOT, r["plus"], r["minus"], expected)
    assert c["rule"] == rule and c["pilot"] == 3 and (c["plus_higher"], c["minus_higher"], c["ties"]) == counts
    assert c["fixed"] == (expected if rule.startswith("sign") else None)
    assert FM.signpair(PILOT, r["plus"] / "results", r["minus"] / "results", expected)["rule"] == c["rule"]   # root or results


@pytest.mark.parametrize("plus,minus,named", [
    ([1.19, 1.20, None], LO, "missing 1"),                                                   # missing or failed (+1 root)
    (HI, [1.15, None, 1.17], "missing 1"),                                                   # missing (-1 root)
    ([1.19, 1.20, dict(fieldmap_path=False, has_rev=True)], LO, "wrong path 1"),             # topup, not the field map
    ([1.19, 1.20, dict(field_sign=-1)], LO, "other sign 1"),
    ([1.19, 1.20, dict(status="failed")], LO, "missing 1"),
    ([1.19, 1.20, dict(qc=dict(motion_abs_mean=0.3))], LO, "no value 1"),
    ([None, None, None], [None, 1.16, dict(fieldmap_path=False)], "missing 4; wrong path 1"),
])
def test_pilot_sessions_without_a_value_stop_and_are_named(tmp_path, plus, minus, named):
    r = _pilot_roots(tmp_path, plus, minus)
    c = FM.signpair(PILOT, r["plus"], r["minus"], 1)
    assert c["rule"] == f"stop and report (pilot sessions without a value: {named})" and c["fixed"] is None


def test_pilot_roots_must_share_eddy_and_fsl_and_carry_their_sign(tmp_path):
    for i, kw in enumerate((dict(eddy=("eddy_cuda", "eddy_cpu")), dict(fsl=("6.0.7.23", "6.0.7.22")))):
        r = _pilot_roots(tmp_path / str(i), HI, LO, **kw)
        with pytest.raises(SystemExit, match="another eddy or FSL version"):
            FM.signpair(PILOT, r["plus"], r["minus"], 1)
    r = _pilot_roots(tmp_path / "swap", HI, LO)
    with pytest.raises(SystemExit, match="processed with \\+1"):
        FM.signpair(PILOT, r["minus"], r["plus"], 1)                # roots given the wrong way round
    with pytest.raises(SystemExit, match="same root"):
        FM.signpair(PILOT, r["plus"], r["plus"], 1)
    assert FM.pair_rule({}, {}, 1)["rule"] == "stop and report (no pilot key)"
    assert FM.pair_rule({"a": 1.2}, {"a": 1.1}, None)["rule"] == "stop and report (no expected sign)"


def test_pilot_rule_never_reads_the_uncorrected_value(tmp_path, monkeypatch):
    # the descriptive closer counts move from 3/3 to 0/3 with the uncorrected value; the rule does not
    a, b = _pilot_roots(tmp_path / "lo", HI, LO, uncorr=1.0), _pilot_roots(tmp_path / "hi", HI, LO, uncorr=2.0)
    lo, hi = FM.signpair(PILOT, a["plus"], a["minus"], 1), FM.signpair(PILOT, b["plus"], b["minus"], 1)
    assert (lo["plus_closer"], lo["minus_closer"], hi["plus_closer"], hi["minus_closer"]) == (3, 3, 0, 0)
    assert lo["rule"] == hi["rule"] == "sign +1 fixed (the expected sign)"
    assert {k: v for k, v in lo.items() if "closer" not in k} == {k: v for k, v in hi.items() if "closer" not in k}

    class Guard(dict):                                 # any read of the uncorrected value fails the test
        def get(self, k, *a):
            assert k != "nmi_mag_uncorr", "the pilot rule read nmi_mag_uncorr"
            return super().get(k, *a)

        def __getitem__(self, k):
            assert k != "nmi_mag_uncorr", "the pilot rule read nmi_mag_uncorr"
            return super().__getitem__(k)
    orig = C.read_json

    def guarded(path):
        d = orig(path)
        if isinstance(d, dict) and isinstance(d.get("qc"), dict):
            d = dict(d, qc=Guard(d["qc"]))
        return d
    monkeypatch.setattr(C, "read_json", guarded)
    r = _pilot_roots(tmp_path / "g", HI, LO)
    vals = FM.pilot_values(r["plus"], PILOT, 1), FM.pilot_values(r["minus"], PILOT, -1)
    assert FM.pair_rule(*vals, 1)["rule"] == "sign +1 fixed (the expected sign)"
    with pytest.raises(AssertionError, match="read nmi_mag_uncorr"):         # the guard works: the descriptive counts read it
        FM.signpair(PILOT, r["plus"], r["minus"], 1)


def test_signcheck_pilot_pair_on_the_command_line_writes_the_sign_record_only_when_fixed(tmp_path, capsys):
    pk = tmp_path / "an" / "fmap19_pilot.json"
    pk.parent.mkdir()
    pk.write_text(json.dumps(dict(keys=PILOT, expected_sign=1)))
    rec = pk.parent / PL.FMAP_SIGN_RECORD
    r = _pilot_roots(tmp_path / "a", [1.19, 1.20, None], LO)
    FM.main(["signcheck", "--pilot", str(pk), "--plus", str(r["plus"]), "--minus", str(r["minus"])])
    out = capsys.readouterr().out
    assert ("signcheck (pilot pair, eddy_cuda): pilot participants 3; expected sign +1; +1 higher 2; -1 higher 0; ties 0; "
            "missing or failed 1; other sign 0; not on the field-map path 0; no value 0.") in out
    assert "descriptive only: closer than uncorrected 2 of 2 with +1, 0 of 3 with -1." in out
    assert "pilot rule (plan 19-6): stop and report (pilot sessions without a value: missing 1)." in out
    assert not rec.exists() and not re.search(r"[0-9a-f]{12}", out) and str(tmp_path) not in out
    r = _pilot_roots(tmp_path / "b", LO, HI)                                       # opposite to the expected sign: no record
    FM.main(["signcheck", "--pilot", str(pk), "--plus", str(r["plus"]), "--minus", str(r["minus"])])
    assert "opposite to the expected sign +1" in capsys.readouterr().out and not rec.exists()
    r = _pilot_roots(tmp_path / "c", HI, LO)
    FM.main(["signcheck", "--pilot", str(pk), "--plus", str(r["plus"]), "--minus", str(r["minus"])])
    out = capsys.readouterr().out
    assert "pilot rule (plan 19-6): sign +1 fixed (the expected sign)." in out and "sign record written" in out
    assert json.loads(rec.read_text()) == dict(field_sign=1, expected_sign=1, eddy="eddy_cuda", fsl_version="6.0.7.23",
                                               pilot_n=3, rule="sign +1 fixed (the expected sign)")
    pk.write_text(json.dumps(dict(keys=PILOT)))                                     # a pilot list without the expected sign
    with pytest.raises(SystemExit, match="no expected sign"):
        FM.main(["signcheck", "--pilot", str(pk), "--plus", str(r["plus"]), "--minus", str(r["minus"])])
    for bad in (["signcheck", "--pilot", str(pk), "--plus", str(r["plus"])],                   # both roots are needed
                ["signcheck", str(r["plus"]), "--pilot", str(pk), "--plus", str(r["plus"]), "--minus", str(r["minus"])],
                ["signcheck"]):
        with pytest.raises(SystemExit):
            FM.main(bad)


def _res(j, r1, neg=(-0.02, 0.03), core_n=60):
    q = lambda m, lo, hi: dict(mean=m, lo=lo, hi=hi)  # noqa: E731
    return dict(n_sample=70, readings=dict(J=dict(value="not reached" if j else "within prior", agrees=j),
                                           R1=dict(value=-1.5, agrees=r1), R3=dict(value="too few to read", agrees=None),
                                           R4=dict(value="too few to read", agrees=None)),
                contrasts=dict(core=dict(n=core_n, G=8, q=dict(delta=q(-1.6, -1.8, -1.4), lRin=q(-0.4, -0.5, -0.3))),
                               negctrl=dict(n=65, G=8, q=dict(lRin=q(sum(neg) / 2, *neg)))))


@pytest.mark.parametrize("res,branch,cond", [(_res(True, True), 1, True), (_res(True, True, neg=(0.01, 0.06)), 1, False),
                                             (_res(True, False), 2, False), (_res(False, True), 2, False),
                                             (_res(False, False, neg=(-0.1, 0.1)), 2, False)])
def test_branch_and_condition(res, branch, cond):
    b = FM.branch(res)
    assert (b["branch"], b["condition"]) == (branch, cond)
    text = FM.render(res, b)
    assert not C.report_problems(text) and f"Branch {branch} of plan 19-6." in text
    assert "S19-c label of the replication and the wording of the abstract, highlights and conclusion do not change" in text
    s = FM.sentence(res, b)
    assert s.startswith("With field-map correction, the core values in the same participants were -1.6 (-1.8 to -1.4) with an "
                        "intra-neurite ratio of 0.6703")
    assert ("agreed with the first sample (exploratory)." in s) == (branch == 1)
    assert ("still did not agree with the first sample (exploratory)." in s) == (branch == 2)
    assert (FM.CONDITION in text) == cond


def test_branch_three_when_the_core_contrast_is_too_few():
    res = _res(None, None, core_n=12)
    res["readings"]["J"] = res["readings"]["R1"] = dict(value="too few to read", agrees=None)
    b = FM.branch(res)
    assert b == dict(branch=3, condition=False)
    assert FM.sentence(res, b) == "Too few participants remained after field-map correction to read the diagnostic (12)."
    assert FM.branch(dict(n_kept=0, filtered={}, n_sample=0, models={}, contrasts={}, readings={})) == dict(branch=3, condition=False)


def _as_main_root(res, sign=1, eddy="eddy_cuda", ver="6.0.7.23", role="main", record=True):
    """Mark a results folder as the main field-map root of plan 19-6: the sample list, the pilot's sign record beside it and
    the root mark (manifests/fieldmap19.json) as prepare --fieldmap and process --fieldmap write them."""
    an = pathlib.Path(res) / "_analysis"
    an.mkdir(parents=True, exist_ok=True)
    keys = [d.name for d in C.session_dirs(res)]
    lst = an / (FM.SAMPLE_NAME if role == "main" else FM.PILOT_NAME)
    lst.write_text(json.dumps(dict(keys=keys, n_sample=len(keys)) if role == "main" else
                              dict(keys=keys[:3], n=3, expected_sign=1)))
    sr = an / PL.FMAP_SIGN_RECORD
    if record:
        sr.write_text(json.dumps(dict(field_sign=1, expected_sign=1, eddy="eddy_cuda", fsl_version="6.0.7.23", pilot_n=3)))
    elif sr.exists():
        sr.unlink()
    man = pathlib.Path(res).parent / "manifests"
    man.mkdir(parents=True, exist_ok=True)
    (man / PL.FMAP_MARK).write_text(json.dumps(dict(keys=dict(list=str(lst.resolve()), role=role, n=len(keys)),
                                                     field_sign=sign, eddy=eddy, fsl_version=ver)))


def test_branch_command_on_the_replication_cohort(tmp_path, monkeypatch, frozen, capsys):
    monkeypatch.setattr(RE, "N_CORE", 10)
    monkeypatch.setattr(RE, "N_DEEP", 3)
    monkeypatch.setattr(K, "BOOT", 300)
    c = _loss(tmp_path, monkeypatch)
    _as_main_root(c["res"])
    ss = C.session_dirs(c["res"])
    for d in ss[::2]:                                                        # half on the field-map path, half with topup
        (d / "session.json").write_text(json.dumps(dict(status="done", fieldmap=True, field_sign=1, fieldmap_path=True,
                                                        has_rev=False)))
    out = c["share"] / "fmap19_branch.md"
    FM.main(["branch", str(c["res"]), "--out", str(out)])
    text = out.read_text()
    res = RE.analyse(c["res"], boot=True)
    b = FM.branch(res)
    assert b["branch"] == 1 and res["label"].startswith("S19-b")            # strong core loss: J and R1 agree
    assert f"Branch {b['branch']} of plan 19-6." in text and FM.sentence(res, b) in text
    bm = FM.core_by_method(c["res"])
    assert sum(bm.values()) == res["contrasts"]["core"]["n"] and bm["field map"] > 0 and bm["topup"] > 0
    assert (f"Core contrast n {R.cnt(res['contrasts']['core']['n'])} by correction method: topup {R.cnt(bm['topup'])}; "
            f"field map {R.cnt(bm['field map'])}") in text
    assert "never into a figure" in text
    assert not C.report_problems(text, [d.name for d in C.session_dirs(c["res"])])
    assert capsys.readouterr().out.strip() == (f"Field-map diagnostic written: branch 1; condition sentence "
                                               f"{'yes' if b['condition'] else 'no'}.")
    monkeypatch.setattr(RE, "N_CORE", 50)                                    # the fixed threshold: too few in this small cohort
    FM.main(["branch", str(c["res"]), "--out", str(out)])
    assert "Branch 3 of plan 19-6." in out.read_text() and "Too few participants remained" in out.read_text()
    with pytest.raises(SystemExit):
        FM.main(["branch", str(c["res"]), "--out", str(c["res"] / "inside.md")])
    # (f) without the QC record (eye check and qc-record first) the reading is refused and nothing is written
    out.unlink()
    (c["res"] / "_analysis" / "QC_DONE.json").unlink()
    with pytest.raises(SystemExit, match="QC record"):
        FM.main(["branch", str(c["res"]), "--out", str(out)])
    assert not out.exists()


@pytest.mark.parametrize("how", ["no mark", "pilot root", "no sign record", "other sign", "other eddy"])
def test_branch_refuses_anything_but_the_main_root(tmp_path, monkeypatch, frozen, how):
    # must fail: the reading is made on the main root only (sample list, the sign the pilot fixed, the same eddy and FSL)
    monkeypatch.setattr(RE, "N_CORE", 10)
    monkeypatch.setattr(RE, "N_DEEP", 3)
    monkeypatch.setattr(K, "BOOT", 300)
    c = _loss(tmp_path, monkeypatch)
    if how != "no mark":
        _as_main_root(c["res"], role="pilot" if how == "pilot root" else "main", record=how != "no sign record",
                      sign=-1 if how == "other sign" else 1, eddy="eddy_cpu" if how == "other eddy" else "eddy_cuda")
    out = c["share"] / "fmap19_branch.md"
    with pytest.raises(SystemExit, match="main field-map root"):
        FM.main(["branch", str(c["res"]), "--out", str(out)])
    assert not out.exists()


def test_branch_zero_sentences_are_the_plan_text():
    plan = (HERE.parent / "decomp" / "adni" / "ANALYSIS_PLAN.md").read_text(encoding="utf-8")
    sec = plan[plan.index("### 19-6."):]
    assert set(FM.NOT_RUN) == {"pilot rule", "check"}
    for s in FM.NOT_RUN.values():
        assert f"«{s}»" in sec
    assert all(s not in FM.SENTENCE.values() for s in FM.NOT_RUN.values())


def test_altered_branch_inputs_give_the_other_sentence():
    one = _res(True, True)
    assert FM.branch(one)["branch"] == 1 and "agreed with the first sample" in FM.sentence(one, FM.branch(one))
    flipped = _res(True, True)
    flipped["readings"]["R1"]["agrees"] = False                             # R1 no longer agrees
    b = FM.branch(flipped)
    assert b == dict(branch=2, condition=False) and "still did not agree" in FM.sentence(flipped, b)
    assert FM.CONDITION not in FM.render(flipped, b)
    few = _res(True, True, core_n=12)
    few["readings"]["J"] = few["readings"]["R1"] = dict(value="too few to read", agrees=None)
    b = FM.branch(few)
    assert b == dict(branch=3, condition=False)
    assert FM.sentence(few, b) == "Too few participants remained after field-map correction to read the diagnostic (12)."


def test_the_analyze_command_line_hands_over_to_fieldmap19(tmp_path, monkeypatch, frozen, capsys):
    import importlib.util                                  # by path: another «analyze» module exists in the repository
    spec = importlib.util.spec_from_file_location("adni_analyze_cli_fm", HERE.parent / "decomp" / "adni" / "analyze.py")
    analyze = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(analyze)
    monkeypatch.setattr(RE, "N_CORE", 10)
    monkeypatch.setattr(RE, "N_DEEP", 3)
    monkeypatch.setattr(K, "BOOT", 300)
    c = _loss(tmp_path, monkeypatch)
    sj = c["res"] / "_analysis" / FM.SAMPLE_NAME
    analyze.main(["fmap19-sample", str(c["res"]), "--out", str(sj)])
    assert json.loads(sj.read_text())["keys"] == FM.sample(c["res"])["keys"] and capsys.readouterr().out.startswith("sample ")
    _as_main_root(c["res"])
    out = c["share"] / "fmap19_branch.md"
    analyze.main(["fmap19-branch", str(c["res"]), "--out", str(out)])
    assert "Branch 1 of plan 19-6." in out.read_text()
    assert capsys.readouterr().out.startswith("Field-map diagnostic written: branch 1")
    with pytest.raises(SystemExit):
        analyze.main(["fmap19-branch", str(c["res"])])                              # --out is required


# ------------------------------------------------------------------ one image-ID list and one download for every root (plan 19-6)
def _zip(src, dst, only=None):
    import zipfile
    with zipfile.ZipFile(dst, "w") as z:
        for p in sorted(src.rglob("*")):
            if p.is_file() and (only is None or any(s in p.parts for s in only)):
                z.write(p, p.relative_to(src).as_posix())


def _tree_keys(raw):
    scans, _, _ = P.scan_tree(str(raw / "ADNI"))
    chosen, _ = P.select_participants(scans)
    return {s["_subject"]: O.session_key(s) for s in chosen}


def _batch_plan(tmp_path, plans, capsys):
    """plan_batches.py --families adni3 on an IDA search list of the synthetic ADNI3 participants (scan date as in the tree), plus
    one participant outside the tree; batches of three."""
    import csv
    import plan_batches as PB
    rows = []
    for i, (sid, kind) in enumerate(plans.items()):
        descs = ["Axial MB DTI", "Accelerated Sagittal MPRAGE", "Sagittal 3D FLAIR"]
        descs += [] if kind in ("no field map",) else ["Field Mapping", "Field Mapping"]
        rows += [dict(zip(("Image Data ID", "Subject", "Acq Date", "Description", "Type"), (f"I{70000 + 10 * i + j}", sid,
                                                                                         "5/14/2019", d, "Original")))
                 for j, d in enumerate(descs)]
    rows += [{"Image Data ID": "I79990", "Subject": "941_S_3999", "Acq Date": "6/1/2020", "Description": d, "Type": "Original"}
             for d in ("Axial MB DTI", "Sagittal 3D FLAIR")]
    f = tmp_path / "plan" / "search.csv"
    f.parent.mkdir()
    with open(f, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    PB.main([str(f), "--out", str(f.parent), "--families", "adni3", "--size", "3"])
    capsys.readouterr()
    return f.parent / "batches_adni3.json", {r["Subject"]: [x["Image Data ID"] for x in rows if x["Subject"] == r["Subject"]]
                                             for r in rows}


def test_imageids_lists_the_sample_sessions_of_the_batch_plan(tmp_path, capsys):
    raw = tmp_path / "raw"
    raw.mkdir()
    plans = make_adni3_tree(raw)
    bp, ids_of = _batch_plan(tmp_path, plans, capsys)
    keys = _tree_keys(raw)                                               # the keys prepare gives the downloaded sessions
    pick = ["941_S_3001", "941_S_3003", "941_S_3004", "941_S_3005"]      # complete; no field map; two sets; TE from magnitudes
    sj = tmp_path / "res" / "_analysis" / FM.SAMPLE_NAME
    sj.parent.mkdir(parents=True)
    sj.write_text(json.dumps(dict(keys=sorted(keys[s] for s in pick))))
    FM.main(["imageids", str(sj), "--plan", str(bp)])
    out = capsys.readouterr().out
    lst = sj.parent / FM.IMAGEIDS_NAME
    assert lst.read_text() == ",".join(i for s in pick for i in ids_of[s]) + "\n"         # the format of the batch lists
    assert out.strip() == ("image ids 18 (dwi 4; field map 6; t1 4; flair 4); sessions 4; sessions without a field-map id 1")
    assert not re.search(r"\d{3}_S_\d{4}|[0-9a-f]{12}|I\d{4,}", out)
    lst.unlink()
    sj.write_text(json.dumps(dict(keys=sorted([keys[s] for s in pick] + ["0123456789ab"]))))   # a key the plan cannot give
    with pytest.raises(SystemExit, match="1 of 5 sample sessions have no entry .* cannot be rebuilt") as e:
        FM.main(["imageids", str(sj), "--plan", str(bp)])
    assert not lst.exists() and "0123456789ab" not in str(e.value)
    sj.write_text(json.dumps(dict(keys=sorted(keys[s] for s in pick))))
    plan = json.loads(bp.read_text())
    plan["batch_001"]["941_S_3001"]["date"] = "2019-05-15"               # another scan date: another key, not a guess
    bp.write_text(json.dumps(plan))
    with pytest.raises(SystemExit, match="1 of 4 sample sessions have no entry"):
        FM.main(["imageids", str(sj), "--plan", str(bp)])
    plan["batch_001"]["941_S_3001"]["date"] = "2019-05-14"
    bp.write_text(json.dumps(plan))
    first = bp.parent / "imageids_adni3_001.txt"
    first.write_text(first.read_text().replace(ids_of["941_S_3001"][0] + ",", ""))   # an ID of the plan missing from the lists
    with pytest.raises(SystemExit, match="1 image IDs of the batch plan are in none of its imageids lists"):
        FM.main(["imageids", str(sj), "--plan", str(bp)])
    assert not lst.exists()
    with pytest.raises(SystemExit):
        FM.main(["imageids", str(sj)])                                   # --plan is needed
    with pytest.raises(SystemExit, match="only inside the results folder"):
        FM.main(["imageids", str(sj), "--plan", str(bp), "--out", str(tmp_path / "elsewhere.txt")])


def test_one_download_serves_both_pilot_roots_and_the_main_root_and_finish_keeps_it(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(O, "MIN_BATCH_BYTES", 1000)
    raw, drop, zone = tmp_path / "raw", tmp_path / "drop", tmp_path / "zone"
    raw.mkdir()
    drop.mkdir()
    plans = make_adni3_tree(raw)
    sids = sorted(plans)
    _zip(raw, drop / "fm19_1.zip", sids[:4])                              # IDA cuts one collection into several zips
    _zip(raw, drop / "fm19_2.zip", sids[4:])
    dl = zone / "rep19fm_zips"                                           # the one download (here moved in from a drop folder)
    O.init(dl)
    assert O.fetch(dl, 1, zips_from=drop)["ok"]
    shared = dl / "incoming" / "batch_001"
    before = {z.name: O.sha256(z) for z in shared.glob("*.zip")}
    keys = _tree_keys(raw)
    lists = zone / "rep19_run" / "results" / "_analysis"
    lists.mkdir(parents=True)
    pilot = lists / FM.PILOT_NAME
    pilot.write_text(json.dumps(dict(keys=sorted(keys.values())[:3], n=3, seed=K.SEED, expected_sign=1)))
    sample = lists / FM.SAMPLE_NAME
    sample.write_text(json.dumps(dict(keys=sorted(keys.values()), n_sample=len(keys))))

    def go(name, lst, sign):
        root, share, rec = zone / name, tmp_path / "share" / name, []
        O.init(root)
        O.run(root, share, "F", [1], zips_root=dl / "incoming", zips_keep=True, target="all", convert=False, jobs=1, workers=1,
              runner=_runner(rec), fieldmap=True, field_sign=sign, only_keys=O.read_keys(lst), keys_from=lst)
        assert all(k == dict(fieldmap=True, field_sign=sign) for k in rec)
        assert sorted(p.name for p in (root / "results").iterdir()) == json.loads(lst.read_text())["keys"]
        assert not any((root / d / "batch_001").exists() for d in ("incoming", "images", "sessions"))   # finish deleted these
        assert json.loads((root / "manifests" / "batch_001.json").read_text())["deleted"] == [
            "incoming/batch_001", "images/batch_001", "sessions/batch_001"]
        assert {z.name: O.sha256(z) for z in shared.glob("*.zip")} == before                          # and kept the download
        return root, share, rec
    for name, sign in (("rep19fm_pilot_plus", 1), ("rep19fm_pilot_minus", -1)):
        root, share, rec = go(name, pilot, sign)
        assert len(rec) == 3 and "not_in_sample 5" in capsys.readouterr().out
        assert json.loads((root / "manifests" / O.FMAP_MARK).read_text())["keys"]["role"] == "pilot"
    (lists / PL.FMAP_SIGN_RECORD).write_text(json.dumps(dict(field_sign=1, eddy="eddy_cpu", fsl_version=PL.fsl_version("F"))))
    root, share, rec = go("rep19fm_run", sample, 1)
    assert len(rec) == 8 and json.loads((root / "manifests" / O.FMAP_MARK).read_text())["keys"]["role"] == "main"
    assert "field map 8" in (share / "batch_001_summary.md").read_text()
    assert O.finish(dl, 1, tmp_path / "share" / "dl") == dict(finished=False, reason="no staged session; nothing was deleted")
    assert {z.name: O.sha256(z) for z in shared.glob("*.zip")} == before and (shared / "DOWNLOAD_OK").exists()


def test_shared_zips_are_linked_only_on_request_and_only_from_outside_the_root(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(O, "MIN_BATCH_BYTES", 1000)
    raw, shared, root = tmp_path / "raw", tmp_path / "shared", tmp_path / "zone"
    raw.mkdir()
    shared.mkdir()
    make_adni3_tree(raw)
    _zip(raw, shared / "a.zip")
    O.init(root)
    inside = root / "drop"
    inside.mkdir()
    _zip(raw, inside / "a.zip")
    with pytest.raises(SystemExit, match="inside this root"):
        O.fetch(root, 1, zips_from=inside, keep_source=True)
    with pytest.raises(SystemExit, match="inside this root"):
        O.run(root, tmp_path / "s", "F", [1], zips_root=root / "incoming", zips_keep=True)
    with pytest.raises(SystemExit, match="needs --zips-root"):
        O.run(root, tmp_path / "s", "F", [1], zips_keep=True)
    assert not (root / "incoming" / "batch_001").exists()
    for argv in (["fetch", "--batch", "1"], ["fetch", "--batch", "1", "--urls", "u.txt"], ["run", "--batches", "1", "--share", "S"],
                 ["run", "--batches", "1", "--share", "S", "--zips-from", str(shared)], ["prepare", "--batch", "1"]):
        with pytest.raises(SystemExit, match="--zips-keep goes with"):
            O.main(argv + ["--root", str(root), "--zips-keep"])
    for _ in range(2):                                                   # a second try replaces the links of the first
        O.main(["fetch", "--root", str(root), "--batch", "1", "--zips-from", str(shared), "--zips-keep"])
        assert capsys.readouterr().out.strip() == "batch_001: zips 1; bad 0; checked"
        assert (shared / "a.zip").exists() and (root / "incoming" / "batch_001" / "a.zip").exists()
    assert (shared / "a.zip").stat().st_ino == (root / "incoming" / "batch_001" / "a.zip").stat().st_ino   # a link, not a copy
    assert O.fetch(root, 2, zips_from=shared)["ok"]                      # without --zips-keep the zips are moved, as before
    assert not (shared / "a.zip").exists() and (root / "incoming" / "batch_002" / "a.zip").exists()
