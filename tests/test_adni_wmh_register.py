"""wmh_register.py with the real FSL on a synthetic phantom; each check sits beside a planted fault. Skipped without FSL."""
import json
import os
import pathlib
import sys

import pytest

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "decomp" / "adni"))
import adni_common as C  # noqa: E402
import wmh_register as W  # noqa: E402

np = pytest.importorskip("numpy")
nib = pytest.importorskip("nibabel")
FSLDIR = os.environ.get("FSLDIR") or "/nonexistent"                   # the tests that run FSL need FSLDIR
needs_fsl = pytest.mark.skipif(not (pathlib.Path(FSLDIR) / "bin" / "flirt").exists(), reason="FSL not available")
LENIENT = W.Params(min_dice=0.7)          # the phantom's brain mask from bet is rougher than a real one


def test_nmi_dice_and_transform_size_on_known_input():
    rng = np.random.default_rng(0)
    a = rng.normal(size=(30, 30, 30))
    assert W.nmi(a, a) > 1.6 > W.nmi(a, rng.normal(size=a.shape)) > 1.0       # identical images share more than independent noise
    assert W.nmi(a, rng.permutation(a.ravel()).reshape(a.shape)) < 1.15
    m = np.eye(4)
    assert W.transform_size(m) == (0.0, 0.0)
    th = np.radians(10)
    m[:2, :2] = [[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]]
    m[:3, 3] = [3, 4, 0]
    t, r = W.transform_size(m)
    assert abs(t - 5) < 1e-9 and abs(r - 10) < 1e-6
    m[:3, :3] *= 1.1                                       # a scaling is not a rotation
    assert abs(W.transform_size(m)[1] - 10) < 1e-6
    assert W.dice(np.ones((3, 3, 3)), np.ones((3, 3, 3))) == 1.0 and W.dice(np.zeros(5), np.zeros(5)) != W.dice(np.zeros(5), np.zeros(5))


@needs_fsl
def test_selftest_passes(capsys, monkeypatch):
    monkeypatch.setenv("FSLDIR", FSLDIR)
    W.selftest()
    assert "selftest passed" in capsys.readouterr().out


@needs_fsl
def test_registration_recovers_the_planted_transform_and_is_resumable(tmp_path):
    s = tmp_path / "results" / "k0001"
    truth = W.make_phantom(s)
    q = W.register_session(s, FSLDIR, LENIENT)
    assert q["status"] == "done" and q["pass"] and q["nmi_gain"] > 0.1 and 4 < q["rot_deg"] < 10
    got = nib.load(str(s / "wmh" / "wmh_dwi.nii.gz")).get_fdata()
    want = nib.load(str(s / "truth_wmh_dwi.nii.gz")).get_fdata()
    assert W.dice(got, want) > 0.6
    assert (s / "wmh" / "flair2b0.mat").exists() and not list((s / "wmh").glob("tmp*"))
    assert W.register_session(s, FSLDIR, LENIENT)["status"] == "skipped"
    assert W.register_session(s, FSLDIR, LENIENT, force=True)["status"] == "done"


def test_transform_size_is_read_in_the_world_not_in_fsl_coordinates():
    """Two grids with different fields of view and origins that sit at the same place in the scanner: the FLIRT matrix that
    aligns them by the header has a large translation in FSL's own coordinates, but it moves nothing in the world."""
    src = nib.Nifti1Image(np.zeros((200, 240, 180), "float32"), np.diag([1.0, 1.0, 1.0, 1.0]))
    src.affine[:3, 3] = [-100, -120, -90]
    src = nib.Nifti1Image(np.zeros((200, 240, 180), "float32"), src.affine)
    ref_aff = np.diag([2.0, 2.0, 2.0, 1.0])
    ref_aff[:3, 3] = [-115, -115, -70]
    ref = nib.Nifti1Image(np.zeros((116, 116, 70), "float32"), ref_aff)
    hdr = W.header_matrix(src, ref)
    assert W.transform_size(hdr)[0] > 20                          # what the matrix alone shows
    assert np.allclose(W.world_matrix(hdr, src, ref), np.eye(4), atol=1e-9)
    assert W.world_size(hdr, src, ref) == pytest.approx((0.0, 0.0), abs=1e-6)


@needs_fsl
def test_qc_numbers_do_not_depend_on_the_flair_field_of_view(tmp_path):
    """Planted fault: the same head with only the FLAIR field of view widened by 30 voxels (as on a scanner) must give the
    same translation, the same header-only NMI and the same pass; reading the translation in FSL coordinates adds about 52 mm
    and aligning «by the header» with an identity FLIRT matrix misplaces the FLAIR by 30 mm on each axis."""
    a, b = tmp_path / "results" / "k0001", tmp_path / "results" / "k0002"
    W.make_phantom(a)
    W.make_phantom(b, fov_pad=30)
    qa, qb = W.register_session(a, FSLDIR, LENIENT), W.register_session(b, FSLDIR, LENIENT)
    assert qa["status"] == qb["status"] == "done" and qa["pass"] and qb["pass"]
    assert qb["trans_mm"] < 20 and abs(qa["trans_mm"] - qb["trans_mm"]) < 2
    assert abs(qa["rot_deg"] - qb["rot_deg"]) < 1
    assert abs(qa["nmi_header"] - qb["nmi_header"]) < 0.02


@needs_fsl
def test_strict_rule_fails_the_same_registration(tmp_path):
    """Planted fault: a Dice threshold no registration can reach must turn the same good registration into a QC fail."""
    s = tmp_path / "results" / "k0001"
    W.make_phantom(s)
    q = W.register_session(s, FSLDIR, W.Params(min_dice=0.999))
    assert q["status"] == "done" and q["pass"] is False
    s2 = tmp_path / "results" / "k0002"
    W.make_phantom(s2)
    q2 = W.register_session(s2, FSLDIR, W.Params(min_dice=0.7, max_rot_deg=3.0))          # true rotation is 7 degrees
    assert q2["pass"] is False and q2["rot_deg"] > 3


@needs_fsl
def test_unrelated_b0_does_not_pass(tmp_path):
    """Planted fault: the b0 is replaced by smoothed noise inside the same mask; registration must not count as good."""
    s = tmp_path / "results" / "k0001"
    W.make_phantom(s)
    b0 = nib.load(str(s / "b0.nii.gz"))
    rng = np.random.default_rng(5)
    from scipy import ndimage as ndi
    noise = ndi.gaussian_filter(rng.normal(size=b0.shape), 2.0) * 5 + 1
    nib.save(nib.Nifti1Image(noise.astype("float32"), b0.affine), str(s / "b0.nii.gz"))
    q = W.register_session(s, FSLDIR, W.Params(min_dice=0.85))
    assert q["pass"] is False


@needs_fsl
def test_missing_input_is_a_recorded_failure_not_an_exception(tmp_path):
    s = tmp_path / "results" / "k0001"
    W.make_phantom(s)
    (s / "mask.nii.gz").unlink()
    q = W.register_session(s, FSLDIR, LENIENT)
    assert q["status"] == "failed" and q["step"] == "inputs" and not (s / "wmh" / "register_qc.json").exists()


@needs_fsl
def test_t1_white_matter_is_carried_to_diffusion_space(tmp_path):
    s = tmp_path / "results" / "k0001"
    W.make_phantom(s, with_t1=True)
    q = W.register_session(s, FSLDIR, LENIENT, with_t1=True)
    assert q["status"] == "done" and "t1" in q, q
    wm = nib.load(str(s / "wmh" / "wm_dwi.nii.gz")).get_fdata()
    assert 3000 < wm.sum() < 12000, wm.sum()


@needs_fsl
def test_run_over_a_folder_masks_the_report(tmp_path):
    res = tmp_path / "results"
    for i in range(2):
        W.make_phantom(res / f"k{i:04d}", seed=i)
        (res / f"k{i:04d}" / "main.json").write_text("{}")
    c = W.run(res, FSLDIR, workers=2, p=LENIENT)
    assert c["sessions"] == 2 and c["done"] == 2 and c["pass"] == 2
    text = W.report(c, LENIENT)
    assert "<5" in text and C.report_problems(text, [p.name for p in res.iterdir()]) == []
    c2 = W.run(res, FSLDIR, workers=2, p=LENIENT)
    assert c2["skipped"] == 2 and c2["done"] == 0


def _flip_x(path):
    """Store an image mirrored along x with the affine adjusted: the same world content in a right-handed (det < 0) grid."""
    img = nib.load(str(path))
    a = img.affine.copy()
    a[:3, 3] += a[:3, 0] * (img.shape[0] - 1)
    a[:3, 0] *= -1
    nib.save(nib.Nifti1Image(np.asarray(img.dataobj)[::-1].copy(), a), str(path))


@needs_fsl
@pytest.mark.parametrize("mirror", [False, True])
def test_fractions_follow_the_planted_tissue_in_left_and_right_handed_grids(tmp_path, mirror):
    """The world matrix built from the FLIRT matrix must put SynthSeg white matter and the WMH where they were planted,
    whichever way the grids are stored (planted fault: a wrong x-flip rule shifts the maps and the correlation collapses)."""
    s = tmp_path / "results" / "k0001"
    W.make_phantom(s)
    if mirror:
        for f in ("flair.nii.gz", "wmh/wmh_flair.nii.gz", "wmh/synthseg.nii.gz", "wmh/wmh_prob.nii.gz"):
            _flip_x(s / f)
        for f in ("b0.nii.gz", "mask.nii.gz", "truth_f_wm.nii.gz", "truth_wmh_dwi.nii.gz"):
            _flip_x(s / f)
    q = W.register_session(s, FSLDIR, LENIENT)
    assert q["status"] == "done", q
    mask = nib.load(str(s / "mask.nii.gz")).get_fdata() > 0
    got = nib.load(str(s / "wmh" / "f_wm.nii.gz")).get_fdata()[mask]
    want = nib.load(str(s / "truth_f_wm.nii.gz")).get_fdata()[mask]
    assert np.corrcoef(got, want)[0, 1] > 0.9
    assert W.dice(nib.load(str(s / "wmh" / "wmh_dwi.nii.gz")).get_fdata(), nib.load(str(s / "truth_wmh_dwi.nii.gz")).get_fdata()) > 0.55


def test_sample_fractions_on_an_identity_geometry_counts_sub_points_exactly():
    """Pure numpy: a 2 mm voxel half inside a mask has fraction 0.5 (not a trilinear value from one point)."""
    wm = np.zeros((8, 8, 8), "uint8")
    wm[:4] = 1                                                    # first four 1 mm slices along x
    lab = np.zeros((8, 8, 8), "int16")
    lab[:4] = 2
    a1 = np.eye(4)
    a2 = np.diag([2.0, 2.0, 2.0, 1.0])
    a2[:3, 3] = 0.5                                               # 2 mm voxel k covers 1 mm voxels 2k and 2k+1
    ref = nib.Nifti1Image(np.zeros((4, 4, 4), "float32"), a2)
    fr = W.sample_fractions(nib.Nifti1Image(wm, a1), nib.Nifti1Image(lab, a1), np.eye(4), ref, ss=2)
    assert np.allclose(fr["f_wm"][:2], 1.0) and np.allclose(fr["f_wm"][2:], 0.0)
    shift = np.eye(4)
    shift[0, 3] = 1.0                                             # world moves by 1 mm along x: half a diffusion voxel
    fr = W.sample_fractions(nib.Nifti1Image(wm, a1), nib.Nifti1Image(lab, a1), shift, ref, ss=2)
    assert np.allclose(fr["f_wm"][:, 0, 0], [0.5, 1.0, 0.5, 0.0]), fr["f_wm"][:, 0, 0]       # mask now spans world 0.5 to 4.5


# ---- BBR (ANALYSIS_PLAN 5-1 step 2): the code can do it; whether it is better on real FLAIR and b0 is not shown by a phantom
@needs_fsl
def test_bbr_method_runs_inverts_the_matrix_and_records_its_cost(tmp_path):
    import dataclasses
    s = tmp_path / "results" / "k0001"
    truth = W.make_phantom(s)
    q = W.register_session(s, FSLDIR, dataclasses.replace(LENIENT, method="normmi+bbr"))
    assert q["status"] == "done" and q["params"]["method"] == "normmi+bbr"
    assert 0 < q["bbr_cost"] < 1 and q["dice"] > 0.7 and q["rot_deg"] < 15           # the phantom's boundaries leave BBR some slack
    got = nib.load(str(s / "wmh" / "wmh_dwi.nii.gz")).get_fdata()
    want = nib.load(str(s / "truth_wmh_dwi.nii.gz")).get_fdata()
    assert W.dice(got, want) > 0.4 and truth["wmh_ml"] > 0
    m = W.read_mat(s / "wmh" / "flair2b0.mat")
    assert np.allclose(m[3], [0, 0, 0, 1]) and abs(np.linalg.det(m[:3, :3]) - 1) < 0.05         # a proper rigid matrix after inversion
    # the default method keeps its old behaviour and records no BBR cost
    s2 = tmp_path / "results" / "k0002"
    W.make_phantom(s2, seed=2)
    q2 = W.register_session(s2, FSLDIR, LENIENT)
    assert "bbr_cost" not in q2 and q2["params"]["method"] == "normmi"


@needs_fsl
def test_bbr_with_a_broken_white_matter_map_fails_instead_of_registering(tmp_path):
    import dataclasses
    s = tmp_path / "results" / "k0001"
    W.make_phantom(s)
    syn = nib.load(str(s / "wmh" / "synthseg.nii.gz"))
    nib.save(nib.Nifti1Image(np.zeros(syn.shape, "int16"), syn.affine), str(s / "wmh" / "synthseg.nii.gz"))   # no white matter at all
    fl = nib.load(str(s / "wmh" / "wmh_flair.nii.gz"))
    nib.save(nib.Nifti1Image(np.zeros(fl.shape, "uint8"), fl.affine), str(s / "wmh" / "wmh_flair.nii.gz"))
    q = W.register_session(s, FSLDIR, dataclasses.replace(LENIENT, method="normmi+bbr"))
    assert q["status"] == "failed" and q["step"] == "flair" and not (s / "wmh" / "register_qc.json").exists()


def test_the_command_line_requires_an_explicit_method(tmp_path):
    with pytest.raises(SystemExit) as e:
        W.main([str(tmp_path), "--fsldir", FSLDIR])
    assert "--method" in str(e.value)
