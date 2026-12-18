"""A small synthetic cohort for the end-to-end dry run of the ADNI analysis code. Nothing here comes from any real person.

Layout under <root> (root must lie inside a folder named synthetic_dryrun, see adni_common.is_synthetic_root):
  results/SYNTHETIC_COHORT.json   marker «synthetic»
  results/syn_NNNN/               one key folder per participant, as the processing leaves it (tiny phantoms: 96^3 FLAIR at 1 mm,
                                  48^3 b0 and maps at 2 mm, a known rigid shift and rotation), plus truth_wmh/ (what the mock WMH
                                  tool reads; the real tool is not run) and the sidecars of the tier step
  manifests/keymap.json, tables/{DXSUM,PTDEMOG,UCD,search}.csv   shaped like the real ones as far as the existing code documents them
  truth.json                      the planted truth (read only by the tests, never by the pipeline)

Planted: 8 centres (centre offset in the NAWM value, and a diagnosis mix that differs between centres), diagnosis effects on the NAWM
value (Dementia and MCI lower NDI, higher FWF), an age effect, a lesion effect inside every lesion (lower NDI, higher FWF, higher MD),
two sessions with high motion (E3), two without a reverse series (E2), two with a low SynthSeg score (E4), one missing T1 (E1), one badly
rotated b0 (registration QC), and a few participants without a diagnosis.
"""
from __future__ import annotations

import csv
import datetime
import json
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "decomp" / "adni"))
import wmh_register as W  # noqa: E402

X0_NDI, X0_FWF = math.log(0.62 / 0.38), math.log(0.08 / 0.92)          # logit of the control NAWM values
EFFECT = dict(Dementia=dict(x=-0.30, lf=+0.50), MCI=dict(x=-0.12, lf=+0.20))
AGE_X = -0.010                  # per year of age (age centred at 75)
LESION = dict(NDI=0.40, FWF=0.30, MD=1.1e-3, ODI=0.35, FA=0.30)       # lesion values (the phantom's), planted contrast in logit about -0.9 and +1.1
SIGMA_X, SIGMA_F = 0.03, 0.05
expit = lambda t: 1.0 / (1.0 + math.exp(-t))  # noqa: E731


def build(root, n: int = 64, n_centres: int = 8, seed: int = 20260101, fast: bool = False) -> dict:
    """Write the cohort; returns the planted truth (also saved as truth.json)."""
    import nibabel as nib
    root = pathlib.Path(root)
    res = root / "results"
    res.mkdir(parents=True)
    (root / "manifests").mkdir()
    (root / "tables").mkdir()
    rng = np.random.default_rng(seed)
    centre_off = rng.normal(0, 0.06, n_centres)
    centre_dem_bias = np.linspace(0.1, 0.5, n_centres)              # centres with higher offset also see more dementia: confounding that the
    centre_off = np.sort(centre_off)                                # centre fixed effect must remove
    planted, km, dxrows, demo, search, ucd = {}, {}, [], [], [], []
    bad_motion, no_rev, low_qc = {5, 17}, {9, 31}, {12, 40}
    no_t1, bad_reg = {23}, {44}
    no_dx = {3, 28, 51, 60}
    base_date = datetime.date(2025, 3, 3)
    for i in range(n):
        key = f"syn_{i + 1:04d}"
        c = i % n_centres
        pd = 0.12 + 0.28 * centre_dem_bias[c]                       # probability of dementia grows with the centre index
        pm = 0.30
        u = rng.random()
        dx = 3 if u < pd else 2 if u < pd + pm else 1
        age = float(np.clip(rng.normal(75, 6), 60, 90))
        sex = int(rng.integers(0, 2))
        eff = EFFECT.get(("Dementia" if dx == 3 else "MCI") if dx > 1 else "", dict(x=0.0, lf=0.0))
        x_n = X0_NDI + centre_off[c] + AGE_X * (age - 75) + eff["x"] + rng.normal(0, SIGMA_X)
        f_n = X0_FWF + 0.5 * centre_off[c] + eff["lf"] + rng.normal(0, SIGMA_F)
        wm = dict(NDI=expit(x_n), FWF=expit(f_n), ODI=0.2, FA=0.55, MD=0.7e-3)
        les = dict(LESION, NDI=LESION["NDI"] + rng.normal(0, 0.01), FWF=LESION["FWF"] + rng.normal(0, 0.01))
        s = res / key
        shift = tuple(float(v) for v in rng.normal(0, 1.5, 3) + (6, -4, 3))
        rot = 40.0 if i in bad_reg else float(rng.normal(7, 1.0))
        truth = W.make_phantom(s, shift=shift, rot_deg=rot, seed=int(rng.integers(1, 10 ** 6)), with_t1=i not in no_t1,
                               wm_vals=wm, les_vals=les, lesion_r=float(rng.uniform(2.8, 4.2)))
        for f in ("truth_wmh_dwi.nii.gz", "truth_f_wm.nii.gz"):
            (s / f).unlink()
        (s / "truth_wmh").mkdir()
        for f in ("synthseg.nii.gz", "wmh_prob.nii.gz", "wmh_flair.nii.gz"):
            (s / "wmh" / f).rename(s / "truth_wmh" / f)
        (s / "wmh").rmdir()
        te = 0.071 + 0.0002 * (i % 3)
        (s / "main.json").write_text(json.dumps(dict(Manufacturer="Siemens", ManufacturersModelName="Prisma", EchoTime=te,
                                                     SeriesDescription="Axial MB DTI PA (MSV21)", SoftwareVersions="syngo MR XA30")))
        (s / "main.bval").write_text(" ".join(str(b) for b in [0] * 5 + [500] * 6 + [1000] * 30 + [2000] * 60))
        (s / "ready.json").write_text(json.dumps(dict(has_rev=i not in no_rev, rev_polarity="sidecar", has_t1=True, has_flair=True,
                                                      te=71, batch="b")))
        (s / "session.json").write_text("{}")
        (s / "qc.json").write_text(json.dumps(dict(motion_rel_mean=1.5 if i in bad_motion else float(rng.uniform(0.25, 0.4)),
                                                   motion_abs_mean=0.6)))
        scan = base_date + datetime.timedelta(days=int(rng.integers(0, 120)))
        centre_no = 100 + c
        ptid = f"{centre_no:03d}_S_{2000 + i:04d}"
        km[key] = dict(subject=ptid, date=scan.isoformat(), batch="b")
        if i not in no_dx:
            dxrows.append((2000 + i, "m12", scan + datetime.timedelta(days=int(rng.integers(-30, 30))), dx))
        dob = scan - datetime.timedelta(days=int(age * 365.25))
        demo.append((2000 + i, sex + 1, dob.year, dob.month))
        search.append((ptid, scan, "m12"))
        if i % 3 != 2:
            ucd.append((2000 + i, scan, round(truth["wmh_ml"] * float(np.exp(rng.normal(0, 0.1))), 3)))
        excl = [e for e, hit in (("E1", i in no_t1), ("E2", i in no_rev), ("E3", i in bad_motion), ("E4", i in low_qc),
                                 ("E6", i in bad_reg)) if hit]
        planted[key] = dict(dx=0 if i in no_dx else dx, centre=c, age=age, sex=sex, x_nawm=x_n, lf_nawm=f_n, i=i, excluded=excl,
                            wmh_ml=truth["wmh_ml"], low_qc=i in low_qc)
    (res / "SYNTHETIC_COHORT.json").write_text(json.dumps(dict(synthetic=True, sessions=n, note="made by adni_synth_cohort.py")))
    (root / "manifests" / "keymap.json").write_text(json.dumps(km))
    with open(root / "tables" / "DXSUM.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["PHASE", "RID", "VISCODE2", "EXAMDATE", "DIAGNOSIS"])
        for rid, vc, d, dxv in dxrows:
            w.writerow(["ADNI4", rid, vc, d.isoformat(), dxv])
    with open(root / "tables" / "PTDEMOG.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["RID", "PTGENDER", "PTDOBYY", "PTDOBMM"])
        w.writerows(demo)
    with open(root / "tables" / "UCD.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["RID", "EXAMDATE", "TOTAL_WMH"])
        for rid, d, v in ucd:
            w.writerow([rid, d.strftime("%m/%d/%Y"), v])
    with open(root / "tables" / "search.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Subject ID", "Acq Date", "Visit"])
        for ptid, d, v in search:
            w.writerow([ptid, d.strftime("%m/%d/%Y"), v])
    out = dict(planted=planted, bad_reg=sorted(f"syn_{i + 1:04d}" for i in bad_reg), low_qc=sorted(f"syn_{i + 1:04d}" for i in low_qc),
               effects=EFFECT, age_x=AGE_X, lesion=LESION, n=n, n_centres=n_centres)
    (root / "truth.json").write_text(json.dumps(out, indent=1))
    return out


def mock_wmh_runner(low_qc_keys=(), tn_extra=True):
    """The stand-in for SynthSeg + segcsvd in wmh_segment.run: reads the truth in truth_wmh/ of the session whose FLAIR it is given,
    writes the files the real runner writes (probability map, binary map, label image, SynthSeg QC csv). Planted: the probability map
    is the lesion blurred a little (0.9 inside); one of the blobs is seen only weakly (0.2) so that segcsvd misses it at 0.35."""
    import nibabel as nib
    from scipy import ndimage as ndi

    def run(flair, wd, log):
        sess = pathlib.Path(flair).parent
        t = sess / "truth_wmh"
        wmh = nib.load(str(t / "wmh_flair.nii.gz"))
        a = np.asarray(wmh.dataobj) > 0
        lab_img, nlab = ndi.label(a)
        weak = (lab_img == 1)                                   # the first blob is a missed lesion for segcsvd (and found by TrUE-Net)
        prob = ndi.gaussian_filter(np.where(weak, 0.2, 0.9) * a, 0.7)
        prob = np.clip(prob * (1.0 + 0.0), 0, 1).astype("float32")
        nib.save(nib.Nifti1Image(prob, wmh.affine), str(wd / "seg_wmh.nii.gz"))
        nib.save(nib.Nifti1Image((prob >= 0.35).astype("uint8"), wmh.affine), str(wd / "thr_seg_wmh.nii.gz"))
        syn = nib.load(str(t / "synthseg.nii.gz"))
        nib.save(nib.Nifti1Image(np.asarray(syn.dataobj).astype("int16"), syn.affine), str(wd / "synthseg.nii.gz"))
        q = 0.4 if sess.name in set(low_qc_keys) else 0.9
        (wd / "synthseg_qc.csv").write_text("subject,general white matter,general grey matter,general csf\nx,%.4f,0.9000,0.9000\n" % q)
        log += [dict(step="synthseg", seconds=0.1, peak_mb=10, rc=0), dict(step="segcsvd", seconds=0.2, peak_mb=20, rc=0)]
        return wd / "seg_wmh.nii.gz", wd / "thr_seg_wmh.nii.gz", wd / "synthseg.nii.gz"
    return run


def write_truenet_stand_in(results) -> int:
    """The second tool (TrUE-Net) is not installed, so its output is written here from the truth: the lesion probability 0.9 for every
    blob except the second one (missed by TrUE-Net). Writes wmh/truenet_prob.nii.gz for every key folder that has wmh/."""
    import nibabel as nib
    from scipy import ndimage as ndi
    n = 0
    for s in sorted(pathlib.Path(results).glob("syn_*")):
        if not (s / "wmh").exists():
            continue
        wmh = nib.load(str(s / "truth_wmh" / "wmh_flair.nii.gz"))
        a = np.asarray(wmh.dataobj) > 0
        lab_img, _ = ndi.label(a)
        prob = ndi.gaussian_filter(np.where(lab_img == 2, 0.05, 0.9) * a, 0.7).astype("float32")
        nib.save(nib.Nifti1Image(prob, wmh.affine), str(s / "wmh" / "truenet_prob.nii.gz"))
        n += 1
    return n
