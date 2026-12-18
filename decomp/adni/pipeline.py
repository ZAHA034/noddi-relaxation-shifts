"""ADNI session processing, stage «preprocess»: topup → bet → eddy → dtifit → AMICO NODDI with the manuscript's options.

Runs on the computer that holds the data. One session is one staging folder written by orchestrate.py, holding role
files: main.{nii.gz,json,bval,bvec} (the multi-shell series), optionally rev.{nii.gz,json,bval} (the reverse
phase-encoding series of the same session), t1.{nii.gz,json} and flair.{nii.gz,json}. Work happens in <session>/work/;
the kept outputs go to <session>/out/: NDI, ODI, FWF, FA, MD, brain mask, mean b0 (diffusion space, for registering the
FLAIR later), eddy motion, qc.json and timing.json, plus the T1 and FLAIR with their sidecars, the diffusion sidecars and b-values and the staging record when
present (the white-matter hyperintensity analysis and the feasibility tier come after processing; 2026-11-26).

Options are those of the manuscript's processing (decomp/remeasure/cmds.py, from timing_run.sh): b0 pair = first b0 of
the main series + first b0 of the reverse series; topup with b02b0.cnf; mean corrected b0 → bet -m -f 0.25; eddy with
default options plus --data_is_shelled (eddy_cpu takes --nthr; eddy_cuda takes the GPU given by CUDA_VISIBLE_DEVICES); dtifit; AMICO 2.1.1
NODDI with dPar 1.7e-3, dIso 3.0e-3, b0 threshold 10 and kernels regenerated per session. --data_is_shelled only skips eddy's shell check: eddy calls a shell «not shelled» when it is small against the largest
(ADNI4 Prisma: 6 directions at b = 500 against 60 at b = 2000 fails the check on FSL 6.0.7.23; 6 against 12 passes),
although the protocol is the shelled b = 0/500/1000/2000. A spatial axis of odd size
(ADNI4 Prisma has 81 slices) gets one zero slice for topup and eddy, and the kept maps are cut back to the original
grid (pad_even, as in MRtrix dwifslpreproc); data of even size are not touched. Without a reverse series,
eddy runs without --topup and the mask comes from the mean b0 of the main series; the session is flagged.

Field-map path (plan 19-6, only with run_session(fieldmap=True, field_sign=+1 or -1); without it nothing above changes): a
session without a reverse series but with fmap_mag.{nii.gz,json} (first-echo magnitude) and fmap_phase.{nii.gz,json} (phase
difference) of a Siemens GRE field map gets the field from fsl_prepare_fieldmap (rad/s, divided by 2 pi and multiplied by the
sign: Hz), extended beyond the brain edge, moved onto the diffusion grid (padded when the main series is) through a rigid
magnitude -> b0 registration, and given to eddy as --field (no --field_mat). The kept b0 and mask then come from the corrected
b0 volumes (b0c_mean, nodif_c_mask), and qc.json gets the field-map QC (fmap_qc). A session with a reverse series keeps topup;
a session with neither fails at step fieldmap_missing.

The «roi» stage (values in white-matter hyperintensities and normal-appearing white matter) is refused until the
frozen analysis plan is in the repository (plan_frozen()).
"""
from __future__ import annotations

import json
import os
import pathlib
import re
import shutil
import subprocess
import sys
import threading
import time

HERE = pathlib.Path(__file__).resolve().parent

B0_MAX_PREP = 50.0                         # first b0 = b <= 50 (manuscript)
TOPUP_CONFIG = "etc/flirtsch/b02b0.cnf"
BET_F = 0.25
PE_VEC = {"j-": "0 -1 0", "j": "0 1 0", "i": "1 0 0", "i-": "-1 0 0", "k": "0 0 1", "k-": "0 0 -1"}
DPAR, DISO, AMICO_B0_THR = 1.7e-3, 3.0e-3, 10
WM_FA = 0.3                                # QC only: white matter = FA above this inside the brain mask
STRUCTURAL = ("t1.nii.gz", "t1.json", "flair.nii.gz", "flair.json")   # copied to out/ when present; not on the DWI grid
# small records kept for the analysis after processing: scanner · series · shells · TE (feasibility tier, read once after all
# batches) and the staging record; READY is kept as ready.json
RECORDS = ("main.json", "main.bval", "rev.json", "rev.bval")
KEEP = ("NDI.nii.gz", "ODI.nii.gz", "FWF.nii.gz", "FA.nii.gz", "MD.nii.gz", "mask.nii.gz", "b0.nii.gz", "eddy_movement_rms.txt",
        "qc.json", "timing.json")
PLAN = HERE / "ANALYSIS_PLAN.md"           # the roi stage needs this file, committed, with the line «동결: 예»
# field-map path (plan 19-6)
FMAP_ROLES = ("fmap_mag.nii.gz", "fmap_phase.nii.gz")
FMAP_RECORDS = ("fmap_mag.json", "fmap_phase.json")    # copied to out/ on the field-map path only
FMAP_BET_F = 0.5                           # bet on the field-map magnitude
FMAP_DILATE = 4                            # -dilM passes that carry the field beyond the magnitude's brain edge
TWO_PI = 6.283185307179586                 # rad/s -> Hz
FMAP_MARK = "fieldmap19.json"              # <root>/manifests/: key list, field sign, eddy and FSL version of a field-map root
FMAP_SIGN_RECORD = "fmap19_sign.json"      # beside the pilot and sample lists: the sign the pilot fixed, with its eddy and FSL


def read_vals(path) -> list:
    return [float(x) for x in pathlib.Path(path).read_text().split()]


def first_b0(bvals) -> int:
    for i, b in enumerate(bvals):
        if float(b) <= B0_MAX_PREP:
            return i
    raise ValueError("no b0 volume")


def acqparams(pe_main: str, pe_rev, trt: float) -> str:
    """One line per phase-encoding direction (main first, then reverse); readout time of the main series for both lines,
    as in the manuscript."""
    lines = [f"{PE_VEC[pe_main]} {trt}"] + ([f"{PE_VEC[pe_rev]} {trt}"] if pe_rev else [])
    return "\n".join(lines) + "\n"


def index_txt(n_vol: int) -> str:
    return " ".join(["1"] * n_vol) + "\n"


def plan_commands(fsldir: str, eddy_exe: str, nthr: int, i_main: int, i_rev, amico_python: str, amico_threads: int,
                  fieldmap=None):
    """The command list of stage «preprocess» as (step, [argv, ...]); pure, nothing runs. i_rev None = no reverse series.
    fieldmap = (delta TE in ms, sign +1 or -1) gives the field-map path of a session without a reverse series (plan 19-6)."""
    if fieldmap is not None:
        if i_rev is not None:
            raise ValueError("the field-map path is for sessions without a reverse series")
        return plan_fieldmap(fsldir, eddy_exe, nthr, i_main, amico_python, amico_threads, *fieldmap)
    f = lambda exe: str(pathlib.Path(fsldir) / "bin" / exe)  # noqa: E731
    has_rev = i_rev is not None
    steps = []
    if has_rev:
        steps.append(("b0_pair", [[f("fslroi"), "main.nii.gz", "b0_main", str(i_main), "1"],
                                  [f("fslroi"), "rev.nii.gz", "b0_rev", str(i_rev), "1"],
                                  [f("fslmerge"), "-t", "b0s", "b0_main", "b0_rev"]]))
        steps.append(("topup", [[f("topup"), "--imain=b0s", "--datain=acqparams.txt",
                                 f"--config={pathlib.Path(fsldir) / TOPUP_CONFIG}", "--out=topup_res",
                                 "--iout=hifi_b0", "--fout=field"]]))
        src = "hifi_b0"
    else:
        steps.append(("b0_pair", [[f("fslroi"), "main.nii.gz", "b0_main", str(i_main), "1"]]))
        src = "b0_main"
    steps.append(("mask", [[f("fslmaths"), src, "-Tmean", f"{src}_mean"],
                           [f("bet"), f"{src}_mean", "nodif_brain", "-m", "-f", str(BET_F)]]))
    eddy = [f(eddy_exe), "--imain=main.nii.gz", "--mask=nodif_brain_mask", "--acqp=acqparams.txt", "--index=index.txt",
            "--bvecs=main.bvec", "--bvals=main.bval"] + (["--topup=topup_res"] if has_rev else []) + \
           ["--out=eddy_out", "--verbose", "--data_is_shelled"] + ([f"--nthr={nthr}"] if eddy_exe == "eddy_cpu" else [])
    steps.append(("eddy", [eddy]))
    steps.append(("bvecs", [["@clean_bvecs"]]))                 # in-process step (clean_bvecs), not a program
    steps.append(("dtifit", [[f("dtifit"), "-k", "eddy_out", "-o", "dti", "-m", "nodif_brain_mask",
                              "-r", "bvecs_rot", "-b", "main.bval"]]))
    steps.append(("amico", [[amico_python, "-I", "-B", str(HERE / "amico_fit.py"), "eddy_out.nii.gz", "main.bval",
                             "bvecs_rot", "nodif_brain_mask.nii.gz", ".", str(amico_threads)]]))
    return steps


def plan_fieldmap(fsldir: str, eddy_exe: str, nthr: int, i_main: int, amico_python: str, amico_threads: int, dte_ms: float,
                  sign: int):
    """The field-map path of plan 19-6 as (step, [argv, ...]); pure. b0 and mask as without a reverse series; the field in Hz
    (fsl_prepare_fieldmap rad/s / 2 pi x sign), dilated FMAP_DILATE times, carried onto the grid of b0_main (the padded diffusion
    grid) by the rigid magnitude -> b0 registration; eddy with --field; the corrected mean b0 and its mask for dtifit, AMICO and
    the kept files; the field-map QC (magnitude registered to the uncorrected and to the corrected mean b0)."""
    if sign not in (1, -1):
        raise ValueError("the field sign must be +1 or -1")
    if not float(dte_ms) > 0:
        raise ValueError("delta TE must be positive")
    f = lambda exe: str(pathlib.Path(fsldir) / "bin" / exe)  # noqa: E731
    steps = [("b0_pair", [[f("fslroi"), "main.nii.gz", "b0_main", str(i_main), "1"]]),
             ("mask", [[f("fslmaths"), "b0_main", "-Tmean", "b0_main_mean"],
                       [f("bet"), "b0_main_mean", "nodif_brain", "-m", "-f", str(BET_F)]]),
             ("fieldmap", [[f("bet"), "fmap_mag", "fmap_mag_brain", "-m", "-f", str(FMAP_BET_F)],
                           [f("fslmaths"), "fmap_mag_brain_mask", "-ero", "fmap_mask_ero"],
                           [f("fslmaths"), "fmap_mag_brain", "-mas", "fmap_mask_ero", "fmap_mag_brain_ero"],
                           [f("fsl_prepare_fieldmap"), "SIEMENS", "fmap_phase", "fmap_mag_brain_ero", "fmap_rads", f"{float(dte_ms):g}"],
                           [f("fslmaths"), "fmap_rads", "-div", repr(TWO_PI), "-mul", str(sign), "fmap_hz"],
                           [f("fslmaths"), "fmap_hz"] + ["-dilM"] * FMAP_DILATE + ["fmap_hz_dil"],
                           [f("flirt"), "-in", "fmap_mag_brain", "-ref", "nodif_brain", "-dof", "6", "-cost", "normmi",
                            "-omat", "fmap2b0.mat"],
                           [f("flirt"), "-in", "fmap_hz_dil", "-ref", "b0_main", "-applyxfm", "-init", "fmap2b0.mat",
                            "-interp", "trilinear", "-out", "fmap_hz_b0"]])]
    eddy = [f(eddy_exe), "--imain=main.nii.gz", "--mask=nodif_brain_mask", "--acqp=acqparams.txt", "--index=index.txt",
            "--bvecs=main.bvec", "--bvals=main.bval", "--field=fmap_hz_b0", "--out=eddy_out", "--verbose", "--data_is_shelled"] + \
           ([f"--nthr={nthr}"] if eddy_exe == "eddy_cpu" else [])
    steps.append(("eddy", [eddy]))
    steps.append(("bvecs", [["@clean_bvecs"]]))
    steps.append(("b0c", [["@mean_b0"], [f("bet"), "b0c_mean", "nodif_c", "-m", "-f", str(BET_F)]]))
    steps.append(("fmap_qc", [[f("flirt"), "-in", "fmap_mag_brain", "-ref", "b0_main_mean", "-dof", "6", "-cost", "normmi",
                               "-omat", "mag2b0u.mat", "-out", "mag_on_b0u"],
                              [f("flirt"), "-in", "fmap_mag_brain", "-ref", "b0c_mean", "-dof", "6", "-cost", "normmi",
                               "-omat", "mag2b0c.mat", "-out", "mag_on_b0c"],
                              ["@fmap_qc"]]))
    steps.append(("dtifit", [[f("dtifit"), "-k", "eddy_out", "-o", "dti", "-m", "nodif_c_mask", "-r", "bvecs_rot", "-b",
                              "main.bval"]]))
    steps.append(("amico", [[amico_python, "-I", "-B", str(HERE / "amico_fit.py"), "eddy_out.nii.gz", "main.bval",
                             "bvecs_rot", "nodif_c_mask.nii.gz", ".", str(amico_threads)]]))
    return steps


def echo_ms(v):
    """An echo time in ms from a sidecar value (dcm2niix writes seconds); None when absent."""
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    return x * 1000.0 if x < 1.0 else x


def fieldmap_echo_times(phase_sc: dict, mag_scs=()):
    """The two echo times (ms) of a Siemens GRE field map: EchoTime1 and EchoTime2 of the phase-difference sidecar; otherwise the
    first two distinct magnitude echo times; None when neither gives two increasing values."""
    t1, t2 = echo_ms((phase_sc or {}).get("EchoTime1")), echo_ms((phase_sc or {}).get("EchoTime2"))
    if t1 is not None and t2 is not None and t2 > t1:
        return t1, t2
    tes = sorted({t for t in (echo_ms((s or {}).get("EchoTime")) for s in mag_scs) if t is not None})
    if len(tes) >= 2 and tes[1] > tes[0]:
        return tes[0], tes[1]
    return None


def fieldmap_delta_te(phase_sc: dict, mag_scs=()):
    """Delta TE (ms) of a Siemens GRE field map from fieldmap_echo_times; None for an incomplete field map."""
    te = fieldmap_echo_times(phase_sc, mag_scs)
    return round(te[1] - te[0], 3) if te else None


def expected_field_sign(pe: str) -> int:
    """Plan 19-6: the field sign expected before the pilot, for a main series with phase-encoding direction pe (the diffusion
    sidecar's PhaseEncodingDirection, as main_polarity reads it). The pipeline writes pe into acqparams as the vector PE_VEC[pe]
    (j -> 0 1 0, j- -> 0 -1 0); eddy turns the field given with --field (Hz) into a displacement of field x readout time along
    that vector, as it does with the field of topup; fsl_prepare_fieldmap gives the phase difference over delta TE (rad/s) with
    the sign of the phase difference, and plan_fieldmap only divides by 2 pi. The polarity of phase encoding is therefore carried
    by acqparams and the field takes no sign of its own: +1 for every pe. Whether the sign of the Siemens phase difference
    matches the field convention of eddy and topup is not fixed by the documentation (the FUGUE guide asks for a check on data),
    so +1 is the value the acqparams imply and the pilot checks it."""
    if pe not in PE_VEC:
        raise ValueError("phase-encoding direction unknown")
    return 1


def fsl_version(fsldir) -> str:
    """The FSL version in <FSLDIR>/etc/fslversion (as preflight reads it); «unknown» when absent."""
    try:
        v = (pathlib.Path(fsldir) / "etc" / "fslversion").read_text().strip().split(":")[0]
    except (OSError, TypeError):
        return "unknown"
    return v or "unknown"


def stage_fieldmap(sess: pathlib.Path, work: pathlib.Path):
    """Link the field-map role files into work/. Returns delta TE (ms): from READY (prepare --fieldmap), else from the phase
    sidecar; None when a role file or delta TE is missing (the session then fails at fieldmap_missing)."""
    if not all((sess / n).exists() for n in FMAP_ROLES):
        return None
    try:
        dte = float((json.loads((sess / "READY").read_text()) or {}).get("fmap_dte_ms"))
    except (OSError, ValueError, TypeError, AttributeError):
        dte = None
    if dte is None or not dte > 0:
        try:
            dte = fieldmap_delta_te(json.loads((sess / "fmap_phase.json").read_text()))
        except (OSError, ValueError):
            dte = None
    if dte is None:
        return None
    for n in FMAP_ROLES:
        if not (work / n).exists():
            try:
                os.link(sess / n, work / n)
            except OSError:
                shutil.copyfile(sess / n, work / n)
    return dte


def mean_b0(work: pathlib.Path) -> int:
    """b0c_mean: the mean of the eddy-corrected volumes with b <= B0_MAX_PREP (one volume read at a time). Returns their number."""
    import nibabel as nib
    import numpy as np
    b = read_vals(work / "main.bval")
    idx = [i for i, x in enumerate(b) if x <= B0_MAX_PREP]
    if not idx:
        raise ValueError("no b0 volume")
    img = nib.load(str(work / "eddy_out.nii.gz"))
    acc = None
    for i in idx:
        v = np.asarray(img.dataobj[..., i], dtype=np.float64)
        acc = v if acc is None else acc + v
    hdr = img.header.copy()
    hdr.set_data_dtype(np.float32)
    nib.save(nib.Nifti1Image((acc / len(idx)).astype(np.float32), img.affine, hdr), str(work / "b0c_mean.nii.gz"))
    return len(idx)


def fmap_qc(work: pathlib.Path) -> dict:
    """Field-map QC (private, data zone): NMI of the magnitude registered (6 dof, normmi) to the uncorrected mean b0 inside its
    brain mask (nmi_mag_uncorr) and to the corrected mean b0 inside its brain mask (nmi_mag_corr), with the NMI of the registration
    QC (wmh_register.nmi); the 95th percentile of |field| (Hz) on the diffusion grid inside the uncorrected brain mask
    (field_abs_p95_hz). Writes fmap_qc.json in work/."""
    import nibabel as nib
    import numpy as np
    if str(HERE) not in sys.path:
        sys.path.insert(0, str(HERE))
    import wmh_register as W
    load = lambda n: np.asarray(nib.load(str(work / n)).dataobj, dtype=np.float32)  # noqa: E731
    mu, mc = load("nodif_brain_mask.nii.gz") > 0, load("nodif_c_mask.nii.gz") > 0
    fz = np.abs(load("fmap_hz_b0.nii.gz")[mu])
    q = dict(nmi_mag_uncorr=float(W.nmi(load("mag_on_b0u.nii.gz"), load("b0_main_mean.nii.gz"), mu)),
             nmi_mag_corr=float(W.nmi(load("mag_on_b0c.nii.gz"), load("b0c_mean.nii.gz"), mc)),
             field_abs_p95_hz=float(np.percentile(fz, 95)) if fz.size else None)
    (work / "fmap_qc.json").write_text(json.dumps(q))
    return q


def clean_bvecs(work: pathlib.Path) -> int:
    """eddy writes the rotated direction of a b0 volume as NaN when its b-value is small but not 0 (Siemens often
    records b0 as 5): rotating then normalising a zero vector. Such NaN make dtifit return FA = 0 everywhere and make
    AMICO refuse the scheme. Directions of volumes with b <= B0_MAX_PREP are set to 0 (a b0 has no direction); a NaN
    in a diffusion-weighted volume is an error. Writes bvecs_rot; returns the number of b0 directions set to 0."""
    import numpy as np
    b = np.array(read_vals(work / "main.bval"))
    g = np.genfromtxt(work / "eddy_out.eddy_rotated_bvecs")
    g = g if g.shape[0] == 3 else g.T
    if g.shape[1] != b.size:
        raise ValueError("rotated bvecs and bvals differ in length")
    bad = ~np.isfinite(g).all(axis=0)
    if (bad & (b > B0_MAX_PREP)).any():
        raise ValueError("non-finite rotated direction in a diffusion-weighted volume")
    g[:, b <= B0_MAX_PREP] = 0.0
    np.savetxt(work / "bvecs_rot", g, fmt="%.10f")
    return int((bad & (b <= B0_MAX_PREP)).sum())


def disk_bytes(path) -> int:
    total = 0
    for dp, _, fns in os.walk(path):
        for fn in fns:
            try:
                total += os.lstat(os.path.join(dp, fn)).st_size
            except OSError:
                pass
    return total


def fsl_env(fsldir: str, gpu=None) -> dict:
    env = dict(os.environ, FSLDIR=str(fsldir), FSLOUTPUTTYPE="NIFTI_GZ",
               PATH=f"{pathlib.Path(fsldir) / 'bin'}{os.pathsep}{os.environ.get('PATH', '')}")
    if gpu is not None:
        env["CUDA_VISIBLE_DEVICES"] = str(gpu)
    return env


FLIP = {"": "-", "-": ""}


def main_polarity(sc: dict) -> str:
    """PhaseEncodingDirection of the main series; when the sidecar holds only the axis, the sign comes from «PA» (+) or
    «AP» (-) in the series name. Raises ValueError when neither is known."""
    pe = str(sc.get("PhaseEncodingDirection") or "")
    if re.fullmatch(r"[ijk]-?", pe):
        return pe
    ax = str(sc.get("PhaseEncodingAxis") or "")
    tok = re.search(r"(?<![A-Za-z])(AP|PA)(?![A-Za-z])", str(sc.get("SeriesDescription") or sc.get("ProtocolName") or ""))
    if ax in ("i", "j", "k") and tok:
        return ax + ("" if tok.group(1) == "PA" else "-")
    raise ValueError("phase-encoding polarity unknown")


def pad_even(src, dst):
    """Copy a NIfTI to dst with one zero slice appended on every odd spatial axis (topup with b02b0.cnf subsamples by 2
    and needs even sizes; the same as MRtrix dwifslpreproc). The affine is unchanged (slices are added at the end).
    Returns the original spatial shape and whether padding was needed; without padding dst is a hard link."""
    import nibabel as nib
    import numpy as np
    img = nib.load(str(src))
    shp = tuple(img.shape[:3])
    pad = [(0, n % 2) for n in shp] + [(0, 0)] * (len(img.shape) - 3)
    if not any(p for _, p in pad[:3]):
        try:
            os.link(src, dst)
        except OSError:
            shutil.copyfile(src, dst)
        return shp, False
    hdr = img.header.copy()
    nib.save(nib.Nifti1Image(np.pad(np.asanyarray(img.dataobj), pad), img.affine, hdr), str(dst))
    return shp, True


def stage_inputs(sess: pathlib.Path, work: pathlib.Path):
    """Copy role files into work/ and write acqparams.txt and index.txt. Returns (i_main, i_rev)."""
    work.mkdir(parents=True, exist_ok=True)
    for name in ("main.bval", "main.bvec"):
        if (sess / name).exists() and not (work / name).exists():
            try:
                os.link(sess / name, work / name)
            except OSError:
                shutil.copyfile(sess / name, work / name)
    shape, padded = pad_even(sess / "main.nii.gz", work / "main.nii.gz")
    if (sess / "rev.nii.gz").exists():
        pad_even(sess / "rev.nii.gz", work / "rev.nii.gz")
    (work / "grid.json").write_text(json.dumps(dict(shape=list(shape), padded=padded)))
    main_sc = json.loads((sess / "main.json").read_text())
    bvals = read_vals(sess / "main.bval")
    i_main = first_b0(bvals)
    pe_main = main_polarity(main_sc)
    i_rev, pe_rev = None, None
    if (sess / "rev.nii.gz").exists():
        i_rev = first_b0(read_vals(sess / "rev.bval")) if (sess / "rev.bval").exists() else 0
        pe_rev = pe_main[0] + FLIP[pe_main[1:]]          # the partner was chosen as the reverse of the main series
    trt = float(main_sc.get("TotalReadoutTime") or 0.05)
    (work / "acqparams.txt").write_text(acqparams(pe_main, pe_rev, trt))
    (work / "index.txt").write_text(index_txt(len(bvals)))
    return i_main, i_rev


def qc(out: pathlib.Path) -> dict:
    """QC numbers of one session (private): mask size, white-matter voxels, white-matter medians of NDI/ODI/FWF, motion."""
    import nibabel as nib
    import numpy as np
    load = lambda n: np.asarray(nib.load(str(out / n)).dataobj, dtype=np.float32)  # noqa: E731
    m = load("mask.nii.gz") > 0
    wm = m & (load("FA.nii.gz") > WM_FA)
    res = dict(mask_voxels=int(m.sum()), wm_voxels=int(wm.sum()))
    for n in ("NDI", "ODI", "FWF"):
        v = load(f"{n}.nii.gz")[wm]
        res[f"wm_median_{n}"] = float(np.median(v)) if v.size else None
    mv = np.loadtxt(out / "eddy_movement_rms.txt", ndmin=2)
    res["motion_abs_mean"], res["motion_rel_mean"] = float(mv[:, 0].mean()), float(mv[:, 1].mean())
    return res


def validate(out: pathlib.Path) -> list:
    """Kept outputs present, maps of one shape, NODDI values inside [0, 1] within the mask."""
    import nibabel as nib
    import numpy as np
    missing = [n for n in KEEP if n not in ("qc.json", "timing.json") and not (out / n).exists()]
    if missing:
        return [f"missing {n}" for n in missing]
    shapes = {n: nib.load(str(out / n)).shape[:3] for n in KEEP if n.endswith(".nii.gz")}
    if len(set(shapes.values())) != 1:
        return ["maps differ in shape"]
    m = np.asarray(nib.load(str(out / "mask.nii.gz")).dataobj) > 0
    if not m.any():
        return ["empty brain mask"]
    load = lambda n: np.asarray(nib.load(str(out / f"{n}.nii.gz")).dataobj, dtype=np.float64)[m]  # noqa: E731
    problems = [f"{n} not finite in the mask" for n in ("NDI", "ODI", "FWF", "FA", "MD") if not np.isfinite(load(n)).all()]
    problems += [f"{n} outside [0, 1]" for n in ("NDI", "ODI", "FWF")
                 if not np.all((lambda v: (v >= -1e-6) & (v <= 1 + 1e-6))(np.nan_to_num(load(n), nan=0.0)))]
    if np.nanmedian(load("FA")) <= 0:
        problems.append("FA is zero in the mask (broken gradient directions)")
    return problems


def collect(work: pathlib.Path, out: pathlib.Path, fieldmap: bool = False) -> None:
    """Copy the kept outputs; maps made on a padded grid are cut back to the original size. The structural images
    (T1, FLAIR and sidecars) are copied from the session folder as they are. fieldmap: the field-map path (plan 19-6) keeps the
    corrected mean b0 and its mask, and the field-map sidecars."""
    out.mkdir(parents=True, exist_ok=True)
    grid = json.loads((work / "grid.json").read_text()) if (work / "grid.json").exists() else dict(padded=False)
    b0 = "hifi_b0_mean.nii.gz" if (work / "hifi_b0_mean.nii.gz").exists() else "b0_main_mean.nii.gz"
    mask = "nodif_brain_mask.nii.gz"
    if fieldmap:
        b0, mask = "b0c_mean.nii.gz", "nodif_c_mask.nii.gz"
    for src, dst in (("NDI.nii.gz", "NDI.nii.gz"), ("ODI.nii.gz", "ODI.nii.gz"), ("FWF.nii.gz", "FWF.nii.gz"),
                     ("dti_FA.nii.gz", "FA.nii.gz"), ("dti_MD.nii.gz", "MD.nii.gz"), (b0, "b0.nii.gz"),
                     (mask, "mask.nii.gz"), ("eddy_out.eddy_movement_rms", "eddy_movement_rms.txt")):
        if grid["padded"] and dst.endswith(".nii.gz"):
            import nibabel as nib
            import numpy as np
            img = nib.load(str(work / src))
            nx, ny, nz = grid["shape"]
            nib.save(nib.Nifti1Image(np.asanyarray(img.dataobj)[:nx, :ny, :nz], img.affine, img.header.copy()),
                     str(out / dst))
        else:
            shutil.copyfile(work / src, out / dst)
    for n in STRUCTURAL + RECORDS + (FMAP_RECORDS if fieldmap else ()):
        if (work.parent / n).exists():
            shutil.copyfile(work.parent / n, out / n)
    if (work.parent / "READY").exists():
        shutil.copyfile(work.parent / "READY", out / "ready.json")


def _tree_pids(pid: int) -> set:
    """The process and its descendants (Linux /proc); the GPU work of an FSL wrapper may run in a child."""
    out, todo = set(), [pid]
    while todo:
        p = todo.pop()
        out.add(p)
        try:
            for tid in os.listdir(f"/proc/{p}/task"):
                with open(f"/proc/{p}/task/{tid}/children") as fh:
                    todo += [int(c) for c in fh.read().split()]
        except OSError:
            pass
    return out


def _gpu_query() -> dict:
    """pid -> used GPU memory (MiB) of every compute process (nvidia-smi); empty when unavailable."""
    try:
        r = subprocess.run(["nvidia-smi", "--query-compute-apps=pid,used_memory", "--format=csv,noheader,nounits"],
                           capture_output=True, text=True, timeout=10)
    except (OSError, subprocess.TimeoutExpired):
        return {}
    used = {}
    for line in r.stdout.splitlines():
        try:
            pid, mib = (int(x.strip()) for x in line.split(","))
            used[pid] = used.get(pid, 0) + mib
        except ValueError:
            continue
    return used


def _run_sampled(argv, cwd, env, log, interval=2.0):
    """Run one command; while it runs, sample the GPU memory of its process tree. Returns (returncode, peak MiB)."""
    proc = subprocess.Popen(argv, cwd=cwd, env=env, stdout=log, stderr=subprocess.STDOUT)
    peak = [0]
    stop = threading.Event()

    def sample():
        while not stop.is_set():
            pids = _tree_pids(proc.pid)
            peak[0] = max(peak[0], sum(m for p, m in _gpu_query().items() if p in pids))
            stop.wait(interval)

    th = threading.Thread(target=sample, daemon=True)
    th.start()
    rc = proc.wait()
    stop.set()
    th.join()
    return rc, peak[0]


def run_session(sess, fsldir: str, eddy_exe: str = "eddy_cpu", nthr: int = 4, gpu=None, amico_python: str = None,
                amico_threads: int = 4, stage: str = "preprocess", fieldmap: bool = False, field_sign=None) -> dict:
    """Process one staging folder. Returns {"status": "done"|"failed", "step", "timing", "disk", "qc"|"problems"}.
    Messages and paths go to <session>/work/steps.log only. fieldmap=True (plan 19-6) needs field_sign +1 or -1: a session
    without a reverse series takes the field-map path or, without a complete field map, fails at fieldmap_missing; the result
    then also holds fieldmap, field_sign and fieldmap_path."""
    if stage != "preprocess":
        if not plan_frozen():
            raise SystemExit("Stopped: the roi stage waits for the frozen analysis plan; nothing was run.")
        raise SystemExit("Stopped: the roi stage is not part of this version; nothing was run.")
    if fieldmap and field_sign not in (1, -1):
        raise ValueError("the field-map path needs field_sign +1 or -1")
    sess = pathlib.Path(sess)
    work, out = sess / "work", sess / "out"
    timing, disk, gpu_peak = {}, {}, None
    t0 = time.monotonic()
    try:
        i_main, i_rev = stage_inputs(sess, work)
    except ValueError as e:
        return dict(status="failed", step="acqparams", problems=[str(e)], timing=timing, disk=disk, has_rev=None)
    except Exception as e:                                      # noqa: BLE001 — unreadable inputs; recorded, not echoed
        return dict(status="failed", step="stage_inputs", problems=[type(e).__name__], timing=timing, disk=disk,
                    has_rev=None)
    timing["stage_inputs"] = round(time.monotonic() - t0, 2)
    fmap, fm = None, {}
    if fieldmap:
        fm = dict(fieldmap=True, field_sign=field_sign, fieldmap_path=False)
        if i_rev is None:
            dte = stage_fieldmap(sess, work)
            if dte is None:
                return dict(status="failed", step="fieldmap_missing", problems=["no complete field map"], timing=timing,
                            disk=disk, has_rev=False, **fm)
            fmap, fm["fieldmap_path"] = (dte, field_sign), True
    env = fsl_env(fsldir, gpu)
    with open(work / "steps.log", "a", encoding="utf-8") as log:
        for step, cmds in plan_commands(fsldir, eddy_exe, nthr, i_main, i_rev, amico_python or sys.executable,
                                        amico_threads, fieldmap=fmap):
            t = time.monotonic()
            for argv in cmds:
                log.write("$ " + " ".join(argv) + "\n")
                log.flush()
                if argv == ["@clean_bvecs"]:
                    try:
                        n_fixed = clean_bvecs(work)
                        log.write(f"b0 directions set to 0: {n_fixed}\n")
                        rc = 0
                    except (ValueError, OSError) as e:
                        log.write(f"bvecs: {e}\n")
                        rc = 1
                elif argv in (["@mean_b0"], ["@fmap_qc"]):          # in-process steps of the field-map path
                    try:
                        (mean_b0 if argv == ["@mean_b0"] else fmap_qc)(work)
                        rc = 0
                    except Exception as e:                      # noqa: BLE001 — recorded in the private log
                        log.write(f"{argv[0][1:]}: {type(e).__name__}: {e}\n")
                        rc = 1
                elif step == "eddy" and eddy_exe == "eddy_cuda":
                    rc, gpu_peak = _run_sampled(argv, work, env, log)
                else:
                    rc = subprocess.run(argv, cwd=work, env=env, stdout=log, stderr=subprocess.STDOUT).returncode
                if rc != 0:
                    timing[step] = round(time.monotonic() - t, 2)
                    return dict(status="failed", step=step, returncode=rc, timing=timing, disk=disk,
                                has_rev=i_rev is not None, gpu_mem_peak_mib=gpu_peak, **fm)
            timing[step] = round(time.monotonic() - t, 2)
            disk[step] = disk_bytes(sess)
    collect(work, out, fieldmap=fmap is not None)
    problems = validate(out)
    if problems:
        return dict(status="failed", step="validate", problems=problems, timing=timing, disk=disk,
                    has_rev=i_rev is not None, **fm)
    q = qc(out)
    if fmap is not None:
        q.update(json.loads((work / "fmap_qc.json").read_text()))
    timing["total"] = round(time.monotonic() - t0, 2)
    res = dict(status="done", step="preprocess", timing=timing, disk=disk, disk_peak=max(disk.values() or [0]),
               qc=q, has_rev=i_rev is not None, eddy=eddy_exe, gpu_mem_peak_mib=gpu_peak, **fm)
    (out / "qc.json").write_text(json.dumps(q, indent=1))
    (out / "timing.json").write_text(json.dumps(dict(timing=timing, disk=disk, gpu_mem_peak_mib=gpu_peak), indent=1))
    return res


def prune(sess) -> None:
    """Delete everything of a session except out/ (inputs, work files, logs)."""
    sess = pathlib.Path(sess)
    for p in sess.iterdir():
        if p.name == "out":
            continue
        shutil.rmtree(p) if p.is_dir() else p.unlink()


def plan_frozen() -> bool:
    """True only when ANALYSIS_PLAN.md is tracked by git and holds the line «동결: 예»."""
    if not PLAN.exists() or "동결: 예" not in PLAN.read_text(encoding="utf-8"):
        return False
    r = subprocess.run(["git", "ls-files", "--error-unmatch", str(PLAN)], cwd=HERE, capture_output=True, text=True)
    return r.returncode == 0
