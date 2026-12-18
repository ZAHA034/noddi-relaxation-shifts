"""Bring the white-matter hyperintensity (WMH) mask from FLAIR space into diffusion space, with a numeric registration QC.

Run in the data zone after wmh_segment.py. This stage does not read NODDI values, so it may run before the analysis plan is
frozen (it reads only the kept mean b0, the diffusion brain mask, the FLAIR, optionally the T1, and the WMH mask).

Per key folder results/<key>/ (inputs: flair.nii.gz, b0.nii.gz, mask.nii.gz, wmh/wmh_flair.nii.gz, wmh/synthseg.nii.gz):
  1. bet on the FLAIR (brain image and binary mask); the diffusion brain image is b0 x mask.
  2. flirt FLAIR brain -> diffusion b0 brain, 6 degrees of freedom, cost normmi (contrast differs between FLAIR and b0).
  3. QC numbers: (a) Dice of the FLAIR brain mask carried to diffusion space against the diffusion brain mask, (b) normalised
     mutual information (Studholme) of the carried FLAIR and b0 inside the diffusion mask, against the same number for the
     header-only alignment (identity in world space), (c) size of the rigid transform read in world (scanner) coordinates
     (translation mm, rotation degrees; world_size).
     A session passes when Dice >= min_dice, NMI gain >= min_nmi_gain, translation <= max_trans_mm and rotation <=
     max_rot_deg. The four numbers are parameters (Params); the defaults are placeholders that the analysis plan must fix
     before any real session is registered, because the thresholds cannot be tuned on the ADNI data.
  4. Masks made in FLAIR space are carried to the diffusion grid as partial-volume fractions: every diffusion voxel is cut into
     supersample^3 sub-points, each is moved into FLAIR / SynthSeg space with the inverse of the registration (as a world
     matrix, checked against flirt's own resampling in the tests) and read by nearest neighbour; the fraction of sub-points
     inside the mask is the value. Maps written in wmh/ (float, diffusion grid): f_wmh (binary WMH without SynthSeg cortex,
     ventricle, CSF, cerebellum, brainstem labels), f_wmh_any (WMH anywhere), f_wm (SynthSeg cerebral white matter, labels
     2 and 41), f_csf (ventricles and CSF); wmh_dwi.nii.gz = f_wmh >= f_wmh_cut (default 0.5) inside the diffusion mask.
     With --with-t1 the T1 white-matter partial volume (FAST) is carried by flirt and cut at wm_pve (default 0.9):
     wmh/wm_dwi.nii.gz (for roi_extract --nawm-source t1), with its own QC.
Writes only inside results/<key>/wmh/ (participant-level, data zone): flair2b0.mat, f_*.nii.gz, wmh_dwi.nii.gz, register_qc.json.
Needs wmh/wmh_flair.nii.gz and wmh/synthseg.nii.gz from wmh_segment.py.
Resumable: a key with register_qc.json is skipped unless --force. Stop: make the file <results>/_analysis/STOP (running
sessions finish, no new one starts; delete it to go on). Parallel workers run one FSL command chain each.
Terminal and the optional share report: counts and masked group-level medians only (cells of 1 to 4 read <5).

    python wmh_register.py <results folder> --fsldir $FSLDIR [--workers 16] [--with-t1] [--out <share>/wmh_register_summary.md]
    python wmh_register.py --selftest      (needs FSL; skipped output says so when FSLDIR is not set)
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import dataclasses
import json
import math
import os
import pathlib
import shutil
import statistics
import subprocess
import sys
import tempfile

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import adni_common as C  # noqa: E402


BBR_TIMEOUT_S = 900                   # a normal BBR run takes seconds to a minute; a longer one is a failure of that session
MIN_WMSEG_VOX = 1000                  # white-matter voxels that BBR needs at least in the FLAIR-space map


@dataclasses.dataclass
class Params:
    min_dice: float = 0.85            # placeholder: fixed in the analysis plan before real sessions are registered
    min_nmi_gain: float = 0.0         # NMI(registered) - NMI(header alignment) must be at least this
    max_trans_mm: float = 40.0
    max_rot_deg: float = 30.0
    f_wmh: float = 0.5                # a diffusion voxel is WMH when this fraction of it is WMH (ANALYSIS_PLAN F_WMH)
    supersample: int = 3              # sub-points per axis of a diffusion voxel (ANALYSIS_PLAN SUPERSAMPLE)
    wm_pve: float = 0.9               # T1 white-matter partial-volume cut
    bet_f: float = 0.3                # bet fractional intensity on FLAIR and T1
    method: str = "normmi"            # "normmi" (FLAIR -> b0, normalised mutual information) or "normmi+bbr" (ANALYSIS_PLAN 5-1: b0 -> FLAIR
                                      # by normmi, then boundary-based registration on the SynthSeg white matter plus WMH, inverted)


# ------------------------------------------------------------------ numbers (nibabel and numpy, imported on use)
def _nib():
    import nibabel as nib
    import numpy as np
    return nib, np


def nmi(a, b, mask=None, bins: int = 48) -> float:
    """Normalised mutual information (H(a) + H(b)) / H(a, b) of two arrays inside a mask; 1 = independent, up to 2."""
    import numpy as np
    a, b = np.asarray(a, float).ravel(), np.asarray(b, float).ravel()
    if mask is not None:
        m = np.asarray(mask).ravel() > 0
        a, b = a[m], b[m]
    if a.size < 100 or a.std() == 0 or b.std() == 0:
        return float("nan")
    h, _, _ = np.histogram2d(a, b, bins=bins)
    p = h / h.sum()
    pa, pb = p.sum(1), p.sum(0)
    ent = lambda q: -float(np.sum(q[q > 0] * np.log(q[q > 0])))  # noqa: E731
    return (ent(pa) + ent(pb)) / ent(p)


def dice(a, b) -> float:
    import numpy as np
    a, b = np.asarray(a) > 0, np.asarray(b) > 0
    s = a.sum() + b.sum()
    return float(2.0 * (a & b).sum() / s) if s else float("nan")


def transform_size(mat) -> tuple:
    """(translation in mm, rotation in degrees) of a 4x4 FSL matrix (affine part is not decomposed: the rotation angle is
    taken from the polar factor of its linear part, so a scaling does not count as rotation)."""
    import numpy as np
    m = np.asarray(mat, float).reshape(4, 4)
    u, _, vt = np.linalg.svd(m[:3, :3])
    r = u @ vt
    ang = math.degrees(math.acos(max(-1.0, min(1.0, (np.trace(r) - 1.0) / 2.0))))
    return float(np.linalg.norm(m[:3, 3])), ang


def read_mat(path):
    import numpy as np
    return np.loadtxt(path).reshape(4, 4)


# ------------------------------------------------------------------ world matrix and partial-volume fractions
LABELS_WM = (2, 41)                                   # SynthSeg cerebral white matter
LABELS_CSF = (4, 5, 43, 44, 14, 15, 24)               # lateral and third and fourth ventricle, CSF
LABELS_NOT_WMH = (0, 3, 42, 4, 5, 43, 44, 14, 15, 24, 7, 8, 46, 47, 16)   # cortex, ventricles, CSF, cerebellum, brainstem


def scaled(img):
    """voxel -> FSL scaled-mm matrix of an image: voxel size times index, x counted from the other end when the sform is
    left-handed (determinant > 0), as FSL does."""
    import numpy as np
    z = [float(v) for v in img.header.get_zooms()[:3]]
    d = np.diag(z + [1.0])
    if np.linalg.det(img.affine[:3, :3]) > 0:
        d[0, 0] = -z[0]
        d[0, 3] = (img.shape[0] - 1) * z[0]
    return d


def world_matrix(mat, src_img, ref_img):
    """4x4 world(src) -> world(ref) from a FLIRT matrix (src = flirt -in, ref = flirt -ref)."""
    import numpy as np
    return ref_img.affine @ np.linalg.inv(scaled(ref_img)) @ np.asarray(mat, float) @ scaled(src_img) @ np.linalg.inv(src_img.affine)


def header_matrix(src_img, ref_img):
    """The FLIRT matrix (src = flirt -in, ref = flirt -ref) that places src where its header says, i.e. world(src) -> world(ref)
    is the identity. An identity FLIRT matrix does not do this: FLIRT works in each image's own scaled-voxel coordinates, whose
    origin is a corner of the field of view, so two series with different fields of view are then misplaced."""
    import numpy as np
    return scaled(ref_img) @ np.linalg.inv(ref_img.affine) @ src_img.affine @ np.linalg.inv(scaled(src_img))


def world_size(mat, src_img, ref_img) -> tuple:
    """(translation in mm, rotation in degrees) of a FLIRT matrix read in scanner (world) coordinates: how far the registration
    moved src away from where its header put it. The translation of the matrix itself (transform_size) also holds the offset
    between the two fields of view and is not a movement."""
    return transform_size(world_matrix(mat, src_img, ref_img))


def sample_fractions(wmh_img, seg_img, w_src2ref, ref_img, ss: int = 3) -> dict:
    """Fractions on the grid of ref_img (shape of the diffusion volume): f_wmh, f_wmh_any, f_wm, f_csf. The WMH image is
    binary on the FLAIR grid, the SynthSeg image holds labels on its own grid; both are read at the sub-points."""
    import numpy as np
    from scipy import ndimage as ndi
    nx, ny, nz = ref_img.shape[:3]
    back_w = np.linalg.inv(w_src2ref)
    to_wmh = np.linalg.inv(wmh_img.affine) @ back_w @ ref_img.affine
    to_seg = np.linalg.inv(seg_img.affine) @ back_w @ ref_img.affine
    wmh = np.asarray(wmh_img.dataobj) > 0.5
    lab = np.rint(np.asarray(seg_img.dataobj)).astype(np.int16)
    off = (np.arange(ss) + 0.5) / ss - 0.5
    ii = (np.arange(nx)[:, None] + off[None, :]).ravel()
    jj = (np.arange(ny)[:, None] + off[None, :]).ravel()
    out = {k: np.zeros((nx, ny, nz), np.float32) for k in ("f_wmh", "f_wmh_any", "f_wm", "f_csf")}
    gi, gj = np.meshgrid(ii, jj, indexing="ij")
    for k in range(nz):
        pts = np.stack([np.repeat(gi[..., None], ss, 2), np.repeat(gj[..., None], ss, 2),
                        np.broadcast_to(k + off, gi.shape + (ss,)), np.ones(gi.shape + (ss,))])
        flat = pts.reshape(4, -1)
        cw = ndi.map_coordinates(wmh.astype(np.uint8), (to_wmh @ flat)[:3], order=0, mode="constant", cval=0) > 0
        cl = ndi.map_coordinates(lab, (to_seg @ flat)[:3], order=0, mode="constant", cval=0)
        shape = (nx, ss, ny, ss, ss)
        blk = lambda m: m.reshape(shape).mean((1, 3, 4))  # noqa: E731
        ok = cw & ~np.isin(cl, LABELS_NOT_WMH)
        out["f_wmh"][:, :, k], out["f_wmh_any"][:, :, k] = blk(ok), blk(cw)
        out["f_wm"][:, :, k], out["f_csf"][:, :, k] = blk(np.isin(cl, LABELS_WM)), blk(np.isin(cl, LABELS_CSF))
    return out


# ------------------------------------------------------------------ FSL
def fsl(env, *argv, cwd=None, log=None, timeout=None) -> None:
    r = subprocess.run([str(a) for a in argv], cwd=cwd, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                       timeout=timeout)
    if log is not None:
        log.append(f"$ {pathlib.Path(argv[0]).name} rc={r.returncode}")
    if r.returncode != 0:
        raise RuntimeError(f"{pathlib.Path(str(argv[0])).name} failed")


def fsl_first_number(env, *argv) -> float:
    """Run an FSL command and return the first number it prints (flirt with measurecost1.sch prints the cost first)."""
    r = subprocess.run([str(a) for a in argv], env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"{pathlib.Path(str(argv[0])).name} failed")
    return float(r.stdout.split()[0])


def make_wmseg(sess, wd) -> pathlib.Path:
    """White-matter map in FLAIR space for BBR: SynthSeg cerebral white matter (2, 41) united with the binary WMH masks that exist
    (segcsvd, and TrUE-Net when it was run). Other grids are resampled to the FLAIR grid by nearest neighbour."""
    nib, np = _nib()
    from nibabel.processing import resample_from_to
    fl = nib.load(str(sess / "flair.nii.gz"))
    to_fl = lambda f: resample_from_to(nib.load(str(f)), (fl.shape[:3], fl.affine), order=0)  # noqa: E731
    wm = np.isin(np.rint(np.asarray(to_fl(sess / "wmh" / "synthseg.nii.gz").dataobj)).astype(int), LABELS_WM)
    for name in ("wmh_flair.nii.gz", "truenet_bin.nii.gz"):
        if (sess / "wmh" / name).exists():
            wm |= np.asarray(to_fl(sess / "wmh" / name).dataobj) > 0
    if int(wm.sum()) < MIN_WMSEG_VOX:                       # flirt -cost bbr with an (almost) empty map does not stop by itself
        raise ValueError("white-matter map too small for BBR")
    out = wd / "wmseg.nii.gz"
    nib.save(nib.Nifti1Image(wm.astype("uint8"), fl.affine), str(out))
    return out


def _register_one(env, fsldir, src, ref_brain, ref_mask, wd, p: Params, tag: str, log, bbr_inputs=None) -> dict:
    """bet src, flirt to ref; QC against ref_mask. Returns the QC dict and leaves <tag>2b0.mat, <tag>_brain(_mask) in wd.
    bbr_inputs = (b0 image, wm segmentation in FLAIR space), used when p.method == "normmi+bbr": the transform is then found as
    in the plan (b0 -> FLAIR with normmi, then BBR starting from it, then inverted); the QC below is the same."""
    nib, np = _nib()
    b = pathlib.Path(fsldir) / "bin"
    fsl(env, b / "bet", src, wd / f"{tag}_brain", "-m", "-f", p.bet_f, log=log)   # no -R/-B: they need dc, which this server lacks
    bbr_cost = None
    if bbr_inputs is not None:
        b0_img, wmseg = bbr_inputs
        sch = pathlib.Path(fsldir) / "etc" / "flirtsch"
        fsl(env, b / "flirt", "-in", ref_brain, "-ref", wd / f"{tag}_brain.nii.gz", "-omat", wd / "b02flair_init.mat", "-dof", 6,
            "-cost", "normmi", log=log)
        fsl(env, b / "flirt", "-in", b0_img, "-ref", src, "-dof", 6, "-cost", "bbr", "-wmseg", wmseg, "-init",
            wd / "b02flair_init.mat", "-omat", wd / "b02flair.mat", "-schedule", sch / "bbr.sch", "-bbrtype", "signed", log=log,
            timeout=BBR_TIMEOUT_S)
        fsl(env, b / "convert_xfm", "-omat", wd / f"{tag}2b0.mat", "-inverse", wd / "b02flair.mat", log=log)
        bbr_cost = fsl_first_number(env, b / "flirt", "-in", b0_img, "-ref", src, "-init", wd / "b02flair.mat", "-wmseg", wmseg,
                                    "-schedule", sch / "measurecost1.sch", "-cost", "bbr")
        fsl(env, b / "flirt", "-in", wd / f"{tag}_brain.nii.gz", "-ref", ref_brain, "-applyxfm", "-init", wd / f"{tag}2b0.mat",
            "-out", wd / f"{tag}_in_b0.nii.gz", "-interp", "trilinear", log=log)
    else:
        fsl(env, b / "flirt", "-in", wd / f"{tag}_brain.nii.gz", "-ref", ref_brain, "-omat", wd / f"{tag}2b0.mat", "-out",
            wd / f"{tag}_in_b0.nii.gz", "-dof", 6, "-cost", "normmi", "-interp", "trilinear", log=log)
    fsl(env, b / "flirt", "-in", wd / f"{tag}_brain_mask.nii.gz", "-ref", ref_brain, "-applyxfm", "-init",
        wd / f"{tag}2b0.mat", "-out", wd / f"{tag}_mask_in_b0.nii.gz", "-interp", "nearestneighbour", log=log)
    src_img, ref_img = nib.load(str(wd / f"{tag}_brain.nii.gz")), nib.load(str(ref_brain))
    hdr = wd / "header.mat"                               # header-only placement (plan 5-3, 0): world(src) -> world(ref) = identity
    np.savetxt(hdr, header_matrix(src_img, ref_img), fmt="%.10f")
    fsl(env, b / "flirt", "-in", wd / f"{tag}_brain.nii.gz", "-ref", ref_brain, "-applyxfm", "-init", hdr,
        "-out", wd / f"{tag}_init_in_b0.nii.gz", "-interp", "trilinear", log=log)
    ref = nib.load(str(ref_brain)).get_fdata()
    msk = nib.load(str(ref_mask)).get_fdata() > 0
    reg = nib.load(str(wd / f"{tag}_in_b0.nii.gz")).get_fdata()
    ini = nib.load(str(wd / f"{tag}_init_in_b0.nii.gz")).get_fdata()
    fm = nib.load(str(wd / f"{tag}_mask_in_b0.nii.gz")).get_fdata() > 0
    d = dice(fm, msk)
    n_reg, n_ini = nmi(reg, ref, msk), nmi(ini, ref, msk)
    t, r = world_size(read_mat(wd / f"{tag}2b0.mat"), src_img, ref_img)      # movement in the scanner, not FSL's own frame
    out = dict(dice=round(d, 4), nmi=round(n_reg, 4), nmi_header=round(n_ini, 4), nmi_gain=round(n_reg - n_ini, 4),
               trans_mm=round(t, 2), rot_deg=round(r, 2))
    if bbr_cost is not None:
        out["bbr_cost"] = round(bbr_cost, 6)
    out["pass"] = bool(d >= p.min_dice and (n_reg - n_ini) >= p.min_nmi_gain and t <= p.max_trans_mm and r <= p.max_rot_deg)
    return out


def carry(env, fsldir, src, ref, mat, dst, interp="trilinear") -> None:
    fsl(env, pathlib.Path(fsldir) / "bin" / "flirt", "-in", src, "-ref", ref, "-applyxfm", "-init", mat, "-out", dst,
        "-interp", interp)


def register_session(sess, fsldir, p: Params = Params(), with_t1: bool = False, force: bool = False) -> dict:
    """Register one key folder; returns {"status": "done"|"skipped"|"failed", "pass": bool|None, ...numbers}. Messages and
    paths never go to the terminal; a failure carries only the step name."""
    sess = pathlib.Path(sess)
    out = sess / "wmh"
    qc_f = out / "register_qc.json"
    if qc_f.exists() and not force:
        q = C.read_json(qc_f) or {}
        return dict(q, status="skipped")
    wmh_f, syn_f = out / "wmh_flair.nii.gz", out / "synthseg.nii.gz"
    need = [sess / "flair.nii.gz", sess / "b0.nii.gz", sess / "mask.nii.gz", wmh_f, syn_f] + ([sess / "t1.nii.gz"] if with_t1 else [])
    if not all(f.exists() for f in need):
        return dict(status="failed", step="inputs", **{"pass": None})
    env = PL_env(fsldir)
    log, step = [], "start"
    try:
        nib, np = _nib()
        with tempfile.TemporaryDirectory(dir=out) as td:
            wd = pathlib.Path(td)
            fsl(env, pathlib.Path(fsldir) / "bin" / "fslmaths", sess / "b0.nii.gz", "-mas", sess / "mask.nii.gz", wd / "b0_brain",
                log=log)
            step = "flair"
            bbr = ((sess / "b0.nii.gz", make_wmseg(sess, wd)) if p.method == "normmi+bbr" else None)
            q = _register_one(env, fsldir, sess / "flair.nii.gz", wd / "b0_brain.nii.gz", sess / "mask.nii.gz", wd, p, "flair", log, bbr)
            shutil.copyfile(wd / "flair2b0.mat", out / "flair2b0.mat")
            step = "carry"
            ref_img = nib.load(str(sess / "b0.nii.gz"))
            mask = nib.load(str(sess / "mask.nii.gz")).get_fdata() > 0
            w = world_matrix(read_mat(wd / "flair2b0.mat"), nib.load(str(wd / "flair_brain.nii.gz")), ref_img)
            wmh_img, syn_img = nib.load(str(wmh_f)), nib.load(str(syn_f))
            fr = sample_fractions(wmh_img, syn_img, w, ref_img, p.supersample)
            for name, arr in fr.items():
                nib.save(nib.Nifti1Image(arr, ref_img.affine), str(out / f"{name}.nii.gz"))
            wmh = ((fr["f_wmh"] >= p.f_wmh) & mask).astype("uint8")
            nib.save(nib.Nifti1Image(wmh, ref_img.affine), str(out / "wmh_dwi.nii.gz"))
            vox_f = float(np.prod(wmh_img.header.get_zooms()[:3]))
            vox_d = float(np.prod(ref_img.header.get_zooms()[:3]))
            q.update(wmh_flair_ml=round(float((np.asarray(wmh_img.dataobj) > 0.5).sum()) * vox_f / 1000.0, 3),
                     wmh_dwi_ml=round(float(wmh.sum()) * vox_d / 1000.0, 3), wmh_dwi_vox=int(wmh.sum()),
                     f_wmh_sum_ml=round(float(fr["f_wmh"][mask].sum()) * vox_d / 1000.0, 3))
            if with_t1:
                step = "t1"
                t = _register_one(env, fsldir, sess / "t1.nii.gz", wd / "b0_brain.nii.gz", sess / "mask.nii.gz", wd, p, "t1", log)
                step = "t1_tissue"
                fsl(env, pathlib.Path(fsldir) / "bin" / "fast", "-n", 3, "-t", 1, "-o", wd / "t1seg", wd / "t1_brain.nii.gz")
                carry(env, fsldir, wd / "t1seg_pve_2.nii.gz", sess / "b0.nii.gz", wd / "t12b0.mat", wd / "wm_dwi_pve.nii.gz")
                pve = nib.load(str(wd / "wm_dwi_pve.nii.gz")).get_fdata()
                nib.save(nib.Nifti1Image(((pve >= p.wm_pve) & mask).astype("uint8"), ref_img.affine), str(out / "wm_dwi.nii.gz"))
                q["t1"] = t
                q["pass"] = bool(q["pass"] and t["pass"])
    except Exception as e:                                   # noqa: BLE001 — recorded as a failure, never echoed
        return dict(status="failed", step=step, error=type(e).__name__, **{"pass": None})
    q.update(status="done", params=dataclasses.asdict(p))
    C.atomic_write(qc_f, json.dumps(q, indent=1))
    return q


def PL_env(fsldir):
    return C.PL.fsl_env(fsldir)


# ------------------------------------------------------------------ run over a results folder
def run(results, fsldir, workers: int = 4, p: Params = Params(), with_t1: bool = False, force: bool = False) -> dict:
    keys = [d for d in C.session_dirs(results) if (d / "flair.nii.gz").exists() or (d / "wmh").exists()]
    counts = {"done": 0, "skipped": 0, "failed": 0, "deferred": 0, "pass": 0, "fail": 0}
    rows = []

    def one(d):
        if C.stop_requested(results):                      # a STOP file: finish what runs, start nothing new
            return dict(status="deferred", **{"pass": None})
        return register_session(d, fsldir, p, with_t1, force)
    with cf.ThreadPoolExecutor(max_workers=max(1, workers)) as ex:
        for res in ex.map(one, keys):
            counts[res["status"]] += 1
            if res["status"] not in ("failed", "deferred"):
                counts["pass" if res.get("pass") else "fail"] += 1
                rows.append(res)
    counts["sessions"] = len(keys)
    counts["_rows"] = rows
    return counts


def _q(sorted_values, q: float) -> float:
    """Quartile by linear interpolation of a sorted list (the report shows quartiles, never the smallest or largest value: plan 13)."""
    n = len(sorted_values)
    pos = q * (n - 1)
    lo = int(pos)
    return sorted_values[lo] + (sorted_values[min(lo + 1, n - 1)] - sorted_values[lo]) * (pos - lo)


def report(counts, p: Params, k: int = C.K_MIN) -> str:
    rows = counts["_rows"]
    out = ["# WMH registration to diffusion space: group-level summary", "",
           f"Made by wmh_register.py, sha256 starts {C.script_id(__file__)}. Cells of 1 to 4 sessions read <5.", "",
           f"Rule: Dice >= {p.min_dice:g}, NMI gain >= {p.min_nmi_gain:g}, translation <= {p.max_trans_mm:g} mm, rotation <= "
           f"{p.max_rot_deg:g} degrees; WMH fraction cut {p.f_wmh:g}, supersample {p.supersample}.", "",
           f"Sessions: {C.cell(counts['sessions'], k)}; registered now {C.cell(counts['done'], k)}; skipped (done before) "
           f"{C.cell(counts['skipped'], k)}; failed {C.cell(counts['failed'], k)}; not started (stop file) {C.cell(counts['deferred'], k)}; QC pass {C.cell(counts['pass'], k)}; QC fail "
           f"{C.cell(counts['fail'], k)}.", ""]
    if len(rows) >= k:
        out += ["| number | median | lower quartile | upper quartile |", "|---|---|---|---|"]
        for name in ("dice", "nmi_gain", "trans_mm", "rot_deg"):
            v = sorted(r[name] for r in rows if name in r)
            if len(v) >= k:
                out.append(f"| {name} | {statistics.median(v):.3f} | {_q(v, 0.25):.3f} | {_q(v, 0.75):.3f} |")
        vol = [(r["wmh_flair_ml"], r["wmh_dwi_ml"]) for r in rows if "wmh_flair_ml" in r and r["wmh_flair_ml"] > 0]
        if len(vol) >= k:
            ratio = sorted(b / a for a, b in vol)
            out.append(f"| WMH volume in diffusion space divided by the volume in FLAIR space | {statistics.median(ratio):.3f} | {_q(ratio, 0.25):.3f} | {_q(ratio, 0.75):.3f} |")
        out.append("")
    return "\n".join(out)


# ------------------------------------------------------------------ synthetic data and self test
def make_phantom(sess, shift=(6.0, -4.0, 3.0), rot_deg=7.0, seed=0, with_t1=False, wm_vals=None, les_vals=None, lesion_r=3.5,
                 fov_pad=0) -> dict:
    """Write a synthetic key folder: a brain-like head, a FLAIR (1 mm, rotated and shifted), a b0 (2 mm, EPI-like contrast),
    the diffusion brain mask, a WMH mask and probability in FLAIR space (blobs planted in the white matter). Returns the
    planted truth: WMH volume (ml) in the true diffusion frame. fov_pad > 0 widens the FLAIR field of view by that many voxels
    at the low end of each axis with the world position of every tissue voxel unchanged (as on a scanner, where the FLAIR and
    the diffusion series cover different fields of view): FSL's own coordinates then differ from the world by that offset."""
    nib, np = _nib()
    from scipy import ndimage as ndi
    sess = pathlib.Path(sess)
    (sess / "wmh").mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)
    n = 96                                           # 1 mm grid, world = voxel index (mm)
    g = np.stack(np.meshgrid(*[np.arange(n) - n / 2.0] * 3, indexing="ij"))
    r = np.sqrt((g[0] / 36) ** 2 + (g[1] / 44) ** 2 + (g[2] / 32) ** 2)
    skull = (r < 1.15) & (r >= 1.0)
    brain = r < 1.0
    wm = r < 0.62
    csf_v = (np.sqrt((g[0] / 9) ** 2 + (g[1] / 14) ** 2 + (g[2] / 8) ** 2) < 1.0) & wm
    gm = brain & ~wm
    wmh = np.zeros((n, n, n), bool)
    for c in ((-14, 6, 4), (10, -12, 2), (6, 14, -6), (-8, -10, 8)):
        wmh |= (np.sqrt(sum((g[i] - c[i]) ** 2 for i in range(3))) < lesion_r)
    wmh &= wm & ~csf_v
    flair = np.zeros((n, n, n))
    flair[gm] = 0.55
    flair[wm] = 0.35
    flair[csf_v] = 0.05
    flair[wmh] = 0.95
    flair[skull] = 0.4
    flair += rng.normal(0, 0.015, flair.shape)
    t1 = np.zeros((n, n, n))
    t1[gm], t1[wm], t1[csf_v], t1[skull] = 0.55, 0.85, 0.08, 0.3
    t1 += rng.normal(0, 0.015, t1.shape)
    b0 = np.zeros((n, n, n))
    b0[gm] = 0.6
    b0[wm] = 0.45
    b0[csf_v] = 1.0                                  # CSF bright on b0, dark on FLAIR: contrast differs between the two
    b0[wmh] = 0.7
    b0[skull] = 0.2
    b0 += rng.normal(0, 0.02, b0.shape)
    th = math.radians(rot_deg)
    rotm = np.array([[math.cos(th), -math.sin(th), 0], [math.sin(th), math.cos(th), 0], [0, 0, 1]])
    c = np.array([n / 2.0] * 3)
    # b0 frame = FLAIR frame moved by (rotm, shift): b0 voxel x (mm) shows FLAIR location rotm^-1 (x - c - shift) + c
    inv = rotm.T
    off = c - inv @ (c + np.array(shift))
    b0_mov = ndi.affine_transform(b0, inv, offset=off, order=1)
    wmh_in_b0 = ndi.affine_transform(wmh.astype(float), inv, offset=off, order=1) > 0.5
    brain_in_b0 = ndi.affine_transform(brain.astype(float), inv, offset=off, order=1) > 0.5
    # 2 mm diffusion grid: block-average the 1 mm b0 and keep the world frame (affine scales by 2)
    b2 = b0_mov[:96, :96, :96].reshape(48, 2, 48, 2, 48, 2).mean((1, 3, 5))
    mask2 = brain_in_b0.reshape(48, 2, 48, 2, 48, 2).mean((1, 3, 5)) > 0.5
    wmh2 = wmh_in_b0.reshape(48, 2, 48, 2, 48, 2).mean((1, 3, 5))
    a1, a2 = np.diag([1.0, 1.0, 1.0, 1.0]), np.diag([2.0, 2.0, 2.0, 1.0])
    a2[:3, 3] = 0.5
    a1[:3, 3] = -float(fov_pad)
    fv = (lambda x: np.pad(x, [(fov_pad, 0)] * 3)) if fov_pad else (lambda x: x)       # FLAIR-grid images only
    nib.save(nib.Nifti1Image(fv(flair).astype("float32"), a1), str(sess / "flair.nii.gz"))
    if with_t1:
        nib.save(nib.Nifti1Image(fv(t1).astype("float32"), a1), str(sess / "t1.nii.gz"))
    nib.save(nib.Nifti1Image(b2.astype("float32"), a2), str(sess / "b0.nii.gz"))
    nib.save(nib.Nifti1Image(mask2.astype("uint8"), a2), str(sess / "mask.nii.gz"))
    nib.save(nib.Nifti1Image((wmh2 > 0.5).astype("uint8"), a2), str(sess / "truth_wmh_dwi.nii.gz"))     # planted truth, for tests
    nib.save(nib.Nifti1Image(fv(wmh).astype("float32"), a1), str(sess / "wmh" / "wmh_prob.nii.gz"))
    nib.save(nib.Nifti1Image(fv(wmh).astype("uint8"), a1), str(sess / "wmh" / "wmh_flair.nii.gz"))
    lab = np.zeros((n, n, n), "int16")
    lab[gm], lab[wm], lab[csf_v] = 3, 2, 4
    nib.save(nib.Nifti1Image(fv(lab), a1), str(sess / "wmh" / "synthseg.nii.gz"))
    truth_wm2 = ndi.affine_transform((lab == 2).astype(float), inv, offset=off, order=1)
    truth_wm2 = truth_wm2.reshape(48, 2, 48, 2, 48, 2).mean((1, 3, 5))
    nib.save(nib.Nifti1Image(truth_wm2.astype("float32"), a2), str(sess / "truth_f_wm.nii.gz"))
    wv = dict(NDI=0.62, ODI=0.2, FWF=0.08, FA=0.55, MD=0.7e-3)
    wv.update(wm_vals or {})                                   # per-participant tissue values (the synthetic cohort); default = the old ones
    lv = {"NDI": 0.4, "ODI": 0.35, "FWF": 0.3, "FA": 0.3, "MD": 1.1e-3}
    lv.update(les_vals or {})
    maps = dict(NDI=np.where(wm, wv["NDI"], 0.35), ODI=np.where(wm, wv["ODI"], 0.45), FWF=np.where(wm, wv["FWF"], 0.15),
                FA=np.where(wm, wv["FA"], 0.2), MD=np.where(wm, wv["MD"], 0.9e-3))
    maps_move = {}
    for name, m in maps.items():
        m = np.where(wmh, lv[name], m)
        mv = ndi.affine_transform(m * brain, inv, offset=off, order=1)
        maps_move[name] = mv[:96, :96, :96].reshape(48, 2, 48, 2, 48, 2).mean((1, 3, 5))
        nib.save(nib.Nifti1Image(maps_move[name].astype("float32"), a2), str(sess / f"{name}.nii.gz"))
    (sess / "main.json").write_text("{}")
    return dict(wmh_ml=float(wmh.sum()) / 1000.0, wmh2_vox=int((wmh2 > 0.5).sum()))


def selftest() -> None:
    fsldir = os.environ.get("FSLDIR")
    if not fsldir or not (pathlib.Path(fsldir) / "bin" / "flirt").exists():
        raise SystemExit("selftest needs FSL: set FSLDIR.")
    with tempfile.TemporaryDirectory() as td:
        res = pathlib.Path(td) / "results"
        sess = res / "k0001"
        truth = make_phantom(sess)
        q = register_session(sess, fsldir, Params(min_dice=0.7))
        assert q["status"] == "done" and q["pass"] is True, q
        assert abs(q["wmh_dwi_ml"] - truth["wmh_ml"]) / truth["wmh_ml"] < 0.35, (q, truth)
        nib, _ = _nib()
        got = nib.load(str(sess / "wmh" / "wmh_dwi.nii.gz")).get_fdata()
        want = nib.load(str(sess / "truth_wmh_dwi.nii.gz")).get_fdata()
        assert dice(got, want) > 0.6, dice(got, want)
    print("selftest passed: phantom FLAIR registered to the shifted, rotated, coarser b0; WMH volume and overlap with the planted truth kept.")


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results", nargs="?")
    ap.add_argument("--fsldir", default=os.environ.get("FSLDIR"))
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--with-t1", action="store_true")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--out")
    ap.add_argument("--min-dice", type=float, default=Params.min_dice)
    ap.add_argument("--min-nmi-gain", type=float, default=Params.min_nmi_gain)
    ap.add_argument("--max-trans-mm", type=float, default=Params.max_trans_mm)
    ap.add_argument("--max-rot-deg", type=float, default=Params.max_rot_deg)
    ap.add_argument("--f-wmh", type=float, default=Params.f_wmh)
    ap.add_argument("--supersample", type=int, default=Params.supersample)
    ap.add_argument("--wm-pve", type=float, default=Params.wm_pve)
    ap.add_argument("--method", choices=("normmi", "normmi+bbr"), default=None,
                    help="registration method; the plan's REG_METHOD choice (no default: the author's choice is required)")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args(argv)
    if a.selftest:
        selftest()
        return
    if not a.results or not a.fsldir:
        ap.error("give the results folder and --fsldir (or set FSLDIR), or --selftest")
    if a.method is None:
        raise SystemExit("Stopped: give --method normmi or --method normmi+bbr (the author's choice, REG_METHOD in the plan's "
                         "constants line); nothing was run.")
    p = Params(method=a.method, min_dice=a.min_dice, min_nmi_gain=a.min_nmi_gain, max_trans_mm=a.max_trans_mm, max_rot_deg=a.max_rot_deg,
               f_wmh=a.f_wmh, supersample=a.supersample, wm_pve=a.wm_pve)
    try:
        counts = run(a.results, a.fsldir, a.workers, p, a.with_t1, a.force)
        if a.out:
            C.write_group_report(report(counts, p), a.out, a.results)
    except SystemExit:
        raise
    except Exception as e:                                   # never echo the message: it may contain a path
        raise SystemExit(f"Stopped with an internal error of type {type(e).__name__}.") from None
    print("Registration: " + ", ".join(f"{k} {v}" for k, v in counts.items() if k != "_rows") + ".")


if __name__ == "__main__":
    main()
