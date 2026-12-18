"""E2 worker jobs (PLAN.md 3.2, 3.4, 3.6, 3.9). Each job runs in its own process (pool maxtasksperchild=1) and its own
AMICO study folder work/<sub>_TE<te>/<job>/ (kernels generated once per job and reused). Every DWI written for a fit is
deleted right after the fit; every template-space file right after its ROI values are taken.

Job kinds:
  split  — B0 refit of y_v, ROI voxel set, decomposition (+ G and D2-m unit signals), pipeline-exact prediction maps.
  sets   — refits of a list of signal sets (arms, controls), each warped and reduced to values at the ROI voxels.
"""
from __future__ import annotations

import math
import os
import pathlib
import shutil
import time

for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_k] = "2"
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import numpy as np  # noqa: E402

import e2_lib as L  # noqa: E402

STORED = ("NDI", "ODI", "FWF")


# ── sources ────────────────────────────────────────────────────────────────────
def real_src(sub: str, te: int) -> dict:
    s = f"TE{te}"
    d = L.M / sub / f"own_{s}"                      # own_<s>/ for every series except TE62 (PLAN Section 2)
    stem = L.W / sub / "dwi" / f"{sub}_acq-{s}_dwi"
    return dict(mode="real", sub=sub, te=te, series=s, p=L.SUBJECTS.index(sub) + 1, read_log=str(L.READ_LOG),
                dwi=str(stem) + ".nii.gz", bval=str(stem) + ".bval", bvec=str(stem) + ".bvec",
                mask=str(d / "nodif_brain_mask.nii.gz"),
                stored={k: str(d / f"f2_{s}_{k}.nii.gz") for k in ("NDI", "ODI", "FWF", "FA", "f2valid", "extvalid")},
                warp=str(d / "fa2std_warp.nii.gz"), roi_table=str(d / f"roi_{s}.json"),
                sigma_json=str(L.P / "64_noise_floor_correction" / "out" / "sigma.json"),
                work=str(L.WORK / f"{sub}_{s}"))


def _log(src, path, why):
    return L.logread(path, why, pathlib.Path(src["read_log"]), src["mode"] == "real")


def _load_nii(src, path, why, dtype=np.float32):
    import nibabel as nib
    _log(src, path, why)
    img = nib.load(str(path))
    return np.asarray(img.get_fdata(), dtype=dtype), img


# ── fitter (Section 2: AMICO 2.1.1 NODDI, paper settings) ─────────────────────
class Fitter:
    def __init__(self, study: pathlib.Path, bvals, bvecs, mask: np.ndarray, affine, hdr_bytes, fault: str | None = None):
        import nibabel as nib
        import amico
        from amico.util import set_verbose
        set_verbose(0)
        self.amico = amico
        self.study = pathlib.Path(study)
        shutil.rmtree(self.study, ignore_errors=True)
        (self.study / "subj").mkdir(parents=True)
        tab = L.scheme_table(np.asarray(bvals, float), np.asarray(bvecs, float))
        if fault == "B0_bvecs_xflip":                              # planted fault (tests only): x component of b-vectors negated
            tab[:, 0] *= -1
        np.savetxt(self.study / "subj" / "DWI.scheme", tab, fmt="%.6f", header="VERSION: BVECTOR", comments="")
        nib.save(nib.Nifti1Image(mask.astype(np.uint8), affine), str(self.study / "subj" / "mask.nii.gz"))
        self.affine = affine
        self.hdr_bytes = hdr_bytes
        self.fault = fault
        self.first = True
        amico.setup()

    def kernel_hash(self) -> str:
        import hashlib
        h = hashlib.sha256()
        for f in sorted((self.study / "kernels").rglob("*")):
            if f.is_file():
                h.update(f.name.encode())
                h.update(L.sha256_file(f).encode())
        return h.hexdigest()

    def fit(self, vol: np.ndarray) -> dict:
        import nibabel as nib
        sub = self.study / "subj"
        dwi = sub / "DWI.nii.gz"
        L.disk_gate(f"fit {self.study.parent.parent.name}/{self.study.parent.name}")   # E2-A3 2: before the fit's DWI is written
        nib.save(nat_img(vol, self.affine, self.hdr_bytes), str(dwi))
        try:
            ae = self.amico.Evaluation(str(self.study), "subj")
            ae.set_config("nthreads", L.AMICO_NTHREADS)
            ae.set_config("BLAS_nthreads", 1)
            ae.load_data(dwi_filename="DWI.nii.gz", scheme_filename="DWI.scheme", mask_filename="mask.nii.gz", b0_thr=L.B0_THR)
            ae.set_model("NODDI")
            ae.model.set(dPar=L.DPAR * 1e-3, dIso=(2.9e-3 if self.fault == "B0_dIso" else L.DISO * 1e-3))
            ae.generate_kernels(regenerate=self.first)
            self.first = False
            ae.load_kernels()
            ae.fit()
            names = list(ae.model.maps_name)
            maps = ae.RESULTS["MAPs"]
            out = {k: np.array(maps[..., names.index(k)], np.float32) for k in STORED}
            out["DIR"] = np.array(ae.RESULTS["DIRs"], np.float32)
        finally:
            dwi.unlink(missing_ok=True)                             # each DWI deleted right after the fit (Section 8)
        return out


def nat_img(data: np.ndarray, affine, hdr_bytes):
    """Native-space image with the DWI's header (as AMICO writes its maps: datatype float32), so FSL sees the same geometry."""
    import nibabel as nib
    h = nib.Nifti1Header(binaryblock=np.asarray(hdr_bytes, np.uint8).tobytes())
    h.set_data_dtype(np.float32)
    h["scl_slope"], h["scl_inter"] = 1, 0
    return nib.Nifti1Image(np.asarray(data, np.float32), affine, h)


def warp_take(maps: list[np.ndarray], affine, warp, tmp: pathlib.Path, roi: L.RoiIndex, hdr_bytes, interp="trilinear") -> np.ndarray:
    """Native maps → one 4D file → applywarp (same command as remeasure cmds.applywarp) → values at the ROI voxels."""
    import nibabel as nib
    tmp.mkdir(parents=True, exist_ok=True)
    src, dst = tmp / "nat.nii.gz", tmp / "std"
    nib.save(nat_img(np.stack([np.asarray(m, np.float32) for m in maps], -1), affine, hdr_bytes), str(src))
    try:
        p = L.applywarp(src, dst, pathlib.Path(warp), interp)
        a = np.asarray(nib.load(str(p)).dataobj, dtype=np.float32)
        a = a[..., None] if a.ndim == 3 else a
        return np.stack([roi.take(a[..., j]) for j in range(a.shape[-1])])
    finally:
        src.unlink(missing_ok=True)
        pathlib.Path(str(dst) + ".nii.gz").unlink(missing_ok=True)


def warp_file(src_file, warp, tmp: pathlib.Path, interp: str) -> np.ndarray:
    """A stored native file warped as it is (brain mask nn; f2valid, extvalid trilinear), as remeasure to_std_and_roi."""
    import nibabel as nib
    tmp.mkdir(parents=True, exist_ok=True)
    dst = tmp / "std1"
    try:
        p = L.applywarp(pathlib.Path(src_file), dst, pathlib.Path(warp), interp)
        return np.asarray(nib.load(str(p)).dataobj, dtype=float)
    finally:
        pathlib.Path(str(dst) + ".nii.gz").unlink(missing_ok=True)


# ── split job ──────────────────────────────────────────────────────────────────
def job_split(src: dict, d2m: bool = False, fault: str | None = None, b0_only: bool = False) -> dict:
    t0 = time.time()
    wd = pathlib.Path(src["work"])
    wd.mkdir(parents=True, exist_ok=True)
    jd = wd / "split"
    _log(src, src["bval"], "scheme (b-values)")
    _log(src, src["bvec"], "scheme (b-vectors)")
    bvals, bvecs = L.read_scheme(pathlib.Path(src["bval"]), pathlib.Path(src["bvec"]))
    y_full, img = _load_nii(src, src["dwi"], "DWI (E2 split: y_v)", np.float64)
    y_full = y_full.astype(np.float32)                              # AMICO's own view: get_fdata().astype(float32)
    affine = img.affine
    hdr_bytes = np.frombuffer(img.header.binaryblock, np.uint8).copy()
    mask = _load_nii(src, src["mask"], "brain mask of the paper")[0] > 0
    stored = {k: _load_nii(src, src["stored"][k], f"stored fit {k}")[0] for k in ("NDI", "ODI", "FWF", "f2valid", "extvalid")}
    if src.get("load_fa", False):
        stored["FA"] = _load_nii(src, src["stored"]["FA"], "stored FA (s_ref, FA ≥ 0.4)")[0]
    import json
    _log(src, src["roi_table"], "stored ROI table «주» (B0)")
    table = json.loads(pathlib.Path(src["roi_table"]).read_text(encoding="utf-8"))
    _log(src, src["warp"], "stored warp to FMRIB58 (applywarp in this job)")

    # 1. B0 refit of y_v
    fitter = Fitter(jd / "amico", bvals, bvecs, mask, affine, hdr_bytes, fault=fault)
    t1 = time.time()
    fit = fitter.fit(y_full)
    t_fit = time.time() - t1
    b0 = {}
    for k in STORED:
        a, b = fit[k][mask].astype(float), stored[k][mask].astype(float)
        both = np.isfinite(a) & np.isfinite(b)
        mism = int((np.isfinite(a) != np.isfinite(b)).sum())
        b0[f"max_abs_{k}"] = float(np.max(np.abs(a[both] - b[both]))) if both.any() else float("nan")
        b0[f"n_finite_mismatch_{k}"] = mism
    b0["max_abs_map_diff"] = max(b0[f"max_abs_{k}"] for k in STORED) if all(b0[f"n_finite_mismatch_{k}"] == 0 for k in STORED) else float("inf")

    # ROI voxel set from the stored baseline (Section 3.6)
    brain_std = warp_file(src["mask"], src["warp"], jd / "tmp", "nn")
    f2v_std = warp_file(src["stored"]["f2valid"], src["warp"], jd / "tmp", "trilinear")
    extv_std = warp_file(src["stored"]["extvalid"], src["warp"], jd / "tmp", "trilinear")
    roi = L.RoiIndex(brain_std, f2v_std, extv_std)
    base_vals = warp_take([fit[k] for k in STORED], affine, src["warp"], jd / "tmp", roi, hdr_bytes)
    u_fast = L.unit_values(base_vals[0], roi.labels, roi.unit_labels)
    # same through the repository's roi.label_means + unit_table (implementation check)
    R = L.roi_module()
    import nibabel as nib
    ndi_std = np.zeros(roi.shape)
    ndi_std.ravel()[roi.flat] = base_vals[0]
    atlas = np.asarray(nib.load(str(L.ATLAS)).dataobj)
    skel = np.asarray(nib.load(str(L.SKELETON)).dataobj)
    valid = R.valid_mask(brain_std, f2v_std, extv_std)
    ut = R.unit_table(R.label_means({"NDI": ndi_std}, atlas, skel, valid), ("NDI",), L.ATLAS_XML)
    u_repo = np.array([np.nan if ut[u]["NDI"] is None else ut[u]["NDI"] for u in roi.units])
    st = table["주"]
    u_stored = np.array([np.nan if st[u]["NDI"] is None else st[u]["NDI"] for u in roi.units])
    fin = np.isfinite(u_fast) & np.isfinite(u_stored)
    b0["max_abs_unit_ndi_diff"] = float(np.max(np.abs(u_fast[fin] - u_stored[fin]))) if (np.isfinite(u_fast) == np.isfinite(u_stored)).all() else float("inf")
    b0["fast_vs_repo_roi_maxabs"] = float(np.nanmax(np.abs(u_fast - u_repo)))
    b0["n_units_with_value"] = int(fin.sum())
    kernel_sha = fitter.kernel_hash()
    if b0_only:                                                     # tests only (planted B0 faults)
        shutil.rmtree(jd, ignore_errors=True)
        return dict(kind="split_b0_only", sub=src["sub"], te=src["te"], B0=b0, fault=fault)

    # 2–4. decomposition on D = brain mask ∩ stored f2valid = 1 ∩ finite stored maps
    D = mask & (stored["f2valid"] == 1)
    for k in STORED:
        D &= np.isfinite(stored[k])
    idx = np.flatnonzero(D.ravel())
    nS = y_full.shape[-1]
    y = y_full.reshape(-1, nS)[idx].astype(np.float64)
    ndi = fit["NDI"].ravel()[idx].astype(float)
    odi = fit["ODI"].ravel()[idx].astype(float)
    fwf = fit["FWF"].ravel()[idx].astype(float)
    dirs = fit["DIR"].reshape(-1, 3)[idx].astype(float)
    comp = L.Comp(bvals, bvecs)
    t2 = time.time()
    E_in, E_en, S0 = L.split(comp, y, ndi, odi, fwf, dirs, wrong_kappa=(fault == "D2_wrong_kappa"))
    t_split = time.time() - t2
    E_in_G, E_en_G, _ = L.split(comp, y, ndi, odi, fwf, dirs, dpar=L.G_DPAR)
    Sin, Sen, Siso = L.parts(S0, E_in, E_en, comp.e_iso, ndi, fwf)
    r = y - (Sin + Sen + Siso)
    rel = np.linalg.norm(r, axis=1) / np.linalg.norm(y, axis=1)
    b0mean = y[:, comp.b0].mean(1)
    extra = {}
    if d2m:
        dm = L.rotate90_perp(dirs)
        E_in_m, E_en_m, S0_m = L.split(comp, y, ndi, odi, fwf, dm)
        extra = dict(E_in_m=E_in_m.astype(np.float32), E_en_m=E_en_m.astype(np.float32), S0_m=S0_m, dirs_m=dm)

    # pipeline-exact prediction maps (Δ^pipe, f_app, control I prediction) and the residual map, through the same warp
    pred_maps, pred_names = [fit["NDI"], fit["FWF"]], ["nu_hat", "f_hat"]
    for g in L.GRID:
        ai, ae, dan = L.amps(g, src["te"])
        m = fit["NDI"].copy().ravel()
        m[idx] = L.nu_odds(ndi, dan)
        pred_maps.append(m.reshape(fit["NDI"].shape)); pred_names.append(f"nu_pred|{g}")
        m = fit["FWF"].copy().ravel()
        m[idx] = fwf / (fwf + (1 - fwf) * (ndi * ai + (1 - ndi) * ae))
        pred_maps.append(m.reshape(fit["FWF"].shape)); pred_names.append(f"f_app|{g}")
    m = fit["FWF"].copy().ravel()
    m[idx] = fwf / (fwf + L.I_SCALE * (1 - fwf))
    pred_maps.append(m.reshape(fit["FWF"].shape)); pred_names.append("f_I")
    m = np.zeros(fit["NDI"].size, np.float32)
    m[idx] = rel
    pred_maps.append(m.reshape(fit["NDI"].shape)); pred_names.append("rel_resid")
    pred_vals = warp_take(pred_maps, affine, src["warp"], jd / "tmp", roi, hdr_bytes)

    diag = dict(n_domain_vox=int(len(idx)), n_boundary_vox=int(np.sum((ndi < 1e-4) | (ndi > 1 - 1e-4))),
                rel_resid_median=float(np.median(rel)), rel_resid_p95=float(np.percentile(rel, 95)),
                rel_resid_roi_median=float(np.median(pred_vals[pred_names.index("rel_resid")])),
                s0_over_b0mean_median=float(np.median(S0 / b0mean)),
                n_negative_y_meas=int((y < 0).sum()))
    if "FA" in stored:
        fa = stored["FA"].ravel()[idx]
        diag["s_ref"] = float(np.median(S0[fa >= 0.4]))
        diag["n_s_ref_vox"] = int((fa >= 0.4).sum())
    np.save(wd / "y_full.npy", y_full)
    (wd / "sets").mkdir(exist_ok=True)
    np.savez(wd / "sets" / "base_y.npz", vals=base_vals, n_negative_meas=int((y < 0).sum()), ndi_native=fit["NDI"][mask])
    np.savez(wd / "split.npz", idx=idx, shape=np.array(y_full.shape), affine=affine, hdr_bytes=hdr_bytes, mask=mask, bvals=bvals, bvecs=bvecs,
             y=y, ndi=ndi, odi=odi, fwf=fwf, dirs=dirs, S0=S0, E_in=E_in.astype(np.float32), E_en=E_en.astype(np.float32),
             E_in_G=E_in_G.astype(np.float32), E_en_G=E_en_G.astype(np.float32),
             e_iso=comp.e_iso, rel=rel, roi_flat=roi.flat, roi_labels=roi.labels, base_vals=base_vals,
             pred_vals=pred_vals, pred_names=np.array(pred_names), base_ndi_native=fit["NDI"][mask],
             u_stored=u_stored, **extra)
    shutil.rmtree(jd, ignore_errors=True)
    out = dict(kind="split", sub=src["sub"], te=src["te"], B0=b0, diag=diag, t_fit_s=t_fit, t_split_s=t_split, kernel_sha256=kernel_sha,
               wall_s=time.time() - t0, units=roi.units, unit_labels=roi.unit_labels)
    L.jdump(out, wd / "split.json")
    return out


# ── signal sets ────────────────────────────────────────────────────────────────
def build(name: str, S: dict, src: dict, comp, rng_cache: dict, fault: str | None = None) -> np.ndarray:
    """Signal of one set at the voxels of D (Section 3.4 arms, 3.9 controls)."""
    Sin, Sen, Siso, y, r = S["Sin"], S["Sen"], S["Siso"], S["y"], S["r"]
    te = src["te"]
    parts = name.split("|")
    kind = parts[0]
    if kind == "base_y":
        return y.copy()
    if kind == "Z":
        return Sin + Sen + Siso + (0.0 if fault == "Z_drop_residual" else r)
    if kind == "R":
        ai, ae, _ = L.amps(parts[1], te)
        if fault == "M2_generator_swapped":                                     # planted: compartments mislabelled
            ai, ae = ae, ai
        return ai * Sin + ae * Sen + Siso + r
    if kind == "M2":
        ai, ae, _ = L.amps(parts[1], te, swap=True)
        if fault == "M2_generator_swapped":
            ai, ae = ae, ai
        return ai * Sin + ae * Sen + Siso + r
    if kind == "N":
        if parts[1] == "base":
            return Sin + Sen + Siso
        ai, ae, _ = L.amps(parts[1], te)
        return ai * Sin + ae * Sen + Siso
    if kind == "I":
        sc = L.I_SCALE
        if fault == "I_scale_intra_only":                                       # planted faults (tests only)
            return sc * Sin + Sen + Siso + r
        if fault == "I_scale_iso_not_tissue":
            return Sin + Sen + sc * Siso + r
        return sc * Sin + sc * Sen + Siso + r
    if kind == "G":
        if fault == "G_no_change":
            return y.copy()
        nu, f, s0 = S["ndi"][:, None], S["fwf"][:, None], S["S0"][:, None]
        return s0 * ((1 - f) * (nu * S["E_in_G"] + (1 - nu) * S["E_en_G"]) + f * S["e_iso"][None, :]) + r
    if kind == "F":
        _, _, dan = L.amps(parts[1], te)
        if fault == "F_double_delta":
            dan *= 2
        nup = L.nu_odds(S["ndi"], dan)
        d = L.unit_dirs(S["dirs"])
        E_en_p = np.empty(S["E_en"].shape)
        for i in range(len(nup)):
            E_en_p[i] = comp.e_en(float(nup[i]), L.odi_to_kappa(float(S["odi"][i])), d[i])
        f, s0, nu1 = S["fwf"][:, None], S["S0"][:, None], nup[:, None]
        return s0 * ((1 - f) * (nu1 * S["E_in"] + (1 - nu1) * E_en_p) + f * S["e_iso"][None, :]) + r
    if kind == "D2wk":                                                          # planted fault (tests only): κ = tan(π·ODI/2)
        E_in, E_en, S0 = L.split(comp, y, S["ndi"], S["odi"], S["fwf"], S["dirs"], wrong_kappa=True)
        return S0[:, None] * L.shat(E_in, E_en, S["e_iso"], S["ndi"], S["fwf"])
    if kind == "D2wu":                                                          # planted fault (tests only): dPar in mm²/s, not µm²/ms
        E_in, E_en, S0 = L.split(comp, y, S["ndi"], S["odi"], S["fwf"], S["dirs"], dpar=L.DPAR * 1e-3)
        return S0[:, None] * L.shat(E_in, E_en, S["e_iso"], S["ndi"], S["fwf"])
    if kind == "D2m":
        s = L.shat(S["E_in_m"], S["E_en_m"], S["e_iso"], S["ndi"], S["fwf"])
        return S["S0_m"][:, None] * s
    if kind in L.Q_LEVELS:                                                      # Q-d|<d>|<g>
        l, d = L.Q_LEVELS[kind], int(parts[1])
        key = (l, d)
        if key not in rng_cache:
            rng = np.random.default_rng([20261211, 1, src["p"], te, l, d])
            n1 = rng.standard_normal(y.shape) * src["sigma"][kind]
            n2 = rng.standard_normal(y.shape) * src["sigma"][kind]
            rng_cache.clear()
            rng_cache[key] = (n1, n2)
        n1, n2 = rng_cache[key]
        if parts[2] == "base":
            clean = Sin + Sen + Siso
        else:
            ai, ae, _ = L.amps(parts[2], te)
            clean = ai * Sin + ae * Sen + Siso
        return np.hypot(clean + n1, n2)
    raise ValueError(name)


DIR_SETS = ("N|base", "D2m", "D2wk", "D2wu")                                  # D2 refits: angle map added (E2-A2 2)


def job_sets(src: dict, job: str, names: list[str], fault: str | None = None, fault_sets: tuple = (), keep_native: tuple = ("base_y", "Z"),
             dir_sets: tuple = DIR_SETS) -> dict:
    t0 = time.time()
    wd = pathlib.Path(src["work"])
    jd = wd / job
    sp = np.load(wd / "split.npz")
    S = {k: (sp[k].astype(np.float64) if sp[k].dtype == np.float32 else sp[k]) for k in sp.files}   # unit signals stored float32
    S["Sin"], S["Sen"], S["Siso"] = L.parts(S["S0"], S["E_in"], S["E_en"], S["e_iso"], S["ndi"], S["fwf"])
    S["r"] = S["y"] - (S["Sin"] + S["Sen"] + S["Siso"])
    y_full = np.load(wd / "y_full.npy")
    if src["mode"] == "real":
        _log(src, src["warp"], f"stored warp to FMRIB58 (applywarp, job {job})")
    shape, idx, affine, mask = tuple(S["shape"]), S["idx"], S["affine"], S["mask"]
    roi = L.RoiIndex.__new__(L.RoiIndex)
    roi.flat, roi.labels = S["roi_flat"], S["roi_labels"]
    comp = L.Comp(S["bvals"], S["bvecs"]) if any(n.startswith(("F|", "D2wk", "D2wu")) for n in names) else None
    fitter = Fitter(jd / "amico", S["bvals"], S["bvecs"], mask, affine, S["hdr_bytes"])
    rng_cache: dict = {}
    peak_mb = None
    (wd / "sets").mkdir(exist_ok=True)
    times = {}
    for nm in names:
        t1 = time.time()
        sig = build(nm, S, src, comp, rng_cache, fault if nm in fault_sets else None)
        n_bad = int((~np.isfinite(sig)).any(axis=1).sum())
        if n_bad:                                                    # E2-A4 2: never fit on NaN; the run stops with a report
            raise NonFiniteSignal(f"non-finite signal: set {nm}, {src['sub']} TE{src['te']}, {n_bad} voxels of D")
        vol = y_full.reshape(-1, shape[-1]).copy()
        vol[idx] = sig.astype(np.float32)                         # voxels outside D keep y_v
        fit = fitter.fit(vol.reshape(shape))
        if peak_mb is None:
            peak_mb = sum(f.stat().st_size for f in jd.rglob("*") if f.is_file()) / 2 ** 20
        maps = [fit[k] for k in STORED]
        if nm in dir_sets:                                           # axial angle (deg) between n̂ of the split and the refit n̂, in D
            nr = L.unit_dirs(fit["DIR"].reshape(-1, 3)[idx].astype(float))
            ang = np.degrees(np.arccos(np.clip(np.abs(np.einsum("ij,ij->i", nr, L.unit_dirs(S["dirs"]))), 0, 1)))
            am = np.zeros(int(np.prod(shape[:3])), np.float32)
            am[idx] = ang
            maps.append(am.reshape(shape[:3]))
        vals = warp_take(maps, affine, src["warp"], jd / "tmp", roi, S["hdr_bytes"])
        rec = dict(vals=vals, n_negative_meas=int((sig < 0).sum()),
                   rel_resid_median=float(np.median(np.linalg.norm(S["y"] - sig, axis=1) / np.linalg.norm(S["y"], axis=1))))
        if nm in dir_sets:
            rec["angle_native_median"] = float(np.median(ang))
        if nm == "D2wk":
            rec["n_odi_clipped"] = int((S["odi"] > L.WK_ODI_MAX).sum())
        if nm in keep_native:
            rec["ndi_native"] = fit["NDI"][mask]
        tag = nm.replace("|", "_") + (f"__{fault}" if (fault and nm in fault_sets) else "")
        np.savez(wd / "sets" / f"{tag}.npz", **rec)
        times[nm] = time.time() - t1
    shutil.rmtree(jd, ignore_errors=True)
    return dict(kind="sets", job=job, sub=src["sub"], te=src["te"], n=len(names), times=times, wall_s=time.time() - t0, job_dir_mb=peak_mb)


class NonFiniteSignal(RuntimeError):
    pass


def job_test_sleep(s: float) -> dict:                                # tests of the pool only (no data)
    time.sleep(s)
    return dict(kind="test", slept=s)


def job_test_die(s: float) -> dict:                                  # planted fault (tests only): the worker dies without a result
    time.sleep(s)
    os._exit(3)


def load_set(src: dict, name: str, fault: str | None = None) -> dict:
    tag = name.replace("|", "_") + (f"__{fault}" if fault else "")
    z = np.load(pathlib.Path(src["work"]) / "sets" / f"{tag}.npz")
    return {k: z[k] for k in z.files}


# ── expectation job (PLAN Section 1; b-values and b-vectors only) ─────────────
def job_expect(src: dict) -> dict:
    import e2_expect as X
    t0 = time.time()
    _log(src, src["bval"], "scheme (b-values) for the E2 expectation")
    _log(src, src["bvec"], "scheme (b-vectors) for the E2 expectation")
    bvals, bvecs = L.read_scheme(pathlib.Path(src["bval"]), pathlib.Path(src["bvec"]))
    exp = X.expectation(bvals, bvecs, src["te"], L.WORK / f"expect_{src['sub']}_{src['series']}")
    return dict(sub=src["sub"], te=src["te"], exp=exp, wall_s=time.time() - t0)
