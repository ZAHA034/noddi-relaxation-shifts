"""Analysis A worker jobs (PLAN_A 3.1-3.7, 3.12). Every function here runs in a spawned worker (Pool initializer a_shim.worker_init) or in
the parent after a_shim.apply(). Participant files are opened only in job_base (and sigma.json), each logged before it is opened.
Work files live under F/work/A. Each DWI written for a fit is deleted right after the fit (e2_jobs.Fitter.fit)."""
from __future__ import annotations

import math
import os
import pathlib
import shutil
import time

import a_shim

a_shim.apply()

import numpy as np  # noqa: E402

import a_core as C  # noqa: E402
import e2_jobs as J  # noqa: E402
import e2_lib as L  # noqa: E402

SUBS = L.SUBJECTS


def wdir() -> pathlib.Path:
    return pathlib.Path(L.WORK)


def base_path(sub: str) -> pathlib.Path:
    return wdir() / "base" / f"{sub}.npz"


def pidx(sub: str) -> int:
    return SUBS.index(sub) + 1


def call(fn: str, kw: dict):
    """Top-level entry for spawned workers."""
    return globals()[fn](**kw)


def savez_atomic(path: pathlib.Path, **arrs) -> None:
    path = pathlib.Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.stem + f".tmp{__import__('os').getpid()}.npz")
    np.savez(tmp, **arrs)
    tmp.replace(path)


# ── flat fitter: AMICO on V′ voxels laid out as (n, 1, 1) ─────────────────────────
class Flat:
    """AMICO NODDI (the paper's settings) on the voxels of V′ in C order, stored as an (n, 1, 1, nS) volume. AMICO fits voxels
    independently; the check B0-flat compares it with the full-geometry refit."""

    def __init__(self, study: pathlib.Path, bvals, bvecs, n: int):
        import nibabel as nib
        self.n = n
        self.nS = len(bvals)
        hdr = np.frombuffer(nib.Nifti1Header().binaryblock, np.uint8).copy()
        self.f = J.Fitter(pathlib.Path(study), bvals, bvecs, np.ones((n, 1, 1), bool), np.eye(4), hdr)
        self.t_fit: list[float] = []

    def fit(self, sig: np.ndarray) -> dict:
        t = time.time()
        o = self.f.fit(np.asarray(sig, np.float32).reshape(self.n, 1, 1, self.nS))
        self.t_fit.append(time.time() - t)
        return {"NDI": o["NDI"].reshape(-1).astype(float), "ODI": o["ODI"].reshape(-1).astype(float), "FWF": o["FWF"].reshape(-1).astype(float),
                "DIR": o["DIR"].reshape(-1, 3).astype(float)}

    def cleanup(self):
        shutil.rmtree(self.f.study, ignore_errors=True)
        try:
            self.f.study.parent.rmdir()
        except OSError:
            pass


# ── base state of one participant (reads participant data) ───────────────────────
def job_base(sub: str) -> dict:
    import nibabel as nib
    t0 = time.time()
    src = J.real_src(sub, 72)
    src["work"] = str(wdir() / "jobs" / sub)
    src["read_log"] = str(L.READ_LOG)
    wd = pathlib.Path(src["work"])
    wd.mkdir(parents=True, exist_ok=True)
    J._log(src, src["bval"], "A scheme W (b-values)")
    J._log(src, src["bvec"], "A scheme W (b-vectors)")
    bvals, bvecs = L.read_scheme(pathlib.Path(src["bval"]), pathlib.Path(src["bvec"]))
    y_full, img = J._load_nii(src, src["dwi"], "A DWI TE72 (base state, S0)", np.float64)
    y_full = y_full.astype(np.float32)
    affine = img.affine
    hdr_bytes = np.frombuffer(img.header.binaryblock, np.uint8).copy()
    mask = J._load_nii(src, src["mask"], "A brain mask of the paper")[0] > 0
    stored = {k: J._load_nii(src, src["stored"][k], f"A stored fit {k}")[0] for k in ("NDI", "ODI", "FWF", "f2valid", "FA")}
    D = mask & (stored["f2valid"] == 1)
    for k in ("NDI", "ODI", "FWF"):
        D &= np.isfinite(stored[k])
    # B0: refit of the measured TE 72 signal through this code vs the stored maps within the brain mask
    fitter = J.Fitter(wd / "amico_full", bvals, bvecs, mask, affine, hdr_bytes)
    t1 = time.time()
    fit = fitter.fit(y_full)
    t_fit_full = time.time() - t1
    b0 = {}
    for k in J.STORED:
        a, b = fit[k][mask].astype(float), stored[k][mask].astype(float)
        both = np.isfinite(a) & np.isfinite(b)
        b0[f"max_abs_{k}"] = float(np.max(np.abs(a[both] - b[both]))) if both.any() else float("nan")
        b0[f"n_finite_mismatch_{k}"] = int((np.isfinite(a) != np.isfinite(b)).sum())
    b0["max_abs_map_diff"] = max(b0[f"max_abs_{k}"] for k in J.STORED) if all(b0[f"n_finite_mismatch_{k}"] == 0 for k in J.STORED) else float("inf")
    shutil.rmtree(wd / "amico_full", ignore_errors=True)
    # sets
    ndi_all, odi_all, fwf_all = (fit[k].astype(float) for k in J.STORED)
    fa = stored["FA"].astype(float)
    nu_all = ndi_all
    inrange = (nu_all >= C.NU_LO) & (nu_all <= C.NU_HI)
    V = D & (fa >= C.FA_WM)
    Vp = V & inrange
    V02 = D & (fa >= C.FA_LOW)
    V02p = V02 & inrange
    counts = dict(n_D=int(D.sum()), n_V=int(V.sum()), n_Vprime=int(Vp.sum()), n_excluded_from_V=int((V & ~inrange).sum()),
                  n_Vprime_FA02=int(V02p.sum()), n_V_FA02=int(V02.sum()))
    idx = np.flatnonzero(Vp.ravel())
    nS = y_full.shape[-1]
    y = y_full.reshape(-1, nS)[idx].astype(np.float64)
    ndi, odi, fwf = ndi_all.ravel()[idx], odi_all.ravel()[idx], fwf_all.ravel()[idx]
    dirs = L.unit_dirs(fit["DIR"].reshape(-1, 3)[idx].astype(float))
    del y_full
    # compartment signals on scheme W (E2 split) and scheme G
    comp_w = L.Comp(bvals, bvecs)
    t2 = time.time()
    E_in_w, E_en_w, S0 = L.split(comp_w, y, ndi, odi, fwf, dirs)
    t_split_w = time.time() - t2
    bG, vG = C.scheme_g(bvecs, bvals)
    comp_g = L.Comp(bG, vG)
    kappa = np.array([L.odi_to_kappa(float(o)) for o in odi])
    t2 = time.time()
    E_in_g = np.empty((len(idx), len(bG)))
    E_en_g = np.empty((len(idx), len(bG)))
    for i in range(len(idx)):
        E_in_g[i] = comp_g.e_in(kappa[i], dirs[i])
        E_en_g[i] = comp_g.e_en(float(ndi[i]), kappa[i], dirs[i])
    t_synth_g = time.time() - t2
    # B0-flat: the same voxels through the flat layout vs the full-geometry refit
    flat = Flat(wd / "amico_flat", bvals, bvecs, len(idx))
    ff = flat.fit(y.astype(np.float32))
    flat.cleanup()
    b0["flat_max_abs"] = float(max(np.max(np.abs(ff["NDI"] - ndi)), np.max(np.abs(ff["ODI"] - odi)), np.max(np.abs(ff["FWF"] - fwf))))
    b0["flat_max_abs_dir_angle_deg"] = float(np.max(np.degrees(np.arccos(np.clip(np.abs(np.einsum("ij,ij->i", L.unit_dirs(ff["DIR"]), dirs)), 0, 1)))))
    # sigma_E2 (arm W-Q)
    sg = src["sigma_json"]
    L.logread(pathlib.Path(sg), "A noise level sigma_E2 (arm W-Q)", pathlib.Path(src["read_log"]), True)
    import json
    sigma_e2 = float(json.loads(pathlib.Path(sg).read_text())["series"][sub][src["series"]]["sigma_E2"])
    base = dict(idx=idx, shape=np.array(img.shape), nu=ndi, odi=odi, f=fwf, kappa=kappa, dirs=dirs, S0=S0, fa=fa.ravel()[idx],
                E_in_W=E_in_w, E_en_W=E_en_w, e_iso_W=comp_w.e_iso, bvals_W=bvals, bvecs_W=bvecs,
                E_in_G=E_in_g, E_en_G=E_en_g, e_iso_G=comp_g.e_iso, bvals_G=bG, bvecs_G=vG, sigma_E2=np.array(sigma_e2))
    base["sigma_G"] = np.array(C.sigma_g(base))
    savez_atomic(base_path(sub), **base)
    shutil.rmtree(wd, ignore_errors=True)
    out = dict(sub=sub, B0=b0, counts=counts, sigma_G=float(base["sigma_G"]), sigma_E2=sigma_e2, t_fit_full_s=t_fit_full, t_split_w_s=t_split_w,
               t_synth_g_s=t_synth_g, wall_s=time.time() - t0)
    C.jdump(out, wdir() / "base" / f"{sub}.json")
    return out


def load_base(sub: str) -> dict:
    z = np.load(base_path(sub))
    return {k: z[k] for k in z.files}


# ── signals ──────────────────────────────────────────────────────────────────────
class Gen:
    """Signal generator on one participant's base state (scheme 'G' or 'W')."""

    def __init__(self, base: dict, scheme: str):
        self.b, self.sch = base, scheme
        self.bvals, self.bvecs = base[f"bvals_{scheme}"], base[f"bvecs_{scheme}"]
        self.comp = L.Comp(self.bvals, self.bvecs)
        self.E_in, self.E_en72, self.e_iso = base[f"E_in_{scheme}"], base[f"E_en_{scheme}"], base[f"e_iso_{scheme}"]
        self.b0 = self.bvals <= L.B0_THR
        self._cache: dict = {}

    def en(self, conv: str, te: float, t2in: float, t2en: float) -> np.ndarray:
        nu = self.b["nu"]
        eff = C.en_state(conv, te, nu, t2in, t2en)
        if eff is None:
            return self.E_en72
        key = (conv, t2in, t2en, te if conv == "Tapp" else None)
        if key not in self._cache:
            if len(self._cache) > 16:
                self._cache.clear()
            self._cache[key] = C.en_for(self.comp, eff, self.b["kappa"], self.b["dirs"])
        return self._cache[key]

    def clean(self, conv: str, te: float, t2in: float, t2en: float, no_decay: bool = False) -> np.ndarray:
        b = self.b
        a_in, a_en, a_iso = (1.0, 1.0, 1.0) if no_decay else C.atten(te, t2in, t2en)
        return C.compose(b["S0"], b["f"], b["nu"], self.E_in, self.en(conv, te, t2in, t2en), self.e_iso, a_in, a_en, a_iso)


def sigma_of(base: dict, noise: str | None) -> float | None:
    if noise is None:
        return None
    return {"snr50": float(base["sigma_G"]), "snr100": float(base["sigma_G"]) / 2.0, "sigmaE2": float(base["sigma_E2"])}[noise]


def fit_one(flat: Flat, gen: Gen, base: dict, p: int, arm_noise: str | None, a_noise: int | None, d: int, conv: str, te: int, truth, no_decay=False) -> dict:
    sig = gen.clean(conv, te, truth[0], truth[1], no_decay=no_decay)
    s = sigma_of(base, arm_noise)
    if s is not None:
        sig = C.rician(sig, s, p, te, a_noise, d)
    o = flat.fit(sig)
    o["SB0"] = sig[:, gen.b0].mean(1)
    return o


# ── controls Z and D2-G: one fit of the noise-free G-N TE 72 signal (all a = 1) ──────────────────────────
def job_ctl72(sub: str) -> dict:
    """The TE 72 signal under T72 with no decay is the base signal; the seven fits of control Z (a = 1 at every TE) are identical, so one fit
    serves Z (seven copies) and D2-G (TE 72 refit vs the stored fit)."""
    t0 = time.time()
    base = load_base(sub)
    p = pidx(sub)
    gen = Gen(base, "G")
    fl = Flat(wdir() / "jobs" / f"{sub}_ctl72_{os.getpid()}" / "job_G", gen.bvals, gen.bvecs, len(base["nu"]))
    o = fit_one(fl, gen, base, p, None, None, 0, "T72", 72, C.CENTER, no_decay=True)
    t_fit = list(fl.t_fit)
    fl.cleanup()
    return dict(sub=sub, D2G=d2g_stats(base, o), Z=z_stats(base, p, o["NDI"], o["FWF"], o["SB0"]), t_fit_s=t_fit, wall_s=time.time() - t0)


def d2g_stats(base: dict, o: dict) -> dict:
    nu = base["nu"]
    dx = np.abs(C.logit(np.clip(o["NDI"], 1e-12, 1 - 1e-12)) - C.logit(nu))
    ang = np.degrees(np.arccos(np.clip(np.abs(np.einsum("ij,ij->i", L.unit_dirs(o["DIR"]), L.unit_dirs(base["dirs"]))), 0, 1)))
    return dict(median_abs_dlogit_ndi=float(np.median(dx)), median_angle_deg=float(np.median(ang)), tol_ndi=L.TOL_D2, tol_angle=L.TOL_D2_ANGLE)


def z_stats(base: dict, p: int, ndi, fwf, sb0) -> dict:
    n = len(ndi)
    tes = C.TES
    est = C.estimate(np.tile(ndi, (7, 1)), np.tile(fwf, (7, 1)), np.tile(sb0, (7, 1)), tes, C.nls_start(p, C.A_NLS_Z, 0, n), solver=_solver())
    ran = np.isfinite(est["delta"]) & (est["status"] > 0)          # voxels of V′ on which the NLS ran and converged (Eq. [12] has no T2in at a = 1)
    a = np.abs(est["delta"][ran])
    return dict(median_abs_delta=float(np.median(a)), p99_abs_delta=float(np.percentile(a, 99)), n_converged=int(ran.sum()), n=int(n),
                tol_median=1e-5, tol_p99=1e-4, solver=_solver())


_SOLVER = {"name": "vec"}


def _solver() -> str:
    """NLS-eq failed on the real fits (G-50 T72 at (95, 60): 98.6-99.3 % within 1e-8 against the 99.9 % criterion), so the scipy reference
    implementation is the solver of the run (PLAN_A 3.12: 'Use scipy'). The vectorized solver stays selectable for tests only."""
    return os.environ.get("A_SOLVER", "scipy")


# ── cells ─────────────────────────────────────────────────────────────────────────
def cell_key(sub: str, arm: str, tag: str, conv: str, ti, d: int) -> str:
    return f"{sub}__{arm}__{tag}__{conv}__t{ti}__d{d}"


def cell_path(sub, arm, tag, conv, ti, d, root=None) -> pathlib.Path:
    return (pathlib.Path(root) if root else wdir() / "cells") / (cell_key(sub, arm, tag, conv, ti, d) + ".json")


def job_cells(sub: str, specs: list, root: str | None = None, vox_root: str | None = None, timing: bool = False, pilot_scipy_n: int = 0) -> dict:
    """specs: dicts(arm, conv, ti, truth, tag, a_noise, a_nls, draws[list], save_vox). Writes one JSON per (spec, draw) under root
    (default work/A/cells). A spec whose cells all exist is skipped."""
    t0 = time.time()
    base = load_base(sub)
    p = pidx(sub)
    n = len(base["nu"])
    gens, flats = {}, {}
    rec = dict(sub=sub, fits=0, t_fit=[], t_nls_vec=[], t_nls_scipy=[], t_synth=[], skipped=0, cells=0)
    solver = _solver()
    for sp in specs:
        arm, conv, ti, tr, tag = sp["arm"], sp["conv"], sp["ti"], tuple(sp["truth"]), sp["tag"]
        a = C.ARMS[arm]
        draws = sp.get("draws", list(range(a["draws"])))
        todo = [d for d in draws if not cell_path(sub, arm, tag, conv, ti, d, root).exists()]
        if not todo:
            rec["skipped"] += 1
            continue
        sch = a["scheme"]
        if sch not in gens:
            gens[sch] = Gen(base, sch)
            flats[sch] = Flat(wdir() / "jobs" / f"{sub}_t{ti}_{os.getpid()}" / f"job_{sch}", gens[sch].bvals, gens[sch].bvecs, n)
        gen, fl = gens[sch], flats[sch]
        a_noise = sp.get("a_noise", a["a_noise"])
        a_nls = sp.get("a_nls", a["a_nls"])
        for d in todo:
            K = len(C.TES)
            ndi, fwf, sb0 = np.empty((K, n)), np.empty((K, n)), np.empty((K, n))
            for k, te in enumerate(C.TES):
                t1 = time.time()
                sig = gen.clean(conv, te, tr[0], tr[1])
                s = sigma_of(base, a["noise"])
                if s is not None:
                    sig = C.rician(sig, s, p, te, a_noise, d)
                rec["t_synth"].append(time.time() - t1)
                o = fl.fit(sig)
                rec["fits"] += 1
                ndi[k], fwf[k], sb0[k] = o["NDI"], o["FWF"], sig[:, gen.b0].mean(1)
            x0 = C.nls_start(p, a_nls, d, n)
            t1 = time.time()
            est = C.estimate(ndi, fwf, sb0, C.TES, x0, solver=solver)
            rec["t_nls_vec" if solver == "vec" else "t_nls_scipy"].append(time.time() - t1)
            if timing and solver != "vec":                         # timing only: the vectorized solver on the same cell (result discarded)
                t1 = time.time()
                C.estimate(ndi, fwf, sb0, C.TES, x0, solver="vec")
                rec["t_nls_vec"].append(time.time() - t1)
            summ = C.summarize(est, ndi)
            summ.update(sub=sub, arm=arm, conv=conv, ti=ti, truth=list(tr), tag=tag, draw=d, a_noise=a_noise, a_nls=a_nls, solver=solver,
                        sigma=sigma_of(base, a["noise"]))
            C.jdump(summ, cell_path(sub, arm, tag, conv, ti, d, root))
            rec["cells"] += 1
            if sp.get("save_vox") and d == 0:
                vr = pathlib.Path(vox_root) if vox_root else wdir() / "vox"
                savez_atomic(vr / (cell_key(sub, arm, tag, conv, ti, d) + ".npz"), delta=est["delta"], t2in=est["t2in"], t2en=est["t2en"], valid=est["valid"])
    for f in flats.values():
        rec["t_fit"] += f.t_fit
        f.cleanup()
    rec["wall_s"] = time.time() - t0
    return rec


# ── control jobs ─────────────────────────────────────────────────────────────────
def job_d2gm(sub: str) -> dict:
    """D2-G-m: the G synthesis with dPar given in mm²/s instead of µm²/ms (synthesis only); D2-G's NDI statistic must fail."""
    t0 = time.time()
    base = load_base(sub)
    p = pidx(sub)
    gen = Gen(base, "G")
    comp = gen.comp
    n = len(base["nu"])
    dp = L.DPAR * 1e-3
    E_in = np.empty((n, len(gen.bvals)))
    E_en = np.empty((n, len(gen.bvals)))
    for i in range(n):
        E_in[i] = comp.e_in(float(base["kappa"][i]), base["dirs"][i], dp)
        E_en[i] = comp.e_en(float(base["nu"][i]), float(base["kappa"][i]), base["dirs"][i], dp)
    sig = C.compose(base["S0"], base["f"], base["nu"], E_in, E_en, gen.e_iso, 1.0, 1.0, 1.0)
    bad = int((~np.isfinite(sig)).any(axis=1).sum())
    if bad:
        raise RuntimeError(f"non-finite mutated signal in {bad} voxels")
    fl = Flat(wdir() / "jobs" / f"{sub}_d2gm", gen.bvals, gen.bvecs, n)
    o = fl.fit(sig)
    fl.cleanup()
    st = d2g_stats(base, o)
    st.update(sub=sub, caught=bool(st["median_abs_dlogit_ndi"] > L.TOL_D2), wall_s=time.time() - t0)
    return st


def job_nlseq(sub: str) -> dict:
    """NLS-eq: vectorized vs scipy reference on 2,000 seeded random valid voxels of X (82.5, 52), G-N T72 (70, 40), G-50 T72 (95, 60)."""
    t0 = time.time()
    base = load_base(sub)
    p = pidx(sub)
    n = len(base["nu"])
    out = {}
    # set 1: X at (82.5, 52)
    ndi, fwf, sb0 = exact_apparent(base, C.CENTER, "G")
    sets = {"X": (ndi, fwf, sb0, C.A_NLS_X)}
    # sets 2, 3: fitted
    gen = Gen(base, "G")
    fl = Flat(wdir() / "jobs" / f"{sub}_nlseq", gen.bvals, gen.bvecs, n)
    for name, arm, tr, d in (("G-N T72 (70,40)", "G-N", (70.0, 40.0), 0), ("G-50 T72 (95,60)", "G-50", (95.0, 60.0), 0)):
        a = C.ARMS[arm]
        K = len(C.TES)
        nd, fw, sb = np.empty((K, n)), np.empty((K, n)), np.empty((K, n))
        for k, te in enumerate(C.TES):
            sig = gen.clean("T72", te, tr[0], tr[1])
            s = sigma_of(base, a["noise"])
            if s is not None:
                sig = C.rician(sig, s, p, te, a["a_noise"], d)
            o = fl.fit(sig)
            nd[k], fw[k], sb[k] = o["NDI"], o["FWF"], sig[:, gen.b0].mean(1)
        sets[name] = (nd, fw, sb, a["a_nls"])
    fl.cleanup()
    rng = np.random.default_rng([C.SEED_ROOT, 3, p])
    for si, (name, (nd, fw, sb, an)) in enumerate(sets.items()):
        ok0 = np.flatnonzero(np.all((nd > C.NDI_LO) & (nd < C.NDI_HI), axis=0) & np.all(sb * nd * (1 - fw) > 0, axis=0))
        pick = np.sort(rng.choice(ok0, size=min(2000, len(ok0)), replace=False))
        x0 = C.nls_start(p, an, 0, n)[pick]
        t1 = time.time()
        xv, sv = C.nls_vec(nd[:, pick], C.TES, x0)
        tv = time.time() - t1
        t1 = time.time()
        xs, ss = C.nls_scipy(nd[:, pick], C.TES, x0)
        ts = time.time() - t1
        diff = np.abs(xv[:, 1] - xs[:, 1])
        diff[~np.isfinite(diff)] = np.inf
        frac = float(np.mean(diff <= 1e-8))
        out[name] = dict(n=int(len(pick)), frac_within_1e8=frac, max_abs_diff=float(np.max(diff)), n_exceed=int((diff > 1e-8).sum()), pass_=bool(frac >= 0.999),
                         t_vec_s=tv, t_scipy_s=ts, scipy_ms_per_voxel=ts / len(pick) * 1e3, vec_converged=float(np.mean(sv > 0)),
                         scipy_status_counts={int(k): int(v) for k, v in zip(*np.unique(ss, return_counts=True))})
    return dict(sub=sub, sets=out, wall_s=time.time() - t0)


def exact_apparent(base: dict, truth, scheme: str, swap: bool = False):
    """Control X inputs: exact apparent NDI (Eq. 3) and FWF (Proposition 1) and the exact b0 of the noise-free scheme-G signal at every TE."""
    gen_t = (truth[1], truth[0]) if swap else truth
    nu, f, S0 = base["nu"], base["f"], base["S0"]
    K = len(C.TES)
    n = len(nu)
    ndi, fwf, sb0 = np.empty((K, n)), np.empty((K, n)), np.empty((K, n))
    for k, te in enumerate(C.TES):
        a_in, a_en, a_iso = C.atten(te, *gen_t)
        tis = nu * a_in + (1 - nu) * a_en
        ndi[k] = nu * a_in / tis
        fwf[k] = f * a_iso / (f * a_iso + (1 - f) * tis)
        sb0[k] = S0 * ((1 - f) * tis + f * a_iso)
    return ndi, fwf, sb0


def x_check(base: dict, p: int, truth, swap: bool = False, solver: str = "vec") -> dict:
    n = len(base["nu"])
    ndi, fwf, sb0 = exact_apparent(base, truth, "G", swap=swap)
    est = C.estimate(ndi, fwf, sb0, C.TES, C.nls_start(p, C.A_NLS_XM if swap else C.A_NLS_X, 0, n), solver=solver)
    v = est["valid"]
    dstar = C.dr2_star(*truth)
    e_d = np.abs(est["delta"][v] - dstar)
    e_in = np.abs(est["t2in"][v] - truth[0])
    e_en = np.abs(est["t2en"][v] - truth[1])
    inv = 1.0 - v.mean()
    ok = bool(np.median(e_d) <= 1e-6 and np.percentile(e_d, 99) <= 1e-4 and np.median(e_in) <= 0.01 and np.median(e_en) <= 0.01 and inv <= 0.001)
    return dict(truth=list(truth), dr2_star=dstar, median_abs_delta=float(np.median(e_d)), p99_abs_delta=float(np.percentile(e_d, 99)),
                n_beyond_p99_bound=int((e_d > 1e-4).sum()), median_abs_t2in=float(np.median(e_in)), median_abs_t2en=float(np.median(e_en)),
                invalid_frac=float(inv), mean_delta=float(np.mean(est["delta"][v])) if v.any() else float("nan"), pass_=ok)


def job_x(sub: str, truths: list, swap: bool = False) -> dict:
    t0 = time.time()
    base = load_base(sub)
    p = pidx(sub)
    out = {f"{t[0]},{t[1]}": x_check(base, p, tuple(t), swap=swap, solver=_solver()) for t in truths}
    return dict(sub=sub, swap=swap, by=out, wall_s=time.time() - t0)


# ── anchor: Gong et al.'s own simulation (PLAN_A 3.5) ──────────────────────────────
def job_anchor(sub: str = "sub-01", n_real: int = 1000, tes_only=None) -> dict:
    t0 = time.time()
    base = load_base(sub)
    p = pidx(sub)
    bv, gv = base["bvals_G"], base["bvecs_G"]
    comp = L.Comp(bv, gv)
    f0in, t2in, t2en, kappa, theta, phi = 0.5, 90.0, 60.0, 2.5, 1.0, 2.0
    n_vec = np.array([math.sin(theta) * math.cos(phi), math.sin(theta) * math.sin(phi), math.cos(theta)])
    e_in = comp.e_in(kappa, n_vec)
    b0 = bv <= L.B0_THR
    sigma = (f0in * math.exp(-98.0 / t2in) + (1 - f0in) * math.exp(-98.0 / t2en)) / 50.0
    fl = Flat(wdir() / "jobs" / f"{sub}_anchor", bv, gv, n_real)
    out = {}
    for ci, f0iso in enumerate((0.0, 0.1, 0.5)):
        for conv in ("T0", "Tapp"):
            ndi, fwf, sb0 = np.empty((7, n_real)), np.empty((7, n_real)), np.empty((7, n_real))
            for k, te in enumerate(C.TES):
                wi = (1 - f0iso) * f0in * math.exp(-te / t2in)
                we = (1 - f0iso) * (1 - f0in) * math.exp(-te / t2en)
                wo = f0iso * math.exp(-te / C.T2ISO)
                nu_k = f0in if conv == "T0" else f0in * math.exp(-te / t2in) / (f0in * math.exp(-te / t2in) + (1 - f0in) * math.exp(-te / t2en))
                e_en = comp.e_en(nu_k, kappa, n_vec)
                sig1 = wi * e_in + we * e_en + wo * comp.e_iso
                sig = np.tile(sig1, (n_real, 1))
                rng = np.random.default_rng(C.noise_seed(p, te, C.A_NOISE_ANCHOR, ci))
                n1 = rng.standard_normal(sig.shape) * sigma
                n2 = rng.standard_normal(sig.shape) * sigma
                sig = np.hypot(sig + n1, n2)
                o = fl.fit(sig)
                ndi[k], fwf[k], sb0[k] = o["NDI"], o["FWF"], sig[:, b0].mean(1)
            est = C.estimate(ndi, fwf, sb0, C.TES, C.nls_start(p, C.A_NLS_ANCHOR, ci, n_real), solver=_solver())
            s = C.summarize(est, ndi)
            out[f"f0iso={f0iso}|{conv}"] = dict(t2in_mean=s["t2in"]["mean"], t2in_sd=s["t2in"]["sd"], t2en_mean=s["t2en"]["mean"], t2en_sd=s["t2en"]["sd"],
                                               n_valid=s["n_valid"], n_invalid=s["n_invalid"], reasons=s["reasons"], delta_mean=s["delta"]["mean"],
                                               ndi_mean_by_te=s["ndi_mean_by_te"])
    fl.cleanup()
    return dict(sub=sub, sigma=sigma, results=out, gong_table1=dict(t2in=[91.035, 1.668, 90.579, 1.972, 90.697, 1.982],
                                                                      t2en=[57.564, 3.744, 59.884, 5.948, 59.160, 5.851]), wall_s=time.time() - t0)


def job_test_paths(_=None) -> dict:
    """Spawned-worker path test: the paths the E2 modules would write to."""
    return a_shim.paths()


def job_test_sleep(s: float = 0.1) -> dict:
    time.sleep(s)
    return dict(ok=True)
