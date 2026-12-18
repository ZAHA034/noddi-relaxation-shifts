"""PLAN_B code tests (no participant data). Run: <python> -I -B test_B.py [name ...]. Prints one line per test: PASS/FAIL name."""
from __future__ import annotations

import math
import pathlib
import sys
import time
import traceback

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import multiprocessing as mp  # noqa: E402

import numpy as np  # noqa: E402

import b_shim  # noqa: E402

b_shim.apply(import_run=True)

import b_jobs  # noqa: E402
import b_lib as B  # noqa: E402
import b_summary as BS  # noqa: E402
import e2_jobs as J  # noqa: E402
import e2_lib as L  # noqa: E402
import e2_summary as S  # noqa: E402

F = b_shim.F
TESTS = []


def test(fn):
    TESTS.append(fn)
    return fn


# ── extrapolation formulas ────────────────────────────────────────────────────
@test
def t_d0_exact_lines():
    rng = np.random.default_rng(1)
    d0, xi = rng.normal(size=81), rng.normal(size=81) * 0.01
    for (t1, t2) in B.PAIRS:
        got = B.extrap_pair(d0 + t1 * xi, d0 + t2 * xi, t1, t2)
        assert np.max(np.abs(got - d0)) < 1e-12
        assert np.max(np.abs(B.slope_pair(d0 + t1 * xi, d0 + t2 * xi, t1, t2) - xi)) < 1e-14
    i, s = B.ols_fit([d0 + t * xi for t in B.TES], B.TES)
    assert np.max(np.abs(i - d0)) < 1e-12 and np.max(np.abs(s - xi)) < 1e-14
    wi, ws = B.ols_weights(B.TES)
    assert abs(wi.sum() - 1) < 1e-14 and abs(wi @ np.array(B.TES)) < 1e-12 and abs(ws @ np.array(B.TES) - 1) < 1e-14
    y = np.array([0.3, -0.2, 0.9])
    ic, sl = B.ols_fit([np.array([v]) for v in y], B.TES)
    c = np.polyfit(B.TES, y, 1)
    assert abs(ic[0] - c[1]) < 1e-12 and abs(sl[0] - c[0]) < 1e-14 and abs(wi @ y - c[1]) < 1e-12


@test
def t_d0_formula_hand_value():
    # relaxation-only linear path: Δx(t) = t ξ ρ(t); d̂0 = t1 t2 ξ (ρ1 − ρ2)/(t2 − t1) (PLAN_B 0), hand-computed
    xi = L.grid_point("P7")["xi"]
    r1, r2 = 0.9, 0.85
    got = B.extrap_pair(np.array([72 * xi * r1]), np.array([102 * xi * r2]), 72, 102)[0]
    want = 72 * 102 * xi * (r1 - r2) / 30
    assert abs(got - want) < 1e-12
    # w-form identity
    assert abs(B.pred_d0_from_w(r1, r2, 72, 102, 0.0, xi) - want) < 1e-12
    # mutation: t1, t2 exchanged gives a different value on the same input
    bad = B.extrap_pair(np.array([72 * xi * r1]), np.array([102 * xi * r2]), 72, 102, exchange=True)[0]
    assert abs(bad - want) > 1e-3


@test
def t_pool_order():
    v = np.arange(81, dtype=float)
    v[3] = np.nan
    p = B.pool(v)
    pm = [np.nanmean(v[:27]), np.nanmean(v[27:54]), np.nanmean(v[54:])]
    assert abs(p["mean"] - np.mean(pm)) < 1e-12 and p["n_values"] == 80


# ── shim: paths in the parent and in a spawned worker ─────────────────────────
def _check_paths(d: dict, where: str):
    wb = str(b_shim.WB)
    for k in ("OUT", "WORK", "SEALED", "GATE_FILE", "DISK_LOG", "SYNTH_SRC", "real_src_work"):
        assert d[k].startswith(wb), (where, k, d[k])
    assert d["READ_LOG"] == str(F / "read_log.jsonl") == d["real_src_read_log"], (where, d["READ_LOG"])
    assert d["N_PROC"] == 3 and d["MEM_LIMIT_MB"] == 12 * 1024 and d["GATE_LOW_GB"] == 30.0 and d["GATE_STEP_S"] == 300.0
    assert d["e2_jobs_build_patched"] and d["e2_jobs_warp_patched"]


@test
def t_worker_paths():
    here = b_jobs.task_paths(True)
    _check_paths(here, "parent")
    ctx = mp.get_context("spawn")
    with ctx.Pool(1, initializer=b_jobs.init_worker, maxtasksperchild=1) as p:
        there = p.apply(b_jobs.call, ("paths", dict(import_run=True)))
    assert there["pid"] != here["pid"]
    _check_paths(there, "worker")
    # a write through E2's own disk_event in the worker lands in F/work/B, and the calib folder is untouched
    with ctx.Pool(1, initializer=b_jobs.init_worker, maxtasksperchild=1) as p:
        p.apply(b_jobs.call, ("paths", dict(import_run=False)))
    assert str(L.DISK_LOG).startswith(str(b_shim.WB))
    assert not str(L.DISK_LOG).startswith(str(b_shim.E2))


# ── generators ────────────────────────────────────────────────────────────────
def _synth_S(n=10, seed=3):
    sys.path.insert(0, str(b_shim.E2CODE))
    import e2_phase1_unit as U
    bvals, bvecs = U.reviewer_scheme()
    comp = L.Comp(bvals, bvecs)
    rng = np.random.default_rng(seed)
    ndi = rng.uniform(0.3, 0.85, n)
    odi = rng.uniform(0.08, 0.5, n)
    fwf = rng.uniform(0.0, 0.2, n)
    dirs = rng.normal(size=(n, 3))
    y = np.empty((n, 64))
    for i in range(n):
        y[i] = 900 * comp.noddi(ndi[i], L.odi_to_kappa(odi[i]), fwf[i], L.unit_dirs(dirs[i:i + 1])[0]) + rng.normal(size=64) * 8
    E_in, E_en, S0 = L.split(comp, y, ndi, odi, fwf, dirs)
    S_ = dict(ndi=ndi, odi=odi, fwf=fwf, dirs=dirs, y=y, E_in=E_in, E_en=E_en, S0=S0, e_iso=comp.e_iso, bvals=bvals, bvecs=bvecs, idx=np.arange(n))
    S_["Sin"], S_["Sen"], S_["Siso"] = L.parts(S0, E_in, E_en, comp.e_iso, ndi, fwf)
    S_["r"] = y - (S_["Sin"] + S_["Sen"] + S_["Siso"])
    return S_, comp


@test
def t_build_delegates_and_matches_E2_F():
    S_, comp = _synth_S()
    src = dict(te=72, p=1, sigma={"Q-d": 15.0})
    bb = B.make_build(J._b_orig_build)
    for nm in ("base_y", "Z", "R|P7", "N|P5", "N|base", "F|P5", "Q-d|0|P6", "Q-d|0|base"):
        a = bb(nm, S_, src, comp, {})
        b = J._b_orig_build(nm, S_, src, comp, {})
        assert np.array_equal(a, b), nm
    # frac_clean with unit amplitudes is E2's F signal without the residual, bit for bit
    dan = L.amps("P6", 72)[2]
    a = B.frac_clean(S_, comp, dan, 1.0, 1.0) + S_["r"]
    assert np.array_equal(a, J._b_orig_build("F|P6", S_, src, comp, {}))
    # H1 / HH kinds: shapes, arms, and amplitude / residual structure
    h1r, h1n = bb("H1|R", S_, src, None, {}), bb("H1|N", S_, src, None, {})
    assert np.max(np.abs((h1r - h1n) - S_["r"])) < 1e-9
    hhn = bb("HH|N", S_, src, None, {})
    ae = math.exp(-72 * B.XI7 / 2)
    nup, E = B.e_en_shifted(S_, comp, B.DELTA_HH)
    f, s0, nu1 = S_["fwf"][:, None], S_["S0"][:, None], nup[:, None]
    want = s0 * ((1 - f) * (nu1 * S_["E_in"] + (1 - nu1) * ae * E) + f * S_["e_iso"][None, :])
    assert np.max(np.abs(hhn - want)) < 1e-12
    fhh = bb("FHH|R", S_, src, None, {})
    nup2, E2_ = B.e_en_shifted(S_, comp, B.DELTA_HH + 72 * B.XI7 / 2)
    assert np.max(np.abs(fhh - (B.frac_clean(S_, comp, B.DELTA_HH + 72 * B.XI7 / 2, 1.0, 1.0) + S_["r"]))) == 0
    # R|P7 mutation RM|P7 differs from R|P7 and equals the generator with 1.01 × the rates
    rm, rr = bb("RM|P7", S_, src, None, {}), bb("R|P7", S_, src, None, {})
    assert np.max(np.abs(rm - rr)) > 1e-6
    g = L.grid_point("P7")
    assert np.max(np.abs(rm - (math.exp(-72 * 1.01 * g["dR2_in"]) * S_["Sin"] + math.exp(-72 * 1.01 * g["dR2_en"]) * S_["Sen"] + S_["Siso"] + S_["r"]))) == 0


@test
def t_qd_noise_same_as_E2():
    S_, comp = _synth_S()
    src = dict(te=132, p=2, sigma={"Q-d": 11.0})
    c_e2, c_b = {}, {}
    J._b_orig_build("Q-d|1|base", S_, src, comp, c_e2)
    n1, n2 = B.q_noise(src, S_["y"], 132, 1, c_b)
    (e1, e2) = c_e2[(0, 1)]
    assert np.array_equal(n1, e1) and np.array_equal(n2, e2)
    # base and perturbed Q-d sets of the new kinds share the draw
    bb = B.make_build(J._b_orig_build)
    cache = {}
    bb("Q-d|1|base", S_, src, comp, cache)
    n1a = cache[(0, 1)][0]
    bb("H1|Q-d|1", S_, src, comp, cache)
    assert cache[(0, 1)][0] is n1a


@test
def t_split_wrapper_skips_G_only():
    calls = []

    def orig(comp, y, ndi, odi, fwf, dirs, dpar=1.7, wrong_kappa=False):
        calls.append(dpar)
        return "x", "y", "z"
    sp = B.make_split(orig)
    y = np.zeros((4, 64))
    assert sp(None, y, 0, 0, 0, 0) == ("x", "y", "z")
    a, b_, c = sp(None, y, 0, 0, 0, 0, dpar=L.G_DPAR)
    assert a.shape == (4, 64) and calls == [1.7]


# ── extra maps, weights, X-B on synthetic arrays (identity warp) ──────────────
class FakeCtx:
    def __init__(self, roi_flat, labels, unit_labels, sets, pred=None):
        self.labels, self.unit_labels, self.sets, self.pred = labels, unit_labels, sets, pred or {}
        self.n_roi = len(labels)
        self.src = dict(te=0)

    def set(self, name, fault=None):
        if name not in self.sets:
            raise FileNotFoundError(name)
        return self.sets[name]

    def u(self, vals, keep=None):
        return L.unit_values(vals, self.labels, self.unit_labels, keep)


def _synth_extra(te, seed, shape=(14, 14, 9), partial=True):
    rng = np.random.default_rng(seed)
    mask = np.ones(shape, bool)
    mask[0] = False
    ndi_vol = rng.uniform(0.0, 1.0, shape).astype(np.float32)
    ndi_vol[rng.random(shape) < 0.07] = 0.0                       # boundary voxels
    ndi_vol[rng.random(shape) < 0.05] = 1.0
    ndi_vol[rng.random(shape) < 0.04] = rng.uniform(0.01, 0.03)  # near the clip: partial after a negative shift
    ndi_vol[~mask] = 0
    D = mask & (rng.random(shape) < 0.9)
    idx = np.flatnonzero(D.ravel())
    ndi = ndi_vol.ravel()[idx].astype(float)
    names, maps, counts = B.make_extra_maps(shape, mask, idx, ndi_vol[mask], ndi, te)
    roi_flat = np.flatnonzero((rng.random(shape) < 0.5).ravel())
    labels = rng.integers(1, 28, len(roi_flat))
    unit_labels = [[i] for i in range(1, 28)]
    ex = {n: np.asarray(m, float).ravel()[roi_flat] for n, m in zip(names, maps)}
    return ex, labels, unit_labels, counts, roi_flat, (ndi_vol, idx, ndi)


def _synth_world(seed0=10):
    ctxs, extras, counts = {}, {}, {}
    for pi, sub in enumerate(L.SUBJECTS):
        for te in L.TES:
            ex, lab, ul, cnt, roi_flat, _ = _synth_extra(te, seed0 + 31 * pi + te)
            ctxs[f"{sub}|TE{te}"] = FakeCtx(roi_flat, lab, ul, {})
            extras[f"{sub}|TE{te}"] = ex
            counts[f"{sub}|TE{te}"] = cnt
    return ctxs, extras, counts


@test
def t_extra_maps_properties():
    ex, lab, ul, cnt, roi_flat, (vol, idx, ndi) = _synth_extra(72, 5)
    c7 = cnt["P7"]
    assert c7["n_partial"] > 0 and c7["n_exact"] > 0               # the synthetic set has partially shifted voxels (clipping matters)
    # at an exactly shifted voxel, the logit difference equals the shift
    Lb, Lp = ex["L_base"], ex["L_pipe|P7"]
    sh = B.apparent_shift("P7", 72)
    w = ex["W|P7"]
    assert np.nanmax(np.abs((Lp - Lb) - w * sh)) < 1e-5


@test
def t_XB_passes_and_mutation_fails():
    ctxs, extras, counts = _synth_world()
    r = B.control_XB(ctxs, extras)
    assert r["pass"], r
    assert all(v["max_abs_unit_contrast_diff"] < B.TOL_XB for v in r["by"].values())
    m = B.control_XB(ctxs, extras, exchange=True)
    assert m["caught"] and not m["by"]["P7"]["pass"], m
    # and the check can fail for a different reason: weights perturbed
    bad = {k: dict(v) for k, v in extras.items()}
    for k in bad:
        bad[k]["W|P7"] = bad[k]["W|P7"] * 1.01
    assert not B.control_XB(ctxs, bad)["pass"]


@test
def t_X_alpha_consistent_with_E2_formula():
    ctxs, extras, _ = _synth_world()
    # alpha_u = Δ^pipe / Δ_an from the extra record equals E2's formula on the same values
    k = "sub-01|TE72"
    C, ex = ctxs[k], extras[k]
    dp = L.logit(C.u(ex["nu_pipe|P7"])) - L.logit(C.u(ex["nu_hat"]))
    pu = B.pipe_units(C, ex, "P7")
    assert np.array_equal(dp, pu["dx"])


# ── S, S-m on synthetic participants ──────────────────────────────────────────
def _fake_S_world(scale=1.0, seed=2):
    """3 participants × TE; sets R|g, N|g, N|base, Q-d, base_y with a linear fitted response of known size."""
    rng = np.random.default_rng(seed)
    ctxs, sealed = {}, dict(cells={}, )
    for pi, sub in enumerate(L.SUBJECTS):
        for te in L.TES:
            nroi = 400
            lab = rng.integers(1, 28, nroi)
            ul = [[i] for i in range(1, 28)]
            base = rng.uniform(0.3, 0.8, nroi)
            sets = {}
            def mk(v):
                a = np.stack([v, np.full(nroi, 0.1), np.full(nroi, 0.1)])
                return dict(vals=np.vstack([a, np.zeros((1, nroi))]), n_negative_meas=0)
            sets["base_y"], sets["N|base"] = mk(base), mk(base)
            pred = {"nu_hat": base}
            for g in ("P5", "P6", "P7"):
                dan = L.amps(g, te)[2]
                nu_p = L.nu_odds(base, dan)
                pred[f"nu_pred|{g}"] = nu_p
                pred[f"f_app|{g}"] = np.full(nroi, 0.1)
                pert = 1 / (1 + np.exp(-(np.log(base / (1 - base)) + scale * 0.8 * dan)))
                sets[f"R|{g}"], sets[f"N|{g}"] = mk(pert), mk(pert)
                for d in (0, 1):
                    sets[f"Q-d|{d}|base"], sets[f"Q-d|{d}|{g}"] = mk(base), mk(pert)
            pred["f_hat"] = np.full(nroi, 0.1)
            ctxs[f"{sub}|TE{te}"] = FakeCtx(None, lab, ul, sets, pred)
    return ctxs


@test
def t_S_pass_and_S_m_fails():
    ctxs = _fake_S_world()
    # sealed values written by E2's own cell() on the same world
    sealed = dict(cells={}, )
    # E2's cell() needs scipy spearman on unit vectors: use it directly
    for te in L.TES:
        cte = [ctxs[f"{s}|TE{te}"] for s in L.SUBJECTS]
        for g in ("P5", "P6", "P7"):
            for arm in ("R", "N", "Q-d"):
                if arm == "Q-d" and te == 132:
                    continue
                sealed["cells"][f"{g}|TE{te}|{arm}"] = dict(rho_p=S.cell(cte, g, te, arm)["rho_p"])
    ctl = dict(F=dict(cells={}))
    r = B.control_S(ctxs, sealed, ctl, f_cells=[])
    assert r["pass"] and r["max_abs_diff"] == 0.0 and r["n_compared"] == 3 * (3 * 3 * 2 + 3 * 2)
    # S can fail: a generator change (rho scaled 1.01 in the fitted response) is seen
    ctxs2 = _fake_S_world(scale=1.01)
    r2 = B.control_S(ctxs2, sealed, ctl, f_cells=[])
    assert not r2["pass"] and r2["max_abs_diff"] > 1e-6
    # S-m: the 'RM|P7' sets of the mutated generator are compared against sealed R|P7 -> must differ
    for k, C in ctxs.items():
        if k.endswith("TE72"):
            C.sets["RM|P7"] = ctxs2[k].sets["R|P7"]
    m = B.control_Sm(ctxs, sealed)
    assert m["caught"], m
    for k, C in ctxs.items():                                       # a mutation that changes nothing is not caught
        if k.endswith("TE72"):
            C.sets["RM|P7"] = C.sets["R|P7"]
    assert not B.control_Sm(ctxs, sealed)["caught"]


@test
def t_S_bits_logit_channel_leaves_ndi_bit_identical():
    """The logit-first channel is added to the warp stack; the NDI, ODI, FWF values must be bit-identical to E2's 3-map warp."""
    import nibabel as nib
    import subprocess
    wd = b_shim.WB / "tests" / "sbits"
    import shutil as _sh
    _sh.rmtree(wd, ignore_errors=True)
    wd.mkdir(parents=True, exist_ok=True)
    shape = (30, 30, 20)
    aff = np.diag([-2.5, 2.5, 2.5, 1.0])
    aff[:3, 3] = np.array([0.0, -18.0, 18.0]) - aff[:3, :3] @ ((np.array(shape) - 1) / 2)
    rng = np.random.default_rng(4)
    maps = [rng.uniform(0, 1, shape).astype(np.float32) for _ in range(3)]
    mask = np.ones(shape, np.uint8)
    nib.save(nib.Nifti1Image(mask, aff), str(wd / "nat.nii.gz"))
    fenv = L.fsl_env()
    subprocess.run([str(L.FSLDIR / "bin" / "flirt"), "-in", str(wd / "nat.nii.gz"), "-ref", str(L.TEMPLATE_NOEXT), "-applyxfm", "-usesqform",
                    "-omat", str(wd / "n2s.mat"), "-out", str(wd / "tmpf")], env=fenv, check=True)
    (wd / "tmpf.nii.gz").unlink(missing_ok=True)
    subprocess.run([str(L.FSLDIR / "bin" / "convertwarp"), f"--ref={L.TEMPLATE_NOEXT}", f"--premat={wd / 'n2s.mat'}", f"--out={wd / 'warp'}", "--relout"],
                   env=fenv, check=True)
    tpl = nib.load(str(L.TEMPLATE_NOEXT) + ".nii.gz")
    inside = np.flatnonzero((np.asarray(tpl.dataobj) > 2000).ravel())
    roi = L.RoiIndex.__new__(L.RoiIndex)
    roi.flat, roi.labels = inside[::7], np.ones(len(inside[::7]), int)
    hdr = np.frombuffer(nib.Nifti1Header().binaryblock, np.uint8).copy()
    plain = b_jobs.J._b_orig_warp_take(maps, aff, wd / "warp.nii.gz", wd / "job1" / "tmp", roi, hdr)
    B.CURRENT.clear()
    B.CURRENT.update(name="test|set", idx=np.arange(10))
    patched = J.warp_take(maps, aff, wd / "warp.nii.gz", wd / "job" / "tmp", roi, hdr)
    assert patched.shape[0] == 4 and plain.shape[0] == 3
    assert np.array_equal(patched[:3], plain, equal_nan=True), float(np.nanmax(np.abs(patched[:3] - plain)))
    assert np.isfinite(patched[3]).all()
    # the sidecar was written next to the job (tmp.parent.parent / sets)
    assert (wd / "sets" / "test_set.clip.json").exists(), list(wd.rglob("*"))
    assert not B.CURRENT
    import shutil
    shutil.rmtree(wd, ignore_errors=True)


def _ALLPASS():
    return {k: {"pass": True} for k, _ in BS.REQUIRED_CONTROLS}


@test
def t_summary_on_synthetic_dx():
    """compute_b1 on exact signal-model contrasts: d̂0 = δ0 (bias 0), slopes = ξ; with the pipeline weight 1 everywhere."""
    D, P = {}, {}
    n = 81
    for scen, sp in B.SCEN.items():
        for arm in sp["arms"]:
            for te in B.TES:
                v = np.full(n, sp["delta0"] + te * sp["xi"])
                D[(scen, arm, te)] = dict(dx=v, dxL=v, draws_dx=[v, v] if arm == "Q-d" else None, draws_dxL=[v, v] if arm == "Q-d" else None,
                                          n_dropped=0, n_negative_meas=0)
    for key in B.PIPE_SCEN:
        d0, xi = {"P5": (0, B.SCEN["H0-P5"]["xi"]), "P6": (0, B.SCEN["H0-P6"]["xi"]), "P7": (0, B.SCEN["H0-P7"]["xi"]),
                  "H1": (B.DELTA_H1, 0), "HH": (B.DELTA_HH, B.XI7 / 2)}[key]
        for te in B.TES:
            v = np.full(n, d0 + te * xi)
            P[(key, te)] = dict(dx=v, dxL=v, wbar=np.ones(n))
    res = BS.compute_b1(D, P, _ALLPASS(), {})
    e = res["extrap"]["H0-P7|R|72_102"]
    assert abs(e["bias"]) < 1e-12 and abs(e["slope"]["mean"] - B.SCEN["H0-P7"]["xi"]) < 1e-14
    assert abs(res["extrap"]["H1|R|72_102"]["ratio"] - 1) < 1e-12
    assert abs(res["extrap"]["HH|N|OLS"]["bias"]) < 1e-12
    assert res["decomposition"]["H0-P7"]["tie_mainly"] in (True, False)
    assert "H0" in res["readings"] and "extrapolated to" in res["readings"]["H0"] and "0.000 at zero TE" in res["readings"]["H0"]
    res2 = BS.compute_b1(D, P, dict(_ALLPASS(), S={"pass": False}), {})
    assert res2["readings"]["all"].startswith("The controls failed (S)")


# ── B2 ────────────────────────────────────────────────────────────────────────
@test
def t_b2_variance_bruteforce():
    import b2
    rng = np.random.default_rng(7)
    for ts in ((72, 102), (72, 102, 132)):
        for (st, q, tg, re) in ((0.25, 0.5, 0.0, 0.0), (0.4, 0.75, 0.005, 0.5)):
            v = b2.variances(ts, st, q, tg, re)
            n, K = 400000, len(ts)
            sm = b2.sigma_m(ts, math.sqrt(q) * st)
            R = (1 - re) * np.eye(K) + re * np.ones((K, K))
            Lc = np.linalg.cholesky(np.diag(sm) @ R @ np.diag(sm))
            c = (rng.standard_normal((n, 1)) * math.sqrt(1 - q) * st + rng.standard_normal((n, 1)) * tg * np.array(ts)[None] + rng.standard_normal((n, K)) @ Lc.T)
            A = np.c_[np.ones(K), np.array(ts, float)]
            est = c @ np.linalg.pinv(A).T                      # (n, 2): intercept, slope per person
            assert abs(est[:, 0].var() / v["var_int"] - 1) < 0.02, (ts, st, est[:, 0].var(), v["var_int"])
            assert abs(est[:, 1].var() / v["var_slope"] - 1) < 0.02, (ts, st, est[:, 1].var(), v["var_slope"])
    # b_i passes with weight 1 and g_i cancels in the intercept (tau_g does not enter var_int)
    a, b_ = b2.variances((72, 102), 0.25, 0.5, 0.0, 0.0), b2.variances((72, 102), 0.25, 0.5, 0.05, 0.0)
    assert abs(a["var_int"] - b_["var_int"]) < 1e-15
    # the swapped-weight variance differs (the mutation MC-m has something to change); review: 23.75 vs 30.23 times sigma_m(72)^2
    sw = b2.variances((72, 102), 0.25, 0.5, 0.0, 0.0, swap=True)
    assert abs(sw["var_int"] - a["var_int"]) > 1e-3


@test
def t_b2_power_matches_mc_and_mutation_fails():
    import b2
    ts = (72, 102)
    mu = np.array([-0.2, -0.25])
    w, _ = b2.ols_weights(ts)
    v = b2.variances(ts, 0.25, 0.5, 0.0, 0.0)
    for n in (10, 30):
        pa = float(b2.power_t(float(w @ mu), math.sqrt(v["var_int"]), n))
        pm = b2.mc_rate(mu, ts, b2.pri_params(), n, 5, 20000)
        assert abs(pa - pm) <= b2.mc_tol(pa, 63), (n, pa, pm)
    vs = b2.variances(ts, 0.25, 0.5, 0.0, 0.0, swap=True)
    pm_bad = float(b2.power_t(float(w @ mu), math.sqrt(vs["var_int"]), 30))
    pm = b2.mc_rate(mu, ts, b2.pri_params(), 30, 5, 20000)
    assert abs(pm_bad - pm) > b2.mc_tol(pm_bad, 63)
    # H0 mean exactly zero gives the size alpha analytically
    assert abs(float(b2.power_t(0.0, 1.0, 20)) - 0.05) < 1e-12


@test
def t_b2_controls_end_to_end_synthetic():
    import b2
    cells = b2.enumerate_cells()
    assert cells["n_primary_cells"] == 63 and cells["n_h0size_cells"] == 21
    ctl = b2.run_controls(b2.means_synthetic_rho(), cells)
    assert ctl["MC"]["pass"] and ctl["MC-m"]["caught"] and ctl["SM"]["pass"] and ctl["H0-size"]["pass"], {k: v.get("pass") for k, v in ctl.items()}
    # SM can fail: a mean set that is not the signal model gives E[d̂0] != δ0
    sig = b2.means_signal()
    w, _ = b2.ols_weights((72, 102))
    bad = {t: v * 1.01 for t, v in sig["H1"].items()}
    assert abs(float(w @ np.array([bad[72], bad[102]])) - (-1.124)) > 1e-12



# ── review fixes (REVIEW_results_B findings 1-5, 9, 10; item 8) ───────────────────────────────────────────────
def _synth_DP(n=81, mutate=None):
    """Exact signal-model contrasts (as t_summary_on_synthetic_dx); mutate(D) may change entries before the summary."""
    D, P = {}, {}
    for scen, sp in B.SCEN.items():
        for arm in sp["arms"]:
            for te in B.TES:
                v = np.full(n, sp["delta0"] + te * sp["xi"])
                D[(scen, arm, te)] = dict(dx=v, dxL=v, draws_dx=[v, v] if arm == "Q-d" else None, draws_dxL=[v, v] if arm == "Q-d" else None,
                                          n_dropped=0, n_negative_meas=0)
    for key in B.PIPE_SCEN:
        d0, xi = {"P5": (0, B.SCEN["H0-P5"]["xi"]), "P6": (0, B.SCEN["H0-P6"]["xi"]), "P7": (0, B.SCEN["H0-P7"]["xi"]),
                  "H1": (B.DELTA_H1, 0), "HH": (B.DELTA_HH, B.XI7 / 2)}[key]
        for te in B.TES:
            v = np.full(n, d0 + te * xi)
            P[(key, te)] = dict(dx=v, dxL=v, wbar=np.ones(n))
    if mutate:
        mutate(D, P)
    return D, P


@test
def t_first_n_exceeding_is_smallest_n():
    """Finding 1: smallest n >= 2 with power > level, against a linear search; the edge case (n = 2 already exceeds) returns 2."""
    import b2
    cases = [(-1.107, 0.25 * math.sqrt(0.5) * 1.3, 0.10), (-0.25, 0.3, 0.10), (-0.25, 0.3, 0.50), (-1.1, 0.4, 0.50), (-0.012, 0.2, 0.10),
             (-0.9, 0.05, 0.10), (-0.9, 0.05, 0.50), (-0.3, 0.1, 0.10), (-0.6, 0.35, 0.50), (-0.0005, 0.2, 0.10)]
    n_edge = 0
    for mean, sd, level in cases:
        got = b2.first_n_exceeding(mean, sd, level)
        lin = next((n for n in range(2, 5000) if float(b2.power_t(mean, sd, n)) > level), None)
        if lin is not None:
            assert got == lin, (mean, sd, level, got, lin)
        else:
            assert got is None or got > 4999, (mean, sd, level, got)
        n_edge += int(lin == 2)
    assert n_edge >= 2                                           # the n = 2 edge case is among the cases
    assert b2.first_n_exceeding(-0.9, 0.05, 0.10) == 2


@test
def t_b2_ranges_over_sigma_tot_q_and_first_n_in_grid():
    """Findings 1 + 2 on a mean set: stored first-n values equal a linear search; the three reading ranges are over the 12 sigma_tot x q combinations."""
    import b2
    means = b2.means_synthetic_rho()
    grid = b2.analytic_grid(means, "synthetic")
    c = grid["H0-P7"]["72_102"]["combos"]["sigma_tot=0.25|q=0.5|tau_g_mult=0.0|r_e=0.0"]
    for lvl, f in ((0.10, "n_first_exceeding_0.10_intercept"), (0.50, "n_first_exceeding_0.50_intercept")):
        lin = next(n for n in range(2, 5000) if float(b2.power_t(grid["H0-P7"]["72_102"]["mean_intercept"], c["sd_intercept"], n)) > lvl)
        assert c[f] == lin, (f, c[f], lin)
    rd = b2.readings(grid, {"MC": {"pass": True}})
    rg = rd["ranges"]
    sub = [k for k in grid["H1"]["72_102"]["combos"] if k.endswith("|tau_g_mult=0.0|r_e=0.0")]
    assert len(sub) == 12 and rg["n_combinations"] == 12
    h1 = [grid["H1"]["72_102"]["combos"][k]["n80_intercept_exact"] for k in sub]
    sl = [grid["H0-P7"]["72_102"]["combos"][k]["n80_slope_exact"] for k in sub]
    assert rg["n80_H1_intercept_over_sigma_tot_q"] == (min(h1), max(h1)) and rg["n80_H0_slope_over_sigma_tot_q"] == (min(sl), max(sl))
    mu0 = grid["H0-P7"]["72_102"]["mean_intercept"]
    rates = [float(b2.power_t(mu0, grid["H0-P7"]["72_102"]["combos"][k]["sd_intercept"], grid["H1"]["72_102"]["combos"][k]["n80_intercept_exact"])) for k in sub]
    assert rg["H0_intercept_rejection_rate_at_n80_H1_over_sigma_tot_q"] == (min(rates), max(rates))
    allsl = [r["n80_slope_exact"] for r in grid["H0-P7"]["72_102"]["combos"].values()]
    assert rd["ranges_all_48_combinations_including_tau_g_and_r_e"]["n_combinations"] == 48
    assert rd["ranges_all_48_combinations_including_tau_g_and_r_e"]["n80_H0_slope"] == (min(allsl), max(allsl))
    assert max(allsl) > max(sl)                                  # tau_g widens the 48-combination span, so the two ranges are not the same thing


@test
def t_attribution_words_and_logit_first_template():
    """Finding 3: fixed words incl. the FISO sentence; logit-first uses the plan's two templates, as a separate field."""
    f = BS.FISO_WORDS
    assert BS.attribution_clause(True, 0.9) == "and the fitter's part comes mainly from the tie of that diffusivity to the fitted fraction (Proposition 2) " + f
    assert BS.attribution_clause(False, 0.715) == "and the tie accounts for 0.715 of the fitter's part " + f
    assert f == "(F also differs from R in apparent FISO.)"

    def mut(D, P):
        for te in B.TES:
            for scen, e in (("H0-P7", 0.10), ("F-P7", 0.05)):          # R bias 0.10, F bias 0.05 -> share 0.5 (not 'mainly')
                v = D[(scen, "R", te)]["dx"] + e
                D[(scen, "R", te)].update(dx=v, dxL=v)
    res = BS.compute_b1(*_synth_DP(mutate=mut), _ALLPASS(), {})
    r = res["readings"]
    assert r["attribution"].endswith(BS.FISO_WORDS) and r["attribution"].startswith("and the tie accounts for 0.500 of the fitter"), r["attribution"]
    assert "attribution_fitter_part_logit_first" in r and "tie share" not in r["attribution_fitter_part_logit_first"]
    assert r["attribution_fitter_part_logit_first"].endswith(BS.FISO_WORDS)
    assert "attribution_logit_first" not in r


@test
def t_predictions_per_plan_2_5():
    """Finding 4: window only for H1 in R and N; Q-d direction per pair + response falls with TE; H1/2 against 0.05 (descriptive)."""
    def mut(D, P):
        for te, val in ((72, -1.03), (102, -1.00), (132, -0.93)):      # fitted Q-d response to the fraction loss falls with TE
            v = np.full(81, val)
            D[("H1", "Q-d", te)].update(dx=v, dxL=v, draws_dx=[v, v], draws_dxL=[v, v])
    res = BS.compute_b1(*_synth_DP(mutate=mut), _ALLPASS(), {})
    pr = res["predictions"]
    assert set(k for k in pr if k.startswith("H1|")) == {"H1|R", "H1|N", "H1|Q-d_direction"}, list(pr)
    assert not any(k.startswith("HH|") for k in pr), list(pr)
    assert "within_0_90_1_10" in pr["H1|R"] and "within_0_90_1_10" in pr["H1|N"]
    qd = pr["H1|Q-d_direction"]
    assert qd["72_102"]["further_from_zero_than_delta0"] is False and qd["72_132"]["further_from_zero_than_delta0"] is True
    assert qd["102_132"]["further_from_zero_than_delta0"] is True and qd["OLS"]["further_from_zero_than_delta0"] is True
    assert qd["fitted_response_falls_with_TE"] is True and qd["fitted_dx_mean_by_TE"]["72"] == -1.03
    assert "absdiff_below_threshold" in pr["HH_vs_half_sum"] and pr["HH_vs_half_sum"]["threshold"] == 0.05
    assert "HH|R" in res["ratios_descriptive"]["values"] and "H1|Q-d" in res["ratios_descriptive"]["values"]


@test
def t_attribution_field_and_h0_bias_by_pair():
    """Findings 5 + item 8: attribution filled (b_F, b_R, 1 - b_F/b_R) for P5, P6, P7, H1/2 over pairs and OLS; H0 bias per pair; Q-d draw half-difference."""
    def mut(D, P):
        for te in B.TES:
            for scen, e in (("H0-P5", 0.2), ("F-P5", 0.05), ("H0-P6", 0.2), ("F-P6", 0.1), ("H0-P7", 0.4), ("F-P7", 0.1), ("HH", 0.2), ("F-HH", 0.1)):
                v = D[(scen, "R", te)]["dx"] + e
                D[(scen, "R", te)].update(dx=v, dxL=v)
            v0, v1 = D[("H0-P7", "Q-d", te)]["dx"] + 0.30, D[("H0-P7", "Q-d", te)]["dx"] + 0.34
            D[("H0-P7", "Q-d", te)].update(dx=(v0 + v1) / 2, dxL=(v0 + v1) / 2, draws_dx=[v0, v1], draws_dxL=[v0, v1])
    res = BS.compute_b1(*_synth_DP(mutate=mut), _ALLPASS(), {})
    at = res["attribution"]
    assert set(at) == {"H0-P5", "H0-P6", "H0-P7", "HH"}, list(at)
    for scen, bR, bF in (("H0-P5", 0.2, 0.05), ("H0-P6", 0.2, 0.1), ("H0-P7", 0.4, 0.1), ("HH", 0.2, 0.1)):
        assert set(at[scen]) == {"72_102", "72_132", "102_132", "OLS"}
        for pk, e in at[scen].items():
            assert abs(e["b_R"] - bR) < 1e-12 and abs(e["b_F"] - bF) < 1e-12 and abs(e["share_1_minus_bF_over_bR"] - (1 - bF / bR)) < 1e-12, (scen, pk, e)
    h = res["h0_bias_by_pair"]["H0-P7"]
    assert set(h) == {"R", "N", "Q-d", "F", "Q-d_mc_halfdiff_of_two_draws"} and set(h["R"]) == {"72_102", "72_132", "102_132", "OLS"}
    assert abs(h["Q-d"]["72_102"] - 0.32) < 1e-12 and abs(h["F"]["OLS"] - 0.1) < 1e-12
    assert abs(res["decomposition"]["H0-P7"]["b_Q_mc_halfdiff_of_two_draws"] - 0.02) < 1e-12


@test
def t_readings_require_all_named_controls_temp_copy():
    """Finding 9: the readings need C0 before/after, K, B0, S, S-m, Z, X-B, X-B-m, X-B-alpha, all with pass true; a temporary copy of the controls folder is used."""
    import json
    import shutil
    src = F / "work" / "B" / "controls"
    tmp = F / "work" / "B" / "tests" / "controls_copy_tmp"
    if tmp.exists():
        shutil.rmtree(tmp)
    tmp.mkdir(parents=True)
    try:
        for n in [k for k, _ in BS.REQUIRED_CONTROLS]:
            if (src / f"{n}.json").exists():
                shutil.copy2(src / f"{n}.json", tmp / f"{n}.json")
        D, P = _synth_DP()
        full = BS.compute_b1(D, P, BS.gather_controls(tmp), {})
        assert "H0" in full["readings"], full["readings"]                        # the real control records are all present with pass true
        (tmp / "XBm.json").unlink()
        (tmp / "C0_after_result.json").unlink()
        res = BS.compute_b1(D, P, BS.gather_controls(tmp), {})
        assert res["readings"] == {"all": "incomplete (C0 after, X-B-m)"}, res["readings"]
        # a record without a pass key does not count as present
        (tmp / "K.json").write_text(json.dumps({"x": 1}))
        res = BS.compute_b1(D, P, BS.gather_controls(tmp), {})
        assert res["readings"]["all"] == "incomplete (C0 after, K, X-B-m)", res["readings"]
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    assert (src / "XBm.json").exists() and (src / "C0_after_result.json").exists()   # the real controls were not touched


@test
def t_counts_copied_from_side_files():
    """Finding 10: clip counts per set and X-B partial-clipping counts per series are read as plain numbers."""
    import json
    import shutil
    tmp = F / "work" / "B" / "tests" / "counts_tmp" / "sub-0_TE72"
    if tmp.parent.exists():
        shutil.rmtree(tmp.parent)
    (tmp / "sets").mkdir(parents=True)
    try:
        (tmp / "sets" / "H1_R.clip.json").write_text(json.dumps(dict(name="H1|R", n_D=100, n_clip_low=3, n_clip_high=4, n_nonfinite=0)))
        (tmp / "extra.json").write_text(json.dumps(dict(counts={"P5": dict(shift=-0.7, n_D=100, n_exact=80, n_partial=12, n_unshifted=8)}, wall_s=1.0)))
        clip, part = BS.read_counts({"sub-0|TE72": tmp})
        assert clip == {"sub-0|TE72": {"H1|R": dict(n_D=100, n_clip_low=3, n_clip_high=4, n_nonfinite=0)}}, clip
        assert part == {"sub-0|TE72": {"P5": dict(n_D=100, n_exact=80, n_partial=12, n_unshifted=8, shift=-0.7)}}, part
    finally:
        shutil.rmtree(tmp.parent, ignore_errors=True)



def main():
    names = set(sys.argv[1:])
    fails = 0
    for fn in TESTS:
        if names and fn.__name__ not in names:
            continue
        t0 = time.time()
        try:
            fn()
            print(f"PASS {fn.__name__} ({time.time() - t0:.1f}s)", flush=True)
        except Exception:
            fails += 1
            print(f"FAIL {fn.__name__}", flush=True)
            traceback.print_exc()
    print(f"{len(TESTS) if not names else len(names)} tests, {fails} failed", flush=True)
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
