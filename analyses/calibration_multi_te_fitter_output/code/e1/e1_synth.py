"""E1-S, E1-0 and E1-m (PLAN 4.6; AMENDMENTS E1-A1 items 9, 11; E1-A2) for one participant's noise setting.

run_setting(bvals, bvecs, sigmas, s0_wm, p_index, study) -> dict with cells, criteria and pass flags.
Fault injection for the phase-1 tests only goes through the keyword arguments (adjust_method, shell_perm, fitter);
the defaults are the plan's pipeline.
"""
from __future__ import annotations

import math
import sys
import time

import pathlib

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import e1lib as L  # noqa: E402

NREP = 50
T2_PAIRS = ((82.5, 52.0), (75.0, 60.0), (90.0, 50.0))
CELLS_S = [(nu, odi, f, t2) for nu in (0.45, 0.60, 0.75) for odi in (0.10, 0.25) for f in (0.02, 0.10) for t2 in T2_PAIRS]
CELLS_0 = [(nu, odi, f, (70.0, 70.0)) for nu in (0.45, 0.60, 0.75) for odi in (0.10, 0.25) for f in (0.02, 0.10)]


def make_signals(sy: L.Synth, cells, s0_wm, sigmas, rng):
    """Noisy magnitudes (ncell, NREP, 8, nS): TE62 scheme for all eight series, S0 such that the noise-free TE62 b0 = s0_wm,
    Rician (one channel) with sigma of each series; draws in the order of E1-A1 item 11."""
    FD = L.cfg().FIBRE_DIRS
    nS = len(sy.E_iso)
    Z = rng.standard_normal((len(cells), NREP, len(L.TES), 2, nS))
    out = np.empty((len(cells), NREP, len(L.TES), nS))
    for c, (nu, odi, f, (ti, te)) in enumerate(cells):
        kap = L.odi_to_kappa(odi)
        w62 = (1 - f) * (nu * math.exp(-62.0 / ti) + (1 - nu) * math.exp(-62.0 / te)) + f * math.exp(-62.0 / L.T2ISO)
        S0 = s0_wm / w62
        for d in range(len(FD)):
            reps = [r for r in range(NREP) if r % len(FD) == d]
            ei = sy.e_in(kap, FD[d])
            for s, TE in enumerate(L.TES):
                S = sy.signal(S0, nu, f, ti, te, L.T2ISO, TE, kap, FD[d], ei=ei)
                out[c, reps, s] = L.rician(S[None, :], sigmas[s], Z[c, reps, s, 0], Z[c, reps, s, 1])
    return out


def te62_fit(sy, bvals, bvecs, X62, study, subj, regenerate=True):
    """Single-TE AMICO fit (the paper's fitter) of the unadjusted TE62 signals -> NDI, ODI, FWF, DIR per voxel."""
    n, nS = X62.shape
    r = L.amico_fit(study, subj, X62.reshape(n, 1, 1, nS).astype(np.float32), np.ones((n, 1, 1), bool), np.eye(4), bvals, bvecs,
                     regenerate=regenerate)
    return {k: (r[k].reshape(n, 3) if k == "DIR" else r[k].reshape(n).astype(float)) for k in r}


def model_means(sy, odi, dirs):
    n = len(odi)
    EIN, EEN = np.full((n, 3), np.nan), np.full((n, len(L.NU_GRID), 3), np.nan)
    good = np.zeros(n, bool)
    for v in range(n):
        if not (np.isfinite(odi[v]) and 0 < odi[v] < 1 and np.linalg.norm(dirs[v]) > 0):
            continue
        _, EIN[v], EEN[v] = sy.voxel(L.odi_to_kappa(odi[v]), dirs[v] / np.linalg.norm(dirs[v]))
        good[v] = True
    return EIN, EEN, good


def shells_adjusted(sy, X, sigmas, method):
    """X (n, 8, nS) -> (n, 8, 3) shell means after the adjustment of each series with its sigma."""
    return np.stack([L.shell_means(L.adjust(X[:, s, :], sigmas[s], method), sy.idx) for s in range(X.shape[1])], 1)


def summarize(res, cells, ok_model):
    nc = len(cells)
    xi_true = np.repeat([1.0 / te - 1.0 / ti for (_, _, _, (ti, te)) in cells], NREP)
    xi_hat = L.xi_of(res["par"])
    succ = res["success"] & ok_model
    xi_hat = np.where(succ, xi_hat, np.nan)
    atb = res["at_bound"] & succ
    out = {}
    for c, (nu, odi, f, (ti, te)) in enumerate(cells):
        sl = slice(c * NREP, (c + 1) * NREP)
        xh = xi_hat[sl]
        out[f"nu{nu:.2f}|odi{odi:.2f}|f{f:.2f}|t2_{ti:g}_{te:g}"] = dict(
            xi_true=float(xi_true[c * NREP]), xi_hat_mean=float(np.nanmean(xh)), xi_hat_sd=float(np.nanstd(xh, ddof=1)),
            n_at_bound=int(atb[sl].sum()), n_failed=int((~succ[sl]).sum()))
    ok = np.isfinite(xi_hat)
    cm = np.array([v["xi_hat_mean"] for v in out.values()])
    ct = np.array([v["xi_true"] for v in out.values()])
    return dict(cells=out, ratio=float(xi_hat[ok].sum() / xi_true[ok].sum()),
                pearson=float(np.corrcoef(cm, ct)[0, 1]) if np.ptp(ct) > 0 else float("nan"),
                mean_xi_hat=float(xi_hat[ok].mean()), n_fits=int(len(xi_hat)), n_failed=int((~succ).sum()),
                n_at_bound=int(atb.sum()), share_at_bound=float((atb.sum() + (~succ).sum()) / len(xi_hat)))


LU_CELLS = [f"cell{c:02d}" for c in range(len(CELLS_S))]


def r_check(bvals, bvecs, X, sigmas, fitS, study, pred_fn):
    """New E1-m (AMENDMENTS E1-A3 item 3): R on synthetic units (one unit per E1-S cell, its replicates the voxels).
    Observed = the paper's single-TE AMICO fit of the kb_L1-adjusted signals at each TE; predicted = pred_fn(par) (the real
    predicted-slope step by default); unit tables, slopes and R by the functions of the real summary. Mutation: T2_in and
    T2_en exchanged in the predicted-slope step only."""
    n = len(X)
    lab = np.repeat(np.arange(1, len(CELLS_S) + 1), NREP)
    mask = fitS["success"].copy()
    obs = {}
    for si, s in enumerate(L.SERIES):
        A = L.adjust(X[:, si, :], sigmas[si], "kb_L1")
        r = L.amico_fit(study, f"obs_{s}", A.reshape(n, 1, 1, -1), np.ones((n, 1, 1), bool), np.eye(4), bvals, bvecs, regenerate=False)
        obs[s] = {m: r[m].reshape(n).astype(float) for m in ("NDI", "FWF", "ODI")}

    def R_of(par):
        Pm = np.nan_to_num(pred_fn(par), nan=0.0)
        so, sp = L.slopes_obs_pred(obs, {s: Pm[:, i] for i, s in enumerate(L.SERIES)}, lab, mask, LU_CELLS, LU_CELLS)
        return L.ratio(so, sp)[0]
    par = fitS["par"]
    pm = par.copy()
    pm[:, [3, 4]] = par[:, [4, 3]]
    return dict(R_clean=R_of(par), R_mutated=R_of(pm), n_voxels=int(mask.sum()))


def run_setting(bvals, bvecs, sigmas, s0_wm, p_index, study, adjust_method="kb_L1", shell_perm=(0, 1, 2),
                fitter=None, do=("S", "0", "m"), draw0=0, pred_fn=None):
    """One participant's noise setting. sigmas: sigma_E2 of TE62 ... TE132 (8 values). draw0: draw index of the E1-0 seed."""
    t0 = time.time()
    fitter = L.fit_block if fitter is None else fitter
    pred_fn = L.pred_nu_maps if pred_fn is None else pred_fn
    sy = L.Synth(bvals, bvecs)
    sigmas = np.asarray(sigmas, float)
    var = L.VARIANTS["kb_L1"]
    out = dict(timing_s={})
    jobs = []
    if "S" in do or "m" in do:
        jobs.append(("S", CELLS_S, 2, 0))
    if "0" in do:
        jobs.append(("0", CELLS_0, 3, draw0))
    for name, cells, e, dr in jobs:
        rng = np.random.default_rng([L.SEED0, e, p_index, 0, 0, dr])
        t1 = time.time()
        Mg = make_signals(sy, cells, s0_wm, sigmas, rng)
        n = len(cells) * NREP
        X = Mg.reshape(n, len(L.TES), -1)
        t2 = time.time()
        fit62 = te62_fit(sy, bvals, bvecs, X[:, 0, :], study, f"te62_{name}", regenerate=(name == jobs[0][0]))
        t3 = time.time()
        EIN, EEN, okm = model_means(sy, fit62["ODI"], fit62["DIR"])
        t4 = time.time()
        Y = shells_adjusted(sy, X, sigmas, adjust_method)[..., list(shell_perm)]
        Yf = np.where(okm[:, None, None], Y, np.nan)
        nu0, f0 = np.nan_to_num(fit62["NDI"], nan=0.5), np.nan_to_num(fit62["FWF"], nan=0.0)
        sel = np.where(okm)[0]
        r = fitter(Yf[sel], EIN[sel], EEN[sel], sy.ebar_iso, nu0[sel], f0[sel], L.TES, var)
        fit = dict(par=np.full((n, 6), np.nan), success=np.zeros(n, bool), at_bound=np.zeros(n, bool))
        for k in fit:
            fit[k][sel] = r[k]
        fit["success"] &= okm
        t5 = time.time()
        if name == "S":
            if "S" in do:
                out["S"] = summarize(fit, cells, okm)
            if "m" in do:
                out["m"] = r_check(bvals, bvecs, X, sigmas, fit, study, pred_fn)
            out["timing_s"].update(S_signals=t2 - t1, S_te62_amico=t3 - t2, S_model_means=t4 - t3, S_joint=t5 - t4,
                                   m_r_check=time.time() - t5, n_S=n)
        else:
            out["0"] = summarize(fit, cells, okm)
            out["timing_s"].update(Z_signals=t2 - t1, Z_te62_amico=t3 - t2, Z_model_means=t4 - t3, Z_joint=t5 - t4, n_0=n)
    crit = {}
    if "S" in out:
        s = out["S"]
        crit["E1-S"] = dict(i_ratio=s["ratio"], ii_pearson=s["pearson"], iii_share_at_bound=s["share_at_bound"],
                            i_pass=bool(0.90 <= s["ratio"] <= 1.11), ii_pass=bool(s["pearson"] >= 0.90),
                            iii_pass=bool(s["share_at_bound"] <= 0.05))
        crit["E1-S"]["pass"] = bool(crit["E1-S"]["i_pass"] and crit["E1-S"]["ii_pass"] and crit["E1-S"]["iii_pass"])
    if "0" in out:
        z = out["0"]
        crit["E1-0"] = dict(mean_xi_hat=z["mean_xi_hat"], tol=L.E1_0_TOL, pass_=bool(abs(z["mean_xi_hat"]) <= L.E1_0_TOL))
    if "m" in out:
        m = out["m"]
        crit["E1-m"] = dict(R_clean=m["R_clean"], R_mutated=m["R_mutated"],
                            pass_=bool(m["R_clean"] > 0 and m["R_mutated"] < 0))
    out["criteria"] = crit
    out["timing_s"]["total"] = time.time() - t0
    return out
