"""Analysis A (PLAN_A.md, sha256 dcb55e7f...): pure functions. No participant file is opened here.

Gong et al. (2020) two-step multi-echo estimation (PLAN_A 3.7), signal construction for planted compartmental T2 (3.3),
seeds (7), outcome summaries (3.8), inversion (3.9), consequences and reading code (3.10, 3.11).
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import pathlib

import numpy as np

PLAN_SHA256 = "dcb55e7f9e2f21d2d32782015e9598f13f5ba0dc1f5122269054cd2ccdccb005"
LESION_PRED_SHA_PREFIX = "f45eddaf"
SEED_ROOT = 20261215

TES = (68, 78, 88, 98, 108, 118, 132)
BASE_TE = 72.0
T2IN_GRID = (70.0, 82.5, 95.0)
T2EN_GRID = (40.0, 46.0, 52.0, 60.0)
GRID12 = [(i, e) for i in T2IN_GRID for e in T2EN_GRID]
DESC_POINT = (90.0, 60.0)
TRUTHS13 = GRID12 + [DESC_POINT]
CENTER = (82.5, 52.0)
T2ISO = 1000.0
DPAR, DISO = 1.7, 3.0        # µm²/ms

NDI_LO, NDI_HI = 0.001, 0.999
T2_MAX = 1000.0
WIN_LO, WIN_HI = 28.0, 200.0
FA_WM = 0.4
FA_LOW = 0.2
NU_LO, NU_HI = 0.01, 0.99
DEFICIT_PF, DEFICIT_P = 1.124, 1.135
RHO_R, RHO_QD = 0.6693, 0.7169     # E2 P6|TE72|R and |Q-d (PLAN_A 3.10)
SNR_G = 50.0

CONVS = ("T72", "T0", "Tapp")

# arm: scheme, noise (None | 'snr50' | 'snr100' | 'sigmaE2'), noise seed index a, NLS seed index a, draws, conventions
ARMS = {
    "G-50": dict(scheme="G", noise="snr50", a_noise=1, a_nls=1, draws=2, convs=("T72", "T0"), role="primary"),
    "G-N": dict(scheme="G", noise=None, a_noise=None, a_nls=5, draws=1, convs=("T72", "T0", "Tapp"), role="secondary"),
    "G-100": dict(scheme="G", noise="snr100", a_noise=2, a_nls=2, draws=1, convs=("T72",), role="secondary"),
    "W-N": dict(scheme="W", noise=None, a_noise=None, a_nls=6, draws=1, convs=("T72",), role="secondary"),
    "W-Q": dict(scheme="W", noise="sigmaE2", a_noise=4, a_nls=4, draws=1, convs=("T72",), role="secondary"),
}
A_NOISE_CONFIRM, A_NLS_CONFIRM = 11, 11
A_NOISE_ANCHOR, A_NLS_ANCHOR = 12, 12
A_NLS_X, A_NLS_XM, A_NLS_Z = 8, 9, 10


# ── seeds (PLAN_A 7) ─────────────────────────────────────────────────────────────
def noise_seed(p: int, te: int, a: int, d: int) -> list[int]:
    return [SEED_ROOT, 1, int(p), int(te), int(a), int(d)]


def nls_seed(p: int, a: int, d: int) -> list[int]:
    return [SEED_ROOT, 2, int(p), int(a), int(d)]


def nls_start(p: int, a: int, d: int, n: int) -> np.ndarray:
    """One start per voxel (C order of V′), uniform within the bounds f0 in [0, 1], Δ in [-0.03, 0.03]."""
    u = np.random.default_rng(nls_seed(p, a, d)).random((n, 2))
    return np.c_[u[:, 0], -0.03 + 0.06 * u[:, 1]]


def rician(sig: np.ndarray, sigma: float, p: int, te: int, a: int, d: int) -> np.ndarray:
    rng = np.random.default_rng(noise_seed(p, te, a, d))
    n1 = rng.standard_normal(sig.shape) * sigma
    n2 = rng.standard_normal(sig.shape) * sigma
    return np.hypot(sig + n1, n2)


# ── helpers ─────────────────────────────────────────────────────────────────────
def expit(x):
    return 1.0 / (1.0 + np.exp(-np.asarray(x, float)))


def logit(p):
    p = np.asarray(p, float)
    return np.log(p / (1.0 - p))


def dr2_star(t2in: float, t2en: float) -> float:
    return 1.0 / t2en - 1.0 / t2in


def atten(te: float, t2in: float, t2en: float) -> tuple[float, float, float]:
    d = te - BASE_TE
    return math.exp(-d / t2in), math.exp(-d / t2en), math.exp(-d / T2ISO)


def sha256_file(p) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def scheme_g(bvec_w: np.ndarray, bval_w: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Scheme G (PLAN_A 3.2): 3 b0, then 30 directions each at b 1000, 2000, 3000. b 1000 and b 3000 take the participant's
    30 b = 700 directions (in file order); b 2000 takes its 30 b = 2000 directions."""
    bval_w = np.asarray(bval_w, float)
    d700 = np.asarray(bvec_w, float)[np.abs(bval_w - 700) < 50]
    d2000 = np.asarray(bvec_w, float)[np.abs(bval_w - 2000) < 50]
    assert d700.shape == (30, 3) and d2000.shape == (30, 3), (d700.shape, d2000.shape)
    n = lambda d: d / np.linalg.norm(d, axis=1, keepdims=True)  # noqa: E731
    d700, d2000 = n(d700), n(d2000)
    bv = np.r_[np.zeros(3), np.full(30, 1000.0), np.full(30, 2000.0), np.full(30, 3000.0)]
    gv = np.r_[np.zeros((3, 3)), d700, d2000, d700]
    return bv, gv


# ── signal construction (PLAN_A 3.3) ───────────────────────────────────────────
def en_for(comp, nu_eff, kappa, dirs, dpar: float = DPAR) -> np.ndarray:
    """e_en per voxel with d⊥ = dpar·(1 − nu_eff_v) on comp's scheme (AMICO's own synthesis)."""
    out = np.empty((len(nu_eff), len(comp.bvals)))
    for i in range(len(nu_eff)):
        out[i] = comp.e_en(float(nu_eff[i]), float(kappa[i]), dirs[i], dpar)
    return out


def en_state(conv: str, te: float, nu, t2in: float, t2en: float):
    """Fraction that sets d⊥ in convention conv (None = the stored T72 setting)."""
    d = dr2_star(t2in, t2en)
    if conv == "T72":
        return None
    if conv == "T0":
        return expit(logit(nu) - BASE_TE * d)
    if conv == "Tapp":
        return expit(logit(nu) + (te - BASE_TE) * d)
    raise ValueError(conv)


def compose(S0, f, nu, E_in, E_en, e_iso, a_in, a_en, a_iso) -> np.ndarray:
    """S0[(1 − f)(ν a_in e_in + (1 − ν) a_en e_en) + f a_iso e_iso]."""
    nu, f, S0 = nu[:, None], f[:, None], S0[:, None]
    return S0 * ((1 - f) * (nu * a_in * E_in + (1 - nu) * a_en * E_en) + f * a_iso * e_iso[None, :])


def tissue_b0(S0, f, nu, a_in, a_en):
    return S0 * (1 - f) * (nu * a_in + (1 - nu) * a_en)


def sigma_g(base: dict, snr: float = SNR_G) -> float:
    """Median over V′ of the noise-free tissue-only b0 at TE 98 for truth (82.5, 52) under T72, divided by the SNR (3.4)."""
    a_in, a_en, _ = atten(98.0, *CENTER)
    return float(np.median(tissue_b0(base["S0"], base["f"], base["nu"], a_in, a_en)) / snr)


# ── Gong et al. estimation (PLAN_A 3.7) ─────────────────────────────────────────
def ndi_model(f0, delta, tes):
    """Gong Eq. [6]: NDI(TE) = f0 e^{TE Δ} / (f0 e^{TE Δ} + 1 − f0). f0, delta: (n,), tes: (K,) → (K, n)."""
    z = np.exp(np.asarray(tes, float)[:, None] * delta[None, :])
    return f0[None, :] * z / (f0[None, :] * z + 1.0 - f0[None, :])


def nls_scipy(ndi: np.ndarray, tes, x0: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Reference implementation. ndi (K, n). Returns x (n, 2) = (f0, Δ) and status (n,)."""
    from scipy.optimize import least_squares
    tes = np.asarray(tes, float)
    n = ndi.shape[1]
    x = np.full((n, 2), np.nan)
    st = np.zeros(n, int)
    for v in range(n):
        y = ndi[:, v]

        def fun(p, y=y):
            z = np.exp(tes * p[1])
            return p[0] * z / (p[0] * z + 1.0 - p[0]) - y
        try:
            r = least_squares(fun, x0[v], bounds=([0.0, -0.03], [1.0, 0.03]), method="trf", xtol=1e-10, ftol=1e-10, gtol=1e-10,
                              max_nfev=1000)
            x[v], st[v] = r.x, r.status
        except Exception:                                   # noqa: BLE001  (non-finite input: status -1)
            st[v] = -1
    return x, st


def nls_vec(ndi: np.ndarray, tes, x0: np.ndarray, max_iter: int = 400) -> tuple[np.ndarray, np.ndarray]:
    """Vectorized Levenberg-Marquardt with box projection on p = (f0, Δ/0.03). Same model, bounds and start as nls_scipy.
    Only used if control NLS-eq passes. Returns x (n, 2) and status (1 converged, 0 not)."""
    T = np.asarray(tes, float)[:, None]
    y = np.asarray(ndi, float)
    n = y.shape[1]
    SC = 0.03
    p = np.c_[x0[:, 0], x0[:, 1] / SC]
    lo, hi = np.array([0.0, -1.0]), np.array([1.0, 1.0])

    def resid(p):
        z = np.exp(T * (SC * p[:, 1])[None, :])
        f = p[:, 0][None, :]
        den = f * z + 1.0 - f
        return f * z / den - y, z, den

    r, z, den = resid(p)
    cost = 0.5 * np.sum(r * r, axis=0)
    lam = np.full(n, 1e-3)
    act = np.ones(n, bool)
    conv = np.zeros(n, bool)
    for _ in range(max_iter):
        if not act.any():
            break
        ia = np.flatnonzero(act)
        pa, ra, za, dena = p[ia], r[:, ia], z[:, ia], den[:, ia]
        f = pa[:, 0][None, :]
        j0 = za / dena ** 2
        j1 = SC * f * (1 - f) * T * za / dena ** 2
        a00, a01, a11 = (j0 * j0).sum(0), (j0 * j1).sum(0), (j1 * j1).sum(0)
        g0, g1 = (j0 * ra).sum(0), (j1 * ra).sum(0)
        l = lam[ia]
        h00, h11 = a00 * (1 + l) + 1e-300, a11 * (1 + l) + 1e-300
        det = h00 * h11 - a01 * a01
        d0 = -(h11 * g0 - a01 * g1) / det
        d1 = -(-a01 * g0 + h00 * g1) / det
        pn = np.clip(pa + np.c_[d0, d1], lo, hi)
        rn, zn, denn = resid_sub(pn, T, SC, y[:, ia])
        cn = 0.5 * np.sum(rn * rn, axis=0)
        ok = np.isfinite(cn) & (cn < cost[ia])
        step = np.max(np.abs(pn - pa), axis=1)
        # accept
        iok = ia[ok]
        dcost = np.zeros(len(ia))
        dcost[ok] = cost[iok] - cn[ok]
        p[iok] = pn[ok]
        r[:, iok], z[:, iok], den[:, iok] = rn[:, ok], zn[:, ok], denn[:, ok]
        cost[iok] = cn[ok]
        lam[iok] = np.maximum(lam[iok] * 0.3, 1e-12)
        lam[ia[~ok]] = np.minimum(lam[ia[~ok]] * 10.0, 1e12)
        # converged: accepted tiny step, or rejected with huge damping (no descent possible)
        small = ok & ((step < 1e-13) | (dcost <= 1e-30 * (1 + cost[ia])))
        stuck = (~ok) & (lam[ia] >= 1e11)
        done = small | stuck
        conv[ia[done]] = True
        act[ia[done]] = False
    x = np.c_[p[:, 0], p[:, 1] * SC]
    return x, conv.astype(int)


def resid_sub(p, T, SC, y):
    z = np.exp(T * (SC * p[:, 1])[None, :])
    f = p[:, 0][None, :]
    den = f * z + 1.0 - f
    return f * z / den - y, z, den


def estimate(ndi: np.ndarray, fwf: np.ndarray, sb0: np.ndarray, tes, x0: np.ndarray, solver: str = "vec") -> dict:
    """PLAN_A 3.7 on arrays (K, n) of fitted NDI, FWF, mean b0 of the fitted set; x0 (n, 2) the seeded starts.
    Returns Δ̂, T2in_hat, T2en_hat, validity and reasons per voxel."""
    tes = np.asarray(tes, float)
    K, n = ndi.shape
    r_ndi = ~np.all(np.isfinite(ndi) & (ndi > NDI_LO) & (ndi < NDI_HI), axis=0)
    arg = sb0 * ndi * (1.0 - fwf)
    r_eq12 = ~np.all(np.isfinite(arg) & (arg > 0), axis=0)
    ok0 = ~(r_ndi | r_eq12)
    delta = np.full(n, np.nan)
    f0 = np.full(n, np.nan)
    status = np.zeros(n, int)
    idx = np.flatnonzero(ok0)
    if len(idx):
        fn = nls_vec if solver == "vec" else nls_scipy
        x, st = fn(ndi[:, idx], tes, x0[idx])
        f0[idx], delta[idx], status[idx] = x[:, 0], x[:, 1], st
    # T2in: OLS of ln(arg) on TE
    t2in = np.full(n, np.nan)
    if len(idx):
        yy = np.log(arg[:, idx])
        tc = tes - tes.mean()
        slope = (tc[:, None] * (yy - yy.mean(0, keepdims=True))).sum(0) / (tc ** 2).sum()
        with np.errstate(divide="ignore", invalid="ignore"):
            t2in[idx] = -1.0 / slope
    with np.errstate(divide="ignore", invalid="ignore"):
        t2en = 1.0 / (1.0 / t2in + delta)
    r_status = ok0 & (status <= 0)
    r_t2 = ok0 & ~(np.isfinite(t2in) & np.isfinite(t2en) & (t2in > 0) & (t2in <= T2_MAX) & (t2en > 0) & (t2en <= T2_MAX))
    valid = ok0 & ~r_status & ~r_t2
    # secondary: Δ by OLS of logit NDI on TE (Gong Eq. [8]); defined on voxels with NDI inside the window
    d_ols = np.full(n, np.nan)
    inw = ~r_ndi
    if inw.any():
        lg = logit(np.clip(ndi[:, inw], 1e-12, 1 - 1e-12))
        tc = tes - tes.mean()
        d_ols[inw] = (tc[:, None] * (lg - lg.mean(0, keepdims=True))).sum(0) / (tc ** 2).sum()
    return dict(delta=delta, f0=f0, t2in=t2in, t2en=t2en, status=status, valid=valid, delta_ols=d_ols,
                reasons=dict(ndi_window=int(r_ndi.sum()), eq12_arg=int(r_eq12.sum()), nls_status=int(r_status.sum()),
                             t2_range=int(r_t2.sum())))


def stat3(v: np.ndarray) -> dict:
    v = v[np.isfinite(v)]
    if not len(v):
        return dict(mean=float("nan"), median=float("nan"), sd=float("nan"), n=0)
    return dict(mean=float(v.mean()), median=float(np.median(v)), sd=float(v.std(ddof=1)) if len(v) > 1 else float("nan"), n=int(len(v)))


def summarize(est: dict, ndi: np.ndarray | None = None) -> dict:
    """Per-cell summaries of PLAN_A 3.8 (valid voxels of V′): mean, median, SD; mean within [28, 200]; counts."""
    val = est["valid"]
    n = len(val)
    out = dict(n_vprime=int(n), n_valid=int(val.sum()), n_invalid=int(n - val.sum()), reasons=est["reasons"])
    for k in ("delta", "t2in", "t2en"):
        out[k] = stat3(est[k][val])
    w_in = val & (est["t2in"] >= WIN_LO) & (est["t2in"] <= WIN_HI)
    w_en = val & (est["t2en"] >= WIN_LO) & (est["t2en"] <= WIN_HI)
    w_both = w_in & w_en
    out["window"] = dict(t2in_mean=float(est["t2in"][w_in].mean()) if w_in.any() else float("nan"), t2in_n=int(w_in.sum()),
                         t2en_mean=float(est["t2en"][w_en].mean()) if w_en.any() else float("nan"), t2en_n=int(w_en.sum()),
                         delta_mean=float(est["delta"][w_both].mean()) if w_both.any() else float("nan"), delta_n=int(w_both.sum()))
    out["delta_ols_logit"] = stat3(est["delta_ols"])
    if ndi is not None:
        out["ndi_mean_by_te"] = [float(np.mean(r)) for r in ndi]
    return out


# ── inversion (PLAN_A 3.9) ─────────────────────────────────────────────────────
def quad_design(x: np.ndarray) -> np.ndarray:
    a = (x[:, 0] - 82.5) / 12.5
    b = (x[:, 1] - 50.0) / 10.0
    return np.c_[np.ones_like(a), a, b, a * a, a * b, b * b]


def fit_surrogate(X: np.ndarray, Y: np.ndarray) -> dict:
    """X (12, 2) planted (T2in*, T2en*), Y (12, 2) summary outputs. Full quadratic per output, residual RMS (sqrt of the mean square
    over the 12 points) per output."""
    A = quad_design(X)
    coef, *_ = np.linalg.lstsq(A, Y, rcond=None)
    res = Y - A @ coef
    return dict(coef=coef, rms=np.sqrt(np.mean(res ** 2, axis=0)), resid=res)


def surrogate_eval(coef: np.ndarray, x: np.ndarray) -> np.ndarray:
    return (quad_design(np.atleast_2d(x)) @ coef)[0]


INV_LO, INV_HI = np.array([55.0, 30.0]), np.array([110.0, 75.0])
IN_LO, IN_HI = np.array([70.0, 40.0]), np.array([95.0, 60.0])


def solve_inverse(coef: np.ndarray, target) -> dict:
    from scipy.optimize import least_squares
    tg = np.asarray(target, float)
    r = least_squares(lambda x: surrogate_eval(coef, x) - tg, np.array(CENTER), bounds=(INV_LO, INV_HI))
    x = r.x
    err = surrogate_eval(coef, x) - tg
    reached = bool(np.all(np.abs(err) <= 0.5))
    inside = bool(np.all(x >= IN_LO) and np.all(x <= IN_HI))
    return dict(x=[float(x[0]), float(x[1])], err=[float(err[0]), float(err[1])], reached=reached, inside=inside,
                where="inside" if inside else "outside the grid (extrapolated)")


def invert_map(X: np.ndarray, Y: np.ndarray, mc_spread: float, targets=((82.5, 52.0), (82.0, 51.0), (83.0, 53.0))) -> dict:
    s = fit_surrogate(X, Y)
    rms = [float(v) for v in s["rms"]]
    thr = max(0.25, float(mc_spread))
    sols = {f"{t[0]},{t[1]}": solve_inverse(s["coef"], t) for t in targets}
    return dict(rms=rms, rms_threshold=thr, adequate=bool(max(rms) <= thr), solutions=sols, coef=s["coef"].tolist())


# ── consequences for reference B (PLAN_A 3.10) ────────────────────────────────
def load_lesion_constants(path: str) -> tuple[list, tuple]:
    """Parse L19_LESIONS and L20_LESION from lesion_pred.py after checking its sha256 starts with f45eddaf."""
    import ast
    p = pathlib.Path(path)
    sha = sha256_file(p)
    if not sha.startswith(LESION_PRED_SHA_PREFIX):
        raise RuntimeError(f"lesion_pred.py sha256 {sha} does not start with {LESION_PRED_SHA_PREFIX}")
    tree = ast.parse(p.read_text(encoding="utf-8"))
    vals = {}
    for node in tree.body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1 and getattr(node.targets[0], "id", "") in ("L19_LESIONS", "L20_LESION"):
            vals[node.targets[0].id] = ast.literal_eval(node.value)
    return [tuple(map(float, t)) for t in vals["L19_LESIONS"]], tuple(tuple(map(float, t)) for t in vals["L20_LESION"]), sha


def shift_b(t2in_l: float, t2en_l: float, x_in: float, x_en: float, te: float = 71.0) -> float:
    """s = TE·[(1/T2en,L − 1/T2in,L) − (1/x_en − 1/x_in)]."""
    return te * ((1.0 / t2en_l - 1.0 / t2in_l) - (1.0 / x_en - 1.0 / x_in))


def b_values(x_in: float, x_en: float, l19, l20_mean) -> dict:
    s = [shift_b(i, e, x_in, x_en) for i, e in l19]
    out = dict(s_j=s, B_near=max(s), B_far=min(s), L20_mean=shift_b(l20_mean[0], l20_mean[1], x_in, x_en))
    out["longer_en"] = _ends([shift_b(i, e, x_in, x_en * 1.0984) for i, e in l19])
    out["longer_both"] = _ends([shift_b(i, e, x_in * 1.0984, x_en * 1.0984) for i, e in l19])
    return out


def _ends(s):
    return dict(near=max(s), far=min(s))


def dr2_mult(m: float, t2: float) -> float:
    return 1.0 / (m * t2) - 1.0 / t2


def multiplier_shift(m_in: float, m_en: float, x_in: float, x_en: float, te: float = 71.0) -> float:
    return te * (dr2_mult(m_en, x_en) - dr2_mult(m_in, x_in))


def category(b_far: float) -> str:
    """Category against the hyperintensity deficits −1.124 and −1.135 (PLAN_A 3.10)."""
    if b_far <= -DEFICIT_P:
        return "reaches"
    if b_far > -DEFICIT_PF:
        return "beyond"
    return "between"


def consequences(x_in: float, x_en: float, l19, l20_mean, te: float = 71.0) -> dict:
    b = b_values(x_in, x_en, l19, l20_mean)
    far_idx = int(np.argmin(b["s_j"]))
    t2in_far = l19[far_idx][0]
    out = dict(b=b, category=category(b["B_far"]), far_lesion_index=far_idx + 1)
    out["multipliers"] = {"P5": multiplier_shift(1.02, 2.1, x_in, x_en), "P6": multiplier_shift(0.77, 3.4, x_in, x_en)}
    out["fitted_far_end"] = dict(abs_far_times_R=abs(b["B_far"]) * RHO_R, abs_far_times_Qd=abs(b["B_far"]) * RHO_QD, deficit=DEFICIT_PF,
                                 label="approximation: rho measured at the printed P6 size")
    out["eq6_intra_factor_far"] = math.exp(-te * (1.0 / t2in_far - 1.0 / x_in))
    return out


# ── reading code (PLAN_A 3.11); control RD ─────────────────────────────────────
def category_over_participants(cats: list[str]) -> str:
    return cats[0] if len(set(cats)) == 1 else "participant-dependent (" + ", ".join(cats) + ")"


def reading(conv: str, pooled: dict, per_p: list[dict], b: dict, flags: dict) -> str:
    """The fixed sentence of 3.11. pooled/per_p: solution dicts of invert_map target (82.5, 52); b: consequences of the pooled solution.
    flags: surrogate_adequate (bool), confirmed (bool)."""
    cats = [consequences_category(s) for s in per_p]
    cat = category_over_participants(cats) if all(s["reached"] for s in per_p) else None
    setting = {"T72": "the fitted fraction", "T0": "the relaxation-free fraction"}.get(conv, "the apparent fraction")
    xs = np.array([s["x"] for s in per_p])
    rng_in = f"{xs[:, 0].min():.1f}–{xs[:, 0].max():.1f}"
    rng_en = f"{xs[:, 1].min():.1f}–{xs[:, 1].max():.1f}"
    x = pooled["x"]
    flag_txt = []
    if not pooled["inside"]:
        flag_txt.append("outside the grid (extrapolated)")
    if not pooled["reached"] or not all(s["reached"] for s in per_p):
        flag_txt.append("not reached")
    if not flags.get("surrogate_adequate", True):
        flag_txt.append("surrogate inadequate")
    if not flags.get("confirmed", True):
        flag_txt.append("not confirmed")
    no_cat = ("not reached" in flag_txt) or ("not confirmed" in flag_txt)
    if no_cat:
        tail = "no category"
    else:
        c = cats[0] if len(set(cats)) == 1 else category_over_participants(cats)
        tail = {"reaches": "lie within it", "beyond": "lie beyond it", "between": "lie at its edge, within for one scanner and beyond for the other"}.get(
            c, f"the category was {c}")
    s = (f"Under AMICO fits of healthy young-adult voxel states with the extra-neurite diffusivity set from {setting}, Gong et al.'s estimation "
         f"at their scheme, TEs and SNR returned 82.5 and 52 ms for planted intra- and extra-neurite T2 of {x[0]:.1f} and {x[1]:.1f} ms "
         f"(participants {rng_in} and {rng_en} ms); reference B would then span {b['b']['B_near']:.3f} to {b['b']['B_far']:.3f}, and the "
         f"hyperintensity deficits (-1.124, -1.135) would {tail}")
    if flag_txt:
        s += " [" + "; ".join(flag_txt) + "]"
    return s + "."


def consequences_category(sol: dict) -> str:
    return sol.get("category", "")


# ── C0 manifest ─────────────────────────────────────────────────────────────────
def manifest(root: pathlib.Path) -> list:
    out = []
    for p in sorted(pathlib.Path(root).rglob("*")):
        if p.is_file():
            out.append([str(p.relative_to(root)), p.stat().st_size, sha256_file(p)])
    return out


def jdump(obj, path: pathlib.Path) -> None:
    def conv(o):
        if isinstance(o, np.floating):
            return float(o)
        if isinstance(o, np.integer):
            return int(o)
        if isinstance(o, np.bool_):
            return bool(o)
        if isinstance(o, np.ndarray):
            return o.tolist()
        raise TypeError(type(o))
    path = pathlib.Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + f".tmp{os.getpid()}")
    tmp.write_text(json.dumps(obj, indent=1, ensure_ascii=False, default=conv, allow_nan=True) + "\n", encoding="utf-8")
    tmp.replace(path)
