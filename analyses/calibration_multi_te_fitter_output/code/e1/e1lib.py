"""E1r library (PLAN.md Section 4; AMENDMENTS.md E1-A1).

Pure numpy/scipy functions, the AMICO synthesis wrapper, the noise-floor adjustment of analysis 64 (imported read-only),
the joint multi-TE shell-mean model and its fit, ROI / slope helpers, R classification and the fixed reading words.
Run only with  unset VIRTUAL_ENV; PYTHONDONTWRITEBYTECODE=1 nice -n 10 <dmri_cov>/envs/reference/.venv/bin/python -I -B
Participant files are opened only through `logread`, which refuses while read_log.jsonl has no approval line.
"""
from __future__ import annotations

import datetime
import hashlib
import importlib.util
import json
import math
import os
import pathlib
import subprocess
import sys

for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_k, "2")
os.environ["CUDA_VISIBLE_DEVICES"] = ""
sys.dont_write_bytecode = True
import numpy as np  # noqa: E402
from scipy.optimize import least_squares  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
CAL = HERE.parents[1]
OUT = CAL / "out"
WORK = CAL / "work" / "e1"
READ_LOG = CAL / "read_log.jsonl"
JH = pathlib.Path("<workspace>")
W = JH / "data/external/wongkornchaovalit2025/MTE-dMRI"
M = JH / "data/remeasure/wong"
Q = JH / "<project-notes>/x15/rev_v17q"
P = JH / "analyses"
R = JH / "dmri_cov"
F = JH / "fsl"

SUBJECTS = ("sub-01", "sub-02", "sub-03")
TES = (62, 72, 82, 92, 102, 112, 122, 132)
SERIES = tuple(f"TE{t}" for t in TES)
ALL_SERIES = SERIES + ("TE62R2", "TE132R2")          # COMMON mask of analysis 62 (valid in all ten series)
DPAR_SI = 1.7e-9                                       # m^2/s, as decomp/stage1/synth.py
DISO_UM2MS = 3.0
B0_THR = 10.0
SHELL_SPLIT = 1350.0
SHELL_COUNTS = (4, 30, 30)
NU_GRID = np.round(np.arange(1, 100) * 0.01, 2)        # 0.01 ... 0.99
T2ISO = 1000.0
STARTS = ((80.0, 80.0), (85.0, 55.0), (100.0, 45.0))
BOUND_TOL = 1e-4
CLIP = 1e-4
BAND = (0.80, 1.25)
SEED0 = 20261211
E1_0_TOL = 0.002                                       # AMENDMENTS E1-A3 item 1 (was 0.0005)
MIN_LABEL_VOX = 10
VARIANTS = {                                           # joint-fit variants (4.2, 4.3)
    "kb_L1": dict(adjust="kb_L1", t2iso_free=False, gains_free=False),   # primary
    "S_a": dict(adjust="raw", t2iso_free=False, gains_free=False),       # no adjustment on either side
    "S_b": dict(adjust="kb_L1", t2iso_free=False, gains_free=True),      # per-series gain free (TE62 gain 1)
    "S_c": dict(adjust="kb_L1", t2iso_free=True, gains_free=False),      # T2_iso free in [100, 3000]
}
OBS_KEY = {"kb_L1": "kb_L1_NDI", "raw": "raw_NDI"}


class SchemeError(RuntimeError):
    pass


# ── read-only modules ─────────────────────────────────────────────────────────
_MODS: dict = {}


def load(name, path):
    if name not in _MODS:
        spec = importlib.util.spec_from_file_location(name, str(path))
        mod = importlib.util.module_from_spec(spec)
        sys.modules[name] = mod
        spec.loader.exec_module(mod)
        _MODS[name] = mod
    return _MODS[name]


def cfg():
    return load("e1_stage1_config", R / "decomp/stage1/config.py")


def nfcorr():
    return load("e1_nf_nfcorr", P / "64_noise_floor_correction/code/nfcorr.py")


def mtelib():
    return load("e1_mte_lib", P / "62_single_registration_multi_te/mte_lib.py")


def roimod():
    p = str(R / "decomp/remeasure")
    if p not in sys.path:
        sys.path.insert(0, p)
    return load("e1_roi", R / "decomp/remeasure/roi.py")


MODULE_PATHS = {"roi.py": R / "decomp/remeasure/roi.py", "rconfig.py": R / "decomp/remeasure/rconfig.py",
                "mte_lib.py": P / "62_single_registration_multi_te/mte_lib.py", "config.py": R / "decomp/stage1/config.py",
                "nfcorr.py": P / "64_noise_floor_correction/code/nfcorr.py", "uv.lock": R / "envs/reference/uv.lock"}


# ── hashing and the read log ───────────────────────────────────────────────────
def sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 22), b""):
            h.update(blk)
    return h.hexdigest()


def utc_now() -> str:
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


def approval_present() -> bool:
    if not READ_LOG.exists():
        return False
    with open(READ_LOG, encoding="utf-8") as fh:
        first = fh.readline().strip()
    return bool(first) and ("approv" in first.lower() or "승인" in first)


def logread(path, why: str) -> pathlib.Path:
    """Append {"utc", "path", "sha256", "why"} to read_log.jsonl before the file is read (PLAN Section 5)."""
    if not approval_present():
        raise PermissionError("read_log.jsonl has no approval line: participant data may not be read")
    p = pathlib.Path(path)
    line = json.dumps(dict(utc=utc_now(), path=str(p), sha256=sha256(p), why="E1: " + why), ensure_ascii=False) + "\n"
    import fcntl
    with open(READ_LOG, "a", encoding="utf-8") as fh:
        fcntl.flock(fh, fcntl.LOCK_EX)
        try:
            fh.write(line)
            fh.flush()
        finally:
            fcntl.flock(fh, fcntl.LOCK_UN)
    return p


# ── scheme, shells, adjustment ──────────────────────────────────────────────────
def shells(bvals):
    b = np.asarray(bvals, float).ravel()
    idx = (b <= B0_THR, (b > B0_THR) & (b < SHELL_SPLIT), b >= SHELL_SPLIT)
    cnt = tuple(int(i.sum()) for i in idx)
    if cnt != SHELL_COUNTS:
        raise SchemeError(f"shell counts {cnt} != {SHELL_COUNTS}")
    return idx


def shell_means(data, idx):
    """data (..., nS) -> (..., 3) float64 means over b0 / 700 / 2000."""
    return np.stack([np.asarray(data)[..., i].astype(np.float64).mean(-1) for i in idx], -1)


def adjust(data, sigma, method):
    """Negatives set to 0 (E1-A1 item 4); 'kb_L1' = analysis 64 primary (Koay-Basser, L = 1, sigma = sigma_E2); 'raw' = none.
    Applied volume by volume (elementwise, so identical to a whole-array call) to bound memory."""
    d = np.maximum(np.asarray(data, np.float32), 0)
    if method == "raw":
        return d
    if method != "kb_L1":
        raise ValueError(method)
    out = np.empty_like(d, dtype=np.float32)
    nf = nfcorr()
    for k in range(d.shape[-1]):
        out[..., k] = nf.correct(d[..., k], float(sigma), "kb", 1)
    return out


def norm_bvecs(bvecs):
    g = np.asarray(bvecs, float)
    if g.shape[0] == 3 and g.shape[1] != 3:
        g = g.T
    g = g.copy()
    nr = np.linalg.norm(g, axis=1)
    g[nr > 0] /= nr[nr > 0, None]
    return g


# ── AMICO synthesis (same classes and units as decomp/stage1/synth.py) ─────────────────────
class Synth:
    def __init__(self, bvals, bvecs):
        from amico.scheme import Scheme
        from amico.synthesis import NODDIExtraCellular, NODDIIntraCellular, NODDIIsotropic
        b = np.asarray(bvals, float).ravel().copy()
        g = norm_bvecs(bvecs)
        self.idx = shells(b)
        self.b0 = b <= B0_THR
        b[self.b0] = 0.0
        if np.any(np.linalg.norm(g[~self.b0], axis=1) < 1e-6):
            raise SchemeError("a measurement with b > 10 has no direction")
        g[self.b0] = (1.0, 0.0, 0.0)
        sch = Scheme(np.c_[g, b], b0_thr=0)
        self.ic, self.ec, iso = NODDIIntraCellular(sch), NODDIExtraCellular(sch), NODDIIsotropic(sch)
        pr = self.ic.protocol_hr
        self.args = (pr["grad_dirs"], np.squeeze(pr["gradient_strength"]), np.squeeze(pr["delta"]), np.squeeze(pr["smalldel"]))
        e = np.asarray(iso.get_signal(DISO_UM2MS * 1e-3), float).ravel()
        e[self.b0] = 1.0
        self.E_iso = e
        self.ebar_iso = self.shell(e)

    def shell(self, e):
        return shell_means(e, self.idx)

    def e_in(self, kappa, n):
        e = np.asarray(self.ic._synth_meas_watson_SH_cyl_neuman_PGSE(np.array([DPAR_SI, 0.0, kappa]), *self.args,
                                                                     np.asarray(n, float)), float).ravel()
        e[self.b0] = 1.0
        return e

    def e_en(self, nu, kappa, n):
        e = np.asarray(self.ec._synth_meas_watson_hindered_diffusion_PGSE(np.array([DPAR_SI, DPAR_SI * (1.0 - nu), kappa]),
                                                                          *self.args, np.asarray(n, float)), float).ravel()
        e[self.b0] = 1.0
        return e

    def voxel(self, kappa, n):
        """-> (e_in (nS,), ebar_in (3,), ebar_en on NU_GRID (99, 3))."""
        ei = self.e_in(kappa, n)
        ee = np.stack([self.e_en(nu, kappa, n) for nu in NU_GRID])
        return ei, self.shell(ei), self.shell(ee)

    def signal(self, S0, nu, f, t2in, t2en, t2iso, TE, kappa, n, ei=None):
        """Directional signal (nS,) of the joint model's tissue at one TE (true-fraction tortuosity, d_perp = d_par (1 - nu))."""
        ei = self.e_in(kappa, n) if ei is None else ei
        ee = self.e_en(nu, kappa, n)
        return S0 * ((1 - f) * (nu * math.exp(-TE / t2in) * ei + (1 - nu) * math.exp(-TE / t2en) * ee)
                     + f * math.exp(-TE / t2iso) * self.E_iso)


def rician(S, sigma, n1, n2):
    return np.sqrt((S + sigma * n1) ** 2 + (sigma * n2) ** 2)


def odi_to_kappa(odi):
    return cfg().odi_to_kappa(float(odi))


# ── joint multi-TE shell-mean model ─────────────────────────────────────────────────
def en_at(nu, grid):
    """Linear interpolation of ebar_en on NU_GRID (end segments extended, E1-A1 item 6) -> (value (3,), d/dnu (3,))."""
    k = min(max(int(math.floor((nu - 0.01) * 100.0 + 1e-9)), 0), 97)
    d = grid[k + 1] - grid[k]
    t = (nu - NU_GRID[k]) * 100.0
    return grid[k] + t * d, d * 100.0


class Joint:
    """m[s, j] = G_s S0 [(1 - f)(nu A_in,s ebar_in,j + (1 - nu) A_en,s ebar_en,j(nu)) + f A_iso,s ebar_iso,j],
    A_k,s = exp(-TE_s / T2_k); residual m - y over the 24 values (unweighted, signal units)."""

    def __init__(self, TE, ebar_in, ebar_iso, en_grid, t2iso_free=False, gains_free=False):
        self.TE = np.asarray(TE, float).reshape(-1, 1)
        self.ns = len(self.TE)
        self.ei = np.asarray(ebar_in, float).reshape(1, 3)
        self.eiso = np.asarray(ebar_iso, float).reshape(1, 3)
        self.grid = np.asarray(en_grid, float)
        self.t2iso_free, self.gains_free = bool(t2iso_free), bool(gains_free)
        lb = [0.0, 0.001, 0.0, 20.0, 20.0]
        ub = [np.inf, 0.999, 0.999, 300.0, 300.0]
        if self.t2iso_free:
            lb.append(100.0)
            ub.append(3000.0)
        if self.gains_free:
            lb += [0.0] * (self.ns - 1)
            ub += [np.inf] * (self.ns - 1)
        self.lb, self.ub = np.array(lb), np.array(ub)
        self.npar = len(lb)
        self._key = None

    def _parts(self, p):
        key = p.tobytes()
        if key == self._key:
            return self._c
        S0, nu, f, ti, te = p[:5]
        k = 5
        t2iso = T2ISO
        if self.t2iso_free:
            t2iso = p[5]
            k = 6
        G = np.ones((self.ns, 1))
        if self.gains_free:
            G[1:, 0] = p[k:k + self.ns - 1]
        Ain, Aen, Aiso = np.exp(-self.TE / ti), np.exp(-self.TE / te), np.exp(-self.TE / t2iso)
        ee, dee = en_at(nu, self.grid)
        ee, dee = ee.reshape(1, 3), dee.reshape(1, 3)
        tin, ten, tiso = nu * Ain * self.ei, (1 - nu) * Aen * ee, Aiso * self.eiso
        base = (1 - f) * (tin + ten) + f * tiso
        self._c = (S0, nu, f, ti, te, t2iso, G, Ain, Aen, Aiso, ee, dee, tin, ten, tiso, base)
        self._key = key
        return self._c

    def model(self, p):
        c = self._parts(np.asarray(p, float))
        return c[6] * c[0] * c[15]

    def fun(self, p, y):
        return (self.model(p) - y).ravel()

    def jac(self, p, y):
        S0, nu, f, ti, te, t2iso, G, Ain, Aen, Aiso, ee, dee, tin, ten, tiso, base = self._parts(np.asarray(p, float))
        GS = G * S0
        cols = [G * base,
                GS * (1 - f) * (Ain * self.ei - Aen * ee + (1 - nu) * Aen * dee),
                GS * (tiso - (tin + ten)),
                GS * (1 - f) * tin * self.TE / ti ** 2,
                GS * (1 - f) * ten * self.TE / te ** 2]
        if self.t2iso_free:
            cols.append(GS * f * tiso * self.TE / t2iso ** 2)
        J = np.stack([c.ravel() for c in cols], 1)
        if self.gains_free:
            Jg = np.zeros((self.ns * 3, self.ns - 1))
            for s in range(1, self.ns):
                Jg[3 * s:3 * s + 3, s - 1] = S0 * base[s]
            J = np.concatenate([J, Jg], 1)
        return J

    def start(self, y, nu0, f0, ti0, te0):
        nu0 = float(np.clip(nu0, 0.001, 0.999))
        f0 = float(np.clip(f0, 0.0, 0.999))
        TE0 = float(self.TE[0, 0])
        w = (1 - f0) * (nu0 * math.exp(-TE0 / ti0) + (1 - nu0) * math.exp(-TE0 / te0)) + f0 * math.exp(-TE0 / T2ISO)
        S0 = y[0, 0] / w if (y[0, 0] > 0 and w > 0) else 1.0
        x0 = [S0, nu0, f0, ti0, te0]
        if self.t2iso_free:
            x0.append(T2ISO)
        if self.gains_free:
            x = np.array(x0 + [1.0] * (self.ns - 1))
            b = self.model(x)
            g = [y[s, 0] / b[s, 0] if (y[s, 0] > 0 and b[s, 0] > 0) else 1.0 for s in range(1, self.ns)]
            x0 += g
        return np.array(x0, float)

    def at_bound(self, x, x0):
        out = False
        for i in range(self.npar):
            lo, hi = self.lb[i], self.ub[i]
            if np.isfinite(hi):
                tol = BOUND_TOL * (hi - lo)
                out |= bool(x[i] - lo <= tol or hi - x[i] <= tol)
            else:
                out |= bool(x[i] - lo <= BOUND_TOL * x0[i])
        return out


def fit_joint(model: Joint, y, nu0, f0, starts=STARTS):
    """least_squares trf over the starts; the lowest cost is kept (E1-A1 item 7). None if no start gives a finite result."""
    y = np.asarray(y, float).reshape(model.ns, 3)
    best = None
    for ti0, te0 in starts:
        x0 = model.start(y, nu0, f0, ti0, te0)
        try:
            r = least_squares(model.fun, x0, jac=model.jac, bounds=(model.lb, model.ub), method="trf", x_scale="jac", args=(y,))
        except (ValueError, np.linalg.LinAlgError, FloatingPointError):
            continue
        if np.all(np.isfinite(r.x)) and np.isfinite(r.cost) and (best is None or r.cost < best[1]):
            best = (r.x.copy(), float(r.cost), int(r.status), x0)
    if best is None:
        return None
    x, cost, status, x0 = best
    return dict(x=x, cost=cost, status=status, at_bound=model.at_bound(x, x0))


def fit_block(Y, EIN, EEN, eiso, nu0, f0, TE, variant: dict):
    """Y (n, 8, 3); EIN (n, 3); EEN (n, 99, 3). -> params (n, 6) [S0, nu, f, T2in, T2en, T2iso] (NaN on failure),
    cost, status, at_bound (bool), success (bool), gains (n, 8)."""
    n = len(Y)
    par = np.full((n, 6), np.nan)
    gains = np.full((n, len(TE)), np.nan)
    cost = np.full(n, np.nan)
    status = np.full(n, -9, np.int16)
    atb = np.zeros(n, bool)
    ok = np.zeros(n, bool)
    for v in range(n):
        m = Joint(TE, EIN[v], eiso, EEN[v], variant["t2iso_free"], variant["gains_free"])
        r = fit_joint(m, Y[v], nu0[v], f0[v])
        if r is None:
            continue
        x = r["x"]
        par[v, :5] = x[:5]
        par[v, 5] = x[5] if variant["t2iso_free"] else T2ISO
        gains[v] = 1.0
        if variant["gains_free"]:
            gains[v, 1:] = x[-(len(TE) - 1):]
        cost[v], status[v], atb[v], ok[v] = r["cost"], r["status"], r["at_bound"], True
    return dict(par=par, gains=gains, cost=cost, status=status, at_bound=atb, success=ok)


def xi_of(par):
    return 1.0 / par[..., 4] - 1.0 / par[..., 3]


def nu_pred(nu, xi, TE):
    """Eq. (3) with equal T1 and proton density: apparent NDI = nu e^{TE xi} / (nu e^{TE xi} + 1 - nu)."""
    z = np.log(nu / (1 - nu)) + TE * xi
    return 1.0 / (1.0 + np.exp(-z))


def pred_nu_maps(par, TEs=TES):
    """Predicted-slope step (4.2): nu_pred at each TE from the joint-fit nu and xi = 1/T2_en - 1/T2_in -> (n, len(TEs))."""
    par = np.asarray(par, float)
    xi = xi_of(par)
    return np.stack([nu_pred(par[:, 1], xi, TE) for TE in TEs], 1)


# ── ROI values, slopes, R ───────────────────────────────────────────────────────────
def logit_clip(v):
    n = np.clip(v, CLIP, 1 - CLIP)
    return np.log(n / (1 - n))


def unit_table(maps, lab, mask, label_units, unit_order):
    ML = mtelib()
    cnt, means = ML.label_stats(maps, lab, mask)
    return ML.unit_table(cnt, means, label_units, unit_order, MIN_LABEL_VOX)


def ols_slope(v):
    return float(np.polyfit(np.array(TES, float) - 97.0, np.asarray(v, float), 1)[0])


def obs_x(row):
    """65's rule (judge_tong.unit_coords): the unit needs finite NDI, FWF and ODI; x = logit NDI clipped 1e-4."""
    v = [row.get(k) for k in ("NDI", "FWF", "ODI")]
    if any(a is None or not math.isfinite(a) for a in v):
        return float("nan")
    return float(logit_clip(np.array([v[0]], float))[0])


def pred_x(row, key="NDI"):
    a = row.get(key)
    if a is None or not math.isfinite(a):
        return float("nan")
    return float(logit_clip(np.array([a], float))[0])


def unit_slopes(tables, units, xfun):
    """tables {series: unit_table}; -> {unit: slope} (NaN unless all 8 TEs give a finite x)."""
    out = {}
    for u in units:
        v = [xfun(tables[s][u]) for s in SERIES]
        out[u] = ols_slope(v) if np.all(np.isfinite(v)) else float("nan")
    return out


def slopes_obs_pred(obs_maps, pred_maps, lab, mask, lu, uo):
    """obs_maps {series: {NDI, FWF, ODI arrays}}, pred_maps {series: nu_pred array}, same voxels -> ({unit: b_obs}, {unit: b_pred})."""
    ot = {s: unit_table({m: obs_maps[s][m] for m in ("NDI", "FWF", "ODI")}, lab, mask, lu, uo) for s in SERIES}
    pt = {s: unit_table({"NDI": pred_maps[s]}, lab, mask, lu, uo) for s in SERIES}
    return unit_slopes(ot, uo, obs_x), unit_slopes(pt, uo, pred_x)


def ratio(obs: dict, pred: dict):
    """R = sum obs / sum pred over keys finite on both sides (units missing on either side dropped from both)."""
    keys = [k for k in obs if k in pred and math.isfinite(obs[k]) and math.isfinite(pred[k])]
    so, sp = sum(obs[k] for k in keys), sum(pred[k] for k in keys)
    return (so / sp if sp != 0 else float("nan")), keys


def pearson(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return float(np.corrcoef(a, b)[0, 1]) if len(a) > 2 else float("nan")


def origin_slope(obs, pred):
    o, p = np.asarray(obs, float), np.asarray(pred, float)
    return float((o * p).sum() / (p * p).sum())


def classify_R(Rv):
    if Rv is None or not math.isfinite(Rv):
        return "undefined"
    if Rv < 0:
        return "opposite"
    if Rv < BAND[0]:
        return "below"
    if Rv <= BAND[1]:
        return "within"
    return "above"


QUALIFIERS = ("same signals, not an independent measurement; joint model with mono-exponential compartments, no exchange, "
              "orientation dispersion and direction from the TE 62 ms fit, isotropic T2 1000 ms and one receive scaling across "
              "series; noise-floor adjustment of S6.1; three participants; under full agreement of the joint model R is expected "
              "near the fitter ratio of E2, about 0.9 for diffuse changes in the synthetic check, not 1 (S-d gives the ratio with "
              "the fitter included)")


def reading_E1(Rv):
    """Fixed words of PLAN 4.5 (R printed to three decimals)."""
    c = classify_R(Rv)
    head = (f"Within each participant, the TE slope of logit NDI from single-TE fits was {Rv:.3f} times the slope that the "
            "compartmental relaxation-rate difference of a joint fit of the same eight TEs predicts")
    if c == "within":
        s = head + ", within the 0.80–1.25 convention."
    elif c == "above":
        s = head + (f"; the single-TE slope was steeper, so d/TE computed from single-TE fits overstated the joint-fit "
                    f"relaxation-rate difference by a factor {Rv:.3f}.")
    elif c == "below":
        s = head + (f"; the single-TE slope was shallower, so d/TE computed from single-TE fits understated the joint-fit "
                    f"relaxation-rate difference by a factor {1 / Rv:.3f}.")
    elif c == "opposite":
        s = head + "; opposite in sign to the joint-fit relaxation-rate difference."
    else:
        s = "R is undefined."
    return dict(category=c, sentence=s, qualifiers=QUALIFIERS)


def reading_not_run(names):
    return (f"A reduced joint multi-TE fit did not pass control {', '.join(names)} (Supplementary Section S2.7), "
            "so the within-person comparison is not reported.")


# ── AMICO fit (the paper's fitter) and FSL ───────────────────────────────────────────
def amico_fit(study, subj, dwi, mask, affine, bvals, bvecs, nthreads=2, regenerate=True):
    """AMICO 2.1.1 NODDI, dPar 1.7e-3, dIso 3.0e-3 mm^2/s, b0_thr 10, BLAS 1, unit-normalized b-vectors (as fit_f2.py / 64).
    -> dict NDI, ODI, FWF (float32 maps) and DIR (X, Y, Z, 3)."""
    import nibabel as nib
    import amico
    study = pathlib.Path(study)
    sd = study / subj
    sd.mkdir(parents=True, exist_ok=True)
    nib.save(nib.Nifti1Image(np.asarray(dwi, np.float32), affine), str(sd / "DWI.nii.gz"))
    nib.save(nib.Nifti1Image(np.asarray(mask).astype(np.uint8), affine), str(sd / "mask.nii.gz"))
    g = norm_bvecs(bvecs)
    np.savetxt(sd / "DWI.scheme", np.c_[g, np.asarray(bvals, float).ravel()], fmt="%.6f", header="VERSION: BVECTOR", comments="")
    amico.setup()
    ae = amico.Evaluation(str(study), subj)
    ae.set_config("nthreads", int(nthreads))
    ae.set_config("BLAS_nthreads", 1)
    ae.load_data(dwi_filename="DWI.nii.gz", scheme_filename="DWI.scheme", mask_filename="mask.nii.gz", b0_thr=10)
    ae.set_model("NODDI")
    ae.model.set(dPar=1.7e-3, dIso=3.0e-3)
    ae.generate_kernels(regenerate=regenerate)
    ae.load_kernels()
    ae.fit()
    names = list(ae.model.maps_name)
    out = {nm: np.array(ae.RESULTS["MAPs"][..., names.index(nm)], np.float32) for nm in ("NDI", "ODI", "FWF")}
    out["DIR"] = np.array(ae.RESULTS["DIRs"], np.float32)
    (sd / "DWI.nii.gz").unlink()
    return out


def fsl_env():
    return dict(os.environ, FSLDIR=str(F), FSLOUTPUTTYPE="NIFTI_GZ", OMP_NUM_THREADS="1", CUDA_VISIBLE_DEVICES="",
                PATH=f"{F / 'bin'}:{os.environ.get('PATH', '')}")


def run(argv):
    r = subprocess.run([str(a) for a in argv], env=fsl_env(), capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(f"{argv[0]}: {r.stderr[-800:]}")


def flirt_apply(src, ref, mat, out):
    run([F / "bin/flirt", "-in", src, "-ref", ref, "-applyxfm", "-init", mat, "-interp", "trilinear", "-out", out])


STD = F / "data/standard/FMRIB58_FA_1mm.nii.gz"


def warp_std(src, warp, out):
    run([F / "bin/applywarp", "-i", src, "-r", STD, "-w", warp, "-o", out, "--interp=trilinear"])
