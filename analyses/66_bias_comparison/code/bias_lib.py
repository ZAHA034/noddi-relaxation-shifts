"""bias_lib — generator, scenarios, algebra and statistics for the bias comparison (see ../PLAN.md).
Adapted from analyses/63_design_simulation_fitter_output/code/common.py (Library, voxel_signals); repository code is used read-only for the
AMICO synthesis classes (synth.Proto) and the protocol files.
"""
from __future__ import annotations

import math
import pathlib
import sys

import numpy as np

REPO = pathlib.Path("<repo>")
for p in (REPO / "decomp" / "stage1",):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

SEED = 20261129
# control values (PLAN.md section 2)
NU_LEVELS = (0.46, 0.60)
ODIS = (0.10, 0.20, 0.30)
FDIRS = (0, 3)
F_ISO = 0.08
T2_IN, T2_EN, T2_ISO = 82.5, 52.0, 1000.0
T1_ISO = 4300.0
T1_GM = 1100.0
RATIOS = (1 / 1.3, 1.0, 1.3)           # T1,in / T1,en
TRS = (3600.0, 10215.0)
DPAR0, DISO0 = 1.7, 3.0
LEN_T2, LEN_T1 = 1.0984, 1.0441
TES = (70.0, 100.0)
INF = float("inf")

TYPES = [(nu, odi, fd) for nu in NU_LEVELS for odi in ODIS for fd in FDIRS]   # 12, nu-major


def expit(x):
    return 1.0 / (1.0 + np.exp(-x))


def logit(p):
    return np.log(p / (1 - p))


def base(**kw):
    d = dict(t2in=T2_IN, t2en=T2_EN, t1in=None, t1en=None, rho_en=1.0, dpar=DPAR0, diso=DISO0, TR=INF)
    d.update(kw)
    return d


def t1_pair(ratio, gm=T1_GM):
    return gm * math.sqrt(ratio), gm / math.sqrt(ratio)


def weights(p, te):
    """(w_in, w_en, w_iso) of Eq. (2) for scenario parameters p at echo time te."""
    inf = math.isinf(p["TR"])

    def f(t1):
        return 1.0 if inf else 1.0 - math.exp(-p["TR"] / t1)
    w_in = f(p["t1in"]) * math.exp(-te / p["t2in"])
    w_en = p["rho_en"] * f(p["t1en"]) * math.exp(-te / p["t2en"])
    w_iso = f(T1_ISO) * math.exp(-te / T2_ISO)
    return w_in, w_en, w_iso


def ref_b0(te, TR):
    """b0 signal of the control reference voxel (nu 0.6, f 0.08, control T2/T1 with ratio 1, rho 1) — the SNR denominator."""
    p = base(TR=TR, t1in=T1_GM, t1en=T1_GM)
    w_in, w_en, w_iso = weights(p, te)
    return (1 - F_ISO) * (0.6 * w_in + 0.4 * w_en) + F_ISO * w_iso


# ---- algebra (Eqs. 2-4, no free water) -------------------------------------------------------
def nu_app(nu, p, te):
    w_in, w_en, _ = weights(p, te)
    return nu * w_in / (nu * w_in + (1 - nu) * w_en)


def logit_eq4(nu, p, te):
    """Eq. (4) written from the parameters (independent of weights())."""
    r2 = 1 / p["t2en"] - 1 / p["t2in"]
    t1 = 0.0
    if not math.isinf(p["TR"]):
        t1 = math.log((1 - math.exp(-p["TR"] / p["t1in"])) / (1 - math.exp(-p["TR"] / p["t1en"])))
    return logit(nu) + te * r2 + t1 - math.log(p["rho_en"])


def eq5(pA, pB):
    """Eq. (5) per ms of TE: group B minus A difference in (R2,en - R2,in)."""
    dr = lambda p: 1 / p["t2en"] - 1 / p["t2in"]
    return dr(pB) - dr(pA)


class Library:
    """Compartment signals of P2b computed directly (no spline) for the needed parameter combinations."""

    def __init__(self, name="P2b"):
        import config as C  # noqa
        import synth  # noqa
        self.C = C
        self.pr = synth.Proto(name)
        self.name = name
        self.bvals, self.bvecs = self.pr.bvals, self.pr.bvecs
        self._ic, self._ec, self._iso = {}, {}, {}

    def e_ic(self, dpar, odi, fd):
        k = (dpar, odi, fd)
        if k not in self._ic:
            self._ic[k] = np.asarray(self.pr.E_ic(dpar, self.C.odi_to_kappa(odi), fd), float)
        return self._ic[k]

    def e_ec(self, dpar, nu, odi, fd):
        k = (dpar, nu, odi, fd)
        if k not in self._ec:
            self._ec[k] = np.asarray(self.pr.E_ec(dpar, dpar * (1 - nu), self.C.odi_to_kappa(odi), fd), float)
        return self._ec[k]

    def e_iso(self, diso):
        if diso not in self._iso:
            self._iso[diso] = np.asarray(self.pr._avg(lambda ic, ec, iso, a: np.asarray(iso.get_signal(diso * 1e-3), float)), float)
        return self._iso[diso]


def signals(lib: Library, p: dict, te: float) -> np.ndarray:
    """Noise-free absolute signals of the 12 voxel types, shape (12, nS)."""
    w_in, w_en, w_iso = weights(p, te)
    out = []
    for nu, odi, fd in TYPES:
        s = (1 - F_ISO) * (nu * w_in * lib.e_ic(p["dpar"], odi, fd) + (1 - nu) * w_en * lib.e_ec(p["dpar"], nu, odi, fd)) \
            + F_ISO * w_iso * lib.e_iso(p["diso"])
        out.append(s)
    return np.array(out)


def make_data(S, te, TR, snr, n, z):
    """S (12, nS) -> voxel data (12*n, nS) float32, type-major; z = (z1, z2) standard-normal arrays (12*n, nS) or None for noise-free."""
    ref = ref_b0(te, TR)
    scale = 1000.0 / ref
    if math.isinf(snr):
        return (np.repeat(S, 1, axis=0) * scale).astype(np.float32)
    Sr = np.repeat(S, n, axis=0)
    sig = ref / snr
    d = np.sqrt((Sr + z[0] * sig) ** 2 + (z[1] * sig) ** 2)
    return (d * scale).astype(np.float32)


# ---- statistics -------------------------------------------------------------------------------
def level_idx(nu):
    return [i for i, t in enumerate(TYPES) if t[0] == nu]


def contrast(ndiA, ndiB, nu, paired=True, boot=200, rng=None):
    """ndiA, ndiB: (12, n) fitted NDI. Returns dNDI, MCSE, dlogit, MCSE(dlogit) over the 6 types of level nu."""
    ix = level_idx(nu)
    A, B = ndiA[ix], ndiB[ix]
    n = A.shape[1]
    d = B.mean() - A.mean()
    if n == 1:
        return dict(dndi=float(d), mcse=0.0, dlogit=float(logit(B.mean()) - logit(A.mean())), mcse_logit=0.0, n_per_type=1)
    if paired:
        var = (B - A).var(axis=1, ddof=1)
    else:
        var = B.var(axis=1, ddof=1) + A.var(axis=1, ddof=1)
    mcse = math.sqrt(var.sum() / n) / len(ix)
    dl = logit(B.mean()) - logit(A.mean())
    rng = rng or np.random.default_rng(SEED)
    bs = []
    for _ in range(boot):
        if paired:
            j = rng.integers(0, n, size=(len(ix), n))
            a = np.take_along_axis(A, j, 1).mean()
            b = np.take_along_axis(B, j, 1).mean()
        else:
            ja = rng.integers(0, n, size=(len(ix), n))
            jb = rng.integers(0, n, size=(len(ix), n))
            a = np.take_along_axis(A, ja, 1).mean()
            b = np.take_along_axis(B, jb, 1).mean()
        bs.append(logit(b) - logit(a))
    return dict(dndi=float(d), mcse=float(mcse), dlogit=float(dl), mcse_logit=float(np.std(bs, ddof=1)), n_per_type=int(n))
