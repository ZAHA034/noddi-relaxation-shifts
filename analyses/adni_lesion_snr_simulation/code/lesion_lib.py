"""lesion_lib — ADNI-like scheme, generator, lesion scenarios, Eq. 4 algebra, ROI statistics and the reading rule (../PLAN.md).

Adapted from analyses/66_bias_comparison/code/bias_lib.py. Compartment signals come from the AMICO 2.1.1 synthesis classes through
`SchemeProto`, a subclass of the repository's `synth.Proto` (read-only) whose constructor takes the scheme as arrays instead of
a protocol file name; every signal method (E_ic, E_ec, _avg) is inherited unchanged. Check C0 (check_generator.py) shows that
the subclass reproduces `synth.Proto("P2b")` exactly when given the P2b arrays.
"""
from __future__ import annotations

import math
import pathlib
import sys

import numpy as np

REPO_STAGE1 = pathlib.Path("<repo>/decomp/stage1")   # read-only
if str(REPO_STAGE1) not in sys.path:
    sys.path.insert(0, str(REPO_STAGE1))

SEED = 20261202
TE = 71.0                                   # ms, ADNI protocol echo time
NU_LEVELS = (0.46, 0.60)
ODIS = (0.10, 0.20, 0.30)
FDIRS = (0, 3)                              # indices into config.FIBRE_DIRS
F_ISO = 0.08
T2_IN, T2_EN, T2_ISO = 82.5, 52.0, 1000.0   # ms, control (NAWM) values; TR infinite
DPAR0, DISO0 = 1.7, 3.0                     # µm²/ms (fitter fixed values = NAWM true values)
CORE = -1.43                                # ADNI lesion-core minus NAWM logit NDI (from the brief)
ALL_LES = -1.12                             # ADNI all-lesion minus NAWM logit NDI (context only)
FISO_ADNI = 0.86                            # ADNI lesion minus NAWM logit FISO contrast (from the brief)
N_B0 = 7                                    # assumption (see PLAN.md 2.3)
SHELLS = ((500.0, 6), (1000.0, 48), (2000.0, 60))

TYPES = [(nu, odi, fd) for nu in NU_LEVELS for odi in ODIS for fd in FDIRS]   # 12, nu-major
GROUPS = ("A", "L0", "L1", "L2", "L3", "L3b", "L4", "L5", "L4b", "L5b", "L6")
NF_EXTRA = ("EQ",)                          # noise-free only (check C2)
PRIMARY_RULE = ("L2", "L3", "L4", "L5")     # family of the reading rule
CELLS = ("nu0.46", "nu0.6", "pooled")


def expit(x):
    return 1.0 / (1.0 + np.exp(-x))


def logit(p):
    return np.log(p / (1 - p))


# ---- scheme ---------------------------------------------------------------------------------------
def adni_scheme():
    """(bvals[121], bvecs[121,3]): 7 b0, then 6 @ 500, 48 @ 1000, 60 @ 2000 s/mm². Directions per shell from the
    repository's deterministic antipodally symmetric electrostatic construction (config.repulsion_dirs)."""
    import config as C  # noqa
    bvals, bvecs = [np.zeros(N_B0)], [np.zeros((N_B0, 3))]
    for b, n in SHELLS:
        bvals.append(np.full(n, b))
        bvecs.append(C.repulsion_dirs(n))
    return np.concatenate(bvals), np.vstack(bvecs)


def min_axis_angle_deg(d):
    """Smallest angle between two axes of a direction set (antipodes identified)."""
    c = np.abs(d @ d.T)
    np.fill_diagonal(c, 0.0)
    return float(np.degrees(np.arccos(np.clip(c.max(), -1, 1))))


# ---- scenarios ------------------------------------------------------------------------------------
def w(t2, te=TE):
    return math.exp(-te / t2)


def tissue_weight(p, te=TE):
    return p["nu"] * w(p["t2in"], te) + (1 - p["nu"]) * w(p["t2en"], te)


def eq4_logit(p, te=TE):
    """Eq. 4 per voxel (no free water, TR infinite, equal rho): logit nu + TE (R2,en - R2,in)."""
    return float(logit(p["nu"]) + te * (1 / p["t2en"] - 1 / p["t2in"]))


def nu_app(p, te=TE):
    """Eq. 3: intra-neurite share of the tissue (non-isotropic) signal."""
    a = p["nu"] * w(p["t2in"], te)
    return a / (a + (1 - p["nu"]) * w(p["t2en"], te))


def fiso_app(p, te=TE):
    a = p["f"] * w(T2_ISO, te)
    return a / (a + (1 - p["f"]) * tissue_weight(p, te))


def params(key, nu0):
    """True tissue parameters of group `key` at NAWM nu level nu0."""
    A = dict(nu=nu0, f=F_ISO, t2in=T2_IN, t2en=T2_EN, dpar=DPAR0)
    if key in ("A", "L0"):
        return A
    if key == "EQ":                                   # equal compartment T2 (nu_app = nu): pipeline check C2
        return {**A, "t2en": T2_IN}
    if key == "L1":
        return {**A, "t2in": T2_IN * 1.02, "t2en": T2_EN * 2.1}
    L2 = {**A, "t2in": T2_IN * 0.77, "t2en": T2_EN * 3.4}
    if key == "L2":
        return L2
    if key == "L3":
        return {**L2, "f": 0.17}
    if key == "L3b":                                  # f so that the apparent logit FISO contrast = +0.86
        lf = float(logit(F_ISO)) + FISO_ADNI + math.log(tissue_weight(L2) / tissue_weight(A))
        return {**L2, "f": float(expit(lf))}
    if key == "L4":
        return {**L2, "dpar": 1.53}
    if key == "L5":
        return {**L2, "dpar": 1.87}
    if key == "L4b":
        return {**L2, "dpar": 1.36}
    if key == "L5b":
        return {**L2, "dpar": 2.04}
    if key == "L6":                                   # positive control: nu lowered so that Eq. 4 total = CORE
        shift = CORE - (eq4_logit(L2) - eq4_logit(A))
        return {**L2, "nu": float(expit(logit(nu0) + shift))}
    raise KeyError(key)


def ref_b0(nu0):
    """b0 of the NAWM control voxel of level nu0 at TE 71 (does not depend on ODI or direction): the SNR reference."""
    p = params("A", nu0)
    return (1 - p["f"]) * tissue_weight(p) + p["f"] * w(T2_ISO)


# ---- generator ------------------------------------------------------------------------------------
def _scheme_proto_class():
    import synth  # noqa  (read-only repository module)
    from amico.scheme import Scheme
    from amico.synthesis import NODDIExtraCellular, NODDIIntraCellular, NODDIIsotropic

    class SchemeProto(synth.Proto):
        """synth.Proto with the scheme given as arrays; __init__ body copied from synth.Proto.__init__ (only the
        source of bvals/bvecs differs); signal methods inherited."""

        def __init__(self, name, bvals, bvecs):
            self.name = name
            self.bvals, self.bvecs = np.asarray(bvals, float), np.asarray(bvecs, float)
            nrm = np.linalg.norm(self.bvecs, axis=1)
            self.b0 = self.bvals <= 0
            self.zero = (self.bvals > 0) & (nrm < 1e-6)
            self.schemes = []
            for e in ((1.0, 0, 0), (0, 1.0, 0), (0, 0, 1.0)) if self.zero.any() else ((1.0, 0, 0),):
                g = self.bvecs.copy()
                g[self.zero | self.b0] = e
                g = g / np.linalg.norm(g, axis=1, keepdims=True)
                sch = Scheme(np.c_[g, self.bvals], b0_thr=0)
                ic, ec, iso = NODDIIntraCellular(sch), NODDIExtraCellular(sch), NODDIIsotropic(sch)
                P = ic.protocol_hr
                args = (P["grad_dirs"], np.squeeze(P["gradient_strength"]), np.squeeze(P["delta"]), np.squeeze(P["smalldel"]))
                self.schemes.append((ic, ec, iso, args))
            self._ic = {}

    return SchemeProto


class Library:
    """Compartment signals (exact, no spline) for the needed parameter combinations on a given scheme."""

    def __init__(self, name, bvals, bvecs):
        import config as C  # noqa
        self.C = C
        self.pr = _scheme_proto_class()(name, bvals, bvecs)
        self.name = name
        self.bvals, self.bvecs = self.pr.bvals, self.pr.bvecs
        self._ec, self._iso = {}, None

    def e_ic(self, dpar, odi, fd):
        return np.asarray(self.pr.E_ic(dpar, self.C.odi_to_kappa(odi), fd), float)

    def e_ec(self, dpar, nu, odi, fd):
        k = (dpar, nu, odi, fd)
        if k not in self._ec:   # tortuosity with the TRUE nu ("T-in" rule of the earlier simulations)
            self._ec[k] = np.asarray(self.pr.E_ec(dpar, dpar * (1 - nu), self.C.odi_to_kappa(odi), fd), float)
        return self._ec[k]

    def e_iso(self):
        if self._iso is None:
            self._iso = np.asarray(self.pr.E_iso(), float)   # d_iso = config.DISO = 3.0
        return self._iso


def signals(lib: Library, key: str) -> np.ndarray:
    """Noise-free absolute signals of group `key` for the 12 voxel types, shape (12, nS)."""
    out = []
    for nu0, odi, fd in TYPES:
        p = params(key, nu0)
        nu, f = p["nu"], p["f"]
        s = (1 - f) * (nu * w(p["t2in"]) * lib.e_ic(p["dpar"], odi, fd)
                       + (1 - nu) * w(p["t2en"]) * lib.e_ec(p["dpar"], nu, odi, fd)) + f * w(T2_ISO) * lib.e_iso()
        out.append(s)
    return np.array(out)


def make_data(S, n, snr, z, noise):
    """S (12, nS) -> voxel data (12 n, nS) float32, type-major, scaled so that NAWM b0 = 1000 in each nu level.
    noise: 'none' | 'rician' (single channel) | 'gauss' (real channel only; the fitter sets negatives to 0).
    sigma = ref_b0(nu level) / snr, the same sigma for lesion and NAWM voxels of a level."""
    ref = np.array([ref_b0(t[0]) for t in TYPES])
    Sr = np.repeat(S, n, axis=0)
    refr = np.repeat(ref, n)[:, None]
    if noise == "none":
        d = Sr
    else:
        sig = refr / snr
        if noise == "rician":
            d = np.sqrt((Sr + z[0] * sig) ** 2 + (z[1] * sig) ** 2)
        elif noise == "gauss":
            d = Sr + z[0] * sig
        else:
            raise ValueError(noise)
    return (d * 1000.0 / refr).astype(np.float32)


# ---- ROI statistics -------------------------------------------------------------------------------
def cell_idx(cell):
    if cell == "pooled":
        return list(range(len(TYPES)))
    nu = float(cell[2:])
    return [i for i, t in enumerate(TYPES) if abs(t[0] - nu) < 1e-12]


def roi_contrast(XA, XB, cell, paired, logit_scale=True):
    """XA, XB: (12, n) per-voxel fitted values of NAWM (A) and lesion (B). ROI value = mean over the cell's types (equal
    weights) of the mean over n voxels; estimate = logit(m_B) - logit(m_A) (or m_B - m_A). MCSE by the delta method:
    paired (common random numbers, same voxel index) or independent."""
    ix = cell_idx(cell)
    A, B = np.asarray(XA, float)[ix], np.asarray(XB, float)[ix]
    T, n = A.shape
    mA, mB = A.mean(), B.mean()
    if logit_scale and not (0 < mA < 1 and 0 < mB < 1):   # ROI mean on the boundary (e.g. fitted FWF = 0): logit undefined
        return dict(est=None, mcse=None, mA=float(mA), mB=float(mB), n_per_type=int(n), boundary=True)
    if logit_scale:
        est = float(logit(mB) - logit(mA))
        gA, gB = 1 / (mA * (1 - mA)), 1 / (mB * (1 - mB))
    else:
        est = float(mB - mA)
        gA = gB = 1.0
    if n == 1:
        return dict(est=est, mcse=0.0, mA=float(mA), mB=float(mB), n_per_type=1)
    if paired:
        var = (gB * B - gA * A).var(axis=1, ddof=1).sum() / n / T ** 2
    else:
        var = (gB ** 2 * B.var(axis=1, ddof=1) + gA ** 2 * A.var(axis=1, ddof=1)).sum() / n / T ** 2
    return dict(est=est, mcse=float(math.sqrt(var)), mA=float(mA), mB=float(mB), n_per_type=int(n))


def roi_diff_of_contrasts(XA1, XB1, XA2, XB2, cell):
    """(logit contrast in arm 1) - (logit contrast in arm 2) with voxel-paired noise across arms; delta-method MCSE."""
    ix = cell_idx(cell)
    arrs = [np.asarray(x, float)[ix] for x in (XA1, XB1, XA2, XB2)]
    m = [a.mean() for a in arrs]
    g = [1 / (mi * (1 - mi)) for mi in m]
    est = float((logit(m[1]) - logit(m[0])) - (logit(m[3]) - logit(m[2])))
    u = g[1] * arrs[1] - g[0] * arrs[0] - (g[3] * arrs[3] - g[2] * arrs[2])
    T, n = arrs[0].shape
    return dict(est=est, mcse=float(math.sqrt(u.var(axis=1, ddof=1).sum() / n / T ** 2)))


# ---- reading rule (PLAN.md section 7) ---------------------------------------------------------------
def reading_rule(cells, core=CORE, k=2.0):
    """cells: iterable of dict(scenario, cell, dlogit, mcse). A cell 'reaches' the core value when
    dlogit <= core + k * mcse. Returns ('A' if any cell reaches else 'B', list of reaching cells)."""
    hits = [c for c in cells if c["dlogit"] <= core + k * c["mcse"]]
    return ("A" if hits else "B"), hits
