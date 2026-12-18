"""common — design · signal generation (numpy only; called from both the reference and the main environment).

The true subject-, site- and ROI-level configuration (fractions · relaxation · site terms · partial volume) uses the same values as the constants of design_sim.model,
but the generation code was written separately from design_sim.model.generate (so that the signal-model limit check is an independent comparison).
"""
from __future__ import annotations

import math
import pathlib
import sys

import numpy as np

REPO = pathlib.Path("<repo>")
sys.path.insert(0, str(REPO / "decomp"))
from design_sim import model as M  # noqa: E402  (reads constants only)

SEED = 20261128
N_ROI = M.N_ROI
LOGIT_NU = np.log(M.NU_R / (1 - M.NU_R))
# ── values newly set for this simulation (RULES.md section 3) ─────────────────────────
V_VOX = 8                       # voxels per ROI (read as N_eff, the number of independent voxels in the ROI mean)
ODI0 = 0.15                     # voxel ODI (fixed)
F_ISO0 = 0.05                   # free-water signal fraction of the tissue itself (shared by voxel · ROI)
T2_ISO = 1000.0
PV_MEAN, PV_SD_SITE, PV_SD_COMMON, PV_SD_SERIES = 0.03, 0.01, 0.02, 0.02    # partial-volume model (RULES.md 3.3)
NSER = 6                        # number of series (TE observations) drawn in advance per repetition — 0 first observation · 1..5 second observation (five ΔTE)
DTES = (10.0, 20.0, 30.0, 40.0, 60.0)
SCHEME_OF = {"OXF1PRI": "P2a", "OXF2PRI": "P2a", "OXF3TRI": "P2a", "NOT2ING-89": "P2b", "NOT2ING-98": "P2b",
             "NOT4GEP": "P2b", "OXF4GEP": "P2b", "NOT1ACH": "P2b"}      # design letter in stage 1 SCANNERS: S → P2a · V → P2b
SCEN_IDX = {s: i for i, s in enumerate(M.SCENARIOS)}


def expit(x):
    return 1.0 / (1.0 + np.exp(-x))


def gen_design(scen: str, v: float, rep: int, *, relax_on: bool = True, theta_on: bool = True) -> dict:
    """Subject · site · ROI configuration of one repetition — balanced design (20 per group at each site). Set by repetition · scenario · V only (independent of SNR)."""
    rng = np.random.default_rng(np.random.SeedSequence([SEED, 1, SCEN_IDX[scen], int(round(v * 100)), rep]))
    site, g = M.layout("bal")
    n, k = len(site), len(M.ACQ)
    th = M.theta_of(scen) if theta_on else 0.0
    asg = M.SCEN[scen][1]
    fin = M.LENGTHEN if asg in ("b", "i") and relax_on else 1.0
    fen = M.LENGTHEN if asg in ("b", "e") and relax_on else 1.0
    t2in = np.where(g == 1, M.T2_IN_C * fin, M.T2_IN_C)
    t2en = np.where(g == 1, M.T2_EN_C * fen, M.T2_EN_C)
    if v > 0:
        s = math.sqrt(math.log(1.0 + v * v))
        z1 = rng.standard_normal(n)
        z2 = M.CORR_V * z1 + math.sqrt(1 - M.CORR_V ** 2) * rng.standard_normal(n)
        t2in = t2in * np.exp(s * z1 - s * s / 2)
        t2en = t2en * np.exp(s * z2 - s * s / 2)
    b = M.SD_B * (math.sqrt(M.RHO_ROI) * rng.standard_normal((n, 1)) + math.sqrt(1 - M.RHO_ROI) * rng.standard_normal((n, N_ROI)))
    gam = np.array([M.VENDOR_MEAN[M.VENDOR[a]] for a in M.ACQ])[:, None] + M.SD_GAMMA * rng.standard_normal((k, N_ROI))
    lognu = LOGIT_NU[None, :] + th * g[:, None] + b + gam[site]
    sm = math.sqrt(math.log(1.0 + M.CV_M5 ** 2))
    m_in = (1 / t2in) * np.exp(sm * rng.standard_normal(n) - sm * sm / 2)
    m_en = (1 / t2en) * np.exp(sm * rng.standard_normal(n) - sm * sm / 2)
    pv_site = PV_SD_SITE * rng.standard_normal(k)
    pv_common = PV_SD_COMMON * rng.standard_normal((n, N_ROI))
    pv_ser = PV_SD_SERIES * rng.standard_normal((NSER, n, N_ROI))
    fdir = rng.integers(0, 8, size=(n, N_ROI, V_VOX))
    eps = rng.standard_normal((n, N_ROI))                      # measurement noise of the signal-model limit (only for the check in RULES.md section 6)
    dl = np.exp(M.SD_LOGDELTA * rng.standard_normal((k, N_ROI)))
    return dict(scen=scen, v=v, rep=rep, site=site, g=g, theta=th, t2in=t2in, t2en=t2en, r2in=1 / t2in, r2en=1 / t2en,
                m_in=m_in, m_en=m_en, lognu=lognu, pv_site=pv_site, pv_common=pv_common, pv_ser=pv_ser, fdir=fdir,
                eps=eps, dl=dl)


def pv_fraction(d: dict, ser: int, pv_on: bool = True) -> np.ndarray:
    """ROI-level free-water partial volume c of series ser (n × ROI) — negative values set to 0."""
    if not pv_on:
        return np.zeros_like(d["pv_common"])
    c = PV_MEAN + d["pv_site"][d["site"]][:, None] + d["pv_common"] + d["pv_ser"][ser]
    return np.clip(c, 0.0, 0.3)


def ref_s0(te: float) -> float:
    """b0 signal of reference white matter (ν 0.6, free water F_ISO0, central T2) — the denominator of the session SNR (RULES.md 3.2)."""
    a_in, a_en, a_is = (math.exp(-te / t) for t in (M.T2_IN_C, M.T2_EN_C, T2_ISO))
    return (1 - F_ISO0) * (0.6 * a_in + 0.4 * a_en) + F_ISO0 * a_is


class Library:
    """Compartment signal tables of one gradient scheme — E_ic (8 fiber directions), E_ec (8 fiber directions × d⊥ grid → cubic spline), E_iso. Uses stage 1 synth.Proto unchanged."""

    GRID = np.linspace(0.04, 1.55, 61)

    def __init__(self, name: str):
        stage1 = str(REPO / "decomp" / "stage1")
        if stage1 not in sys.path:
            sys.path.insert(0, stage1)
        import config as C  # noqa
        import synth  # noqa
        from scipy.interpolate import CubicSpline
        self.name = name
        pr = synth.Proto(name)
        self.bvals, self.bvecs = pr.bvals, pr.bvecs
        kp = C.odi_to_kappa(ODI0)
        self.E_ic = np.stack([pr.E_ic(1.7, kp, f) for f in range(8)])                    # (8, nS)
        self.E_iso = pr.E_iso()
        ec = np.empty((8, len(self.GRID), len(self.E_iso)))
        for f in range(8):
            for j, dp in enumerate(self.GRID):
                ec[f, j] = pr.E_ec(1.7, float(dp), kp, f)
        self.spl = [CubicSpline(self.GRID, ec[f], axis=0) for f in range(8)]
        self._pr, self._kp = pr, kp

    def e_ec(self, fdir: np.ndarray, dperp: np.ndarray) -> np.ndarray:
        out = np.empty(dperp.shape + (len(self.E_iso),))
        for f in range(8):
            m = fdir == f
            if m.any():
                out[m] = self.spl[f](dperp[m])
        return out

    def direct_ec(self, dperp: float, fd: int) -> np.ndarray:
        return self._pr.E_ec(1.7, dperp, self._kp, fd)


def voxel_signals(lib: Library, d: dict, idx: np.ndarray, te: np.ndarray, ser: int, snr: float, rng, pv_on: bool = True):
    """Voxel signals of subjects idx (with noise) — returns (len(idx) · ROI · V, nS) float32 · order is (subject, ROI, voxel). te is the per-subject TE (ms)."""
    nu = expit(d["lognu"][idx])[:, :, None]                       # (m, R, 1)
    a_in = np.exp(-te[:, None, None] * d["r2in"][idx][:, None, None])
    a_en = np.exp(-te[:, None, None] * d["r2en"][idx][:, None, None])
    a_is = np.exp(-te[:, None, None] / T2_ISO)
    c = pv_fraction(d, ser, pv_on)[idx][:, :, None]
    f = F_ISO0 + (1 - F_ISO0) * c
    fd = d["fdir"][idx]                                            # (m, R, V)
    eic = lib.E_ic[fd]                                             # (m, R, V, nS)
    eec = lib.e_ec(fd, np.broadcast_to(1.7 * (1 - nu), fd.shape))
    w_in, w_en = (nu * a_in)[..., None], ((1 - nu) * a_en)[..., None]
    f4, a4 = f[..., None], a_is[..., None]
    S = (1 - f4) * (w_in * eic + w_en * eec) + f4 * a4 * lib.E_iso
    # S is the absolute signal (E = 1 at b0) — noise on the absolute scale σ = ref_s0(TE)/SNR (definition of the session SNR, RULES.md 3.2)
    if math.isinf(snr):
        data = S
    else:
        sig = ref_s0_vec(te)[:, None, None, None] / snr
        data = np.sqrt((S + rng.normal(0, 1, S.shape) * sig) ** 2 + (rng.normal(0, 1, S.shape) * sig) ** 2)
    scale = 1000.0 / ref_s0_vec(te)[:, None, None, None]
    return (data * scale).reshape(-1, data.shape[-1]).astype(np.float32)


def ref_s0_vec(te: np.ndarray) -> np.ndarray:
    return np.array([ref_s0(float(t)) for t in te])
