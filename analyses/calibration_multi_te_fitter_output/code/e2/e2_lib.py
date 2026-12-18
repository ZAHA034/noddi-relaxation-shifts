"""E2 library (PLAN.md Section 3, fixed by PLAN.sha256 acc1709f...). Pure functions + I/O helpers.

Run only with the reference environment:
  unset VIRTUAL_ENV; PYTHONDONTWRITEBYTECODE=1 nice -n 10 <dmri_cov>/envs/reference/.venv/bin/python -I -B <script>
Repository modules are imported read-only by explicit path; nothing here writes outside calib_2026-12-11/.
"""
from __future__ import annotations

import datetime
import decimal
import fcntl
import hashlib
import importlib.util
import json
import math
import os
import pathlib
import subprocess
import sys

import numpy as np

sys.dont_write_bytecode = True

HERE = pathlib.Path(__file__).resolve().parent
CALIB = HERE.parents[1]
OUT = CALIB / "out"
WORK = CALIB / "work"
READ_LOG = CALIB / "read_log.jsonl"
PLAN_SHA256 = "acc1709f85255197c784be6ef43405c280036ecbbc77daf61e49adff5aae1b48"

HOME = pathlib.Path("<workspace>")
REPO = HOME / "dmri_cov"
W = HOME / "data" / "external" / "wongkornchaovalit2025" / "MTE-dMRI"
M = HOME / "data" / "remeasure" / "wong"
P = HOME / "data" / "public_repo_v40" / "analyses"
FSLDIR = HOME / "fsl"
TEMPLATE_NOEXT = FSLDIR / "data" / "standard" / "FMRIB58_FA_1mm"          # as cmds.applywarp (-r without extension)
SKELETON = FSLDIR / "data" / "standard" / "FMRIB58_FA-skeleton_1mm.nii.gz"
ATLAS = REPO / "prereg" / "artifacts" / "atlas" / "JHU-ICBM-labels-1mm.nii.gz"
ATLAS_XML = REPO / "prereg" / "artifacts" / "atlas" / "JHU-labels.xml"
UV_LOCK = REPO / "envs" / "reference" / "uv.lock"
MODULE_PATHS = {
    "roi.py": REPO / "decomp" / "remeasure" / "roi.py",
    "rconfig.py": REPO / "decomp" / "remeasure" / "rconfig.py",
    "mte_lib.py": P / "62_single_registration_multi_te" / "mte_lib.py",
    "config.py": REPO / "decomp" / "stage1" / "config.py",
    "synth.py": REPO / "decomp" / "stage1" / "synth.py",
}

SUBJECTS = ("sub-01", "sub-02", "sub-03")
TES = (72, 102, 132)
PRIMARY_TES = (72, 102)
NS = 64

# ── fitter settings (Section 2) ────────────────────────────────────────────────
DPAR = 1.7            # µm²/ms (AMICO dPar 1.7e-3 mm²/s)
DISO = 3.0
B0_THR = 10
AMICO_NTHREADS = 2
LOGIT_EPS = 1e-4

# ── grid (Section 3.3) ─────────────────────────────────────────────────────────
T2_IN, T2_EN = 82.5, 52.0
GRID = {  # key: (m_in, m_en, class)
    "P1": (1.0, 1.0984, "diffuse"),
    "P2": (1.0984, 1.0984, "diffuse"),
    "P3": (1.0984, 1.0, "diffuse"),
    "P4": (1.0, 70.0 / 52.0, "diffuse"),
    "P5": (1.02, 2.1, "lesion"),
    "P6": (0.77, 3.4, "lesion"),
    "P7": (1.0, 294.0 / 52.0, "deficit-matched"),
}
DIFFUSE = ("P1", "P2", "P3", "P4")
LESION = ("P5", "P6")
PRIMARY_P = DIFFUSE + LESION
ARMS = ("R", "N", "Q-d", "Q-30", "Q-15")
Q_LEVELS = {"Q-d": 0, "Q-30": 1, "Q-15": 2}     # seed index l (Section 8)
G_DPAR = 0.9 * DPAR                              # control G
I_SCALE = 1.5                                    # control I

# ── band and fixed thresholds (Sections 3.8, 3.9, 3.11) ───────────────────────
BAND_LO, BAND_HI = 0.80, 1.25
K_TOL = 0.0006
K_EXPECT = {"P5": -0.698, "P6": -1.221, "P7": -1.124}
TOL_B0 = 1e-6
TOL_Z = 1e-4
TOL_D2 = 0.10
TOL_D2_ANGLE = 1.0       # degrees; E2-A5 (PROVISIONAL, run sealed); was 0.04 under E2-A2 addendum
SEALED = CALIB / "sealed"  # E2-A5: every output after the stop controls
TOL_D2_ODI = 0.009       # E2-A2 addendum (1.5 × synthetic clean 0.00577, rounded up)
MIN_FREE_GB = 10.0
WK_ODI_MAX = 0.99         # E2-A4 1: mutation (iii) κ = tan(π·min(ODI, 0.99)/2) ≤ 63.66
THR_G = 0.04
TOL_I_DX, TOL_I_DFWF = 0.03, 0.01
THR_M2 = -0.50
ATTR_LO, ATTR_HI, ATTR_DIFF, ATTR_N = 0.90, 1.11, 0.05, 6
DROP_NAME, DROP_FAIL = 0.01, 0.05
DEFICIT_PF, DEFICIT_P = 1.124, 1.135
V_FACTOR = 1.22


def dR2(m: float, t2: float) -> float:
    return 1.0 / (m * t2) - 1.0 / t2


def grid_point(key: str) -> dict:
    m_in, m_en, cls = GRID[key]
    dri, dre = dR2(m_in, T2_IN), dR2(m_en, T2_EN)
    xi = dre - dri
    return dict(m_in=m_in, m_en=m_en, dR2_in=dri, dR2_en=dre, xi=xi,
                delta_an={f"TE{te}": te * xi for te in TES}, **{"class": cls})


def amps(key: str, te: float, swap: bool = False) -> tuple[float, float, float]:
    """(a_in, a_en, Δ_an); swap=True exchanges a_in and a_en (control M2) but keeps Δ_an."""
    g = grid_point(key)
    ai, ae = math.exp(-te * g["dR2_in"]), math.exp(-te * g["dR2_en"])
    if swap:
        ai, ae = ae, ai
    return ai, ae, te * g["xi"]


def control_K() -> dict:
    vals = {k: 71.0 * grid_point(k)["xi"] for k in K_EXPECT}
    ok = all(abs(vals[k] - K_EXPECT[k]) <= K_TOL for k in K_EXPECT)
    return {"values": vals, "expected": K_EXPECT, "tol": K_TOL, "pass": bool(ok)}


def logit(p):
    p = np.clip(np.asarray(p, float), LOGIT_EPS, 1 - LOGIT_EPS)
    return np.log(p / (1 - p))


def odi_to_kappa(odi: float) -> float:
    return 1.0 / math.tan(odi * math.pi / 2.0)          # = config.odi_to_kappa


# ── classification, categories, rounding, readings (Sections 3.7, 3.8, 3.10) ───
def classify(r: float) -> dict:
    if r is None or not np.isfinite(r):
        return {"class": "undefined", "opposite": False}
    c = "within" if BAND_LO <= r <= BAND_HI else ("above" if r > BAND_HI else "below")
    return {"class": c, "opposite": bool(r < 0)}


def class_label(r: float) -> str:
    c = classify(r)
    return c["class"] + (" + opposite" if c["opposite"] else "")


def category(cell_classes: list[dict]) -> str:
    above = any(c["class"] == "above" for c in cell_classes)
    below = any(c["class"] == "below" for c in cell_classes)       # an opposite cell is below
    if any(c["class"] == "undefined" for c in cell_classes):
        return "undefined"
    return "A" if not above and not below else "B" if above and not below else "C" if below and not above else "D"


def _q(v: float, places: int, mode) -> decimal.Decimal:
    return decimal.Decimal(repr(float(v))).quantize(decimal.Decimal(1).scaleb(-places), rounding=mode)


def fmt_end(v: float, role: str) -> str:
    """X (role 'X') printed rounded down, Y (role 'Y') rounded up, to two decimals; where the printed value would equal
    0.80 or 1.25 while the unrounded value lies on the other side of that bound, three decimals rounded toward the
    value's own side (below 0.80: down; above 1.25: up), so the printed value never crosses the bound (PLAN 3.7; M1)."""
    two = _q(v, 2, decimal.ROUND_FLOOR if role == "X" else decimal.ROUND_CEILING)
    if (two == decimal.Decimal("0.80") and v < BAND_LO) or (two == decimal.Decimal("1.25") and v > BAND_HI):
        return str(_q(v, 3, decimal.ROUND_FLOOR if v < BAND_LO else decimal.ROUND_CEILING))
    return str(two)


def control_M1(classify_fn=classify, category_fn=category, fmt_fn=fmt_end) -> dict:
    """Classifier test on the fixed inputs of PLAN 3.9 M1. The functions are parameters so a planted fault can be shown to fail."""
    cases, ok = [], True
    want = ["below + opposite", "below", "below", "within", "within", "within", "above"]
    for r, w in zip((-0.10, 0.00, 0.7999, 0.80, 1.00, 1.25, 1.2501), want):
        c = classify_fn(r)
        got = c["class"] + (" + opposite" if c["opposite"] else "")
        cases.append(dict(input=r, want=w, got=got, ok=got == w))
        ok &= got == w
    mk = lambda n_w, n_a, n_o: [{"class": "within", "opposite": False}] * n_w + [{"class": "above", "opposite": False}] * n_a + \
        [{"class": "below", "opposite": True}] * n_o  # noqa: E731
    for (nw, na, no), w in (((12, 0, 0), "A"), ((11, 0, 1), "C"), ((10, 1, 1), "D"), ((11, 1, 0), "B")):
        got = category_fn(mk(nw, na, no))
        cases.append(dict(input=f"{nw} within, {na} above, {no} opposite", want=w, got=got, ok=got == w))
        ok &= got == w
    # rounding rule: the three-decimal clause applies to 0.7996 as an upper end (rounded up to 0.80) and to 1.2504 as a lower
    # end (rounded down to 1.25); in the other roles the two-decimal print (0.79, 1.26) is already on the value's side.
    for v, role, w in ((0.7996, "Y", "0.799"), (1.2504, "X", "1.251"), (0.7996, "X", "0.79"), (1.2504, "Y", "1.26")):
        got = fmt_fn(v, role)
        cases.append(dict(input=f"{v} as {role}", want=w, got=got, ok=got == w))
        ok &= got == w
    return {"cases": cases, "pass": bool(ok)}


def clause_for(cat: str, cells_above: list[str], cells_below: list[str], X: float, Y: float) -> str:
    a = (f"above 1.25 for {', '.join(cells_above)}; for these changes the fitter moved NDI more than Eq. (4) predicts, so d/TE "
         f"overstated by up to a factor {fmt_end(Y, 'Y')} the relaxation difference that alone produces a fitted shift")
    inv = (1.0 / X) if X > 0 else float("nan")
    b = (f"below 0.80 for {', '.join(cells_below)}; for these changes d/TE understated by up to a factor "
         f"{str(_q(inv, 2, decimal.ROUND_CEILING)) if np.isfinite(inv) else 'n/a (X ≤ 0)'} the relaxation difference that alone produces a fitted shift")
    return {"A": "within the 0.80–1.25 agreement convention", "B": a, "C": b, "D": a + "; " + b}.get(cat, "undefined")


def clause_52(v: float, arm: str) -> str:
    if arm == "R":
        if v >= DEFICIT_P:
            return f"with the noise floor held at its baseline level, the fitted shift of the upper reported lesion T2 still reaches both deficits ({v:.3f})"
        if v >= DEFICIT_PF:
            return (f"with the noise floor held at its baseline level, the fitted shift of the upper reported lesion T2 reaches the Prisma Fit "
                    f"deficit but not the Prisma deficit ({v:.3f} against 1.124 and 1.135)")
        return f"with the noise floor held at its baseline level, the fitted shift of the upper reported lesion T2 would fall short of the deficit ({v:.3f} against 1.124)"
    if v >= DEFICIT_P:
        return f"with a noise floor that followed the change, it reaches both deficits ({v:.3f})"
    if v >= DEFICIT_PF:
        return f"with a noise floor that followed the change, it reaches the Prisma Fit deficit but not the Prisma deficit ({v:.3f})"
    return f"with a noise floor that followed the change, it would fall short of the deficit ({v:.3f} against 1.124)"


# ── read log (Section 5) ──────────────────────────────────────────────────────
def approval_present(log: pathlib.Path = READ_LOG) -> bool:
    if not log.exists():
        return False
    first = log.read_text(encoding="utf-8").splitlines()[:1]
    return bool(first) and "approval" in first[0]


def sha256_file(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def logread(path, why: str, log: pathlib.Path, real: bool) -> pathlib.Path:
    """One line per data file opened, written before the read: {utc, path, sha256, why}. Append-only, file-locked
    (another job appends too). Real data are refused unless the first line of the log is the owner's approval."""
    p = pathlib.Path(path)
    if real and not approval_present(log):
        raise PermissionError(f"read of {p} refused: no owner approval as the first line of {log}")
    line = json.dumps(dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"), path=str(p),
                           sha256=sha256_file(p), why=why), ensure_ascii=False) + "\n"
    with open(log, "a", encoding="utf-8") as fh:
        fcntl.flock(fh, fcntl.LOCK_EX)
        fh.write(line)
        fh.flush()
        fcntl.flock(fh, fcntl.LOCK_UN)
    return p


# ── repository modules (read-only, explicit path) ─────────────────────────────
def load_module(name: str, path: pathlib.Path):
    if name in sys.modules:
        return sys.modules[name]
    d = str(path.parent)
    if d not in sys.path:
        sys.path.insert(0, d)
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def roi_module():
    return load_module("roi", MODULE_PATHS["roi.py"])


def module_hashes() -> dict:
    return {k: sha256_file(v) for k, v in MODULE_PATHS.items()}


# ── scheme and compartments (Section 3.2 step 3) ──────────────────────────────
def read_scheme(bval: pathlib.Path, bvec: pathlib.Path) -> tuple[np.ndarray, np.ndarray]:
    bvals = np.loadtxt(bval).ravel()
    bvecs = np.loadtxt(bvec)
    bvecs = bvecs.T if bvecs.shape[0] == 3 else bvecs
    return bvals, bvecs


def scheme_table(bvals: np.ndarray, bvecs: np.ndarray) -> np.ndarray:
    """= remeasure fit_f2.scheme: unit-normalized directions (zero vectors kept), then b."""
    g = bvecs.copy()
    nrm = np.linalg.norm(g, axis=1)
    g[nrm > 0] /= nrm[nrm > 0, None]
    return np.c_[g, bvals]


class Comp:
    """Unit-S0 compartment signals with AMICO 2.1.1's own synthesis classes on one scheme (as decomp/stage1/synth.Proto;
    b0 rows = 1). The participants' schemes have no b > 0 row with a zero vector (asserted)."""

    def __init__(self, bvals: np.ndarray, bvecs: np.ndarray):
        from amico.scheme import Scheme
        from amico.synthesis import NODDIExtraCellular, NODDIIntraCellular, NODDIIsotropic
        self.bvals = np.asarray(bvals, float)
        self.b0 = self.bvals <= B0_THR
        nrm = np.linalg.norm(bvecs, axis=1)
        assert not np.any((~self.b0) & (nrm < 1e-6)), "b > 0 row with a zero vector"
        g = np.asarray(bvecs, float).copy()
        g[self.b0] = (1.0, 0.0, 0.0)
        g /= np.linalg.norm(g, axis=1, keepdims=True)
        sch = Scheme(np.c_[g, self.bvals], b0_thr=0)
        self.ic, self.ec, iso = NODDIIntraCellular(sch), NODDIExtraCellular(sch), NODDIIsotropic(sch)
        p = self.ic.protocol_hr
        self.args = (p["grad_dirs"], np.squeeze(p["gradient_strength"]), np.squeeze(p["delta"]), np.squeeze(p["smalldel"]))
        e = np.asarray(iso.get_signal(DISO * 1e-3), float)
        e[self.b0] = 1.0
        self.e_iso = e

    def e_in(self, kappa: float, n: np.ndarray, dpar: float = DPAR) -> np.ndarray:
        o = np.asarray(self.ic._synth_meas_watson_SH_cyl_neuman_PGSE(np.array([dpar * 1e-9, 0, kappa]), *self.args, np.asarray(n, float)), float)
        o[self.b0] = 1.0
        return o

    def e_en(self, nu: float, kappa: float, n: np.ndarray, dpar: float = DPAR) -> np.ndarray:
        o = np.asarray(self.ec._synth_meas_watson_hindered_diffusion_PGSE(
            np.array([dpar * 1e-9, dpar * (1 - nu) * 1e-9, kappa]), *self.args, np.asarray(n, float)), float)
        o[self.b0] = 1.0
        return o

    def noddi(self, nu, kappa, f, n, dpar=DPAR):
        return (1 - f) * (nu * self.e_in(kappa, n, dpar) + (1 - nu) * self.e_en(nu, kappa, n, dpar)) + f * self.e_iso


def unit_dirs(d: np.ndarray) -> np.ndarray:
    d = np.asarray(d, float)
    n = np.linalg.norm(d, axis=-1, keepdims=True)
    return d / np.where(n > 0, n, 1.0)


def rotate90_perp(n: np.ndarray) -> np.ndarray:
    """n̂ rotated by 90° about an axis perpendicular to it (D2-m): axis a = unit(n × e), e the coordinate axis least aligned
    with n; the rotation maps n to a × n."""
    n = unit_dirs(n)
    out = np.empty_like(n)
    for i, v in enumerate(n):
        e = np.zeros(3)
        e[int(np.argmin(np.abs(v)))] = 1.0
        a = np.cross(v, e)
        a /= np.linalg.norm(a)
        out[i] = np.cross(a, v)
    return out


def split(comp: Comp, y: np.ndarray, ndi, odi, fwf, dirs, dpar: float = DPAR, wrong_kappa: bool = False):
    """Section 3.2 steps 2–4 for voxels in D. Returns unit signals e_in, e_en(ν̂) (float64) and S0.
    wrong_kappa is a planted fault for the tests only (κ = tan instead of 1/tan)."""
    n = len(y)
    E_in = np.empty((n, y.shape[1]))
    E_en = np.empty((n, y.shape[1]))
    d = unit_dirs(dirs)
    for i in range(n):
        k = math.tan(min(float(odi[i]), WK_ODI_MAX) * math.pi / 2.0) if wrong_kappa else odi_to_kappa(float(odi[i]))   # E2-A4 1
        E_in[i] = comp.e_in(k, d[i], dpar)
        E_en[i] = comp.e_en(float(ndi[i]), k, d[i], dpar)
    s = shat(E_in, E_en, comp.e_iso, ndi, fwf)
    S0 = np.einsum("ij,ij->i", s, y) / np.einsum("ij,ij->i", s, s)
    return E_in, E_en, S0


def shat(E_in, E_en, e_iso, ndi, fwf):
    nu, f = np.asarray(ndi, float)[:, None], np.asarray(fwf, float)[:, None]
    return (1 - f) * (nu * E_in + (1 - nu) * E_en) + f * e_iso[None, :]


def parts(S0, E_in, E_en, e_iso, ndi, fwf):
    """(Ŝ_in, Ŝ_en, Ŝ_iso) of Section 3.2 step 4."""
    nu, f, s0 = np.asarray(ndi, float)[:, None], np.asarray(fwf, float)[:, None], np.asarray(S0, float)[:, None]
    return s0 * (1 - f) * nu * E_in, s0 * (1 - f) * (1 - nu) * E_en, s0 * f * e_iso[None, :]


def nu_odds(nu, delta):
    """ν′ = ν·e^δ / (ν·e^δ + 1 − ν): the odds form of Eq. (3), defined at ν = 0 or 1 (Δ^pipe and control F)."""
    nu = np.asarray(nu, float)
    e = math.exp(delta)
    return nu * e / (nu * e + 1 - nu)


# ── ROI values (Section 3.6) ──────────────────────────────────────────────────
class RoiIndex:
    """Fixed ROI voxel set (label ∩ skeleton ≥ 2000 ∩ roi.valid_mask) in C order of the template, with labels.
    unit_values() equals roi.label_means + roi.unit_table on the same voxels (tested)."""

    def __init__(self, brain_std, f2v_std, extv_std, atlas=None, skel=None):
        import nibabel as nib
        R = roi_module()
        atlas = np.asarray(nib.load(str(ATLAS)).dataobj) if atlas is None else atlas
        skel = np.asarray(nib.load(str(SKELETON)).dataobj) if skel is None else skel
        valid = R.valid_mask(brain_std, f2v_std, extv_std)
        base = R.skeleton_mask(skel) & (atlas > 0) & valid
        self.flat = np.flatnonzero(base.ravel())
        self.labels = atlas.ravel()[self.flat].astype(int)
        units = R.label_units(ATLAS_XML)
        self.units = R.unit_order(ATLAS_XML)
        self.unit_labels = [[i for i, nm in enumerate(units, start=1) if nm == u] for u in self.units]
        self.shape = atlas.shape

    def take(self, vol: np.ndarray) -> np.ndarray:
        return np.asarray(vol, dtype=float).ravel()[self.flat]


def unit_values(vals: np.ndarray, labels: np.ndarray, unit_labels: list[list[int]], keep: np.ndarray | None = None) -> np.ndarray:
    vals = np.asarray(vals, float)
    lm = np.full(48, np.nan)
    for i in range(1, 49):
        sel = labels == i
        if keep is not None:
            sel &= keep
        if sel.any():
            lm[i - 1] = vals[sel].mean()
    out = np.full(len(unit_labels), np.nan)
    for j, labs in enumerate(unit_labels):
        v = [lm[i - 1] for i in labs if np.isfinite(lm[i - 1])]
        if v:
            out[j] = float(np.mean(v))
    return out


def unit_median(vals, labels, unit_labels, keep=None) -> np.ndarray:
    out = np.full(len(unit_labels), np.nan)
    for j, labs in enumerate(unit_labels):
        sel = np.isin(labels, labs)
        if keep is not None:
            sel &= keep
        if sel.any():
            out[j] = float(np.median(np.asarray(vals, float)[sel]))
    return out


# ── FSL (single-threaded) ─────────────────────────────────────────────────────
def fsl_env() -> dict:
    env = dict(os.environ, FSLDIR=str(FSLDIR), FSLOUTPUTTYPE="NIFTI_GZ", OMP_NUM_THREADS="1", CUDA_VISIBLE_DEVICES="")
    return env


def applywarp(src: pathlib.Path, out: pathlib.Path, warp: pathlib.Path, interp: str = "trilinear") -> pathlib.Path:
    """= remeasure cmds.applywarp (reference FMRIB58_FA_1mm, trilinear; masks nn); output compressed (E2-A2 6)."""
    cmd = [str(FSLDIR / "bin" / "applywarp"), "-i", str(src), "-r", str(TEMPLATE_NOEXT), "-w", str(warp), "-o", str(out), f"--interp={interp}"]
    r = subprocess.run(cmd, env=fsl_env(), capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"applywarp failed: {r.stderr[-500:]}")
    return pathlib.Path(str(out) + ".nii.gz") if not str(out).endswith(".nii.gz") else pathlib.Path(out)


def jdump(obj, path: pathlib.Path) -> None:
    def conv(o):
        if isinstance(o, (np.floating,)):
            return float(o)
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, np.bool_):
            return bool(o)
        if isinstance(o, np.ndarray):
            return o.tolist()
        raise TypeError(type(o))
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(obj, indent=1, ensure_ascii=False, default=conv, allow_nan=True) + "\n", encoding="utf-8")
    tmp.replace(path)


def now_utc() -> str:
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


# ── disk gate (AMENDMENTS E2-A3) ──────────────────────────────────────────────
GATE_FILE = WORK / "disk_gate.closed"
DISK_LOG = WORK / "disk.log"
GATE_LOW_GB, GATE_HIGH_GB, FLOOR_GB, WAIT_LIMIT_S, GATE_STEP_S = 10.0, 12.0, 5.0, 3600.0, 30.0


def free_gb() -> float:
    import shutil
    return shutil.disk_usage(CALIB).free / 2 ** 30


def disk_event(**kw) -> None:
    """One JSON line per event in work/disk.log (append-only, flock)."""
    rec = dict(utc=now_utc(), t=time_s(), pid=os.getpid(), run=os.environ.get("E2_RUN", ""), **kw)
    DISK_LOG.parent.mkdir(parents=True, exist_ok=True)
    with open(DISK_LOG, "a", encoding="utf-8") as fh:
        fcntl.flock(fh, fcntl.LOCK_EX)
        fh.write(json.dumps(rec, ensure_ascii=False) + "\n")
        fh.flush()
        fcntl.flock(fh, fcntl.LOCK_UN)


def time_s() -> float:
    import time
    return time.time()


def gate_close_if_low(who: str) -> float:
    """Close the gate if free space < 10 GB (atomic: link of a complete temp file; only the first closer wins)."""
    free = free_gb()
    if free < GATE_LOW_GB and not GATE_FILE.exists():
        tmp = GATE_FILE.with_name(f"disk_gate.new.{os.getpid()}")
        tmp.write_text(json.dumps(dict(start_utc=now_utc(), start_t=time_s(), free_gb=free, who=who)))
        try:
            os.link(tmp, GATE_FILE)
            disk_event(event="gate_close", free_gb=round(free, 2), who=who)
        except FileExistsError:
            pass
        finally:
            tmp.unlink(missing_ok=True)
    return free


def gate_open_if_high(who: str) -> float:
    """Open the gate if free space ≥ 12 GB (atomic rename; only one opener records the interval)."""
    free = free_gb()
    if free >= GATE_HIGH_GB and GATE_FILE.exists():
        tmp = GATE_FILE.with_name(f"disk_gate.opening.{os.getpid()}")
        try:
            os.rename(GATE_FILE, tmp)
        except FileNotFoundError:
            return free
        info = json.loads(tmp.read_text())
        tmp.unlink(missing_ok=True)
        disk_event(event="gate_open", free_gb=round(free, 2), who=who, start_utc=info["start_utc"], free_gb_start=round(info["free_gb"], 2),
                   closed_s=round(time_s() - info["start_t"], 1))
    return free


def gate_closed_since() -> float | None:
    try:
        return float(json.loads(GATE_FILE.read_text())["start_t"])
    except (FileNotFoundError, ValueError, KeyError):
        return None


def disk_gate(who: str, stop_check=None) -> float:
    """Before a task launch or a fit: close below 10 GB; while closed re-check every 30 s; go on when open (≥ 12 GB).
    Returns the seconds waited. stop_check() → True aborts the wait (raises RuntimeError)."""
    import time
    gate_close_if_low(who)
    if not GATE_FILE.exists():
        return 0.0
    t0 = time.time()
    disk_event(event="wait_start", who=who, free_gb=round(free_gb(), 2))
    while GATE_FILE.exists():
        t1 = time.time()
        while time.time() - t1 < GATE_STEP_S:
            time.sleep(1.0)
            if stop_check is not None and stop_check():
                disk_event(event="wait_abort", who=who, free_gb=round(free_gb(), 2), waited_s=round(time.time() - t0, 1))
                raise RuntimeError("disk gate wait aborted (run stopped)")
        gate_open_if_high(who)
    disk_event(event="wait_end", who=who, free_gb=round(free_gb(), 2), waited_s=round(time.time() - t0, 1))
    return time.time() - t0


def disk_summary(run: str) -> dict:
    """Closed intervals of the gate in one run (from work/disk.log), for runtime.json / pilot.json."""
    waits, waiters = [], 0
    if DISK_LOG.exists():
        for line in DISK_LOG.read_text(encoding="utf-8").splitlines():
            try:
                r = json.loads(line)
            except ValueError:
                continue
            if r.get("run") != run:
                continue
            if r["event"] == "gate_open":
                waits.append(dict(start_utc=r["start_utc"], end_utc=r["utc"], closed_s=r["closed_s"], free_gb_start=r["free_gb_start"],
                                  free_gb_end=r["free_gb"]))
            elif r["event"] == "wait_start":
                waiters += 1
    open_since = gate_closed_since()
    open_s = (time_s() - open_since) if open_since is not None else 0.0
    return dict(disk_waits=waits, disk_wait_total_s=round(sum(w["closed_s"] for w in waits) + open_s, 1), gate_closed_now=open_since is not None,
                n_waiter_events=waiters)
