"""PLAN_B B1 library: new set kinds on the E2 machinery, extrapolation, summaries, controls. Pure functions plus the wrappers
that b_shim installs into e2_jobs / e2_lib. No participant file is opened here.
Run only with the reference environment (see brief): unset VIRTUAL_ENV; PYTHONDONTWRITEBYTECODE=1 ... python -I -B
"""
from __future__ import annotations

import json
import math
import pathlib
import sys

import numpy as np

_HERE = pathlib.Path(__file__).resolve().parent
_E2CODE = _HERE.parents[1].parent / "calib_2026-12-11" / "code" / "e2"
if str(_E2CODE) not in sys.path:
    sys.path.insert(0, str(_E2CODE))
sys.dont_write_bytecode = True

import e2_lib as L  # noqa: E402

PLAN_SHA256 = "3dfa0eeeb6e86fb5a7757f094e690fdfd6b46cca6798f03298f221025a347c8b"
SUBJECTS, TES = L.SUBJECTS, L.TES
PAIRS = ((72, 102), (72, 132), (102, 132))
DELTA_H1, DELTA_HH = -1.124, -0.562
XI7 = L.grid_point("P7")["xi"]            # = dR2_en of P7 (m_in = 1)
CLIP_LO, CLIP_HI = 0.01, 0.99
TOL_S, TOL_XB = 1e-6, 1e-5
SEED_NEW = 20261215                         # PLAN_B 6: [20261215, 3, ...] for any new random number (none is drawn in B1)

CURRENT: dict = {}                          # set by the build wrapper, read by the warp wrapper (one set at a time per process)
_COMP: dict = {}
_ENP: dict = {}


# ── scenarios (PLAN_B 2.2) ─────────────────────────────────────────────────────
def scen_table() -> dict:
    """name -> dict(delta0 (truth at TE 0), xi (truth slope per ms), arms, pipe (pipeline-exact scenario key))."""
    t = {}
    for g in ("P5", "P6", "P7"):
        t[f"H0-{g}"] = dict(delta0=0.0, xi=L.grid_point(g)["xi"], arms=("R", "N", "Q-d"), pipe=g, e2_g=g)
        t[f"F-{g}"] = dict(delta0=0.0, xi=L.grid_point(g)["xi"], arms=("R",), pipe=g, e2_g=g)
    t["H1"] = dict(delta0=DELTA_H1, xi=0.0, arms=("R", "N", "Q-d"), pipe="H1")
    t["HH"] = dict(delta0=DELTA_HH, xi=XI7 / 2.0, arms=("R", "N", "Q-d"), pipe="HH")
    t["F-HH"] = dict(delta0=DELTA_HH, xi=XI7 / 2.0, arms=("R",), pipe="HH")
    return t


SCEN = scen_table()
PIPE_SCEN = ("P5", "P6", "P7", "H1", "HH")


def apparent_shift(key: str, te: float) -> float:
    """Logit shift of the apparent (pipeline-exact) NDI at TE for a pipe scenario key (Eq. (3) odds form)."""
    if key in ("P5", "P6", "P7"):
        return L.amps(key, te)[2]
    if key == "H1":
        return DELTA_H1
    if key == "HH":
        return DELTA_HH + te * XI7 / 2.0
    raise KeyError(key)


def set_pair(scen: str, arm: str, d: int | None = None) -> tuple[str, str]:
    """(perturbed set name, baseline set name) of E2's set-file naming."""
    s = SCEN[scen]
    if scen.startswith("H0-") or scen.startswith("F-P"):
        g = s["e2_g"]
        if scen.startswith("F-"):
            return f"F|{g}", "base_y"
        return {"R": (f"R|{g}", "base_y"), "N": (f"N|{g}", "N|base"), "Q-d": (f"Q-d|{d}|{g}", f"Q-d|{d}|base")}[arm]
    if scen == "F-HH":
        return "FHH|R", "base_y"
    k = scen
    return {"R": (f"{k}|R", "base_y"), "N": (f"{k}|N", "N|base"), "Q-d": (f"{k}|Q-d|{d}", f"Q-d|{d}|base")}[arm]


JOB_GROUPS = {
    "base": ["N|base", "Q-d|0|base", "Q-d|1|base"],
    "Z": ["Z"],
    "P5": ["R|P5", "N|P5", "Q-d|0|P5", "Q-d|1|P5"],
    "P6": ["R|P6", "N|P6", "Q-d|0|P6", "Q-d|1|P6"],
    "P7": ["R|P7", "N|P7", "Q-d|0|P7", "Q-d|1|P7"],
    "H1": ["H1|R", "H1|N", "H1|Q-d|0", "H1|Q-d|1"],
    "HH": ["HH|R", "HH|N", "HH|Q-d|0", "HH|Q-d|1"],
    "F": ["F|P5", "F|P6", "F|P7", "FHH|R"],
    "RM": ["RM|P7"],
}
MAIN_GROUPS = ("base", "P5", "P6", "P7", "H1", "HH", "F")        # 3 + 4 × 6 = 27 fits per series (+ base_y of the split job = 28)


# ── set generators for the new kinds ──────────────────────────────────────────
def logit_clip(x) -> np.ndarray:
    c = np.clip(np.asarray(x, np.float64), CLIP_LO, CLIP_HI)
    return np.log(c / (1.0 - c))


def _comp(S: dict, comp):
    if comp is not None:
        return comp
    key = hash(np.asarray(S["bvals"]).tobytes()) ^ hash(np.asarray(S["bvecs"]).tobytes())
    if key not in _COMP:
        _COMP.clear()
        _COMP[key] = L.Comp(S["bvals"], S["bvecs"])
    return _COMP[key]


def e_en_shifted(S: dict, comp, delta: float):
    """(ν′, e_en(ν′)) per voxel of D for the odds shift delta (as E2's control F; cached across the sets of one job)."""
    key = (len(S["ndi"]), round(float(delta), 12))
    if key in _ENP:
        return _ENP[key]
    nup = L.nu_odds(S["ndi"], delta)
    d = L.unit_dirs(S["dirs"])
    E = np.empty(S["E_en"].shape)
    for i in range(len(nup)):
        E[i] = comp.e_en(float(nup[i]), L.odi_to_kappa(float(S["odi"][i])), d[i])
    _ENP.clear()
    _ENP[key] = (nup, E)
    return nup, E


def frac_clean(S: dict, comp, delta: float, a_in: float, a_en: float) -> np.ndarray:
    """S0[(1-f)(ν′ a_in e_in + (1-ν′) a_en e_en(ν′)) + f e_iso]; with a = 1 this is E2's F signal without the residual (bit-identical)."""
    nup, E_en_p = e_en_shifted(S, comp, delta)
    f, s0, nu1 = S["fwf"][:, None], S["S0"][:, None], nup[:, None]
    return s0 * ((1 - f) * (nu1 * a_in * S["E_in"] + (1 - nu1) * a_en * E_en_p) + f * S["e_iso"][None, :])


def new_spec(kind: str, te: float) -> tuple[float, float, float]:
    if kind == "H1":
        return DELTA_H1, 1.0, 1.0
    if kind == "HH":
        return DELTA_HH, 1.0, math.exp(-te * XI7 / 2.0)
    if kind == "FHH":
        return DELTA_HH + te * XI7 / 2.0, 1.0, 1.0
    raise KeyError(kind)


def q_noise(src: dict, y: np.ndarray, te: int, d: int, rng_cache: dict):
    """E2's Q-d noise draws, same code and seed [20261211, 1, p, te, 0, d] (copy of e2_jobs.build, kind Q-d)."""
    l = L.Q_LEVELS["Q-d"]
    key = (l, d)
    if key not in rng_cache:
        rng = np.random.default_rng([20261211, 1, src["p"], te, l, d])
        n1 = rng.standard_normal(y.shape) * src["sigma"]["Q-d"]
        n2 = rng.standard_normal(y.shape) * src["sigma"]["Q-d"]
        rng_cache.clear()
        rng_cache[key] = (n1, n2)
    return rng_cache[key]


def make_build(orig):
    def build(name, S, src, comp, rng_cache, fault=None):
        parts = name.split("|")
        kind, te = parts[0], src["te"]
        CURRENT.clear()
        CURRENT.update(name=name, idx=S.get("idx"))
        if kind in ("H1", "HH", "FHH"):
            delta, a_in, a_en = new_spec(kind, te)
            clean = frac_clean(S, _comp(S, comp), delta, a_in, a_en)
            arm = parts[1]
            if arm == "R":
                return clean + S["r"]
            if arm == "N":
                return clean
            n1, n2 = q_noise(src, S["y"], te, int(parts[2]), rng_cache)
            return np.hypot(clean + n1, n2)
        if kind == "RM":                                               # S-m: ξ × 1.01 in the generator only
            g = L.grid_point(parts[1])
            ai, ae = math.exp(-te * 1.01 * g["dR2_in"]), math.exp(-te * 1.01 * g["dR2_en"])
            return ai * S["Sin"] + ae * S["Sen"] + S["Siso"] + S["r"]
        return orig(name, S, src, comp, rng_cache, fault)
    build._is_b = True
    return build


def make_warp_take(orig):
    def warp_take(maps, affine, warp, tmp, roi, hdr_bytes, interp="trilinear"):
        cur = dict(CURRENT)
        if not cur.get("name"):
            return orig(maps, affine, warp, tmp, roi, hdr_bytes, interp)
        ndi = np.asarray(maps[0])
        extra = logit_clip(ndi).astype(np.float32)
        vals = orig(list(maps) + [extra], affine, warp, tmp, roi, hdr_bytes, interp)
        idx = cur.get("idx")
        v = ndi.ravel()[idx].astype(float) if idx is not None else ndi.ravel().astype(float)
        side = dict(name=cur["name"], n_D=int(len(v)), n_clip_low=int((v < CLIP_LO).sum()), n_clip_high=int((v > CLIP_HI).sum()),
                    n_nonfinite=int((~np.isfinite(v)).sum()))
        sdir = pathlib.Path(tmp).parent.parent / "sets"
        sdir.mkdir(parents=True, exist_ok=True)
        L.jdump(side, sdir / (cur["name"].replace("|", "_") + ".clip.json"))
        CURRENT.clear()
        return vals
    return warp_take


def make_split(orig):
    def split(comp, y, ndi, odi, fwf, dirs, dpar=L.DPAR, wrong_kappa=False):
        if dpar == L.G_DPAR:                                            # control G unit signals are not used by B: skipped (compute only)
            z = np.zeros((len(y), y.shape[1]))
            return z, z.copy(), np.ones(len(y))
        return orig(comp, y, ndi, odi, fwf, dirs, dpar, wrong_kappa)
    return split


# ── extrapolation (PLAN_B 2.3) ────────────────────────────────────────────────
def extrap_pair(dx1, dx2, t1: float, t2: float, exchange: bool = False):
    """d̂0 = [t2 Δx(t1) − t1 Δx(t2)]/(t2 − t1). exchange=True swaps t1 and t2 in the formula only (mutation X-B-m)."""
    dx1, dx2 = np.asarray(dx1, float), np.asarray(dx2, float)
    if exchange:
        t1, t2 = t2, t1
    return (t2 * dx1 - t1 * dx2) / (t2 - t1)


def slope_pair(dx1, dx2, t1: float, t2: float):
    return (np.asarray(dx2, float) - np.asarray(dx1, float)) / (t2 - t1)


def ols_fit(dx_by_t: list, ts) -> tuple[np.ndarray, np.ndarray]:
    """Per-unit OLS (intercept, slope) of Δx on t by least squares; units with a missing value give NaN."""
    Y = np.stack([np.asarray(a, float) for a in dx_by_t])
    A = np.c_[np.ones(len(ts)), np.asarray(ts, float)]
    ok = np.isfinite(Y).all(0)
    icpt, slp = np.full(Y.shape[1], np.nan), np.full(Y.shape[1], np.nan)
    if ok.any():
        coef = np.linalg.lstsq(A, Y[:, ok], rcond=None)[0]
        icpt[ok], slp[ok] = coef[0], coef[1]
    return icpt, slp


def ols_weights(ts) -> tuple[np.ndarray, np.ndarray]:
    """Closed-form OLS weights of the intercept and the slope (used by the predictions of X-B, not by the extrapolation code)."""
    t = np.asarray(ts, float)
    tb = t.mean()
    sxx = ((t - tb) ** 2).sum()
    return 1.0 / len(t) - tb * (t - tb) / sxx, (t - tb) / sxx


def pred_d0_from_w(w1, w2, t1: float, t2: float, delta0: float, xi: float):
    """d̂0 of the linear path with weights w̄: [t2 w̄1 (δ0 + t1 ξ) − t1 w̄2 (δ0 + t2 ξ)]/(t2 − t1), written in its factored form."""
    return delta0 * (t2 * np.asarray(w1) - t1 * np.asarray(w2)) / (t2 - t1) + t1 * t2 * xi * (np.asarray(w1) - np.asarray(w2)) / (t2 - t1)


def pool(v, n_p: int = 3) -> dict:
    """Participant means (units without value dropped), their mean (the E2 order), min, max, and 5/50/95th percentiles over the unit values."""
    v = np.asarray(v, float)
    parts = np.split(v, n_p)
    pm = [float(np.nanmean(a)) if np.isfinite(a).any() else float("nan") for a in parts]
    fin = v[np.isfinite(v)]
    return dict(mean=float(np.mean(pm)), participant_means=pm, min=float(np.min(pm)), max=float(np.max(pm)),
                p05=float(np.percentile(fin, 5)), p50=float(np.percentile(fin, 50)), p95=float(np.percentile(fin, 95)), n_values=int(len(fin)))


# ── pipeline-exact maps (the "extra" job, no fits) ────────────────────────────
def make_extra_maps(shape3, mask, idx, base_ndi_native, ndi, te: float):
    """Native maps whose warped ROI values give (i) NDI-first pipeline-exact apparent NDI of each pipe scenario (E2's Δ^pipe), (ii) the
    logit-first maps of base and pipe, (iii) the weight map W = (L_pipe − L_base)/shift on D (exactly 1 where both are unclipped).
    Returns names, maps (float32 3D), counts."""
    vol = np.zeros(shape3, np.float32)
    vol[mask] = base_ndi_native
    flat = vol.ravel()
    names, maps, counts = ["nu_hat"], [vol], {}
    Lb = logit_clip(vol)
    lb, nu_pipe, L_pipe, Wm = {}, [], [], []
    for k in PIPE_SCEN:
        sh = apparent_shift(k, te)
        m = flat.copy()
        m[idx] = L.nu_odds(ndi, sh)
        nu_pipe.append((f"nu_pipe|{k}", m.reshape(shape3)))
        Lp = logit_clip(m.reshape(shape3))
        L_pipe.append((f"L_pipe|{k}", Lp.astype(np.float32)))
        b_in, p_in = flat[idx].astype(float), m[idx].astype(float)
        exact = (b_in >= CLIP_LO) & (b_in <= CLIP_HI) & (p_in >= CLIP_LO) & (p_in <= CLIP_HI)
        w = np.zeros(flat.shape, np.float64)
        diff = (Lp.ravel()[idx] - Lb.ravel()[idx]) / sh
        w[idx] = np.where(exact, 1.0, diff)
        Wm.append((f"W|{k}", w.reshape(shape3).astype(np.float32)))
        counts[k] = dict(shift=sh, n_D=int(len(idx)), n_exact=int(exact.sum()), n_partial=int(((~exact) & (np.abs(diff) > 1e-9)).sum()),
                         n_unshifted=int(((~exact) & (np.abs(diff) <= 1e-9)).sum()))
    names += [n for n, _ in nu_pipe] + ["L_base"] + [n for n, _ in L_pipe] + [n for n, _ in Wm]
    maps += [m for _, m in nu_pipe] + [Lb.astype(np.float32)] + [m for _, m in L_pipe] + [m for _, m in Wm]
    return names, maps, counts


# ── loading helpers on top of e2_summary.Ctx ──────────────────────────────────
def load_extra(src: dict) -> dict:
    z = np.load(pathlib.Path(src["work"]) / "extra.npz")
    return {str(n): z["vals"][i] for i, n in enumerate(z["names"])}


def pair_dx(C, base: str, pert: str, ex_base: dict | None = None) -> dict:
    """E2's pair() (NDI-first, unchanged) plus the logit-first unit contrast on the same finite-both voxels. The baseline set base_y comes
    from the split job (3 channels); its logit-first channel is the extra job's L_base (same map, same warp)."""
    import e2_summary as S
    q = S.pair(C, base, pert, None, None)
    b, p = C.set(base), C.set(pert)
    k = np.isfinite(b["vals"][0]) & np.isfinite(p["vals"][0])
    lb = ex_base["L_base"] if base == "base_y" else b["vals"][-1]
    ub, up = C.u(lb, k), C.u(p["vals"][-1], k)
    dxL = up - ub
    dxL[~(np.isfinite(up) & np.isfinite(ub))] = np.nan
    return dict(dx=q["dx_u"], dxL=dxL, n_dropped=q["n_dropped"], n_negative_meas=q["n_negative_meas"], keep=k)


def pipe_units(C, ex: dict, key: str, keep=None) -> dict:
    """Pipeline-exact unit contrasts of one participant × TE for a pipe scenario: NDI-first (logit of the unit-mean NDI) and logit-first;
    also w̄_u (unit mean of the warped weight map)."""
    n = len(ex["nu_hat"])
    k = np.ones(n, bool) if keep is None else keep
    k = k & np.isfinite(ex[f"nu_pipe|{key}"]) & np.isfinite(ex["nu_hat"])
    dx = L.logit(C.u(ex[f"nu_pipe|{key}"], k)) - L.logit(C.u(ex["nu_hat"], k))
    dxL = C.u(ex[f"L_pipe|{key}"], k) - C.u(ex["L_base"], k)
    wbar = C.u(ex[f"W|{key}"], k)
    return dict(dx=dx, dxL=dxL, wbar=wbar)


# ── controls on arrays ────────────────────────────────────────────────────────
def load_sealed() -> tuple[dict, dict]:
    E2s = _HERE.parents[2] / "calib_2026-12-11" / "sealed"
    return json.loads((E2s / "e2_results.json").read_text()), json.loads((E2s / "e2_controls.json").read_text())


S_CELLS = [(g, te, arm) for g in ("P5", "P6", "P7") for te in TES for arm in ("R", "N")] + [(g, te, "Q-d") for g in ("P5", "P6", "P7") for te in (72, 102)]
S_F_CELLS = [(g, te) for g in ("P5", "P6") for te in (72, 102)]


def s_participant_value(C, g: str, te: int, arm: str, gen_suffix: str = "") -> float:
    """rho_p entry of E2's cell() for this participant, computed with E2's own pair() and pmean() (same arithmetic as the sealed run)."""
    import e2_summary as S
    dan = L.amps(g, te)[2]
    if arm == "R":
        draws = [[S.pair(C, "base_y", f"R{gen_suffix}|{g}", dan, g)]]
    elif arm == "N":
        draws = [[S.pair(C, "N|base", f"N|{g}", dan, g)]]
    else:
        draws = [[S.pair(C, f"{arm}|{d}|base", f"{arm}|{d}|{g}", dan, g)] for d in (0, 1)]
    rps = [S.pmean([q["rho_u"] for q in qs])[1] for qs in draws]
    return float(np.mean([rp[0] for rp in rps], axis=0))


def s_f_value(C, g: str) -> float:
    import e2_summary as S
    return float(S.pmean([S.pair(C, "base_y", f"F|{g}", None, g)["rho_fit_u"]])[1][0])


def control_S(ctxs: dict, sealed_res: dict, sealed_ctl: dict, cells=None, f_cells=None) -> dict:
    """Recomputed vs sealed per-participant values (PLAN_B 2.6 S). ctxs: {'sub|TEte': Ctx}; only available sets are compared."""
    out, mx = {}, 0.0
    for (g, te, arm) in (S_CELLS if cells is None else cells):
        for pi, sub in enumerate(SUBJECTS):
            C = ctxs.get(f"{sub}|TE{te}")
            if C is None:
                continue
            try:
                v = s_participant_value(C, g, te, arm)
            except FileNotFoundError:
                continue
            ref = sealed_res["cells"][f"{g}|TE{te}|{arm}"]["rho_p"][pi]
            out[f"{g}|TE{te}|{arm}|{sub}"] = dict(new=v, sealed=ref, absdiff=abs(v - ref))
            mx = max(mx, abs(v - ref))
    for (g, te) in (S_F_CELLS if f_cells is None else f_cells):
        for pi, sub in enumerate(SUBJECTS):
            C = ctxs.get(f"{sub}|TE{te}")
            if C is None:
                continue
            try:
                v = s_f_value(C, g)
            except FileNotFoundError:
                continue
            ref = sealed_ctl["F"]["cells"][f"{g}|TE{te}"]["rho_fit_p"][pi]
            out[f"F|{g}|TE{te}|{sub}"] = dict(new=v, sealed=ref, absdiff=abs(v - ref))
            mx = max(mx, abs(v - ref))
    return dict(values=out, n_compared=len(out), max_abs_diff=mx, tol=TOL_S, **{"pass": bool(len(out) > 0 and mx <= TOL_S)})


def control_Sm(ctxs: dict, sealed_res: dict) -> dict:
    """S with P7|TE72|R generated with ξ × 1.01: S must fail (max abs difference above tolerance)."""
    vals, mx = {}, 0.0
    for pi, sub in enumerate(SUBJECTS):
        C = ctxs.get(f"{sub}|TE72")
        if C is None:
            continue
        try:
            v = s_participant_value(C, "P7", 72, "R", gen_suffix="M")
        except FileNotFoundError:
            continue
        ref = sealed_res["cells"]["P7|TE72|R"]["rho_p"][pi]
        vals[sub] = dict(mutated=v, sealed=ref, absdiff=abs(v - ref))
        mx = max(mx, abs(v - ref))
    return dict(values=vals, max_abs_diff=mx, tol=TOL_S, caught=bool(len(vals) > 0 and mx > TOL_S), **{"pass": bool(len(vals) > 0 and mx > TOL_S)})


def control_XB(ctxs: dict, extras: dict, exchange: bool = False, scen_keys=("P5", "P6", "P7", "H1", "HH")) -> dict:
    """Linear-path check on the pipeline-exact logit-first maps: Δx^L_u(t) = w̄_u(t)(δ0 + tξ) per unit, and d̂0 (every pair and the
    three-TE OLS) against the closed form from w̄. exchange=True is the mutation X-B-m (t1, t2 exchanged in the extrapolation formula)."""
    truth = {"P5": (0.0, SCEN["H0-P5"]["xi"]), "P6": (0.0, SCEN["H0-P6"]["xi"]), "P7": (0.0, SCEN["H0-P7"]["xi"]),
             "H1": (DELTA_H1, 0.0), "HH": (DELTA_HH, XI7 / 2.0)}
    res, ok_all = {}, True
    for k in scen_keys:
        d0, xi = truth[k]
        dxL, wbar = {}, {}
        for te in TES:
            parts_dx, parts_w = [], []
            for sub in SUBJECTS:
                key = f"{sub}|TE{te}"
                if key not in ctxs or key not in extras:
                    break
                pu = pipe_units(ctxs[key], extras[key], k)
                parts_dx.append(pu["dxL"])
                parts_w.append(pu["wbar"])
            else:
                dxL[te], wbar[te] = np.concatenate(parts_dx), np.concatenate(parts_w)
        if len(dxL) < 3:
            res[k] = dict(skipped=True, have_te=sorted(dxL))
            continue
        e_lin = max(float(np.nanmax(np.abs(dxL[te] - wbar[te] * (d0 + te * xi)))) for te in TES)
        e_d0 = 0.0
        for (t1, t2) in PAIRS:
            got = extrap_pair(dxL[t1], dxL[t2], t1, t2, exchange=exchange)
            pred = pred_d0_from_w(wbar[t1], wbar[t2], t1, t2, d0, xi)
            e_d0 = max(e_d0, float(np.nanmax(np.abs(got - pred))))
        icpt, slp = ols_fit([dxL[t] for t in TES], TES)
        wi, ws = ols_weights(TES)
        s_t = np.stack([wbar[t] * (d0 + t * xi) for t in TES])
        e_ols = max(float(np.nanmax(np.abs(icpt - wi @ s_t))), float(np.nanmax(np.abs(slp - ws @ s_t))))
        ok = bool(e_lin <= TOL_XB and e_d0 <= TOL_XB and e_ols <= TOL_XB)
        res[k] = dict(max_abs_unit_contrast_diff=e_lin, max_abs_d0_pair_diff=e_d0, max_abs_ols_diff=e_ols, **{"pass": ok})
        ok_all &= ok
    done = [k for k in res if not res[k].get("skipped")]
    if exchange:
        h = res.get("P7", {})
        return dict(by=res, expected="X-B must fail for H0-P7", caught=bool(h and not h["pass"]), **{"pass": bool(h and not h["pass"])})
    return dict(by=res, tol=TOL_XB, **{"pass": bool(ok_all and len(done) == len(scen_keys))})


def control_XBalpha(ctxs: dict, extras: dict, sealed_res: dict) -> dict:
    out, mx = {}, 0.0
    for g in ("P5", "P6", "P7"):
        for te in TES:
            per = []
            for sub in SUBJECTS:
                key = f"{sub}|TE{te}"
                if key not in ctxs or key not in extras:
                    break
                C = ctxs[key]
                try:
                    q = C.set(f"R|{g}")
                    kf = np.isfinite(C.set("base_y")["vals"][0]) & np.isfinite(q["vals"][0])
                except FileNotFoundError:
                    kf = None
                pu = pipe_units(C, extras[key], g, kf)
                per.append(pu["dx"] / L.amps(g, te)[2])
            else:
                import e2_summary as S
                v = S.pmean(per)[0]
                ref = sealed_res["cells"][f"{g}|TE{te}|R"]["alpha_bar"]
                out[f"{g}|TE{te}"] = dict(new=v, sealed=ref, absdiff=abs(v - ref))
                mx = max(mx, abs(v - ref))
    return dict(values=out, n_compared=len(out), max_abs_diff=mx, tol=TOL_S, **{"pass": bool(len(out) == 9 and mx <= TOL_S)})


def control_Xpre(ctxs: dict, extras: dict) -> dict:
    """Descriptive: the extra job's reconstruction of E2's own pipeline-exact maps (nu_hat, nu_pred|P5..P7) against the split job's."""
    mx = 0.0
    for key, ex in extras.items():
        C = ctxs[key]
        mx = max(mx, float(np.nanmax(np.abs(ex["nu_hat"] - C.pred["nu_hat"]))))
        for g in ("P5", "P6", "P7"):
            mx = max(mx, float(np.nanmax(np.abs(ex[f"nu_pipe|{g}"] - C.pred[f"nu_pred|{g}"]))))
    return dict(max_abs_diff=mx, n_series=len(extras))
