"""Common-voxel reanalysis — pure functions (mask · ROI) + read logging + loading of the original judging code. RULES.md §3 · §4.
Run: PYTHONDONTWRITEBYTECODE=1 <server-path> -B
"""
from __future__ import annotations

import datetime
import hashlib
import importlib.util
import json
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
REPO = pathlib.Path("<repo>")          # read-only
WORK = pathlib.Path("data/remeasure")  # read-only
FSLDIR = pathlib.Path("<workspace>/fsl")
SERIES = ("TE62", "TE72", "TE82", "TE92", "TE102", "TE112", "TE122", "TE132", "TE62R2", "TE132R2")
TES = (62, 72, 82, 92, 102, 112, 122, 132)
SUBJECTS = ("sub-01", "sub-02", "sub-03")
REF = "TE62"
READ_LOG = HERE / "read_log.jsonl"
VALID_MIN = 0.99
N_LABELS = 48


def logread(path, why: str = "") -> pathlib.Path:
    """Record time · path · sha256 before reading (RULES.md §0)."""
    p = pathlib.Path(path)
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 20), b""):
            h.update(blk)
    with open(READ_LOG, "a", encoding="utf-8") as fh:
        fh.write(json.dumps(dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"), path=str(p),
                                 sha256=h.hexdigest(), why=why), ensure_ascii=False) + "\n")
    return p


# ── repository code (read-only import) ───────────────────────────────────────────
def _load_file(name: str, path: pathlib.Path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def repo_modules():
    sys.dont_write_bytecode = True
    for sub in ("decomp/remeasure", "decomp/stage1"):
        p = str(REPO / sub)
        if p not in sys.path:
            sys.path.insert(0, p)
    import judge_wong as JW  # noqa: E402
    import judge_tong as JT  # noqa: E402
    import lib  # noqa: E402
    import roi as ROI  # noqa: E402
    MT = _load_file("rules_env_metrics_ro", REPO / "decomp" / "rules_env" / "metrics.py")
    return JW, JT, lib, ROI, MT


# ── mask · ROI (pure) ──────────────────────────────────────────────────────
def valid_mask(brain, f2valid, extvalid) -> np.ndarray:
    """Same definition as roi.valid_mask of the original pipeline — brain (> 0.5) ∩ f2valid ≥ 0.99 ∩ extvalid ≥ 0.99."""
    return (np.asarray(brain) > 0.5) & (np.asarray(f2valid) >= VALID_MIN) & (np.asarray(extvalid) >= VALID_MIN)


def common_mask(base: np.ndarray, valids: list[np.ndarray]) -> np.ndarray:
    """Common mask = base ∩ the valid masks of all series (intersection)."""
    out = np.asarray(base, bool).copy()
    for m in valids:
        out &= np.asarray(m, bool)
    return out


def assert_is_intersection(common: np.ndarray, base: np.ndarray, valids: list[np.ndarray]) -> None:
    """Fail if the common mask is not the intersection — checked voxel by voxel (a different method from the implementation)."""
    flat_b = np.asarray(base, bool).ravel()
    flat_v = [np.asarray(v, bool).ravel() for v in valids]
    flat_c = np.asarray(common, bool).ravel()
    for i in range(flat_c.size):
        want = flat_b[i] and all(v[i] for v in flat_v)
        if bool(flat_c[i]) != bool(want):
            raise AssertionError(f"공통 마스크가 교집합이 아님: 화소 {i} 기대 {want} 실제 {bool(flat_c[i])}")


def label_stats(maps: dict[str, np.ndarray], labels: np.ndarray, mask: np.ndarray, n_labels: int = N_LABELS):
    """For each label 1..n, the number of voxels inside mask and the map means (zero values included). labels · maps have the same shape (or are 1-D of the same length)."""
    cnt = np.zeros(n_labels, int)
    means = {k: np.full(n_labels, np.nan) for k in maps}
    lab = np.asarray(labels).astype(int)
    for i in range(1, n_labels + 1):
        sel = mask & (lab == i)
        cnt[i - 1] = int(sel.sum())
        if cnt[i - 1]:
            for k, v in maps.items():
                means[k][i - 1] = float(np.asarray(v)[sel].mean())
    return cnt, means


def unit_table(cnt: np.ndarray, means: dict[str, np.ndarray], label_units: list[str], unit_order: list[str], min_n: int = 1) -> dict:
    """Labels → 27 ROI units (left-right mean, same rule as ROI.unit_table) — labels with n < min_n are dropped. Value of a ROI unit = simple mean of the surviving label values."""
    out = {}
    for u in unit_order:
        labs = [i for i, nm in enumerate(label_units, start=1) if nm == u]
        ok = [i for i in labs if cnt[i - 1] >= min_n]
        row = {"라벨": labs, "화소": int(sum(cnt[i - 1] for i in labs))}
        for k, v in means.items():
            vals = [v[i - 1] for i in ok if np.isfinite(v[i - 1])]
            row[k] = float(np.mean(vals)) if vals else None
        out[u] = row
    return out


# ── scales · retest SD (same formulas as the original code — verified after copying by reproducing the e4 numbers) ─────────────
SCALES = ("raw_ndi", "x", "raw_fiso", "logit_fiso", "y", "odi")


def scale_values(roi_res: dict, scale: str, lib, table: str = "주") -> dict[str, float]:
    out = {}
    for u, row in roi_res[table].items():
        v = [row.get(k) for k in ("NDI", "FWF", "ODI")]
        if any(a is None or not math.isfinite(a) for a in v):
            continue
        n, f, o = v
        if scale == "raw_ndi":
            out[u] = float(n)
        elif scale == "raw_fiso":
            out[u] = float(f)
        elif scale == "odi":
            out[u] = float(o)
        elif scale == "logit_fiso":
            ff = float(np.clip(f, lib.CLIP, 1 - lib.CLIP))
            out[u] = float(np.log(ff / (1 - ff)))
        else:
            xy, _ = lib.coords(np.array([n]), np.array([f]), np.array([o]))
            out[u] = float(xy[0, 0] if scale == "x" else xy[0, 1])
    return out


def s_rt_corrected(ser: dict, repeats: dict) -> tuple[float | None, int]:
    e, k = [], 0
    for r, o in repeats.items():
        if r in ser and o in ser:
            us = sorted(set(ser[r]) & set(ser[o]))
            d = np.array([ser[r][u] - ser[o][u] for u in us], float)
            if len(d):
                e.append(d - d.mean())
                k += 1
    if not e:
        return None, 0
    e = np.concatenate(e)
    df = len(e) - k
    return (math.sqrt(float(np.sum(e ** 2)) / (2 * df)), df) if df > 0 else (None, 0)


def grouped_loo_offsets(d: dict) -> dict:
    groups = {}
    for (g, u), v in d.items():
        groups.setdefault(g, {})[u] = v
    out = {}
    for g, uv in groups.items():
        for u in uv:
            others = [v for w, v in uv.items() if w != u]
            out[(g, u)] = float(np.median(others)) if others else float("nan")
    return out


def linear_flags(data: dict, JW, ci: int) -> dict:
    """Same rule as judge_wong.judge — whether each participant × ROI unit is "linear" (coordinate ci: 0 x · 1 y · 2 ODI). data = {sub: {series: {unit: (x, y, ODI)}}}."""
    out = {}
    for sb, ser in sorted(data.items()):
        units = sorted(set.intersection(*[set(ser[f"TE{t}"]) for t in JW.TES]))
        srt, nd = JW.s_rt(ser, ci)
        flags = {}
        for u in units:
            tt = np.array(JW.TES, float)
            vv = np.array([ser[f"TE{int(t)}"][u][ci] for t in tt])
            f = JW.fit_unit(tt, vv)
            flags[u] = bool(f["curvature"] <= 2 * math.sqrt(2) * srt)
        out[sb] = dict(s_rt=srt, n_diffs=nd, flags=flags)
    return out


def analyze(roi: dict, mods, B: int = 2000) -> dict:
    """roi = {sub: {series: roi json (main table)}} → linearity · common-shift comparison of TE pairs. The same code is used for the original ROIs and the new ROIs."""
    JW, JT, lib, ROI, MT = mods
    data = {sb: {s: JT.unit_coords(r) for s, r in ser.items()} for sb, ser in roi.items()}
    res = {"linearity": {}, "judge_wong_overall": None, "odi_range": {}, "pairs": {}}
    # linearity
    jj = JW.judge(data)
    res["judge_wong_overall"] = jj["overall"]
    for co, ci in (("x", 0), ("y", 1), ("odi", 2)):
        fl = linear_flags(data, JW, ci)
        allf = [v for sb in fl for v in fl[sb]["flags"].values()]
        res["linearity"][co] = dict(share=float(np.mean(allf)), n_linear=int(sum(allf)), n=len(allf),
                                    by_subject={sb: dict(share=float(np.mean(list(v["flags"].values()))), n=len(v["flags"]), s_rt=v["s_rt"],
                                                         n_diffs=v["n_diffs"], n_linear=int(sum(v["flags"].values()))) for sb, v in fl.items()},
                                    flags={sb: v["flags"] for sb, v in fl.items()})
    for co in ("x", "y"):                           # confirms the share matches the judging code
        assert abs(res["linearity"][co]["share"] - jj["overall"][co]["linear_ratio"]) < 1e-12, co
    res["odi_range"] = {sb: dict(te_range_median=jj["by_subject"][sb]["ODI"]["te_range_median"],
                                 repeat_abs_diff_median=jj["by_subject"][sb]["ODI"]["repeat_abs_diff_median"]) for sb in jj["by_subject"]}
    # common-shift comparison
    import itertools
    ser_sc = {sc: {sb: {s: scale_values(r, sc, lib) for s, r in ser.items()} for sb, ser in roi.items()} for sc in SCALES}
    sig = {sc: {sb: s_rt_corrected(ser_sc[sc][sb], JW.REPEATS) for sb in roi} for sc in SCALES}
    res["s_rt_corrected"] = {sc: {sb: dict(s=sig[sc][sb][0], df=sig[sc][sb][1]) for sb in roi} for sc in SCALES}
    for ta, tb in itertools.combinations(TES, 2):
        P = {}
        for sc in SCALES:
            d, s_ = {}, {}
            for sb, se in ser_sc[sc].items():
                for u in set(se[f"TE{ta}"]) & set(se[f"TE{tb}"]):
                    d[(sb, u)] = se[f"TE{tb}"][u] - se[f"TE{ta}"][u]
                    s_[(sb, u)] = sig[sc][sb][0]
            off = grouped_loo_offsets(d)
            P[sc] = dict(dc={k: v - off[k] for k, v in d.items()}, s=s_)
        row = {sc: MT.ors(P[sc]["dc"], P[sc]["s"], 1.96, loo=False)["share"] for sc in SCALES}
        row["n_units"] = len(P["x"]["dc"])
        for a, b in (("x", "raw_ndi"), ("y", "logit_fiso")):
            cl = {k: k[0] for k in P[a]["dc"]}
            row[f"{a}-{b}"] = MT.ors_diff(P[a]["dc"], P[a]["s"], P[b]["dc"], P[b]["s"], 1.96, cl, B=B, seed=0, loo=False)
        res["pairs"][f"TE{ta}-TE{tb}"] = row
    sm = {}
    for sb, se in ser_sc["raw_ndi"].items():
        us = sorted(set(se["TE62"]) & set(se["TE132"]))
        r = MT.scale_models([se["TE62"][u] for u in us], [se["TE132"][u] - se["TE62"][u] for u in us])
        sm[sb] = dict(a=r["a"], c=r["c"], ss_raw=r["ss_raw"], ss_logit=r["ss_logit"], n=len(us))
    res["scale_models_62_132"] = sm
    return res
