"""Read-only loaders — call the functions of the repository judge code (reading roi.json only, without bypassing the guards) and build arrays. Post hoc."""
import sys, json, pathlib, math
sys.dont_write_bytecode = True
import numpy as np
REPO = pathlib.Path("<repo>")
WORK = pathlib.Path("data/remeasure")
for p in ("decomp/remeasure", "decomp/stage1", "decomp/fixed"):
    sys.path.insert(0, str(REPO / p))
import judge_tong as JT   # noqa
import judge_wong as JW   # noqa
import rconfig as R       # noqa
import analysis as AN     # noqa

CENT = JT.CENTERS
SUBS_T = R.TONG_SUBJECTS
SUBS_W = R.WONG_SUBJECTS
TES = JW.TES

def load_tong():
    """-> units(list), V[p,c,u,k] (c10=c10r1), REP[p,r,u,k] (c10r1..r3), k = x,y,ODI ; NaN = no value"""
    d = {}
    for sb in SUBS_T:
        for ses in R.TONG_SESSIONS:
            wd = WORK / "tong" / f"{sb}_{ses}"
            assert (wd / "DONE.json").exists(), wd
            d[(sb, ses)] = JT.unit_coords(json.loads((wd / "roi.json").read_text(encoding="utf-8")))
    units = sorted({u for v in d.values() for u in v})
    assert len(units) == 27, len(units)
    V = np.full((3, 10, 27, 3), np.nan); REP = np.full((3, 3, 27, 3), np.nan)
    for i, sb in enumerate(SUBS_T):
        for c, cen in enumerate(CENT):
            for u, row in d[(sb, f"ses-{cen}r1")].items():
                V[i, c, units.index(u)] = row
        for r, ses in enumerate(JT.REPEATS):
            for u, row in d[(sb, ses)].items():
                REP[i, r, units.index(u)] = row
    return units, V, REP

def load_wong():
    data, own, miss = JW.load.__wrapped__(WORK) if hasattr(JW.load, "__wrapped__") else _wong_load()
    return data, own

def _wong_load():
    data, own = {}, {}
    for sb in SUBS_W:
        wd = WORK / "wong" / sb
        assert (wd / "DONE.json").exists(), wd
        own[sb] = set(json.loads((wd / "DONE.json").read_text(encoding="utf-8")).get("따로_정합", []))
        for s in R.WONG_SERIES:
            p = (wd / f"own_{s}" if s in own[sb] else wd) / f"roi_{s}.json"
            if p.exists():
                data.setdefault(sb, {})[s] = JT.unit_coords(json.loads(p.read_text(encoding="utf-8")))
    return data, own, []

def wong_arrays():
    data, own, _ = _wong_load()
    units = sorted(set.intersection(*[set(data[sb][f"TE{t}"]) for sb in SUBS_W for t in TES]))
    # ROI units used in the linearity judgment = units present at all 8 TEs (same as the original code, per-participant intersection)
    allu = sorted({u for sb in SUBS_W for s in data[sb].values() for u in s})
    X = np.full((3, 8, len(allu), 3), np.nan); RP = np.full((3, 2, len(allu), 3), np.nan)
    for i, sb in enumerate(SUBS_W):
        for j, t in enumerate(TES):
            for u, v in data[sb][f"TE{t}"].items():
                X[i, j, allu.index(u)] = v
        for j, s in enumerate(("TE62R2", "TE132R2")):
            if s in data[sb]:
                for u, v in data[sb][s].items():
                    RP[i, j, allu.index(u)] = v
    return allu, X, RP, data, own
