"""Exploratory (extension) — how much the linear share depends on the change in the noise threshold (s_rt): (1) median of the per-unit curvature term |c|·35², (2) the linear share with the threshold fixed at "the s_rt of the original ROIs".
A descriptive analysis not in RULES.md — added after seeing the result (s_rt grows under the common mask) (see the RULES.md change record)."""
import json, sys, pathlib, math
import numpy as np
sys.dont_write_bytecode = True
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import mte_lib as L
mods = L.repo_modules(); JW, JT, lib, ROI, MT = mods
OUT = L.HERE / "out"
def load(v):
    return {sb: {s: json.loads((OUT / f"roi_{v}" / sb / f"roi_{s}.json").read_text(encoding="utf-8")) for s in L.SERIES} for sb in L.SUBJECTS}
orig_an = json.loads((OUT / "orig_analysis.json").read_text(encoding="utf-8"))
res = {}
for v in ("COMMON", "REG_ONLY", "COMMON_FA", "COMMON_min1"):
    data = {sb: {s: JT.unit_coords(r) for s, r in ser.items()} for sb, ser in load(v).items()}
    res[v] = {}
    for co, ci in (("x", 0), ("y", 1), ("odi", 2)):
        curv, hits = [], []
        for sb, ser in data.items():
            units = sorted(set.intersection(*[set(ser[f"TE{t}"]) for t in JW.TES]))
            s0 = orig_an["linearity"][co]["by_subject"][sb]["s_rt"]
            for u in units:
                f = JW.fit_unit(np.array(JW.TES, float), np.array([ser[f"TE{t}"][u][ci] for t in JW.TES]))
                curv.append(f["curvature"]); hits.append(f["curvature"] <= 2 * math.sqrt(2) * s0)
        res[v][co] = dict(median_curvature=float(np.median(curv)), share_with_original_s_rt=float(np.mean(hits)), n=len(curv))
# the same values for the original ROIs
data0 = {}
for sb in L.SUBJECTS:
    own = set(json.loads((L.WORK / "wong" / sb / "DONE.json").read_text(encoding="utf-8"))["따로_정합"])
    data0[sb] = {s: JT.unit_coords(json.loads((L.WORK / "wong" / sb / (f"own_{s}" if s in own else "") / f"roi_{s}.json").read_text(encoding="utf-8"))) for s in L.SERIES}
res["ORIGINAL"] = {}
for co, ci in (("x", 0), ("y", 1), ("odi", 2)):
    curv, hits = [], []
    for sb, ser in data0.items():
        s0 = orig_an["linearity"][co]["by_subject"][sb]["s_rt"]
        for u in sorted(set.intersection(*[set(ser[f"TE{t}"]) for t in JW.TES])):
            f = JW.fit_unit(np.array(JW.TES, float), np.array([ser[f"TE{t}"][u][ci] for t in JW.TES]))
            curv.append(f["curvature"]); hits.append(f["curvature"] <= 2 * math.sqrt(2) * s0)
    res["ORIGINAL"][co] = dict(median_curvature=float(np.median(curv)), share_with_original_s_rt=float(np.mean(hits)), n=len(curv))
(OUT / "extra_curvature.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
for v, r in res.items(): print(v, {c: (round(x["median_curvature"], 4), round(x["share_with_original_s_rt"], 3)) for c, x in r.items()})
