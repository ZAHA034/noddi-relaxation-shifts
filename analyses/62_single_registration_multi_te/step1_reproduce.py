"""RULES.md §1 — reproduce the original results from the original ROIs (stops on failure) + run the same analysis code on the original ROIs and save out/orig_analysis.json."""
import json, sys, pathlib
import numpy as np
sys.dont_write_bytecode = True
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import mte_lib as L
mods = L.repo_modules(); JW, JT, lib, ROI, MT = mods
roi = {}
for sb in L.SUBJECTS:
    own = set(json.loads(L.logread(L.WORK / "wong" / sb / "DONE.json", "own list").read_text(encoding="utf-8"))["따로_정합"])
    for s in L.SERIES:
        p = L.logread((L.WORK / "wong" / sb / (f"own_{s}" if s in own else "")) / f"roi_{s}.json", "original ROI")
        roi.setdefault(sb, {})[s] = json.loads(p.read_text(encoding="utf-8"))
A = L.analyze(roi, mods)
wj = json.loads(L.logread(L.WORK / "wong" / "judge" / "wong_judge.json", "stored judge").read_text(encoding="utf-8"))["main"]["overall"]
e4 = json.loads(L.logread(L.REPO / "decomp" / "results" / "rules_env" / "e4.json", "stored e4").read_text(encoding="utf-8"))
chk = dict(
  linear_x=(A["linearity"]["x"]["share"], wj["x"]["linear_ratio"]), linear_y=(A["linearity"]["y"]["share"], wj["y"]["linear_ratio"]),
  raw_62_132=(A["pairs"]["TE62-TE132"]["raw_ndi"], e4["wong"]["TE62-TE132"]["raw_ndi"]), x_62_132=(A["pairs"]["TE62-TE132"]["x"], e4["wong"]["TE62-TE132"]["x"]),
  diff_x_raw=(A["pairs"]["TE62-TE132"]["x-raw_ndi"]["diff"], e4["wong"]["TE62-TE132"]["x-raw_ndi"]["diff"]),
  lo=(A["pairs"]["TE62-TE132"]["x-raw_ndi"]["lo"], e4["wong"]["TE62-TE132"]["x-raw_ndi"]["lo"]), hi=(A["pairs"]["TE62-TE132"]["x-raw_ndi"]["hi"], e4["wong"]["TE62-TE132"]["x-raw_ndi"]["hi"]),
  diff_y_logitfiso=(A["pairs"]["TE62-TE132"]["y-logit_fiso"]["diff"], e4["wong"]["TE62-TE132"]["y-logit_fiso"]["diff"]),
  ss_raw_sub01=(A["scale_models_62_132"]["sub-01"]["ss_raw"], e4["wong_scale_models_62_132"]["sub-01"]["ss_raw"]),
  ss_logit_sub03=(A["scale_models_62_132"]["sub-03"]["ss_logit"], e4["wong_scale_models_62_132"]["sub-03"]["ss_logit"]))
bad = {k: v for k, v in chk.items() if abs(v[0] - v[1]) > 1e-9}
# compare all 28 pairs with e4
for k, row in e4["wong"].items():
    for sc in L.SCALES:
        if abs(A["pairs"][k][sc] - row[sc]) > 1e-9: bad[f"{k}/{sc}"] = (A["pairs"][k][sc], row[sc])
    for dd in ("x-raw_ndi", "y-logit_fiso"):
        for f in ("diff", "lo", "hi"):
            if abs(A["pairs"][k][dd][f] - row[dd][f]) > 1e-9: bad[f"{k}/{dd}/{f}"] = (A["pairs"][k][dd][f], row[dd][f])
out = dict(check=chk, mismatches=bad, ok=not bad)
(L.HERE / "out" / "step1_reproduce_check.json").write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf-8")
(L.HERE / "out" / "orig_analysis.json").write_text(json.dumps(A, indent=1, ensure_ascii=False, default=float), encoding="utf-8")
print(json.dumps(out, ensure_ascii=False, indent=1))
sys.exit(0 if not bad else 1)
