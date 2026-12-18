"""summarize — stage2 JSON → out/SUMMARY.md (tables) + out/summary.json. The reading rules are those of RULES.md 5.5–5.6, unchanged.
    python -I -B summarize.py <out>
"""
import json, math, pathlib, sys
import numpy as np

out = pathlib.Path(sys.argv[1])
cells = {p.stem: json.loads(p.read_text()) for p in sorted((out / "stage2").glob("*.json"))}
f = lambda x, d=3: "—" if x is None or (isinstance(x, float) and math.isnan(x)) else f"{x:.{d}f}"
L = []
L.append("# 요약(사후 · post hoc; 가정 값) — 모든 수는 out/stage2/<칸>.json 의 해당 필드\n")
# ── (a)
L.append("## (a) 적합기 수준 S-M11 칸(D1, 균형, H0). 칸당 반복 수 = reps; 괄호 = MCSE\n")
L.append("| 시나리오 | v | SNR | reps | 분석 | 편향(명목 θ) | 포함률 | 기각률 | 평균 SE |")
L.append("|---|---|---|---|---|---|---|---|---|")
for cid, c in cells.items():
    if c["cell"]["kind"] != "A" or c["cell"]["group"] != "main":
        continue
    for k in ("M1", "M1c", "M2", "M3_te0", "M5a", "M5b"):
        m = c["metrics"][k]
        L.append(f"| {c['cell']['scen']} | {c['cell']['v']} | {int(c['cell']['snr'])} | {c['reps']} | {k} | {f(m['bias'])} ({f(m['bias_mcse'],4)}) | {f(m['coverage'],2)} ({f(m['coverage_mcse'],3)}) | {f(m['reject'],2)} ({f(m['reject_mcse'],3)}) | {f(m['mean_se'],4)} |")
# ── (b)
L.append("\n## (b) 둘째 TE 설계: 사람마다 TE→0 외삽 + 고정 사이트 항\n")
L.append("| base TE | SNR | 시나리오 | ΔTE | reps | 편향 | 포함률(명목) | 포함률(θ_cal) | 기각률 | 평균 구간 너비 | SE/경험SD |")
L.append("|---|---|---|---|---|---|---|---|---|---|---|")
bcells = {}
for cid, c in cells.items():
    ce = c["cell"]
    if ce["kind"] != "B" or ce["group"] != "main":
        continue
    bcells[(ce["base"], ce["snr"], ce["scen"])] = c
    for k in ("M2_firstTE", "X10", "X20", "X30", "X40", "X60"):
        m = c["metrics"][k]
        L.append(f"| {int(ce['base'])} | {int(ce['snr'])} | {ce['scen']} | {k} | {c['reps']} | {f(m['bias'])} ({f(m['bias_mcse'],4)}) | {f(m['coverage'],3)} ({f(m['coverage_mcse'],3)}) | {f(m['coverage_cal'],3)} | {f(m['reject'],2)} | {f(m['mean_width'],3)} ({f(m['width_mcse'],3)}) | {f(m['se_over_empsd'],2)} |")
# rule 5.6
L.append("\n## (b) 규칙 5.6 적용: 유효 간격(S2e · S2b 포함률 둘 다 ≥ 0.93) 중 S1e 평균 구간 너비 최소\n")
L.append("| base TE | SNR | 유효 ΔTE(S2e 포함률, S2b 포함률) | 최적 | 비고 |")
L.append("|---|---|---|---|---|")
opt = {}
for base in (70.0, 92.0):
    for snr in (10.0, 20.0, 40.0):
        try:
            c2e, c2b, c1e = (bcells[(base, snr, s)] for s in ("S2e", "S2b", "S1e"))
        except KeyError:
            continue
        valid, desc = [], []
        for k in ("X10", "X20", "X30", "X40", "X60"):
            a, b = c2e["metrics"][k]["coverage"], c2b["metrics"][k]["coverage"]
            amc, bmc = c2e["metrics"][k]["coverage_mcse"], c2b["metrics"][k]["coverage_mcse"]
            ok = a >= 0.93 and b >= 0.93
            desc.append(f"{k[1:]}: {a:.3f},{b:.3f}{'*' if ok else ''}")
            if ok:
                valid.append(k)
        note = ""
        if not valid:
            best = "no valid spacing"
        else:
            w = {k: np.array(c1e["metrics"][k]["width_by_rep"]) for k in valid}
            best = min(valid, key=lambda k: w[k].mean())
            ties = []
            for k in valid:
                if k == best:
                    continue
                d = w[k] - w[best]
                se = d.std(ddof=1) / math.sqrt(len(d))
                if d.mean() < 2 * se:
                    ties.append(k)
            note = ("tie with " + ",".join(ties)) if ties else ""
            note += f"; 너비 {w[best].mean():.3f}"
        opt[f"{int(base)}_{int(snr)}"] = best
        L.append(f"| {int(base)} | {int(snr)} | {'; '.join(desc)} | {best} | {note} |")
# ── checks
L.append("\n## 점검(잡음 없음 SNR = ∞; 칸당 10 반복)\n")
L.append("| 칸 | 분석 | 편향 | MCSE |")
L.append("|---|---|---|---|")
for cid, c in cells.items():
    if c["cell"]["group"] != "check":
        continue
    for k, m in c["metrics"].items():
        L.append(f"| {cid} | {k} | {f(m['bias'],4)} | {f(m['bias_mcse'],4)} |")
(out / "SUMMARY.md").write_text("\n".join(L), encoding="utf-8")
(out / "summary.json").write_text(json.dumps(dict(optimum_by_base_snr=opt), indent=1))
print("\n".join(L[-30:]))
