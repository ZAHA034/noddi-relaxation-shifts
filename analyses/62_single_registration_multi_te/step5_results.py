"""out/*.json → RESULTS.md · runtime.json (every number in the tables is taken unchanged from a JSON field)."""
import json, pathlib, sys
sys.dont_write_bytecode = True
O = pathlib.Path(__file__).resolve().parent / "out"
S = json.loads((O / "summary.json").read_text()); X = json.loads((O / "extra_curvature.json").read_text())
SV = json.loads((O / "step3_survival.json").read_text()); RG = json.loads((O / "registration.json").read_text())
f = lambda v, n=3: "—" if v is None else f"{v:.{n}f}"
V = ["ORIGINAL", "COMMON", "REG_ONLY", "COMMON_FA", "COMMON_min1"]
L = ["# RESULTS — 다중 TE 공통 복셀 재분석 (사후 · 탐색)", "",
     "모든 수는 `out/summary.json`(필드 경로 `<변형>.…`), `out/step3_survival.json`, `out/registration.json`, `out/extra_curvature.json` 에서 옮겼다. 변형: ORIGINAL = 저장된 원 결과(계열마다 자기 FA 로 정합 · 계열별 마스크), COMMON = 주(단일 강체 정합 + 공통 마스크 + 라벨 최소 10 화소), REG_ONLY = 단일 정합 · 계열별 마스크(S1), COMMON_FA = COMMON ∩ FA > 0.2(S2), COMMON_min1 = COMMON · 라벨 최소 1 화소(S3).", "",
     "## 정합 대조 · 점검 (`registration.json`)", "", "| 참가자 | C1 자기 자신 최대 변위(화소) | C2 2 화소 이동 복원 | 통과 | 계열→기준 최대 변위 범위(화소) | A2 통과(역변환 ≤ 0.25) | A3 통과(NCC 개선) |", "|---|---|---|---|---|---|---|"]
for sb, r in RG.items():
    c = r["controls"]; ser = [v for v in r["series"].values() if v]
    md = [v["max_disp_vox"] for v in ser]
    L.append(f"| {sb} | {f(c['C1_self_max_disp_vox'])} ({'통과' if c['C1_pass'] else '**실패**'}) | {f(c['C2_shift2_max_disp_vox'])} ({'통과' if c['C2_pass'] else '실패'}) | {'통과' if c['pass'] else '**정렬 미검증**'} | {f(min(md),2)}–{f(max(md),2)} | {sum(v['A2_pass'] for v in ser)}/{len(ser)} | {sum(v['A3_pass'] for v in ser)}/{len(ser)} |")
L += ["", "FA 하류 점검(기술, 공통 마스크 화소에서 계열 FA 대 TE62 FA 의 r; `step3_survival.json: alignment_B_fa.<sub>.<계열>.{r_new, r_orig_route}`): 9 계열 평균 — " +
      "; ".join(f"{sb}: 새 {sum(v['r_new'] for v in a.values())/len(a):.3f} · 원 경로 {sum(v['r_orig_route'] for v in a.values())/len(a):.3f}" for sb, a in SV["alignment_B_fa"].items()), "",
      "## 공통 마스크 생존 (`step3_survival.json: by_subject`)", "", "| 참가자 | 골격∩라벨 화소(B) | 공통 화소 | (TE62 유효 − 공통) | 라벨 생존(주 / 최소 1) | 단위 생존(주) |", "|---|---|---|---|---|---|"]
for sb, v in SV["by_subject"].items():
    L.append(f"| {sb} | {v['B_voxels']} | {v['common_voxels']} | {v['removed_by_common_vs_ref_valid']} | {v['labels_alive']['COMMON']} / {v['labels_alive']['COMMON_min1']} (of 48) | {v['units_alive']['COMMON']} (of 27) |")
L += ["", "## (a) TE 직선 몫 — 사후 (x · y) / 탐색 (ODI)", "", "| 변형 | x | y | ODI(확장) | x 참가자별 | s_rt(x) 참가자별 | 단위 뒤바뀜 x(직선→곡선 / 곡선→직선) | 곡률 중앙값 x | x 몫(문턱 = 원 s_rt) |", "|---|---|---|---|---|---|---|---|---|"]
for v in V:
    s = S[v]; l = s["linear"]; fl = s.get("flips_vs_original", {}).get("x")
    L.append(f"| {v} | {f(l['x']['share'])} ({l['x']['n_linear']}/{l['x']['n']}) | {f(l['y']['share'])} ({l['y']['n_linear']}/{l['y']['n']}) | {f(l['odi']['share'])} ({l['odi']['n_linear']}/{l['odi']['n']}) | "
             f"{' / '.join(f(l['x']['by_subject'][k]) for k in sorted(l['x']['by_subject']))} | {' / '.join(f(l['x']['s_rt'][k],4) for k in sorted(l['x']['s_rt']))} | "
             f"{'—' if not fl else str(fl['linear_to_curved'])+' / '+str(fl['curved_to_linear'])} | {f(X[v]['x']['median_curvature'],4)} | {f(X[v]['x']['share_with_original_s_rt'])} |")
L += ["", "필드: `<변형>.linear.{x,y,odi}.{share,n_linear,n,by_subject,s_rt}`, `<변형>.flips_vs_original.x`, `extra_curvature.json.<변형>.x.{median_curvature,share_with_original_s_rt}`. y 의 s_rt · 곡률 · 뒤바뀜, ODI 는 같은 파일의 같은 필드. ODI 의 TE 범위 / 반복 차 중앙값(참가자별): " +
      "; ".join(f"{v}: " + " / ".join(f(S[v]['odi_range_over_repeat'][k], 2) for k in sorted(S[v]['odi_range_over_repeat'])) for v in V) + " (`<변형>.odi_range_over_repeat`).", "",
      "## (b) 62–132 ms 공통 이동 비교 — 탐색", "", "| 변형 | raw NDI 몫 | x 몫 | x − raw NDI [95 % 구간] | 62–132 외 27 쌍 중 구간이 0 아래 / 위 | 잔차 합 raw<logit 인 참가자 | logit FISO | y | y − logit FISO [구간] | n 단위 |", "|---|---|---|---|---|---|---|---|---|---|"]
for v in V:
    s = S[v]; sh = s["share_62_132"]; d = s["x_minus_raw"]; dy = s["y_minus_logit_fiso"]; o = s["other27_x_minus_raw"]
    L.append(f"| {v} | {f(sh['raw_ndi'])} | {f(sh['x'])} | {f(d['diff'])} [{f(d['lo'])}, {f(d['hi'])}] | {o['n_below0']} / {o['n_above0']} | {sum(1 for k in s['scale_models'].values() if k['raw_better'])}/3 | {f(sh['logit_fiso'])} | {f(sh['y'])} | {f(dy['diff'])} [{f(dy['lo'])}, {f(dy['hi'])}] | {s['n_units_62_132']} |")
L += ["", "필드: `<변형>.share_62_132.*`, `<변형>.x_minus_raw.{diff,lo,hi}`, `<변형>.other27_x_minus_raw.{n_below0,n_above0}`, `<변형>.scale_models.<sub>.{ss_raw,ss_logit}`, `<변형>.y_minus_logit_fiso`. 28 쌍 전부: `analysis_<변형>.json: pairs`.", ""]
(O.parent / "RESULTS.md").write_text("\n".join(L), encoding="utf-8")
t = {k: json.loads((O / k).read_text()) for k in ("runtime_step3.json",)}
w2 = sum(json.loads((O / n).read_text())["wall_s"] for n in ("runtime_step2_sub-01.json", "runtime_step2_sub-02_sub-03.json"))
(O.parent / "runtime.json").write_text(json.dumps(dict(step2_register_warp_wall_s=w2, step3_wall_s=t["runtime_step3.json"]["wall_s"], note="step1 ~3 s, step4 ~ few s; CPU only, FSL single-thread x4 processes"), indent=1))
print("\n".join(L))
