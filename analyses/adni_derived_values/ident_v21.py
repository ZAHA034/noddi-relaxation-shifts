"""v21: what relaxation alone would need, from the two group-level equations (post hoc, exploratory).   python -I -B ident_v21.py

Inputs (parsed, nothing typed by hand except the stated literature constants):
  rev_v19/adni_results/posthoc_b0.md  (frozen copy of the group-level post hoc b0 table, plan section 18-4): per scanner group and
      contrast, Delta (logit NDI, lesion minus NAWM) and log R_in (intra-neurite b0 signal ratio) with 95 % bootstrap intervals; TE, TR.
  rev_v19/adni_results/results.md     (frozen copy of the results stage): the reference-B extreme of the plan 10-5 band (-1.221).

Equations (manuscript Eqs. 4 and 6; compartments share proton density and T1, receive field cancelling):
  Delta    = dlogit(nu) + TE (dR2en - dR2in)
  log R_in = log(nu ratio) + log((1-f) ratio) + log c - TE dR2in,   c = proton-density ratio * T1-saturation ratio
Relaxation alone (nu and tissue fraction unchanged) therefore needs, for each c, a definite dR2in (from R_in) and dR2en (from Delta).

Outputs:
  floor   = lowest R_in that relaxation, proton density and T1 give without a change of nu or of the tissue fraction:
            strongest reported intra-neurite shortening (x 0.77) times the lowest c, for control intra-neurite T2 70, 82.5 and 95 ms
            (the prior range of Supplementary Section S2.2).
  corner  = for lesion cores at the reported extreme of intra-neurite shortening, the extra-neurite T2 that Delta then needs
            (control 82.5 / 52 ms), and the control extra-neurite T2 at or below which the most extreme reported lesion values
            (reference B, -1.221 at 52 ms) reach the core deficit.
  limit   = logit shift of an unlimited extra-neurite lengthening together with the x 0.77 intra-neurite shortening (control 82.5 / 52 ms).
  table   = needed intra-neurite T2 factor and extra-neurite T2 for every group and contrast over the c range (ident_v21.md).
Constants: proton-density ratio 1.00-1.23 (lit_v20/LIT_v20.md B6-B7: water content +6.3 %, synthetic MRI +23 % in MS plaques);
control T1 850-1100 ms and lesion T1 x 1.17-1.56 (deposit s4cfg: T1C_RANGE, L3_T1); reported lesion T2,in x 0.77-1.02 and
T2,en x 2.1-3.4 (s4cfg L3_IN, L3_EN; Lampinen 2019 table 4). Writes ident_v21.json and ident_v21.md next to this script.
"""
import sys
sys.dont_write_bytecode = True
import itertools, json, math, pathlib, re

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
TXT = (ROOT / "adni_results/posthoc_b0.md").read_text(encoding="utf-8")
RES = (ROOT / "adni_results/results.md").read_text(encoding="utf-8")

T2IN_C, T2EN_C = 82.5, 52.0      # reference B controls (Section 3.1)
T2IN_PRIOR = (70.0, 82.5, 95.0)  # prior range of Supplementary Section S2.2 and its centre value
PD = (1.00, 1.23)
T1C = (850.0, 1100.0)
T1M = (1.17, 1.56)
REP_IN = (0.77, 1.02)
REP_EN = (2.1, 3.4)


def te_tr():
    m = re.findall(r"median TE (\d+) ms; median TR (\d+) ms", TXT)
    assert len(m) == 2 and m[0] == m[1], "TE/TR lines changed"
    return float(m[0][0]), float(m[0][1])


TE, TR = te_tr()


def parse():
    out = {}
    for g in ("G1", "G2"):
        blk = TXT.split(f"Group {g} (")[1].split("Contrasts:")[0]
        for ln in blk.splitlines():
            if not ln.startswith("| ") or ln.startswith("| contrast"):
                continue
            c = [x.strip() for x in ln.strip("|").split("|")]
            con, n, qty, mean, iv = c[0], int(c[1]), c[3], float(c[4]), c[5]
            lo, hi = (float(x) for x in iv.strip("[]").split(","))
            key = {"log R_in (intra-neurite)": "lrin", "Delta (logit NDI, WMH minus NAWM)": "delta"}.get(qty)
            if key:
                out.setdefault((g, con), {"n": n})[key] = (mean, lo, hi)
    return out


def ref_b_extreme():
    m = re.findall(r"more extreme reference value (-?[0-9]+\.[0-9]+)", RES)
    assert m and len(set(m)) == 1, "reference-B extreme not found once"
    return float(m[0])


def sat(t1):
    return 1.0 - math.exp(-TR / t1)


def c_range():
    vals = [pd * sat(m * t1c) / sat(t1c) for pd, t1c, m in itertools.product(PD, T1C, T1M)] + list(PD)
    return min(vals), max(vals)


def shorten(t2c, fac=REP_IN[0]):
    return math.exp(-TE * (1 / (fac * t2c) - 1 / t2c))


def solve(lrin, delta, c, t2in_c=T2IN_C, t2en_c=T2EN_C):
    dr_in = (math.log(c) - lrin) / TE
    dr_en = dr_in + delta / TE
    r_in, r_en = 1 / t2in_c + dr_in, 1 / t2en_c + dr_en
    return (1 / r_in if r_in > 0 else math.inf) / t2in_c, (1 / r_en if r_en > 0 else math.inf)


def main():
    data = parse()
    cmin, cmax = c_range()
    floors = {t: shorten(t) * cmin for t in T2IN_PRIOR}
    js = {"TE": TE, "TR": TR, "c_min": cmin, "c_max": cmax, "pd": PD, "t1_control": T1C, "t1_factor": T1M,
          "rep_in": REP_IN, "rep_en": REP_EN, "t2in_prior": T2IN_PRIOR,
          "floor": {str(t): v for t, v in floors.items()}, "floor_lo": min(floors.values()), "floor_hi": max(floors.values()),
          "rows": {}}
    # corner for lesion cores and limits (control 82.5 / 52 ms)
    dr_in_rep = 1 / (REP_IN[0] * T2IN_C) - 1 / T2IN_C
    cores = [data[(g, "core")]["delta"][0] for g in ("G1", "G2")]
    core_d = min(cores, key=abs)                       # the smaller deficit of the two groups (lenient)
    r_en_needed = 1 / T2EN_C + core_d / TE + dr_in_rep
    js["core_corner_t2en_ms"] = 1 / r_en_needed
    js["core_delta_used"] = core_d
    rb = ref_b_extreme()
    diff_l = rb / TE + 1 / T2EN_C - 1 / T2IN_C         # (R2en - R2in) of the most extreme reported lesion
    js["ref_b_extreme"] = rb
    js["t2en_control_threshold_ms"] = 1 / (diff_l + 1 / T2IN_C - core_d / TE)
    js["limit_en_inf_with_in077"] = -TE / T2EN_C - TE * dr_in_rep
    js["limit_en_inf"] = -TE / T2EN_C
    grid = [cmin + (cmax - cmin) * k / 200 for k in range(201)]
    md = ["# v21: what relaxation alone would need (post hoc, exploratory; group values only)", "",
          f"TE {TE:.0f} ms, TR {TR:.0f} ms. c = proton-density ratio x T1-saturation ratio, {cmin:.3f}-{cmax:.3f}. "
          f"Floor of R_in without a change of neurite or tissue fraction: {min(floors.values()):.3f}-{max(floors.values()):.3f} "
          f"(control T2,in 70-95 ms; {floors[82.5]:.3f} at 82.5 ms).",
          f"Cores at T2,in x 0.77: extra-neurite T2 needed {js['core_corner_t2en_ms']:.0f} ms (control 52 ms); the most extreme reported lesion "
          f"reaches the core deficit if control T2,en <= {js['t2en_control_threshold_ms']:.1f} ms. Unlimited T2,en with T2,in x 0.77: "
          f"{js['limit_en_inf_with_in077']:.3f}; without: {js['limit_en_inf']:.3f}.", "",
          "| group | contrast | n | Delta | R_in (95 % interval) | vs floor | needed T2,in factor | needed T2,en (ms) |",
          "|---|---|---|---|---|---|---|---|"]
    for (g, con), d in sorted(data.items(), key=lambda kv: (kv[0][1], kv[0][0])):
        rin = [math.exp(x) for x in d["lrin"]]
        if rin[2] < js["floor_lo"]:
            where = "below at every control T2,in"
        elif rin[1] > js["floor_hi"]:
            where = "above at every control T2,in"
        else:
            where = "within the floor range"
        f_in = [solve(d["lrin"][0], d["delta"][0], c)[0] for c in grid]
        f_en = [solve(d["lrin"][0], d["delta"][0], c)[1] for c in grid]
        r = dict(g=g, contrast=con, n=d["n"], delta=d["delta"][0], rin=rin, where=where,
                 t2in_factor=[min(f_in), max(f_in)], t2en_ms=[min(f_en), max(f_en)])
        js["rows"][f"{g}|{con}"] = r
        md.append(f"| {g} | {con} | {d['n']} | {d['delta'][0]:.3f} | {rin[0]:.3f} ({rin[1]:.3f}-{rin[2]:.3f}) | {where} | "
                  f"{min(f_in):.2f}-{max(f_in):.2f} | {min(f_en):.0f}-{max(f_en):.0f} |")
    js["core_rin_hi_max"] = max(js["rows"][f"{g}|core"]["rin"][2] for g in ("G1", "G2"))
    (HERE / "ident_v21.json").write_text(json.dumps(js, indent=1), encoding="utf-8")
    (HERE / "ident_v21.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print("\n".join(md))


if __name__ == "__main__":
    main()
