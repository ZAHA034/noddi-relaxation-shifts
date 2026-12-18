"""make_table — markdown table rows from out/results.json (nu 0.46)."""
import json, sys
R = json.load(open(sys.argv[1]))
nu = "0.46"
def f(k, te): return R["fitted"][f"{k}|TE{te}|nu{nu}"]
def a(k, te): return R["algebra"].get(f"{k}|TE{te}|nu{nu}")
def ra(k, te): return R["ratios"].get(f"{k}|TE{te}|nu{nu}", {}).get("ratio_to_T2_both")
def row(name, size, src, ks):
    # ks: list of scenario keys (range over them)
    def rng(fn):
        vs = [fn(k, te) for k in ks for te in (70, 100)]
        return vs
    out = []
    for te in (70, 100):
        pass
    def cell(fn, fmt="{:+.3f}"):
        s = []
        for te in (70, 100):
            vs = [fn(k, te) for k in ks]
            vs = [v for v in vs if v is not None]
            if not vs: s.append("n/a"); continue
            lo, hi = min(vs), max(vs)
            s.append(fmt.format(lo) if abs(hi - lo) < 5e-4 else fmt.format(lo) + ".." + fmt.format(hi))
        return " / ".join(s)
    alg = cell(lambda k, te: a(k, te)["dndi"] if a(k, te) else None)
    nf = cell(lambda k, te: f(k, te)["noisefree"]["dndi"])
    s20 = cell(lambda k, te: f(k, te)["snr20"]["dndi"])
    rnf = cell(lambda k, te: (ra(k, te) or {}).get("noisefree") if k != "T2_both" else 1.0, "{:.2f}")
    r20 = cell(lambda k, te: (ra(k, te) or {}).get("snr20") if k != "T2_both" else 1.0, "{:.2f}")
    print(f"| {name} | {size} | {src} | {alg} | {nf} | {s20} | {rnf} | {r20} | `{ks[0]}`{'…' if len(ks)>1 else ''} |")
r = lambda t, tag, ratios: [f"{t}_TR{tr}_r{x:.3f}" for tr in tag for x in ratios]
print("| perturbation | size | source of size | algebra ΔNDI (TE70 / TE100) | fit ΔNDI noise-free | fit ΔNDI SNR 20 | ratio to T2 ref, noise-free | ratio, SNR 20 | scenario key |")
print("|---|---|---|---|---|---|---|---|---|")
row("T2 both compartments (reference)", "+9.84 %", "manuscript 4.1", ["T2_both"])
row("T2 extra-neurite only", "+9.84 %", "manuscript 4.1", ["T2_en"])
row("T2 intra-neurite only", "+9.84 %", "manuscript 4.1", ["T2_in"])
row("d∥ true 1.53 (fit 1.7)", "−10 %", "assumed", ["DPAR_m10"])
row("d∥ true 1.36", "−20 %", "assumed", ["DPAR_m20"])
row("d∥ true 1.87", "+10 %", "assumed", ["DPAR_p10"])
row("PD extra-neurite", "+5 %", "assumed", ["PD_5"])
row("PD extra-neurite", "+10 %", "assumed", ["PD_10"])
row("d_iso true 2.5 (fit 3.0)", "−17 %", "assumed", ["DISO_25"])
for tr in (3600, 10215):
    row(f"T1 both tissue compartments, TR {tr/1000:g} s (3 T1 orderings)", "+4.41 %", "supplement S2.2", r("T1_both", [tr], (1/1.3, 1.0, 1.3)))
    row(f"T1 extra-neurite only, TR {tr/1000:g} s (3 orderings)", "+4.41 %", "supplement S2.2", r("T1_en", [tr], (1/1.3, 1.0, 1.3)))
