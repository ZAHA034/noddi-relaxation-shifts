"""Design checks for v22 (2026-12-02; answers to the independent design review F1-F3). Group values and the existing simulation only.
    python -I -B design_checks_v22.py        -> prints the tables and writes design_checks_v22.json next to this script

(1) Joint relaxation-only region for lesion cores (signal model, Eqs. 4 and 6): for each control intra-neurite T2 (70-95 ms) and control
    T2,in / T2,en ratio (1.0-2.2; prior 1.0-1.8), with the most favourable reported lesion values, lesion T1 x 1.56, proton density x 1.00,
    does relaxation alone reach BOTH the core logit deficit (95 % upper end, the less negative group) and the core intra-neurite b0 ratio
    (95 % upper end, the larger group)? Two conventions for the reported lesion values: «ratio» (stick x 0.77-1.02, ball x 2.1-3.4 of the
    control values) and «absolute» (stick 63-84 ms, ball 110-177 ms; Lampinen 2019 table 4 via the literature notes and s4cfg).
(2) Fitter-level intra-neurite b0 ratio of the simulated lesions (rev_v19/lesion_snr_sim/out/results.json; AMICO fits of the plan fixed
    before that run): R_in,fit = b0_L (1 - FWF_L) NDI_L / (b0_N (1 - FWF_N) NDI_N), b0 from the generator parameters (T2,iso 1000 ms,
    TR infinite, equal proton density), against the true ratio (1 - f_L) nu_L e^(-TE/T2in,L) / (same for NAWM).
"""
import sys
sys.dont_write_bytecode = True
import json, math, pathlib

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
B0T = (ROOT / "adni_results/posthoc_b0.md").read_text(encoding="utf-8")
SIM = json.loads((ROOT / "lesion_snr_sim/out/results.json").read_text(encoding="utf-8"))
TE, TR = 71.0, 3400.0


def core_bounds():
    """less negative 95 % upper end of the core Delta, larger 95 % upper end of the core R_in, over the two groups"""
    d_up, r_up = -9.0, 0.0
    for g in ("G1", "G2"):
        blk = B0T.split(f"Group {g} (median TE")[1].split("\nGroup ")[0]
        for ln in blk.splitlines():
            c = [x.strip() for x in ln.strip("|").split("|")]
            if len(c) < 6 or c[0] != "core":
                continue
            lo, hi = (float(x) for x in c[5].strip("[]").split(","))
            if c[3].startswith("Delta"):
                d_up = max(d_up, hi)
            if c[3].startswith("log R_in"):
                r_up = max(r_up, math.exp(hi))
    return d_up, r_up


def sat(t1):
    return 1 - math.exp(-TR / t1)


def joint_region():
    d_up, r_up = core_bounds()
    out = dict(core_delta_upper=d_up, core_rin_upper=r_up, conventions={})
    for conv in ("ratio", "absolute"):
        feas = []
        for i in range(26):
            t2inc = 70.0 + i
            for j in range(25):
                r = 1.0 + 0.05 * j
                t2enc = t2inc / r
                for t1c in (850.0, 1100.0):
                    c = sat(1.56 * t1c) / sat(t1c)                    # proton density x 1.00, T1 x 1.56
                    s, b = (0.77 * t2inc, 3.4 * t2enc) if conv == "ratio" else (63.0, 177.0)
                    rin = c * math.exp(-TE * (1 / s - 1 / t2inc))
                    dl = TE * ((1 / b - 1 / t2enc) - (1 / s - 1 / t2inc))
                    if rin <= r_up and dl <= d_up:
                        feas.append(dict(t2in_c=t2inc, ratio=round(r, 2), t2en_c=round(t2enc, 1), t1_c=t1c, rin=round(rin, 3), delta=round(dl, 3)))
        out["conventions"][conv] = dict(n=len(feas), n_within_prior=sum(f["ratio"] <= 1.8 for f in feas),
                                        min_t2in_c=min((f["t2in_c"] for f in feas), default=None),
                                        min_ratio=min((f["ratio"] for f in feas), default=None))
    return out


def b0(p):
    return (1 - p["f"]) * (p["nu"] * math.exp(-TE / p["t2in"]) + (1 - p["nu"]) * math.exp(-TE / p["t2en"])) + p["f"] * math.exp(-TE / 1000.0)


def sin_true(p):
    return (1 - p["f"]) * p["nu"] * math.exp(-TE / p["t2in"])


def fitter_rin():
    P, F = SIM["meta"]["params"], SIM["fitted"]
    rows = []
    for sc in ("L1", "L2", "L3", "L3b", "L4", "L4b", "L5", "L5b", "L6"):
        for nu in ("0.46", "0.6"):
            pa, pl = P["A"][nu], P[sc][nu]
            row = dict(scenario=sc, nu=float(nu), true=sin_true(pl) / sin_true(pa), dpar=pl["dpar"], f=pl["f"], fit={})
            for arm in ("nf", "R12", "R6", "R4"):
                c = F[arm][sc][f"nu{nu}"]
                row["fit"][arm] = (b0(pl) * (1 - c["fwf_roi_lesion"]) * c["ndi_roi_lesion"]) / (b0(pa) * (1 - c["fwf_roi_nawm"]) * c["ndi_roi_nawm"])
                row.setdefault("dlogit", {})[arm] = c["dlogit_ndi"]
            rows.append(row)
    return rows


def main():
    jr = joint_region()
    fr = fitter_rin()
    print(f"core 95 % upper ends: Delta {jr['core_delta_upper']:.4f}, R_in {jr['core_rin_upper']:.4f}")
    for conv, v in jr["conventions"].items():
        print(f"  {conv:8s}: combinations reaching both {v['n']}, within the prior ratio <= 1.8: {v['n_within_prior']}, "
              f"smallest control T2,in {v['min_t2in_c']}, smallest ratio {v['min_ratio']}")
    print("fitter-level R_in (true; nf / R12 / R6 / R4):")
    for r in fr:
        print(f"  {r['scenario']:4s} nu {r['nu']:.2f} dpar {r['dpar']:.2f} f {r['f']:.2f}: true {r['true']:.3f}; "
              + " / ".join(f"{r['fit'][a]:.3f}" for a in ("nf", "R12", "R6", "R4")))
    relax_only = [r for r in fr if r["scenario"] in ("L2", "L3", "L3b", "L4", "L4b", "L5", "L5b")]
    lo = min(min(r["fit"].values()) for r in relax_only)
    print(f"lowest fitted R_in of any relaxation-only scenario (with or without free water or diffusivity change), any arm: {lo:.3f}")
    (HERE / "design_checks_v22.json").write_text(json.dumps(dict(joint_region=jr, fitter_rin=fr, lowest_relax_only_fit=lo), indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
