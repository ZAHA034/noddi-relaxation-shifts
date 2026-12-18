"""Relaxation sensitivity of single-echo-time NODDI differences: the sensitivity value, the intra-neurite b0 equation and the region of
relaxation values that alone would reach an observed within-person contrast.

The two equations (manuscript Eqs. 4 and 6), for a lesion L against reference tissue N at one TE, compartments sharing proton density
and T1, the receive gain the same in both tissues, neurite and tissue fractions unchanged (relaxation alone):

    Delta    = logit NDI_L - logit NDI_N = TE [(R2,en,L - R2,en,N) - (R2,in,L - R2,in,N)]                       (4)
    R_in     = S_in,L / S_in,N = c exp(-TE (R2,in,L - R2,in,N)),   c = proton-density ratio x T1-saturation ratio   (6)

with S_in = b0 (1 - FISO) NDI. A shorter lesion intra-neurite T2 makes Delta more negative and R_in smaller; a longer lesion
extra-neurite T2 makes Delta more negative and leaves R_in alone; a longer lesion T1 and a smaller proton-density ratio make R_in
smaller. So, for given control values, relaxation alone comes closest to an observed (Delta, R_in) at one corner of the reported lesion
values: the shortest intra-neurite T2, the longest extra-neurite T2, the longest T1 and the smallest proton-density ratio.
`joint_region` searches the control values (intra-neurite T2, intra/extra ratio, T1) at that corner and reports whether any control
setting inside the prior range reaches both observed upper ends at once.

Two conventions for the reported lesion compartmental T2 are kept, because the literature gives lesion values from one study and
control values from another: «ratio» (lesion values as multiples of the control values) and «absolute» (lesion values in ms). The
reading uses the more lenient of the two.

Run as a script for a quick table:
    python relaxsens.py sensitivity --ndi-controls 0.60 --ndi-patients 0.57 --te 91
    python relaxsens.py joint --delta-upper -1.386 --rin-upper 0.630 --te 71 --tr 3400
The b0 equation compares two tissues of one scan (within a person). Between people the receive gain and scanner scaling differ;
do not use R_in between groups without a reference-region normalization.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import sys

sys.dont_write_bytecode = True

# Prior and reported values used in the manuscript (Supplementary Section S2.2 and Section 4.1). Times in ms.
PRIOR = dict(
    t2in_control=(70.0, 95.0),          # control intra-neurite T2
    ratio_control=(1.0, 1.8),           # control intra- over extra-neurite T2
    t1_control=(850.0, 1100.0),         # control T1 of the tissue compartments
    t1_factor=(1.17, 1.56),             # lesion T1 over control T1
    pd_ratio=(1.00, 1.23),              # lesion proton density over control
)
REPORTED = dict(
    ratio=dict(stick=(0.77, 1.02), ball=(2.1, 3.4)),            # multiples of the control intra- and extra-neurite T2
    absolute=dict(stick=(63.0, 84.0), ball=(110.0, 177.0)),     # lesion intra- and extra-neurite T2 in ms
)
CONTROL_CENTRE = dict(t2in=82.5, t2en=52.0)                     # control values of the manuscript (Section 3.1)


def logit(p: float) -> float:
    return math.log(p / (1.0 - p))


def sensitivity(d_logit: float, te_ms: float) -> float:
    """d/TE in s^-1: the difference in R2,en - R2,in that alone gives the logit difference d at TE."""
    return d_logit / te_ms * 1000.0


def t2en_equivalent(d_logit: float, te_ms: float, t2en_control: float = CONTROL_CENTRE["t2en"]):
    """Extra-neurite T2 of the patients (ms) that alone gives d at TE, the intra-neurite T2 unchanged; None if no finite T2 does."""
    r = 1.0 / t2en_control + d_logit / te_ms
    return 1.0 / r if r > 0 else None


def sat(t1_ms: float, tr_ms: float) -> float:
    return 1.0 - math.exp(-tr_ms / t1_ms)


def c_range(tr_ms: float, prior: dict = PRIOR) -> tuple:
    """Smallest and largest proton-density x T1-saturation ratio over the prior (lesion T1 also unchanged)."""
    vals = [pd * sat(m * t1c, tr_ms) / sat(t1c, tr_ms)
            for pd, t1c, m in itertools.product(prior["pd_ratio"], prior["t1_control"], prior["t1_factor"] + (1.0,))]
    return min(vals), max(vals)


def corner(convention: str, t2in_c: float, t2en_c: float, reported: dict = REPORTED) -> tuple:
    """Lesion (intra, extra) T2 most favourable to relaxation alone: the shortest stick and the longest ball."""
    r = reported[convention]
    if convention == "ratio":
        return r["stick"][0] * t2in_c, r["ball"][1] * t2en_c
    return r["stick"][0], r["ball"][1]


def predict(t2in_c, t2en_c, t2in_l, t2en_l, c, te_ms):
    """(Delta, R_in) of Eqs. (4) and (6)."""
    d = te_ms * ((1 / t2en_l - 1 / t2en_c) - (1 / t2in_l - 1 / t2in_c))
    rin = c * math.exp(-te_ms * (1 / t2in_l - 1 / t2in_c))
    return d, rin


def _feasible_u(conv: str, ratio: float, t1c: float, delta_upper: float, rin_upper: float, te_ms: float, tr_ms: float,
                prior: dict = PRIOR, reported: dict = REPORTED):
    """Interval of u = 1 / (control intra-neurite T2) inside the prior range where the corner of the reported lesion values reaches
    Delta <= delta_upper and R_in <= rin_upper at once, for one control ratio and control T1; None if empty. With u, both equations are
    linear: Delta = a_d + b_d u and log R_in = a_r + b_r u, so the set is an exact interval (no grid)."""
    c = prior["pd_ratio"][0] * sat(prior["t1_factor"][1] * t1c, tr_ms) / sat(t1c, tr_ms)
    r = reported[conv]
    if conv == "ratio":
        s, bfac = r["stick"][0], r["ball"][1]
        a_d, b_d = 0.0, te_ms * (ratio / bfac - ratio - 1.0 / s + 1.0)
        a_r, b_r = math.log(c), -te_ms * (1.0 / s - 1.0)
    else:
        s, b = r["stick"][0], r["ball"][1]
        a_d, b_d = te_ms * (1.0 / b - 1.0 / s), te_ms * (1.0 - ratio)
        a_r, b_r = math.log(c) - te_ms / s, te_ms
    lo, hi = 1.0 / prior["t2in_control"][1], 1.0 / prior["t2in_control"][0]
    for a, bb, y in ((a_d, b_d, delta_upper), (a_r, b_r, math.log(rin_upper) if rin_upper > 0 else -math.inf)):
        if abs(bb) < 1e-15:
            if a > y:
                return None
            continue
        thr = (y - a) / bb
        if bb > 0:
            hi = min(hi, thr)
        else:
            lo = max(lo, thr)
    return (lo, hi) if lo <= hi else None


def joint_region(delta_upper: float, rin_upper: float, te_ms: float, tr_ms: float, prior: dict = PRIOR,
                 reported: dict = REPORTED, ratio_max: float = 2.4) -> dict:
    """Does relaxation alone reach Delta <= delta_upper and R_in <= rin_upper at once?

    The corner of the reported lesion values (shortest intra-neurite T2, longest extra-neurite T2), the longest lesion T1 and the
    smallest proton-density ratio come closest (see the module text). Both equations make reaching easier for a larger control
    intra/extra ratio, so 'within prior' is decided exactly at the largest prior ratio; when it is not reached there, the smallest ratio
    up to ratio_max that reaches the point is found by bisection ('outside prior only'), else 'not reached'. Control T1 is taken at both
    prior ends. Returns, for each convention and for both together, the status and the closest setting (smallest ratio)."""
    if not all(isinstance(x, (int, float)) and math.isfinite(x) for x in (delta_upper, rin_upper, te_ms, tr_ms)):
        return dict(ratio=dict(status="not computed", closest=None), absolute=dict(status="not computed", closest=None),
                    lenient="not computed")
    res = {}
    rmax_prior = prior["ratio_control"][1]

    def reach(conv, ratio):
        for t1c in prior["t1_control"]:
            u = _feasible_u(conv, ratio, t1c, delta_upper, rin_upper, te_ms, tr_ms, prior, reported)
            if u is not None:
                return t1c, u
        return None

    for conv in reported:
        hit = reach(conv, rmax_prior)
        if hit is not None:
            lo_r, hi_r = prior["ratio_control"][0], rmax_prior
            if reach(conv, lo_r) is not None:
                hi_r = lo_r
            else:
                for _ in range(40):
                    mid = (lo_r + hi_r) / 2
                    if reach(conv, mid) is not None:
                        hi_r = mid
                    else:
                        lo_r = mid
            status = "within prior"
        elif reach(conv, ratio_max) is not None:
            lo_r, hi_r = rmax_prior, ratio_max
            for _ in range(40):
                mid = (lo_r + hi_r) / 2
                if reach(conv, mid) is not None:
                    hi_r = mid
                else:
                    lo_r = mid
            status = "outside prior only"
        else:
            res[conv] = dict(status="not reached", closest=None)
            continue
        t1c, (ulo, uhi) = reach(conv, hi_r)
        t2in_c = 1.0 / ((ulo + uhi) / 2)
        t2en_c = t2in_c / hi_r
        c = prior["pd_ratio"][0] * sat(prior["t1_factor"][1] * t1c, tr_ms) / sat(t1c, tr_ms)
        d, rin = predict(t2in_c, t2en_c, *corner(conv, t2in_c, t2en_c, reported), c, te_ms)
        res[conv] = dict(status=status, closest=dict(t2in_control=round(t2in_c, 2), ratio=round(hi_r, 3), t2en_control=round(t2en_c, 2),
                                                     t1_control=t1c, delta=round(d, 4), rin=round(rin, 4)))
    order = ("within prior", "outside prior only", "not reached")
    res["lenient"] = min((res[c]["status"] for c in reported), key=order.index)
    return res


def floor_single(te_ms: float, tr_ms: float, t2in_c: float, convention: str = "ratio", prior: dict = PRIOR,
                 reported: dict = REPORTED) -> float:
    """Lowest R_in that relaxation, proton density and T1 within the prior give without a change of neurite or tissue fraction,
    at one control intra-neurite T2 (one factor at a time, Delta ignored)."""
    t2in_l = reported[convention]["stick"][0] * t2in_c if convention == "ratio" else reported[convention]["stick"][0]
    return c_range(tr_ms, prior)[0] * math.exp(-te_ms * (1 / t2in_l - 1 / t2in_c))


def t1_factor_needed(rin_upper: float, te_ms: float, tr_ms: float, t2in_c: float, t1_control: float,
                     convention: str = "ratio", pd: float = 1.0, reported: dict = REPORTED):
    """Lesion T1 over control T1 that, with the strongest reported intra-neurite shortening and proton-density ratio pd, brings R_in down
    to rin_upper; None if no T1 lengthening is needed."""
    t2in_l = reported[convention]["stick"][0] * t2in_c if convention == "ratio" else reported[convention]["stick"][0]
    s = rin_upper / (pd * math.exp(-te_ms * (1 / t2in_l - 1 / t2in_c)))
    if s >= 1.0:
        return None
    target = s * sat(t1_control, tr_ms)
    return (-tr_ms / math.log(1.0 - target)) / t1_control


def tissue_ratio(fwf_l: float, fwf_n: float, k_l: float, k_n: float) -> float:
    """True (1 - f) lesion over reference from apparent free-water fractions, with k the weight of free water relative to the tissue of
    that region (apparent F = f k / (f k + 1 - f))."""
    def one_minus_f(F, k):
        return k * (1.0 - F) / (F + k * (1.0 - F))
    return one_minus_f(fwf_l, k_l) / one_minus_f(fwf_n, k_n)


K_GRID = dict(k_l=(0.7, 1.0, 1.46, 2.0, 3.9), k_n=(1.46, 2.0, 2.5, 3.9))


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    a = sp.add_parser("sensitivity", help="sensitivity value of a group difference")
    a.add_argument("--ndi-controls", type=float, required=True)
    a.add_argument("--ndi-patients", type=float, required=True)
    a.add_argument("--te", type=float, required=True, help="echo time, ms")
    a.add_argument("--t2en-control", type=float, default=CONTROL_CENTRE["t2en"])
    b = sp.add_parser("joint", help="does relaxation alone reach a within-person contrast?")
    b.add_argument("--delta-upper", type=float, required=True, help="upper end of the interval of logit NDI lesion - reference")
    b.add_argument("--rin-upper", type=float, required=True, help="upper end of the interval of the intra-neurite b0 ratio")
    b.add_argument("--te", type=float, required=True)
    b.add_argument("--tr", type=float, required=True)
    a_ = ap.parse_args(argv)
    if a_.cmd == "sensitivity":
        d = logit(a_.ndi_patients) - logit(a_.ndi_controls)
        out = dict(d_logit=d, sensitivity_per_s=sensitivity(d, a_.te), t2en_patients_ms=t2en_equivalent(d, a_.te, a_.t2en_control))
    else:
        out = joint_region(a_.delta_upper, a_.rin_upper, a_.te, a_.tr)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
