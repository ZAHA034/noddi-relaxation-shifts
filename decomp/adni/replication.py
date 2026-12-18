"""Replication of the post hoc lesion readings in further participants, with rules fixed before processing (plan section 19).

The replication results folder is processed by the same stages and code as the original sample (orchestrate -> tier -> wmh ->
register -> masks -> dx -> roi -> qc -> qc-record -> posthoc-checks session stage). This module reads it and gives the four primary
readings of plan section 19 for the pooled sample:

  J   lesion cores (WMH_core against NAWM): relaxation alone does NOT reach the 95 % upper ends of Delta and R_in inside the prior
      (relaxsens.joint_region, lenient over the two conventions; the |mean log R_in| of the negative control NAWM_pv - NAWM_deep is
      added to the upper end of R_in first, as plan 18-5)                       original: outside prior only (both scanner groups)
  R1  lesion cores: the 95 % upper end of Delta lies below the most extreme reported shift, -1.2214 x TE / 71   original: -1.43
  R3  deep band (WMH_deep against NAWM_deep): the whole 95 % interval of Delta lies inside [-1.2214, -0.3541] x TE / 71
                                                                                original: -0.83 and -0.81
  R4  deep band: relaxation alone reaches it inside the prior (joint reading «within prior»)                 original: within prior

Fixed rules: the exclusions E1-E8 of the results stage with E2 (no reverse phase-encoding series) waived, because the replication
series has none (ADNI3 Prisma records a field map instead) and is processed without topup, as the pipeline does for such sessions;
sessions are kept only if the kept sidecar and bval show a Siemens Prisma or Prisma Fit, TE 69-73 ms, non-zero shells at 500, 1,000
and 2,000 s/mm^2 (+-5 %) and at least 90 diffusion-weighted volumes; the two scanner models are pooled (within-person contrasts),
with a centre bootstrap stratified by scanner model (BOOT, SEED, 95 %); J and R1 are read only with at least N_CORE participants in
the core contrast, R3 and R4 only with at least N_DEEP in the deep contrast; otherwise «too few to read». A reading that has enough
participants but cannot be computed stops the report (no label). The values by scanner model are descriptive.

    python replication.py <replication results folder> --out <share folder>/replication.md
"""
from __future__ import annotations

import argparse
import math
import pathlib
import statistics
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import adni_analysis as A  # noqa: E402
import adni_common as C  # noqa: E402
import adni_constants as K  # noqa: E402
import adni_report as R  # noqa: E402
import adni_stats as S  # noqa: E402
import posthoc_checks as PC  # noqa: E402
import roi_plan as RP  # noqa: E402

RS = PC.RS
N_CORE, N_DEEP = 50, 30
TE_RANGE = (69.0, 73.0)
SHELLS = (500.0, 1000.0, 2000.0)
SHELL_TOL = 0.05
MIN_DW = 90
CONTRASTS = {"core": ("WMH_core", "NAWM"), "deep": ("WMH_deep", "NAWM_deep"), "main": ("WMH", "NAWM"), "pv": ("WMH_pv", "NAWM_pv"),
             "core_pv": ("WMH_core_pv", "NAWM_pv"), "core_deep": ("WMH_core_deep", "NAWM_deep"), "negctrl": ("NAWM_pv", "NAWM_deep")}
SCRIPTS = ("replication.py", "posthoc_checks.py", "adni_analysis.py", "adni_stats.py", "adni_constants.py", "roi_plan.py")


def _f(x) -> float:
    return PC._f(x)


def model_of(sc) -> str:
    return " ".join(str((sc or {}).get("ManufacturersModelName", "")).lower().replace("_", " ").split())


def protocol_ok(sess) -> tuple:
    """(ok, reason) from the kept sidecar and bval of one session."""
    sc = C.read_json(pathlib.Path(sess) / "main.json") or {}
    m = model_of(sc)
    if m not in ("prisma", "prisma fit"):
        return False, "scanner model"
    te = _f(sc.get("EchoTime")) * 1000.0
    if not (TE_RANGE[0] <= te <= TE_RANGE[1]):
        return False, "echo time"
    PROTOCOL_TE[pathlib.Path(sess).name] = te
    bf = pathlib.Path(sess) / "main.bval"
    try:
        b = [float(x) for x in bf.read_text().split()]
    except (OSError, ValueError):
        return False, "shells"
    dw = [x for x in b if x > 50]
    shells = sorted({min(SHELLS, key=lambda s: abs(s - x)) for x in dw if any(abs(s - x) <= SHELL_TOL * s for s in SHELLS)})
    if len(dw) < MIN_DW or shells != list(SHELLS) or any(all(abs(s - x) > SHELL_TOL * s for s in SHELLS) for x in dw):
        return False, "shells"
    return True, m


PROTOCOL_TE = {}                             # key -> TE (ms) of the kept sidecar, filled by protocol_ok


def band_limits(te_ms: float) -> tuple:
    """(most extreme reported shift with the control values of Section 3.1, smallest pure-lesion shift with the young-adult reference)
    at the TE, from the band function of plan 10-5 (adni_stats.lesion_band): -1.2214 and -0.3541 at 71 ms."""
    b = S.lesion_band(te_ms)
    return b["ref_b"], b["pure_max"]


def read_r3(lo: float, hi: float, te_ms: float):
    """R3: True if the whole 95 % interval lies inside [ref_b, pure_max] at the TE; None if not computed."""
    if not (math.isfinite(lo) and math.isfinite(hi)):
        return None
    ref_b, pure = band_limits(te_ms)
    return bool(lo > ref_b and hi < pure)


def strat_boot_mean(d, centres, strata, level: float, boot: int = None, seed: int = None):
    """Centre bootstrap stratified by scanner model: centres are drawn with replacement within each stratum; the mean is over all
    drawn participants. Percentile interval."""
    import numpy as np
    boot = K.BOOT if boot is None else boot
    seed = K.SEED if seed is None else seed
    d = np.asarray(d, float)
    key = np.array([f"{s}|{c}" for s, c in zip(strata, centres)])
    rng = np.random.default_rng(seed)
    sums, counts = np.zeros(boot), np.zeros(boot)
    for st in sorted(set(strata)):
        ids = sorted({k for k, s in zip(key, strata) if s == st})
        s_ = np.array([d[key == i].sum() for i in ids])
        n_ = np.array([(key == i).sum() for i in ids], float)
        idx = rng.integers(0, len(ids), size=(boot, len(ids)))
        sums += s_[idx].sum(1)
        counts += n_[idx].sum(1)
    out = sums / counts
    a = (1 - level) / 2
    return float(np.quantile(out, a)), float(np.quantile(out, 1 - a))


def analyse(results, boot: bool = True) -> dict:
    if not boot:
        raise SystemExit("Stopped: the replication readings need the bootstrap (plan 19-4); nothing was written.")
    C.require_frozen(results)
    qcd = A.qc_decisions(results)
    if not qcd:
        raise SystemExit("Stopped: this stage needs the QC record (_analysis/QC_DONE.json); nothing was written.")
    an = pathlib.Path(results) / "_analysis"
    for name, stage in ((RP.OUT_NAME, "roi"), ("dx_match.csv", "dx"), (PC.OUT_NAME, "posthoc-checks session")):
        if not (an / name).exists():
            raise SystemExit(f"Stopped: the table of the {stage} stage does not exist yet; nothing was written.")
    rows = A.load_rows(results)
    facts = A.session_facts(results)
    for f in facts.values():                  # plan 19: E2 waived for the replication series (no reverse phase-encoding series)
        f["has_rev"] = True
    steps, kept = A.exclusion_steps(rows, facts, qcd)
    pc = A.positive_control([r for r in kept if _f(r.get("WMH_vox")) >= K.MIN_WMH_VOX])
    if not pc["passed"]:
        raise SystemExit("Stopped: the positive control failed (median MD of WMH is not above NAWM); nothing was written.")
    pt = {r["key"]: r for r in PC.read_table(results)}
    sess = {d.name: d for d in C.session_dirs(results)}
    filt, sample = {}, []
    for r in kept:
        ok, why = protocol_ok(sess[r["key"]])
        if not ok:
            filt[why] = filt.get(why, 0) + 1
            continue
        r = dict(r, model=why)
        sample.append(r)
    res = dict(n_kept=len(kept), filtered=filt, n_sample=len(sample), models={}, contrasts={}, readings={})
    for r in sample:
        res["models"][r["model"]] = res["models"].get(r["model"], 0) + 1
    if not sample:
        return res
    te = statistics.median(PROTOCOL_TE[r["key"]] for r in sample)        # the TE of the kept sidecars of the sample
    trs = [_f((pt.get(r["key"]) or {}).get("tr_ms")) for r in sample]
    trs = [t for t in trs if math.isfinite(t)]
    tr = float(statistics.median(trs)) if trs else float("nan")
    res.update(te=te, tr=tr)
    for name, (w, n) in CONTRASTS.items():
        vals, cl, st = [], [], []
        for r in sample:
            p = pt.get(r["key"])
            need_n = K.MIN_WMH_VOX if name == "negctrl" else 0
            if (not p or p.get("status") != "ok" or not r.get("centre") or _f(p.get(f"{w}_vox")) < K.MIN_WMH_VOX
                    or _f(p.get(f"{n}_vox")) < need_n):
                continue
            q = PC.contrast_values(p, w, n)
            if q is None:
                continue
            vals.append(q)
            cl.append(r["centre"])
            st.append(r["model"])
        e = dict(n=len(vals), G=len(set(cl)), q={})
        if len(vals) >= K.K_CELL:
            import numpy as np
            for qn in ("delta", "lRin"):
                d = np.array([v[qn] for v in vals], float)
                lo, hi = strat_boot_mean(d, cl, st, K.CI_OTHER) if boot else (float("nan"), float("nan"))
                e["q"][qn] = dict(mean=float(d.mean()), lo=lo, hi=hi)
        if name in ("core", "deep") and vals:
            e["by_model"] = {}
            for m in sorted(set(st)):
                dv = [v["delta"] for v, s_ in zip(vals, st) if s_ == m]
                rv = [v["lRin"] for v, s_ in zip(vals, st) if s_ == m]
                e["by_model"][m] = dict(n=len(dv), delta=sum(dv) / len(dv) if len(dv) >= K.K_CELL else float("nan"),
                                        lRin=sum(rv) / len(rv) if len(rv) >= K.K_CELL else float("nan"))
        res["contrasts"][name] = e
    ref_b, pure_a = band_limits(te)
    res["band"] = (ref_b, pure_a)
    neg = res["contrasts"]["negctrl"]
    shift = abs(neg["q"]["lRin"]["mean"]) if neg["q"] else float("nan")
    res["negctrl_shift"] = shift
    core, deep = res["contrasts"]["core"], res["contrasts"]["deep"]

    def joint(e, sh):
        if not (math.isfinite(e["q"]["delta"]["hi"]) and math.isfinite(tr) and math.isfinite(sh)):
            return "not computed"
        return RS.joint_region(e["q"]["delta"]["hi"], math.exp(e["q"]["lRin"]["hi"] + sh), te, tr)["lenient"]
    if core["n"] >= N_CORE and core["q"]:
        j = joint(core, shift)
        res["readings"]["J"] = dict(value=j, agrees=None if j == "not computed" else j in ("outside prior only", "not reached"))
        hi = core["q"]["delta"]["hi"]
        res["readings"]["R1"] = dict(value=hi, limit=ref_b, agrees=bool(hi < ref_b) if math.isfinite(hi) else None)
    else:
        res["readings"]["J"] = res["readings"]["R1"] = dict(value="too few to read", agrees=None)
    if deep["n"] >= N_DEEP and deep["q"]:
        lo, hi = deep["q"]["delta"]["lo"], deep["q"]["delta"]["hi"]
        res["readings"]["R3"] = dict(value=(lo, hi), limits=(ref_b, pure_a), agrees=read_r3(lo, hi, te))
        j = joint(deep, 0.0)
        res["readings"]["R4"] = dict(value=j, agrees=None if j == "not computed" else j == "within prior")
    else:
        res["readings"]["R3"] = res["readings"]["R4"] = dict(value="too few to read", agrees=None)
    for k in ("J", "R1", "R3", "R4"):              # a reading that could be made but was not computed stops the report (no label)
        rd = res["readings"][k]
        if rd["value"] != "too few to read" and rd["agrees"] is None:
            raise SystemExit(f"Stopped: the replication reading {k} could not be computed (missing TR, TE, negative control or "
                             "interval); no report was written.")
    flags = [res["readings"][k]["agrees"] for k in ("J", "R1", "R3", "R4")]
    if all(f is True for f in flags):
        res["label"] = "S19-a: all four agree"
    elif flags[0] is True and flags[1] is True:
        res["label"] = "S19-b: cores agree (J, R1); deep band " + ("too few" if flags[2] is None else "does not agree")
    elif flags[0] is None:
        res["label"] = "S19-d: too few to read"
    else:
        res["label"] = "S19-c: cores do not agree"
    return res


def render(res) -> str:
    sid = "; ".join(f"{n} {C.script_id(HERE / n)}" for n in SCRIPTS if (HERE / n).exists())
    out = ["# ADNI replication of the post hoc lesion readings (plan section 19)", "",
           "Rules fixed before processing (plan section 19); E2 waived for this series (no reverse phase-encoding series, processed "
           "without topup). Pooled over the scanner models; centre bootstrap stratified by model, "
           f"{K.BOOT:,} draws, seed {K.SEED}, {K.CI_OTHER * 100:g} % interval. Cells of 1 to 4 read <5.", "",
           f"Scripts (sha256 starts): {sid}.", "",
           f"Participants kept by E1, E3-E8: {R.cnt(res['n_kept'])}; left out by the protocol filter: "
           + ("; ".join(f"{k} {R.cnt(v)}" for k, v in sorted(res["filtered"].items())) or "none")
           + f"; replication sample {R.cnt(res['n_sample'])} ("
           + "; ".join(f"{k} {R.cnt(v)}" for k, v in sorted(res["models"].items())) + ")."]
    if "te" in res:
        out += [f"Median TE {res['te']:g} ms, median TR {R.num(res['tr'])} ms.", ""]
        rows = []
        for name, e in res["contrasts"].items():
            if not e["q"]:
                rows.append((name, R.cnt(e["n"]), R.DASH, R.DASH, R.DASH))
                continue
            for qn, qt in (("delta", "Delta (logit NDI)"), ("lRin", "log R_in")):
                q = e["q"][qn]
                rows.append((name, R.cnt(e["n"]), R.cnt(e["G"]), qt, f"{R.num(q['mean'])} {R.iv(q['lo'], q['hi'])}"))
        out += R.table(["contrast", "n", "centres", "quantity", "mean (95 % interval)"], rows) + [""]
        out += [f"Negative control |mean log R_in| added for the core joint reading: {R.num(res['negctrl_shift'])}. Band limits at the "
                f"median TE: {R.num(res['band'][0])} and {R.num(res['band'][1])}. J has no leave-one-centre-out check; centres scanned on "
                "both models form one cluster per model in the stratified bootstrap.", ""]
        bm = []
        for name in ("core", "deep"):
            for m, v in sorted(res["contrasts"][name].get("by_model", {}).items()):
                bm.append((name, m, R.cnt(v["n"]), R.num(v["delta"]), R.num(v["lRin"])))
        if bm:
            out += R.table(["contrast", "scanner model", "n", "mean Delta", "mean log R_in"], bm) + [""]
        rd = res["readings"]
        txt = lambda v: v if isinstance(v, str) else (R.iv(*v) if isinstance(v, tuple) else R.num(v))  # noqa: E731
        out += R.table(["reading", "value", "agrees with the original sample"],
                       [(k, txt(rd[k]["value"]), {True: "yes", False: "no", None: "not read"}[rd[k]["agrees"]]) for k in ("J", "R1", "R3", "R4")])
        out += ["", f"Pre-written sentence of plan section 19: {res['label']}.", ""]
    return "\n".join(out) + "\n"


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    C.require_frozen(a.results)
    C.outside_zone(a.out, a.results)
    try:
        info = PC.session_stage(a.results)
        if info["deferred"]:
            print("The stop file is set: the replication readings did not run and no report was written.")
            return
        res = analyse(a.results, True)
        R.write(render(res), a.out, a.results, keys=[d.name for d in C.session_dirs(a.results)])
    except SystemExit:
        raise
    except Exception as e:                                   # never echo the message: it may contain a path or a value
        raise SystemExit(f"Stopped with an internal error of type {type(e).__name__}; no report was written.") from None
    print(f"Replication report written: sample {res['n_sample']}, {res.get('label', 'no sample')}.")


if __name__ == "__main__":
    main()
