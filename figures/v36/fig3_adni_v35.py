"""Fig. 3 (v35 = v23 with the (c) axis named for what it plots, exp(log R_in), the intra-neurite b0 ratio of Eq. (6); review_v34 M6).
Fig. 3 (v23, form A): ADNI lesion deficits against the shifts that reported lesion relaxation gives, in two samples.
    PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR=<scratch> <dmri_cov venv python> -I -B fig3_adni_v23.py

A forest plot that replaces the field figure of v22 in the main text (the field figure moves to the supplement).
Rows: all hyperintensities (H1) and the three post hoc lesion contrasts of v22 (deep, periventricular, cores); points: the original
sample by scanner model (Prisma Fit, Prisma) and the registered replication (models pooled, plan section 19).
(a) logit NDI difference with the shifts of references A and B (as fig3_adni_v22.py); (b) intra-neurite b0 ratio of Eq. (6).
Sources as fig3_adni_v22.py for the original sample; the replication from adni_results/replication_rep19_2026-12-04.md (frozen copy,
SHA256SUMS). Every replication value is checked against the ledger row that the text cites. Nothing is typed by hand.
Figure/table plan (2026-12-04): (c) a narrow panel for the lesion-free contrast (periventricular − deep normal-appearing white matter)
on the b0-ratio scale only, kept apart from the lesion rows (original: adni_results/posthoc_checks.md «negctrl»; replication: the
report's «negctrl»; checked against ledger G1/G2/rep.neg.lrin); in (a) the registered threshold of the core upper end (the report's
band limit at the median TE, ledger rep.r1.limit) as a tick on the core row. Field-map values are never drawn here (supplement only).
Writes F3_adni_v35.pdf/.png and fig3_adni_v35_values.json.
"""
import sys
sys.dont_write_bytecode = True
import importlib.util, json, math, pathlib, re
import numpy as np
import matplotlib
matplotlib.use("Agg")

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
sp = importlib.util.spec_from_file_location("f22", HERE / "fig3_adni_v22.py")
F22 = importlib.util.module_from_spec(sp); sp.loader.exec_module(F22)
fc, fs = F22.fc, F22.fs
REP = (ROOT / "adni_results/replication_rep19_2026-12-04.md").read_text(encoding="utf-8")
IDS = json.loads((ROOT / "ms/adni_ids_v22.json").read_text(encoding="utf-8"))
G = ("G1", "G2")
ROWS = [("all", "All hyperintensities (H1)"), ("deep", "Deep lesions (same distance band)"),
        ("pv", "Periventricular lesions (same band)"), ("core", "Lesion cores (fraction ≥ 0.9)")]
REPCON = {"all": "main", "deep": "deep", "pv": "pv", "core": "core"}


def parse_rep():
    out = {}
    for key, con in REPCON.items():
        d = {}
        for qty, tag in (("Delta (logit NDI)", "delta"), ("log R_in", "lrin")):
            m = re.search(rf"^\| {con} \| (\d+) \| (\d+) \| {re.escape(qty)} \| (-?[0-9.]+) \[(-?[0-9.]+), (-?[0-9.]+)\] \|", REP, re.M)
            d[tag] = (float(m.group(3)), float(m.group(4)), float(m.group(5)))
            d["n"] = int(m.group(1))
        out[key] = d
    return out


def parse_neg():
    """lesion-free contrast, log R_in (mean, lo, hi): original by scanner model, replication pooled"""
    out = {}
    for g in G:
        i = F22.PC.index(f"## Group {g} ")
        blk = F22.PC[i:F22.PC.find("\n## ", i + 5)]
        m = re.search(r"^\| negctrl \| (\d+) \| (\d+) \| log R_in \(intra-neurite\) \| (-?[0-9.]+) \| \[(-?[0-9.]+), (-?[0-9.]+)\]", blk, re.M)
        out[g] = tuple(float(m.group(k)) for k in (3, 4, 5))
    m = re.search(r"^\| negctrl \| (\d+) \| (\d+) \| log R_in \| (-?[0-9.]+) \[(-?[0-9.]+), (-?[0-9.]+)\] \|", REP, re.M)
    out["R"] = tuple(float(m.group(k)) for k in (3, 4, 5))
    m = re.search(r"Band limits at the median TE: (-?[0-9.]+) and (-?[0-9.]+)\.", REP)
    return out, float(m.group(1))


def main():
    if "S19-c: cores do not agree." not in REP:
        sys.exit("replication report label is not S19-c")
    lg, band = F22.parse_logit()
    rin = F22.parse_rin()
    band["b_hi"] = band["a_hi"] + (band["b_lo"] - band["a_lo"])
    if F22.shown(band["b_hi"], 2) != "−0.70":
        sys.exit("reference-B smallest shift differs from Supplementary Table S1 (b)")
    rp = parse_rep()
    lgr = {k: rp[k]["delta"] for k in REPCON}
    rinr = {k: tuple(math.exp(v) for v in rp[k]["lrin"]) for k in REPCON}
    checks = [(lgr["core"][0], "rep.core.delta", 2), (lgr["core"][1], "rep.core.lo", 2), (lgr["core"][2], "rep.core.hi", 2),
              (lgr["deep"][0], "rep.deep.delta", 2), (lgr["deep"][1], "rep.deep.lo", 2), (lgr["deep"][2], "rep.deep.hi", 2),
              (lgr["all"][0], "rep.main.delta", 2), (rinr["core"][0], "rep.core.rin", 2), (rinr["deep"][0], "rep.deep.rin", 2),
              (lg[("G1", "all")][0], "G1.H1.est", 3), (lg[("G2", "all")][0], "G2.H1.est", 3),
              (rin[("G1", "core")][0], "G1.b0.core.rin", 2), (rin[("G1", "deep")][0], "G1.b0.deep.rin", 2)]
    for v, k, nd in checks:
        if F22.shown(v, nd) != IDS[k]["shown"]:
            sys.exit(f"parsed {k} {F22.shown(v, nd)} differs from the ledger value {IDS[k]['shown']}; figure not drawn")
    if rp["core"]["n"] != int(IDS["rep.core.n"]["shown"]) or rp["deep"]["n"] != int(IDS["rep.deep.n"]["shown"]):
        sys.exit("replication n differs from the ledger")
    neg, r1 = parse_neg()
    for g, k in (("G1", "G1.neg"), ("G2", "G2.neg"), ("R", "rep.neg")):
        for v, suf in zip(neg[g], ("lrin", "lrin_lo", "lrin_hi")):
            if F22.shown(v, 3) != IDS[f"{k}.{suf}"]["shown"]:
                sys.exit(f"parsed {k}.{suf} {F22.shown(v, 3)} differs from the ledger {IDS[f'{k}.{suf}']['shown']}; figure not drawn")
    if F22.shown(r1, 2) != IDS["rep.r1.limit"]["shown"]:
        sys.exit("registered core threshold differs from the ledger")
    negr = {g: tuple(math.exp(v) for v in neg[g]) for g in neg}

    fig = fs.new_fig(190, 72)
    y0, h = 12.0, 52.0
    axa = fs.ax_mm(fig, 56.0, y0, 64.0, h)
    axb = fs.ax_mm(fig, 125.0, y0, 40.0, h)
    axc = fs.ax_mm(fig, 171.0, y0, 17.0, 17.0)
    n = len(ROWS)
    ys = np.arange(n)[::-1].astype(float)
    sep = (ys[0] + ys[1]) / 2
    pts = [("G1", 0.24, "o", fs.INK, fs.INK), ("G2", 0.0, "s", "white", fs.INK), ("R", -0.24, "D", fc.OI["verm"], fc.OI["verm"])]
    axa.axvspan(band["a_lo"], band["a_hi"], color=fc.OI["blue"], alpha=0.20, lw=0, zorder=0)
    axa.axvspan(band["b_lo"], band["b_hi"], color=fc.OI["orange"], alpha=0.25, lw=0, zorder=0)
    axa.axvline(0, color=fs.INK, lw=fs.LW_MIN, zorder=1)
    axb.axvline(1.0, color=fs.INK, lw=fs.LW_THIN, ls=(0, (4, 2)), zorder=1)
    for ax, orig, repl in ((axa, lg, lgr), (axb, rin, rinr)):
        ax.axhline(sep, color=fs.INK, lw=fs.LW_THIN, ls=(0, (1, 1.5)), zorder=1)
        for (key, _), y in zip(ROWS, ys):
            for g, dy, mk, mfc, col in pts:
                e, lo, hi = repl[key] if g == "R" else orig[(g, key)]
                ax.plot([lo, hi], [y + dy] * 2, color=col, lw=fs.LW_DATA, zorder=3, solid_capstyle="butt")
                ax.plot(e, y + dy, marker=mk, ms=4.0 if mk != "D" else 3.6, mfc=mfc, mec=col, mew=0.8, zorder=4, ls="none")
        ax.set_yticks(ys)
        ax.set_ylim(-0.6, n - 0.4)
        ax.grid(True, axis="x", color=fs.GRID, lw=fs.LW_THIN); ax.set_axisbelow(True)
    yc = ys[-1]                                                      # the registered threshold of the core upper end (replication)
    axa.plot([r1, r1], [yc - 0.24 - 0.17, yc - 0.24 + 0.17], color=fc.OI["verm"], lw=1.2, zorder=5, solid_capstyle="butt")
    axa.text(r1 - 0.02, yc - 0.45, "registered threshold", ha="right", va="center", fontsize=fs.PT_TEXT, color=fc.OI["verm"])
    # (c) the lesion-free contrast on the b0-ratio scale only
    axc.axvline(1.0, color=fs.INK, lw=fs.LW_THIN, ls=(0, (4, 2)), zorder=1)
    for g, dy, mk, mfc, col in pts:
        e, lo, hi = negr[g]
        axc.plot([lo, hi], [dy] * 2, color=col, lw=fs.LW_DATA, zorder=3, solid_capstyle="butt")
        axc.plot(e, dy, marker=mk, ms=4.0 if mk != "D" else 3.6, mfc=mfc, mec=col, mew=0.8, zorder=4, ls="none")
    axc.set_xlim(0.96, 1.13); axc.set_xticks([1.0, 1.1]); axc.set_xticklabels(["1.0", "1.1"])
    axc.set_ylim(-0.5, 0.5); axc.set_yticks([])
    axc.grid(True, axis="x", color=fs.GRID, lw=fs.LW_THIN); axc.set_axisbelow(True)
    axc.set_xlabel("Intra-neurite\nb0 signal ratio")
    axa.set_yticklabels([lab for _, lab in ROWS])
    axb.set_yticklabels([])
    axa.set_xlim(-1.65, 0.05)
    axb.set_xlim(0.5, 1.05)
    axa.set_xlabel("Lesion − normal-appearing white matter, logit NDI")
    axb.set_xlabel("Intra-neurite b0 signal, lesion / normal")
    top = n - 0.45
    axa.text((band["a_lo"] + band["a_hi"]) / 2, top, "A", ha="center", va="bottom", fontsize=fs.PT_TEXT, color=fc.OI["blue"])
    axa.text((band["b_lo"] + band["b_hi"]) / 2, top, "B", ha="center", va="bottom", fontsize=fs.PT_TEXT, color=fc.OI["orange_text"])
    axa.text(-1.62, sep - 0.10, "post hoc", ha="left", va="top", fontsize=fs.PT_TEXT, color=fs.INK2)
    axa.text(-1.62, sep + 0.10, "pre-specified", ha="left", va="bottom", fontsize=fs.PT_TEXT, color=fs.INK2)
    axb.text(0.995, top, "T2,en alone", ha="right", va="bottom", fontsize=fs.PT_TEXT, color=fs.INK)
    fs.panel(axa, "a")
    fs.panel(axb, "b", dx_mm=-4.0)
    fs.panel(axc, "c", header="No lesion", dx_mm=-4.0)
    from matplotlib.lines import Line2D
    hs = [Line2D([], [], ls="none", marker="o", ms=4.0, mfc=fs.INK, mec=fs.INK, label="Prisma Fit"),
          Line2D([], [], ls="none", marker="s", ms=4.0, mfc="white", mec=fs.INK, label="Prisma"),
          Line2D([], [], ls="none", marker="D", ms=3.6, mfc=fc.OI["verm"], mec=fc.OI["verm"], label="Replication")]
    fig.legend(handles=hs, loc="upper left", bbox_to_anchor=(167.0 / 190, 64.0 / 72), frameon=False, fontsize=fs.PT_TEXT,
               handletextpad=0.3, borderaxespad=0.0, labelspacing=0.5)
    if fs.audit(fig, "F3_adni_v35"):
        sys.exit("figstyle audit failed")
    fig.savefig(HERE / "F3_adni_v35.pdf", metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(HERE / "F3_adni_v35.png", dpi=300)
    (HERE / "fig3_adni_v35_values.json").write_text(json.dumps(dict(
        logit={f"{g}|{k}": v for (g, k), v in lg.items() if k in REPCON}, rin={f"{g}|{k}": v for (g, k), v in rin.items() if k in REPCON},
        rep_logit=lgr, rep_rin=rinr, rep_n={k: rp[k]["n"] for k in REPCON}, band=band, lesion_free_rin=negr,
        registered_core_threshold=r1,
        source="as fig3_adni_v22.py; adni_results/replication_rep19_2026-12-04.md"), indent=1, ensure_ascii=False), encoding="utf-8")
    print("wrote F3_adni_v35.pdf/.png, fig3_adni_v35_values.json")


if __name__ == "__main__":
    main()
