"""Fig. 3 (v22): ADNI lesion deficits against what relaxation alone gives, two panels and a reading column.
    PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR=<scratch> <dmri_cov venv python> -I -B fig3_adni_v22.py

As v21 (fig3_adni_v21.py), with three changes:
- two rows below a dotted line: cores (fraction >= 0.9) against normal-appearing white matter of the same distance band, deep and
  periventricular (post hoc, plan 18-5; adni_results/posthoc_checks.md, 95 % centre-bootstrap intervals), in both panels;
- a column on the right with the joint reading over the scanner groups (plan 18-5: does relaxation alone, inside the prior range,
  reach the upper ends of both panels at once), copied from the frozen report;
- cross-checks: the post hoc report repeats the means of the four v21 rows (Delta and log R_in); a difference stops the figure.
(a) keeps the v21 sources for the four upper rows (H1, results.md T6 family interval; frozen sensitivity analyses, T8, 95 %).
(b) keeps posthoc_b0.md for the four upper rows; the grey floor is the single-quantity floor of tools/ident_v21.json.
Nothing is typed by hand. Writes F3_adni_v22.pdf/.png and fig3_adni_v22_values.json.
"""
import sys
sys.dont_write_bytecode = True
import importlib.util, json, math, pathlib, re
import numpy as np
import matplotlib
matplotlib.use("Agg")

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
RES = (ROOT / "adni_results/results.md").read_text(encoding="utf-8")
B0 = (ROOT / "adni_results/posthoc_b0.md").read_text(encoding="utf-8")
PC = (ROOT / "adni_results/posthoc_checks.md").read_text(encoding="utf-8")
IDJ = json.loads((ROOT / "tools/ident_v21.json").read_text(encoding="utf-8"))
IDS = json.loads((ROOT / "ms/adni_ids_v22.json").read_text(encoding="utf-8"))
SRC = "<repo>/decomp/manuscript/figures/src"


def _load(name):
    sp = importlib.util.spec_from_file_location(name, f"{SRC}/{name}.py")
    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); sys.modules[name] = m
    return m


fc = _load("figcolors")
fs = _load("figstyle")
G = ("G1", "G2")
ROWS = [("all", "All hyperintensities"), ("deep", "Deep lesions (same distance band)"),
        ("pv", "Periventricular lesions (same band)"), ("core", "Lesion cores (fraction ≥ 0.9)"),
        ("core_deep", "Deep cores (same band)"), ("core_pv", "Periventricular cores (same band)")]
PH = {"all": "main", "deep": "deep", "pv": "pv", "core": "core", "core_deep": "core_deep", "core_pv": "core_pv"}
JOINT = {"within prior": "within range", "outside prior only": "outside range only",
         "undecided (one centre changes it)": "undecided", "not reached": "not reached"}


def rows(block):
    return [[c.strip() for c in ln.strip("|").split("|")] for ln in block.splitlines()
            if ln.startswith("|") and not set(ln.replace("|", "").strip()) <= set("-")]


def iv(s):
    a, b = s.strip("[]").split(",")
    return float(a), float(b)


def parse_logit():
    out = {}
    t8 = RES[RES.index("## T8."):RES.index("## T9.")]
    key8 = {"S4": "core", "S5 periventricular": "pv", "S5 deep": "deep"}
    for g in G:
        blk = RES.split(f"Group {g} (median TE 71 ms)")[1]
        h1 = next(r for r in rows(blk) if r[0] == "H1")
        out[(g, "all")] = (float(h1[1]), *iv(h1[3]))
        part = t8.split(f"Group {g}")[1].split("Group ")[0]
        for r in rows(part)[1:]:
            if r[1] == "H1" and r[0] in key8:
                out[(g, key8[r[0]])] = (float(r[2]), *iv(r[3]))
    m = re.search(r"Group G1, exploratory band .*?pure lesions ([-0-9.]+) to ([-0-9.]+),.*?more extreme reference value (-?[0-9]+\.[0-9]+)", RES, re.S)
    band = dict(a_lo=float(m.group(1)), a_hi=float(m.group(2)), b_lo=float(m.group(3)))
    return out, band


def parse_rin():
    out = {}
    names = {"main": "all", "deep band": "deep", "periventricular band": "pv", "core": "core"}
    for g in G:
        blk = B0.split(f"Group {g} (median TE")[1].split("\nGroup ")[0]
        for r in rows(blk)[1:]:
            if r[0] in names and r[3].startswith("log R_in"):
                lo, hi = iv(r[5])
                out[(g, names[r[0]])] = (math.exp(float(r[4])), math.exp(lo), math.exp(hi))
    return out


def parse_posthoc():
    """{(g, row key): {'delta': (mean, lo, hi), 'lrin': (mean, lo, hi), 'n': n}} and the joint reading over the groups"""
    out = {}
    for g in G:
        i = PC.index(f"## Group {g} ")
        blk = PC[i:PC.find("\n## ", i + 5)]
        for key, con in PH.items():
            d = {}
            for qty, tag in (("Delta (logit NDI)", "delta"), ("log R_in (intra-neurite)", "lrin")):
                m = re.search(rf"^\| {con} \| (\d+) \| (\d+) \| {re.escape(qty)} \| (-?[0-9.]+) \| \[(-?[0-9.]+), (-?[0-9.]+)\]", blk, re.M)
                d[tag] = (float(m.group(3)), float(m.group(4)), float(m.group(5)))
                d["n"] = int(m.group(1))
            out[(g, key)] = d
    i = PC.index("## Over the scanner groups")
    tab = PC[i:PC.find("\n\n", PC.index("| contrast | joint reading over the groups", i) + 60)]
    joint = {}
    for key, con in PH.items():
        m = re.search(rf"^\| {con} \| ([^|]+) \|$", tab, re.M)
        joint[key] = JOINT[m.group(1).strip()]
    return out, joint


def shown(x, nd):
    return f"{x:.{nd}f}".replace("-", "−")


def main():
    lg, band = parse_logit()
    rin = parse_rin()
    ph, joint = parse_posthoc()
    band["b_hi"] = band["a_hi"] + (band["b_lo"] - band["a_lo"])
    if shown(band["b_hi"], 2) != "−0.70":   # Supplementary Table S1 (b), ledger N-1198
        sys.exit("reference-B smallest shift differs from Supplementary Table S1 (b)")
    # the post hoc report repeats the means of the four upper rows: they must agree to 4 decimals
    for g in G:
        for key in ("all", "deep", "pv", "core"):
            if abs(ph[(g, key)]["delta"][0] - lg[(g, key)][0]) > 5e-5:
                sys.exit(f"{g} {key}: post hoc Delta {ph[(g, key)]['delta'][0]} differs from the frozen table {lg[(g, key)][0]}")
            if abs(math.exp(ph[(g, key)]["lrin"][0]) - rin[(g, key)][0]) > 1e-4:
                sys.exit(f"{g} {key}: post hoc R_in differs from posthoc_b0.md")
        for key in ("core_deep", "core_pv"):
            lg[(g, key)] = ph[(g, key)]["delta"]
            rin[(g, key)] = tuple(math.exp(v) for v in ph[(g, key)]["lrin"])
    checks = [(lg[("G1", "all")][0], "G1.H1.est", 3), (lg[("G2", "all")][0], "G2.H1.est", 3),
              (rin[("G1", "core")][0], "G1.b0.core.rin", 2), (rin[("G1", "deep")][0], "G1.b0.deep.rin", 2),
              (IDJ["floor_lo"], "id.floor_lo", 2), (IDJ["floor_hi"], "id.floor_hi", 2)]
    for v, k, nd in checks:
        if shown(v, nd) != IDS[k]["shown"]:
            sys.exit(f"parsed {k} {shown(v, nd)} differs from the ledger value {IDS[k]['shown']}; figure not drawn")
    if joint["core"] != "outside range only" or joint["deep"] != "within range":
        sys.exit("joint readings differ from main-text Section 4.3")

    fig = fs.new_fig(190, 80)
    y0, h = 12.0, 58.0
    axa = fs.ax_mm(fig, 48.0, y0, 62.0, h)
    axb = fs.ax_mm(fig, 116.0, y0, 48.0, h)
    axc = fs.ax_mm(fig, 166.0, y0, 24.0, h)
    n = len(ROWS)
    ys = np.arange(n)[::-1].astype(float)
    mk = {"G1": "o", "G2": "s"}
    off = {"G1": 0.14, "G2": -0.14}
    sep = (ys[3] + ys[4]) / 2
    axa.axvspan(band["a_lo"], band["a_hi"], color=fc.OI["blue"], alpha=0.20, lw=0, zorder=0)
    axa.axvspan(band["b_lo"], band["b_hi"], color=fc.OI["orange"], alpha=0.25, lw=0, zorder=0)
    axa.axvline(0, color=fs.INK, lw=fs.LW_MIN, zorder=1)
    axb.axvspan(IDJ["floor_lo"], IDJ["floor_hi"], color=fs.INK, alpha=0.15, lw=0, zorder=0)
    axb.axvline(1.0, color=fs.INK, lw=fs.LW_THIN, ls=(0, (4, 2)), zorder=1)
    for ax, vals in ((axa, lg), (axb, rin)):
        ax.axhline(sep, color=fs.INK, lw=fs.LW_THIN, ls=(0, (1, 1.5)), zorder=1)
        for (key, _), y in zip(ROWS, ys):
            for g in G:
                e, lo, hi = vals[(g, key)]
                ax.plot([lo, hi], [y + off[g]] * 2, color=fs.INK, lw=fs.LW_DATA, zorder=3, solid_capstyle="butt")
                ax.plot(e, y + off[g], marker=mk[g], ms=4.2, mfc=fs.INK if g == "G1" else "white", mec=fs.INK, mew=0.8, zorder=4, ls="none")
        ax.set_yticks(ys)
        ax.set_ylim(-0.6, n - 0.4)
        ax.grid(True, axis="x", color=fs.GRID, lw=fs.LW_THIN); ax.set_axisbelow(True)
    axa.set_yticklabels([lab for _, lab in ROWS])
    axb.set_yticklabels([])
    axa.set_xlim(-1.65, 0.05)
    axb.set_xlim(0.5, 1.05)
    axa.set_xlabel("Lesion − normal-appearing white matter, logit NDI")
    axb.set_xlabel("Intra-neurite b0 signal, lesion / normal")
    top = n - 0.45
    axa.text((band["a_lo"] + band["a_hi"]) / 2, top, "A", ha="center", va="bottom", fontsize=fs.PT_TEXT, color=fc.OI["blue"])
    axa.text((band["b_lo"] + band["b_hi"]) / 2, top, "B", ha="center", va="bottom", fontsize=fs.PT_TEXT, color=fc.OI["orange_text"])
    axa.text(-1.62, sep - 0.12, "post hoc", ha="left", va="top", fontsize=fs.PT_TEXT, color=fs.INK2)
    axb.text((IDJ["floor_lo"] + IDJ["floor_hi"]) / 2, top, "floor", ha="center", va="bottom", fontsize=fs.PT_TEXT, color=fs.INK)
    axb.text(0.995, top, "T2,en alone", ha="right", va="bottom", fontsize=fs.PT_TEXT, color=fs.INK)
    # (c) reading column: both upper ends reached by relaxation alone, prior range
    axc.set_xlim(0, 1); axc.set_ylim(-0.6, n - 0.4); axc.axis("off")
    axc.text(0.0, top, "Relaxation alone\nreaches both:", ha="left", va="bottom", fontsize=fs.PT_TEXT, color=fs.INK, linespacing=1.0)
    for (key, _), y in zip(ROWS, ys):
        lab = joint[key]
        strong = lab != "within range"
        axc.text(0.0, y, lab, ha="left", va="center", fontsize=fs.PT_TEXT, color=fs.INK if strong else fs.INK2,
                 fontweight="bold" if lab == "outside range only" else "normal")
    axc.axhline(sep, xmin=0.0, xmax=0.95, color=fs.INK, lw=fs.LW_THIN, ls=(0, (1, 1.5)))
    fs.panel(axa, "a")
    fs.panel(axb, "b", dx_mm=-4.0)
    from matplotlib.lines import Line2D
    hs = [Line2D([], [], ls="none", marker="o", ms=4.2, mfc=fs.INK, mec=fs.INK, label="Prisma Fit"),
          Line2D([], [], ls="none", marker="s", ms=4.2, mfc="white", mec=fs.INK, label="Prisma")]
    axb.legend(handles=hs, loc="lower right", bbox_to_anchor=(0.88, 0.0), frameon=False, fontsize=fs.PT_TEXT, handletextpad=0.3,
               borderaxespad=0.3)
    if fs.audit(fig, "F3_adni_v22"):
        sys.exit("figstyle audit failed")
    fig.savefig(HERE / "F3_adni_v22.pdf", metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(HERE / "F3_adni_v22.png", dpi=300)
    (HERE / "fig3_adni_v22_values.json").write_text(json.dumps(dict(
        logit={f"{g}|{k}": v for (g, k), v in lg.items()}, rin={f"{g}|{k}": v for (g, k), v in rin.items()}, band=band,
        floor=[IDJ["floor_lo"], IDJ["floor_hi"]], joint=joint,
        source="adni_results/results.md (T6, T7, T8), adni_results/posthoc_b0.md, adni_results/posthoc_checks.md, tools/ident_v21.json"),
        indent=1, ensure_ascii=False), encoding="utf-8")
    print("wrote F3_adni_v22.pdf/.png, fig3_adni_v22_values.json")


if __name__ == "__main__":
    main()
