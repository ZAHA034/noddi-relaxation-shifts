"""Fig. 2 (v18): multi-site design simulation, signal-model level and fitter level (post hoc; assumed values).
Nothing is simulated, fitted or tested here; every plotted value is a field of a stored result file and is written to fig2_values.csv
(panel, series, x, y, source file, field). fig2_check.py re-reads the files and the manuscript and can fail.

Main figure F2_design_sim_v18 = panels a-e; supplementary figure FS_design_sim_power_v18 = power and vendor-linked false positives (csv panels Sa, Sb, Sc).
Panels (old Fig. 2 panel -> new):
 (a) coverage of the fraction-only difference by 95 % intervals, extra-neurite T2 only (old 2a, row S2e), by analysis
 (b) the same, T2 of both tissue compartments (old 2a, row S2b)
     analyses: M1 standard ComBat, M1c ComBat trained on controls, M2 fixed site term, M3 group x TE extrapolated to zero TE,
     M5a measured relaxation without error, M5b with 10 % error.  Markers: signal model (D1, V 0, balanced, H0), fitter SNR 10, 20, 40 (V 0).
 (c) second TE: coverage against spacing, extra-neurite T2 only; (d) the same, both compartments (new; fitter level, V 0.10;
     first TE 70 ms solid/filled, 92 ms dashed/open; signal-model M6a at 30 ms, V 0.10, as a diamond); 0.93 rule line
 (e) second TE: mean 95 % interval width (logit) against spacing, fraction difference of extra-neurite size (S1e)
 (f, g) power against fraction-only differences of the same apparent sizes, extra-neurite size (S1e) and both-compartment size (S1b) (old 2b)
 (h) group x TE false-positive rate with a vendor-linked effect (H2, S0), signal model only (old 2c)
Run: PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR=<scratch> python -B fig2_v18.py
"""
import sys

sys.dont_write_bytecode = True
import csv
import glob
import importlib.util
import json
import os
import pathlib

import matplotlib

matplotlib.use("Agg")
from matplotlib.lines import Line2D

SRC = "<repo>/decomp/manuscript/figures/src"
REP = "<repo>/decomp/results"
SIM = "analyses/63_design_simulation_fitter_output/out/stage2"
HERE = pathlib.Path(__file__).resolve().parent


def _load(name):
    sp = importlib.util.spec_from_file_location(name, f"{SRC}/{name}.py")
    m = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(m)
    return m


fc = _load("figcolors")
sys.modules["figcolors"] = fc
fs = _load("figstyle")

# ------------------------------------------------------------------ data access (each read is recorded)
ROWS = []


def get(d, path):
    for k in path.split("."):
        d = d[k]
    return d


_cache = {}


def jread(p):
    if p not in _cache:
        _cache[p] = json.loads(pathlib.Path(p).read_text(encoding="utf-8"))
    return _cache[p]


def rec(panel, series, x, file, field, root=None):
    d = jread(file)
    y = get(d, field)
    ROWS.append(dict(panel=panel, series=series, x=x, y=repr(float(y)), source_file=file, field=field))
    return float(y)


cells = {}
for p in sorted(glob.glob(f"{REP}/design_sim/cells/cell_*.json")):
    c = jread(p)["cell"]
    cells[(c["D"], c["S"], float(c["V"]), c["H"], c["N"])] = p
if len(cells) != 288:
    raise SystemExit(f"cells: {len(cells)} != 288")
m6 = {}
for p in sorted(glob.glob(f"{REP}/design_sim_m6/m6_cells/cell_*.json")):
    c = jread(p)["cell"]
    m6[(c["S"], float(c["V"]))] = p
if len(m6) != 16:
    raise SystemExit(f"M6 cells: {len(m6)} != 16")


def sig(S, field, D="D1", V=0.0, H="H0"):
    return cells[(D, S, V, H, "bal")], "metrics." + field


SNRS = (10, 20, 40)
TES = (70, 92)
DTES = (10, 20, 30, 40, 60)
SNR_STYLE = {10: (fc.OI["verm"], "o"), 20: (fc.OI["blue"], "s"), 40: (fc.OI["green"], "^")}
SIGCOL = fc.INK
# ------------------------------------------------------------------ main figure
LW = fs.LW_THIN


def style(ax):
    ax.tick_params(labelsize=fs.PT_TEXT, width=fs.LW_AXIS, length=2.5)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_linewidth(fs.LW_AXIS)


def pt(ax, x, y, col, mk, filled=True, ms=4.2, **kw):
    ax.plot([x], [y], ls="none", marker=mk, ms=ms, mfc=col if filled else "white", mec=col if not filled else "white",
            mew=0.9 if not filled else 0.5, color=col, zorder=3, clip_on=False, **kw)


def lines(ax, panel, S, field, fn, ykind):
    for snr in SNRS:
        col, mk = SNR_STYLE[snr]
        for te in TES:
            xs, ys = [], []
            for dt in DTES:
                ys.append(rec(panel, f"fitter SNR {snr}, first TE {te}", dt, f"{SIM}/B_{S}_v10_snr{snr}_te{te}.json", f"metrics.X{dt}.{field}"))
                xs.append(dt)
            ax.plot(xs, ys, color=col, lw=fs.LW_DATA, ls="-" if te == 70 else (0, (3, 1.6)), marker=mk, ms=3.6,
                    mfc=col if te == 70 else "white", mec=col, mew=0.8, zorder=3, clip_on=False)


AN = [("M1", "Standard ComBat"), ("M1c", "ComBat, controls only"), ("M2", "Fixed site term"),
      ("M3_te0", "Group × TE, zero TE"), ("M5a", "Measured relaxation, exact"), ("M5b", "Measured relaxation, 10 % error")]
ya = {k: len(AN) - 1 - i for i, (k, _) in enumerate(AN)}
off = {"sig": 0.27, 10: 0.09, 20: -0.09, 40: -0.27}
fig = fs.new_fig(190.0, 118.0)
for letter, S, x0 in (("a", "S2e", 48.0), ("b", "S2b", 118.0)):
    ax = fs.ax_mm(fig, x0, 72.0, 58.0, 32.0)
    for k, _ in AN:
        f, fld = sig(S, f"{k}.coverage")
        pt(ax, rec(letter, "signal model", k, f, fld), ya[k] + off["sig"], SIGCOL, "D", ms=3.8)
        for snr in SNRS:
            pt(ax, rec(letter, f"fitter SNR {snr}", k, f"{SIM}/A_{S}_v00_snr{snr}.json", f"metrics.{k}.coverage"), ya[k] + off[snr], *SNR_STYLE[snr])
    ax.axvline(0.95, color=fc.INK2, lw=LW, ls=(0, (3, 2)), zorder=1)
    ax.set_xlim(-0.03, 1.03)
    ax.set_ylim(-0.6, len(AN) - 0.4)
    ax.set_xticks([0, 0.5, 0.95])
    ax.set_xticklabels(["0", "0.5", "0.95"])
    ax.set_xlabel("Coverage of the fraction-only difference", fontsize=fs.PT_TEXT)
    ax.set_yticks([ya[k] for k, _ in AN])
    ax.set_yticklabels([n for _, n in AN] if letter == "a" else [], fontsize=fs.PT_TEXT)
    fs.hgrid(ax, "x")
    style(ax)
    fs.panel(ax, letter, "Extra-neurite T2 only" if letter == "a" else "T2 of both compartments", dx_mm=-46.0 if letter == "a" else -3.0)

geo = {"c": (17.0, 46.0), "d": (80.0, 46.0), "e": (144.0, 40.0)}
sp_ax = {k: fs.ax_mm(fig, v[0], 12.0, v[1], 30.0) for k, v in geo.items()}
for letter, S in (("c", "S2e"), ("d", "S2b")):
    ax = sp_ax[letter]
    lines(ax, letter, S, "coverage", None, None)
    v = rec(letter, "signal model M6a", 30, m6[(S, 0.1)], "metrics.M6a.coverage")
    pt(ax, 30, v, SIGCOL, "D", ms=3.8)
    ax.axhline(0.93, color=fc.INK2, lw=LW, ls=(0, (3, 2)), zorder=1)
    ax.axhline(0.95, color=fc.MUTED, lw=LW, ls=(0, (1, 2)), zorder=1)
    ax.text(6, 0.9235, "rule: 0.93", fontsize=fs.PT_TEXT, color=fc.INK2, ha="left", va="top")
    ax.text(64.5, 0.9685, "nominal: 0.95", fontsize=fs.PT_TEXT, color=fc.INK2, ha="right", va="center")
    ax.set_ylim(0.88, 0.99)
    ax.set_yticks([0.88, 0.93, 0.98])
    ax.set_xlim(5, 65)
    ax.set_xticks([10, 20, 30, 40, 60])
    ax.set_xlabel("Spacing of the second TE (ms)", fontsize=fs.PT_TEXT)
    if letter == "c":
        ax.set_ylabel("Coverage", fontsize=fs.PT_TEXT)
    fs.hgrid(ax, "y")
    style(ax)
    fs.panel(ax, letter, "Extra-neurite T2 only" if letter == "c" else "T2 of both compartments", dx_mm=-13.0 if letter == "c" else -11.0)
ax = sp_ax["e"]
lines(ax, "e", "S1e", "mean_width", None, None)
ax.set_yscale("log")
ax.set_ylim(0.08, 2.0)
ax.set_yticks([0.1, 0.3, 1.0])
ax.set_yticklabels(["0.1", "0.3", "1"])
ax.minorticks_off()
ax.set_xlim(5, 65)
ax.set_xticks([10, 20, 30, 40, 60])
ax.set_xlabel("Spacing of the second TE (ms)", fontsize=fs.PT_TEXT)
ax.set_ylabel("Interval width for a fraction\ndifference (logit)", fontsize=fs.PT_TEXT)
fs.hgrid(ax, "y")
style(ax)
fs.panel(ax, "e", "Extra-neurite-size fraction difference", dx_mm=-13.0)

h1 = [Line2D([], [], ls="none", marker="D", ms=3.8, mfc=SIGCOL, mec="white", color=SIGCOL, label="Signal model")]
for snr in SNRS:
    h1.append(Line2D([], [], ls="none", marker=SNR_STYLE[snr][1], ms=4.2, mfc=SNR_STYLE[snr][0], mec="white", color=SNR_STYLE[snr][0],
                     label=f"Fitter, SNR {snr}"))
fig.legend(handles=h1, loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=4, frameon=False, fontsize=fs.PT_TEXT,
           handletextpad=0.3, columnspacing=1.6)
h2 = [Line2D([], [], color=fc.INK2, lw=fs.LW_DATA, ls="-", marker="o", ms=3.6, mfc=fc.INK2, mec=fc.INK2, label="First TE 70 ms"),
      Line2D([], [], color=fc.INK2, lw=fs.LW_DATA, ls=(0, (3, 1.6)), marker="o", ms=3.6, mfc="white", mec=fc.INK2, label="First TE 92 ms")]
fig.legend(handles=h2, loc="lower center", bbox_to_anchor=(0.5, 0.405), ncol=2, frameon=False, fontsize=fs.PT_TEXT,
           handletextpad=0.5, columnspacing=2.0)
probs = fs.audit(fig, "F2_design_sim_v18")
if probs:
    raise SystemExit(f"audit: {probs}")
fig.savefig(HERE / "F2_design_sim_v18.pdf", metadata={"CreationDate": None, "ModDate": None})
fig.savefig(HERE / "F2_design_sim_v18.png", dpi=300)

# ------------------------------------------------------------------ supplementary figure: power and vendor-linked false positives
PW = [("M3_te0", "Group × TE, zero TE"), ("M5b", "Measured relaxation, 10 % error"), ("M6a", "Second TE, +30 ms")]
yp = {k: len(PW) - 1 - i for i, (k, _) in enumerate(PW)}
figs = fs.new_fig(190.0, 66.0)
for letter, S, x0, ttl in (("Sa", "S1e", 48.0, "Extra-neurite size"), ("Sb", "S1b", 100.0, "Both-compartment size")):
    ax = fs.ax_mm(figs, x0, 14.0, 36.0, 34.0)
    for k, _ in PW:
        if k == "M6a":
            pt(ax, rec(letter, "signal model", k, m6[(S, 0.0)], "metrics.M6a.reject"), yp[k] + off["sig"], SIGCOL, "D", ms=3.8)
            if S == "S1e":      # fitter level, 30 ms spacing, first TE 70 (filled) and 92 ms (open); between-person relaxation variation 0.10
                for snr in SNRS:
                    for te in TES:
                        v = rec(letter, f"fitter SNR {snr}, first TE {te}", k, f"{SIM}/B_S1e_v10_snr{snr}_te{te}.json", "metrics.X30.reject")
                        pt(ax, v, yp[k] + off[snr], SNR_STYLE[snr][0], SNR_STYLE[snr][1], filled=(te == 70))
            continue
        f, fld = sig(S, f"{k}.reject")
        pt(ax, rec(letter, "signal model", k, f, fld), yp[k] + off["sig"], SIGCOL, "D", ms=3.8)
        for snr in SNRS:
            pt(ax, rec(letter, f"fitter SNR {snr}", k, f"{SIM}/A_{S}_v00_snr{snr}.json", f"metrics.{k}.reject"), yp[k] + off[snr], *SNR_STYLE[snr])
    ax.set_xlim(-0.03, 1.03)
    ax.set_ylim(-0.6, len(PW) - 0.4)
    ax.set_xticks([0, 0.5, 1.0])
    ax.set_xlabel("Power", fontsize=fs.PT_TEXT)
    ax.set_yticks([yp[k] for k, _ in PW])
    ax.set_yticklabels([n for _, n in PW] if letter == "Sa" else [], fontsize=fs.PT_TEXT)
    fs.hgrid(ax, "x")
    style(ax)
    fs.panel(ax, "a" if letter == "Sa" else "b", ttl, dx_mm=-46.0 if letter == "Sa" else -3.0)
ax = fs.ax_mm(figs, 160.0, 14.0, 26.0, 34.0)
for i, D in enumerate(("D1", "D2")):
    f, fld = sig("S0", "M3_slope.reject", D=D, H="H2")
    pt(ax, rec("Sc", "signal model", {"D1": "ON-Harmony TEs", "D2": "TEs within vendor"}[D], f, fld), 1 - i, SIGCOL, "D", ms=3.8)
ax.axvline(0.05, color=fc.INK2, lw=LW, ls=(0, (3, 2)), zorder=1)
ax.set_xlim(0, 0.12)
ax.set_xticks([0, 0.05, 0.10])
ax.set_xticklabels(["0", "0.05", "0.10"])
ax.set_ylim(-0.5, 1.5)
ax.set_yticks([1, 0])
ax.set_yticklabels(["ON-Harmony\nTEs", "TEs within\nvendor"], fontsize=fs.PT_TEXT)
ax.set_xlabel("False-positive group × TE", fontsize=fs.PT_TEXT)
fs.hgrid(ax, "x")
style(ax)
fs.panel(ax, "c", "Vendor-linked effect", dx_mm=-17.0)
h3 = h1 + [Line2D([], [], ls="none", marker="o", ms=4.2, mfc=fc.INK2, mec="white", label="second TE: first TE 70 ms"),
           Line2D([], [], ls="none", marker="o", ms=4.2, mfc="white", mec=fc.INK2, mew=0.9, label="first TE 92 ms")]
figs.legend(handles=h3, loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=6, frameon=False, fontsize=fs.PT_TEXT, handletextpad=0.2,
            columnspacing=0.9)
probs = fs.audit(figs, "FS_design_sim_power_v18")
if probs:
    raise SystemExit(f"audit: {probs}")
figs.savefig(HERE / "FS_design_sim_power_v18.pdf", metadata={"CreationDate": None, "ModDate": None})
figs.savefig(HERE / "FS_design_sim_power_v18.png", dpi=300)
with open(HERE / "fig2_values.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=["panel", "series", "x", "y", "source_file", "field"])
    w.writeheader()
    w.writerows(ROWS)
print("wrote F2_design_sim_v18, FS_design_sim_power_v18 (.pdf/.png) and fig2_values.csv with", len(ROWS), "values")
