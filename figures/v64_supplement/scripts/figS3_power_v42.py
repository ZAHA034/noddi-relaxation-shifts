"""Supplementary Fig. S3 (v42 restyle of FS_design_sim_power_v18): power and vendor-linked false positives (design simulation).
    unset VIRTUAL_ENV; MPLCONFIGDIR=<scratch> PYTHONDONTWRITEBYTECODE=1 nice -n 15 python3 -I -B figS3_power_v42.py

Same values, same panels as rev_v18/figures_v18/fig2_v18.py (supplementary part): every value is read again from the stored
result file and field that fig2_v18.py read, and must equal the value that fig2_v18.py wrote to fig2_values.csv (panels Sa, Sb,
Sc; exact). Only the look changes (house_style_v41): Liberation Sans; the fitter SNR levels in a neutral gray ramp with three
marker shapes (no hue: blue means relaxation and vermillion neurite loss in the main figures, and these panels are about
fraction-only differences and false positives); signal model in ink; text >= 7 pt at the supplement's scale (190 mm placed at
its text width, 0.87). Nothing is simulated, fitted or tested here.
"""
import csv
import glob
import importlib.util
import json
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sp = importlib.util.spec_from_file_location("house_style_v41", HERE / "house_style_v41.py")
S = importlib.util.module_from_spec(sp); sp.loader.exec_module(S)
S.use()
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

NAME = "FigS3_power_v42"
REP = "<repo>/decomp/results"
SIM = "analyses/63_design_simulation_fitter_output/out/stage2"
OLD_CSV = S.X15 / "rev_v18/figures_v18/fig2_values.csv"
SCALE = 165.6 / 190.0                      # the supplement places a 190-mm figure at its text width
PT = 8.2                                   # 8.2 x 0.87 = 7.1 pt printed
plt.rcParams.update({"font.size": PT, "axes.labelsize": PT, "xtick.labelsize": PT, "ytick.labelsize": PT,
                     "legend.fontsize": PT})

_cache = {}


def jread(p):
    if p not in _cache:
        _cache[p] = json.loads(pathlib.Path(p).read_text(encoding="utf-8"))
    return _cache[p]


def get(d, path):
    for k in path.split("."):
        d = d[k]
    return d


OLD = {}
with open(OLD_CSV, encoding="utf-8") as fh:
    for r in csv.DictReader(fh):
        if r["panel"] in ("Sa", "Sb", "Sc"):
            OLD[(r["panel"], r["series"], r["x"])] = (r["y"], r["source_file"], r["field"])
USED = set()


def rec(panel, series, x, file, field):
    y = float(get(jread(file), field))
    old = OLD.get((panel, series, str(x)))
    if old is None or old[1] != file or old[2] != field or repr(y) != old[0]:
        sys.exit(f"{panel} {series} {x}: {y!r} from {file}:{field} differs from fig2_values.csv {old}")
    USED.add((panel, series, str(x)))
    return y


cells = {}
for p in sorted(glob.glob(f"{REP}/design_sim/cells/cell_*.json")):
    c = jread(p)["cell"]
    cells[(c["D"], c["S"], float(c["V"]), c["H"], c["N"])] = p
m6 = {}
for p in sorted(glob.glob(f"{REP}/design_sim_m6/m6_cells/cell_*.json")):
    c = jread(p)["cell"]
    m6[(c["S"], float(c["V"]))] = p
if len(cells) != 288 or len(m6) != 16:
    sys.exit(f"cells {len(cells)} / M6 cells {len(m6)}")


def sig(S_, field, D="D1", V=0.0, H="H0"):
    return cells[(D, S_, V, H, "bal")], "metrics." + field


SNRS, TES = (10, 20, 40), (70, 92)
SNR_STYLE = {10: ("#a3a3a3", "o"), 20: ("#6b6b6b", "s"), 40: ("#2b2b2b", "^")}
SIGCOL = S.INK
off = {"sig": 0.27, 10: 0.09, 20: -0.09, 40: -0.27}


def pt(ax, x, y, col, mk, filled=True, ms=4.6):
    ax.plot([x], [y], ls="none", marker=mk, ms=ms, mfc=col if filled else "white", mec=col if not filled else "white",
            mew=0.9 if not filled else 0.5, color=col, zorder=3, clip_on=False)


PW = [("M3_te0", "Group × TE,\nzero TE"), ("M5b", "Measured relaxation,\n10 % error"), ("M6a", "Second TE,\n+30 ms")]
yp = {k: len(PW) - 1 - i for i, (k, _) in enumerate(PW)}
W, H = 190.0, 72.0
fig = S.new_fig(W, H)
TOP = H - 13.0
for letter, S_, x0, ttl in (("Sa", "S1e", 44.0, "Extra-neurite size"), ("Sb", "S1b", 92.0, "Both-compartment size")):
    ax = S.ax_mm(fig, x0, 13.0, 38.0, 40.0)
    for k, _ in PW:
        if k == "M6a":
            pt(ax, rec(letter, "signal model", k, m6[(S_, 0.0)], "metrics.M6a.reject"), yp[k] + off["sig"], SIGCOL, "D", ms=4.2)
            if S_ == "S1e":
                for snr in SNRS:
                    for te in TES:
                        v = rec(letter, f"fitter SNR {snr}, first TE {te}", k, f"{SIM}/B_S1e_v10_snr{snr}_te{te}.json",
                                "metrics.X30.reject")
                        pt(ax, v, yp[k] + off[snr], SNR_STYLE[snr][0], SNR_STYLE[snr][1], filled=(te == 70))
            continue
        f, fld = sig(S_, f"{k}.reject")
        pt(ax, rec(letter, "signal model", k, f, fld), yp[k] + off["sig"], SIGCOL, "D", ms=4.2)
        for snr in SNRS:
            pt(ax, rec(letter, f"fitter SNR {snr}", k, f"{SIM}/A_{S_}_v00_snr{snr}.json", f"metrics.{k}.reject"),
               yp[k] + off[snr], *SNR_STYLE[snr])
    ax.set_xlim(-0.03, 1.03); ax.set_ylim(-0.6, len(PW) - 0.4)
    ax.set_xticks([0, 0.5, 1.0]); ax.set_xticklabels(["0", "0.5", "1"])
    ax.set_xlabel("Power")
    ax.set_yticks([yp[k] for k, _ in PW])
    ax.set_yticklabels([n for _, n in PW] if letter == "Sa" else [])
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color=S.GRID, lw=0.5, zorder=0); ax.set_axisbelow(True)
    S.despine(ax)
    S.header(fig, x0 - (42.0 if letter == "Sa" else 1.0), TOP, "a" if letter == "Sa" else "b", ttl, scale=PT / 7.0)
ax = S.ax_mm(fig, 158.0, 13.0, 29.0, 40.0)
for i, D in enumerate(("D1", "D2")):
    f, fld = sig("S0", "M3_slope.reject", D=D, H="H2")
    pt(ax, rec("Sc", "signal model", {"D1": "ON-Harmony TEs", "D2": "TEs within vendor"}[D], f, fld), 1 - i, SIGCOL, "D",
       ms=4.2)
ax.axvline(0.05, color=S.INK2, lw=S.LW_REF, ls=(0, (3, 2)), zorder=1)
ax.set_xlim(0, 0.12); ax.set_xticks([0, 0.05, 0.10]); ax.set_xticklabels(["0", "0.05", "0.10"])
ax.set_ylim(-0.5, 1.5); ax.set_yticks([1, 0]); ax.set_yticklabels(["ON-Harmony\nTEs", "TEs within\nvendor"])
ax.tick_params(axis="y", length=0)
ax.set_xlabel("False-positive group × TE")
ax.grid(axis="x", color=S.GRID, lw=0.5, zorder=0); ax.set_axisbelow(True)
S.despine(ax)
S.header(fig, 138.0, TOP, "c", "Vendor-linked effect", scale=PT / 7.0)
hs = [Line2D([], [], ls="none", marker="D", ms=4.2, mfc=SIGCOL, mec="white", color=SIGCOL, label="signal model")]
for snr in SNRS:
    hs.append(Line2D([], [], ls="none", marker=SNR_STYLE[snr][1], ms=4.6, mfc=SNR_STYLE[snr][0], mec="white",
                     color=SNR_STYLE[snr][0], label=f"fitter, SNR {snr}"))
hs += [Line2D([], [], ls="none", marker="o", ms=4.6, mfc=S.INK2, mec="white", label="second TE: first TE 70 ms"),
       Line2D([], [], ls="none", marker="o", ms=4.6, mfc="white", mec=S.INK2, mew=0.9, label="first TE 92 ms")]
fig.legend(handles=hs, loc="upper left", bbox_to_anchor=(2.0 / W, 1.0 - 1.0 / H), ncol=3, frameon=False,
           handletextpad=0.3, columnspacing=1.6, labelspacing=0.35)
if len(USED) != len(OLD):
    sys.exit(f"{len(OLD) - len(USED)} values of fig2_values.csv (Sa, Sb, Sc) were not drawn")
S.audit(fig, NAME, [10, 20, 40, 70, 92], scale=SCALE)
S.save(fig, NAME, dict(figure="Supplementary Fig. S3 (v42 restyle of FS_design_sim_power_v18)", n_values=len(USED),
                       values_equal_to=str(OLD_CSV.relative_to(S.X15)), scale_in_supplement=round(SCALE, 4)))
