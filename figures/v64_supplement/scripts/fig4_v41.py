"""Fig. 4 (v41): with equal neurite fractions and a T2 difference only, what each analysis reports (simulation).
    unset VIRTUAL_ENV; MPLCONFIGDIR=<scratch> PYTHONDONTWRITEBYTECODE=1 nice -n 15 python3 -I -B fig4_v41.py

Same values as figures_v19/fig4_v23.py (every value is a field of a stored result file, read-only; nothing is simulated here):
(a, b) single TE, groups differing only in extra-neurite T2 (S2e) or in T2 of both compartments (S2b), no between-person variation
(design D1, H0, balanced): fitter output at SNR 20 (filled circle and bar: mean estimate and mean 95 % interval) and signal model
(open diamond); coverage at SNR 20 printed at the right.
(c) a second TE in every participant (S2e, first TE 70 ms, between-person relaxation variation 0.10 = ledger N-1252, read from the
result files' cell record): mean estimate and mean 95 % interval against the spacing, SNR 10, 20, 40.
v41 changes (owner decisions): coverage numbers in ink (no color codes good or poor coverage); (c) y-axis says logit; SNR labels
outside the bands in ink; house palette (vermillion: the site-adjustment rows, whose bias reads as a deficit; blue: TE or relaxation
rows); the (c) design (between-person variation 0.10) is checked here and stated in the caption.
Guards as v23: N-1024, N-1025, N-1222, N-1223, N-1226, N-1227, N-1291; plus N-1252 (design of (c)) and N-1235/N-1236 (coverage
range of (c) over 10-40 ms at SNR 10-40).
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
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

NAME = "Fig4_v41"
REP = "<repo>/decomp/results"
SIM = str(S.X15 / "rev_v17q/sim/out/stage2")
ROWS, _cache = [], {}


def val(panel, series, x, file, field):
    if file not in _cache:
        _cache[file] = json.loads(pathlib.Path(file).read_text(encoding="utf-8"))
    d = _cache[file]
    for k in field.split("."):
        d = d[k]
    ROWS.append(dict(panel=panel, series=series, x=x, y=float(d), source_file=file, field=field))
    return float(d)


cells = {}
for p in sorted(glob.glob(f"{REP}/design_sim/cells/cell_*.json")):
    c = json.loads(pathlib.Path(p).read_text(encoding="utf-8"))["cell"]
    cells[(c["D"], c["S"], float(c["V"]), c["H"], c["N"])] = p
if len(cells) != 288:
    sys.exit(f"cells {len(cells)}")
AN = [("M1", "ComBat"), ("M1c", "ComBat, controls only"), ("M2", "Fixed site term"),
      ("M3_te0", "Group × TE term"), ("M5a", "Measured relaxation"), ("M5b", "… with 10 % error")]
SITE = {"M1", "M1c", "M2"}
YP = {k: (len(AN) - 1 - i) + (0.45 if k in SITE else 0.0) for i, (k, _) in enumerate(AN)}
DTES = (10, 20, 30, 40, 60)

W, H = 190.0, 78.0
fig = S.new_fig(W, H)
TOP = H - 4.2
XL = (-0.36, 0.36)
AW = 38.0
shown = []
for letter, Sx, x0, hdr in (("a", "S2e", 42.0, "Longer extra-neurite T2"), ("b", "S2b", 94.0, "Longer T2, both compartments")):
    ax = S.ax_mm(fig, x0, 16.0, AW, 44.0)
    cf = cells[("D1", Sx, 0.0, "H0", "bal")]
    ax.axvspan(XL[0], 0, color="#fbf1ea", lw=0, zorder=0)          # the side where a difference reads as a deficit
    ax.axvline(0, color=S.INK, lw=0.8, zorder=1)
    for k, _ in AN:
        col = S.LOSS if k in SITE else S.RELAX
        b = val(letter, "fitter SNR 20 bias", k, f"{SIM}/A_{Sx}_v00_snr20.json", f"metrics.{k}.bias")
        w = val(letter, "fitter SNR 20 mean width", k, f"{SIM}/A_{Sx}_v00_snr20.json", f"metrics.{k}.mean_width")
        cov = val(letter, "fitter SNR 20 coverage", k, f"{SIM}/A_{Sx}_v00_snr20.json", f"metrics.{k}.coverage")
        sb = val(letter, "signal model bias", k, cf, f"metrics.{k}.bias")
        scov = val(letter, "signal model coverage", k, cf, f"metrics.{k}.coverage")
        if k in SITE and not (b + w / 2 < 0 and cov < 0.1 and scov < 0.1):
            sys.exit(f"{Sx} {k}: the site-adjustment interval does not exclude 0")
        if k not in SITE and not 0.94 <= scov <= 0.97:
            sys.exit(f"{Sx} {k}: signal-model coverage {scov}")
        if k == "M1":
            S.check("N-1024" if Sx == "S2e" else "N-1025", sb, None, tol=1e-12)
            S.check("N-1222" if Sx == "S2e" else "N-1223", b, None, tol=1e-12)
            S.check("N-1226" if Sx == "S2e" else "N-1227", cov, None, tol=1e-12)
        if k == "M5a" and Sx == "S2e":
            S.check("N-1291", cov, None, tol=1e-12)
        y = YP[k]
        ax.plot([b - w / 2, b + w / 2], [y, y], color=col, lw=S.LW_BOLD, zorder=3, clip_on=False)
        ax.plot(b, y, "o", ms=5.4, mfc=col, mec="white", mew=0.8, zorder=4)
        ax.plot(sb, y + 0.32, "D", ms=3.4, mfc="white", mec=S.INK, mew=0.7, zorder=4)
        ct = f"{cov:.2f}"
        shown.append(float(ct))
        ax.text(1.06, y, ct, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=S.PT_TEXT, color=S.INK,
                clip_on=False, zorder=6)
    ax.text(1.04, len(AN) + 0.12, "coverage\nat SNR 20", transform=ax.get_yaxis_transform(), ha="left", va="bottom",
            fontsize=S.PT_TEXT, linespacing=0.95, color=S.INK2, clip_on=False, zorder=6)
    ax.set_xlim(*XL); ax.set_ylim(-0.6, len(AN) - 0.1)
    ax.set_xticks([-0.3, -0.15, 0, 0.15, 0.3]); ax.set_xticklabels(["−0.3", "−0.15", "0", "0.15", "0.3"])
    ax.set_yticks([YP[k] for k, _ in AN])
    ax.set_yticklabels([n for _, n in AN] if letter == "a" else [])
    ax.tick_params(axis="y", length=0, pad=4, labelcolor=S.INK)
    S.despine(ax, left=False)
    ax.text(0.012, len(AN) - 0.25, "truth", ha="left", va="center", fontsize=S.PT_TEXT, color=S.INK, fontweight="bold",
            path_effects=S.halo(), zorder=6)
    if letter == "a":
        ax.text(0.02, (YP["M1c"] + YP["M2"]) / 2, "← false deficit:\nmisses truth", ha="left", va="center",
                fontsize=S.PT_TEXT, color=S.LOSS_T, fontweight="bold", linespacing=1.05, path_effects=S.halo(), zorder=6)
    S.header(fig, x0 - 2.0, TOP, letter, hdr)
c = S.canvas(fig)
fig.text((42.0 + 94.0 + AW) / 2 / W, 5.4 / H, "Estimated fraction difference (logit); truth 0", ha="center", va="baseline",
         fontsize=S.PT_LABEL, color=S.INK)
for y0, y1, txt, col in ((16.0 + 44.0 * (3.4 / (len(AN) + 0.5)), 16.0 + 44.0 * ((len(AN) - 0.15) / (len(AN) + 0.5)),
                          "site\nadjustment", S.LOSS_T),
                         (16.0 + 44.0 * (0.1 / (len(AN) + 0.5)), 16.0 + 44.0 * (2.9 / (len(AN) + 0.5)),
                          "TE or\nrelaxation", S.RELAX_T)):
    c.plot([3.2, 3.2], [y0, y1], color=col, lw=1.2)
    c.text(4.6, (y0 + y1) / 2, txt, rotation=90, ha="left", va="center", fontsize=S.PT_TEXT, color=col, fontweight="bold",
           linespacing=1.0)

# ------------------------------------------------------------------------------------------------ (c)
ax = S.ax_mm(fig, 157.0, 16.0, 22.0, 44.0)
ax.axhline(0, color=S.INK, lw=0.8, zorder=1)
ends = {}
covs = []
for snr, alpha in ((10, 0.55), (20, 0.65), (40, 0.75)):
    bs, ws = [], []
    f = f"{SIM}/B_S2e_v10_snr{snr}_te70.json"
    if pathlib.Path(f).exists():
        cell = json.loads(pathlib.Path(f).read_text(encoding="utf-8"))["cell"]
        S.check("N-1252", float(cell["v"]), 2, tol=1e-12)            # the (c) design: between-person variation 0.10
        S.check("N-1245", float(cell["base"]), 0, tol=1e-12)          # first TE of the second-TE design (caption ID)
        if cell["base"] != S.ledger("N-100"):
            sys.exit("(c) first TE is not 70 ms")
    for dt in DTES:
        bs.append(val("c", f"fitter SNR {snr} bias", dt, f, f"metrics.X{dt}.bias"))
        ws.append(val("c", f"fitter SNR {snr} mean width", dt, f, f"metrics.X{dt}.mean_width"))
        cv = val("c", f"fitter SNR {snr} coverage", dt, f, f"metrics.X{dt}.coverage")
        if dt <= 40:
            covs.append(cv)
    bs, ws = np.array(bs), np.array(ws)
    ax.fill_between(DTES, bs - ws / 2, bs + ws / 2, color=S.SNR_RAMP[snr], alpha=alpha, lw=0, zorder=2)
    ax.plot(DTES, bs, color=S.SNR_RAMP[snr] if snr != 10 else "#5f9dcb", lw=S.LW_DATA, zorder=3)
    ends[snr] = float(bs[-1] + ws[-1] / 2)
for snr in (10, 20, 40):                                   # guard only (not drawn): the first TE of 92 ms
    d92 = json.loads(pathlib.Path(f"{SIM}/B_S2e_v10_snr{snr}_te92.json").read_text(encoding="utf-8"))["metrics"]
    covs += [float(d92[f"X{dt}"]["coverage"]) for dt in (10, 20, 30, 40)]
S.check("N-1235", min(covs), 3, tol=1e-12); S.check("N-1236", max(covs), 3, tol=1e-12)   # 10-40 ms, SNR 10-40, both TEs
ax.set_xlim(8, 61); ax.set_ylim(-0.8, 0.8)
ax.set_xticks([10, 20, 30, 40, 60])
ax.set_yticks([-0.8, -0.4, 0, 0.4, 0.8]); ax.set_yticklabels(["−0.8", "−0.4", "0", "0.4", "0.8"])
ax.set_xlabel("Second-TE spacing (ms)")
ax.set_ylabel("Estimated fraction difference (logit)")
S.despine(ax)
# SNR labels in ink, right of the band ends (spread to stay apart), with a short leader to each band edge
ylab = {10: max(ends[10], 0.42), 20: None, 40: None}
ylab[20] = min(ends[20], ylab[10] - 0.17); ylab[40] = min(ends[40], ylab[20] - 0.17)
for snr in (10, 20, 40):
    ax.annotate(f"SNR {snr}", (60, ends[snr]), xytext=(63.5, ylab[snr]), textcoords="data", ha="left", va="center",
                fontsize=S.PT_TEXT, color=S.INK, annotation_clip=False,
                arrowprops=dict(arrowstyle="-", lw=0.5, color=S.INK2, shrinkA=0.5, shrinkB=0.5))
S.header(fig, 142.5, TOP, "c", "A second TE: valid but wide")
hs = [Line2D([], [], color=S.INK2, lw=S.LW_BOLD, marker="o", ms=5.0, mfc=S.INK2, mec="white",
             label="fitter output (SNR 20): mean and 95 % interval"),
      Line2D([], [], ls="none", marker="D", ms=3.4, mfc="white", mec=S.INK, mew=0.7, label="signal model (no noise)")]
fig.legend(handles=hs, loc="upper left", bbox_to_anchor=(4.0 / W, (H - 7.2) / H), ncol=1, frameon=False,
           fontsize=S.PT_TEXT, handletextpad=0.4, borderaxespad=0.2)

allowed = [0, 10, 20, 40, 95] + shown
S.audit(fig, NAME, allowed, skip_numbers=("10 % error",))
with open(S.OUT / f"{NAME}_values.csv", "w", newline="", encoding="utf-8") as fh:
    wr = csv.DictWriter(fh, fieldnames=["panel", "series", "x", "y", "source_file", "field"])
    wr.writeheader(); wr.writerows(ROWS)
S.save(fig, NAME, dict(figure="Fig. 4 (v41)", coverage_printed=shown, values_csv=f"{NAME}_values.csv",
                       guards=["N-1024", "N-1025", "N-1222", "N-1223", "N-1226", "N-1227", "N-1291", "N-1252", "N-1235",
                               "N-1236", "N-1245"]))
