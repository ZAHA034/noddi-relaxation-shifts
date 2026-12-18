"""Supplementary figure (v41): the both-compartment nomogram, moved from Fig. 2 (b) of v40 (owner decision: kept, not dropped).
    unset VIRTUAL_ENV; MPLCONFIGDIR=<scratch> PYTHONDONTWRITEBYTECODE=1 nice -n 15 python3 -I -B figS_nomogram_both_v41.py

Shading: the lengthening of both compartmental T2s (same relative change in each) that alone gives a patient - control NDI
difference at a TE (control NDI 0.60, control T2 82.5 and 52 ms). Same formulas and points as v23 panel (b) and as Fig. 2 (a);
study letters as in Fig. 2. 140 mm wide (1.5 column); all text >= 7 pt at this width.
"""
import importlib.util
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent


def _load(name):
    sp = importlib.util.spec_from_file_location(name, HERE / f"{name}.py")
    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
    return m


S = _load("house_style_v41"); NC = _load("nomogram_common_v41")
S.use()
from matplotlib.lines import Line2D  # noqa: E402

NAME = "FigS_nomogram_both_v41"
N = NC.Nomo(S)
W, H = 140.0, 92.0
fig = S.new_fig(W, H)

ax = S.ax_mm(fig, 16.0, 30.0, 120.0, 54.0)
N.shade(ax, "both", ylim=(-0.10, 0.008))
band_vals = N.contour_labels(ax, fig, "both", te_at={"default": 121.0, 50: 112.0})
ax.text(61.5, -0.0975, "> 100 %", ha="left", va="bottom", fontsize=S.PT_TEXT, color="white", fontweight="bold")
ax.axhline(0, color=S.INK2, lw=S.LW_REF, zorder=2)
ax.text(129.0, 0.0012, "no difference", ha="right", va="bottom", fontsize=S.PT_TEXT, color=S.INK2)
drawn = N.studies(ax)
C, Wr = N.pts[0], N.pts[1]
lab_c = S.minus(f"MS (C): {C['dte'][0]:g} s⁻¹ → {C['both'][0]:g} %")
ax.annotate(lab_c, (C["te"], C["pat"][0] - C["ctrl"][0]), xytext=(94.5, -0.0345), textcoords="data", ha="left", va="center",
            fontsize=S.PT_TEXT, fontweight="bold", color=S.INK, zorder=6, path_effects=S.halo(),
            arrowprops=dict(arrowstyle="-", lw=0.5, color=S.INK, shrinkA=1, shrinkB=3.5))
ax.annotate("MS (W)", (Wr["te"], Wr["pat"][0] - Wr["ctrl"][0]), xytext=(78.0, -0.047), textcoords="data", ha="right",
            va="center", fontsize=S.PT_TEXT, fontweight="bold", color=S.INK, zorder=6, path_effects=S.halo(),
            arrowprops=dict(arrowstyle="-", lw=0.5, color=S.INK, shrinkA=1, shrinkB=3.5))
LPOS = {"T": (91.4, -0.0055, "left"), "M": (91.4, 0.0032, "left"), "N": (91.4, -0.0112, "left"),
        "H": (69.6, -0.0090, "right"), "S": (84.6, -0.0775, "right"), "G": (99.6, -0.0880, "left")}
for k, (x, y, ha) in LPOS.items():
    ax.text(x, y, k, ha=ha, va="center", fontsize=S.PT_TEXT, color=S.INK2, fontweight="bold", path_effects=S.halo(), zorder=6)
    if k in ("M", "T", "N"):
        ax.plot([x - 0.3, drawn[k]["te"] + 0.7], [y, drawn[k]["drawn"][0]], color=S.INK2, lw=0.4, zorder=5)
ax.set_xticks(range(60, 131, 10))
ax.set_yticks([-0.10, -0.08, -0.06, -0.04, -0.02, 0.0])
ax.set_yticklabels(["−0.10", "−0.08", "−0.06", "−0.04", "−0.02", "0"])
ax.set_xlabel("Echo time TE (ms)")
ax.set_ylabel("NDI difference, patients − controls")
S.despine(ax)
Wf, Hf = fig.get_size_inches() / S.MM
fig.text(2.0 / Wf, (H - 4.2) / Hf, "Lengthening of both compartmental T2s that alone gives the difference", fontsize=S.PT_HEAD,
         color=S.INK, va="baseline")

ky = S.ax_mm(fig, 2.0, 1.5, 136.0, 15.5); ky.axis("off"); ky.set_xlim(0, 136); ky.set_ylim(0, 15.5)
cols = [NC.KEY[:4], NC.KEY[4:]]
for ci, col in enumerate(cols):
    yk = 14.0
    for letters, name in col:
        x0 = 0.0 if ci == 0 else 74.0
        ky.text(x0, yk, letters, ha="left", va="center", fontsize=S.PT_TEXT, fontweight="bold", color=S.INK2)
        ky.text(x0 + 7.0, yk, name, ha="left", va="center", fontsize=S.PT_TEXT, color=S.INK2)
        yk -= 3.2
# legend order a, c, b: matplotlib fills columns first, so row 1 = value · range, row 2 = whiskers (C, W rounding)
hs = [Line2D([], [], ls="none", marker="o", ms=4.4, mfc=S.INK, mec="white", label="one printed value"),
      Line2D([], [], ls="none", marker="|", ms=6.0, mew=0.9, color=S.INK, label="whiskers: NDI rounding"),
      Line2D([], [], color="#7a7a7a", lw=1.1, marker="o", ms=2.8, mfc="white", mec="#7a7a7a", label="printed range")]
ky.legend(handles=hs, loc="lower left", bbox_to_anchor=(74.0 / 136, -0.04), ncol=2, frameon=False, fontsize=S.PT_TEXT,
          handletextpad=0.3, columnspacing=1.0, borderaxespad=0.0, handlelength=1.2, labelspacing=0.3)

allowed = [5, 10, 25, 50, 100] + band_vals + [abs(C["dte"][0]), C["both"][0]]
S.audit(fig, NAME, allowed, skip_numbers=("> ", "type 2 diabetes"))
S.save(fig, NAME, dict(figure="Supplementary nomogram, both compartments (v41)", points=drawn, contour_d_over_TE_printed=band_vals,
                       control=dict(NDI=N.NU, T2in=N.T2IN, T2en=N.T2EN), source="ms/v41_supplement.md Table S4; ledger"))
