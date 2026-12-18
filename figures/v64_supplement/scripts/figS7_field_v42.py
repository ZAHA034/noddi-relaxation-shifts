"""Supplementary Fig. S7 (v42 restyle of figures_v19/F3_field_v22): how far relaxation alone must go to give each lesion contrast.
    unset VIRTUAL_ENV; MPLCONFIGDIR=<scratch> PYTHONDONTWRITEBYTECODE=1 nice -n 15 python3 -I -B figS7_field_v42.py

Same field, boxes, points and strip as figures_v19/fig3_field_v22.py, read from what that script stored (read-only):
fig3_field_v22_grid.npz (the field: smallest control intra- to extra-neurite T2 ratio at which relaxation alone reaches each
point, TE 71 ms, TR 3400 ms) and fig3_field_v22_values.json (band A/B, the six contrasts of both scanner groups, the corner that
is read). Group-level values only; no participant data. Guards: every corner's zone equals the reading of tools/joint_v22.json
and the field at that corner; the H1 estimates equal their ledger rows.
Look (house_style_v41): Liberation Sans; within the prior range a blue ramp (relaxation), beyond it a vermillion ramp (a deficit
that reads as fewer neurites or less tissue), never reached hatched neutral; reported-relaxation strip in the literature grays;
original-sample marks in ink (circle Prisma Fit, square Prisma).
"""
import importlib.util
import json
import math
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sp = importlib.util.spec_from_file_location("house_style_v41", HERE / "house_style_v41.py")
S = importlib.util.module_from_spec(sp); sp.loader.exec_module(S)
S.use()
import numpy as np  # noqa: E402
from matplotlib.colors import BoundaryNorm, ListedColormap, to_hex, to_rgb  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import FancyArrowPatch, Patch, Rectangle  # noqa: E402

NAME = "FigS7_field_v42"
SRC = S.R / "figures_v19"
G = np.load(SRC / "fig3_field_v22_grid.npz")
xs, ys, Z = G["x"], G["y"], G["z"]
V = json.loads((SRC / "fig3_field_v22_values.json").read_text(encoding="utf-8"))
JV = json.loads((S.R / "tools/joint_v22.json").read_text(encoding="utf-8"))
PRIOR_HI, SEARCH_HI = V["prior_hi"], V["search_hi"]
X0, X1, Y0, Y1 = -1.75, -0.25, 0.52, 1.035
if not (math.isclose(xs[0], X0) and math.isclose(xs[-1], X1) and math.isclose(ys[0], Y0) and math.isclose(ys[-1], Y1)):
    sys.exit("grid extent differs from v22")
KEYS = {"all": "main", "pv": "pv", "deep": "deep", "core": "core", "core_pv": "core_pv", "core_deep": "core_deep"}
for g in ("G1", "G2"):
    for key, con in KEYS.items():
        row = JV["groups"][g]["rows"][con]
        d, r, z = V["corners"][f"{g}|{key}"]
        zone = "not reached" if (z is None or (isinstance(z, float) and math.isnan(z))) else \
            ("within prior" if z <= PRIOR_HI + 1e-9 else "outside prior only")
        if zone != row["reading"] or not math.isclose(d, row["delta"][2]) or not math.isclose(r, row["rin_upper"]):
            sys.exit(f"{g} {con}: stored corner {d, r, z} ({zone}) differs from joint_v22.json {row['reading']}")
S.check("N-1335", V["points"]["G1|all"][0][0], 3, tol=1e-9)
S.check("N-1362", V["points"]["G2|all"][0][0], 3, tol=1e-9)
S.check("N-1560", PRIOR_HI, 1, tol=1e-12)


def ramp(c0, c1, n):
    a, b = np.array(to_rgb(c0)), np.array(to_rgb(c1))
    return [to_hex(a + (b - a) * t) for t in np.linspace(0, 1, n)]


BLUES = ramp("#f2f7fb", "#2f7db8", 8)              # 1.0 .. 1.8: house relaxation ramp
VERMS = ramp("#fcebe0", "#e5874a", 6)              # 1.8 .. 2.4: house loss tints
LEVELS = [0.995, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0, 2.1, 2.2, 2.3, 2.405]
LAB = {"all": "All hyperintensities", "pv": "Periventricular", "deep": "Deep lesions", "core": "Lesion cores",
       "core_pv": "Periventricular cores†", "core_deep": "Deep cores"}
NEVER_FC, NEVER_EC = "#f3f3f3", "#c9c9c9"

W, H = 140.0, 126.0
fig = S.new_fig(W, H)
ax = S.ax_mm(fig, 17.0, 23.0, 103.0, 84.0)
cax = S.ax_mm(fig, 123.5, 31.0, 2.6, 68.0)
st = S.ax_mm(fig, 17.0, 110.0, 103.0, 8.0)
ax.add_patch(Rectangle((X0, Y0), X1 - X0, Y1 - Y0, fc=NEVER_FC, ec=NEVER_EC, lw=0, hatch="....", zorder=0))
cmap = ListedColormap(BLUES + VERMS)
norm = BoundaryNorm(LEVELS, cmap.N)
cf = ax.contourf(xs, ys, Z, levels=LEVELS, cmap=cmap, norm=norm, zorder=1, antialiased=True)
ax.contour(xs, ys, Z, levels=[1.2, 1.4, 1.6, 2.1], colors="white", linewidths=0.45, alpha=0.95, zorder=2)
ax.contour(xs, ys, Z, levels=[PRIOR_HI], colors=S.RELAX_T, linewidths=1.1, zorder=2.2)
xl = xs[np.nanargmin(np.abs(np.where(np.isnan(Z[-1]), 9, Z[-1]) - PRIOR_HI))]
ax.text(xl + 0.018, 1.022, "prior limit", ha="left", va="top", color=S.RELAX_T, fontweight="bold", zorder=6,
        path_effects=S.halo())
reach = np.where(np.isnan(Z), 0.0, 1.0)
ax.contour(xs, ys, reach, levels=[0.5], colors=S.LOSS_T, linewidths=0.8, zorder=2.2)
ax.axhline(1.0, color=S.INK2, lw=0.5, zorder=2.3)
ax.add_patch(FancyArrowPatch((X1 - 0.03, 1.0), (X1 - 0.30, 1.0), arrowstyle="-|>", mutation_scale=7, lw=1.1, color=S.RELAX_T,
                             zorder=5))
ax.text(X1 - 0.02, 1.006, "longer extra-neurite T2 alone", ha="right", va="bottom", color=S.RELAX_T, fontweight="bold",
        zorder=6, path_effects=S.halo())
col = Z[:, -1]
y_floor = float(ys[np.argmax(~np.isnan(col))])
if not (Y0 < y_floor < 0.70):
    sys.exit(f"floor at the right edge {y_floor}")
ax.text(X1 - 0.02, y_floor + 0.006, "lowest b0 ratio that relaxation reaches", ha="right", va="bottom", color=S.LOSS_T,
        fontweight="bold", zorder=6, path_effects=S.halo())
ax.text(-0.33, 0.95, "Reachable by\nrelaxation alone", ha="right", va="top", fontsize=8.5, color=S.RELAX_T, fontweight="bold",
        linespacing=1.15, zorder=6, path_effects=S.halo())
ax.text(-0.33, 0.548, "Not reachable: fewer\nneurites or less tissue", ha="right", va="bottom", fontsize=8.5, color=S.LOSS_T,
        fontweight="bold", linespacing=1.15, zorder=6, path_effects=S.halo())
pts = {tuple(k.split("|")): v for k, v in V["points"].items()}
for (g, key), (d, r) in pts.items():
    top = V["corners"][f"{g}|{key}"][1]
    ax.add_patch(Rectangle((d[1], r[1]), d[2] - d[1], top - r[1], fc=(1, 1, 1, 0.45), ec=S.INK, lw=0.55, zorder=3))
for (g, key), (d, r) in pts.items():
    m, fc_ = ("o", S.INK) if g == "G1" else ("s", "white")
    ax.plot(d[0], r[0], marker=m, ms=5.6, mfc="white", mec="white", mew=1.6, ls="none", zorder=4)
    ax.plot(d[0], r[0], marker=m, ms=4.4, mfc=fc_, mec=S.INK, mew=0.9, ls="none", zorder=4.1)
lab_pos = {"deep": (0.04, 0.0, "left"), "core_deep": (-0.08, 0.0, "right"), "all": (0.05, -0.006, "left"),
           "pv": (-0.055, 0.0, "right"), "core": (0.05, -0.014, "left"), "core_pv": (0.0, -0.042, "center")}
for key, (dx, dy, ha) in lab_pos.items():
    d = (pts[("G1", key)][0][0] + pts[("G2", key)][0][0]) / 2
    r = (pts[("G1", key)][1][0] + pts[("G2", key)][1][0]) / 2
    ax.text(d + dx, r + dy, LAB[key], ha=ha, va="center", fontsize=7.5, color=S.INK, zorder=6, path_effects=S.halo())
a0, a1 = (-0.50, 0.700), (-0.64, 0.775)
ax.add_patch(FancyArrowPatch(a0, a1, arrowstyle="-|>", mutation_scale=7, lw=0.8, color=S.INK2, zorder=5))
ax.text(a0[0] + 0.012, a0[1] - 0.004, "noise floor", ha="left", va="top", color=S.INK2, zorder=6, path_effects=S.halo())
ax.set_xlim(X0, X1); ax.set_ylim(Y0, Y1)
ax.set_xticks([-1.6, -1.4, -1.2, -1.0, -0.8, -0.6, -0.4]); ax.set_xticklabels(["−1.6", "−1.4", "−1.2", "−1.0", "−0.8", "−0.6", "−0.4"])
ax.set_yticks([0.6, 0.7, 0.8, 0.9, 1.0]); ax.set_yticklabels(["0.6", "0.7", "0.8", "0.9", "1.0"])
ax.set_xlabel("NDI difference, lesion − normal-appearing white matter (logit)", color=S.INK, labelpad=3)
ax.set_ylabel("Intra-neurite b0 signal, lesion / normal-appearing", color=S.INK, labelpad=3)
ax.text(X0, Y0 - 0.052, "← larger deficit", ha="left", va="top", color=S.MUTED)
S.despine(ax)
cb = fig.colorbar(cf, cax=cax, ticks=[1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4])
cb.outline.set_linewidth(0.4); cb.outline.set_edgecolor("#9a9a9a")
cax.tick_params(width=0.4, length=2.0, colors=S.INK2)
cax.set_yticklabels(["1.0", "1.2", "1.4", "1.6", "1.8", "2.0", "2.2", "2.4"])
for t in cax.get_yticklabels():
    if t.get_text() == "1.8":
        t.set_color(S.RELAX_T); t.set_fontweight("bold")
cax.axhline(PRIOR_HI, color=S.RELAX_T, lw=1.1)
cax.text(4.6, 0.5, "Control T2 ratio (intra / extra) that relaxation alone needs; prior range up to 1.8", rotation=90,
         ha="center", va="center", color=S.INK2, transform=cax.transAxes)
B = V["band"]
st.set_xlim(X0, X1); st.set_ylim(0, 1); st.axis("off")
for lo, hi, y, name, c in ((B["a_lo"], B["a_hi"], 0.58, "A", S.LIT_FILL2), (B["b_lo"], B["b_hi"], 0.12, "B", S.LIT_LINE)):
    st.add_patch(Rectangle((lo, y), hi - lo, 0.26, fc=c, ec="none"))
    st.text(hi + 0.015, y + 0.13, name, ha="left", va="center", color=S.INK)
st.text(X0, 1.12, "Pre-specified reading, NDI equation alone (A: young-adult reference; B: controls of Section 3.1)", ha="left",
        va="bottom", color=S.INK2)
hs = [Line2D([], [], ls="none", marker="o", ms=4.4, mfc=S.INK, mec=S.INK, label="Prisma Fit"),
      Line2D([], [], ls="none", marker="s", ms=4.4, mfc="white", mec=S.INK, mew=0.9, label="Prisma"),
      Patch(facecolor="white", edgecolor=S.INK, lw=0.55, label="95 % intervals; the upper-right corner is read"),
      Patch(facecolor=NEVER_FC, edgecolor=NEVER_EC, hatch="....", lw=0, label="not reached up to a ratio of 2.4")]
fig.legend(handles=hs, loc="lower left", bbox_to_anchor=(17.0 / W, 0.0), ncol=2, frameon=False, handletextpad=0.5,
           columnspacing=1.4, borderaxespad=0.2)
S.audit(fig, NAME, [1.8, 2.4, 95, 3.1])
S.save(fig, NAME, dict(figure="Supplementary Fig. S7 (v42 restyle of F3_field_v22)",
                       source="figures_v19/fig3_field_v22_grid.npz, figures_v19/fig3_field_v22_values.json (unchanged values)",
                       prior_hi=PRIOR_HI, search_hi=SEARCH_HI, corners=V["corners"]))
