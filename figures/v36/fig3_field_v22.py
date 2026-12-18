"""Fig. 3 (v22, field form): how extreme control relaxation must be for relaxation alone to give each lesion contrast.
    PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR=<scratch> <dmri_cov venv python> -I -B fig3_field_v22.py

x: logit NDI difference, lesion minus normal-appearing white matter (Eq. 4); y: intra-neurite b0 signal ratio (Eq. 6).
Shading: for every (x, y) the smallest control intra- to extra-neurite T2 ratio at which relaxation alone, with the most favourable
reported lesion values, gives a difference at least as large and a ratio at least as low -- the quantity that the joint reading
searches (relaxsens.joint_region, read-only import, no bytecode written; lenient over the two lesion-T2 conventions), at the median
TE and TR of both scanner groups (71 ms, 3400 ms). The prior range ends at 1.8; the search ends at 2.4 (hatched beyond: not reached).
Boxes: 95 % centre-bootstrap intervals (adni_results/posthoc_checks.md = Table S7 (f)); the joint reading reads the upper-right corner
(with the lesion-free shift added where the plan adds it). Filled circles Prisma Fit, open squares Prisma.
Top strip: the pre-specified reading of the NDI equation alone (references A and B, adni_results/results.md).
Checks before drawing: ledger values; the field at every corner against the reading of joint_v22.json (<= 1.8 within prior,
(1.8, 2.4] outside prior only, none not reached). Writes F3_field_v22.pdf/.png, fig3_field_v22_grid.npz and fig3_field_v22_values.json.
"""
import sys
sys.dont_write_bytecode = True
import importlib.util, json, math, pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import patheffects as pe
from matplotlib import font_manager
from matplotlib.colors import ListedColormap, BoundaryNorm, to_rgb
from matplotlib.patches import Rectangle, FancyArrowPatch, Patch
from matplotlib.lines import Line2D

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
sp = importlib.util.spec_from_file_location("f3v22", HERE / "fig3_adni_v22.py")
F = importlib.util.module_from_spec(sp); sp.loader.exec_module(F)
fs = F.fs
sys.path.insert(0, "<repo>/decomp/relaxsens")
import relaxsens as RS  # noqa: E402
JV = json.loads((ROOT / "tools/joint_v22.json").read_text(encoding="utf-8"))
TE, TR = 71.0, 3400.0
X0, X1, Y0, Y1 = -1.75, -0.25, 0.52, 1.035
PRIOR_HI, SEARCH_HI = 1.8, 2.4

font_manager.findfont("Inter", fallback_to_default=False)
plt.rcParams.update({"font.family": "Inter", "font.size": 7.0, "axes.labelsize": 7.5, "xtick.labelsize": 7.0, "ytick.labelsize": 7.0,
                     "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2.5,
                     "ytick.major.size": 2.5, "axes.edgecolor": "#6b6b6b", "xtick.color": "#4a4a4a", "ytick.color": "#4a4a4a"})
INK, INK2, MUTED = "#151a21", "#4a4f57", "#7d828a"
NAVY, RUST = "#1d3f6e", "#9a3b1b"
BLUES = ["#f3f7fb", "#e2ecf6", "#cddfef", "#b5cfe6", "#98bbdb", "#79a5cf", "#5b8dc1", "#3f74ae"]   # 1.0 .. 1.8
AMBERS = ["#fbecd2", "#f6dcac", "#efc887", "#e6b265", "#dc9b48", "#cf8432"]                          # 1.8 .. 2.4
LEVELS = [0.995, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0, 2.1, 2.2, 2.3, 2.405]
HALO = [pe.withStroke(linewidth=2.4, foreground="white")]
LAB = {"all": "All hyperintensities", "pv": "Periventricular", "deep": "Deep lesions", "core": "Lesion cores",
       "core_pv": "Periventricular cores†", "core_deep": "Deep cores"}
KEYS = {"all": "main", "pv": "pv", "deep": "deep", "core": "core", "core_pv": "core_pv", "core_deep": "core_deep"}


def need(d, r):
    res = RS.joint_region(d, r, TE, TR)
    v = [res[c]["closest"]["ratio"] for c in RS.REPORTED if res[c]["status"] != "not reached"]
    return min(v) if v else np.nan


def main():
    lg, band = F.parse_logit()
    ph, joint = F.parse_posthoc()
    band["b_hi"] = band["a_hi"] + (band["b_lo"] - band["a_lo"])
    pts = {(g, k): (ph[(g, k)]["delta"], tuple(math.exp(v) for v in ph[(g, k)]["lrin"])) for g in F.G for k in LAB}
    for v, k, nd in [(ph[("G1", "all")]["delta"][0], "G1.H1.est", 3), (ph[("G2", "all")]["delta"][0], "G2.H1.est", 3),
                     (pts[("G1", "core")][1][0], "G1.b0.core.rin", 2), (pts[("G1", "deep")][1][0], "G1.b0.deep.rin", 2)]:
        if F.shown(v, nd) != F.IDS[k]["shown"]:
            sys.exit(f"{k}: parsed {F.shown(v, nd)} differs from the ledger {F.IDS[k]['shown']}")
    corners = {}
    for g in F.G:
        for key, con in KEYS.items():
            row = JV["groups"][g]["rows"][con]
            z = need(row["delta"][2], row["rin_upper"])
            zone = "not reached" if np.isnan(z) else ("within prior" if z <= PRIOR_HI + 1e-9 else "outside prior only")
            if zone != row["reading"]:
                sys.exit(f"{g} {con}: field {z} gives {zone}, joint_v22.json {row['reading']}")
            corners[(g, key)] = (row["delta"][2], row["rin_upper"], z)
    xs = np.linspace(X0, X1, 301)
    ys = np.linspace(Y0, Y1, 207)
    Z = np.array([[need(x, y) for x in xs] for y in ys])
    np.savez_compressed(HERE / "fig3_field_v22_grid.npz", x=xs, y=ys, z=Z)

    fig = fs.new_fig(140, 126)
    ax = fs.ax_mm(fig, 17.0, 23.0, 103.0, 84.0)
    cax = fs.ax_mm(fig, 123.5, 31.0, 2.6, 68.0)
    st = fs.ax_mm(fig, 17.0, 110.0, 103.0, 8.0)
    # not reached: warm paper with a fine hatch; the field on top
    ax.add_patch(Rectangle((X0, Y0), X1 - X0, Y1 - Y0, fc="#f4efe9", ec="#ddd2c6", lw=0, hatch="....", zorder=0))
    cmap = ListedColormap(BLUES + AMBERS)
    norm = BoundaryNorm(LEVELS, cmap.N)
    cf = ax.contourf(xs, ys, Z, levels=LEVELS, cmap=cmap, norm=norm, zorder=1, antialiased=True)
    ax.contour(xs, ys, Z, levels=[1.2, 1.4, 1.6, 2.1], colors="white", linewidths=0.45, alpha=0.95, zorder=2)
    ax.contour(xs, ys, Z, levels=[PRIOR_HI], colors=NAVY, linewidths=1.1, zorder=2.2)
    xl = xs[np.nanargmin(np.abs(np.where(np.isnan(Z[-1]), 9, Z[-1]) - PRIOR_HI))]
    ax.text(xl + 0.018, 1.022, "prior limit", ha="left", va="top", fontsize=7.0, color=NAVY, fontweight="semibold", zorder=6,
            path_effects=HALO)
    reach = np.where(np.isnan(Z), 0.0, 1.0)
    ax.contour(xs, ys, reach, levels=[0.5], colors=RUST, linewidths=0.8, zorder=2.2)
    ax.axhline(1.0, color=INK2, lw=0.5, zorder=2.3)
    # the two boundaries of the reading, named where they are drawn (Eqs. 4 and 6; relaxsens docstring):
    # a longer extra-neurite T2 lowers logit NDI and leaves the intra-neurite b0 ratio alone, so it moves a lesion along y = 1;
    # the ratio falls only with a shorter intra-neurite T2, a longer T1 or a lower proton density, which reported values bound
    ax.add_patch(FancyArrowPatch((X1 - 0.03, 1.0), (X1 - 0.30, 1.0), arrowstyle="-|>", mutation_scale=7, lw=1.1, color=NAVY, zorder=5))
    ax.text(X1 - 0.02, 1.006, "longer extra-neurite T2 alone", ha="right", va="bottom", fontsize=7.0, color=NAVY, fontweight="semibold",
            zorder=6, path_effects=HALO)
    col = Z[:, -1]
    y_floor = float(ys[np.argmax(~np.isnan(col))])                    # lowest ratio reached at the right edge
    if not (Y0 < y_floor < 0.70):
        sys.exit(f"floor at the right edge {y_floor}: not where the figure expects it")
    ax.text(X1 - 0.02, y_floor + 0.006, "lowest b0 ratio that relaxation reaches", ha="right", va="bottom", fontsize=7.0, color=RUST,
            fontweight="semibold", zorder=6, path_effects=HALO)
    # zone captions
    ax.text(-0.33, 0.95, "Reachable by\nrelaxation alone", ha="right", va="top", fontsize=8.5, color=NAVY, fontweight="semibold",
            linespacing=1.05, zorder=6, path_effects=HALO)
    ax.text(-0.33, 0.548, "Not reachable: fewer\nneurites or less tissue", ha="right", va="bottom", fontsize=8.5, color=RUST,
            fontweight="semibold", linespacing=1.05, zorder=6, path_effects=HALO)
    # intervals, means and the corner that is read
    for (g, key), (d, r) in pts.items():
        top = corners[(g, key)][1]
        ax.add_patch(Rectangle((d[1], r[1]), d[2] - d[1], top - r[1], fc=(1, 1, 1, 0.45), ec=INK, lw=0.55, zorder=3))
    for (g, key), (d, r) in pts.items():
        m, fc_ = ("o", INK) if g == "G1" else ("s", "white")
        ax.plot(d[0], r[0], marker=m, ms=5.6, mfc="white", mec="white", mew=1.6, ls="none", zorder=4)
        ax.plot(d[0], r[0], marker=m, ms=4.4, mfc=fc_, mec=INK, mew=0.9, ls="none", zorder=4.1)
    lab_pos = {"deep": (0.04, 0.0, "left"), "core_deep": (-0.08, 0.0, "right"), "all": (0.05, -0.006, "left"),
               "pv": (-0.055, 0.0, "right"), "core": (0.05, -0.014, "left"), "core_pv": (0.0, -0.042, "center")}
    for key, (dx, dy, ha) in lab_pos.items():
        d = (pts[("G1", key)][0][0] + pts[("G2", key)][0][0]) / 2
        r = (pts[("G1", key)][1][0] + pts[("G2", key)][1][0]) / 2
        ax.text(d + dx, r + dy, LAB[key], ha=ha, va="center", fontsize=7.5, color=INK, fontweight="medium", zorder=6,
                path_effects=HALO)
    # what a noise floor would do (direction only; Supplementary Section S9.5)
    a0, a1 = (-0.50, 0.700), (-0.64, 0.775)
    ax.add_patch(FancyArrowPatch(a0, a1, arrowstyle="-|>", mutation_scale=7, lw=0.8, color=INK2, zorder=5))
    ax.text(a0[0] + 0.012, a0[1] - 0.004, "noise floor", ha="left", va="top", fontsize=7.0, color=INK2, zorder=6, path_effects=HALO)
    ax.set_xlim(X0, X1); ax.set_ylim(Y0, Y1)
    ax.set_xlabel("NDI difference, lesion − normal-appearing white matter (logit)", color=INK, labelpad=3)
    ax.set_ylabel("Intra-neurite b0 signal, lesion / normal-appearing", color=INK, labelpad=3)
    ax.text(X0, Y0 - 0.052, "◀ larger deficit", ha="left", va="top", fontsize=7.0, color=MUTED)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    # colour bar: the control T2 ratio that relaxation alone needs
    cb = fig.colorbar(cf, cax=cax, ticks=[1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4])
    cb.outline.set_linewidth(0.4); cb.outline.set_edgecolor("#9a9a9a")
    cax.tick_params(labelsize=7.0, width=0.4, length=2.0, colors=INK2)
    cax.set_yticklabels(["1.0", "1.2", "1.4", "1.6", "1.8", "2.0", "2.2", "2.4"])
    for t in cax.get_yticklabels():
        if t.get_text() == "1.8":
            t.set_color(NAVY); t.set_fontweight("semibold")
    cax.axhline(PRIOR_HI, color=NAVY, lw=1.1)
    cax.text(4.6, 0.5, "Control T2 ratio (intra / extra) that relaxation alone needs; prior range up to 1.8", rotation=90, ha="center", va="center",
             fontsize=7.0, color=INK2, transform=cax.transAxes)
    # top strip: the pre-specified reading of the NDI equation alone
    st.set_xlim(X0, X1); st.set_ylim(0, 1); st.axis("off")
    for lo, hi, y, name, col in ((band["a_lo"], band["a_hi"], 0.58, "A", "#b9b6ae"), (band["b_lo"], band["b_hi"], 0.12, "B", "#8f8c84")):
        st.add_patch(Rectangle((lo, y), hi - lo, 0.26, fc=col, ec="none"))
        st.text(hi + 0.015, y + 0.13, name, ha="left", va="center", fontsize=7.0, color=INK, fontweight="medium")
    st.text(X0, 1.12, "Pre-specified reading, NDI equation alone (A: young-adult reference; B: controls of Section 3.1)", ha="left", va="bottom",
            fontsize=7.0, color=INK2)
    hs = [Line2D([], [], ls="none", marker="o", ms=4.4, mfc=INK, mec=INK, label="Prisma Fit"),
          Line2D([], [], ls="none", marker="s", ms=4.4, mfc="white", mec=INK, mew=0.9, label="Prisma"),
          Patch(facecolor="white", edgecolor=INK, lw=0.55, label="95 % intervals; the upper-right corner is read"),
          Patch(facecolor="#f4efe9", edgecolor="#ddd2c6", hatch="....", lw=0, label="not reached up to a ratio of 2.4")]
    fig.legend(handles=hs, loc="lower left", bbox_to_anchor=(17.0 / 140, 0.0), ncol=2, frameon=False, fontsize=7.0,
               handletextpad=0.5, columnspacing=1.4, borderaxespad=0.2)
    if fs.audit(fig, "F3_field_v22"):
        sys.exit("figstyle audit failed")
    fig.savefig(HERE / "F3_field_v22.pdf", metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(HERE / "F3_field_v22.png", dpi=300)
    (HERE / "fig3_field_v22_values.json").write_text(json.dumps(dict(
        te=TE, tr=TR, prior_hi=PRIOR_HI, search_hi=SEARCH_HI, band=band,
        corners={f"{g}|{k}": v for (g, k), v in corners.items()}, points={f"{g}|{k}": v for (g, k), v in pts.items()},
        grid="fig3_field_v22_grid.npz",
        source="adni_results/posthoc_checks.md, adni_results/results.md, relaxsens.joint_region, tools/joint_v22.json"), indent=1),
        encoding="utf-8")
    print("wrote F3_field_v22.pdf/.png; corners:", {f"{g}|{k}": round(v[2], 3) if not np.isnan(v[2]) else None for (g, k), v in corners.items()})


if __name__ == "__main__":
    main()
