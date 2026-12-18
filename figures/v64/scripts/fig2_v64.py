"""Fig. 2 (v64, 2026-12-17: fig2_v45c.py with the header of panel (b) naming its assumption): (a) one published comparison (C, Table S4) read in three steps; (b) needed against reported bulk T2 change (panel b of
v44, same values); (c) the nomogram (panel a of v44, same rows of Table S4) with the diseases written out. All numbers from Table S4 / ledger."""
import importlib.util, pathlib, sys
sys.dont_write_bytecode = True
H_ = pathlib.Path(__file__).resolve().parent
sp = importlib.util.spec_from_file_location("common_v45b", H_ / "common_v45b.py"); B = importlib.util.module_from_spec(sp); sp.loader.exec_module(B)
C, S, np = B.C, B.S, B.np
sp = importlib.util.spec_from_file_location("nomo", S.R / "figures_v41/scripts/nomogram_common_v41.py"); NC = importlib.util.module_from_spec(sp); sp.loader.exec_module(NC)
from matplotlib.patches import FancyArrowPatch, Rectangle  # noqa: E402

NAME = "Fig2_v64"
N = NC.Nomo(S); P, Wr = N.pts[0], N.pts[1]
c0, p0 = P["ctrl"][0], P["pat"][0]
W, H = 190.0, 122.0
fig = S.new_fig(W, H); TOP = H - 4.0
over = S.ax_mm(fig, 0, 0, W, H); over.set_xlim(0, W); over.set_ylim(0, H); over.axis("off"); over.set_zorder(5)
GR, GRL = "#8a939c", "#c5cbd1"
YM, YC = 104.0, 94.5                                                # middle of the pictures, caption line

# ------------------------------------------------------------------ (a)
S.header(fig, 2.0, TOP, "a", "One published difference, read in three steps (multiple sclerosis, C)")


def bars(x0, full, rows, scale):
    """Two horizontal bars from zero: (label, value, text, extra part)."""
    for (lab, v, txt, ex), y in zip(rows, (YM + 3.2, YM - 3.2)):
        over.add_patch(Rectangle((x0, y - 2.1), full * v / scale, 4.2, fc=GR, ec="none"))
        if ex:
            over.add_patch(Rectangle((x0 + full * v / scale, y - 2.1), full * ex / scale, 4.2, fc=S.RELAX, ec="none"))
        over.text(x0 - 1.2, y, lab, ha="right", va="center", fontsize=S.PT_TEXT, color=S.INK2)
        over.text(x0 + full * (v + (ex or 0)) / scale + 1.2, y, txt, ha="left", va="center", fontsize=S.PT_HEAD, fontweight="bold", color=S.RELAX_T if ex else S.INK)


bars(14.0, 19.0, [("controls", c0, f"{c0:.2f}", None), ("patients", p0, f"{p0:.2f}", None)], 0.6)
over.text(47.0 + 15.0, YM, S.minus(f"{P['dte'][0]:g} s⁻¹"), ha="center", va="center", fontsize=13, fontweight="bold", color=S.RELAX_T)
e = P["ext"][0] / 100
bars(93.5, 19.0, [("controls", N.T2EN, f"{N.T2EN:.0f} ms", None), ("patients", N.T2EN, f"+{P['ext'][0]:g} %", N.T2EN * e)], N.T2EN)
for x, t in ((27.0, f"1  Mean NDI, normal-\nappearing WM, TE {P['te']:.0f} ms"), (62.0, "2  Logit difference\ndivided by TE"), (104.0, "3  Extra-neurite T2 needed\nif relaxation alone")):
    over.text(x, YC, t, ha="center", va="top", fontsize=S.PT_TEXT, color=S.INK2, linespacing=1.1)
for x in (43.6, 75.5):
    over.add_patch(FancyArrowPatch((x, YM), (x + 5.0, YM), arrowstyle="-|>", mutation_scale=8, lw=1.0, color=S.INK2, shrinkA=0, shrinkB=0))

# ------------------------------------------------------------------ (b)
S.header(fig, 133.0, TOP, "b", "MS, if only extra-neurite T2 changed")
rep = (S.ledger("N-1108"), S.ledger("N-1109"))
a = S.ax_mm(fig, 141.0, 92.5, 46.0, 19.5)
a.axvspan(*rep, ymax=0.76, color=GRL, lw=0)
for nm, lo, hi, y in (("MS (C)", "N-1089", "N-1090", 1.25), ("MS (W)", "N-1097", "N-1098", 0.45)):
    l, h = S.ledger(lo), S.ledger(hi); a.add_patch(Rectangle((l, y - 0.2), h - l, 0.4, fc=S.RELAX, ec="none", zorder=3))
    a.text(-0.2, y, nm, ha="right", va="center", fontsize=S.PT_TEXT, fontweight="bold", color=S.INK); a.text(h + 0.15, y, f"{S.shown(lo)}–{S.shown(hi)}", ha="left", va="center", fontsize=S.PT_TEXT, color=S.RELAX_T, fontweight="bold")
a.text(np.mean(rep), 1.95, f"reported {S.shown('N-1108')}–{S.shown('N-1109')}", ha="center", va="bottom", fontsize=S.PT_TEXT, color=S.INK2)
a.text(3.45, 1.95, "needed", ha="left", va="bottom", fontsize=S.PT_TEXT, color=S.RELAX_T, fontweight="bold")
a.set_xlim(0, 6.4); a.set_ylim(0, 2.3); a.set_xticks([0, 2, 4, 6]); a.set_yticks([]); S.despine(a, left=False); a.set_xlabel("Lengthening of bulk T2 (%)")

# ------------------------------------------------------------------ (c)
TOP2 = 77.0
S.header(fig, 2.0, TOP2, "c", "The same reading at other TEs: extra-neurite T2 lengthening that relaxation alone would need")
ax = S.ax_mm(fig, 15.5, 10.0, 136.0, 62.0); YL = (-0.105, 0.008)
N.shade(ax, "ext", ylim=YL)
ax.axhline(0, color=S.INK2, lw=S.LW_REF, zorder=2)
bands = []
for lv in (2, 5, 10, 20):                                            # contour names at the right end of each contour
    s = N.s_of_len("ext", lv); y = N.diff_from_logit(N.NU, s * 130 / 1000); bands.append(abs(round(s, 2)))
    ax.text(130.8, y, f"{lv} %", ha="left", va="center", fontsize=S.PT_TEXT, fontweight="bold", color=S.RELAX_T); ax.text(136.6, y, S.minus(f"{s:.2f} s⁻¹"), ha="left", va="center", fontsize=S.PT_TEXT, color=S.INK2)
ax.text(130.8, 0.0, "no difference", ha="left", va="center", fontsize=S.PT_TEXT, color=S.INK2)
ax.text(61.0, -0.1025, "more than 30 %", ha="left", va="bottom", fontsize=S.PT_TEXT, color="white", fontweight="bold")
dr = N.studies(ax); yC = p0 - c0
ax.plot([P["te"], P["te"], 60], [YL[0], yC, yC], color=S.INK, lw=0.7, ls=(0, (3, 2)), zorder=4)
lab = dict(va="center", fontsize=S.PT_TEXT, zorder=6, path_effects=S.halo())
ax.text(92.6, yC - 0.0045, "multiple sclerosis (C): the example of (a)", ha="left", color=S.INK, fontweight="bold", **lab)
ax.text(86.0, Wr["pat"][0] - Wr["ctrl"][0] - 0.0045, "multiple sclerosis (W)", ha="right", color=S.INK, fontweight="bold", **lab)
for k_, nm, x, y, ha in (("H", "type 2 diabetes (H)", 73.0, -0.0058, "left"), ("S", "temporal lobe epilepsy (S)", 85.9, -0.0700, "right"), ("G", "galactosemia (G)", 98.2, -0.0700, "left")):
    ax.text(x, y, nm, ha=ha, color=S.INK2, **lab)
for k_, nm, y in (("M", "MOG antibody-associated disease (M)", 0.0046), ("T", "major depressive disorder (T)", -0.0054), ("N", "neuromyelitis optica spectrum disorder (N)", -0.0140)):
    ax.text(92.6, y, nm, ha="left", color=S.INK2, **lab); ax.plot([92.3, dr[k_]["te"] + 0.7], [y, dr[k_]["drawn"][0]], color=S.INK2, lw=0.4, zorder=5)
ax.set_xlim(60, 130); ax.set_xticks(range(60, 131, 10)); ax.set_yticks([-0.10, -0.08, -0.06, -0.04, -0.02, 0.0]); ax.set_yticklabels(["−0.10", "−0.08", "−0.06", "−0.04", "−0.02", "0"])
ax.set_xlabel("Echo time TE (ms)"); ax.set_ylabel("NDI difference, patients − controls"); S.despine(ax)
over.plot([155.0], [29.0], "o", ms=5.4, mfc=S.INK, mec="white"); over.text(158.0, 29.0, "printed means\n(whiskers: rounding)", va="center", fontsize=S.PT_TEXT, color=S.INK2)
over.plot([153.6, 156.4], [21.5] * 2, color="#7a7a7a", lw=1.1, marker="o", ms=2.8, mfc="white", mec="#7a7a7a"); over.text(158.0, 21.5, "range over regions", va="center", fontsize=S.PT_TEXT, color=S.INK2)
S.audit(fig, NAME, [1, 2, 3, c0, p0, P["te"], P["dte"][0], P["ext"][0], N.T2EN, 5, 10, 20, 30] + bands + [float(S.shown(i)) for i in ("N-1089", "N-1090", "N-1097", "N-1098", "N-1108", "N-1109")], skip_numbers=("type 2",))
S.save(fig, NAME, dict(figure="Fig. 2 (v64)", points=dr, contour_d_over_TE=bands, example=dict(controls=c0, patients=p0, TE=P["te"], d_over_TE=P["dte"][0], T2en_control=N.T2EN, extra_neurite_percent=P["ext"][0]),
       b={i: S.ledger(i) for i in ("N-1089", "N-1090", "N-1097", "N-1098", "N-1108", "N-1109")}))
