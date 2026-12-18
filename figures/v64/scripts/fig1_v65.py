"""Fig. 1 (v65, 2026-12-17: fig1_v45c.py with the variables in the two lettering lines of panel (c) set in italics). (a) One drawn spot on a real NDI map and the two tissues that give it; (b) the maps at two TEs stand on the TE axis of
the graph of both shifts; (c) the split of one deficit. Every shift follows Eq. (4) with the deficit of Section 4.3 (d/TE, N-1400); panel
letters as in v44. Maps: the healthy participant of Fig. S1, one gray window (LO, HI) for all five. Layout from the second figure review."""
import importlib.util, pathlib, sys
sys.dont_write_bytecode = True
H_ = pathlib.Path(__file__).resolve().parent
sp = importlib.util.spec_from_file_location("common_v45b", H_ / "common_v45b.py"); B = importlib.util.module_from_spec(sp); sp.loader.exec_module(B)
C, S, np = B.C, B.S, B.np
import matplotlib as _mpl  # noqa: E402
_mpl.rcParams["mathtext.bfit"] = S.FONT + ":italic:bold"      # the bold line needs a bold italic d
from matplotlib.patches import FancyArrowPatch, Polygon, Rectangle  # noqa: E402

NAME = "Fig1_v65"
M, mask = C.maps()
D, TEA, DTE = S.ledger("N-1335"), S.ledger("N-1304") / 1000, S.ledger("N-1400")
XA = (S.ledger("N-1195") / TEA, S.ledger("N-1194") / TEA); XB = (S.ledger("N-1199") / TEA, S.ledger("N-1198") / TEA)
T1, T2 = 62, 132
d1, d2 = DTE * T1 / 1000, DTE * T2 / 1000
T2EN = S.ledger("N-043"); T2L = 1000 / (1000 / T2EN + DTE); S.check("N-1401", T2L, 0, tol=0.01)      # the ledger value uses d with more digits
NU = S.ledger("N-093"); NU_L = float(C.expit(C.logit(NU) + d1))
LX, LY, HW = 99.0, 72.0, 22.0
w = np.clip(C.blob(LX, LY, 6.6, seed=8, stretch=(0.95, 1.3), rot=-0.12, wob=0.12), 0, 1)
LO, HI = 0.15, 0.88


def les(te, shift):
    return C.rgba(C.expit(C.logit(np.clip(M[("NDI", te)], 0.02, 0.98)) + w * shift), mask, LO, HI)


W, H = 190.0, 128.0
fig = S.new_fig(W, H); TOP = H - 4.0
over = S.ax_mm(fig, 0, 0, W, H); over.set_xlim(0, W); over.set_ylim(0, H); over.axis("off"); over.set_zorder(5)
under = S.ax_mm(fig, 0, 0, W, H); under.set_xlim(0, W); under.set_ylim(0, H); under.axis("off"); under.set_zorder(0.5)
line = dict(color=S.INK2, lw=0.7, solid_capstyle="butt")
cw = 27.0; AW, XMAX = 80.0, 140.0; c2 = 174.5; c1 = c2 - AW * (T2 - T1) / XMAX; X0 = c1 - AW * T1 / XMAX
yr = {"loss": 91.5, "relax": 59.0}; yc = {q: v + cw / 2 for q, v in yr.items()}; ym = sum(yc.values()) / 2

# ------------------------------------------------------------------ (a) spot and tissues
S.header(fig, 2.0, TOP, "a", "One dark spot, two possible tissues")
bw = 47.0; bh = bw * C.NY / C.NX; bx, by = 1.0, 61.5
ax = S.ax_mm(fig, bx, by, bw, bh); ax.axis("off"); ax.imshow(les(T1, d1), interpolation="bilinear", extent=(0, C.NX, C.NY, 0)); ax.set_xlim(0, C.NX); ax.set_ylim(C.NY, 0)
k = bw / C.NX; px, py, ph = bx + LX * k, by + bh - LY * k, HW * k
over.add_patch(Rectangle((px - ph, py - ph), 2 * ph, 2 * ph, fc="none", ec="white", lw=2.0)); over.add_patch(Rectangle((px - ph, py - ph), 2 * ph, 2 * ph, fc="none", ec=S.INK, lw=1.0))
over.text(bx + bw / 2, by - 0.3, f"healthy brain, TE {T1} ms; spot drawn in", ha="center", va="top", fontsize=S.PT_TEXT, color=S.INK2)
g = S.ax_mm(fig, bx + bw / 2 - 9.0, by - 6.3, 18.0, 1.7); g.imshow(np.linspace(0, 1, 256)[None], cmap="gray", aspect="auto"); g.set_xticks([]); g.set_yticks([])
for s_ in g.spines.values():
    s_.set_visible(True); s_.set_color(S.INK2); s_.set_linewidth(0.4)
over.text(bx + bw / 2 - 10.0, by - 5.45, f"NDI {LO:.2f}", ha="right", va="center", fontsize=S.PT_TEXT, color=S.INK2); over.text(bx + bw / 2 + 10.0, by - 5.45, f"{HI:.2f}", ha="left", va="center", fontsize=S.PT_TEXT, color=S.INK2)
xl, xj, drawn = 62.0, 55.5, {}
over.plot([px + ph, xj], [py, py], **line); over.plot([xj, xj], [yc["relax"], yc["loss"]], **line)
for q, t1, t2, col in (("loss", "fewer\nneurites", "T2 unchanged", S.LOSS_T), ("relax", "longer extra-\nneurite T2", "neurites unchanged", S.RELAX_T)):
    over.add_patch(FancyArrowPatch((xj, yc[q]), (xl - 0.8, yc[q]), arrowstyle="-|>", mutation_scale=6, lw=0.7, color=S.INK2, shrinkA=0, shrinkB=0))
    drawn[q] = B.tissue(S.ax_mm(fig, xl, yr[q], cw, cw), q, NU, NU_L)
    over.text(xl + cw + 1.3, yc[q] + 0.6, t1, ha="left", va="bottom", fontsize=S.PT_TEXT, fontweight="bold", color=col, linespacing=1.0)
    over.text(xl + cw + 1.3, yc[q] - 0.6, t2, ha="left", va="top", fontsize=S.PT_TEXT, color=S.INK2)

# ------------------------------------------------------------------ (b) maps on the TE axis
S.header(fig, 117.0, TOP, "b", "The same map at one TE, different maps at a second")
AY, AH = 9.5, 41.0; YL = (-2.35, 0.08)
for q in yr:
    for te, xc in ((T1, c1), (T2, c2)):
        a = S.ax_mm(fig, xc - cw / 2, yr[q], cw, cw); a.imshow(les(te, d1 if (q == "loss" or te == T1) else d2), interpolation="bilinear", extent=(0, C.NX, C.NY, 0))
        a.set_xlim(LX - HW, LX + HW); a.set_ylim(LY + HW, LY - HW); a.set_xticks([]); a.set_yticks([])
        for s_ in a.spines.values():
            s_.set_visible(True); s_.set_color(S.LOSS if q == "loss" else S.RELAX); s_.set_linewidth(1.2)
for te, xc, t in ((T1, c1, "same"), (T2, c2, "different")):
    over.text(xc, yr["loss"] + cw + 0.7, f"TE {te} ms", ha="center", va="bottom", fontsize=S.PT_TEXT, color=S.INK2)
    over.text(xc, ym, t, ha="center", va="center", fontsize=S.PT_HEAD, fontweight="bold", color=S.INK)
    under.plot([xc, xc], [AY, yr["relax"] - 0.4], color=S.RULE, lw=0.7)
ax = S.ax_mm(fig, X0, AY, AW, AH); ax.patch.set_alpha(0); ax.set_zorder(1); te = np.array([0.0, XMAX])
ax.plot(te, DTE * te / 1000, color=S.RELAX, lw=S.LW_BOLD, zorder=3); ax.plot(te, [d1, d1], color=S.LOSS, lw=S.LW_BOLD, zorder=3)
ax.plot([T2, T2], [d1, d2], color=S.INK, lw=1.0, zorder=4)
ax.plot([T1], [d1], "o", ms=6, mfc="white", mec=S.INK, mew=1.1, zorder=5)
for y, col in ((d1, S.LOSS), (d2, S.RELAX)):
    ax.plot([T2], [y], "o", ms=5, color=col, mec="white", mew=0.6, zorder=5)
ax.text(3, d1 - 0.08, "fewer neurites", ha="left", va="top", fontsize=S.PT_TEXT, fontweight="bold", color=S.LOSS_T)
ax.text(11.5, -0.03, "longer extra-neurite T2", ha="left", va="center", fontsize=S.PT_TEXT, fontweight="bold", color=S.RELAX_T)
ax.set_xlim(*te); ax.set_ylim(*YL); ax.set_xticks([0, T1, T2]); ax.set_yticks([-2, -1, 0]); ax.set_yticklabels(["−2", "−1", "0"])
ax.set_xlabel("Echo time TE (ms)"); ax.set_ylabel("Change in the spot, logit NDI"); S.despine(ax)

# ------------------------------------------------------------------ (c)
S.header(fig, 2.0, 44.5, "c", "One lesion deficit (ADNI, TE 71 ms): every split on the line fits")
CX, CW, xmax, q = 17.0, 70.0, 18.0, -DTE
ax = S.ax_mm(fig, CX, 21.0, CW, 17.5)
ax.add_patch(Polygon([(0, 0), (q, 0), (q, 1)], closed=True, fc=B.BLUE_BG, ec="none")); ax.add_patch(Polygon([(0, 0), (q, 1), (0, 1)], closed=True, fc="#f6cfb4", ec="none"))
ax.plot([0, q], [0, 1], color=S.INK, lw=1.1)
ax.text(q * 0.27, 0.70, "fewer neurites", ha="center", va="center", fontsize=S.PT_TEXT, fontweight="bold", color=S.LOSS_T)
ax.text(q * 0.73, 0.28, "longer extra-neurite T2", ha="center", va="center", fontsize=S.PT_TEXT, fontweight="bold", color=S.RELAX_T)
ax.set_xlim(0, xmax); ax.set_ylim(0, 1); ax.set_yticks([0, 1]); ax.set_yticklabels(["0 %", "100 %"]); ax.set_xticks([]); S.despine(ax); ax.spines["bottom"].set_visible(False)
ax.set_ylabel("Share of\nthe deficit", labelpad=-8)
ax2 = S.ax_mm(fig, CX, 9.5, CW, 11.5)
for (lo, hi), y, lab in ((XA, 0.70, "A: young adults"), (XB, 0.25, "B: healthy multi-echo values")):
    ax2.add_patch(Rectangle((-hi, y - 0.13), hi - lo, 0.26, fc="#b4b9be", ec="none")); ax2.text(-hi - 0.25, y, lab, ha="right", va="center", fontsize=S.PT_TEXT, color=S.INK2)
over.text(CX - 1.2, 9.5 + 11.5 * 0.5, "reported\nlesion T2\nagainst", ha="right", va="center", fontsize=S.PT_TEXT, color=S.INK2, linespacing=1.15)
ax2.plot([q, q], [0, 1], color=S.INK, lw=0.9, ls=(0, (2.4, 1.5)), clip_on=False)
ax2.set_xlim(0, xmax); ax2.set_ylim(0, 1); ax2.set_yticks([]); ax2.set_xticks([0, 5, 10, 15]); ax2.set_xticklabels(["0", "−5", "−10", "−15"]); S.despine(ax2, left=False)
ax2.set_xlabel(r"Lesion difference in $\mathit{R}_{2,\mathrm{en}}-\mathit{R}_{2,\mathrm{in}}$ (s$^{−1}$)")
over.text(CX + CW * q / xmax, 39.0, f"relaxation alone: $\\mathbfit{{d}}$/TE = {S.shown('N-1400')} s$^{{−1}}$", ha="right", va="bottom", fontsize=S.PT_TEXT, color=S.RELAX_T, fontweight="bold")
S.audit(fig, NAME, [62, 132, 71, 2, 100, 0, -15.8, LO, HI, 1])
S.save(fig, NAME, dict(figure="Fig. 1 (v65)", inputs={i: S.ledger(i) for i in ("N-093", "N-043", "N-1335", "N-1304", "N-1400", "N-1401", "N-1194", "N-1195", "N-1198", "N-1199")},
       T2en_if_alone_ms=T2L, TE_maps=[T1, T2], lesion_shift_logit=dict(TE62_both=d1, TE132_fewer=d1, TE132_longer_T2=d2), neurite_area_target=dict(unchanged=NU, fewer=NU_L), neurite_area_drawn=drawn,
       ranges_per_s=dict(A=XA, B=XB), maps="Fig. S1 tiles (F1_maps.pdf), public multi-TE series, CC BY; spot drawn",
       gray_window=[LO, HI], map_centers_on_TE_axis_mm=[c1, c2], TE_axis_mm=dict(x0=X0, width=AW, xmax=XMAX)))
