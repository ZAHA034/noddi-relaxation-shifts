"""Fig. 4 (v45c): (a) the signal model of the design without noise, on the NDI axis; (b-d) the panels of Fig. 4 v41, same stored values.
(a) Eq. (4) with equal T1 and proton density: both groups have neurite fraction 0.46 (N-093), control T2 of Section 3.1, extra-neurite T2 of
patients 9.84 % longer (N-928), one site at TE 70 and one at TE 100 ms. Site adjustment = one additive term per site on the logit scale
estimated with the group term (balanced groups); second TE = extrapolation of every group mean to TE 0. Expected values, no simulated people."""
import importlib.util, pathlib, sys
sys.dont_write_bytecode = True
H_ = pathlib.Path(__file__).resolve().parent
sp = importlib.util.spec_from_file_location("common_v45b", H_ / "common_v45b.py"); B = importlib.util.module_from_spec(sp); sp.loader.exec_module(B)
C, S, np = B.C, B.S, B.np
from matplotlib.patches import FancyArrowPatch, Rectangle  # noqa: E402

NAME = "Fig4_v45c"
W, H = 190.0, 122.0
fig = S.new_fig(W, H); TOP = H - 4.0
over = S.ax_mm(fig, 0, 0, W, H); over.set_xlim(0, W); over.set_ylim(0, H); over.axis("off"); over.set_zorder(5)
CTRL = "#6f7a84"

# ------------------------------------------------------------------ (a)
S.header(fig, 2.0, TOP, "a", "Equal neurites, longer T2 in patients: site adjustment aligns the sites and leaves the false gap")
for k, x, t, col in (("healthy", 3.0, "controls", S.INK2), ("relax", 22.5, "patients", S.RELAX_T)):
    B.tissue(S.ax_mm(fig, x, 88.0, 17.5, 17.5), k, 0.46); over.text(x + 8.75, 106.2, t, ha="center", va="bottom", fontsize=S.PT_TEXT, fontweight="bold", color=col)
over.text(21.5, 86.6, "equal neurite fraction,\nlonger extra-neurite T2", ha="center", va="top", fontsize=S.PT_TEXT, color=S.INK2, linespacing=1.1)
T2IN, T2EN, NU, k = S.ledger("N-644"), S.ledger("N-043"), S.ledger("N-093"), 1 + S.ledger("N-928") / 100
TE = {"A": 70.0, "B": 100.0}
slope = {"c": 1 / T2EN - 1 / T2IN, "p": 1 / (T2EN * k) - 1 / T2IN}
raw = {(s_, g): C.logit(NU) + TE[s_] * slope[g] for s_ in TE for g in "cp"}
grand = np.mean(list(raw.values())); adj = {(s_, g): v - np.mean([raw[s_, "c"], raw[s_, "p"]]) + grand for (s_, g), v in raw.items()}
ext = {q: v - TE[q[0]] * slope[q[1]] for q, v in raw.items()}
gap = {s_: raw[s_, "p"] - raw[s_, "c"] for s_ in TE}
for s_ in TE:                                                     # the NDI drops of Section 4.1 at these TEs (0.030 and 0.041 at NDI 0.46)
    assert abs((adj[s_, "p"] - adj[s_, "c"]) - gap[s_]) < 1e-12
ax = S.ax_mm(fig, 58.0, 79.0, 130.0, 27.0); ax.set_xlim(-0.5, 8.5); ax.set_ylim(0.435, 0.66)
ax.axhline(NU, color=S.INK, lw=0.9, ls=(0, (3, 2)), zorder=1)
xs = {0: (0.3, 1.5), 1: (3.4, 4.6), 2: (6.5, 7.7)}
for i, (dat, ttl, sub) in enumerate(((raw, "As measured", "sites differ, groups differ"), (adj, "After site adjustment", "sites aligned, groups still differ"), (ext, "With a second TE", "on average, both at the true NDI"))):
    for s_, x in zip(TE, xs[i]):
        yc_, yp = C.expit(dat[s_, "c"]), C.expit(dat[s_, "p"])
        if i < 2:
            ax.plot([x, x], [yc_, yp], color=S.LOSS, lw=1.5, zorder=2, solid_capstyle="butt")
            ax.plot([x], [yc_], "o", ms=5.2, mfc=CTRL, mec="white", mew=0.8, zorder=4); ax.plot([x], [yp], "o", ms=5.2, mfc=S.RELAX, mec="white", mew=0.8, zorder=4)
        else:
            ax.plot([x - 0.09], [yc_], "o", ms=5.2, mfc=CTRL, mec="white", mew=0.8, zorder=4); ax.plot([x + 0.09], [yp], "o", ms=5.2, mfc=S.RELAX, mec="white", mew=0.8, zorder=4)
        ax.text(x, 0.4285, f"site {s_}" + (f"\nTE {TE[s_]:.0f} ms" if i == 0 else ""), ha="center", va="top", fontsize=S.PT_TEXT, color=S.INK2, linespacing=1.05)
    xm = np.mean(xs[i]); X = 58.0 + 130.0 * (xm + 0.5) / 9.0
    over.text(X, 110.6, ttl, ha="center", va="bottom", fontsize=S.PT_HEAD, fontweight="bold", color=S.INK); over.text(X, 110.2, sub, ha="center", va="top", fontsize=S.PT_TEXT, color=S.LOSS_T if i == 1 else S.INK2)
for x in (2.45, 5.55):
    ax.plot([x, x], [0.435, 0.66], color=S.RULE, lw=0.5)
ax.text(2.35, NU + 0.004, f"true NDI {NU:.2f}", ha="right", va="bottom", fontsize=S.PT_TEXT, color=S.INK)
ax.text(0.3 + 0.16, C.expit(raw["A", "c"]), "controls", ha="left", va="center", fontsize=S.PT_TEXT, color=S.INK2); ax.text(0.3 + 0.16, C.expit(raw["A", "p"]) - 0.002, "patients", ha="left", va="center", fontsize=S.PT_TEXT, color=S.RELAX_T)
ax.text(1.5 + 0.16, C.expit(np.mean([raw["B", "c"], raw["B", "p"]])), "false gap", ha="left", va="center", fontsize=S.PT_TEXT, color=S.LOSS_T)
ax.set_yticks([0.45, 0.5, 0.55, 0.6, 0.65]); ax.set_yticklabels(["0.45", "0.50", "0.55", "0.60", "0.65"]); ax.set_xticks([]); ax.set_ylabel("Mean NDI"); S.despine(ax); ax.spines["bottom"].set_visible(False)

# ------------------------------------------------------------------ (b, c) forests and (d) second TE: stored values of Fig4_v41
import csv  # noqa: E402
V = {}
for r in csv.DictReader((S.R / "figures_v41/Fig4_v41_values.csv").open(encoding="utf-8")):
    V[r["panel"], r["series"], r["x"]] = float(r["y"])
AN = [("M1", "ComBat"), ("M1c", "ComBat, controls only"), ("M2", "Fixed site term"), ("M3_te0", "Group × TE term"),
      ("M5a", "Measured relaxation"), ("M5b", "… with 10 % error")]
SITE = {"M1", "M1c", "M2"}
YP = {k_: (len(AN) - 1 - i) + (0.45 if k_ in SITE else 0.0) for i, (k_, _) in enumerate(AN)}
TOP2 = 67.0; XL = (-0.36, 0.36); AW = 38.0; AY, AH = 12.5, 42.0; shown = []
for old, letter, x0, hdr in (("a", "b", 42.0, "Longer extra-neurite T2"), ("b", "c", 95.0, "Longer T2, both compartments")):
    ax = S.ax_mm(fig, x0, AY, AW, AH)
    ax.axvspan(XL[0], 0, color="#fbeee5", lw=0, zorder=0); ax.axvline(0, color=S.INK, lw=0.9, zorder=1)
    for k_, _ in AN:
        col = S.LOSS if k_ in SITE else S.RELAX
        b_, w_, cov, sb = (V[old, s2, k_] for s2 in ("fitter SNR 20 bias", "fitter SNR 20 mean width", "fitter SNR 20 coverage", "signal model bias"))
        y = YP[k_]
        ax.plot([b_ - w_ / 2, b_ + w_ / 2], [y, y], color=col, lw=S.LW_BOLD, zorder=3); ax.plot(b_, y, "o", ms=5.8, mfc=col, mec="white", mew=0.8, zorder=4)
        ax.plot(sb, y + 0.33, "D", ms=3.2, mfc="white", mec=S.INK, mew=0.7, zorder=4)
        shown.append(round(cov, 2))
        ax.text(1.06, y, f"{cov:.2f}", transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=S.PT_TEXT, color=S.INK, fontweight="bold" if cov < 0.1 else "normal")
    ax.text(1.04, len(AN) + 0.05, "coverage\n(fitted)", transform=ax.get_yaxis_transform(), ha="left", va="bottom", fontsize=S.PT_TEXT, color=S.INK2, linespacing=1.0)
    ax.set_xlim(*XL); ax.set_ylim(-0.6, len(AN) - 0.05); ax.set_xticks([-0.3, -0.15, 0, 0.15, 0.3]); ax.set_xticklabels(["−0.3", "−0.15", "0", "0.15", "0.3"])
    ax.set_yticks([YP[k_] for k_, _ in AN]); ax.set_yticklabels([n_ for _, n_ in AN] if old == "a" else []); ax.tick_params(axis="y", length=0, pad=4, labelcolor=S.INK)
    S.despine(ax, left=False)
    ax.text(0.012, len(AN) + 0.05, "truth", ha="left", va="bottom", fontsize=S.PT_TEXT, color=S.INK, fontweight="bold")
    ax.text(-0.02, len(AN) + 0.05, "reads as loss", ha="right", va="bottom", fontsize=S.PT_TEXT, color=S.LOSS_T)
    S.header(fig, x0 - (40 if old == "a" else 2), TOP2, letter, hdr)
fig.text((42 + 95 + AW) / 2 / W, 3.6 / H, "Estimated fraction difference (logit); truth 0", ha="center", va="baseline", fontsize=S.PT_LABEL, color=S.INK)
for k0, k1, txt, col in (("M2", "M1", "site\nadjustment", S.LOSS_T), ("M5b", "M3_te0", "TE or\nrelaxation", S.RELAX_T)):
    f = lambda y: AY + AH * (y + 0.6) / (len(AN) + 0.55)  # noqa: E731
    y0, y1_ = f(YP[k0] - 0.35), f(YP[k1] + 0.35)
    over.plot([2.6, 2.6], [y0, y1_], color=col, lw=1.5); over.text(4.0, (y0 + y1_) / 2, txt, rotation=90, ha="left", va="center", fontsize=S.PT_TEXT, color=col, fontweight="bold", linespacing=1.0)
ax = S.ax_mm(fig, 158.0, AY, 20.0, AH); DT = (10, 20, 30, 40); ax.axhline(0, color=S.INK, lw=0.7, ls=(0, (3, 2)), zorder=4); ends = {}
for snr in (10, 20, 40):
    bs, ws = (np.array([V["c", f"fitter SNR {snr} {q}", str(d)] for d in DT]) for q in ("bias", "mean width"))
    ax.fill_between(DT, bs - ws / 2, bs + ws / 2, color={10: "#cfe2f1", 20: "#7fb3d9", 40: "#1f6ea5"}[snr], lw=0, zorder=2); ends[snr] = bs[-1] + ws[-1] / 2
ax.set_xlim(8.5, 41); ax.set_ylim(-0.8, 0.8); ax.set_xticks([10, 20, 30, 40]); ax.set_yticks([-0.8, -0.4, 0, 0.4, 0.8]); ax.set_yticklabels(["−0.8", "−0.4", "0", "0.4", "0.8"])
ax.set_xlabel("Second-TE spacing (ms)"); ax.set_ylabel("Estimated difference (logit)"); S.despine(ax)
for snr, yl in ((10, 0.33), (20, 0.17), (40, 0.01)):          # short leaders that end at their own label
    ax.annotate(f"SNR {snr}", (40, ends[snr]), xytext=(42.8, yl), ha="left", va="center", fontsize=S.PT_TEXT, color=S.INK, annotation_clip=False, arrowprops=dict(arrowstyle="-", lw=0.5, color=S.INK2, shrinkA=0.5, shrinkB=0.5))
S.header(fig, 146.0, TOP2, "d", "A second TE: valid but wide")
over.plot([4.5, 9.5], [61.0] * 2, color=S.INK2, lw=S.LW_BOLD); over.plot([7], [61.0], "o", ms=5, mfc=S.INK2, mec="white")
over.text(10.5, 61.0, "fitted, SNR 20: mean, 95 % interval", va="center", fontsize=S.PT_TEXT, color=S.INK2); over.plot([7], [57.4], "D", ms=3.2, mfc="white", mec=S.INK, mew=0.7); over.text(10.5, 57.4, "signal model", va="center", fontsize=S.PT_TEXT, color=S.INK2)
S.audit(fig, NAME, [0, 70, 100, 10, 20, 40, 95, NU] + shown, skip_numbers=("10 % error",))
S.save(fig, NAME, dict(figure="Fig. 4 (v45c)", panels_bcd="figures_v41/Fig4_v41_values.csv (unchanged values)", coverage=shown, panel_a=dict(kind="signal model, expected values, no noise", fraction=NU, T2en_factor=k, TE=TE,
       NDI={n_: {f"{q[0]}-{q[1]}": float(C.expit(v)) for q, v in d_.items()} for n_, d_ in (("measured", raw), ("adjusted", adj), ("second_TE", ext))}, gap_logit={q: float(v) for q, v in gap.items()})))
