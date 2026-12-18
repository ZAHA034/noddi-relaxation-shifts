"""Fig. 3 (v41): lesion NDI deficits against the shifts from reported lesion relaxation, in two ADNI samples (values of v35).
    unset VIRTUAL_ENV; MPLCONFIGDIR=<scratch> PYTHONDONTWRITEBYTECODE=1 nice -n 15 python3 -I -B fig3_v41.py

Values: figures_v19/fig3_adni_v35_values.json (group-level estimates and intervals written by fig3_adni_v35.py; read-only).
Every drawn estimate and interval end is checked against the ledger row the text cites before drawing (guards below).
Visual changes against v35 (owner decision P3; no value, band or threshold changes):
  * house palette: reported relaxation is neutral gray (light: one reference, darker: both), the replication sample is the
    house replication hue, the original sample is ink (circle Prisma Fit, square Prisma);
  * the references are named once by brackets above (a), not by colored letters;
  * group headers ("Pre-specified, tested blind" / "Post hoc; replication registered") replace the divider the replication
    point of H1 crossed;
  * replication diamonds are filled where the replication reading was registered (deep lesions, cores) and open where it was
    not (H1, periventricular; Table 1);
  * row labels name both regions; (c) carries its contrast label; one font with the other figures.
No participant data: group-level summaries only.
"""
import importlib.util
import json
import pathlib
import sys

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sp = importlib.util.spec_from_file_location("house_style_v41", HERE / "house_style_v41.py")
S = importlib.util.module_from_spec(sp); sp.loader.exec_module(S)
S.use()
from matplotlib.lines import Line2D  # noqa: E402

NAME = "Fig3_v41"
SRC = S.R / "figures_v19/fig3_adni_v35_values.json"
V = json.loads(SRC.read_text(encoding="utf-8"))

# ------------------------------------------------------------------------------------------------ guards (value = ledger row)
G = [("logit", "G1|all", ("N-1335", "N-1336", "N-1337"), 3), ("logit", "G2|all", ("N-1362", "N-1363", "N-1364"), 3),
     ("logit", "G1|core", ("N-1447", "N-1457", "N-1458"), 2), ("logit", "G2|core", ("N-1450", "N-1463", "N-1464"), 2),
     ("logit", "G1|pv", ("N-1448", None, None), 2), ("logit", "G2|pv", ("N-1451", None, None), 2),
     ("logit", "G1|deep", ("N-1449", None, None), 2), ("logit", "G2|deep", ("N-1452", None, None), 2),
     ("rep_logit", "all", ("N-1615", "N-1616", "N-1617"), 2), ("rep_logit", "core", ("N-1606", "N-1607", "N-1608"), 2),
     ("rep_logit", "deep", ("N-1611", "N-1612", "N-1613"), 2), ("rep_logit", "pv", ("N-1630", "N-1631", "N-1632"), 2),
     ("rin", "G1|deep", ("N-1502", None, None), 2), ("rin", "G2|deep", ("N-1516", None, None), 2),
     ("rin", "G1|all", ("N-1492", None, None), 2), ("rin", "G2|all", ("N-1506", None, None), 2),
     ("rin", "G1|core", ("N-1496", None, None), 2), ("rin", "G2|core", (None, None, "N-1534"), 2)]
for blk, key, ids, k in G:
    for v, i in zip(V[blk][key], ids):
        if i:
            S.check(i, v, k, tol=1e-9)
B = V["band"]
S.check("N-1194", B["a_hi"], 2, tol=1e-3); S.check("N-1195", B["a_lo"], 2, tol=1e-3)
S.check("N-1198", B["b_hi"], 2, tol=1e-3); S.check("N-1199", B["b_lo"], 2, tol=1e-3)
S.check("N-1628", V["registered_core_threshold"], 2, tol=1e-9)
import math  # noqa: E402
for g, i in (("G1", "N-1564"), ("G2", "N-1567"), ("R", "N-1625")):
    S.check(i, math.log(V["lesion_free_rin"][g][0]), 3, tol=1e-9)
S.check("N-1626", math.log(V["lesion_free_rin"]["R"][1]), 3, tol=1e-9)
S.check("N-1627", math.log(V["lesion_free_rin"]["R"][2]), 3, tol=1e-9)

ROWS = [("all", "All hyperintensities − NAWM (H1)", False),
        ("deep", "Deep lesions − deep NAWM", True),
        ("pv", "Periventricular lesions − periventricular NAWM", False),
        ("core", "Lesion cores (≥ 0.9) − all NAWM", True)]          # True: a replication reading was registered (Table 1)
YS = {"all": 4.55, "deep": 2.85, "pv": 1.75, "core": 0.65}
OFF = {"G1": 0.21, "G2": 0.0, "R": -0.25}
W, H = 190.0, 86.0
fig = S.new_fig(W, H)
TOP = H - 4.2


def forest(ax, key_o, key_r):
    for k, _, reg in ROWS:
        y = YS[k]
        for g, mk, mfc, ms in (("G1", "o", S.INK, 4.4), ("G2", "s", "white", 3.9)):
            est, lo, hi = V[key_o][f"{g}|{k}"]
            ax.plot([lo, hi], [y + OFF[g]] * 2, color=S.INK, lw=S.LW_DATA, zorder=4)
            ax.plot([est], [y + OFF[g]], mk, ms=ms, mfc=mfc, mec=S.INK, mew=0.9, zorder=5)
        est, lo, hi = V[key_r][k]
        ax.plot([lo, hi], [y + OFF["R"]] * 2, color=S.REPL, lw=S.LW_DATA, zorder=4)
        ax.plot([est], [y + OFF["R"]], "D", ms=4.3, mfc=S.REPL if reg else "white", mec=S.REPL, mew=1.0, zorder=5)


def frame(ax, ylab=True):
    ax.set_ylim(-0.32, 5.75)
    ax.axhline(3.72, color=S.RULE, lw=S.LW_REF, zorder=1)
    ax.set_yticks([YS[k] for k, _, _ in ROWS])
    ax.set_yticklabels([lab for _, lab, _ in ROWS] if ylab else [])
    ax.tick_params(axis="y", length=0, pad=4)
    ax.tick_params(axis="y", labelcolor=S.INK)
    S.despine(ax, left=False)
    ax.grid(axis="x", color=S.GRID, lw=0.5, zorder=0)
    ax.set_axisbelow(True)


# ------------------------------------------------------------------------------------------------ (a)
ax = S.ax_mm(fig, 66.0, 15.0, 60.0, 52.0)
ax.axvspan(B["a_lo"], B["a_hi"], color=S.LIT_FILL, lw=0, zorder=0)
ax.axvspan(B["b_lo"], B["b_hi"], color=S.LIT_FILL, lw=0, zorder=0)
ax.axvspan(max(B["a_lo"], B["b_lo"]), min(B["a_hi"], B["b_hi"]), color=S.LIT_FILL2, lw=0, zorder=0)
forest(ax, "logit", "rep_logit")
frame(ax)
thr = V["registered_core_threshold"]
yr = YS["core"] + OFF["R"]
ax.plot([thr, thr], [yr - 0.22, yr + 0.22], color=S.REPL_T, lw=1.5, zorder=6)
ax.text(thr, yr - 0.27, "registered threshold", ha="center", va="top", fontsize=S.PT_TEXT, color=S.REPL_T)
ax.set_xlim(-1.70, 0.0)
ax.set_xticks([-1.5, -1.0, -0.5, 0.0]); ax.set_xticklabels(["−1.5", "−1.0", "−0.5", "0"])
ax.set_xlabel("Lesion − NAWM, logit NDI")
ax.text(-1.67, 5.47, "Pre-specified, tested blind", ha="left", va="center", fontsize=S.PT_TEXT, fontstyle="italic",
        color=S.INK2)
ax.text(-1.67, 3.50, "Post hoc; replication registered", ha="left", va="center", fontsize=S.PT_TEXT, fontstyle="italic",
        color=S.INK2)
# the two references, named once: bracket over each range, its name to the left (free space above the row labels)
for (lo, hi), yb, lab in (((B["b_lo"], B["b_hi"]), 6.00, "B: against healthy multi-echo values"),
                          ((B["a_lo"], B["a_hi"]), 6.48, "A: against young adults")):
    ax.plot([lo, hi], [yb, yb], color=S.LIT_LINE, lw=1.5, clip_on=False)
    ax.text(lo - 0.03, yb, lab, ha="right", va="center", fontsize=S.PT_TEXT, color=S.INK2, clip_on=False)
S.header(fig, 2.0, TOP, "a", "Lesion deficits against the shifts from reported lesion T2 (gray)")

# ------------------------------------------------------------------------------------------------ (b)
bx = S.ax_mm(fig, 133.0, 15.0, 32.0, 52.0)
bx.axvline(1.0, color=S.INK2, lw=S.LW_REF, ls=(0, (3, 2)), zorder=2)
bx.text(0.99, 5.60, "extra-neurite\nT2 alone", ha="right", va="top", fontsize=S.PT_TEXT, color=S.INK2, linespacing=0.95)
forest(bx, "rin", "rep_rin")
frame(bx, ylab=False)
bx.set_xlim(0.55, 1.04); bx.set_xticks([0.6, 0.8, 1.0])
bx.set_xlabel("Intra-neurite b0 ratio")
S.header(fig, 130.0, TOP, "b", "Second equation")

# ------------------------------------------------------------------------------------------------ (c)
cx = S.ax_mm(fig, 172.0, 15.0, 15.0, 17.0)
lf = V["lesion_free_rin"]
for i, (g, mk, mfc, col, ms) in enumerate((("G1", "o", S.INK, S.INK, 4.4), ("G2", "s", "white", S.INK, 3.9),
                                           ("R", "D", S.REPL, S.REPL, 4.3))):
    est, lo, hi = lf[g]
    y = 2 - i
    cx.plot([lo, hi], [y, y], color=col, lw=S.LW_DATA)
    cx.plot([est], [y], mk, ms=ms, mfc=mfc, mec=col, mew=0.9)
cx.axvline(1.0, color=S.INK2, lw=S.LW_REF, ls=(0, (3, 2)))
cx.set_ylim(-0.6, 2.6); cx.set_yticks([]); cx.set_xlim(0.96, 1.13); cx.set_xticks([1.0, 1.1])
S.despine(cx, left=False)
cx.set_xlabel("b0 ratio")
cx.text(0.955, 3.05, "No lesion:\nperiventricular −\ndeep NAWM", ha="left", va="bottom", fontsize=S.PT_TEXT, color=S.INK2,
        linespacing=1.25)   # v42: looser lines (0.95 read as one block)
S.header(fig, 168.0, 47.0, "c")

# ------------------------------------------------------------------------------------------------ key (two groups)
k = S.ax_mm(fig, 2.0, 1.5, 60.0, 11.5); k.axis("off"); k.set_xlim(0, 60); k.set_ylim(0, 11.5)
k.text(0, 9.0, "Original sample", ha="left", va="center", fontsize=S.PT_TEXT, color=S.INK, fontweight="bold")
k.plot([25.5], [9.0], "o", ms=4.4, mfc=S.INK, mec=S.INK); k.text(27.0, 9.0, "Prisma Fit", va="center", fontsize=S.PT_TEXT)
k.plot([44.5], [9.0], "s", ms=3.9, mfc="white", mec=S.INK, mew=0.9); k.text(46.0, 9.0, "Prisma", va="center", fontsize=S.PT_TEXT)
k.text(0, 5.2, "Replication", ha="left", va="center", fontsize=S.PT_TEXT, color=S.REPL_T, fontweight="bold")
k.plot([25.5], [5.2], "D", ms=4.3, mfc=S.REPL, mec=S.REPL); k.text(27.0, 5.2, "reading registered", va="center",
                                                                    fontsize=S.PT_TEXT)
k.plot([25.5], [1.6], "D", ms=4.3, mfc="white", mec=S.REPL, mew=1.0); k.text(27.0, 1.6, "reading not registered",
                                                                              va="center", fontsize=S.PT_TEXT)

allowed = [0.9]
S.audit(fig, NAME, allowed)
S.save(fig, NAME, dict(figure="Fig. 3 (v41)", source="figures_v19/fig3_adni_v35_values.json (unchanged values)",
                       values=V, guards=[g[2] for g in G] + [["N-1194", "N-1195", "N-1198", "N-1199", "N-1628", "N-1564",
                                                                "N-1567", "N-1625", "N-1626", "N-1627"]]))
