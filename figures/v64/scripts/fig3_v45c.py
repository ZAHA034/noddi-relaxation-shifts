"""Fig. 3 (v45c): stored values of Fig. 3 v41 (read-only json) with one location drawing per row.
Drawings: outlines from the public healthy maps of Fig. S1; gray = the reference white matter of the row, orange = lesions (drawn). The
periventricular / deep split follows the analysis plan (within / beyond 10 mm of the lateral ventricles), the reference tissue keeps the
3 mm rim of the plan around every lesion; both are checked below. No ADNI image is shown or read. The contrast without lesions (panel c
of v44) is the last row of (b), because it is the same ratio on the same axis."""
import importlib.util, json, pathlib, sys
sys.dont_write_bytecode = True
H_ = pathlib.Path(__file__).resolve().parent
sp = importlib.util.spec_from_file_location("common_v45b", H_ / "common_v45b.py"); B = importlib.util.module_from_spec(sp); sp.loader.exec_module(B)
C, S, np = B.C, B.S, B.np

NAME = "Fig3_v45c"
V = json.loads((S.R / "figures_v41/Fig3_v41_values.json").read_text(encoding="utf-8"))["values"]; BD = V["band"]
brain, vent, wm, dist = B.anatomy()

# ------------------------------------------------------------------ drawn lesions: (x, y, radius, seed, stretch, rotation)
PV = [(63, 56.5, 3.2, 1, (1.35, 0.9), 0.1), (80.5, 57.0, 3.0, 2, (1.35, 0.9), -0.1), (41, 112, 3.6, 3, (0.8, 1.7), 0.1), (103, 113, 3.8, 4, (0.8, 1.7), -0.1)]
DP = [(42, 62, 4.2, 11, (0.9, 1.35), 0.0), (102, 66, 4.4, 12, (0.9, 1.35), 0.0), (46, 41, 3.4, 13, (1.0, 1.1), 0.0), (99, 43, 3.2, 14, (1.0, 1.1), 0.0), (38, 141, 3.8, 15, (1.0, 1.2), 0.3), (105, 139, 3.4, 16, (1.0, 1.2), -0.3)]


def draw(L, shrink=1.0):
    z = np.zeros(wm.shape)
    for x, y, r, sd, st, rot in L:
        z = np.maximum(z, C.blob(x, y, r * shrink, seed=sd, stretch=st, rot=rot, wob=0.14, soft=0.6))
    return z


pv, dp = draw(PV), draw(DP); every = np.maximum(pv, dp); core = draw(PV + DP, 0.55)
chk = {}
for nm, L, ok in (("pv", PV, lambda d: d <= B.PV_MM), ("deep", DP, lambda d: d > B.PV_MM)):
    for i, q in enumerate(L):
        m = draw([q]) > 0.5; chk[f"{nm}{i}"] = dict(min_mm=float(dist[m].min()), max_mm=float(dist[m].max()), in_wm=float(wm[m].mean()))
        if not ok(dist[m]).all() or wm[m].mean() < 0.9:
            print("LOCATION", nm, i, chk[f"{nm}{i}"])
            chk["bad"] = True
if chk.pop("bad", False) and "--draft" not in sys.argv:
    sys.exit("a drawn lesion is outside its band or outside the white matter")
free = wm & (B.edt(every > 0.5) > B.RIM_MM)                        # normal-appearing white matter: at least 3 mm from lesions
near, far = free & (dist <= B.PV_MM), free & (dist > B.PV_MM)
REF = {"all": free, "deep": far, "pv": near, "core": free}
LES = {"all": (every, None), "deep": (dp, None), "pv": (pv, None), "core": (core, every)}
F = 8
CB, CV, CR, CR2 = "#eceef1", "#ffffff", "#b5bcc4", "#6f7b87"


def layer(ax, z, col, lo=0.42, hi=0.58, alpha=1.0, zo=2):
    im = np.zeros((C.NY * F, C.NX * F, 4)); im[..., :3] = [int(col[i:i + 2], 16) / 255 for i in (1, 3, 5)]
    im[..., 3] = alpha * np.clip((C.up(z, F) - lo) / (hi - lo), 0, 1); ax.imshow(im, extent=(0, C.NX, C.NY, 0), interpolation="bilinear", zorder=zo)


def key(ax, refs, les=None, outline=None):
    ax.axis("off"); layer(ax, C.blur(brain.astype(float), 2.2), CB, zo=1)
    for z, col in refs:
        layer(ax, C.blur(z.astype(float), 0.9), col, zo=2)
    layer(ax, C.blur(vent.astype(float), 0.9), CV, zo=3)
    if les is not None:
        layer(ax, les, S.LOSS, zo=5)
    if outline is not None:
        ax.contour(np.arange(C.NX) + 0.5, np.arange(C.NY) + 0.5, outline, levels=[0.5], colors=[S.LOSS], linewidths=0.45, zorder=4)
    ax.set_xlim(4, C.NX - 4); ax.set_ylim(C.NY - 2, 3)


# ------------------------------------------------------------------ layout
ROWS = [("all", "All hyperintensities", "against all\nnormal-appearing WM", False), ("deep", "Deep lesions", "against deep\nnormal-appearing WM", True),
        ("pv", "Periventricular lesions", "against periventricular\nnormal-appearing WM", False), ("core", "Lesion cores", "against all\nnormal-appearing WM", True)]
W, H = 190.0, 129.0
fig = S.new_fig(W, H); TOP = H - 4.0
over = S.ax_mm(fig, 0, 0, W, H); over.set_xlim(0, W); over.set_ylim(0, H); over.axis("off"); over.set_zorder(6)
Y0, RH, GAP, KH, KW = 11.5, 18.8, 5.2, 18.2, 14.8
yc = {"free": Y0 + RH / 2}
yc["core"] = yc["free"] + RH + GAP
yc["pv"] = yc["core"] + RH; yc["deep"] = yc["pv"] + RH; yc["all"] = yc["deep"] + RH + GAP
AH = 5 * RH + 2 * GAP; YT = Y0 + AH
OFF = {"G1": 4.4, "G2": 0.0, "R": -4.4}
MK = {"G1": ("o", S.INK, S.INK, 5.0), "G2": ("s", "white", S.INK, 4.4)}


def put(ax, e, lo, hi, y, mk, mfc, col, ms):
    ax.plot([lo, hi], [y] * 2, color=col, lw=1.1, zorder=4); ax.plot([e], [y], mk, ms=ms, mfc=mfc, mec=col, mew=0.9, zorder=5)


def forest(ax, ko, kr):
    for k, *_r, reg in ROWS:
        for g, (mk, mfc, col, ms) in MK.items():
            put(ax, *V[ko][f"{g}|{k}"], yc[k] - Y0 + OFF[g], mk, mfc, col, ms)
        put(ax, *V[kr][k], yc[k] - Y0 + OFF["R"], "D", S.REPL if reg else "white", S.REPL, 4.9)
    ax.set_ylim(0, AH); ax.set_yticks([]); S.despine(ax, left=False)


for k, n1, n2, reg in ROWS:
    key(S.ax_mm(fig, 1.0, yc[k] - KH / 2, KW, KH), [(REF[k], CR)], *LES[k])
    over.text(17.6, yc[k] + 1.5, n1, ha="left", va="bottom", fontsize=S.PT_HEAD, fontweight="bold", color=S.INK)
    over.text(17.6, yc[k] + 0.5, n2, ha="left", va="top", fontsize=S.PT_TEXT, color=S.INK2, linespacing=1.05)
key(S.ax_mm(fig, 1.0, yc["free"] - KH / 2, KW, KH), [(near, CR2), (far, CR)])
over.text(17.6, yc["free"] + 1.5, "Check without lesions", ha="left", va="bottom", fontsize=S.PT_HEAD, fontweight="bold", color=S.INK)
over.text(17.6, yc["free"] + 0.5, "periventricular (dark) against\ndeep normal-appearing WM", ha="left", va="top", fontsize=S.PT_TEXT, color=S.INK2, linespacing=1.05)
for y, t in ((yc["all"] + RH / 2 + 0.6, "NDI: pre-specified, tested blind"), (yc["deep"] + RH / 2 + 0.9, "Post hoc in the original sample")):
    over.text(1.0, y, t, ha="left", va="bottom", fontsize=S.PT_TEXT, fontstyle="italic", color=S.INK2)
for y in (yc["deep"] + RH / 2 + GAP - 0.4, yc["core"] - RH / 2 - GAP / 2):
    over.plot([1, 188], [y, y], color=S.RULE, lw=0.5)

# (a)
AX0, AW, XL = 59.0, 74.0, (-1.56, 0.03)
X = lambda v: AX0 + (v - XL[0]) / (XL[1] - XL[0]) * AW  # noqa: E731
yb = yc["core"] - RH / 2 - GAP / 2 - Y0                              # (a) ends above the row without lesions
ax = S.ax_mm(fig, AX0, Y0 + yb, AW, AH - yb); ax.set_xlim(*XL)
aa = S.ax_mm(fig, AX0, Y0, AW, AH); aa.set_xlim(*XL); aa.patch.set_alpha(0); ax.set_zorder(1); aa.set_zorder(2)
ax.axvspan(BD["b_lo"], BD["a_hi"], color="#e8eaed", lw=0); ax.axvspan(BD["a_lo"], BD["b_hi"], color="#cfd3d8", lw=0)
ax.plot([0, 0], [0, AH - yb], color=S.INK2, lw=0.8); ax.set_ylim(0, AH - yb); ax.set_yticks([]); S.despine(ax, left=False)
ax.set_xticks([-1.5, -1.0, -0.5, 0]); ax.set_xticklabels(["−1.5", "−1.0", "−0.5", "0"]); ax.set_xlabel("Lesion − normal-appearing WM, logit NDI")
forest(aa, "logit", "rep_logit"); aa.axis("off")
thr = V["registered_core_threshold"]; yr = yc["core"] - Y0 + OFF["R"]
aa.plot([thr, thr], [yr - 2.4, yr + 2.4], color=S.REPL_T, lw=1.5, zorder=6); aa.text(thr - 0.02, yr, "registered\nthreshold", ha="right", va="center", fontsize=S.PT_TEXT, color=S.REPL_T, linespacing=0.95)
for lo, hi, y, t in ((BD["a_lo"], BD["a_hi"], YT + 4.0, "A: young adults"), (BD["b_lo"], BD["b_hi"], YT + 1.0, "B: healthy multi-echo values")):
    over.plot([X(lo), X(hi)], [y, y], color="#8f959c", lw=1.4); over.text(X(lo) - 1.0, y, t, ha="right", va="center", fontsize=S.PT_TEXT, color=S.INK2)
S.header(fig, 57.0, TOP, "a", "NDI deficit; gray, from reported lesion T2 alone")
# (b)
BX0, BW = 143.0, 44.0
bx = S.ax_mm(fig, BX0, Y0, BW, AH); bx.set_xlim(0.55, 1.14); bx.axvline(1.0, color=S.INK, lw=0.9, ls=(0, (3, 2)), zorder=2); forest(bx, "rin", "rep_rin")
for g, (mk, mfc, col, ms) in MK.items():
    put(bx, *V["lesion_free_rin"][g], yc["free"] - Y0 + OFF[g], mk, mfc, col, ms)
put(bx, *V["lesion_free_rin"]["R"], yc["free"] - Y0 + OFF["R"], "D", S.REPL, S.REPL, 4.9)
bx.set_xticks([0.6, 0.8, 1.0]); bx.set_xlabel("Intra-neurite b0 signal, ratio")
over.text(BX0 + BW * 0.45 / 0.59 + 1.0, YT + 0.8, "extra-neurite T2 alone: 1", ha="right", va="bottom", fontsize=S.PT_TEXT, color=S.INK2)
S.header(fig, 138.0, TOP, "b", "Signal inside neurites")
over.text(BX0 + BW * 0.45 / 0.59 + 1.0, YT + 4.4, "post hoc in the original sample", ha="right", va="bottom", fontsize=S.PT_TEXT, fontstyle="italic", color=S.INK2)
# key
ky = (yc["free"] - 1.2, yc["free"] - 5.4)
for y, t, col in ((ky[0], "original sample", S.INK), (ky[1], "replication", S.REPL_T)):
    over.text(60.0, y, t, va="center", ha="left", fontsize=S.PT_TEXT, color=col, fontweight="bold")
for x, y, mk, mfc, mec, ms, t in ((83.0, ky[0], "o", S.INK, S.INK, 5.0, "Prisma Fit"), (116.0, ky[0], "s", "white", S.INK, 4.4, "Prisma"),
                                  (83.0, ky[1], "D", S.REPL, S.REPL, 4.9, "in a registered reading"), (116.0, ky[1], "D", "white", S.REPL, 4.9, "not registered")):
    over.plot([x], [y], mk, ms=ms, mfc=mfc, mec=mec, mew=0.9); over.text(x + 1.9, y, t, va="center", ha="left", fontsize=S.PT_TEXT, color=S.REPL_T if mk == "D" else S.INK)
S.audit(fig, NAME, [0.9, 1])
S.save(fig, NAME, dict(figure="Fig. 3 (v45c)", source="figures_v41/Fig3_v41_values.json (unchanged values)", values=V, drawn_lesions_distance_to_ventricles=chk, rule_mm=dict(periventricular=B.PV_MM, rim=B.RIM_MM)))
