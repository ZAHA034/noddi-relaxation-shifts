"""[v27: colorbar label «grey» -> «gray» (US spelling of the manuscript); the PDF resamples the map tiles at 600 dpi with nearest-neighbour interpolation (each voxel a block of pixels, values unchanged; before, the PDF held them at the 100 dpi of the figure); outputs F1_v27.*] [v23, form A; from fig1_v22.py: (b) reads within one TE — the header says a T2 difference looks like neurite loss, and the crossing of the two model lines is marked (computed, not typed); outputs F1_v23.*] Fig. 1 (v22): (a) one brain at three echo times -- real NDI maps and their quartiles on a TE axis; (b) why a TE difference between sites matters (signal model).
    TMPDIR=<scratch> PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR=<scratch> <dmri_cov venv python> -I -B fig1_v22.py

(a) No new data read. The NDI tiles are the ones already drawn in Fig. S1 (manuscript_tex_2026-10-31/figures/F1_maps.pdf, made
2026-11-08 by make_F1.py from the multi-TE participant with the smallest ID, axial template slice MNI z = +20 mm): the embedded
images are extracted with mutool, each voxel is taken at its pixel centre (nearest-neighbour upsampling 756/145 = 928/178), and the
8-bit grey level is mapped back to NDI through the window of that row (F1_values_v13d.md: 1st-99th percentile of the three maps).
Resolution of the recovered values: one grey step = (99th - 1st)/256. The TE plot shows the 25th, 50th and 75th percentiles of the
brain voxels of each map (display only; no statistic, no test). Background = voxels connected to the tile border at grey level 0.
Guards: PDF sha256 as recorded below; 12 images of the recorded sizes; grey (R = G = B) tiles; the brain median rises TE 62 < 92 < 132
(the row order of Fig. S1); the interquartile range widens and the upper quartile rises more than the median; the window parsed from the values file equals the recorded one.
(b) Signal model only (make_F3.read_values, read-only import: ledger rows reproduce from their copies; the logit change equals N-106
and its closed form; the fraction-only gap is constant in TE).
Writes F1_v22.pdf/.png and fig1_v22_values.json here.
"""
import sys
sys.dont_write_bytecode = True
import hashlib, importlib.util, json, os, pathlib, re, subprocess, tempfile
import numpy as np
from PIL import Image
from scipy import ndimage as ndi

HERE = pathlib.Path(__file__).resolve().parent
sp = importlib.util.spec_from_file_location("style_v22", HERE / "style_v22.py")
S = importlib.util.module_from_spec(sp); sp.loader.exec_module(S)
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.patches import FancyArrowPatch, Rectangle  # noqa: E402

DRAFTS = pathlib.Path("<project-notes>")
F1PDF = DRAFTS / "manuscript_tex_2026-10-31/figures/F1_maps.pdf"
F1VAL = DRAFTS / "x15/v12/out/F1_values_v13d.md"
NX, NY, PX, PY = 145, 178, 756, 928          # crop x (-71.5, 73.5), y (-104.5, 73.5) world mm at 1 mm; drawn tile pixels
ORDER = {"TE62": 13, "TE92": 14, "TE132": 15}  # first row of Fig. S1 (NDI), columns TE 62, 92, 132 ms

os.environ.setdefault("FIG_OUT", tempfile.mkdtemp(prefix="f3theory_"))      # make_F3 writes nothing at import; keep it out of drafts
sp = importlib.util.spec_from_file_location("make_F3", f"{S.SRC}/make_F3.py")
M = importlib.util.module_from_spec(sp); sp.loader.exec_module(M)
S.use()


def tiles():
    sha = hashlib.sha256(F1PDF.read_bytes()).hexdigest()
    with tempfile.TemporaryDirectory(prefix="f1x_") as d:
        subprocess.run(["mutool", "extract", str(F1PDF)], cwd=d, check=True, capture_output=True)
        imgs = sorted(pathlib.Path(d).glob("image-*.png"))
        sizes = [Image.open(p).size for p in imgs]
        if len(imgs) != 12 or sizes.count((PX, PY)) != 9:
            sys.exit(f"F1_maps.pdf: unexpected images {sizes}")
        out = {}
        for k, n in ORDER.items():
            a = np.asarray(Image.open(pathlib.Path(d) / f"image-{n:04d}.png").convert("RGB"))
            if not ((a[..., 0] == a[..., 1]).all() and (a[..., 1] == a[..., 2]).all()):
                sys.exit(f"{k}: tile is not grey")
            ix = np.floor((np.arange(NX) + 0.5) * PX / NX).astype(int)
            iy = np.floor((np.arange(NY) + 0.5) * PY / NY).astype(int)
            out[k] = a[..., 0][np.ix_(iy, ix)].astype(int)
    m = re.search(r"\| NDI \| ([0-9.]+) \| ([0-9.]+) \| 3 \|", F1VAL.read_text(encoding="utf-8"))
    lo, hi = float(m.group(1)), float(m.group(2))
    if (lo, hi) != (0.03778876125812531, 0.914748785495758):
        sys.exit(f"window {lo, hi} differs from the recorded one")
    vals, masks = {}, {}
    for k, g in out.items():
        lab, _ = ndi.label(g == 0)
        border = set(np.unique(np.r_[lab[0], lab[-1], lab[:, 0], lab[:, -1]])) - {0}
        bg = np.isin(lab, list(border))
        masks[k] = ~bg
        vals[k] = lo + (g + 0.5) / 256.0 * (hi - lo)
    med = [float(np.median(vals[k][masks[k]])) for k in ORDER]
    if not med[0] < med[1] < med[2]:
        sys.exit(f"brain medians {med} do not rise with TE")
    return vals, masks, (lo, hi), sha, med


def main():
    V = M.read_values()
    vals, masks, (lo, hi), sha, med = tiles()
    img = {k: np.where(masks[k], vals[k], np.nan) for k in ORDER}
    W, H = 190, 74
    fig = S.fs.new_fig(W, H)
    # ------------------------------------------------------------------ (a) real maps at three TEs and their quartiles on a TE axis
    tw = 24.5
    th = tw * NY / NX
    x0s, y0 = (4.0, 29.3, 54.6), 23.0
    grey = plt.get_cmap("gray").copy(); grey.set_bad("black")
    ims = []
    for x0, k in zip(x0s, ORDER):
        ax = S.fs.ax_mm(fig, x0, y0, tw, th)
        ims.append(ax.imshow(img[k], cmap=grey, vmin=lo, vmax=hi, interpolation="nearest", origin="upper"))
        ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values():
            s.set_visible(False)
        fig.text((x0 + tw / 2) / W, (y0 + th + 1.5) / H, f"TE {k[2:]} ms", ha="center", va="bottom", fontsize=7.5,
                 fontweight="semibold", color=S.INK)
        if k == "TE62":
            ax.text(0.04, 0.02, "L", transform=ax.transAxes, color="white", fontsize=7.0, ha="left", va="bottom")
            ax.text(0.96, 0.02, "R", transform=ax.transAxes, color="white", fontsize=7.0, ha="right", va="bottom")
    cb1 = S.fs.ax_mm(fig, x0s[0] + 4, 16.0, x0s[-1] + tw - x0s[0] - 8, 1.8)
    cbar = fig.colorbar(ims[0], cax=cb1, orientation="horizontal", ticks=[0.2, 0.4, 0.6, 0.8])
    cbar.outline.set_linewidth(0.4); cbar.outline.set_edgecolor("#9a9a9a")
    cb1.tick_params(labelsize=7.0, width=0.4, length=2.0, colors=S.INK2, pad=1.5)
    cb1.text(0.5, -2.7, "Apparent NDI, one gray scale for the three maps", transform=cb1.transAxes, ha="center", va="top",
             fontsize=7.0, color=S.INK2)
    # quartiles of the brain voxels of the slice on a TE axis (display; no statistic, no test)
    tes = [int(k[2:]) for k in ORDER]
    q = {k: np.percentile(vals[k][masks[k]], [25, 50, 75]) for k in ORDER}
    q1, q2, q3 = (np.array([q[k][i] for k in ORDER]) for i in range(3))
    if not (np.allclose(q2, med) and (q3 - q1)[-1] > (q3 - q1)[0] and q3[-1] - q3[0] > q2[-1] - q2[0]):
        sys.exit(f"quartiles {q1, q2, q3}: median differs from the guard or the upper quartile does not rise most")
    axq = S.fs.ax_mm(fig, 89.0, y0, 21.0, th)
    axq.fill_between(tes, q1, q3, color="#b5cfe6", alpha=0.75, lw=0, zorder=1)
    axq.plot(tes, q2, color=S.NAVY, lw=1.4, zorder=3)
    axq.plot(tes, q2, "o", ms=4.2, mfc=S.NAVY, mec="white", mew=0.7, zorder=4)
    axq.text(tes[0] + 2.0, q2[0] - 0.014, "median", ha="left", va="top", fontsize=7.0, color=S.NAVY,
             fontweight="semibold", path_effects=S.HALO, zorder=6)
    axq.text(tes[0] + 2.0, (q2[0] + q3[0]) / 2 + 0.022, "middle half", ha="left", va="center", fontsize=7.0, color="#3f74ae",
             fontweight="semibold", path_effects=S.HALO, zorder=6)
    axq.set_xlim(50, 140); axq.set_ylim(0.35, 0.75)
    axq.set_xticks([60, 90, 120])
    axq.set_yticks([0.4, 0.5, 0.6, 0.7])
    for s_ in ("top", "right"):
        axq.spines[s_].set_visible(False)
    axq.set_xlabel("TE (ms)", labelpad=2)
    fig.text((89.0 + 10.5) / W, (y0 + th + 1.5) / H, "All brain voxels", ha="center", va="bottom", fontsize=7.5,
             fontweight="semibold", color=S.INK)
    S.header(fig, 5.0, H - 4.5, "a", "One brain, longer echo time: apparent NDI rises")
    # ------------------------------------------------------------------ (b) the patient - control gap across sites
    TE_B, TE_A = V["TE_B"], V["TE_A"]
    groups = V["groups"]
    cg, rg, fg = (groups[k] for k in ("Controls", "Relaxation only", "Fraction only"))
    L = M.logit_closed
    axb = S.fs.ax_mm(fig, 130.0, 13.0, 37.0, 48.0)
    te = np.linspace(0, 120, 241)
    rel = L(te, *rg) - L(te, *cg)
    fra = L(te, *fg) - L(te, *cg)
    for t, name, id_ in ((TE_B, "Site B", "N-100"), (TE_A, "Site A", "N-101")):
        axb.axvspan(t - 3.0, t + 3.0, color="#eef1f5", lw=0, zorder=0)
        tx = M.row(id_)["원고 표기"].replace(" ms", "")
        axb.text(t, 0.205, f"{name}\nTE {tx}", ha="center", va="bottom", fontsize=7.0, color=S.INK2, linespacing=1.1,
                 clip_on=False)
    axb.axhline(0.0, color=S.RULE, lw=0.6, zorder=1)
    axb.plot(te, rel, color=S.NAVY, lw=1.5, zorder=3)
    axb.plot(te, fra, color=S.RUST, lw=1.5, zorder=3)
    for t in (TE_B, TE_A):
        for y, col in ((L(t, *rg) - L(t, *cg), S.NAVY), (L(t, *fg) - L(t, *cg), S.RUST)):
            axb.plot(t, y, "o", ms=4.2, mfc=col, mec="white", mew=0.7, zorder=5)
    yB, yA = V["lgB"], V["lgA"]
    axb.plot([TE_B, TE_A + 9.0], [yB, yB], color=S.NAVY, lw=0.6, ls=(0, (1.5, 1.5)), zorder=2)
    axb.add_patch(FancyArrowPatch((TE_A + 7.5, yB), (TE_A + 7.5, yA), arrowstyle="-|>", mutation_scale=6, lw=0.9,
                                  color=S.NAVY, shrinkA=0, shrinkB=0, zorder=4))
    ch = M.row("N-106")["원고 표기"]
    axb.text(TE_A + 10.0, (yA + yB) / 2, ch, ha="left", va="center", fontsize=7.5, color=S.NAVY, fontweight="semibold",
             path_effects=S.HALO, zorder=7)
    axb.plot(0, 0, "o", ms=4.6, mfc="white", mec=S.NAVY, mew=0.9, zorder=6, clip_on=False)
    axb.annotate("no gap at TE 0:\nsame tissue", xy=(1.8, 0.012), xytext=(8.0, 0.11), ha="left", va="center", fontsize=7.0,
                 color=S.NAVY, linespacing=1.05, arrowprops=dict(arrowstyle="-", lw=0.5, color=S.NAVY, shrinkA=1, shrinkB=2))
    axb.text(122.0, rel[-1], "Longer extra-\nneurite T2", ha="left", va="center", fontsize=7.0, color=S.NAVY,
             fontweight="semibold", linespacing=1.05, clip_on=False)
    axb.text(122.0, fra[-1], "Fewer\nneurites", ha="left", va="center", fontsize=7.0, color=S.RUST, fontweight="semibold",
             linespacing=1.05, clip_on=False)
    axb.set_xlim(0, 120); axb.set_ylim(-0.66, 0.2)
    axb.set_xticks([0, 30, 60, 90, 120])
    axb.set_yticks([-0.6, -0.4, -0.2, 0.0]); axb.set_yticklabels(["−0.6", "−0.4", "−0.2", "0"])
    axb.set_xlabel("Echo time TE (ms)", labelpad=2)
    axb.set_ylabel("Patient − control NDI (logit)", labelpad=2)
    for s in ("top", "right"):
        axb.spines[s].set_visible(False)
    # where the two lines cross, one TE gives the same gap for both causes (computed from the model, not typed)
    dd = rel - fra
    i = int(np.where(np.sign(dd[:-1]) != np.sign(dd[1:]))[0][0])
    tx_ = te[i] - dd[i] * (te[i + 1] - te[i]) / (dd[i + 1] - dd[i])
    ty_ = float(np.interp(tx_, te, fra))
    if not (TE_B - 40 < tx_ < TE_B):
        sys.exit(f"crossing at TE {tx_:.1f} ms is not below site B")
    axb.plot(tx_, ty_, "o", ms=5.0, mfc="white", mec=S.INK, mew=0.9, zorder=6)
    axb.annotate("same gap,\neither cause", xy=(tx_ - 1.0, ty_ - 0.012), xytext=(4.0, -0.47), ha="left", va="center",
                 fontsize=7.0, color=S.INK, fontweight="semibold", linespacing=1.05, path_effects=S.HALO, zorder=7,
                 arrowprops=dict(arrowstyle="-", lw=0.5, color=S.INK, shrinkA=1, shrinkB=2))
    S.header(fig, 117.0, H - 4.5, "b", "At one TE, longer T2 looks like neurite loss")
    allowed = [62, 92, 132, 70, 100, 0] + S.numbers(ch)
    plt.rcParams["savefig.dpi"] = 600   # v27: PDF map tiles at 600 dpi, nearest neighbour (journal: images at least 300 dpi)
    S.finish(fig, "F1_v27", HERE, allowed)
    (HERE / "fig1_v27_values.json").write_text(json.dumps(dict(
        f1_maps_pdf=str(F1PDF.relative_to(DRAFTS)), f1_maps_sha256=sha, window_ndi=[lo, hi], grey_step=(hi - lo) / 256,
        te_ms=tes, brain_median_ndi={k: round(v, 4) for k, v in zip(ORDER, med)},
        brain_quartiles_ndi={k: [round(float(x), 4) for x in q[k]] for k in ORDER},
        model=dict(gap_site_B=V["lgB"], gap_site_A=V["lgA"], change=V["inter"], fraction_gap=V["gaps"][0], crossing_te_ms=float(tx_)),
        note="display only; values recovered from the drawn 8-bit tiles of Fig. S1; no statistic, no test"), indent=1),
        encoding="utf-8")
    print("wrote F1_v27.pdf/.png; brain medians", [round(v, 4) for v in med], "; crossing at TE", round(float(tx_), 1), "ms")


if __name__ == "__main__":
    main()
