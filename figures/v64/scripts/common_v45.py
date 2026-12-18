"""Shared parts of the v45 figures: house style of v41 (read-only import, outputs redirected here), the public brain maps already
printed in Fig. S1, and the tissue drawings.

Brain maps: NDI, FISO, ODI of one participant of the public multi-TE series of Wongkornchaovalit et al. (2025, CC BY), template slice
MNI z = +20 mm, TE 62, 92, 132 ms. No new data read: the tiles are the images embedded in Fig. S1 (F1_maps.pdf), mapped back from
gray level to index through the printed window, as fig1_v27.py did. The outer rim of the brain (RIM voxels) is not shown.
"""
import sys
sys.dont_write_bytecode = True
import hashlib, importlib.util, pathlib, re, subprocess, tempfile
import numpy as np
from PIL import Image
from matplotlib.patches import Circle

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE.parent
R = OUT.parent
sp = importlib.util.spec_from_file_location("house_style_v41", R / "figures_v41/scripts/house_style_v41.py")
S = importlib.util.module_from_spec(sp); sp.loader.exec_module(S)
S.OUT = OUT
S.use()
import matplotlib as _m; _m.rcParams["savefig.dpi"] = 500          # image resolution inside the PDFs (default 100)
import matplotlib.pyplot as plt  # noqa: E402

DRAFTS = R.parent.parent
F1PDF = DRAFTS / "manuscript_tex_2026-10-31/figures/F1_maps.pdf"
F1VAL = DRAFTS / "x15/v12/out/F1_values_v13d.md"
NX, NY, PX, PY = 145, 178, 756, 928
FIRST = {"NDI": 13, "FISO": 17, "ODI": 21}
TES = (62, 92, 132)
RIM = 5


def logit(p): return np.log(p / (1 - p))
def expit(x): return 1 / (1 + np.exp(-x))


def maps():
    """{(index, TE): float array NY x NX}, brain mask (rim removed)."""
    txt = F1VAL.read_text(encoding="utf-8")
    win = {k: tuple(float(x) for x in re.search(rf"\| {k} \| ([0-9.]+) \| ([0-9.]+) \| 3 \|", txt).groups()) for k in FIRST}
    out = {}
    with tempfile.TemporaryDirectory(prefix="f1x_") as d:
        subprocess.run(["mutool", "extract", str(F1PDF)], cwd=d, check=True, capture_output=True)
        ix = np.floor((np.arange(NX) + 0.5) * PX / NX).astype(int)
        iy = np.floor((np.arange(NY) + 0.5) * PY / NY).astype(int)
        for k, n0 in FIRST.items():
            for j, te in enumerate(TES):
                a = np.asarray(Image.open(pathlib.Path(d) / f"image-{n0 + j:04d}.png").convert("RGB"))
                if a.shape[:2] != (PY, PX) or not (a[..., 0] == a[..., 2]).all():
                    sys.exit(f"{k} TE{te}: unexpected tile")
                g = a[..., 0][np.ix_(iy, ix)].astype(float)
                lo, hi = win[k]
                out[(k, te)] = (g, lo + (g + 0.5) / 256.0 * (hi - lo))
    g = out[("NDI", 62)][0] + out[("ODI", 62)][0] + out[("FISO", 62)][0]
    bg = np.zeros_like(g, bool); bg[0] = bg[-1] = True; bg[:, 0] = bg[:, -1] = True; bg &= g == 0
    while True:                                                   # background = zero voxels connected to the tile border
        n = bg.copy()
        n[1:] |= bg[:-1]; n[:-1] |= bg[1:]; n[:, 1:] |= bg[:, :-1]; n[:, :-1] |= bg[:, 1:]
        n &= g == 0
        if (n == bg).all():
            break
        bg = n
    m = ~bg
    yy, xx = np.mgrid[-RIM:RIM + 1, -RIM:RIM + 1]; disk = np.argwhere(yy**2 + xx**2 <= RIM**2 + 1) - RIM
    e = m.copy()
    for dy, dx in disk:
        e &= np.roll(np.roll(m, dy, 0), dx, 1)
    return {k: v[1] for k, v in out.items()}, e


def blur(a, s):
    r = int(3 * s) + 1; k = np.exp(-0.5 * (np.arange(-r, r + 1) / s) ** 2); k /= k.sum()
    a = np.apply_along_axis(lambda v: np.convolve(np.pad(v, r, mode="edge"), k, "valid"), 0, a)
    return np.apply_along_axis(lambda v: np.convolve(np.pad(v, r, mode="edge"), k, "valid"), 1, a)


def blob(cx, cy, r, seed=1, wob=0.16, soft=0.9, stretch=(1.0, 1.0), rot=0.0):
    """Drawn lesion: weight 0..1 on the voxel grid, an irregular closed outline softened over about one voxel."""
    rg = np.random.default_rng(seed)
    yy, xx = np.mgrid[0:NY, 0:NX].astype(float)
    c, s = np.cos(rot), np.sin(rot)
    u = ((xx - cx) * c + (yy - cy) * s) / stretch[0]; v = (-(xx - cx) * s + (yy - cy) * c) / stretch[1]
    th = np.arctan2(v, u); rr = np.hypot(u, v)
    edge = r * (1 + sum(wob / k * np.cos(k * th + rg.uniform(0, 2 * np.pi)) for k in (2, 3, 4, 5)))
    return blur((rr < edge).astype(float), soft)


def up(a, f=6, how=Image.BICUBIC):
    return np.asarray(Image.fromarray(a.astype(np.float32), mode="F").resize((a.shape[1] * f, a.shape[0] * f), how))


def rgba(a, mask, lo, hi, f=8, cmap="gray"):
    """Display image: bicubic upsampling, window lo..hi, transparent outside the mask with a smooth edge."""
    fill = np.where(mask, a, np.nan)
    med = np.nanmedian(fill); z = np.where(np.isfinite(fill), fill, med)
    im = plt.get_cmap(cmap)(np.clip((up(z, f) - lo) / (hi - lo), 0, 1))
    al = up(blur(mask.astype(float), 2.0), f)
    im[..., 3] = np.clip((al - 0.45) / 0.10, 0, 1)
    return im


# ------------------------------------------------------------------------------------------------ tissue lens
_PACK = {}


def pack(seed=4, frac=0.46, n_try=40000):
    """Non-overlapping circles in the unit disk with total area `frac` of the disk (drawing only)."""
    if (seed, frac) in _PACK:
        return _PACK[(seed, frac)]
    rg = np.random.default_rng(seed)
    r_all = np.clip(rg.lognormal(np.log(0.088), 0.38, 2000), 0.045, 0.19)
    radii = []; area = 0.0
    for r in r_all:
        if area >= frac * 1.04:
            break
        radii.append(r); area += r * r
    C = []
    for r in sorted(radii, reverse=True):
        for _ in range(n_try):
            x, y = rg.uniform(-1, 1, 2)
            if np.hypot(x, y) < 0.965 - r and all((x - a) ** 2 + (y - b) ** 2 > (r + c + 0.014) ** 2 for a, b, c in C):
                C.append((x, y, r)); break
        else:
            sys.exit("packing failed")
    _PACK[(seed, frac)] = C
    return C


def lens(ax, kind, frac=0.46, frac_loss=None, seed=4):
    """Cross-section through a bundle: kind = healthy | loss | relax. Fractions are areas of the drawing."""
    ax.set_xlim(-1.06, 1.06); ax.set_ylim(-1.06, 1.06); ax.set_aspect("equal"); ax.axis("off")
    C = pack(seed, frac)
    n = 600; yy, xx = np.mgrid[-1:1:n * 1j, -1:1:n * 1j]; rr = np.hypot(xx, yy)
    c0, c1 = {"healthy": ("#e9edf0", "#f7f8fa"), "loss": ("#e6e9ec", "#f6f7f8"), "relax": ("#57aee2", "#c4e6fa")}[kind]
    c0, c1 = (np.array([int(h[i:i + 2], 16) / 255 for i in (1, 3, 5)]) for h in (c0, c1))
    w = np.clip(1 - rr ** 2, 0, 1)[..., None]
    im = np.ones((n, n, 4)); im[..., :3] = c0 * (1 - w) + c1 * w; im[..., 3] = np.clip((1 - rr) * n / 4, 0, 1)
    ax.imshow(im, extent=(-1, 1, -1, 1), origin="lower", interpolation="bilinear", zorder=1)
    clip = Circle((0, 0), 1.0, transform=ax.transData)
    keep = set(range(len(C)))
    if kind == "loss":
        rg = np.random.default_rng(3); order = rg.permutation(len(C)); a = sum(c[2] ** 2 for c in C)
        for i in order:
            if a <= frac_loss:
                break
            a -= C[i][2] ** 2; keep.discard(int(i))
    for i, (x, y, r) in enumerate(C):
        if i in keep:
            for q, col in ((1.0, "#22303c"), (0.74, "#7d8c99"), (0.60, "#93a1ad")):
                p = Circle((x, y), r * q, fc=col, ec="none", zorder=3); ax.add_patch(p); p.set_clip_path(clip)
            p = Circle((x - 0.2 * r, y + 0.22 * r), r * 0.20, fc="#c3ccd4", ec="none", zorder=4); ax.add_patch(p); p.set_clip_path(clip)
        else:
            p = Circle((x, y), r * 0.95, fc="none", ec=S.LOSS, lw=0.7, ls=(0, (2, 1.4)), zorder=3); ax.add_patch(p); p.set_clip_path(clip)
    ring = {"healthy": "#6b6b6b", "loss": S.LOSS, "relax": S.RELAX}[kind]
    ax.add_patch(Circle((0, 0), 1.0, fc="none", ec=ring, lw=1.8, zorder=6))


def tangents(p0, r0, p1, r1):
    """Outer tangent points of two circles (mm): ((a0, a1), (b0, b1))."""
    (x0, y0), (x1, y1) = p0, p1
    d = np.hypot(x1 - x0, y1 - y0); th = np.arctan2(y1 - y0, x1 - x0); be = np.arccos((r0 - r1) / d)
    return [((x0 + r0 * np.cos(th + s * be), y0 + r0 * np.sin(th + s * be)), (x1 + r1 * np.cos(th + s * be), y1 + r1 * np.sin(th + s * be))) for s in (1, -1)]
