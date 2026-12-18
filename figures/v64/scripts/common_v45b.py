"""v45b: common_v45 (brain maps, drawn spots) plus flat tissue drawings and the location drawings of Fig. 3."""
import importlib.util, pathlib, sys
sys.dont_write_bytecode = True
_H = pathlib.Path(__file__).resolve().parent
_s = importlib.util.spec_from_file_location("common_v45", _H / "common_v45.py"); C = importlib.util.module_from_spec(_s); _s.loader.exec_module(C)
S, np = C.S, C.np
from matplotlib.patches import Circle  # noqa: E402

NEUR, BG, BLUE_BG = "#5d6b78", "#f1f3f5", "#b5daf1"


def tissue(ax, kind, frac=0.46, frac_loss=None, seed=4):
    """Flat cross-section drawing. Filled disks: neurites (area = fraction); dashed: lost; blue ground: longer extra-neurite T2."""
    ax.set_xlim(-1.05, 1.05); ax.set_ylim(-1.05, 1.05); ax.set_aspect("equal"); ax.axis("off")
    P = C.pack(seed, frac); keep = set(range(len(P)))
    if kind == "loss":
        a = sum(c[2] ** 2 for c in P)
        for i in np.random.default_rng(3).permutation(len(P)):
            if a <= frac_loss:
                break
            a -= P[i][2] ** 2; keep.discard(int(i))
    ring = {"healthy": S.MUTED, "loss": S.LOSS, "relax": S.RELAX}[kind]
    ax.add_patch(Circle((0, 0), 1.0, fc=BLUE_BG if kind == "relax" else BG, ec=ring, lw=1.4, zorder=1))
    for i, (x, y, r) in enumerate(P):
        ax.add_patch(Circle((x, y), r, fc=NEUR, ec="none", zorder=3) if i in keep else
                     Circle((x, y), r * 0.94, fc="none", ec=S.LOSS, lw=0.7, ls=(0, (2, 1.3)), zorder=3))
    return sum(P[i][2] ** 2 for i in keep)


# ------------------------------------------------------------------------------------------------ location drawings (Fig. 3)
PV_MM, RIM_MM, MID = 10.0, 3.0, 72.0           # analysis plan: periventricular = within 10 mm of the lateral ventricles; 3 mm rim around lesions


def edt(t):
    """Distance (voxels of 1 mm) to the nearest True voxel."""
    p = np.argwhere(t); yy, xx = np.mgrid[0:t.shape[0], 0:t.shape[1]]
    out = np.full(t.shape, np.inf)
    for i in range(0, len(p), 400):
        q = p[i:i + 400]; out = np.minimum(out, np.sqrt(((yy[..., None] - q[:, 0]) ** 2 + (xx[..., None] - q[:, 1]) ** 2).min(-1)))
    return out


def mirror(z):
    """Mean of a map and its mirror image about the midline column MID."""
    out = np.zeros_like(z); xs = np.arange(C.NX); m = (2 * MID - xs).astype(int); ok = (m >= 0) & (m < C.NX)
    out[:, ok] = 0.5 * (z[:, xs[ok]] + z[:, m[ok]])
    return out


def anatomy():
    """Symmetric, smoothed outlines taken from the public maps of Fig. S1: brain, lateral ventricles, white matter
    (a drawing, not a segmentation of any person)."""
    M, mask = C.maps(); n, f, o = (M[(k, 62)] for k in ("NDI", "FISO", "ODI"))
    yy, xx = np.mgrid[0:C.NY, 0:C.NX]
    brain = C.blur(mirror(mask.astype(float)), 2.0) > 0.5
    v = C.blur(mirror(f), 1.0) > 0.42
    vent = v & (np.abs(xx - MID) < 33) & (yy > 56) & (yy < 124) & ~((np.abs(xx - MID) < 9) & (yy > 92))
    score = C.blur(mirror((n - 0.50) / 0.10 + (0.34 - o) / 0.14) * 1.0, 2.0)          # high NDI, low ODI
    wm = (score > 0.0) & brain & ~vent & (edt(~brain) > 9)
    wm = C.blur(wm.astype(float), 1.8) > 0.5
    wm &= ~vent; seen = np.zeros_like(wm); lab = wm.copy()                               # keep the one connected piece (both sides)
    seed = np.zeros_like(wm); seed[112, 44] = seed[112, int(2 * MID - 44)] = True; seed &= wm; assert seed.any()
    while True:
        g = seed.copy(); g[1:] |= seed[:-1]; g[:-1] |= seed[1:]; g[:, 1:] |= seed[:, :-1]; g[:, :-1] |= seed[:, 1:]; g &= lab
        if (g == seed).all():
            break
        seed = g
    return brain, vent, seed, edt(vent)
