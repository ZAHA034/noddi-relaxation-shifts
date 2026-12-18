"""Shared look of the v22 figures (the field form of Fig. 3): Inter, one ink scale, navy = relaxation, rust = fewer neurites / less
tissue, halo labels, a text-overlap audit and a number guard for figure texts. Imported by fig1_v22.py, fig2_v22.py, fig4_v22.py.
figstyle (dmri_cov figures/src, read-only import, no bytecode written) keeps the width, size and line-width audit.
"""
import sys
sys.dont_write_bytecode = True
import importlib.util, itertools, math, re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import patheffects as pe
from matplotlib import font_manager
from matplotlib.text import Text

SRC = "<repo>/decomp/manuscript/figures/src"


def _load(name):
    sp = importlib.util.spec_from_file_location(name, f"{SRC}/{name}.py")
    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); sys.modules[name] = m
    return m


fs = _load("figstyle")
font_manager.findfont("Inter", fallback_to_default=False)
INK, INK2, MUTED, RULE = "#151a21", "#4a4f57", "#7d828a", "#c9ccd1"
NAVY, RUST, GOLD = "#1d3f6e", "#9a3b1b", "#c98a1c"
BLUES = ["#f3f7fb", "#e2ecf6", "#cddfef", "#b5cfe6", "#98bbdb", "#79a5cf", "#5b8dc1", "#3f74ae"]
AMBERS = ["#fbecd2", "#f6dcac", "#efc887", "#e6b265", "#dc9b48", "#cf8432"]
SNR = ["#9fc0e0", "#5b8dc1", "#2c5d97", "#0f2a4f"]          # ordinal: one hue, light (low SNR) -> dark (high SNR)
HALO = [pe.withStroke(linewidth=2.4, foreground="white")]
HALO_DARK = [pe.withStroke(linewidth=2.0, foreground="black")]


def use():
    plt.rcParams.update({"font.family": "Inter", "font.size": 7.0, "axes.labelsize": 7.5, "xtick.labelsize": 7.0,
                         "ytick.labelsize": 7.0, "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
                         "xtick.major.size": 2.5, "ytick.major.size": 2.5, "axes.edgecolor": "#6b6b6b",
                         "xtick.color": "#4a4a4a", "ytick.color": "#4a4a4a", "axes.labelcolor": INK,
                         "mathtext.fontset": "custom", "mathtext.rm": "Inter", "mathtext.it": "Inter:italic",
                         "mathtext.bf": "Inter:bold", "pdf.fonttype": 42, "axes.unicode_minus": True})


def header(fig, x_mm, y_mm, letter, text, w=None):
    """Panel letter and a one-line takeaway in ink, at figure millimetres (baseline)."""
    W, H = fig.get_size_inches() * 25.4
    t1 = fig.text(x_mm / W, y_mm / H, f"({letter})", fontsize=8.5, fontweight="bold", color=INK, va="baseline")
    t2 = fig.text((x_mm + 5.2) / W, y_mm / H, text, fontsize=8.0, fontweight="semibold", color=INK, va="baseline")
    return t1, t2


def overlap_audit(fig, name, allow=()):
    """Texts (tick labels included) whose boxes overlap; pairs named in allow (substring pairs) are skipped."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    boxes = []
    for t in fig.findobj(Text):
        s = t.get_text()
        if not s.strip() or not t.get_visible():
            continue
        try:
            bb = Text.get_window_extent(t, r)
        except Exception:                                            # noqa: BLE001
            continue
        if bb.width < 0.5 or bb.height < 0.5:
            continue
        boxes.append((s, bb))
    bad = []
    for (a, ba), (b, bb) in itertools.combinations(boxes, 2):
        if ba.x0 < bb.x1 - 0.5 and bb.x0 < ba.x1 - 0.5 and ba.y0 < bb.y1 - 0.5 and bb.y0 < ba.y1 - 0.5:
            if any((p in a and q in b) or (p in b and q in a) for p, q in allow):
                continue
            if a == b:
                continue
            bad.append((a, b))
    if bad:
        print(f"OVERLAP {name}: {bad}")
    return bad


NUM = re.compile(r"(?<![\w.])[−-]?\d+(?:\.\d+)?")


def numbers(s):
    return [float(x.replace("−", "-")) for x in NUM.findall(s.replace(" ", " "))]


def number_guard(fig, allowed, name, skip=()):
    """Every number in a non-tick figure text is in allowed (ledger texts, data names); tick labels are display settings."""
    ticks = set()
    for a in fig.axes:
        for axis in (a.xaxis, a.yaxis):
            for tk in axis.get_major_ticks() + axis.get_minor_ticks():
                ticks.update({id(tk.label1), id(tk.label2)})
    bad = []
    for t in fig.findobj(Text):
        s = t.get_text()
        if not s.strip() or id(t) in ticks or any(k in s for k in skip):
            continue
        for v in numbers(s):
            if not any(math.isclose(abs(v), abs(a), rel_tol=1e-12, abs_tol=1e-12) for a in allowed):
                bad.append((s, v))
    if bad:
        print(f"NUMBERS {name}: {bad}")
    return bad


def finish(fig, name, out_dir, allowed, skip=(), allow_overlap=()):
    probs = fs.audit(fig, name)
    probs += overlap_audit(fig, name, allow_overlap)
    probs += number_guard(fig, allowed, name, skip)
    if probs and not __import__("os").environ.get("FIG_DRAFT"):
        sys.exit(f"{name}: audit failed")
    fig.savefig(out_dir / f"{name}.pdf", metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(out_dir / f"{name}.png", dpi=300)
