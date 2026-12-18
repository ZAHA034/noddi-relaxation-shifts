"""House style for the v41 figures (main Figs. 1-4, the supplementary nomogram and Fig. S2).

One module, imported by every fig*_v41.py script next to it. It fixes:
  * widths: NeuroImage single column 90 mm, 1.5 column 140 mm, double column 190 mm; height <= 240 mm;
  * type: Liberation Sans (metric clone of Arial, TrueType, embedded as Type 42); every text >= 7 pt at final print size
    (MIN_PT / scale when the build scales the figure, e.g. the supplement places 190-mm figures at its text width);
  * one colour meaning across figures (validated with the dataviz palette validator, light mode, all pairs; see FIG_STYLE_v41.md):
        RELAX  blue        relaxation explanation (longer T2, relaxation-only end, required relaxation, TE/relaxation methods)
        LOSS   vermillion  neurite loss / a fraction (tissue) change, and a deficit that reads as one
        LIT    neutral     values reported in the literature (bands, ranges)
        REPL   bluish green the registered replication sample (Fig. 3 only)
        SKY    light blue  longitudinal relaxation (TR, tissue T1) where it must differ from T2 relaxation (Fig. S2 only)
    ink and grays for everything else (original samples, axes, text);
  * line widths 0.25-1.5 pt; panel letters (a), (b) ... bold 9 pt with an 8-pt header in ink;
  * audits run before saving (text size, text inside the figure, text overlap, line widths, numbers printed in texts);
  * output: vector PDF (fonts embedded, no time stamps, so the hash is stable), PNG at 300 dpi, and a print-size proof at
    80 dpi in print80/ for visual checks.
Ledger values are read by ID (read-only) from the same files the manuscript build uses.
"""
import sys

sys.dont_write_bytecode = True
import csv  # noqa: E402
import itertools  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import os  # noqa: E402
import pathlib  # noqa: E402
import re  # noqa: E402

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib import patheffects as pe  # noqa: E402
from matplotlib.text import Text  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE.parent                                   # rev_v19/figures_v41
R = OUT.parent                                      # rev_v19
X15 = R.parent
LEDGERS = [X15 / "ledger/numbers.csv", X15 / "ledger/additions.csv", X15 / "rev_v17s/ms/ledger_additions_v17s.csv",
           X15 / "rev_v18/ms/ledger_additions_v18.csv"] + sorted((R / "ms").glob("ledger_additions_v*.csv"))

# ----------------------------------------------------------------------------------------------- sizes
MM = 1 / 25.4
WIDTHS_MM = (90.0, 140.0, 190.0)
MAX_H_MM = 240.0
MIN_PT = 7.0                 # smallest text at final print size
PT_TEXT = 7.0                # ticks, annotations, keys
PT_LABEL = 7.5               # axis labels
PT_HEAD = 8.0                # panel header (one line, what the panel shows)
PT_LETTER = 9.0              # panel letter
LW_AXIS, LW_REF, LW_DATA, LW_BOLD = 0.5, 0.6, 1.0, 1.4
LW_MIN, LW_MAX = 0.25, 1.5

# ----------------------------------------------------------------------------------------------- colour (meaning, not series)
INK, INK2, MUTED = "#1a1a1a", "#4d4d4d", "#6b6b6b"            # text: 17.4, 8.5, 5.3 : 1 on white
RULE, GRID, PAPER = "#c4c4c4", "#ececec", "#ffffff"
RELAX, RELAX_T = "#0072B2", "#00598b"                         # mark / text (text 7.5 : 1)
LOSS, LOSS_T = "#D55E00", "#a34700"                           # mark / text (text 6.1 : 1)
REPL, REPL_T = "#009E73", "#007a59"                           # mark / text (text 5.3 : 1)
SKY = "#56B4E9"                                               # mark only (labels in ink)
LIT_FILL, LIT_FILL2, LIT_LINE = "#e4e4e4", "#c9c9c9", "#8a8a8a"   # reported values: one range / two ranges overlap / bar
EXTRA_FILL = "#e9e9e9"                                        # the extra-neurite share in Fig. 1a
# sequential: one hue (the relaxation blue) light -> dark; used for "how much relaxation is needed"
BLUES = ["#f2f7fb", "#d9e8f3", "#b9d4ea", "#8fbbdc", "#5f9dcb", "#2f7db8"]
SNR_RAMP = {10: "#8fbbdc", 20: "#3f86bd", 40: "#0b3f66"}      # ordinal (low SNR light, high SNR dark)

FONT = "Liberation Sans"          # DejaVu Sans is the fallback for the one glyph Liberation Sans lacks (U+207B in s⁻¹)
font_manager.findfont(font_manager.FontProperties(family=FONT), fallback_to_default=False)


def halo(w=2.2, c=PAPER):
    return [pe.withStroke(linewidth=w, foreground=c)]


def use():
    plt.rcParams.update({
        "font.family": [FONT, "DejaVu Sans"], "font.size": PT_TEXT, "axes.labelsize": PT_LABEL, "axes.titlesize": PT_TEXT,
        "xtick.labelsize": PT_TEXT, "ytick.labelsize": PT_TEXT, "legend.fontsize": PT_TEXT,
        "axes.linewidth": LW_AXIS, "axes.edgecolor": "#5a5a5a", "axes.labelcolor": INK,
        "xtick.color": INK2, "ytick.color": INK2, "xtick.major.width": LW_AXIS, "ytick.major.width": LW_AXIS,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.minor.size": 0, "ytick.minor.size": 0,
        "xtick.major.pad": 2, "ytick.major.pad": 2, "axes.labelpad": 2.5,
        "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
        "lines.linewidth": LW_DATA, "lines.solid_capstyle": "butt", "patch.linewidth": 0.5,
        "mathtext.default": "regular", "mathtext.fontset": "custom", "mathtext.rm": FONT, "mathtext.it": FONT + ":italic",
        "mathtext.bf": FONT + ":bold", "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "axes.unicode_minus": True, "figure.facecolor": PAPER, "savefig.facecolor": PAPER,
    })


# ----------------------------------------------------------------------------------------------- ledger (read-only)
_LG = {}


def _load_ledger():
    for f in LEDGERS:
        if not f.exists():
            continue
        for r in csv.DictReader(f.open(encoding="utf-8")):
            i = r.get("ID")
            raw = r.get("원 값") or r.get("raw value")
            shown = r.get("원고 표기") or r.get("value as shown")
            if i and raw not in (None, "") and i not in _LG:
                _LG[i] = (raw, shown, f.name)


def ledger(id_):
    """Raw value (float) of a ledger row; the first ledger file that has the row wins (as in the build)."""
    if not _LG:
        _load_ledger()
    if id_ not in _LG:
        sys.exit(f"{id_} is not in the ledger")
    return float(_LG[id_][0].split("|")[0].replace("−", "-").replace(",", ""))


def shown(id_):
    """Manuscript text of a ledger row (minus sign U+2212, units stripped)."""
    if not _LG:
        _load_ledger()
    s = _LG[id_][1]
    return re.sub(r"\s*(ms|%|s⁻¹)$", "", s.strip())


def fmt(v, k, half_up=True):
    """k decimals, U+2212 minus. half_up: decimal half away from zero on the printed repr (the ledger's usual rule);
    otherwise Python's correctly rounded binary value (some ledger rows were rounded that way)."""
    from decimal import Decimal, ROUND_HALF_UP
    if half_up:
        q = Decimal(repr(float(abs(v)))).quantize(Decimal(1).scaleb(-k), rounding=ROUND_HALF_UP)
        s = f"{q:.{k}f}"
    else:
        s = f"{abs(v):.{k}f}"
    return ("−" + s) if v < 0 and float(s) != 0 else s


def check(id_, v, k, tol=1e-9):
    """A plotted or printed value equals its ledger row (raw within tol) and prints as the row's text (either rounding)."""
    raw = ledger(id_)
    if abs(raw - v) > tol:
        sys.exit(f"{id_}: value {v!r} differs from the ledger raw value {raw!r}")
    if k is not None and shown(id_) not in (fmt(v, k), fmt(v, k, half_up=False)):
        sys.exit(f"{id_}: prints {fmt(v, k)}, ledger text {shown(id_)}")
    return v


# ----------------------------------------------------------------------------------------------- layout
def new_fig(w_mm, h_mm):
    assert any(abs(w_mm - w) < 1e-6 for w in WIDTHS_MM), f"width {w_mm} mm is not 90/140/190"
    assert h_mm <= MAX_H_MM
    return plt.figure(figsize=(w_mm * MM, h_mm * MM))


def ax_mm(fig, x, y, w, h, **kw):
    W, H = fig.get_size_inches() / MM
    return fig.add_axes([x / W, y / H, w / W, h / H], **kw)


def canvas(fig):
    """Figure-wide axes in millimetres (for keys, brackets, connectors)."""
    W, H = fig.get_size_inches() / MM
    c = fig.add_axes([0, 0, 1, 1], zorder=-1)
    c.set_xlim(0, W); c.set_ylim(0, H); c.axis("off")
    return c


def header(fig, x_mm, y_mm, letter, text="", scale=1.0):
    """Panel letter (bold) and a one-line header in ink, baseline at (x_mm, y_mm)."""
    W, H = fig.get_size_inches() / MM
    t1 = fig.text(x_mm / W, y_mm / H, f"({letter})", fontsize=PT_LETTER * scale, fontweight="bold", color=INK,
                  va="baseline")
    out = [t1]
    if text:
        out.append(fig.text((x_mm + 5.6 * scale) / W, y_mm / H, text, fontsize=PT_HEAD * scale, color=INK, va="baseline"))
    return out


def despine(ax, left=True):
    for s in ("top", "right") + (() if left else ("left",)):
        ax.spines[s].set_visible(False)


def minus(s):
    return s.replace("-", "−")


# ----------------------------------------------------------------------------------------------- audits
NUM = re.compile(r"(?<![\w.])[−-]?\d+(?:\.\d+)?")


def _tick_ids(fig):
    ids = set()
    for a in fig.axes:
        for axis in (a.xaxis, a.yaxis):
            for tk in axis.get_major_ticks() + axis.get_minor_ticks():
                ids.update({id(tk.label1), id(tk.label2)})
    return ids


def audit(fig, name, allowed_numbers, skip_numbers=(), allow_overlap=(), scale=1.0):
    """Stops (no file written) on: text below MIN_PT at print size, text outside the figure, overlapping texts,
    line widths outside 0.25-1.5 pt, a number in a non-tick text that is not in allowed_numbers."""
    probs = []
    W, H = fig.get_size_inches() / MM
    if not any(abs(W - w) < 0.05 for w in WIDTHS_MM):
        probs.append(f"width {W:.1f} mm")
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    fb = fig.bbox
    ticks = _tick_ids(fig)
    boxes = []
    for t in fig.findobj(Text):
        s = t.get_text()
        if not s.strip() or not t.get_visible():
            continue
        try:
            bb = Text.get_window_extent(t, r)
        except Exception:                                                     # noqa: BLE001
            continue
        if bb.width < 0.5 or bb.height < 0.5:
            continue
        if t.get_fontsize() * scale < MIN_PT - 1e-6:
            probs.append(f"text {s!r} at {t.get_fontsize() * scale:.2f} pt (print)")
        if bb.x0 < fb.x0 - 0.5 or bb.y0 < fb.y0 - 0.5 or bb.x1 > fb.x1 + 0.5 or bb.y1 > fb.y1 + 0.5:
            probs.append(f"text {s!r} outside the figure")
        boxes.append((s, bb))
        if id(t) not in ticks and not any(k in s for k in skip_numbers):
            for v in NUM.findall(s.replace(" ", " ")):
                x = float(v.replace("−", "-"))
                if not any(math.isclose(abs(x), abs(a), rel_tol=1e-12, abs_tol=1e-12) for a in allowed_numbers):
                    probs.append(f"number {v} in {s!r} not in the allowed list")
    for (a, ba), (b, bb) in itertools.combinations(boxes, 2):
        if ba.x0 < bb.x1 - 0.5 and bb.x0 < ba.x1 - 0.5 and ba.y0 < bb.y1 - 0.5 and bb.y0 < ba.y1 - 0.5:
            if a == b or any((p in a and q in b) or (p in b and q in a) for p, q in allow_overlap):
                continue
            probs.append(f"overlap {a!r} / {b!r}")
    for ln in fig.findobj(matplotlib.lines.Line2D):
        if ln.get_visible() and ln.get_linestyle() not in ("None", "", " ") and len(ln.get_xdata()) > 1:
            if 0 < ln.get_linewidth() < LW_MIN - 1e-6 or ln.get_linewidth() > LW_MAX + 1e-6:
                probs.append(f"line width {ln.get_linewidth():.2f} pt")
    if probs:
        print(f"AUDIT FAIL {name}:")
        for p in probs:
            print("  -", p)
        if not os.environ.get("FIG_DRAFT"):
            sys.exit(f"{name}: audit failed; nothing written")
    else:
        print(f"AUDIT PASS {name}: {W:.0f} x {H:.0f} mm, {len(boxes)} texts, font {FONT}, min {MIN_PT} pt at print"
              + ("" if scale == 1 else f" (scale {scale:.3f})"))
    return probs


def _halo_underlays(fig):
    """matplotlib draws a text with path effects as outlines, so the PDF loses it as text (no search, no label check).
    Each such text gets a white-stroked copy drawn just before it, and the text itself loses its path effects:
    the look is the same and every label stays a real text in the PDF."""
    import copy
    n = 0
    for t in list(fig.findobj(Text)):
        effs = t.get_path_effects()
        if not effs or t.get_gid() == "halo-underlay":
            continue
        strokes = [e for e in effs if isinstance(e, pe.Stroke)]
        if len(strokes) != 1 or getattr(t, "_bbox_patch", None) is not None:
            raise SystemExit(f"halo text «{t.get_text()[:40]}» has an unexpected effect or a box")
        u = copy.copy(t)                                   # same class (Text or Annotation), same position and transform
        if hasattr(t, "arrow_patch"):
            u.arrowprops = None                            # an annotation's arrow is drawn once, by the text itself
            u.arrow_patch = None
        u._bbox_patch = None
        u.set_color(strokes[0]._gc.get("foreground", PAPER))
        u.set_path_effects([pe.Stroke(**strokes[0]._gc)])
        u.set_gid("halo-underlay")
        t.set_path_effects([])
        owner = t.axes if t.axes is not None else fig
        kids = owner._children if t.axes is not None else fig.texts
        kids.insert(kids.index(t), u)                      # same zorder, drawn just before the text
        n += 1
    return n


def save(fig, name, values, print_scale=1.0):
    """PDF (vector, fonts embedded, no time stamps), PNG 300 dpi, print-size proof at 80 dpi, and a values JSON."""
    _halo_underlays(fig)
    meta_pdf = {"CreationDate": None, "ModDate": None, "Producer": None, "Creator": None}
    fig.savefig(OUT / f"{name}.pdf", metadata=meta_pdf)
    fig.savefig(OUT / f"{name}.png", dpi=300, metadata={"Software": None})
    fig.savefig(OUT / "print80" / f"{name}_print80.png", dpi=80 * print_scale, metadata={"Software": None})
    (OUT / f"{name}_values.json").write_text(json.dumps(values, indent=1, ensure_ascii=False), encoding="utf-8")
    plt.close(fig)
    print(f"wrote {name}.pdf/.png, print80/{name}_print80.png, {name}_values.json")
