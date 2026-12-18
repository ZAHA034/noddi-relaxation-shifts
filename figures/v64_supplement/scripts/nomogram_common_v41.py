"""Nomogram pieces shared by Fig. 2 (extra-neurite panel) and the supplementary nomogram (both compartments), v41.

Same formulas, same control values and same study rows as figures_v19/fig2_v23.py (control NDI 0.60 [N-1085 / N-1303], control
intra- and extra-neurite T2 82.5 [N-644] and 52 ms [N-043]). The study rows are parsed from Supplementary Table S4 of
ms/v41_supplement.md (read-only), so every drawn point is the table's own number; the parsed points must equal the points the v23
figure drew (figures_v19/fig2_v23_points.csv) and the single-valued rows must reproduce their printed d/TE and lengthenings.
"""
import csv
import re
import sys

sys.dont_write_bytecode = True
import numpy as np  # noqa: E402
from matplotlib.colors import BoundaryNorm, ListedColormap  # noqa: E402

DIS = ["C", "W", "T", "M", "N", "H", "S", "G"]
KEY = [("C, W", "multiple sclerosis"), ("T", "major depressive disorder"), ("M", "MOG antibody-associated disease"),
       ("N", "neuromyelitis optica spectrum disorder"), ("H", "type 2 diabetes"), ("S", "temporal lobe epilepsy"),
       ("G", "galactosemia")]
LEVELS = {"ext": [0, 2, 5, 10, 20, 30, 1e6], "both": [0, 5, 10, 25, 50, 100, 1e6]}


class Nomo:
    def __init__(self, S):
        self.S = S
        self.T2IN, self.T2EN, self.NU = S.ledger("N-644"), S.ledger("N-043"), S.ledger("N-1085")
        assert self.NU == S.ledger("N-1303")
        self.pts = self.points()
        self.checks()

    # ------------------------------------------------------------------ formulas (as fig2_v23.py)
    @staticmethod
    def logit(p): return np.log(p / (1 - p))
    @staticmethod
    def expit(x): return 1 / (1 + np.exp(-x))

    def d_over_te(self, nu_c, diff, te): return (self.logit(nu_c + diff) - self.logit(nu_c)) / te * 1000.0

    def ext_len(self, nu_c, diff, te):
        r = 1000.0 / self.T2EN + self.d_over_te(nu_c, diff, te)
        return np.where(r > 0, (1000.0 / np.where(r > 0, r, 1) / self.T2EN - 1) * 100, np.nan)

    def both_len(self, nu_c, diff, te):
        inv_k = 1 + self.d_over_te(nu_c, diff, te) / (1000.0 / self.T2EN - 1000.0 / self.T2IN)
        return np.where(inv_k > 0, (1 / np.where(inv_k > 0, inv_k, 1) - 1) * 100, np.nan)

    def s_of_len(self, which, pct):
        k = 1 + pct / 100.0
        return 1000.0 / (self.T2EN * k) - 1000.0 / self.T2EN if which == "ext" else \
            (1000.0 / self.T2EN - 1000.0 / self.T2IN) * (1 / k - 1)

    def diff_from_logit(self, nu_c, d): return float(self.expit(self.logit(nu_c) + d) - nu_c)

    # ------------------------------------------------------------------ Table S4
    @staticmethod
    def nums(s):
        s = re.sub(r"\[[^\]]*\]", "", s).replace("−", "-")
        return [float(x) for x in re.findall(r"-?\d+(?:\.\d+)?", s)]

    def parse_s4(self):
        rows, on = [], False
        for line in (self.S.R / "ms/v41_supplement.md").read_text(encoding="utf-8").splitlines():
            if line.startswith("**Table S4.**"):
                on = True
            if on and line.startswith("|") and not line.startswith("| Study") and not line.startswith("|---"):
                c = [x.strip() for x in line.strip().strip("|").split("|")]
                if len(c) >= 9:
                    rows.append(c)
            if on and line.startswith("*Notes.*"):
                break
        if len(rows) != 8:
            sys.exit(f"Table S4 rows: {len(rows)}")
        return rows

    def points(self):
        pts = []
        for L, c in zip(DIS, self.parse_s4()):
            te = self.nums(c[2].split(";")[0])[0]
            cs, ps = c[3].split("→")
            cn, pn = self.nums(cs), self.nums(ps)
            pts.append(dict(letter=L, te=te, ctrl=cn, pat=pn, dte=self.nums(c[4]), ext=self.nums(re.sub(r"\(.*?\)", "", c[5])),
                            both=self.nums(c[6]), rng=len(cn) == 2 or len(pn) == 2))
        return pts

    def drawn(self, p):
        """(kind, values) as the v23 figure drew them on the control-NDI-0.60 nomogram."""
        if p["rng"]:
            lo, hi = p["dte"][0], p["dte"][-1]
            return "bar", (self.diff_from_logit(self.NU, lo * p["te"] / 1000), self.diff_from_logit(self.NU, hi * p["te"] / 1000))
        return "point", (p["pat"][0] - p["ctrl"][0],)

    def checks(self):
        S = self.S
        for p in self.pts:                                   # single-valued rows reproduce their printed values
            if p["rng"]:
                continue
            c, q = p["ctrl"][0], p["pat"][0]
            cd = float(self.d_over_te(c, q - c, p["te"])); ce = float(self.ext_len(c, q - c, p["te"]))
            cb = float(self.both_len(c, q - c, p["te"]))
            if not (abs(cd - p["dte"][0]) <= 0.005 + 1e-9 and abs(ce - p["ext"][0]) <= 0.05 + 1e-9
                    and abs(cb - p["both"][0]) <= 0.05 + 1e-9):
                sys.exit(f"Table S4 row {p['letter']} does not reproduce ({cd}, {ce}, {cb})")
        v23 = {}
        for r in csv.DictReader((S.R / "figures_v19/fig2_v23_points.csv").open(encoding="utf-8")):
            if r["panel"] == "a":
                v23[r["row"]] = [float(x) for x in r["drawn"].replace("point", "").replace("bar", "").split(" to ")]
        for p in self.pts:                                   # the same points as the v40 figure
            kind, v = self.drawn(p)
            if any(abs(a - b) > 5e-6 for a, b in zip(v, v23[p["letter"]])) or len(v) != len(v23[p["letter"]]):
                sys.exit(f"row {p['letter']}: parsed {v} differs from the v23 figure {v23[p['letter']]}")
        # MS rows against the ledger
        C, Wr = self.pts[0], self.pts[1]
        S.check("N-1084", C["te"], 0); S.check("N-1085", C["ctrl"][0], 2); S.check("N-1086", C["pat"][0], 2)
        S.check("N-1087", self.d_over_te(C["ctrl"][0], C["pat"][0] - C["ctrl"][0], C["te"]), 2, tol=1e-9)
        S.check("N-1088", float(self.ext_len(C["ctrl"][0], C["pat"][0] - C["ctrl"][0], C["te"])), 1, tol=1e-9)
        S.check("N-1092", Wr["te"], 0); S.check("N-1093", Wr["ctrl"][0], 2); S.check("N-1094", Wr["pat"][0], 2)
        for (p, ids) in ((C, ("N-1207", "N-1208")), (Wr, ("N-1284", "N-1285"))):
            c, q = p["ctrl"][0], p["pat"][0]
            lo = float(self.ext_len(c - 0.005, (q + 0.005) - (c - 0.005), p["te"]))
            hi = float(self.ext_len(c + 0.005, (q - 0.005) - (c + 0.005), p["te"]))
            S.check(ids[0], lo, 1, tol=1e-6); S.check(ids[1], hi, 1, tol=1e-6)

    # ------------------------------------------------------------------ drawing
    def shade(self, ax, which, xlim=(60, 130), ylim=(-0.10, 0.008)):
        S = self.S
        te = np.linspace(xlim[0], xlim[1], 351)
        dif = np.linspace(ylim[1], ylim[0] - 0.002, 571)
        TE, DIF = np.meshgrid(te, dif)
        f = self.ext_len if which == "ext" else self.both_len
        Z = f(self.NU, DIF, TE)
        cmap, norm = ListedColormap(S.BLUES), BoundaryNorm(LEVELS[which], len(S.BLUES))
        ax.contourf(TE, DIF, np.where(Z < 0, np.nan, Z), levels=LEVELS[which], cmap=cmap, norm=norm, zorder=0)
        ax.contour(TE, DIF, Z, levels=LEVELS[which][1:-1], colors="white", linewidths=0.8, zorder=1)
        ax.set_xlim(*xlim); ax.set_ylim(*ylim)
        return f

    def contour_labels(self, ax, fig, which, te_at=106.0, xlim=(60, 130)):
        """Each band edge is a line of constant d/TE; label it with the lengthening and d/TE, along the edge."""
        S = self.S
        shown = []
        for lv in LEVELS[which][1:-1]:
            s = self.s_of_len(which, lv)
            g = lambda t: self.diff_from_logit(self.NU, s * t / 1000.0)   # noqa: E731
            x0 = te_at.get(lv, te_at["default"]) if isinstance(te_at, dict) else te_at
            y = g(x0)
            if y < ax.get_ylim()[0] + 0.008:
                continue                                     # the deepest edge is named by the "> top %" corner label
            fig.canvas.draw()
            (a1, b1), (a2, b2) = ax.transData.transform([(x0 - 4, g(x0 - 4)), (x0 + 4, g(x0 + 4))])
            ang = float(np.degrees(np.arctan2(b2 - b1, a2 - a1)))
            sv = round(s, 2)
            shown.append(abs(sv))
            ax.text(x0, g(x0), S.minus(f"{lv:g} %  ·  {sv:.2f} s⁻¹"), ha="center", va="center", rotation=ang,
                    rotation_mode="anchor", fontsize=S.PT_TEXT, color=S.INK, zorder=3,
                    bbox=dict(boxstyle="square,pad=0.12", facecolor=S.BLUES[1], edgecolor="none", alpha=0.85))
        return shown

    def studies(self, ax, emphasis=("C", "W")):
        """Draw every study of Table S4; the emphasized rows in ink, the others in gray."""
        S = self.S
        out = {}
        for p in self.pts:
            kind, v = self.drawn(p)
            em = p["letter"] in emphasis
            col = S.INK if em else "#7a7a7a"
            if kind == "bar":
                ax.plot([p["te"]] * 2, v, color=col, lw=1.1, zorder=3)
                ax.plot([p["te"]] * 2, v, ls="none", marker="o", ms=2.8, mfc="white", mec=col, mew=0.7, zorder=3)
            else:
                d = v[0]
                if em:                                       # whiskers: NDI rounding of the printed means
                    c, q = p["ctrl"][0], p["pat"][0]
                    wl, wh = (q - 0.005) - (c + 0.005), (q + 0.005) - (c - 0.005)
                    ax.plot([p["te"]] * 2, [wl, wh], color=col, lw=0.9, zorder=4)
                    ax.plot([p["te"]] * 2, [wl, wh], ls="none", marker="_", ms=4.0, mew=0.9, color=col, zorder=4)
                ax.plot(p["te"], d, "o", ms=5.4 if em else 3.6, mfc=col, mec="white", mew=0.8, zorder=5)
            out[p["letter"]] = dict(te=p["te"], kind=kind, drawn=list(v))
        return out
