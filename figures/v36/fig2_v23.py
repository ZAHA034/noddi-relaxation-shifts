"""Fig. 2 (v23, form A; from fig2_v22.py): the T2 lengthening that alone explains each published patient-control NDI difference.
    PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR=<scratch> <dmri_cov venv python> -I -B fig2_v22.py

Same functions and drawing rules as rev_v18/figures_v18/fig3_v18.py (copied): control NDI 0.60 in both panels, control intra- and
extra-neurite T2 82.5 and 52 ms; (a) extra-neurite T2 lengthened, (b) both compartmental T2s lengthened. Bands between the contour
levels are filled (light = small lengthening). The study rows are PARSED from Supplementary Table S4 of ms/v22_supplement.md (main
Table 1 removed in v22), so the drawn points are the table's own numbers.
Checks (the figure is not drawn when one fails; fig2_v22_check.json):
  single-valued rows reproduce the printed d/TE, extra-neurite and both-compartment lengthenings within half a unit of the last digit;
  rows C and W: the NDI rounding ranges reproduce ledger N-1207, N-1208 (C) and N-1284, N-1285 (W);
  ledger N-644, N-043 (control T2) and N-1085 (control NDI 0.60).
Rows printed as a range are drawn as a bar (printed d/TE range converted at the panel's control NDI). Whiskers on C and W: rounding.
v23 changes: every band edge is a line of constant sensitivity value d/TE (the lengthening is a function of d/TE alone), so each
contour label gives both the lengthening and its d/TE in s⁻¹ (s_of_len, the inverse of ext_len / both_len); row C (the worked example of Section 4.2) carries its printed sensitivity value
and lengthening, parsed from Table S4 like every other drawn number. Table S4 is read from ms/v23_supplement.md.
Writes F2_v23.pdf/.png, fig2_v23_check.json, fig2_v23_points.csv here.
"""
import sys
sys.dont_write_bytecode = True
import csv, importlib.util, json, pathlib, re
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
SUPP = ROOT / "ms/v23_supplement.md"
X15 = ROOT.parent
LEDGERS = [X15 / "ledger/numbers.csv", X15 / "ledger/additions.csv", X15 / "rev_v17s/ms/ledger_additions_v17s.csv",
           X15 / "rev_v18/ms/ledger_additions_v18.csv"]
sp = importlib.util.spec_from_file_location("style_v22", HERE / "style_v22.py")
S = importlib.util.module_from_spec(sp); sp.loader.exec_module(S)
S.use()
import matplotlib.pyplot as plt  # noqa: E402,F401
from matplotlib.colors import ListedColormap, BoundaryNorm  # noqa: E402

LG = {}
for _f in LEDGERS:
    for _r in csv.DictReader(_f.open(encoding="utf-8")):
        _r.setdefault("원고 표기", _r.get("value as shown")); _r.setdefault("원 값", _r.get("raw value"))
        LG.setdefault(_r["ID"], _r)
T2IN, T2EN, NU = 82.5, 52.0, 0.60
for i, v in (("N-644", T2IN), ("N-043", T2EN), ("N-1085", NU)):
    if abs(float(LG[i]["원 값"]) - v) > 1e-12:
        sys.exit(f"{i}: ledger {LG[i]['원 값']} differs from {v}")


def logit(p): return np.log(p / (1 - p))
def expit(x): return 1 / (1 + np.exp(-x))
def d_over_te(nu_c, diff, te): return (logit(nu_c + diff) - logit(nu_c)) / te * 1000.0
def ext_len(nu_c, diff, te):
    r = 1000.0 / T2EN + d_over_te(nu_c, diff, te)
    return np.where(r > 0, (1000.0 / np.where(r > 0, r, 1) / T2EN - 1) * 100, np.nan)
def both_len(nu_c, diff, te):
    inv_k = 1 + d_over_te(nu_c, diff, te) / (1000.0 / T2EN - 1000.0 / T2IN)
    return np.where(inv_k > 0, (1 / np.where(inv_k > 0, inv_k, 1) - 1) * 100, np.nan)
def diff_from_logit(nu_c, d): return float(expit(logit(nu_c) + d) - nu_c)


def nums(s):
    s = re.sub(r"\[[^\]]*\]", "", s).replace("−", "-")
    return [float(x) for x in re.findall(r"-?\d+(?:\.\d+)?", s)]


def parse_s4():
    rows, on = [], False
    for line in SUPP.read_text(encoding="utf-8").splitlines():
        if line.startswith("**Table S4.**"):
            on = True
        if on and line.startswith("|") and not line.startswith("| Study") and not line.startswith("|---"):
            c = [x.strip() for x in line.strip().strip("|").split("|")]
            if len(c) >= 9:
                rows.append(c)
        if on and line.startswith("*Notes.*"):
            break
    return rows


DIS = ["C", "W", "T", "M", "N", "H", "S", "G"]
KEY1 = ("C, W  multiple sclerosis  ·  T  major depressive disorder  ·  M  MOG antibody-associated disease  ·  "
        "N  neuromyelitis optica spectrum disorder")
KEY2 = ("H  type 2 diabetes  ·  S  temporal lobe epilepsy  ·  G  galactosemia  ·  filled: one printed value (whiskers: NDI "
        "rounding)  ·  bars: values printed as ranges")


def points():
    rows = parse_s4()
    if len(rows) != 8:
        sys.exit(f"Table S4 rows: {len(rows)}")
    pts = []
    for L, c in zip(DIS, rows):
        te = nums(c[2].split(";")[0])[0]
        cs, ps = c[3].split("→")
        cn, pn = nums(cs), nums(ps)
        p = dict(letter=L, study=re.sub(r"\[[^\]]*\]", "", c[0]).split(":")[0].strip(), te=te, ctrl=cn, pat=pn,
                 dte=nums(c[4]), ext=nums(re.sub(r"\(.*?\)", "", c[5])), both=nums(c[6]), rng=len(cn) == 2 or len(pn) == 2)
        pts.append(p)
    return pts


def checks(pts):
    res, ok = dict(single=[], rounding=[]), True
    for p in pts:
        if p["rng"]:
            continue
        c, q = p["ctrl"][0], p["pat"][0]
        cd, ce, cb = (float(f(c, q - c, p["te"])) for f in (d_over_te, ext_len, both_len))
        r = abs(cd - p["dte"][0]) <= 0.005 + 1e-9 and abs(ce - p["ext"][0]) <= 0.05 + 1e-9 and abs(cb - p["both"][0]) <= 0.05 + 1e-9
        res["single"].append(dict(row=p["letter"], computed=[round(cd, 4), round(ce, 3), round(cb, 3)],
                                  printed=[p["dte"][0], p["ext"][0], p["both"][0]], pass_=bool(r)))
        ok &= r
    for p, ids in ((pts[0], ("N-1207", "N-1208")), (pts[1], ("N-1284", "N-1285"))):
        c, q = p["ctrl"][0], p["pat"][0]
        lo = float(ext_len(c - 0.005, (q + 0.005) - (c - 0.005), p["te"]))
        hi = float(ext_len(c + 0.005, (q - 0.005) - (c + 0.005), p["te"]))
        pr = [float(LG[i]["원고 표기"]) for i in ids]
        r = abs(lo - pr[0]) <= 0.05 + 1e-9 and abs(hi - pr[1]) <= 0.05 + 1e-9
        res["rounding"].append(dict(row=p["letter"], computed=[round(lo, 3), round(hi, 3)], ledger=dict(zip(ids, pr)), pass_=bool(r)))
        ok &= r
    res["all_pass"] = bool(ok)
    (HERE / "fig2_v23_check.json").write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")
    return ok


LEVELS = {"ext": [0, 2, 5, 10, 20, 30, 1e6], "both": [0, 5, 10, 25, 50, 100, 1e6]}
BANDS = ["#f3f7fb", "#dce8f4", "#bcd3ea", "#93b7db", "#6b97c7", "#4677b0"]
# label positions (TE ms, NDI difference) shared by both panels; leader lines join label and mark
LPOS = {"C": (101.5, -0.024), "W": (77.5, -0.050), "T": (100.0, -0.0035), "M": (97.5, 0.0062), "N": (78.5, -0.0125),
        "H": (64.0, -0.017), "S": (79.0, -0.079), "G": (88.5, -0.0955)}
def s_of_len(which, pct):                                          # d/TE (s⁻¹) of a band edge; inverse of ext_len / both_len
    k = 1 + pct / 100.0
    return 1000.0 / (T2EN * k) - 1000.0 / T2EN if which == "ext" else (1000.0 / T2EN - 1000.0 / T2IN) * (1 / k - 1)
CPOS = {"a": (116.0, -0.0365), "b": (112.5, -0.0265)}             # label of the worked example C


def main():
    pts = points()
    if not checks(pts):
        sys.exit("a check failed; see fig2_v22_check.json")
    te = np.linspace(60, 130, 351)
    dif = np.linspace(0.012, -0.102, 571)
    TE, DIF = np.meshgrid(te, dif)
    W, H = 190, 86
    fig = S.fs.new_fig(W, H)
    rows, shown = [], []
    for letter, which, hdr, x in (("a", "ext", "Lengthening of extra-neurite T2 alone", 16.0),
                                  ("b", "both", "Lengthening of both compartmental T2s", 109.0)):
        ax = S.fs.ax_mm(fig, x, 20.0, 76.0, 54.0)
        f = ext_len if which == "ext" else both_len
        Z = f(NU, DIF, TE)
        cmap = ListedColormap(BANDS)
        norm = BoundaryNorm(LEVELS[which], cmap.N)
        ax.contourf(TE, DIF, np.where(Z < 0, np.nan, Z), levels=LEVELS[which], cmap=cmap, norm=norm, zorder=0)
        cs = ax.contour(TE, DIF, Z, levels=LEVELS[which][1:-1], colors="white", linewidths=0.8, zorder=1)
        man = []
        for lv in LEVELS[which][1:-1]:
            for tl in (112, 108, 104, 100, 96, 84):
                v = f(NU, dif, tl)
                i = np.nanargmin(np.abs(v - lv))
                if abs(v[i] - lv) < 0.6 and -0.090 < dif[i] < -0.003:
                    man.append((tl, dif[i])); break
        def fmt(v, which=which):
            sv = round(s_of_len(which, v), 2)
            # the guard must see the same rounded value that is printed
            shown.append(abs(sv))
            return f"{v:g} % · {sv:.2f} s⁻¹".replace("-", "−")
        for lv in LEVELS[which][1:-1]:                               # the inverse reproduces the contour level
            if abs(float((ext_len if which == "ext" else both_len)(NU, diff_from_logit(NU, s_of_len(which, lv) * 0.1) , 100.0)) - lv) > 1e-6:
                sys.exit(f"s_of_len does not invert the {which} lengthening at {lv} %")
        labs = ax.clabel(cs, fmt=fmt, fontsize=7.0, inline=True, inline_spacing=3, manual=man, colors=S.INK2)
        for t in labs:
            t.set_fontweight("semibold")
        ax.axhline(0, color=S.INK2, lw=0.6, zorder=2)
        ax.text(129.0, 0.0035, "no difference", ha="right", va="bottom", fontsize=7.0, color=S.INK2, path_effects=S.HALO)
        ax.set_xlim(60, 130); ax.set_ylim(-0.10, 0.012)
        ax.set_xticks([60, 70, 80, 90, 100, 110, 120, 130])
        ax.set_yticks([-0.10, -0.08, -0.06, -0.04, -0.02, 0.0])
        ax.set_yticklabels(["−0.10", "−0.08", "−0.06", "−0.04", "−0.02", "0"])
        ax.set_xlabel("Echo time TE (ms)", labelpad=2)
        if letter == "a":
            ax.set_ylabel("NDI difference, patients − controls", labelpad=3)
        for s_ in ("top", "right"):
            ax.spines[s_].set_visible(False)
        S.header(fig, x - (11.0 if letter == "a" else 4.0), H - 6.0, letter, hdr)
        top = LEVELS[which][-2]
        ax.text(61.5, -0.0975, f"> {top:g} %", ha="left", va="bottom", fontsize=7.0, color="white", fontweight="semibold")
        for p in pts:
            if p["rng"]:
                lo, hi = p["dte"][0], p["dte"][-1]
                dl, dh = diff_from_logit(NU, lo * p["te"] / 1000), diff_from_logit(NU, hi * p["te"] / 1000)
                ax.plot([p["te"]] * 2, [dl, dh], color="#8a8f97", lw=1.2, zorder=3, solid_capstyle="butt")
                ax.plot([p["te"]] * 2, [dl, dh], ls="none", marker="o", ms=3.0, mfc="white", mec="#6b7078", mew=0.7, zorder=3)
                tgt = (p["te"], dl if p["letter"] in ("S", "G") else dh)
                rows.append(dict(panel=letter, row=p["letter"], te=p["te"], drawn=f"bar {dl:.5f} to {dh:.5f}"))
            else:
                d = p["pat"][0] - p["ctrl"][0]
                major = p["letter"] in ("C", "W")
                if major:
                    c, q = p["ctrl"][0], p["pat"][0]
                    wl, wh = (q - 0.005) - (c + 0.005), (q + 0.005) - (c - 0.005)
                    ax.plot([p["te"]] * 2, [wl, wh], color=S.INK, lw=0.9, zorder=4)
                    ax.plot([p["te"]] * 2, [wl, wh], ls="none", marker="_", ms=4.0, mew=0.9, color=S.INK, zorder=4)
                ax.plot(p["te"], d, "o", ms=6.2 if major else 4.6, mfc="white", mec="white", mew=1.4, zorder=5)
                ax.plot(p["te"], d, "o", ms=5.0 if major else 3.8, mfc=S.INK if major else S.INK2, mec=S.INK, mew=0.6, zorder=5.1)
                tgt = (p["te"], d)
                rows.append(dict(panel=letter, row=p["letter"], te=p["te"], drawn=f"point {d:.5f}"))
            lab = p["letter"]
            if lab == "C":                                           # the worked example of Section 4.2, values as printed in Table S4
                lv = p["ext"][0] if letter == "a" else p["both"][0]
                lab = f"C: {p['dte'][0]:g} s⁻¹ → {lv:g} %".replace("-", "−")
                shown.extend([abs(p["dte"][0]), lv])
            ax.annotate(lab, tgt, xytext=CPOS[letter] if p["letter"] == "C" else LPOS[p["letter"]], textcoords="data", fontsize=7.5, color=S.INK,
                        fontweight="semibold", ha="center", va="center", zorder=6, path_effects=S.HALO,
                        arrowprops=dict(arrowstyle="-", lw=0.4, color=S.INK2, shrinkA=2, shrinkB=2.5))
    fig.text(5.0 / W, 6.0 / H, KEY1, fontsize=7.0, color=S.INK2, ha="left", va="baseline")
    fig.text(5.0 / W, 2.2 / H, KEY2, fontsize=7.0, color=S.INK2, ha="left", va="baseline")
    allowed = [2, 5, 10, 20, 25, 30, 50, 100] + shown
    S.finish(fig, "F2_v23", HERE, allowed, skip=("> ",))
    with open(HERE / "fig2_v23_points.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    print(f"wrote F2_v23.pdf/.png; checks PASS; C label values {shown}")


if __name__ == "__main__":
    main()
