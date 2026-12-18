"""Fig. 4 (v23, form A; from fig4_v22.py): patients and controls with the same neurite fraction but different T2 -- what each analysis reports.
    PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR=<scratch> <dmri_cov venv python> -I -B fig4_v22.py

Simulated multi-site design (main Section 4.4, Supplementary Section S3); nothing is simulated, fitted or tested here: every value is a
field of a stored result file (sources as in figures/v36_design_simulation/fig2_v18.py) and is written to fig4_v22_values.csv.
(a, b) single TE, groups differing only in extra-neurite T2 (S2e) or in T2 of both compartments (S2b), no between-person variation
(design D1, H0, balanced): the estimated fraction difference (logit; truth 0). Filled circle and bar: fitter output at SNR 20, mean
estimate (bias) and mean 95 % interval width (bias +- width/2); open diamond: signal model (bias).
(c) a second TE in every participant (S2e, first TE 70 ms, between-person relaxation variation 0.10): mean estimate and mean 95 %
interval against the spacing, fitter SNR 10, 20, 40 (ordinal: light to dark).
Guards: the plotted biases equal ledger N-1024, N-1025 (signal model) and N-1222, N-1223 (fitter, SNR 20); site-adjustment intervals
exclude 0 and their coverage is below 0.1; every TE/relaxation row's signal-model coverage is 0.94-0.97.
v23 changes: the coverage of each row at fitter SNR 20 is printed right of (a) and (b) (guards: ComBat against ledger N-1226 and
N-1227, measured relaxation in (a) against N-1291); the label «covers truth» is dropped (the numbers show it); (c) reads «valid but
wide» (lock claim 3). Panels (a, b) are 6 mm narrower to make room.
Writes F4_v23.pdf/.png and fig4_v23_values.csv here.
"""
import sys
sys.dont_write_bytecode = True
import csv, glob, importlib.util, json, pathlib

HERE = pathlib.Path(__file__).resolve().parent
X15 = HERE.parents[1]
sp = importlib.util.spec_from_file_location("style_v22", HERE / "style_v22.py")
S = importlib.util.module_from_spec(sp); sp.loader.exec_module(S)
S.use()
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

REP = "<repo>/decomp/results"
SIM = "analyses/63_design_simulation_fitter_output/out/stage2"
ROWS, _cache = [], {}
LG = {}
for _f in (X15 / "ledger/numbers.csv", X15 / "ledger/additions.csv", X15 / "rev_v18/ms/ledger_additions_v18.csv",
           X15 / "rev_v19/ms/ledger_additions_v19.csv", X15 / "rev_v19/ms/ledger_additions_v22.csv"):
    for _r in csv.DictReader(_f.open(encoding="utf-8")):
        _r.setdefault("원 값", _r.get("raw value"))
        LG.setdefault(_r["ID"], _r)


def val(panel, series, x, file, field):
    if file not in _cache:
        _cache[file] = json.loads(pathlib.Path(file).read_text(encoding="utf-8"))
    d = _cache[file]
    for k in field.split("."):
        d = d[k]
    ROWS.append(dict(panel=panel, series=series, x=x, y=repr(float(d)), source_file=file, field=field))
    return float(d)


cells = {}
for p in sorted(glob.glob(f"{REP}/design_sim/cells/cell_*.json")):
    c = json.loads(pathlib.Path(p).read_text(encoding="utf-8"))["cell"]
    cells[(c["D"], c["S"], float(c["V"]), c["H"], c["N"])] = p
if len(cells) != 288:
    sys.exit(f"cells {len(cells)}")
AN = [("M1", "ComBat"), ("M1c", "ComBat, controls only"), ("M2", "Fixed site term"),
      ("M3_te0", "Group × TE term"), ("M5a", "Measured relaxation"), ("M5b", "… with 10 % error")]
SITE = {"M1", "M1c", "M2"}
YP = {k: (len(AN) - 1 - i) + (0.45 if k in SITE else 0.0) for i, (k, _) in enumerate(AN)}
SNRC = {10: "#82a9d6", 20: "#3d6fa8", 40: "#0f2a4f"}
DTES = (10, 20, 30, 40, 60)


def guard(id_, v):
    raw = float(LG[id_]["원 값"])
    if abs(raw - v) > 1e-12:
        sys.exit(f"{id_}: plotted {v!r} differs from the ledger {raw!r}")


def main():
    W, H = 190, 77
    fig = S.fs.new_fig(W, H)
    XL = (-0.36, 0.36)
    AW = 38.0                                                        # panel width (v22: 44)
    shown = []
    for letter, Sx, x0, hdr in (("a", "S2e", 42.0, "Longer extra-neurite T2"), ("b", "S2b", 94.0, "Longer T2 in both compartments")):
        ax = S.fs.ax_mm(fig, x0, 16.0, AW, 44.0)
        cf = cells[("D1", Sx, 0.0, "H0", "bal")]
        ax.axvspan(XL[0], 0, color="#f7efe9", lw=0, zorder=0)
        ax.axvline(0, color=S.INK, lw=0.8, zorder=1)
        for k, _ in AN:
            col = S.RUST if k in SITE else S.NAVY
            b = val(letter, "fitter SNR 20 bias", k, f"{SIM}/A_{Sx}_v00_snr20.json", f"metrics.{k}.bias")
            w = val(letter, "fitter SNR 20 mean width", k, f"{SIM}/A_{Sx}_v00_snr20.json", f"metrics.{k}.mean_width")
            cov = val(letter, "fitter SNR 20 coverage", k, f"{SIM}/A_{Sx}_v00_snr20.json", f"metrics.{k}.coverage")
            sb = val(letter, "signal model bias", k, cf, f"metrics.{k}.bias")
            scov = val(letter, "signal model coverage", k, cf, f"metrics.{k}.coverage")
            if k in SITE and not (b + w / 2 < 0 and cov < 0.1 and scov < 0.1):
                sys.exit(f"{Sx} {k}: the site-adjustment interval does not exclude 0 ({b}, {w}, {cov})")
            if k not in SITE and not 0.94 <= scov <= 0.97:
                sys.exit(f"{Sx} {k}: signal-model coverage {scov}")
            if k == "M1":
                guard("N-1024" if Sx == "S2e" else "N-1025", sb)
                guard("N-1222" if Sx == "S2e" else "N-1223", b)
                guard("N-1226" if Sx == "S2e" else "N-1227", cov)
            if k == "M5a" and Sx == "S2e":
                guard("N-1291", cov)
            y = YP[k]
            ax.plot([b - w / 2, b + w / 2], [y, y], color=col, lw=1.4, solid_capstyle="butt", zorder=3, clip_on=False)
            ax.plot(b, y, "o", ms=5.6, mfc=col, mec="white", mew=0.9, zorder=4)
            ax.plot(sb, y + 0.32, "D", ms=3.4, mfc="white", mec=S.INK, mew=0.7, zorder=4)
            ct = f"{cov:.2f}"
            shown.append(float(ct))
            ax.text(1.05, y, ct, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=7.0,
                    color=S.RUST if k in SITE else S.NAVY, fontweight="semibold", clip_on=False, zorder=6)
        ax.text(1.03, len(AN) + 0.15, "coverage\nat SNR 20", transform=ax.get_yaxis_transform(), ha="left", va="bottom", fontsize=7.0,
                linespacing=1.0,
                color=S.INK, clip_on=False, zorder=6)
        ax.set_xlim(*XL); ax.set_ylim(-0.6, len(AN) - 0.1)
        ax.set_xticks([-0.3, -0.15, 0, 0.15, 0.3]); ax.set_xticklabels(["−0.3", "−0.15", "0", "0.15", "0.3"])
        ax.set_yticks([YP[k] for k, _ in AN])
        ax.set_yticklabels([n for _, n in AN] if letter == "a" else [])
        ax.tick_params(axis="y", length=0, pad=4)
        for s_ in ("top", "right", "left"):
            ax.spines[s_].set_visible(False)
        ax.text(0.012, len(AN) - 0.25, "truth", ha="left", va="center", fontsize=7.0, color=S.INK, fontweight="semibold",
                path_effects=S.HALO, zorder=6)
        if letter == "a":                                            # the reading, next to the rows it describes
            ax.text(0.02, (YP["M1c"] + YP["M2"]) / 2, "← false deficit:\nmisses truth", ha="left", va="center", fontsize=7.0,
                    color=S.RUST, fontweight="semibold", linespacing=1.1, path_effects=S.HALO, zorder=6)
        S.header(fig, x0 - 2.0, H - 4.5, letter, hdr)
    # group tags left of the row labels
    c = S.fs.canvas(fig)
    fig.text((42.0 + 94.0 + AW) / 2 / W, 5.6 / H, "Estimated fraction difference (logit); truth 0", ha="center", va="baseline",
             fontsize=7.5, color=S.INK)
    for y0, y1, txt, col in ((16.0 + 44.0 * (3.4 / (len(AN) + 0.5)), 16.0 + 44.0 * ((len(AN) - 0.15) / (len(AN) + 0.5)),
                              "site\nadjustment", S.RUST),
                             (16.0 + 44.0 * (0.1 / (len(AN) + 0.5)), 16.0 + 44.0 * (2.9 / (len(AN) + 0.5)),
                              "TE or\nrelaxation", S.NAVY)):
        c.plot([3.2, 3.2], [y0, y1], color=col, lw=1.2, solid_capstyle="butt")
        c.text(4.6, (y0 + y1) / 2, txt, rotation=90, ha="left", va="center", fontsize=7.0, color=col, fontweight="semibold",
               linespacing=1.0)
    # ------------------------------------------------------------------ (c) second TE: centred on the truth, narrower with spacing and SNR
    ax = S.fs.ax_mm(fig, 156.0, 16.0, 29.0, 44.0)
    ax.axhline(0, color=S.INK, lw=0.8, zorder=1)
    for snr, alpha in ((10, 0.30), (20, 0.40), (40, 0.55)):
        bs, ws = [], []
        for dt in DTES:
            f = f"{SIM}/B_S2e_v10_snr{snr}_te70.json"
            bs.append(val("c", f"fitter SNR {snr} bias", dt, f, f"metrics.X{dt}.bias"))
            ws.append(val("c", f"fitter SNR {snr} mean width", dt, f, f"metrics.X{dt}.mean_width"))
        bs, ws = np.array(bs), np.array(ws)
        ax.fill_between(DTES, bs - ws / 2, bs + ws / 2, color=SNRC[snr], alpha=alpha, lw=0, zorder=2)
        ax.plot(DTES, bs, color=SNRC[snr], lw=1.0, zorder=3)
        yl = {10: 0.56, 20: 0.27, 40: 0.115}[snr]
        ax.text(13.0, yl, f"SNR {snr}", ha="left", va="center", fontsize=7.0, color=S.INK if snr != 40 else "white",
                fontweight="semibold", zorder=6)
    ax.set_xlim(8, 61); ax.set_ylim(-0.8, 0.8)
    ax.set_xticks([10, 20, 30, 40, 60])
    ax.set_yticks([-0.8, -0.4, 0, 0.4, 0.8]); ax.set_yticklabels(["−0.8", "−0.4", "0", "0.4", "0.8"])
    ax.set_xlabel("Second-TE spacing (ms)", labelpad=2)
    ax.set_ylabel("Estimated fraction difference", labelpad=1)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    S.header(fig, 144.0, H - 4.5, "c", "A second TE: valid but wide")
    hs = [Line2D([], [], color=S.INK2, lw=1.4, marker="o", ms=5.0, mfc=S.INK2, mec="white", label="fitter output (SNR 20): mean and 95 % interval"),
          Line2D([], [], ls="none", marker="D", ms=3.4, mfc="white", mec=S.INK, mew=0.7, label="signal model (no noise)")]
    fig.legend(handles=hs, loc="upper left", bbox_to_anchor=(4.0 / W, (H - 7.0) / H), ncol=1, frameon=False, fontsize=7.0, handletextpad=0.4,
               columnspacing=1.6, borderaxespad=0.2)
    allowed = [0, 10, 20, 40, 95] + shown                              # coverage values read from the result files above
    S.finish(fig, "F4_v23", HERE, allowed, skip=("10 % error", "TE 0"))
    with open(HERE / "fig4_v23_values.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["panel", "series", "x", "y", "source_file", "field"])
        w.writeheader(); w.writerows(ROWS)
    print(f"wrote F4_v23.pdf/.png; {len(ROWS)} values; coverage shown {shown}; ledger guards N-1024, N-1025, N-1222, N-1223, "
          f"N-1226, N-1227, N-1291 pass")


if __name__ == "__main__":
    main()
