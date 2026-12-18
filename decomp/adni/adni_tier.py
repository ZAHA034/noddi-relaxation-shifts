"""Official feasibility tier of the ADNI branch from the processed sessions (GROUPING_RULE.md sections 1-4).

Run on the computer that holds the results folder (the data zone). For every key folder results/<key>/ it reads the kept
records main.json (diffusion sidecar), main.bval and ready.json, builds the same scan record as
protocol_summary.scan_tree, and applies the fixed rules through protocol_summary's own functions (protocol_key,
split_by_te, groups_of, feasibility, TIERS). No rule is changed here. Each key folder is one participant that was
already chosen by the earliest-session rule when it was staged, so no further selection happens.

The group-level report goes to the share folder: counts below 5 read «<5», the text passes
protocol_summary.output_problems and holds no session key; otherwise nothing is written. The terminal gets counts only.
This stage does not read NODDI values, so it may run before the analysis plan is frozen.

    python adni_tier.py <results folder> --out <share folder>/tier_summary.md [--min-cell 5]
    python adni_tier.py --selftest
"""
from __future__ import annotations

import argparse
import collections
import json
import pathlib
import re
import statistics
import sys
import tempfile

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import adni_common as C  # noqa: E402
import protocol_summary as P  # noqa: E402


def scan_record(key: str, sidecar: dict, bvals, ready: dict) -> dict:
    """One scan record with the fields protocol_summary uses for grouping (same formulas as scan_tree)."""
    series = sidecar.get("SeriesDescription") or sidecar.get("ProtocolName")
    shells, n_b0, per = P.shells(bvals)
    return dict(_subject=key, _session=(key, "x"), _order=("", key), manufacturer=sidecar.get("Manufacturer"),
                model=sidecar.get("ManufacturersModelName") or sidecar.get("ManufacturerModelName"),
                software=sidecar.get("SoftwareVersions"), series=series, te=P.te_ms(sidecar),
                te_raw=P.te_raw_ms(sidecar), scheme=sidecar.get("DiffusionScheme"), shells=shells, n_b0=n_b0,
                per_shell=per, nz=P.shell_values(bvals), n_dw=sum(1 for b in bvals if b >= P.B0_MAX), diffusion=True,
                _rev="yes" if ready.get("has_rev") else "no", _rev_src=ready.get("rev_polarity"), _fmap=False,
                flair=False)


def load_records(results):
    """(scan records of the usable sessions, counts of sessions by reason). Never returns a path or a key to print."""
    recs, why = [], collections.Counter()
    for d in C.session_dirs(results):
        sc, rd = C.read_json(d / "main.json"), C.read_json(d / "ready.json")
        if sc is None or rd is None or not (d / "main.bval").exists():
            why["records missing (main.json, main.bval or ready.json)"] += 1
            continue
        try:
            bvals = P.read_bval(str(d / "main.bval"))
        except (OSError, ValueError):
            why["unreadable bval"] += 1
            continue
        rec = scan_record(d.name, sc, bvals, rd)
        if not P.eligible(rec):
            why["not an eligible diffusion scan (shells, b-value or TE)"] += 1
            continue
        recs.append(rec)
    return recs, why


def assign_groups(recs) -> dict:
    """key -> group label G1, G2, ... in the order protocol_summary.groups_of lists the groups (largest first), and the
    group rows themselves. Labels carry no scanner text, so tables that use them can be shown outside the data zone."""
    pre = {}
    for s in recs:
        pre.setdefault(P.protocol_key(s), []).append(s)
    label, groups = {}, P.groups_of(recs)
    for i, g in enumerate(groups, 1):
        g["label"] = f"G{i}"
    for k, rows in pre.items():
        for part in P.split_by_te(sorted(rows, key=lambda s: (s["te_raw"], s["_order"]))):
            te = round(statistics.median(x["te_raw"] for x in part), 1)
            lab = next(g["label"] for g in groups if g["key"] == k and g["te"] == te)
            for s in part:
                label[s["_subject"]] = lab
    return dict(label=label, groups=groups)


def report(recs, why, k: int = C.K_MIN) -> str:
    T = lambda v: P.safe_text(v, set())  # noqa: E731
    groups = P.groups_of(recs)
    f = P.feasibility(groups)
    out = ["# ADNI feasibility tier from the processed sessions", "",
           f"Made by adni_tier.py, sha256 starts {C.script_id(__file__)}. Rules are those of GROUPING_RULE.md sections 1-4, "
           "applied through protocol_summary.py without change. Cells of 1 to 4 participants read <5.", "",
           f"Sessions read: {C.cell(len(recs) + sum(why.values()), k)}; entered: {C.cell(len(recs), k)}; left out: "
           f"{C.cell(sum(why.values()), k)}" + ("." if not why else " (" + "; ".join(
               f"{n}: {C.cell(c, k)}" for n, c in sorted(why.items())) + ")."), "",
           "Reverse phase-encoding diffusion series in the entered session: "
           + "; ".join(f"{name} {C.cell(sum(1 for s in recs if s['_rev'] == v), k)}"
                       for name, v in (("yes", "yes"), ("no", "no"))) + ".", "",
           "## Groups", "",
           "| manufacturer | model | series name | shells (s/mm2) | DW volumes | scheme by rule | median TE (ms) "
           f"| rounded TE range | participants | >= {P.MIN_GROUP} |", "|---|---|---|---|---|---|---|---|---|---|"]
    for g in groups:
        rng = f"{g['te_min']}-{g['te_max']}" if g["n"] >= k else f"<{k} participants"
        out.append(f"| {T(g['man'])} | {T(g['model'])} | {T(g['series'])} | {g['shells']} | {g['n_dw']} | {g['scheme']} | "
                   f"{g['te']:g} | {rng} | {C.cell(g['n'], k)} | {'yes' if g['n'] >= P.MIN_GROUP else 'no'} |")
    out += ["", "Scanner model as shown in the table: the spelling normalised for grouping (lower case, a leading «magnetom» removed, «_» and repeated "
            "spaces turned into one space; GROUPING_RULE.md section 8). Raw spellings merged into each group (participants; 1 to 4 read <5):", ""]
    for i, g in enumerate(groups, 1):
        out.append(f"- group {i} ({T(g['model'])}, {C.cell(g['n'], k)} participants): " + "; ".join(
            f"{T(name)} ({C.cell(n, k)})" for name, n in sorted(g["raw_models"].items(), key=lambda kv: (-kv[1], kv[0]))))
    out += ["", "## Tier", "", f"Groups with >= {P.MIN_GROUP} participants: {f['n_groups']}."]
    if f["n_groups"]:
        out += [f"Median TEs of those groups (ms): {', '.join(f'{x:g}' for x in f['tes'])}; distinct TE levels "
                f"{f['n_levels']}; span {f['span']:g} ms; participant-weighted mean {f['mean']:.1f} ms, SD {f['sd']:.2f} ms.", ""]
        out += [f"- {name}: {'pass' if ok else 'fail'}" for name, ok in f["checks"].items()]
        if f["pair"]:
            a, b = f["pair"]
            out += [f"- two-level contrast: {T(a['model'])} {a['te']:g} ms ({C.cell(a['n'], k)}) vs "
                    f"{T(b['model'])} {b['te']:g} ms ({C.cell(b['n'], k)})"]
        else:
            out += ["- two-level contrast: no qualifying pair"]
    out += ["", f"Tier {f['tier']}: {P.TIERS[f['tier']]}.", ""]
    return "\n".join(out)


def run(results, out, k: int = C.K_MIN) -> dict:
    recs, why = load_records(results)
    text = report(recs, why, k)
    C.write_group_report(text, out, results, keys=[s["_subject"] for s in recs])
    return dict(entered=len(recs), left_out=sum(why.values()), tier=P.feasibility(P.groups_of(recs))["tier"])


# ---------------------------------------------------------------- synthetic data and self test
def make_synthetic(results, plans=None) -> None:
    """Key folders like orchestrate.finish leaves them. plans: (manufacturer, model, series, software, te seconds, scheme in
    header or None, bvals, participants, with reverse series)."""
    plans = plans or [("Siemens", "Prisma", "Axial MB DTI PA (MSV21)", "syngo MR XA30", 0.071, None,
                       [0] * 5 + [500] * 6 + [1000] * 30 + [2000] * 60, 24, True),
                      ("Siemens", "Skyra", "Axial MB Level 2 dMRI PA (MSV25)", "syngo MR XA50", 0.091, None,
                       [0] * 5 + [500] * 6 + [1000] * 30 + [2000] * 60, 21, True),
                      ("Siemens", "Vida", "Axial MB Level 2 dMRI PA (MSV25)", "syngo MR XA50", 0.085, None,
                       [0] * 5 + [500] * 6 + [1000] * 30 + [2000] * 60, 3, False)]
    root, n = pathlib.Path(results), 0
    for man, model, series, sw, te, scheme, bv, count, rev in plans:
        for _ in range(count):
            n += 1
            d = root / f"{n * 7919 % 99991:05x}{n:03x}ab"
            d.mkdir(parents=True)
            sc = dict(Manufacturer=man, ManufacturersModelName=model, SeriesDescription=series, SoftwareVersions=sw,
                      EchoTime=te + (0.0002 * (n % 3)))
            if scheme:
                sc["DiffusionScheme"] = scheme
            (d / "main.json").write_text(json.dumps(sc))
            (d / "main.bval").write_text(" ".join(str(b) for b in bv))
            (d / "ready.json").write_text(json.dumps(dict(has_rev=rev, rev_polarity="sidecar" if rev else None,
                                                          has_t1=True, has_flair=True, te=round(te * 1000), batch="b")))
            (d / "session.json").write_text("{}")


def selftest() -> None:
    with tempfile.TemporaryDirectory() as td:
        res, share = pathlib.Path(td) / "results", pathlib.Path(td) / "share"
        res.mkdir()
        make_synthetic(res)
        info = run(res, share / "tier_summary.md")
        text = (share / "tier_summary.md").read_text()
        assert info == dict(entered=48, left_out=0, tier="B"), info
        assert "Tier B:" in text and re.search(r"prisma 71(\.\d)? ms \(24\) vs skyra 91(\.\d)? ms \(21\)", text), text
        assert "| Siemens | vida |" in text
        assert "<5 participants" in text and "| <5 |" in text, "small group masked"
    print("selftest passed: synthetic results folder gave tier B with the small group masked.")


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results", nargs="?")
    ap.add_argument("--out")
    ap.add_argument("--min-cell", type=int, default=C.K_MIN)
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args(argv)
    if a.selftest:
        selftest()
        return
    if not a.results or not a.out:
        ap.error("give the results folder and --out, or --selftest")
    try:
        info = run(a.results, a.out, a.min_cell)
    except SystemExit:
        raise
    except Exception as e:                                   # never echo the message: it may contain a path
        raise SystemExit(f"Stopped with an internal error of type {type(e).__name__}; nothing was written.") from None
    print(f"Tier summary written. entered {info['entered']}, left out {info['left_out']}, tier {info['tier']}.")


if __name__ == "__main__":
    main()
