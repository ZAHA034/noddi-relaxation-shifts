"""Analysis A: maps, inversions, consequences, readings, results assembly (PLAN_A 3.8-3.11, Section 5). Pure post-processing of the cell
JSON files written by a_jobs.job_cells; every number in A_results.json is computed here."""
from __future__ import annotations

import json
import pathlib

import numpy as np

import a_core as C

SUMMS = ("mean", "median", "window")
SUBS = ("sub-01", "sub-02", "sub-03")
MAIN_ARM, PRIMARY_SUMM = "G-50", "mean"


def load_cells(root) -> dict:
    out = {}
    for p in sorted(pathlib.Path(root).glob("*.json")):
        r = json.loads(p.read_text())
        out[(r["sub"], r["arm"], r["conv"], r["tag"], str(r["ti"]), int(r["draw"]))] = r
    return out


def cell_value(r: dict, summ: str) -> tuple[float, float, float]:
    """(T2in_hat, T2en_hat, Δ̂) summary of one cell."""
    if summ == "mean":
        return r["t2in"]["mean"], r["t2en"]["mean"], r["delta"]["mean"]
    if summ == "median":
        return r["t2in"]["median"], r["t2en"]["median"], r["delta"]["median"]
    w = r["window"]
    return w["t2in_mean"], w["t2en_mean"], w["delta_mean"]


def pvals(cells: dict, sub: str, arm: str, conv: str, tag: str, ti, summ: str) -> tuple[np.ndarray, float]:
    """Draw-averaged (T2in_hat, T2en_hat, Δ̂) of one participant and the Monte Carlo half-difference of the draws (max over outputs)."""
    a = C.ARMS.get(arm)
    draws = [d for d in range(a["draws"] if tag == "main" else 2) if (sub, arm, conv, tag, str(ti), d) in cells]
    if not draws:
        return np.full(3, np.nan), float("nan")
    v = np.array([cell_value(cells[(sub, arm, conv, tag, str(ti), d)], summ) for d in draws])
    mc = float(np.max(np.abs(v[0] - v[1])) / 2.0) if len(draws) == 2 else 0.0
    return v.mean(0), mc


def grid_maps(cells: dict, arm: str, conv: str, summ: str) -> dict:
    """F_{a,c}: planted (T2in*, T2en*) -> summaries, pooled (mean of participants) and per participant, over the 12 grid points."""
    per = {}
    mc = []
    for sub in SUBS:
        rows = []
        for ti in range(len(C.GRID12)):
            v, m = pvals(cells, sub, arm, conv, "main", ti, summ)
            rows.append(v)
            mc.append(m)
        per[sub] = np.array(rows)
    pooled = np.mean([per[s] for s in SUBS], axis=0)
    # pooled MC spread: the half difference of the participant-mean of the two draws
    mcp = []
    a = C.ARMS[arm]
    if a["draws"] == 2:
        for ti in range(len(C.GRID12)):
            d0 = np.mean([cell_value(cells[(s, arm, conv, "main", str(ti), 0)], summ) for s in SUBS], axis=0)
            d1 = np.mean([cell_value(cells[(s, arm, conv, "main", str(ti), 1)], summ) for s in SUBS], axis=0)
            mcp.append(float(np.max(np.abs(d0 - d1)) / 2))
    return dict(pooled=pooled, per=per, mc_spread=float(max(mcp)) if mcp else 0.0, mc_spread_per_participant=float(np.nanmax(mc)) if mc else 0.0)


def invert_all(cells: dict, arms_convs=None) -> dict:
    X = np.array(C.GRID12)
    out = {}
    for arm, a in C.ARMS.items():
        for conv in a["convs"]:
            for summ in SUMMS:
                if not all((s, arm, conv, "main", str(ti), 0) in cells for s in SUBS for ti in range(len(C.GRID12))):
                    continue
                gm = grid_maps(cells, arm, conv, summ)
                key = f"{arm}|{conv}|{summ}"
                ent = dict(pooled=C.invert_map(X, gm["pooled"][:, :2], gm["mc_spread"]), mc_spread=gm["mc_spread"],
                           per_participant={s: C.invert_map(X, gm["per"][s][:, :2], gm["mc_spread_per_participant"]) for s in SUBS},
                           map_pooled=gm["pooled"], map_per=gm["per"])
                out[key] = ent
    return out


# ── categories and reading words (3.10-3.11) ──────────────────────────────────
def participant_category(x, l19, l20m) -> str:
    return C.category(C.consequences(x[0], x[1], l19, l20m)["b"]["B_far"])


def reading_text(conv: str, pooled_sol: dict, per_p_sols: list, cons: dict, flags: dict) -> str:
    l19, l20m = cons["_l19"], cons["_l20m"]
    setting = {"T72": "the fitted fraction", "T0": "the relaxation-free fraction", "Tapp": "the apparent fraction"}[conv]
    xs = np.array([s["x"] for s in per_p_sols])
    x = pooled_sol["x"]
    flag_txt = []
    if not pooled_sol["inside"]:
        flag_txt.append("outside the grid (extrapolated)")
    not_reached = (not pooled_sol["reached"]) or (not all(s["reached"] for s in per_p_sols))
    if not_reached:
        flag_txt.append("not reached")
    if not flags.get("surrogate_adequate", True):
        flag_txt.append("surrogate inadequate")
    if not flags.get("confirmed", True):
        flag_txt.append("not confirmed")
    head = (f"Under AMICO fits of healthy young-adult voxel states with the extra-neurite diffusivity set from {setting}, Gong et al.'s estimation "
            f"at their scheme, TEs and SNR returned 82.5 and 52 ms for planted intra- and extra-neurite T2 of {x[0]:.1f} and {x[1]:.1f} ms "
            f"(participants {xs[:, 0].min():.1f}-{xs[:, 0].max():.1f} and {xs[:, 1].min():.1f}-{xs[:, 1].max():.1f} ms); reference B would then span "
            f"{cons['b']['B_near']:.3f} to {cons['b']['B_far']:.3f}, and the hyperintensity deficits (-1.124, -1.135)")
    cats = [participant_category(s["x"], l19, l20m) for s in per_p_sols]
    if not_reached or not flags.get("confirmed", True):
        tail = ": no category"
    elif len(set(cats)) > 1:
        tail = f": the category was participant-dependent ({', '.join(cats)})"
    else:
        tail = " would " + {"reaches": "lie within it", "beyond": "lie beyond it",
                            "between": "lie at its edge, within for one scanner and beyond for the other"}[cats[0]]
    return head + tail + ((" [" + "; ".join(flag_txt) + "]") if flag_txt else "") + "."


def category_of(sol_pooled: dict, per_p: list, flags: dict, cons: dict) -> str:
    """Category of one (arm, convention, summary) reading: 'no category' for not reached / not confirmed, participant-dependent if they disagree."""
    if not sol_pooled["reached"] or not all(s["reached"] for s in per_p) or not flags.get("confirmed", True):
        return "no category"
    cats = [participant_category(s["x"], cons["_l19"], cons["_l20m"]) for s in per_p]
    return cats[0] if len(set(cats)) == 1 else "participant-dependent (" + ", ".join(cats) + ")"


def build_results(cells: dict, controls: dict, counts: dict, anchor: dict | None, l19, l20m, conf_cells: dict | None, meta: dict) -> dict:
    inv = invert_all(cells)
    cons_cache = {}
    res = dict(meta=meta, counts=counts, controls=controls)
    # NLS-eq is not a stop control: its failure means the scipy reference implementation is the solver (PLAN_A 3.12)
    controls_failed = [k for k, v in controls.items() if k != "NLS-eq" and isinstance(v, dict) and v.get("pass_") is False]
    res["controls_failed"] = controls_failed
    # per-cell table
    res["cells"] = {f"{sub}|{arm}|{conv}|{tag}|t{ti}|d{d}": r for (sub, arm, conv, tag, ti, d), r in cells.items()}
    # recovery ratios and voxel-state check at (82.5, 52)
    ti_c = C.GRID12.index(C.CENTER)
    rec = {}
    for arm, a in C.ARMS.items():
        for conv in a["convs"]:
            vals = []
            for sub in SUBS:
                v, _ = pvals(cells, sub, arm, conv, "main", ti_c, "mean")
                vals.append(v)
            if np.isnan(np.array(vals)).any():
                continue
            v = np.mean(vals, axis=0)
            dstar = C.dr2_star(*C.CENTER)
            rec[f"{arm}|{conv}"] = dict(r_delta=float(v[2] / dstar), r_in=float(v[0] / C.CENTER[0]), r_en=float(v[1] / C.CENTER[1]), mean=v.tolist())
    res["recovery_ratios"] = rec
    vs = {}
    for conv in ("T72", "T0"):
        arrs = [cells[(s, "G-N", conv, "main", str(ti_c), 0)]["ndi_mean_by_te"] for s in SUBS if (s, "G-N", conv, "main", str(ti_c), 0) in cells]
        if arrs:
            m = np.mean(arrs, axis=0)
            vs[conv] = dict(ndi_te68=float(m[0]), ndi_te132=float(m[-1]), gong=[0.60, 0.71])
    res["voxel_state_check"] = vs
    # inversions, consequences, readings
    res["inversions"] = {}
    cat_table = {}
    for key, ent in inv.items():
        arm, conv, summ = key.split("|")
        sols = ent["pooled"]["solutions"]["82.5,52.0"]
        per_sol = [ent["per_participant"][s]["solutions"]["82.5,52.0"] for s in SUBS]
        cons = C.consequences(sols["x"][0], sols["x"][1], l19, l20m)
        cons["_l19"], cons["_l20m"] = l19, l20m
        cons_per = [C.consequences(s["x"][0], s["x"][1], l19, l20m) for s in per_sol]
        conf = confirmation(conf_cells, conv, arm, summ) if (arm == MAIN_ARM and summ == PRIMARY_SUMM and conf_cells) else None
        flags = dict(surrogate_adequate=ent["pooled"]["adequate"], confirmed=True if conf is None else conf["confirmed"])
        cat_table[(arm, conv, summ)] = category_of(sols, per_sol, flags, cons)
        tgt = {t: dict(pooled=ent["pooled"]["solutions"][t], per_participant={s: ent["per_participant"][s]["solutions"][t] for s in SUBS}) for t in ent["pooled"]["solutions"]}
        r = dict(pooled=ent["pooled"], per_participant=ent["per_participant"], targets=tgt, consequences_pooled={k: v for k, v in cons.items() if not k.startswith("_")},
                 consequences_per_participant=dict(zip(SUBS, [{k: v for k, v in c.items() if not k.startswith("_")} for c in cons_per])),
                 category=cat_table[(arm, conv, summ)], confirmation=conf, flags=flags,
                 map_pooled=ent["map_pooled"], map_per_participant=ent["map_per"])
        if arm == MAIN_ARM and summ == PRIMARY_SUMM and conv in ("T72", "T0"):
            r["reading"] = reading_text(conv, sols, per_sol, cons, flags)
        res["inversions"][key] = r
    # joint clause and final readings
    joint = []
    if controls_failed:
        res["reading_final"] = f"The controls failed ({', '.join(controls_failed)}); no reading."
    else:
        c72, c0 = cat_table.get((MAIN_ARM, "T72", PRIMARY_SUMM)), cat_table.get((MAIN_ARM, "T0", PRIMARY_SUMM))
        parts = []
        if c72 != c0:
            parts.append("the category depends on the tortuosity setting")
        diffs = sorted({f"{a}|{cv}" for (a, cv, sm), c in cat_table.items() if sm == PRIMARY_SUMM and a != MAIN_ARM and (MAIN_ARM, cv, sm) in cat_table
                        and c != cat_table[(MAIN_ARM, cv, sm)]})
        if diffs:
            parts.append(f"and on the noise level and scheme ({', '.join(diffs)})")
        sd = sorted({f"{sm}" for (a, cv, sm), c in cat_table.items() if a == MAIN_ARM and sm != PRIMARY_SUMM and cv in ("T72", "T0") and c != cat_table[(MAIN_ARM, cv, PRIMARY_SUMM)]})
        if sd:
            parts.append(f"and on the summary statistic ({', '.join(sd)})")
        joint = parts
        res["reading_final"] = dict(T72=res["inversions"].get(f"{MAIN_ARM}|T72|{PRIMARY_SUMM}", {}).get("reading"), T0=res["inversions"].get(f"{MAIN_ARM}|T0|{PRIMARY_SUMM}", {}).get("reading"),
                                    joint=" ".join(joint), anchor=anchor_clause(anchor))
    res["categories"] = {"|".join(k): v for k, v in cat_table.items()}
    res["joint_clause_parts"] = joint
    res["anchor"] = anchor
    return res


def confirmation(conf_cells: dict, conv: str, arm: str, summ: str) -> dict | None:
    """Pooled recovered means at x* must lie within 0.5 ms of (82.5, 52)."""
    vals = []
    for sub in SUBS:
        v, _ = pvals(conf_cells, sub, arm, conv, "conf", "conf", summ)
        vals.append(v)
    v = np.array(vals)
    if np.isnan(v).any():
        return None
    m = v.mean(0)
    return dict(pooled_recovered=[float(m[0]), float(m[1])], err=[float(m[0] - 82.5), float(m[1] - 52.0)],
                confirmed=bool(abs(m[0] - 82.5) <= 0.5 and abs(m[1] - 52.0) <= 0.5))


def anchor_clause(anchor: dict | None) -> str | None:
    if not anchor:
        return None
    r = anchor["results"]
    parts = []
    for conv in ("T0", "Tapp"):
        a = r.get(f"f0iso=0.0|{conv}")
        if a:
            parts.append(f"{conv}: {a['t2in_mean']:.1f} ± {a['t2in_sd']:.1f} and {a['t2en_mean']:.1f} ± {a['t2en_sd']:.1f} ms")
    return ("On Gong et al.'s own simulated voxel, AMICO with their estimation returned " + "; ".join(parts) + " against their 91.0 ± 1.7 and 57.6 ± 3.7 ms.")
