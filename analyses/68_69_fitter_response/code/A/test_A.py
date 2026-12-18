"""Code tests of analysis A (PLAN_A 7): no participant data (synthetic voxel states only).
Run: <env>/python -I -B test_A.py   (prints PASS/FAIL per test, exit code 1 on any failure)"""
from __future__ import annotations

import os
import pathlib
import shutil
import sys
import tempfile
import traceback

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import a_shim  # noqa: E402

a_shim.apply()

import numpy as np  # noqa: E402

import a_core as C  # noqa: E402
import e2_lib as L  # noqa: E402

LESION_PRED = "analyses/lesion_relaxation_values/lesion_pred.py"


def synth_base(n=400, seed=5):
    rng = np.random.default_rng(seed)
    d = rng.standard_normal((n, 3))
    d /= np.linalg.norm(d, axis=1, keepdims=True)
    odi = rng.uniform(0.05, 0.3, n)
    return dict(nu=rng.uniform(0.25, 0.9, n), f=rng.uniform(0.0, 0.15, n), S0=rng.uniform(300, 700, n), odi=odi,
                kappa=np.array([L.odi_to_kappa(o) for o in odi]), dirs=d)


def synth_bvecs(seed=1):
    rng = np.random.default_rng(seed)
    d = rng.standard_normal((60, 3))
    d /= np.linalg.norm(d, axis=1, keepdims=True)
    bval = np.r_[np.zeros(4), np.full(30, 700.0), np.full(30, 2000.0)]
    bvec = np.r_[np.zeros((4, 3)), d]
    return bval, bvec


# ── tests ─────────────────────────────────────────────────────────────────────────
def test_plan_hash():
    import hashlib
    p = a_shim.F / "PLAN_A.md"
    assert hashlib.sha256(p.read_bytes()).hexdigest() == C.PLAN_SHA256
    assert (a_shim.F / "PLAN_A.sha256").read_text().split()[0] == C.PLAN_SHA256


def test_seeds():
    assert C.noise_seed(1, 98, 1, 0) == [20261215, 1, 1, 98, 1, 0]
    assert C.nls_seed(2, 5, 0) == [20261215, 2, 2, 5, 0]
    s = np.ones((5, 10))
    a, b = C.rician(s, 0.1, 1, 98, 1, 0), C.rician(s, 0.1, 1, 98, 1, 0)
    assert np.array_equal(a, b)
    assert not np.array_equal(a, C.rician(s, 0.1, 1, 98, 1, 1))              # draw
    assert not np.array_equal(a, C.rician(s, 0.1, 1, 108, 1, 0))             # TE
    assert not np.array_equal(a, C.rician(s, 0.1, 2, 98, 1, 0))              # participant
    x0 = C.nls_start(1, 1, 0, 50)
    assert np.array_equal(x0, C.nls_start(1, 1, 0, 50)) and not np.array_equal(x0, C.nls_start(1, 5, 0, 50))
    assert x0[:, 0].min() >= 0 and x0[:, 0].max() <= 1 and abs(x0[:, 1]).max() <= 0.03
    # arm indices of Section 7
    assert [C.ARMS[a]["a_noise"] for a in ("G-50", "G-100", "W-Q")] == [1, 2, 4]
    assert [C.ARMS[a]["a_nls"] for a in ("G-50", "G-100", "W-Q", "G-N", "W-N")] == [1, 2, 4, 5, 6]
    assert (C.A_NLS_X, C.A_NLS_XM, C.A_NLS_Z, C.A_NLS_CONFIRM, C.A_NLS_ANCHOR, C.A_NOISE_CONFIRM, C.A_NOISE_ANCHOR) == (8, 9, 10, 11, 12, 11, 12)


def test_scheme_g():
    bval, bvec = synth_bvecs()
    bv, gv = C.scheme_g(bvec, bval)
    assert len(bv) == 93 and (bv == 0).sum() == 3 and [(bv == b).sum() for b in (1000, 2000, 3000)] == [30, 30, 30]
    assert np.allclose(gv[3:33], gv[63:93]) and np.allclose(gv[3:33], bvec[4:34] / np.linalg.norm(bvec[4:34], axis=1, keepdims=True))
    assert np.allclose(gv[33:63], bvec[34:64])
    u = np.unique(np.round(gv[3:], 8), axis=0)
    assert len(u) == 60


def test_nls_vec_vs_scipy():
    rng = np.random.default_rng(3)
    n = 300
    nu = rng.uniform(0.25, 0.9, n)
    dl = rng.uniform(-0.005, 0.012, n)
    f0 = C.expit(C.logit(nu) - 72 * dl)
    ndi = np.clip(C.ndi_model(f0, dl, C.TES) + rng.standard_normal((7, n)) * 0.003, 0.002, 0.998)
    x0 = C.nls_start(1, 1, 0, n)
    xs, ss = C.nls_scipy(ndi, C.TES, x0)
    xv, sv = C.nls_vec(ndi, C.TES, x0)
    assert (ss > 0).all() and (sv > 0).all()
    assert np.mean(np.abs(xs[:, 1] - xv[:, 1]) <= 1e-8) >= 0.995, np.max(np.abs(xs[:, 1] - xv[:, 1]))


def test_X_and_Xm():
    import a_jobs
    base = synth_base(500)
    for t in C.GRID12:
        r = a_jobs.x_check(base, 1, t)
        assert r["pass_"], (t, r)
        assert r["median_abs_delta"] <= 1e-6 and r["median_abs_t2in"] <= 0.01
    m = a_jobs.x_check(base, 1, C.CENTER, swap=True)
    assert (not m["pass_"]) and m["mean_delta"] * C.dr2_star(*C.CENTER) < 0, m


def test_X_can_fail_on_planted_fault():
    """X's comparison must see a wrong Eq. [12] (T2in off by 10 %): generator fault, criterion fails."""
    import a_jobs
    base = synth_base(300)
    ndi, fwf, sb0 = a_jobs.exact_apparent(base, C.CENTER, "G")
    est = C.estimate(ndi, fwf, sb0 * np.exp(-0.02 * (np.array(C.TES)[:, None] - 98.0)), C.TES, C.nls_start(1, 8, 0, 300))
    assert np.median(np.abs(est["t2in"][est["valid"]] - 82.5)) > 0.01


def test_Z_no_decay():
    import a_jobs
    base = synth_base(500)
    ndi = base["nu"]
    r = a_jobs.z_stats(base, 1, ndi, base["f"], base["S0"] * (1 - base["f"]))
    assert r["median_abs_delta"] <= 1e-5 and r["p99_abs_delta"] <= 1e-4, r


def test_estimate_validity():
    n = 6
    ndi = np.tile(np.array([0.5, 0.5, 0.0005, 0.5, 0.5, 0.5]), (7, 1))
    ndi[3, 3] = 0.9995                           # one TE outside (0.001, 0.999)
    fwf = np.full((7, n), 0.05)
    fwf[:, 4] = 1.0                              # Eq. [12] argument 0
    sb0 = np.tile(100.0 * np.exp(-(np.array(C.TES, float) - 72.0) / 80.0)[:, None], (1, n))
    est = C.estimate(ndi, fwf, sb0, C.TES, C.nls_start(1, 1, 0, n))
    assert list(est["valid"][:5]) == [True, True, False, False, False] and est["reasons"]["ndi_window"] == 2 and est["reasons"]["eq12_arg"] >= 1


def test_inversion_known_quadratic():
    X = np.array(C.GRID12)
    A = np.array([[0.4, 0.0], [0.0, 0.3]])
    def Fm(x):
        a = x - np.array([82.5, 52.0])
        return 82.5 + 0.97 * a[..., 0] + 0.002 * a[..., 1] * a[..., 0] / 10 + 1.0, 52 + 0.5 * a[..., 1] + 0.01 * a[..., 1] ** 2 / 5 - 0.1 * a[..., 0] - 0.7
    Y = np.c_[Fm(X)]
    inv = C.invert_map(X, Y, 0.0)
    assert max(inv["rms"]) < 1e-9 and inv["adequate"]
    sol = inv["solutions"]["82.5,52.0"]
    got = np.array(Fm(np.array(sol["x"])))
    assert np.allclose(got, [82.5, 52.0], atol=1e-6) and sol["reached"]
    # outside the grid flag: a target that needs T2in* beyond 95
    inv2 = C.invert_map(X, Y, 0.0, targets=((110.0, 52.0),))
    s2 = list(inv2["solutions"].values())[0]
    assert not s2["inside"] or s2["x"][0] <= 95


def test_inversion_flags():
    X = np.array(C.GRID12)
    Y = np.c_[X[:, 0] * 0.01 + 60, X[:, 1] * 0.01 + 50] + np.random.default_rng(1).standard_normal((12, 2)) * 2.0     # noisy: surrogate inadequate
    inv = C.invert_map(X, Y, 0.0)
    assert not inv["adequate"]
    sol = inv["solutions"]["82.5,52.0"]
    assert not sol["reached"]                    # F1 is about 60.7 (plus noise): the target 82.5 is not reached


def test_K():
    l19, l20, sha = C.load_lesion_constants(LESION_PRED)
    assert sha.startswith("f45eddaf") and len(l19) == 5
    b = C.b_values(*C.CENTER, l19, (l20[0][0], l20[1][0]))
    got = [b["B_near"], b["B_far"], b["L20_mean"], b["longer_en"]["near"], b["longer_en"]["far"], b["longer_both"]["near"], b["longer_both"]["far"]]
    exp = [-0.70, -1.22, -1.03, -0.58, -1.10, -0.66, -1.18]
    assert all(abs(g - e) <= 0.005 for g, e in zip(got, exp)), got
    k = L.control_K()
    assert abs(k["values"]["P5"] + 0.698) <= 0.0006 and abs(k["values"]["P6"] + 1.221) <= 0.0006
    bad = tempfile.mkdtemp(dir=str(a_shim.WORK_A))
    try:
        shutil.copy(LESION_PRED, bad + "/lesion_pred.py")
        with open(bad + "/lesion_pred.py", "a") as fh:
            fh.write("\n# changed\n")
        try:
            C.load_lesion_constants(bad + "/lesion_pred.py")
            raise AssertionError("hash check did not fire")
        except RuntimeError:
            pass
    finally:
        shutil.rmtree(bad, ignore_errors=True)


def test_RD_classifier():
    cases = [(-1.1349, "between"), (-1.135, "reaches"), (-1.1241, "between"), (-1.124, "between"), (-1.1239, "beyond"), (-1.3, "reaches"), (-0.9, "beyond")]
    for v, w in cases:
        assert C.category(v) == w, (v, C.category(v), w)
    assert C.category_over_participants(["reaches"] * 3) == "reaches"
    assert C.category_over_participants(["reaches", "beyond", "reaches"]).startswith("participant-dependent")


def _sol(x, reached=True, inside=True):
    return dict(x=list(x), err=[0.0, 0.0], reached=reached, inside=inside, where="inside" if inside else "outside the grid (extrapolated)")


def test_RD_reading():
    import a_summary as S
    l19, l20, _ = C.load_lesion_constants(LESION_PRED)
    l20m = (l20[0][0], l20[1][0])
    sol = _sol((80.0, 50.0))
    cons = C.consequences(*sol["x"], l19, l20m)
    cons["_l19"], cons["_l20m"] = l19, l20m
    txt = S.reading_text("T72", sol, [sol] * 3, cons, dict(surrogate_adequate=True, confirmed=True))
    assert "the fitted fraction" in txt and ("lie within it" in txt or "lie beyond it" in txt or "lie at its edge" in txt) and "[" not in txt.split("hyperintensity")[1]
    txt2 = S.reading_text("T0", _sol((80.0, 50.0), inside=False), [sol] * 3, cons, dict(surrogate_adequate=False, confirmed=True))
    assert "outside the grid (extrapolated)" in txt2 and "surrogate inadequate" in txt2 and "the relaxation-free fraction" in txt2
    txt3 = S.reading_text("T72", sol, [sol, _sol((80, 50), reached=False), sol], cons, dict(surrogate_adequate=True, confirmed=True))
    assert "not reached" in txt3 and "no category" in txt3
    txt4 = S.reading_text("T72", sol, [sol] * 3, cons, dict(surrogate_adequate=True, confirmed=False))
    assert "not confirmed" in txt4 and "no category" in txt4
    cats = [S.participant_category(x, l19, l20m) for x in ((70.0, 40.0), (95.0, 60.0), (82.5, 52.0))]
    assert len(cats) == 3 and all(c in ("reaches", "between", "beyond") for c in cats)
    # participant disagreement
    txt5 = S.reading_text("T72", sol, [_sol((70.0, 40.0)), _sol((95.0, 60.0)), _sol((82.5, 52.0))], cons, dict(surrogate_adequate=True, confirmed=True))
    assert ("participant-dependent" in txt5) or len(set(S.participant_category(x, l19, l20m) for x in ((70.0, 40.0), (95.0, 60.0), (82.5, 52.0)))) == 1


def _toy_cells(offs=(0.0, 0.3, -0.2), with_conf=False):
    """Synthetic cell records from a known smooth map: T2in_hat = 82.5 + 0.9 a + 2, T2en_hat = 52 + 0.8 b + 1.5 (+ participant offset)."""
    cells = {}
    for pi, sub in enumerate(("sub-01", "sub-02", "sub-03")):
        for arm, a in C.ARMS.items():
            for conv in a["convs"]:
                for ti, (xi, xe) in enumerate(C.GRID12):
                    for d in range(a["draws"]):
                        ti_in = 82.5 + 0.9 * (xi - 82.5) + 2.0 + offs[pi] + 0.05 * d * (1 if arm == "G-50" else 0)
                        ti_en = 52.0 + 0.8 * (xe - 52.0) + 1.5 + offs[pi] - 0.05 * d
                        cells[(sub, arm, conv, "main", str(ti), d)] = dict(sub=sub, arm=arm, conv=conv, tag="main", ti=ti, draw=d,
                            t2in=dict(mean=ti_in, median=ti_in, sd=1.0, n=100), t2en=dict(mean=ti_en, median=ti_en, sd=1.0, n=100),
                            delta=dict(mean=1 / ti_en - 1 / ti_in, median=1 / ti_en - 1 / ti_in, sd=0.001, n=100),
                            window=dict(t2in_mean=ti_in, t2en_mean=ti_en, delta_mean=1 / ti_en - 1 / ti_in), ndi_mean_by_te=[0.6 + 0.01 * k for k in range(7)])
    return cells


def test_summary_synthetic():
    import a_summary as S
    l19, l20, _ = C.load_lesion_constants(LESION_PRED)
    l20m = (l20[0][0], l20[1][0])
    cells = _toy_cells()
    res = S.build_results(cells, {"K": dict(pass_=True)}, {}, None, l19, l20m, None, {})
    r = res["inversions"]["G-50|T72|mean"]
    x = r["pooled"]["solutions"]["82.5,52.0"]["x"]
    a = (82.5 - 2.0 - 0.1 - 0.0) / 1.0
    assert abs(x[0] - (82.5 + (82.5 - 2.0 - 82.5 - 0.0333) / 0.9)) < 0.2 and abs(x[1] - (52.0 + (52.0 - 1.5 - 52.0 - 0.0333) / 0.8)) < 0.2, x
    assert r["pooled"]["adequate"] and r["pooled"]["solutions"]["82.5,52.0"]["inside"] and r["category"] in ("reaches", "between", "beyond")
    assert "reading" in r and "Gong et al." in r["reading"]
    assert set(res["inversions"]) >= {"G-50|T72|mean", "G-50|T0|median", "W-Q|T72|window", "G-N|Tapp|mean", "G-100|T72|mean"}
    assert res["recovery_ratios"]["G-N|T72"]["r_in"] > 0
    # a failed control replaces the reading
    res2 = S.build_results(cells, {"K": dict(pass_=False)}, {}, None, l19, l20m, None, {})
    assert res2["reading_final"] == "The controls failed (K); no reading."
    # a participant offset large enough to move one participant outside the grid / category: category rule
    cells3 = _toy_cells(offs=(0.0, 0.0, 12.0))
    res3 = S.build_results(cells3, {}, {}, None, l19, l20m, None, {})
    assert res3["inversions"]["G-50|T72|mean"]["pooled"]["solutions"]["82.5,52.0"]["x"] != x


def test_confirmation_rule():
    import a_summary as S
    cc = {}
    for sub in ("sub-01", "sub-02", "sub-03"):
        for d in (0, 1):
            cc[(sub, "G-50", "T72", "conf", "conf", d)] = dict(sub=sub, arm="G-50", conv="T72", tag="conf", ti="conf", draw=d,
                t2in=dict(mean=82.6, median=82.6, sd=1, n=9), t2en=dict(mean=52.2, median=52.2, sd=1, n=9), delta=dict(mean=0.007, median=0.007, sd=1, n=9),
                window=dict(t2in_mean=82.6, t2en_mean=52.2, delta_mean=0.007))
    assert S.confirmation(cc, "T72", "G-50", "mean")["confirmed"]
    for k in cc:
        cc[k]["t2en"]["mean"] = 52.8
    assert not S.confirmation(cc, "T72", "G-50", "mean")["confirmed"]


def test_full_size_counts():
    """The cell list of the full run: 78 jobs, 2,730 fits (3 participants x 13 truth points x 7 TEs x 10 series, PLAN_A 4); voxel files only at the centre."""
    import a_run as R
    tasks = R.cell_tasks(set())
    assert len(tasks) == 3 * 13 * 2
    n_fit = n_cells = 0
    for fn, kw in tasks:
        for sp in kw["specs"]:
            d = len(sp.get("draws", range(C.ARMS[sp["arm"]]["draws"])))
            n_fit += 7 * d
            n_cells += d
    assert n_fit == 2730 and n_cells == 390, (n_fit, n_cells)
    import a_jobs
    keys = {str(a_jobs.cell_path(kw["sub"], sp["arm"], sp["tag"], sp["conv"], sp["ti"], d)) for fn, kw in tasks for sp in kw["specs"]
            for d in range(C.ARMS[sp["arm"]]["draws"])}
    assert len(keys) == 390, len(keys)                      # every cell has its own file (arm, convention, truth, draw, participant)
    vox = [sp for fn, kw in tasks for sp in kw["specs"] if sp["save_vox"]]
    assert len(vox) == 3 * 4 and all(tuple(sp["truth"]) == C.CENTER for sp in vox)
    d = R.cell_tasks({"W-Q", "G-100", "G-N:Tapp"})
    assert sum(7 * len(sp.get("draws", range(C.ARMS[sp["arm"]]["draws"]))) for fn, kw in d for sp in kw["specs"]) == 3 * 13 * 7 * 7


def test_mode_glue_on_temp_work():
    """mode_invert and mode_summary end to end on a temporary work folder with toy cell files, controls, anchor and voxel files."""
    import json as J2
    import a_run as R
    tmp = pathlib.Path(tempfile.mkdtemp(dir=str(a_shim.WORK_A)))
    old = (R.WORK, R.CTL, a_shim.OUT_F)
    try:
        R.WORK, R.CTL, a_shim.OUT_F = tmp, tmp / "controls", tmp / "out"
        (tmp / "cells").mkdir(), R.CTL.mkdir(), (tmp / "vox").mkdir()
        cells = _toy_cells()
        for (sub, arm, conv, tag, ti, d), r in cells.items():
            r = dict(r)
            r["truth"] = list(C.GRID12[int(ti)])
            (tmp / "cells" / f"{sub}__{arm}__{tag}__{conv}__t{ti}__d{d}.json").write_text(J2.dumps(r))
        for sub in ("sub-01", "sub-02", "sub-03"):
            np.savez(tmp / "vox" / f"{sub}__G-50__main__T72__t6__d0.npz", delta=np.zeros(3), t2in=np.ones(3), t2en=np.ones(3), valid=np.ones(3, bool))
        (R.CTL / "K.json").write_text(J2.dumps(dict(pass_=True)))
        (R.CTL / "counts.json").write_text(J2.dumps({"sub-01": dict(n_Vprime=5)}))
        (R.CTL / "NLS-eq.json").write_text(J2.dumps(dict(pass_=False)))          # not a stop control
        (tmp / "anchor.json").write_text(J2.dumps(dict(results={"f0iso=0.0|T0": dict(t2in_mean=90.0, t2in_sd=2.0, t2en_mean=57.0, t2en_sd=5.0),
                                                           "f0iso=0.0|Tapp": dict(t2in_mean=91.0, t2in_sd=2.4, t2en_mean=58.0, t2en_sd=3.7)})))
        inv = R.mode_invert()
        assert set(inv) == {"T72", "T0"} and inv["T72"]["reached"] and inv["T72"]["inside"]
        # confirmation cells at x*
        for sub in ("sub-01", "sub-02", "sub-03"):
            for conv in ("T72", "T0"):
                for d in (0, 1):
                    rec = dict(sub=sub, arm="G-50", conv=conv, tag="conf", ti="conf", draw=d, t2in=dict(mean=82.6, median=82.6, sd=1, n=9), t2en=dict(mean=52.1, median=52.1, sd=1, n=9),
                               delta=dict(mean=0.007, median=0.007, sd=1, n=9), window=dict(t2in_mean=82.6, t2en_mean=52.1, delta_mean=0.007))
                    (tmp / "cells" / f"{sub}__G-50__conf__{conv}__tconf__d{d}.json").write_text(J2.dumps(rec))
        out = R.mode_summary()
        res = J2.loads((tmp / "out" / "A_results.json").read_text())
        assert out["controls_failed"] == [] and res["inversions"]["G-50|T72|mean"]["confirmation"]["confirmed"]
        assert isinstance(res["reading_final"], dict) and "Gong et al." in res["reading_final"]["T72"] and "Gong et al.'s own" in res["reading_final"]["anchor"]
        z = np.load(tmp / "out" / "A_voxels_sub-01.npz")
        assert "G-50|T72|d0|delta" in z.files
        assert all(not k.startswith("_") for k in res["inversions"]["G-50|T72|mean"]["consequences_pooled"])
    finally:
        R.WORK, R.CTL, a_shim.OUT_F = old
        shutil.rmtree(tmp, ignore_errors=True)


def test_mode_cells_listing():
    import a_run as R
    tasks = [t for t in R.cell_tasks(set()) if R.n_pending(t) > 0]
    tasks.sort(key=lambda t: (t[0] != "job_cells", -sum(1 for sp in t[1]["specs"] for _ in range(C.ARMS[sp["arm"]]["draws"]))))
    assert len(tasks) == 78 and len(tasks[0][1]["specs"]) >= len(tasks[-1][1]["specs"])


def test_C0_temp_copy():
    root = pathlib.Path(tempfile.mkdtemp(dir=str(a_shim.WORK_A)))
    try:
        (root / "d").mkdir()
        (root / "d" / "a.txt").write_text("alpha")
        (root / "b.txt").write_text("beta")
        m0 = C.manifest(root)
        os.chmod(root / "d" / "a.txt", 0o444), os.chmod(root / "b.txt", 0o444), os.chmod(root / "d", 0o555), os.chmod(root, 0o555)
        try:
            (root / "new.txt").write_text("x")
            raise AssertionError("write into read-only folder succeeded")
        except PermissionError:
            pass
        assert C.manifest(root) == m0
        os.chmod(root, 0o755), os.chmod(root / "d", 0o755), os.chmod(root / "d" / "a.txt", 0o644)
        (root / "d" / "a.txt").write_text("changed")
        m1 = C.manifest(root)
        assert m1 != m0 and {r[0] for r in m0} == {r[0] for r in m1}
    finally:
        os.chmod(root, 0o755)
        os.system(f"chmod -R u+w {root}")
        shutil.rmtree(root, ignore_errors=True)


def test_worker_paths_spawned():
    import multiprocessing as mp
    from concurrent.futures import ProcessPoolExecutor
    import a_jobs
    calib = str(a_shim.E2)
    ctx = mp.get_context("spawn")
    with ProcessPoolExecutor(max_workers=2, mp_context=ctx, max_tasks_per_child=1, initializer=a_shim.worker_init) as ex:
        res = [ex.submit(a_jobs.call, "job_test_paths", {}).result() for _ in range(2)]
        for r in res:
            for k in ("OUT", "WORK", "READ_LOG", "SEALED", "GATE_FILE", "DISK_LOG", "SYNTH_SRC"):
                assert calib not in r[k], (k, r[k])
                assert str(a_shim.F) in r[k], (k, r[k])
            assert r["N_PROC"] == 6 and r["MEM_LIMIT_MB"] == 24 * 1024 and r["disk_gate"] == "a_shim._disk_gate"
    # without the initializer (a fresh interpreter that imports e2_lib only) the calib paths come back: the test can fail
    import subprocess
    r = subprocess.run([sys.executable, "-I", "-B", "-c", f"import sys; sys.path.insert(0, {str(a_shim.E2CODE)!r}); import e2_lib; print(e2_lib.WORK)"],
                       capture_output=True, text=True)
    assert calib in r.stdout, r


def _raw_paths():
    sys.path.insert(0, str(a_shim.E2CODE))
    import e2_lib as L3
    return dict(WORK=str(L3.WORK))


def test_worker_disk_event_goes_to_A():
    """A worker's disk_event / disk_gate write to F/work/A/disk.log and never to the calib folder."""
    import multiprocessing as mp
    from concurrent.futures import ProcessPoolExecutor
    ctx = mp.get_context("spawn")
    before = (a_shim.E2 / "work" / "disk.log").stat().st_size
    with ProcessPoolExecutor(max_workers=1, mp_context=ctx, max_tasks_per_child=1, initializer=a_shim.worker_init) as ex:
        r = ex.submit(_worker_event).result()
    assert (a_shim.E2 / "work" / "disk.log").stat().st_size == before
    assert pathlib.Path(r["disk_log"]).parent == a_shim.WORK_A and pathlib.Path(r["disk_log"]).exists()


def _worker_event():
    import a_shim as s2
    s2.apply()
    import e2_lib as L4
    L4.disk_event(event="test_worker")
    L4.disk_gate("test")
    return dict(disk_log=str(L4.DISK_LOG))


def test_flat_fit_roundtrip_and_mutation():
    """AMICO on a flat (n,1,1) layout: D2-G-like synthetic round trip (NDI within 0.10 in logit, angle within 1 deg) and the dPar-unit mutation fails."""
    import a_jobs
    n = 150
    sb = synth_base(n, seed=11)
    bval, bvec = synth_bvecs()
    bv, gv = C.scheme_g(bvec, bval)
    comp = L.Comp(bv, gv)
    E_in = np.array([comp.e_in(sb["kappa"][i], sb["dirs"][i]) for i in range(n)])
    E_en = np.array([comp.e_en(sb["nu"][i], sb["kappa"][i], sb["dirs"][i]) for i in range(n)])
    sig = C.compose(sb["S0"], sb["f"], sb["nu"], E_in, E_en, comp.e_iso, 1.0, 1.0, 1.0)
    study = a_shim.WORK_A / "jobs" / f"test_flat_{os.getpid()}" / "job"
    fl = a_jobs.Flat(study, bv, gv, n)
    o = fl.fit(sig)
    dx = np.median(np.abs(C.logit(np.clip(o["NDI"], 1e-6, 1 - 1e-6)) - C.logit(sb["nu"])))
    ang = np.median(np.degrees(np.arccos(np.clip(np.abs(np.einsum("ij,ij->i", L.unit_dirs(o["DIR"]), sb["dirs"])), 0, 1))))
    assert dx <= 0.10 and ang <= 1.0, (dx, ang)
    # mutation: dPar given in mm²/s in the synthesis only
    dp = L.DPAR * 1e-3
    E_in_m = np.array([comp.e_in(sb["kappa"][i], sb["dirs"][i], dp) for i in range(n)])
    E_en_m = np.array([comp.e_en(sb["nu"][i], sb["kappa"][i], sb["dirs"][i], dp) for i in range(n)])
    sig_m = C.compose(sb["S0"], sb["f"], sb["nu"], E_in_m, E_en_m, comp.e_iso, 1.0, 1.0, 1.0)
    o2 = fl.fit(sig_m)
    dx2 = np.median(np.abs(C.logit(np.clip(o2["NDI"], 1e-6, 1 - 1e-6)) - C.logit(sb["nu"])))
    fl.cleanup()
    assert dx2 > 0.10, dx2


def test_signal_conventions():
    """T72 uses d⊥ from ν̂; T0 from ν0 = expit(logit ν̂ − 72 ΔR2*); Tapp from ν_k at TE_k (PLAN_A 3.3)."""
    nu = np.array([0.4, 0.6])
    d = C.dr2_star(70.0, 40.0)
    assert C.en_state("T72", 98.0, nu, 70.0, 40.0) is None
    assert np.allclose(C.en_state("T0", 98.0, nu, 70.0, 40.0), C.expit(C.logit(nu) - 72 * d))
    a_in, a_en, _ = C.atten(98.0, 70.0, 40.0)
    assert np.allclose(C.en_state("Tapp", 98.0, nu, 70.0, 40.0), nu * a_in / (nu * a_in + (1 - nu) * a_en))
    assert np.allclose(C.en_state("Tapp", 72.0, nu, 70.0, 40.0), nu)
    # NDI of Eq. [6] with f0 = ν0 equals ν_k
    nu0 = C.en_state("T0", 98.0, nu, 70.0, 40.0)
    assert np.allclose(C.ndi_model(nu0, np.full(2, d), [98.0])[0], C.en_state("Tapp", 98.0, nu, 70.0, 40.0))


def test_sigma_g_tissue_only():
    b = synth_base(200)
    s = C.sigma_g(b)
    a_in, a_en, _ = C.atten(98.0, 82.5, 52.0)
    ref = np.median(b["S0"] * (1 - b["f"]) * (b["nu"] * a_in + (1 - b["nu"]) * a_en)) / 50.0
    assert abs(s - ref) < 1e-12


def main():
    tests = [(k, v) for k, v in sorted(globals().items()) if k.startswith("test_") and callable(v)]
    fails = 0
    for name, fn in tests:
        try:
            fn()
            print(f"PASS {name}", flush=True)
        except Exception:                                   # noqa: BLE001
            fails += 1
            print(f"FAIL {name}\n{traceback.format_exc()}", flush=True)
    print(f"{len(tests) - fails} passed, {fails} failed of {len(tests)}", flush=True)
    sys.stdout.flush()
    os._exit(1 if fails else 0)


if __name__ == "__main__":
    main()
