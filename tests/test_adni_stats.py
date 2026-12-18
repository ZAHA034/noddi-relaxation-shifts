"""adni_stats.py: OLS, CR1, bootstrap, readings and the relaxation sensitivity value, on arrays made here. Every check
can fail: a hand calculation, a coverage simulation, the plan's own numbers, and planted faults."""
import math
import pathlib
import sys

import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("scipy")
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "decomp" / "adni"))
import adni_constants as K  # noqa: E402
import adni_stats as S  # noqa: E402


def test_cr1_matches_a_hand_calculation_with_four_clusters():
    # clusters: A = [1, 2], B = [3], C = [5, 7], D = [4]; intercept only
    y = [1.0, 2.0, 3.0, 5.0, 7.0, 4.0]
    cl = ["A", "A", "B", "C", "C", "D"]
    n, g = 6, 4
    mean = sum(y) / n
    sums = {"A": (1 - mean) + (2 - mean), "B": 3 - mean, "C": (5 - mean) + (7 - mean), "D": 4 - mean}
    var = (g / (g - 1)) * ((n - 1) / (n - 1)) * sum(v * v for v in sums.values()) / n ** 2
    r = S.cr1(np.ones((n, 1)), y, cl)
    assert r["beta"][0] == pytest.approx(mean) and r["se"][0] == pytest.approx(math.sqrt(var), rel=1e-12)
    assert r["df"] == 3 and r["G"] == 4
    lo, hi = S.t_interval(mean, r["se"][0], r["df"], 0.975)
    assert hi - lo == pytest.approx(2 * 4.1765 * math.sqrt(var), rel=2e-4)          # t(0.9875, 3) = 4.1765


def test_cr1_regression_matches_an_independent_calculation():
    rng = np.random.default_rng(3)
    cl = np.repeat(np.arange(5), 6)
    x = rng.normal(size=30)
    y = 1.0 + 2.0 * x + rng.normal(size=30) + np.repeat(rng.normal(size=5), 6)
    X = np.column_stack([np.ones(30), x])
    r = S.cr1(X, y, cl)
    b = np.linalg.solve(X.T @ X, X.T @ y)
    u = y - X @ b
    bread = np.linalg.inv(X.T @ X)
    meat = sum(np.outer(X[cl == c].T @ u[cl == c], X[cl == c].T @ u[cl == c]) for c in range(5))
    v = (5 / 4) * (29 / 28) * bread @ meat @ bread
    assert np.allclose(r["beta"], b) and np.allclose(r["se"], np.sqrt(np.diag(v)))


def test_ci_covers_the_truth_at_the_nominal_rate_and_detects_an_effect():
    rng = np.random.default_rng(11)
    g, per = 12, 8
    cl = np.repeat(np.arange(g), per)
    cover, agree, disagree = 0, 0, 0
    for _ in range(1000):
        e = rng.normal(0, 0.3, g * per) + np.repeat(rng.normal(0, 0.1, g), per)
        r0 = S.mean_with_cr1(e, cl, K.CI_PRIMARY)                                    # truth 0
        cover += r0["lo"] <= 0 <= r0["hi"]
        r1 = S.mean_with_cr1(e - 0.25, cl, K.CI_PRIMARY)                              # truth -0.25
        rd = S.direction_reading(r1["lo"], r1["hi"], -1)
        agree += rd == S.AGREE
        disagree += rd == S.DISAGREE
    assert 0.96 <= cover / 1000 <= 0.99, cover
    assert agree / 1000 > 0.85 and disagree == 0, (agree, disagree)
    # planted fault: a wrong sign of the prediction turns the reading round
    assert S.direction_reading(-0.3, -0.1, +1) == S.DISAGREE


def test_nine_interval_cases_give_the_fixed_reading():
    cases = [((-0.3, -0.1), -1, S.AGREE), ((-0.3, -0.1), +1, S.DISAGREE), ((0.1, 0.3), +1, S.AGREE),
             ((0.1, 0.3), -1, S.DISAGREE), ((-0.1, 0.2), -1, S.UNDECIDED), ((-0.1, 0.2), +1, S.UNDECIDED),
             ((float("nan"), 0.2), -1, S.UNDECIDED), ((0.0, 0.2), +1, S.UNDECIDED), ((-0.2, 0.0), -1, S.UNDECIDED)]
    for (lo, hi), sign, want in cases:
        assert S.direction_reading(lo, hi, sign) == want, (lo, hi, sign)


def test_group_model_is_the_fixed_effect_model_and_ignores_the_wrong_columns():
    rng = np.random.default_rng(5)
    g, per = 6, 20
    cl = np.repeat(np.arange(g), per)
    dx = rng.choice([1, 2, 3], size=g * per, p=[0.5, 0.3, 0.2])
    age = rng.normal(0, 5, g * per)
    sex = rng.integers(0, 2, g * per)
    cen = np.repeat(rng.normal(0, 0.2, g), per)
    v = 0.5 + cen + 0.1 * age - 0.3 * (dx == 3) - 0.1 * (dx == 2) + 0.05 * sex + rng.normal(0, 0.05, g * per)
    out = S.group_contrasts(v, dx, age, sex, cl, level=0.95)
    assert out["Dementia"]["est"] == pytest.approx(-0.3, abs=0.03) and out["MCI"]["est"] == pytest.approx(-0.1, abs=0.03)
    # Frisch-Waugh: the same slopes by demeaning inside every centre
    Z = np.column_stack([(dx == 2), (dx == 3), age, sex]).astype(float)
    Zd, vd = Z.copy(), v.copy()
    for c in range(g):
        m = cl == c
        Zd[m] -= Z[m].mean(0)
        vd[m] -= v[m].mean()
    b = np.linalg.solve(Zd.T @ Zd, Zd.T @ vd)
    assert out["MCI"]["est"] == pytest.approx(b[0]) and out["Dementia"]["est"] == pytest.approx(b[1])
    # planted fault: without the centre effects the estimate moves when the groups are unbalanced across centres
    dx2 = dx.copy()
    dx2[cl >= 3] = np.where(rng.random((cl >= 3).sum()) < 0.7, 3, 1)
    v2 = 0.5 + cen * 3 - 0.3 * (dx2 == 3) + rng.normal(0, 0.05, g * per)
    with_fe = S.group_contrasts(v2, dx2, age * 0, sex * 0, cl)["Dementia"]["est"]
    no_fe = S.group_contrasts(v2, dx2, age * 0, sex * 0, cl, centre_fe=False)["Dementia"]["est"]
    assert abs(with_fe + 0.3) < 0.03 and abs(no_fe + 0.3) > abs(with_fe + 0.3)


def test_bootstrap_is_reproducible_by_seed_and_close_to_cr1():
    rng = np.random.default_rng(1)
    g, per = 15, 10
    cl = np.repeat(np.arange(g), per)
    d = -0.2 + rng.normal(0, 0.2, g * per) + np.repeat(rng.normal(0, 0.05, g), per)
    a = S.bootstrap_mean(d, cl, 0.975, boot=2000, seed=K.SEED)
    b = S.bootstrap_mean(d, cl, 0.975, boot=2000, seed=K.SEED)
    c = S.bootstrap_mean(d, cl, 0.975, boot=2000, seed=K.SEED + 1)
    assert a == b and a != c
    r = S.mean_with_cr1(d, cl, 0.975)
    assert abs(a[0] - r["lo"]) < 0.03 and abs(a[1] - r["hi"]) < 0.03
    # the default draws are the plan's BOOT with the plan's SEED
    assert S.bootstrap_mean.__defaults__ == (None, None) and K.BOOT == 10000 and K.SEED == 8141


def test_group_bootstrap_brackets_the_estimate_and_is_reproducible():
    rng = np.random.default_rng(2)
    g, per = 8, 25
    cl = np.repeat(np.arange(g), per)
    dx = rng.choice([1, 2, 3], size=g * per, p=[0.5, 0.3, 0.2])
    v = 0.4 - 0.2 * (dx == 3) + np.repeat(rng.normal(0, 0.1, g), per) + rng.normal(0, 0.05, g * per)
    age, sex = rng.normal(0, 4, g * per), rng.integers(0, 2, g * per)
    est = S.group_contrasts(v, dx, age, sex, cl)["Dementia"]["est"]
    b1 = S.bootstrap_group(v, dx, age, sex, cl, 0.95, boot=600, seed=7)
    b2 = S.bootstrap_group(v, dx, age, sex, cl, 0.95, boot=600, seed=7)
    assert b1 == b2 and b1["Dementia"][0] < est < b1["Dementia"][1]


# ---- relaxation sensitivity value: the plan's own numbers


def test_reference_table_reproduces_the_plan_at_te_71():
    t = S.d_ref_table(71.0)
    plan = dict(diffuse_outer=-0.122, diffuse_both=-0.045, lesion_small=-0.698, lesion_large=-1.221, limit_both=-0.505,
                limit_outer=-1.365)
    for k, v in plan.items():
        assert t[k] == pytest.approx(v, abs=0.0035), (k, t[k])


def test_table_s11_values_of_the_manuscript_come_back():
    nu = K.NU_TRUE
    ex = lambda x: 1 / (1 + math.exp(-x))  # noqa: E731
    lg = math.log(nu / (1 - nu))
    ri, re_ = 1000 / K.T2_IN_MS, 1000 / K.T2_EN_MS
    want = {70: (-0.030, -0.011, 0.018), 80: (-0.033, -0.012, 0.021), 90: (-0.037, -0.014, 0.023), 100: (-0.041, -0.015, 0.025)}
    for te, (outer, both, inner) in want.items():
        base = ex(lg + te / 1000 * (re_ - ri))
        for (a, b), w in (((S.DIFFUSE, 1.0), outer), ((S.DIFFUSE, S.DIFFUSE), both), ((1.0, S.DIFFUSE), inner)):
            got = ex(lg + te / 1000 * (re_ - ri) + S.d_for_scaling(te, a, b)) - base
            assert got == pytest.approx(w, abs=0.0006), (te, a, b, got)


def test_manuscript_example_gives_five_percent_extra_neurite_lengthening():
    d = math.log(0.598 / 0.402) - math.log(0.618 / 0.382)            # apparent NDI 0.618 -> 0.598 at TE 90
    v = S.sensitivity_value(d, 90.0)
    assert v["outer_pct"] == pytest.approx(5.1, abs=0.05) and v["s"] == pytest.approx(d / 0.09)
    # planted fault: s must scale as 1 / TE (a TE in the wrong unit would break this)
    assert S.sensitivity_value(d, 45.0)["s"] == pytest.approx(2 * v["s"])


def test_no_lengthening_suffices_beyond_the_model_limits():
    te = 71.0
    lim_both, lim_out = te / 1000 * (1000 / 52 - 1000 / 82.5), te / 1000 * (1000 / 52)
    assert S.sensitivity_value(-0.5 * lim_both, te)["both_k"] is not None
    assert S.sensitivity_value(-1.01 * lim_both, te)["both_k"] is None
    assert S.sensitivity_value(-1.01 * lim_both, te)["outer_t2"] is not None            # outer alone still possible
    assert S.sensitivity_value(-1.01 * lim_out, te)["outer_t2"] is None and S.sensitivity_value(-1.01 * lim_out, te)["outer_pct"] is None


def test_bulk_equivalent_follows_the_manuscript_statements():
    # both compartments lengthened in one proportion: bulk T2 follows (almost exactly) that proportion
    for w in K.TE_RANGE_FOR_BULK:
        assert 8.5 < S.bulk_change_pct(1.0984, 1.0984, w) < 10.0
        outer = S.bulk_change_pct(1.0984, 1.0, w)
        assert 3.0 < outer < 4.6                                                       # manuscript: "by 3-4 %"
    # planted fault: lengthening the intra-neurite compartment alone is not the same as the extra-neurite one
    assert abs(S.bulk_change_pct(1.0, 1.0984, (10, 100)) - S.bulk_change_pct(1.0984, 1.0, (10, 100))) > 0.5
    # inverse: the factor on T2,en that gives a bulk change returns that change
    a = S.bulk_to_outer_scaling(3.5, (10, 100))
    assert S.bulk_change_pct(a, 1.0, (10, 100)) == pytest.approx(3.5, abs=1e-6)


def test_size_reading_nine_cases():
    # observed interval [lo, hi] (negative d); reference d_small .. d_large
    R = S.size_reading
    assert R(-0.30, -0.10, -0.35) == "could be explained by relaxation alone"
    assert R(-0.30, -0.10, -0.30) == "could be explained by relaxation alone"            # boundary: |ref| >= |far end|
    assert R(-0.30, -0.10, -0.05) == "needs a larger relaxation difference than reported"
    assert R(-0.30, -0.10, -0.20) == "cannot be decided at this precision"
    # a reference range: the small end is enough -> first; the large end is still too small -> second; else third
    assert R(-0.30, -0.10, -0.30, -1.2) == "could be explained by relaxation alone"
    assert R(-0.30, -0.10, -0.02, -0.08) == "needs a larger relaxation difference than reported"
    assert R(-0.30, -0.10, -0.05, -0.4) == "cannot be decided at this precision"
    # the same on the positive side and with the ends given in the other order
    assert R(0.10, 0.30, 0.35) == "could be explained by relaxation alone"
    assert R(-0.10, -0.30, -0.05) == "needs a larger relaxation difference than reported"


def test_reading_for_contrast_gives_a_size_only_when_the_direction_agrees():
    refs = {"outer": (-0.122, None)}
    assert S.reading_for_contrast(-0.10, -0.03, -1, refs)["size"]["outer"].startswith("could be explained")
    assert S.reading_for_contrast(0.05, 0.2, -1, refs)["size"] == {}
    assert S.reading_for_contrast(-0.2, 0.05, -1, refs)["direction"] == S.UNDECIDED


def test_alternative_control_assumptions_change_the_value():
    a = S.alt_assumptions(-0.05, 71.0)
    base = S.sensitivity_value(-0.05, 71.0)
    assert set(a) == {"T2in=70", "T2in=95"} and a["T2in=70"]["outer_pct"] != base["outer_pct"]


def test_ucd_agreement_detects_a_planted_relation_and_a_planted_break():
    rng = np.random.default_rng(0)
    ref = rng.lognormal(1.0, 0.8, 200)
    good = S.ucd_agreement(ref * rng.lognormal(0, 0.1, 200), ref)
    bad = S.ucd_agreement(rng.permutation(ref), ref)
    assert good["rho"] > 0.9 and good["ccc_log"] > 0.9 and abs(good["ratio_median"] - 1) < 0.1
    assert abs(bad["rho"]) < 0.3


def test_logit_clips():
    assert S.logit(0.0) == pytest.approx(math.log(1e-4 / (1 - 1e-4))) and S.logit(1.0) == pytest.approx(-S.logit(0.0))
