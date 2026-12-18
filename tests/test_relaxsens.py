"""decomp/relaxsens: the sensitivity value, the intra-neurite b0 equation and the joint relaxation-only region. Each check sits beside a
planted alternative that would make it fail."""
import math
import pathlib
import sys

import pytest

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "decomp" / "relaxsens"))
import relaxsens as R  # noqa: E402

TE, TR = 71.0, 3400.0


@pytest.mark.parametrize("nc, npat, te, want", [(0.60, 0.57, 91, -1.36), (0.58, 0.54, 88, -1.85), (0.6277, 0.6223, 89, -0.26)])
def test_sensitivity_value_reproduces_table_1(nc, npat, te, want):
    d = R.logit(npat) - R.logit(nc)
    assert round(R.sensitivity(d, te), 2) == want
    assert round(R.sensitivity(d, te + 10), 2) != want          # a wrong TE would not reproduce the table


def test_t2en_equivalent_inverts_eq4():
    d = 71 * (1 / 120.0 - 1 / 52.0)                             # extra-neurite 52 -> 120 ms, intra unchanged
    assert R.t2en_equivalent(d, 71) == pytest.approx(120.0)
    assert R.t2en_equivalent(-71 / 52.0 - 0.1, 71) is None      # beyond the unlimited lengthening: no finite T2


def test_predict_is_eq4_and_eq6_of_the_signal_model():
    """Forward model written here: compartment signals with relaxation only; the module's (Delta, R_in) must match."""
    nu, c = 0.5, 0.95
    t2in_c, t2en_c, t2in_l, t2en_l = 82.5, 52.0, 63.5, 150.0
    s = lambda t2i, t2e, g: (g * nu * math.exp(-TE / t2i), g * (1 - nu) * math.exp(-TE / t2e))
    in_n, en_n = s(t2in_c, t2en_c, 1.0)
    in_l, en_l = s(t2in_l, t2en_l, c)
    delta = math.log(in_l / en_l) - math.log(in_n / en_n)
    d, rin = R.predict(t2in_c, t2en_c, t2in_l, t2en_l, c, TE)
    assert d == pytest.approx(delta)
    assert rin == pytest.approx(in_l / in_n)


def test_floor_values_of_the_design():
    assert [round(R.floor_single(TE, TR, t), 3) for t in (70.0, 82.5, 95.0)] == [0.667, 0.698, 0.722]
    assert round(R.floor_single(TE, TR, 95.0, "absolute"), 3) == 0.618      # the other convention is lower at 95 ms


def test_t1_factor_needed_for_lesion_cores():
    got = [R.t1_factor_needed(0.627, TE, TR, t, c) for t in (70.0, 82.5, 95.0) for c in (850.0, 1100.0)]
    assert min(got) == pytest.approx(1.86, abs=0.005) and max(got) == pytest.approx(2.73, abs=0.005)
    assert R.t1_factor_needed(0.80, TE, TR, 82.5, 1100.0) is None        # above the shortening alone: no T1 needed


def test_joint_region_cores_deep_and_planted_point():
    core = R.joint_region(-1.3858, 0.6300, TE, TR)
    assert core["ratio"]["status"] == "not reached"
    assert core["absolute"]["status"] == "outside prior only"
    assert core["absolute"]["closest"]["ratio"] > R.PRIOR["ratio_control"][1]
    assert core["lenient"] == "outside prior only"
    assert R.joint_region(-0.7789, 0.8568, TE, TR)["lenient"] == "within prior"
    assert R.joint_region(-1.0974, 0.7202, TE, TR)["lenient"] == "within prior"
    # a planted point that relaxation reaches inside the prior (the centre control values and the ratio corner)
    t2in_l, t2en_l = R.corner("ratio", 82.5, 52.0)
    c = R.PRIOR["pd_ratio"][0] * R.sat(1.56 * 1100.0, TR) / R.sat(1100.0, TR)
    d, rin = R.predict(82.5, 52.0, t2in_l, t2en_l, c, TE)
    assert R.joint_region(d + 1e-6, rin + 1e-6, TE, TR)["ratio"]["status"] == "within prior"
    assert R.joint_region(-3.0, 0.2, TE, TR)["lenient"] == "not reached"


def test_tissue_ratio_k_grid():
    assert R.tissue_ratio(0.177, 0.072, 1.0, 1.0) == pytest.approx((1 - 0.177) / (1 - 0.072))
    assert R.tissue_ratio(0.177, 0.072, 1.46, 1.46) > R.tissue_ratio(0.177, 0.072, 1.0, 1.0)    # heavier water: less tissue lost
    assert R.tissue_ratio(0.177, 0.072, 0.73, 3.9) < R.tissue_ratio(0.177, 0.072, 1.0, 1.0)     # k = 1 is not the worst case


def _brute_within(d_up, r_up, conv):
    """Dense search inside the prior (control intra-neurite T2 every 0.01 ms, every control ratio on a 0.01 grid, both control T1)."""
    for t1c in R.PRIOR["t1_control"]:
        c = R.PRIOR["pd_ratio"][0] * R.sat(R.PRIOR["t1_factor"][1] * t1c, TR) / R.sat(t1c, TR)
        for k in range(0, 2501):
            t = 70.0 + 0.01 * k
            for j in range(0, 81):
                ratio = 1.0 + 0.01 * j
                d, rin = R.predict(t, t / ratio, *R.corner(conv, t, t / ratio), c, TE)
                if d <= d_up and rin <= r_up:
                    return True
    return False


def test_joint_region_agrees_with_a_dense_search_near_the_boundary():
    import random
    rng = random.Random(7)
    pts = [(-1.4544, 0.7278)] + [(rng.uniform(-1.7, -1.0), rng.uniform(0.55, 0.85)) for _ in range(40)]
    for d_up, r_up in pts:
        got = R.joint_region(d_up, r_up, TE, TR)
        for conv in ("ratio", "absolute"):
            assert (got[conv]["status"] == "within prior") == _brute_within(d_up, r_up, conv), (d_up, r_up, conv)
    assert R.joint_region(float("nan"), 0.6, TE, TR)["lenient"] == "not computed"
