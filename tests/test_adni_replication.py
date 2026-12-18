"""Replication readings of plan section 19 (decomp/adni/replication.py) on the synthetic sessions of the 18-4 tests: the protocol filter,
E2 waived, the stratified bootstrap, the four readings and their label, and a report without keys or paths. Each check sits beside a
planted alternative that would make it fail."""
import importlib.util
import json
import math
import pathlib
import sys

import pytest

np = pytest.importorskip("numpy")
nib = pytest.importorskip("nibabel")
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "decomp" / "adni"))
import adni_common as C  # noqa: E402
import posthoc_checks as PC  # noqa: E402
import replication as RE  # noqa: E402

_sp = importlib.util.spec_from_file_location("t185", HERE / "test_adni_posthoc_checks.py")
TPC = importlib.util.module_from_spec(_sp)
_sp.loader.exec_module(TPC)
T = TPC.T


@pytest.fixture
def frozen(monkeypatch):
    monkeypatch.setattr(C.PL, "plan_frozen", lambda: True)


@pytest.fixture
def small(monkeypatch):
    monkeypatch.setattr(RE, "N_CORE", 10)
    monkeypatch.setattr(RE, "N_DEEP", 3)


def cohort(tmp_path, monkeypatch, lesion):
    monkeypatch.setattr(T, "lesion_of", lesion)
    c = T.make_cohort(tmp_path, "relax")
    TPC.add_csf_and_sidecar(c["res"])
    return c


def _sc(sess, **kv):
    p = sess / "main.json"
    sc = json.loads(p.read_text())
    sc.update(kv)
    p.write_text(json.dumps(sc))


def test_protocol_filter(tmp_path, monkeypatch):
    c = cohort(tmp_path, monkeypatch, lambda kind, i, nu: dict(nu=0.3 * nu))
    s = sorted(d for d in c["res"].iterdir() if d.is_dir() and not d.name.startswith("_"))
    assert RE.protocol_ok(s[0]) == (True, "prisma")
    _sc(s[0], ManufacturersModelName="Prisma_fit")
    assert RE.protocol_ok(s[0]) == (True, "prisma fit")
    _sc(s[1], ManufacturersModelName="Skyra")
    assert RE.protocol_ok(s[1]) == (False, "scanner model")
    _sc(s[2], EchoTime=0.091)
    assert RE.protocol_ok(s[2]) == (False, "echo time")
    (s[3] / "main.bval").write_text(" ".join(["0"] * 5 + ["1000"] * 40 + ["2000"] * 60))     # no 500 shell
    assert RE.protocol_ok(s[3]) == (False, "shells")
    (s[4] / "main.bval").write_text(" ".join(["0"] * 5 + ["500"] * 6 + ["1000"] * 20 + ["2000"] * 40))   # 66 volumes
    assert RE.protocol_ok(s[4]) == (False, "shells")


def test_stratified_bootstrap_is_deterministic_and_covers_the_mean():
    rng = np.random.default_rng(1)
    d = rng.normal(-1.4, 0.2, 60)
    cl = [f"c{i % 9}" for i in range(60)]
    st = ["prisma" if i % 3 else "prisma fit" for i in range(60)]
    a = RE.strat_boot_mean(d, cl, st, 0.95, boot=2000, seed=3)
    assert a == RE.strat_boot_mean(d, cl, st, 0.95, boot=2000, seed=3)
    assert a[0] < d.mean() < a[1] and a[1] - a[0] < 0.3


def test_strong_core_loss_agrees_and_relaxation_does_not(tmp_path, monkeypatch, frozen, small):
    loss = cohort(tmp_path / "loss", monkeypatch, lambda kind, i, nu: dict(nu=0.3 * nu))
    PC.session_stage(loss["res"])
    r = RE.analyse(loss["res"], boot=True)
    assert r["readings"]["J"]["value"] == "not reached" and r["readings"]["J"]["agrees"] is True
    assert r["readings"]["R1"]["agrees"] is True and r["readings"]["R1"]["value"] < r["readings"]["R1"]["limit"]
    assert r["readings"]["R3"]["agrees"] is None                       # four deep sessions: too few
    assert r["label"].startswith("S19-b")
    # E2 waived: the session without a reverse series is in the replication sample but not in the 18-5 group stage
    g = PC.group_stage(loss["res"], boot=False)["groups"][0]
    assert r["n_kept"] == g["n_kept"] + 1
    rel = cohort(tmp_path / "rel", monkeypatch, lambda kind, i, nu: dict(nu=nu, t2_en=T.T2_EN * 2.0))
    PC.session_stage(rel["res"])
    q = RE.analyse(rel["res"], boot=True)
    assert q["readings"]["J"]["value"] == "within prior" and q["readings"]["J"]["agrees"] is False
    assert q["readings"]["R1"]["agrees"] is False and q["label"].startswith("S19-c")


def test_too_few_and_the_report(tmp_path, monkeypatch, frozen, capsys):
    c = cohort(tmp_path, monkeypatch, lambda kind, i, nu: dict(nu=0.3 * nu))
    out = c["share"] / "replication.md"
    RE.main([str(c["res"]), "--out", str(out)])                        # default thresholds: 50 and 30 -> too few
    text = out.read_text()
    keys = [d.name for d in C.session_dirs(c["res"])]
    assert not C.report_problems(text, keys) and "syn_" not in text and str(c["res"]) not in text
    assert "S19-d: too few to read" in text and "| J | too few to read | not read |" in text
    assert "E2 waived" in text and "stratified by model" in text
    assert "Replication report written" in capsys.readouterr().out
    with pytest.raises(SystemExit):
        RE.main([str(c["res"]), "--out", str(c["res"] / "inside.md")])
    assert not (c["res"] / "inside.md").exists()


def test_band_limits_come_from_the_plan_band_and_scale_with_te():
    import adni_stats as S
    for te in (69.0, 71.0, 73.0):
        b = S.lesion_band(te)
        assert RE.band_limits(te) == (b["ref_b"], b["pure_max"])
    ref_b, pure = RE.band_limits(71.0)
    assert round(ref_b, 4) == -1.2214 and round(pure, 4) == -0.3541
    assert RE.band_limits(73.0)[0] == pytest.approx(ref_b * 73 / 71)


def test_r3_inside_outside_and_not_computed():
    assert RE.read_r3(-0.90, -0.70, 71.0) is True
    assert RE.read_r3(-1.30, -0.70, 71.0) is False           # lower end beyond the reference-B extreme
    assert RE.read_r3(-0.90, -0.30, 71.0) is False           # upper end above the smallest pure-lesion shift
    assert RE.read_r3(float("nan"), -0.7, 71.0) is None


def test_strata_change_the_interval_when_the_models_differ():
    d = np.array([-1.6] * 10 + [-1.2] * 10)
    cl = [f"c{i}" for i in range(10)] + [f"d{i}" for i in range(10)]
    st = ["prisma"] * 10 + ["prisma fit"] * 10
    lo_s, hi_s = RE.strat_boot_mean(d, cl, st, 0.95, boot=2000, seed=1)
    lo_u, hi_u = RE.strat_boot_mean(d, cl, ["x"] * 20, 0.95, boot=2000, seed=1)
    assert (hi_s - lo_s) < (hi_u - lo_u)                      # the model difference is kept fixed by the strata


def test_a_reading_that_cannot_be_computed_stops_and_gives_no_label(tmp_path, monkeypatch, frozen, small):
    c = cohort(tmp_path, monkeypatch, lambda kind, i, nu: dict(nu=0.3 * nu))
    PC.session_stage(c["res"])
    rows = PC.read_table(c["res"])
    for r in rows:
        r["tr_ms"] = ""                                       # no TR in any sidecar: the joint reading cannot be computed
    PC.write_table(c["res"], rows)
    with pytest.raises(SystemExit, match="could not be computed"):
        RE.analyse(c["res"])
    with pytest.raises(SystemExit, match="need the bootstrap"):
        RE.analyse(c["res"], boot=False)
    assert not (c["share"] / "replication.md").exists()
