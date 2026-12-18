"""End-to-end dry run on the synthetic cohort (tests/adni_dryrun.py): every step of the runbook as its own process, real FSL for the
registration, the stand-in for the WMH tools. Takes about four minutes (marked slow: -m "not slow" leaves it out). Skipped without FSL.
The cohort lives in a folder named synthetic_dryrun inside this tree and is removed afterwards."""
import json
import os
import pathlib
import shutil
import sys

import pytest

np = pytest.importorskip("numpy")
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "decomp" / "adni"))
import adni_analysis as A  # noqa: E402
import adni_common as C  # noqa: E402
import adni_dryrun as DR  # noqa: E402
import adni_stats as S  # noqa: E402

FSLDIR = os.environ.get("FSLDIR") or "/nonexistent"
pytestmark = [pytest.mark.slow, pytest.mark.skipif(not (pathlib.Path(FSLDIR) / "bin" / "flirt").exists(), reason="FSL not available")]
ROOT = HERE.parent / "synthetic_dryrun" / "pytest_run"


@pytest.fixture(scope="module")
def dry():
    shutil.rmtree(ROOT, ignore_errors=True)
    ROOT.parent.mkdir(exist_ok=True)
    out = DR.run(ROOT, n=64, workers=3, fsldir=FSLDIR)
    yield dict(out=out, truth=json.loads((ROOT / "truth.json").read_text()))
    shutil.rmtree(ROOT, ignore_errors=True)


@pytest.fixture
def synth_env(monkeypatch):
    monkeypatch.setenv(C.SYNTH_ENV, C.SYNTH_ENV_VALUE)
    monkeypatch.setattr(C.PL, "plan_frozen", lambda: False)                  # the real plan is not frozen: only the synthetic rule can pass


def test_every_step_ran_within_the_memory_cap(dry):
    t = dry["out"]["timings"]
    assert [x["step"][0] for x in t] == list("123456789") and all(x["rc"] == 0 for x in t)
    assert max(x["peak_mb"] for x in t) < 4096                                 # the work rule of this server for the tests: 4 GB


def test_the_share_folder_holds_only_checked_group_reports(dry):
    share = ROOT / "share"
    names = sorted(p.name for p in share.iterdir())
    assert names == sorted(["tier_summary.md", "wmh_register_summary.md", "roi_masks_summary.md", "dx_match_summary.md",
                            "qc_summary.md", "results.md"])
    for p in share.iterdir():
        text = p.read_text()
        assert not C.report_problems(text) and "syn_0" not in text
        assert "lowest" not in text and "highest" not in text                   # no minimum or maximum (plan 13)
    assert not list((ROOT / "results").glob("*.md"))                           # nothing group-level written into the data zone


def test_exclusions_match_the_planted_faults_in_order(dry, synth_env):
    res = A.results_stage(ROOT / "results", boot=False)
    planted = dry["truth"]["planted"]
    gone = {k for k, v in planted.items() if v["excluded"]}
    steps = {c: sum(n.values()) for c, _, n in res["steps"]}
    assert steps["start"] == 64
    for rule in ("E1", "E2", "E3", "E4", "E6"):
        want = sum(1 for v in planted.values() if rule in v["excluded"] and not any(r < rule for r in v["excluded"]))
        got = {c: n for c, n in steps.items()}
        order = ["start", "E1", "E2", "E3", "E4", "E5", "E6", "E7", "E8"]
        assert got[order[order.index(rule) - 1]] - got[rule] == want, (rule, got)
    assert steps["E8"] == 64 - len(gone)
    # the planted session with a 40 degree rotation is registered correctly (its cost is normal, so the cost rule does not flag it) but its
    # transform is larger than the rule allows: it leaves at E6 through the automatic limits; the eye-check list holds 20 random others
    flags = json.loads((ROOT / "results" / "_analysis" / "reg_flags.json").read_text())
    assert len(flags["random"]) == 20 and not set(flags["flagged"]) & set(flags["random"])
    assert all(k in planted and "E6" in planted[k]["excluded"] for k in dry["truth"]["bad_reg"])


def test_planted_effects_come_out_with_the_right_sign_and_size(dry, synth_env):
    res = A.results_stage(ROOT / "results", boot=True)
    g = res["groups"][0]
    f = g["families"]
    eff = dry["truth"]["effects"]
    assert res["positive_control"]["passed"] and g["label"] == "G1"
    # H2, H5 (NAWM, x): the planted group effects, recovered to within the sampling error
    assert f["H2"]["est"] == pytest.approx(eff["Dementia"]["x"], abs=0.05) and f["H2"]["reading"] == S.AGREE
    assert f["H5"]["est"] == pytest.approx(eff["MCI"]["x"], abs=0.05) and f["H5"]["reading"] == S.AGREE
    assert f["H4"]["est"] == pytest.approx(eff["Dementia"]["lf"], abs=0.12) and f["H4"]["reading"] == S.AGREE
    assert f["H6"]["est"] == pytest.approx(eff["MCI"]["lf"], abs=0.12)
    # H1, H3: the lesion contrast is attenuated by partial volume (voxels of 2 mm, WMH fraction cut 0.5): same sign, 50 to 100 % of the pure value
    pure_x = np.mean([np.log(0.4 / 0.6) - p["x_nawm"] for k, p in dry["truth"]["planted"].items() if not p["excluded"]])
    pure_f = np.mean([np.log(0.3 / 0.7) - p["lf_nawm"] for k, p in dry["truth"]["planted"].items() if not p["excluded"]])
    assert f["H1"]["reading"] == S.AGREE and 0.5 * abs(pure_x) < abs(f["H1"]["est"]) < 1.0 * abs(pure_x)
    assert f["H3"]["reading"] == S.AGREE and 0.5 * pure_f < f["H3"]["est"] < 1.05 * pure_f
    assert f["H1"]["lo"] < f["H1"]["est"] < f["H1"]["hi"] and "boot" in f["H1"]
    # the size reading: the Dementia contrast of -0.30 is above the diffuse reference at TE 71
    assert set(g["relaxation"]["H2"]["readings"]["size"].values()) == {"needs a larger relaxation difference than reported"}
    assert not any(s["flipped"] for s in g["sensitivity"])
    # no minimum, maximum or single value and small cells masked in the table text
    text = (ROOT / "share" / "results.md").read_text()
    assert "| <5 |" in text and "<5" in text


def test_the_synthetic_pass_does_not_open_the_real_stage(dry, monkeypatch):
    monkeypatch.setattr(C.PL, "plan_frozen", lambda: False)
    monkeypatch.delenv(C.SYNTH_ENV, raising=False)
    with pytest.raises(SystemExit):
        A.results_stage(ROOT / "results", boot=False)                          # without the variable the same folder is refused
    monkeypatch.setenv(C.SYNTH_ENV, C.SYNTH_ENV_VALUE)
    renamed = ROOT / "results" / "0a1b2c3d4e5f"
    (ROOT / "results" / "syn_0001").rename(renamed)                            # one real-looking key folder: refused again
    try:
        with pytest.raises(SystemExit):
            A.results_stage(ROOT / "results", boot=False)
    finally:
        renamed.rename(ROOT / "results" / "syn_0001")
