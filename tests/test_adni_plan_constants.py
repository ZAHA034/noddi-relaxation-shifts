"""The plan's «fixed analysis values» line against the code constants, the open author choices, and the guard of the synthetic dry run."""
import pathlib
import sys

import pytest

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "decomp" / "adni"))
import adni_common as C  # noqa: E402
import adni_constants as K  # noqa: E402

PLAN = K.find_plan()


@pytest.mark.skipif(PLAN is None, reason="the plan file is neither next to the code nor in the review folder")
def test_plan_line_equals_the_code_constants():
    line = K.plan_line()
    assert line, "the plan has no constants line"
    assert K.mismatches(line) == []


def test_a_changed_value_on_either_side_is_found():
    text = "분석 고정 값: " + " · ".join(f"{k}={v}" for k, v in K.PLAN_CONSTANTS.items())
    assert K.mismatches(K.parse_line(text)) == []
    assert K.mismatches(K.parse_line(text.replace("RIM_MM=3 ", "RIM_MM=4 "))) == ["RIM_MM"]
    assert K.mismatches(K.parse_line(text.replace(" · K_CELL=5", ""))) == ["K_CELL"]           # a constant dropped from the plan
    assert K.mismatches(K.parse_line(text + " · NEW_ONE=1")) == ["NEW_ONE"]                     # a constant the code does not know
    assert K.mismatches(K.parse_line(text + " · WMH_MODE=union")) == []                         # the open choices are allowed


def test_the_plan_numbers_are_the_documented_ones():
    assert (K.SEGCSVD_THR, K.TRUENET_THR, K.TRUENET_LIBERAL_THR, K.RIM_MM, K.RIM_SENS_MM, K.PV_MM) == (0.35, 0.5, 0.1, 3, 6, 10)
    assert (K.F_WMH, K.F_WMH_CORE, K.F_NAWM, K.F_CSF_MAX, K.MIN_WMH_VOX, K.MIN_NAWM_VOX) == (0.5, 0.9, 0.9, 0.1, 10, 1000)
    assert (K.T2_IN_MS, K.T2_EN_MS, K.CI_PRIMARY, K.CI_SECONDARY, K.BOOT, K.SEED) == (82.5, 52, 0.975, 0.9875, 10000, 8141)
    assert K.DX_WINDOW_DAYS == 90


def test_the_open_choices_stop_the_program_until_they_are_written(tmp_path):
    bare = tmp_path / "plan.md"
    bare.write_text("분석 고정 값: RIM_MM=3\n", encoding="utf-8")
    for fn in (K.wmh_mode, K.reg_method):
        with pytest.raises(SystemExit):
            fn(bare)
    bare.write_text("분석 고정 값: RIM_MM=3 · WMH_MODE=union · REG_METHOD=normmi+bbr\n", encoding="utf-8")
    assert K.wmh_mode(bare) == "union" and K.reg_method(bare) == "normmi+bbr"
    bare.write_text("분석 고정 값: WMH_MODE=both\n", encoding="utf-8")
    with pytest.raises(SystemExit):
        K.wmh_mode(bare)
    with pytest.raises(SystemExit):
        K.liberal_thr("liberal-segcsvd", bare)                                  # needs its own number in the line
    bare.write_text("분석 고정 값: SEGCSVD_LIBERAL_THR=0.15\n", encoding="utf-8")
    assert K.liberal_thr("liberal-segcsvd", bare) == 0.15 and K.liberal_thr("liberal-truenet") == 0.1


def test_the_choice_cannot_be_given_on_the_command_line_for_other_folders(tmp_path, monkeypatch):
    monkeypatch.setenv("ADNI_SYNTHETIC_DRYRUN", "synthetic-data-only")
    with pytest.raises(SystemExit):
        C.resolve_choice(tmp_path, "WMH_MODE", "union")


def _cohort(base, names=("syn_0001", "syn_0002"), marker=True):
    res = base / "synthetic_dryrun" / "run" / "results"
    for n in names:
        (res / n).mkdir(parents=True)
    if marker:
        (res / C.SYNTH_MARKER).write_text('{"synthetic": true}')
    return res


def test_synthetic_root_needs_every_condition(tmp_path, monkeypatch):
    monkeypatch.setenv(C.SYNTH_ENV, C.SYNTH_ENV_VALUE)
    assert C.is_synthetic_root(_cohort(tmp_path))
    monkeypatch.delenv(C.SYNTH_ENV)
    assert not C.is_synthetic_root(_cohort(tmp_path / "a"))                                   # no environment variable
    monkeypatch.setenv(C.SYNTH_ENV, "1")
    assert not C.is_synthetic_root(_cohort(tmp_path / "b"))                                   # wrong value
    monkeypatch.setenv(C.SYNTH_ENV, C.SYNTH_ENV_VALUE)
    assert not C.is_synthetic_root(_cohort(tmp_path / "c", marker=False))                     # no marker
    assert not C.is_synthetic_root(_cohort(tmp_path / "d", names=("syn_0001", "3fa9c20b11de")))   # one real-looking key
    plain = tmp_path / "e" / "results" / "syn_0001"
    plain.mkdir(parents=True)
    (plain.parent / C.SYNTH_MARKER).write_text('{"synthetic": true}')
    assert not C.is_synthetic_root(plain.parent)                                              # not inside synthetic_dryrun
    zone = tmp_path / "ADNI_run" / "synthetic_dryrun" / "results"
    (zone / "syn_0001").mkdir(parents=True)
    (zone / C.SYNTH_MARKER).write_text('{"synthetic": true}')
    assert not C.is_synthetic_root(zone)                                                      # inside the data zone
    assert not C.is_synthetic_root(None)


def test_require_frozen_passes_only_for_the_synthetic_cohort(tmp_path, monkeypatch):
    monkeypatch.setattr(C.PL, "plan_frozen", lambda: False)
    monkeypatch.setenv(C.SYNTH_ENV, C.SYNTH_ENV_VALUE)
    C.require_frozen(_cohort(tmp_path))
    other = tmp_path / "results"
    (other / "0a1b2c3d4e5f").mkdir(parents=True)
    with pytest.raises(SystemExit):
        C.require_frozen(other)
    with pytest.raises(SystemExit):
        C.require_frozen()


def test_the_freeze_state_follows_the_committed_plan():
    """Before the freeze commit the plan is not frozen; after it (marker line present and the file tracked by git) it is.
    This test holds on both sides of that commit."""
    import subprocess
    plan = C.PL.PLAN
    text = plan.read_text(encoding="utf-8") if plan.exists() else ""
    tracked = plan.exists() and subprocess.run(["git", "ls-files", "--error-unmatch", str(plan)], cwd=plan.parent,
                                               capture_output=True).returncode == 0
    assert C.PL.plan_frozen() is (("동결: " + "예") in text and tracked)
