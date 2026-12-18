"""wmh_segment.py with a stand-in tool (the real tool takes minutes per session); each check sits beside a planted fault."""
import json
import pathlib
import sys

import pytest

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "decomp" / "adni"))
import adni_common as C  # noqa: E402
import wmh_segment as S  # noqa: E402

pytest.importorskip("nibabel")


def _keys(tmp_path, n=6):
    res = tmp_path / "results"
    res.mkdir()
    return res, S.make_synthetic(res, n)


def test_selftest_passes(capsys):
    S.selftest()
    assert "selftest passed" in capsys.readouterr().out


def test_failed_session_is_recorded_without_outputs_and_does_not_stop_the_others(tmp_path):
    res, keys = _keys(tmp_path)
    c = S.run(res, S.fake_runner(lambda f: keys[2].name in f), workers=3)
    assert (c["done"], c["failed"]) == (5, 1)
    rec = json.loads((keys[2] / "wmh" / "segment.json").read_text())
    assert rec["status"] == "failed" and rec["step"] == "segcsvd"
    assert not (keys[2] / "wmh" / "wmh_prob.nii.gz").exists()
    assert not list((keys[2] / "wmh").glob("tmp_*")), "temporary folder must be removed after a failure"


def test_resume_skips_done_and_retries_failed(tmp_path):
    res, keys = _keys(tmp_path)
    S.run(res, S.fake_runner(lambda f: keys[0].name in f))
    calls = []
    inner = S.fake_runner()

    def counting(flair, wd, log):
        calls.append(flair)
        return inner(flair, wd, log)
    c = S.run(res, counting)
    assert c["skipped"] == 5 and c["done"] == 1 and len(calls) == 1 and keys[0].name in calls[0]
    c = S.run(res, counting)
    assert c["skipped"] == 6 and len(calls) == 1                      # nothing is run twice
    c = S.run(res, counting, retry=True)
    assert len(calls) == 1


def test_no_retry_leaves_a_failed_session(tmp_path):
    res, keys = _keys(tmp_path, 3)
    S.run(res, S.fake_runner(lambda f: keys[0].name in f))
    c = S.run(res, S.fake_runner(), retry=False)
    assert c["done"] == 0 and c["skipped"] == 3
    assert json.loads((keys[0] / "wmh" / "segment.json").read_text())["status"] == "failed"


def test_stale_temp_folder_of_an_interrupted_run_is_removed(tmp_path):
    res, keys = _keys(tmp_path, 2)
    (keys[0] / "wmh" / "tmp_old").mkdir(parents=True)
    (keys[0] / "wmh" / "tmp_old" / "junk").write_text("x")
    S.run(res, S.fake_runner())
    assert not list((keys[0] / "wmh").glob("tmp_*"))


def test_summary_is_group_level_and_masked(tmp_path):
    res, keys = _keys(tmp_path, 4)                                    # 4 sessions: below the cell size
    c = S.run(res, S.fake_runner(lambda f: keys[0].name in f))
    text = S.report(c)
    assert "<5" in text and "Time per session" not in text           # no time statistics for fewer than 5 sessions
    assert C.report_problems(text, c["_keys"]) == []
    with pytest.raises(SystemExit):
        C.write_group_report(text + " " + keys[1].name, tmp_path / "share" / "x.md", res, keys=c["_keys"])


def test_status_table_stays_inside_the_zone(tmp_path):
    res, keys = _keys(tmp_path, 2)
    S.run(res, S.fake_runner())
    assert (res / "_analysis" / "wmh_segment_status.csv").exists()
    assert not list(tmp_path.glob("share/*"))


def test_missing_tool_pieces_are_named_and_stop_the_run(tmp_path):
    t = S.Tools(tmp_path / "nothing")
    assert "segment_wmh_native" in t.missing()
    res, _ = _keys(tmp_path, 1)
    with pytest.raises(SystemExit):
        S.main([str(res), "--tools", str(tmp_path / "nothing")])


def test_stop_file_prevents_new_sessions_and_removal_lets_the_run_go_on(tmp_path):
    res, keys = _keys(tmp_path, 4)
    (res / "_analysis").mkdir()
    (res / "_analysis" / "STOP").write_text("")
    c = S.run(res, S.fake_runner())
    assert c["deferred"] == 4 and c["done"] == 0 and not (keys[0] / "wmh" / "segment.json").exists()
    (res / "_analysis" / "STOP").unlink()
    c = S.run(res, S.fake_runner())
    assert c["done"] == 4 and c["deferred"] == 0


def test_synthseg_slots_limit_the_concurrent_memory_heavy_step(tmp_path, monkeypatch):
    """Planted check: 6 sessions on 6 workers with 2 slots -> never more than 2 SynthSeg runs at once (a fake _timed counts)."""
    import threading
    import time
    res, keys = _keys(tmp_path, 6)
    now, peak, lock = [0], [0], threading.Lock()

    def fake_timed(argv, env, log, name, cwd=None):
        if name == "synthseg":
            with lock:
                now[0] += 1
                peak[0] = max(peak[0], now[0])
            time.sleep(0.15)
            with lock:
                now[0] -= 1
        log.append(dict(step=name, seconds=0.1, peak_mb=1, rc=0))
        return log[-1]
    monkeypatch.setattr(S, "_timed", fake_timed)
    runner = S.real_runner(S.Tools(tmp_path), threads=1, synthseg_slots=2)
    wd = tmp_path / "wd"
    wd.mkdir()
    import concurrent.futures as cf
    with cf.ThreadPoolExecutor(6) as ex:
        list(ex.map(lambda i: runner("flair.nii.gz", wd, []), range(6)))
    assert peak[0] == 2
