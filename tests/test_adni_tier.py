"""adni_tier.py: synthetic results folders only; each check sits beside a planted fault."""
import json
import pathlib
import re
import sys

import pytest

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "decomp" / "adni"))
import adni_common as C  # noqa: E402
import adni_tier as T  # noqa: E402
import protocol_summary as P  # noqa: E402


def test_selftest_passes(capsys):
    T.selftest()
    assert "selftest passed" in capsys.readouterr().out


def test_groups_equal_protocol_summary_on_the_same_data(tmp_path):
    """The records built from main.json / main.bval must give the same groups as protocol_summary.scan_tree on a tree
    of the same sidecars (rules are reused, not copied)."""
    res, tree = tmp_path / "results", tmp_path / "tree"
    res.mkdir()
    T.make_synthetic(res)
    for i, d in enumerate(sorted(res.iterdir())):
        s = tree / f"s{i}" / "x" / "2025-01-01_00_00_00.0"
        s.mkdir(parents=True)
        (s / "main.json").write_text((d / "main.json").read_text())
        (s / "main.bval").write_text((d / "main.bval").read_text())
        (s / "flair.json").write_text(json.dumps({"SeriesDescription": "Sag FLAIR", "EchoTime": 0.1}))
    scans, _, _ = P.scan_tree(str(tree), subject_depth=1, session_depth=3)
    chosen, _ = P.select_participants(scans)
    want = [(g["key"], g["te"], g["n"]) for g in P.groups_of(chosen)]
    recs, _ = T.load_records(res)
    got = [(g["key"], g["te"], g["n"]) for g in P.groups_of(recs)]
    assert got == want and len(got) == 3


def test_incomplete_sessions_are_counted_not_used(tmp_path):
    res = tmp_path / "results"
    res.mkdir()
    T.make_synthetic(res)
    d = sorted(res.iterdir())
    (d[0] / "ready.json").unlink()
    (d[1] / "main.bval").write_text("0 0 0 0 0 1000 1000 1000")        # one shell only: not eligible
    recs, why = T.load_records(res)
    assert len(recs) == len(d) - 2 and sum(why.values()) == 2


def test_report_has_no_key_path_or_id(tmp_path):
    res = tmp_path / "results"
    res.mkdir()
    T.make_synthetic(res)
    recs, why = T.load_records(res)
    text = T.report(recs, why)
    assert C.report_problems(text, [r["_subject"] for r in recs]) == []
    assert not re.search(r"[0-9a-f]{8,}", text.replace("sha256 starts", ""))  # only the 4-4-4-4 script id


def test_refuses_to_write_when_the_report_would_leak(tmp_path):
    """Planted fault: the model name carries a subject ID. safe_text withholds it; a key in the text stops the write."""
    res = tmp_path / "results"
    res.mkdir()
    T.make_synthetic(res)
    first = sorted(res.iterdir())[0]
    with pytest.raises(SystemExit):
        C.write_group_report("group of 12 sessions in " + first.name, tmp_path / "share" / "x.md", res, keys=[first.name])
    assert not (tmp_path / "share" / "x.md").exists()
    with pytest.raises(SystemExit):
        C.write_group_report("participant 941_S_1234", tmp_path / "share" / "x.md", res)
    sc = json.loads((first / "main.json").read_text())
    sc["ManufacturersModelName"] = "Prisma 941_S_1234"
    (first / "main.json").write_text(json.dumps(sc))
    T.run(res, tmp_path / "share" / "t.md")
    assert "941_S_1234" not in (tmp_path / "share" / "t.md").read_text()


def test_report_inside_the_data_zone_is_refused(tmp_path):
    res = tmp_path / "results"
    res.mkdir()
    T.make_synthetic(res)
    with pytest.raises(SystemExit):
        T.run(res, res / "tier_summary.md")
    assert not (res / "tier_summary.md").exists()


def test_tier_follows_the_fixed_rule_when_counts_change(tmp_path):
    """Planted change: with only 19 Skyra participants no group pair reaches 20 -> tier C; with a single group -> C."""
    res = tmp_path / "results"
    res.mkdir()
    plan = [("Siemens", "Prisma", "Axial MB DTI PA (MSV21)", "XA30", 0.071, None, [0] * 5 + [500] * 6 + [2000] * 60, 24, True),
            ("Siemens", "Skyra", "Axial MB Level 2 dMRI PA (MSV25)", "XA50", 0.091, None, [0] * 5 + [500] * 6 + [2000] * 60, 19, True)]
    T.make_synthetic(res, plan)
    assert T.run(res, tmp_path / "s" / "t.md")["tier"] == "C"
