"""dx_match.py: synthetic tables only; each check sits beside a planted fault."""
import csv
import datetime
import pathlib
import re
import sys

import pytest

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "decomp" / "adni"))
import dx_match as D  # noqa: E402

DAY = datetime.timedelta(days=1)
SCAN = datetime.date(2025, 3, 1)


def test_selftest_passes(capsys):
    D.selftest()
    assert "selftest passed" in capsys.readouterr().out


def test_window_equals_the_fixed_rule():
    rule = (HERE.parent / "decomp" / "adni" / "GROUPING_RULE.md").read_text(encoding="utf-8")
    assert int(re.search(r"DX_WINDOW_DAYS=(\d+)", rule).group(1)) == D.DX_WINDOW_DAYS == 90


def test_boundary_of_the_window():
    assert D.match_one([("a", SCAN + 90 * DAY, 2)], SCAN) == (2, 2, 90)
    assert D.match_one([("a", SCAN - 90 * DAY, 2)], SCAN) == (2, 2, 90)
    assert D.match_one([("a", SCAN + 91 * DAY, 2)], SCAN) == (None, None, None)       # planted: 91 days is outside


def test_visit_code_first_then_nearest_in_window():
    rows = [("m12", SCAN + 200 * DAY, 3), ("m06", SCAN + 5 * DAY, 1)]
    assert D.match_one(rows, SCAN, "m12")[:2] == (3, 1)           # visit code wins although far away
    assert D.match_one(rows, SCAN, "m24")[:2] == (1, 2)           # no visit match: the window
    assert D.match_one(rows, SCAN, None)[:2] == (1, 2)            # no visit known: the window


def test_ties_take_the_earlier_row_both_steps():
    rows = [("a", SCAN + 10 * DAY, 1), ("a", SCAN - 10 * DAY, 3)]
    assert D.match_one(rows, SCAN)[0] == 3
    assert D.match_one(rows, SCAN, "a")[0] == 3


def test_rows_with_other_codes_are_absent_and_do_not_hide_others(tmp_path):
    p = tmp_path / "dx.csv"
    with p.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["RID", "VISCODE2", "EXAMDATE", "DIAGNOSIS"])
        w.writerows([[5, "m12", "2025-03-02", "10"], [5, "m12", "2025-03-03", ""], [5, "m12", "2025-03-04", "0"],
                     [5, "m12", "2025-05-01", "2"], [5, "m06", "2025-03-01", "1"]])
    rows, dropped = D.read_dxsum(p)
    assert sorted(x[2] for x in rows[5]) == [1, 2] and sum(dropped.values()) == 3
    # visit m12: the three invalid rows are not rows; the valid m12 row (61 days) is used by step 1
    assert D.match_one(rows[5], SCAN, "m12")[:2] == (2, 1)


def test_only_codes_1_2_3():
    assert set(D.DX_CODES) == {1, 2, 3}


def test_rid_from_ptid():
    assert D.rid_of("941_S_1234") == 1234 and D.rid_of("bad") is None and D.rid_of("") is None


def test_missing_visit_column_means_step_two_only(tmp_path):
    root = tmp_path / "w"
    D.make_synthetic(root)
    bare = root / "search_novisit.csv"
    bare.write_text("Subject ID,Acq Date\n941_S_1234,03/01/2025\n")
    assert D.read_visits(bare) == {}
    D.run(root / "results", root / "manifests" / "keymap.json", root / "DXSUM.csv", root / "share" / "d.md")
    text = (root / "share" / "d.md").read_text()
    assert "every participant went through step 2" in text
    rows = list(csv.DictReader(open(root / "results" / "_analysis" / "dx_match.csv")))
    assert all(r["route"] != "1" for r in rows)


def test_participant_table_stays_in_the_zone_and_report_has_no_key(tmp_path):
    root = tmp_path / "w"
    D.make_synthetic(root)
    D.run(root / "results", root / "manifests" / "keymap.json", root / "DXSUM.csv", root / "share" / "d.md", root / "search.csv")
    text = (root / "share" / "d.md").read_text()
    keys = [d.name for d in (root / "results").iterdir() if d.name != "_analysis"]
    assert not any(k in text for k in keys) and "_S_" not in text
    assert not (root / "share" / "dx_match.csv").exists()
    with pytest.raises(SystemExit):                                    # report may not go into the data zone
        D.run(root / "results", root / "manifests" / "keymap.json", root / "DXSUM.csv", root / "results" / "d.md")


def test_missing_column_stops(tmp_path):
    p = tmp_path / "dx.csv"
    p.write_text("RID,VISCODE2,EXAMDATE\n1,bl,2025-01-01\n")
    with pytest.raises(SystemExit):
        D.read_dxsum(p)
