"""ADNI table summary (decomp/adni/table_summary.py): synthetic tables only, each check beside a planted fault."""
import csv
import pathlib
import re
import sys

import pytest

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "decomp" / "adni"))
import table_summary as T  # noqa: E402

ROW_VALUES = re.compile(r"\d{3}_S_\d{4}|2021-0\d-1\d|Dr X|init|\b60[0-3]\d\b")


def test_selftest_passes(capsys):
    T.selftest()
    assert "selftest passed" in capsys.readouterr().out


def test_written_summary_has_structure_and_no_row_values(tmp_path):
    root, out = tmp_path / "tables", tmp_path / "share.md"
    T.make_synthetic(str(root))
    T.main([str(root), "--out", str(out)])
    text = out.read_text(encoding="utf-8")
    assert T.output_problems(text) == [] and not ROW_VALUES.search(text)
    assert "Columns: PHASE, PTID, RID, VISCODE, VISCODE2, EXAMDATE, DIAGNOSIS, DXNOTES" in text
    assert "PHASE: ADNI3 30; ADNI4 10" in text and "VISCODE2: bl 20; m12 20" in text
    assert "| ADNI3 | 0 | 10 | 10 | 10 |" in text and "| ADNI4 | <5 | <5 | <5 | <5 |" in text
    assert re.search(r"sha256 starts [0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}\.", text)


def test_id_planted_in_a_coded_column_stops_the_run(tmp_path):
    """Planted fault: a subject ID sits in VISCODE2, a column whose values are printed. The output check must stop."""
    root, out = tmp_path / "tables", tmp_path / "share.md"
    T.make_synthetic(str(root))
    p = root / "Diagnostic_Summary" / "DXSUM_25Nov2026.csv"
    rows = list(csv.reader(p.open()))
    rows[1][4] = "941_S_1234"
    with p.open("w", newline="") as fh:
        csv.writer(fh).writerows(rows)
    with pytest.raises(SystemExit, match="nothing was written"):
        T.main([str(root), "--out", str(out)])
    assert not out.exists()


def test_printing_an_id_column_would_stop_the_run(tmp_path, monkeypatch):
    """Mutation guard: if PTID were added to the coded columns, its values would be IDs and the run must stop."""
    T.make_synthetic(str(tmp_path))
    monkeypatch.setattr(T, "CATEGORY_COLUMNS", T.CATEGORY_COLUMNS + ("PTID",))
    with pytest.raises(SystemExit, match="subject ID"):
        T.run(str(tmp_path))


def test_names_that_look_like_dates_are_withheld(tmp_path):
    T.make_synthetic(str(tmp_path))
    (tmp_path / "Demographic").mkdir()
    (tmp_path / "Demographic" / "ADNI_METHODS_20260521.pdf").write_bytes(b"%PDF")
    rep = T.run(str(tmp_path))
    assert "20260521" not in rep and "## [withheld]" in rep


def test_dictionary_text_with_a_date_is_withheld(tmp_path):
    T.make_synthetic(str(tmp_path))
    p = tmp_path / "DATADIC_25Nov2026.csv"
    with p.open("a", newline="") as fh:
        csv.writer(fh).writerow(["ADNI3", "DXSUM", "DXCHANGE", "N", "Changed on 2019-05-01", "1=Stable"])
    rep = T.run(str(tmp_path))
    assert "DXSUM.DXCHANGE (1 entries): TYPE = N; TEXT = [withheld]; CODE = 1=Stable" in rep


def test_zip_b_values_are_rounded_and_listed(tmp_path):
    T.make_synthetic(str(tmp_path))
    rep = T.run(str(tmp_path))
    assert "| Prisma_126dir.bval | 1 | 127 | 0, 500, 1,000, 2,000 |" in rep
    assert "| Prisma_126dir.bvec | 3 | 127 |  |" in rep
