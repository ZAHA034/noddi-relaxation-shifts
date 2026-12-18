"""DICOM conversion driver (decomp/adni/convert_dicom.py): a stand-in for dcm2niix, synthetic folders only."""
import os
import pathlib
import sys

import pytest

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "decomp" / "adni"))
import convert_dicom as C  # noqa: E402


def _tree(root: pathlib.Path):
    for sub in ("941_S_1001/Axial_MB_DTI/2024-01-11_10_00_00.0/I700001",
                "941_S_1002/Sagittal_3D_FLAIR/2024-01-11_10_35_12.0/I800002",
                "941_S_1003/BROKEN/2024-03-13_10_00_00.0/I700003"):
        (root / sub).mkdir(parents=True)
        (root / sub / "a.dcm").write_bytes(b"")
    (root / "941_S_1004" / "notes").mkdir(parents=True)          # no DICOM: not a conversion target
    (root / "941_S_1004" / "notes" / "x.txt").write_text("x")


def test_selftest_passes(capsys):
    C.selftest()
    assert "selftest passed" in capsys.readouterr().out


def test_terminal_shows_counts_only_and_log_holds_paths(tmp_path, capsys):
    root, stub, log = tmp_path / "ADNI", tmp_path / "fake_dcm2niix", tmp_path / "private.log"
    _tree(root)
    C._stub(str(stub))
    C.main([str(root), "--log", str(log), "--jobs", "2", "--dcm2niix", str(stub)])
    out = capsys.readouterr().out
    assert "Folders converted: 2; skipped (already converted): 0; failed: 1." in out
    assert "941_S" not in out and str(tmp_path) not in out and "2024-" not in out
    assert "941_S_1003" in log.read_text()


def test_dcm2niix_runs_with_anonymized_sidecars(tmp_path, monkeypatch):
    """The command line must carry -ba y (anonymized sidecars); a driver that dropped it must fail this test."""
    seen = []
    monkeypatch.setattr(C.subprocess, "run", lambda cmd, **k: seen.append(cmd) or
                        type("R", (), dict(returncode=0, stdout="", stderr=""))())
    C.convert_one("dcm2niix", str(tmp_path))
    assert seen[0][:7] == ["dcm2niix", "-ba", "y", "-z", "y", "-f", "%p_%s"]


def test_missing_dcm2niix_stops_before_converting(tmp_path):
    with pytest.raises(SystemExit, match="dcm2niix was not found"):
        C.run(str(tmp_path), str(tmp_path / "log"), tool=os.path.join(str(tmp_path), "no_such_tool"))
