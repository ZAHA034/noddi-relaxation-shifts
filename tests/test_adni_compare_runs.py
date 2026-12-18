"""compare_runs.py on synthetic result trees: identical and slightly perturbed runs pass; a shifted map, a shrunken mask, a
scrambled map and missing sessions each fail for their own reason; the report never carries a key, a value or a path."""
import pathlib
import sys

import numpy as np
import pytest

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "decomp" / "adni"))
import compare_runs as CR  # noqa: E402
import protocol_summary as P  # noqa: E402

nib = pytest.importorskip("nibabel")
SHAPE = (20, 20, 9)


def _maps(seed):
    rng = np.random.default_rng(seed)
    z, y, x = np.meshgrid(*(np.linspace(-1, 1, n) for n in SHAPE[::-1]), indexing="ij")
    brain = (x ** 2 + y ** 2 + z ** 2 < 0.8).transpose(2, 1, 0)
    fa = np.clip(0.15 + 0.5 * rng.random(SHAPE), 0, 1) * brain
    ndi = np.clip(0.3 + 0.4 * fa + 0.05 * rng.random(SHAPE), 0, 1) * brain
    odi = np.clip(0.6 - 0.5 * fa + 0.05 * rng.random(SHAPE), 0, 1) * brain
    fwf = np.clip(0.1 + 0.2 * rng.random(SHAPE), 0, 1) * brain
    md = (0.0007 + 0.0003 * rng.random(SHAPE)) * brain
    return dict(mask=brain.astype(np.uint8), FA=fa, MD=md, NDI=ndi, ODI=odi, FWF=fwf)


def _write(root, key, maps):
    d = pathlib.Path(root) / key
    d.mkdir(parents=True, exist_ok=True)
    for n, v in maps.items():
        nib.save(nib.Nifti1Image(np.asarray(v, dtype=np.float32), np.eye(4)), str(d / f"{n}.nii.gz"))


KEYS = ("1a2b3c4d5e6f", "0f9e8d7c6b5a")


def _pair(tmp_path, change=None, extra_b=False):
    a, b = tmp_path / "a", tmp_path / "b"
    for i, k in enumerate(KEYS):
        m = _maps(i)
        _write(a, k, m)
        mb = {n: v.copy() for n, v in m.items()}
        if change:
            change(mb)
        _write(b, k, mb)
    if extra_b:
        _write(b, "aaaaaaaaaaaa", _maps(9))
    return a, b


def _row(text, quantity):
    rows = [ln for ln in text.splitlines() if ln.startswith(f"| {quantity} |")]
    assert len(rows) == 1, quantity
    return [c.strip() for c in rows[0].strip("|").split("|")]


def _clean(text):
    assert P.output_problems(text) == []
    assert not any(k in text for k in KEYS)


def test_identical_runs_pass(tmp_path):
    a, b = _pair(tmp_path)
    text = CR.report(a, b)
    _clean(text)
    assert "matched: <5; only in A: 0; only in B: 0" in text
    assert text.rstrip().endswith("All matched sessions within every tolerance: yes.")
    assert _row(text, "NDI: absolute median difference")[2:] == ["yes", "< 0.001"]


def test_small_perturbation_passes(tmp_path):
    rng = np.random.default_rng(5)

    def jitter(m):
        for n in ("FA", "NDI", "ODI", "FWF"):
            m[n] = np.clip(m[n] + 0.002 * rng.standard_normal(SHAPE), 0, 1) * (m["mask"] > 0)
    text = CR.report(*_pair(tmp_path, jitter))
    _clean(text)
    assert text.rstrip().endswith("within every tolerance: yes.")


def test_shifted_ndi_fails_only_on_ndi_medians(tmp_path):
    def shift(m):
        m["NDI"] = np.clip(m["NDI"] + 0.03, 0, 1) * (m["mask"] > 0)
    text = CR.report(*_pair(tmp_path, shift))
    _clean(text)
    assert _row(text, "NDI: absolute median difference")[2:] == ["no", "< 0.05"]
    assert _row(text, "white-matter NDI: absolute median difference")[2] == "no"
    assert _row(text, "NDI: 1 - voxelwise r")[2] == "yes"          # a constant shift keeps r = 1
    assert _row(text, "ODI: absolute median difference")[2] == "yes"
    assert text.rstrip().endswith("within every tolerance: no.")


def test_shrunken_mask_fails_dice(tmp_path):
    def erode(m):
        msk = m["mask"] > 0
        inner = msk.copy()
        for ax in range(3):
            inner &= np.roll(msk, 1, ax) & np.roll(msk, -1, ax)
        m["mask"] = inner.astype(np.uint8)
    text = CR.report(*_pair(tmp_path, erode))
    assert _row(text, "mask: 1 - Dice")[2] == "no"
    assert text.rstrip().endswith("within every tolerance: no.")


def test_scrambled_map_fails_correlation_not_median(tmp_path):
    rng = np.random.default_rng(3)

    def scramble(m):
        msk = m["mask"] > 0
        v = m["ODI"][msk]
        m["ODI"][msk] = rng.permutation(v)                         # same values, same median, no voxel agreement
    text = CR.report(*_pair(tmp_path, scramble))
    assert _row(text, "ODI: 1 - voxelwise r")[2] == "no"
    assert _row(text, "ODI: absolute median difference")[2:] == ["yes", "< 0.001"]
    assert text.rstrip().endswith("within every tolerance: no.")


def test_md_uses_relative_difference(tmp_path):
    def md_up(m):
        m["MD"] = m["MD"] * 1.05
    text = CR.report(*_pair(tmp_path, md_up))
    assert _row(text, "MD: relative median difference")[1:] == ["<= 0.02", "no", "< 0.1"]


def test_unmatched_sessions_are_counted_and_nothing_matched_is_a_failure(tmp_path):
    a, b = _pair(tmp_path, extra_b=True)
    text = CR.report(a, b)
    assert "only in A: 0; only in B: <5" in text and text.rstrip().endswith("tolerance: yes.")
    empty = tmp_path / "empty"
    empty.mkdir()
    text = CR.report(empty, b)
    assert "matched: 0" in text and text.rstrip().endswith("within every tolerance: no.")


def test_unreadable_session_fails(tmp_path):
    a, b = _pair(tmp_path)
    (b / KEYS[0] / "ODI.nii.gz").unlink()
    text = CR.report(a, b)
    assert "matched but unreadable: <5" in text and text.rstrip().endswith("tolerance: no.")


def test_main_writes_report_and_refuses_forbidden_output(tmp_path, monkeypatch, capsys):
    a, b = _pair(tmp_path)
    out = tmp_path / "share" / "compare.md"
    out.parent.mkdir()
    CR.main(["--a", str(a), "--b", str(b), "--out", str(out)])
    assert out.read_text().rstrip().endswith("tolerance: yes.")
    assert "yes" in capsys.readouterr().out
    monkeypatch.setattr(CR, "report", lambda *_: "subject 941_S_1002\n")
    out.unlink()
    with pytest.raises(SystemExit):
        CR.main(["--a", str(a), "--b", str(b), "--out", str(out)])
    assert not out.exists()


def test_tolerances_are_the_documented_values():
    assert (CR.TOL_DICE, CR.TOL_R, CR.TOL_MEDIAN, CR.TOL_MD_REL) == (0.95, 0.95, 0.01, 0.02)


def test_white_matter_medians_use_only_white_matter(tmp_path):
    """A change confined to voxels outside white matter (FA of run A <= pipeline.WM_FA) leaves the white-matter rows exact."""
    def outside_wm(m):
        gm = (m["mask"] > 0) & (m["FA"] <= CR.PL.WM_FA)
        m["NDI"][gm] = np.clip(m["NDI"][gm] + 0.2, 0, 1)
    text = CR.report(*_pair(tmp_path, outside_wm))
    assert _row(text, "white-matter NDI: absolute median difference")[2:] == ["yes", "< 0.001"]
    assert _row(text, "NDI: 1 - voxelwise r")[3] != "< 0.001"         # the change itself is visible in the whole mask
