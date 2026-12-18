"""Model-name spelling normalisation in the grouping key (GROUPING_RULE.md section 8, 2026-11-30): spelling variants of one model merge,
different models never do."""
import pathlib
import re
import sys

import pytest

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "decomp" / "adni"))
import adni_tier as T  # noqa: E402
import protocol_summary as P  # noqa: E402

BV = [0] * 5 + [500] * 6 + [1000] * 30 + [2000] * 60
SER = "Axial MB DTI PA (MSV21)"


def _plans(extra=()):
    base = [("Siemens", m, SER, "syngo MR XA30", 0.071, None, BV, n, True)
            for m, n in (("Prisma_fit", 30), ("MAGNETOM Prisma Fit", 10), ("Prisma", 18), ("MAGNETOM Prisma", 7))]
    return base + list(extra)


def test_norm_model_cases():
    for raw in ("Prisma_fit", "MAGNETOM Prisma Fit", "magnetom  prisma_fit", " PRISMA FIT "):
        assert P.norm_model(raw) == "prisma fit"
    assert P.norm_model("Prisma") == P.norm_model("MAGNETOM Prisma") == "prisma"
    assert P.norm_model("Skyra fit") == "skyra fit" and P.norm_model(None) is None
    assert P.norm_model("Prisma") != P.norm_model("Prisma_fit") and P.norm_model("Skyra fit") != P.norm_model("Prisma_fit")


def test_four_spellings_become_two_groups_and_other_models_stay_apart(tmp_path):
    res = tmp_path / "results"
    res.mkdir()
    T.make_synthetic(res, _plans([("Siemens", "Skyra fit", SER, "syngo MR XA30", 0.071, None, BV, 6, True),
                                  ("Siemens", "MAGNETOM Skyra_fit", SER, "syngo MR XA30", 0.071, None, BV, 3, True)]))
    recs, _ = T.load_records(res)
    groups = {g["model"]: g for g in P.groups_of(recs)}
    assert set(groups) == {"prisma fit", "prisma", "skyra fit"}
    assert (groups["prisma fit"]["n"], groups["prisma"]["n"], groups["skyra fit"]["n"]) == (40, 25, 9)
    assert dict(groups["prisma fit"]["raw_models"]) == {"Prisma_fit": 30, "MAGNETOM Prisma Fit": 10}
    lab = T.assign_groups(recs)["label"]
    assert sorted(set(lab.values())) == ["G1", "G2", "G3"] and sum(1 for v in lab.values() if v == "G1") == 40


def test_the_report_shows_the_normalised_model_and_the_raw_spellings_with_masking(tmp_path):
    res = tmp_path / "results"
    res.mkdir()
    T.make_synthetic(res, _plans([("Siemens", "Skyra fit", SER, "syngo MR XA30", 0.071, None, BV, 6, True),
                                  ("Siemens", "MAGNETOM Skyra_fit", SER, "syngo MR XA30", 0.071, None, BV, 3, True)]))
    out = tmp_path / "share" / "t.md"
    T.run(res, out)
    t = out.read_text()
    assert "| prisma fit |" in t and "| prisma |" in t and "MAGNETOM Prisma Fit" in t.split("Raw spellings merged")[1]
    note = t.split("Raw spellings merged")[1].split("## Tier")[0]
    assert "Prisma_fit (30)" in note and "MAGNETOM Prisma Fit (10)" in note and "Prisma (18)" in note and "MAGNETOM Prisma (7)" in note
    assert "MAGNETOM Skyra_fit (<5)" in note and "Skyra fit (6)" in note
    assert not P.output_problems(t)


def test_a_planted_overbroad_normalisation_is_caught(tmp_path, monkeypatch):
    """If «fit» were normalised away, Prisma and Prisma fit would merge: the expectation of the tests above must then fail."""
    monkeypatch.setattr(P, "norm_model", lambda m: re.sub(r"\s*fit$", "", re.sub(r"^magnetom\s+", "", str(m).lower().replace("_", " "))))
    res = tmp_path / "results"
    res.mkdir()
    T.make_synthetic(res, _plans())
    recs, _ = T.load_records(res)
    groups = P.groups_of(recs)
    assert len(groups) == 1 and groups[0]["n"] == 65                          # merged: not what the rule allows


def test_two_groups_give_two_sets_of_results_in_the_tables():
    sys.path.insert(0, str(HERE))
    import adni_analysis as A
    import adni_report as R
    from test_adni_analysis import _planted
    groups = []
    for lab, seed in (("G1", 4), ("G2", 9)):
        b = A.analyse_batch(_planted(g=6, n_per=15, seed=seed), 71.2, boot=False)
        b.update(label=lab, roi_size=A.roi_size_summary(_planted(g=6, n_per=15)), n_kept=90, dx_counts={})
        groups.append(b)
    res = dict(steps=[("start", "s", {"CN": 40, "MCI": 9, "Dementia": 9, "no diagnosis": 2})], groups=groups,
               tier_groups=[dict(label="G1", n=296, te=71.2), dict(label="G2", n=175, te=71.2)],
               positive_control=dict(n=60, median_md_diff=4e-4, passed=True), qc={}, ucd=None)
    text = R.render(res)
    for lab in ("G1", "G2"):
        assert f"Group {lab} (median TE" in text and f"Group {lab}, H1" in text and f"| {lab} | 71.2 |" in text
    assert text.count("exploratory band") >= 2 and not R.C.report_problems(text)
