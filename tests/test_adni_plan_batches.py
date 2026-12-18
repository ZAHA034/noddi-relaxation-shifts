"""plan_batches.py on a synthetic IDA search list: earliest target date with a FLAIR, whole participants per batch, exact
target names, and a summary without IDs, image numbers or dates."""
import csv
import json
import pathlib
import sys

import pytest

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "decomp" / "adni"))
import plan_batches as PB  # noqa: E402
import protocol_summary as P  # noqa: E402

HEADER = ["Image Data ID", "Subject", "Group", "Sex", "Age", "Visit", "Modality", "Description", "Type", "Acq Date",
          "Format", "Downloaded"]
PRISMA = ("Axial MB DTI PA (MSV21)", "Axial MB DTI AP (MSV21)")
SKYRA = ("Axial MB Level 2 dMRI PA (MSV25)", "Axial MB Level 2 dMRI AP (MSV25)")
T1, FLAIR = "Accelerated Sagittal MPRAGE (MSV21)", "Sagittal 3D FLAIR (MSV22)"


def rows():
    n = iter(range(9100000, 9200000))
    out = []

    def add(subj, date, desc, typ="Original"):
        out.append({"Image Data ID": f"I{next(n)}", "Subject": subj, "Group": "CN", "Sex": "F", "Age": "70",
                    "Visit": "sc", "Modality": "MRI", "Description": desc, "Type": typ, "Acq Date": date,
                    "Format": "DCM", "Downloaded": ""})
    add("999_S_0001", "3/01/2024", PRISMA[0])                                   # no FLAIR that day
    add("999_S_0001", "3/01/2024", T1)
    for d in (PRISMA[0], PRISMA[1], T1, FLAIR):                                  # later date: complete -> chosen
        add("999_S_0001", "9/15/2024", d)
    for d in (SKYRA[0], SKYRA[1], T1, FLAIR):
        add("999_S_0002", "2025-05-02", d)                                       # later complete visit: not chosen
    for d in (SKYRA[0], SKYRA[1], T1, FLAIR):
        add("999_S_0002", "2024-05-02", d)                                       # earliest complete visit: chosen
    for d in (PRISMA[0], T1):                                                    # never a FLAIR -> left out
        add("999_S_0003", "1/10/2025", d)
    for d in (PRISMA[0], FLAIR):                                                 # no AP, no MPRAGE -> kept
        add("999_S_0004", "2/11/2025", d)
    add("999_S_0004", "2/11/2025", "MPR; GradWarp; B1 Correction; N3; Scaled", typ="Processed")
    for d in ("Axial MB Level 2 dMRI PA (MSV22)", FLAIR):                        # near-miss name -> not a target
        add("999_S_0005", "4/04/2025", d)
    for d in (PRISMA[0], PRISMA[1], FLAIR, "Survey_32ch_HeadCoil", SKYRA[1]):    # another family's AP: not taken
        add("999_S_0006", "6/06/2025", d)
    return out


def write(tmp_path, data, header=HEADER):
    f = tmp_path / "search.csv"
    with open(f, "w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=header, extrasaction="ignore")
        w.writeheader()
        w.writerows(data)
    return f


def test_selection_batches_and_files(tmp_path, capsys):
    f = write(tmp_path, rows())
    out, share = tmp_path / "plan", tmp_path / "share"
    share.mkdir()
    PB.main([str(f), "--out", str(out), "--size", "2", "--share", str(share)])
    b = json.loads((out / "batches.json").read_text())
    assert list(b) == ["batch_001", "batch_002"]
    assert list(b["batch_001"]) == ["999_S_0001", "999_S_0002"] and list(b["batch_002"]) == ["999_S_0004", "999_S_0006"]
    one = b["batch_001"]["999_S_0001"]
    assert one["date"] == "2024-09-15" and one["family"] == "ADNI4 Prisma"
    assert sorted(w for w, _ in one["images"]) == ["flair", "main", "rev", "t1"]
    assert b["batch_001"]["999_S_0002"]["family"] == "ADNI4 Advanced Skyra XA50"
    assert b["batch_001"]["999_S_0002"]["date"] == "2024-05-02"
    assert sorted(w for w, _ in b["batch_002"]["999_S_0004"]["images"]) == ["flair", "main"]
    assert sorted(w for w, _ in b["batch_002"]["999_S_0006"]["images"]) == ["flair", "main", "rev"]
    ids1 = (out / "imageids_001.txt").read_text().strip().split(",")
    assert len(ids1) == 8 and all(i.startswith("I91") for i in ids1)
    assert (out / "subjects_002.txt").read_text().split() == ["999_S_0004", "999_S_0006"]
    text = capsys.readouterr().out
    assert text == (share / "plan_batches_summary.md").read_text()
    assert P.output_problems(text) == [] and "999_S" not in text and "I91" not in text
    assert "| participants without a FLAIR on any target date | <5 |" in text
    assert "| rows not original | <5 |" in text
    assert "Axial MB Level 2 dMRI PA (MSV22) (<5)" in text
    assert "| 001 | <5 | 8 |" in text


def test_size_25_keeps_participants_whole(tmp_path):
    data = []
    for i in range(60):
        for d in (PRISMA[0], PRISMA[1], T1, FLAIR):
            data.append({"Image Data ID": f"I{8000000 + len(data)}", "Subject": f"998_S_{i:04d}", "Description": d,
                         "Type": "Original", "Acq Date": "1/02/2025"})
    f = write(tmp_path, data[::-1])                                              # CSV order is not ID order
    out = tmp_path / "plan"
    PB.main([str(f), "--out", str(out)])
    b = json.loads((out / "batches.json").read_text())
    assert [len(v) for v in b.values()] == [25, 25, 10]
    assert all(len((out / f"imageids_{i:03d}.txt").read_text().split(",")) == 4 * n for i, n in ((1, 25), (3, 10)))
    seen = [s for v in b.values() for s in v]
    assert seen == sorted(seen) and len(set(seen)) == 60


def test_other_column_names_and_missing_columns(tmp_path):
    data = [{"Image ID": "1", "Subject ID": "997_S_0001", "Series Description": PRISMA[0], "Study Date": "2025-01-01"},
            {"Image ID": "2", "Subject ID": "997_S_0001", "Series Description": FLAIR, "Study Date": "2025-01-01"}]
    f = write(tmp_path, data, header=["Image ID", "Subject ID", "Series Description", "Study Date"])
    PB.main([str(f), "--out", str(tmp_path / "p")])
    assert (tmp_path / "p" / "imageids_001.txt").read_text().strip() == "1,2"
    g = write(tmp_path, [{"Subject": "x"}], header=["Subject", "Visit"])
    with pytest.raises(SystemExit, match="lacks a column for image, date, description"):
        PB.main([str(g), "--out", str(tmp_path / "q")])


def test_summary_is_withheld_if_an_id_slips_into_it(tmp_path, capsys, monkeypatch):
    f = write(tmp_path, rows())
    monkeypatch.setattr(PB, "summary", lambda *a: "subject 999_S_0001\n")
    share = tmp_path / "share"
    share.mkdir()
    PB.main([str(f), "--out", str(tmp_path / "plan"), "--share", str(share)])
    assert "withheld" in capsys.readouterr().out and not (share / "plan_batches_summary.md").exists()


# ------------------------------------------------------------------ replication sample of plan section 19 (opt-in)
ADNI3 = "Axial MB DTI"


def rows_adni3():
    out = rows()
    n = iter(range(9300000, 9400000))

    def add(subj, date, desc):
        out.append({"Image Data ID": f"I{next(n)}", "Subject": subj, "Group": "CN", "Sex": "F", "Age": "70", "Visit": "v",
                    "Modality": "DTI", "Description": desc, "Type": "Original", "Acq Date": date, "Format": "DCM", "Downloaded": ""})
    for d in (ADNI3, "Field Mapping", T1, FLAIR):                                # complete ADNI3 session with a field map
        add("999_S_0101", "5/05/2019", d)
    for d in (ADNI3, FLAIR):                                                     # no field map: kept without one
        add("999_S_0102", "6/06/2019", d)
    for d in ("Axial MB DTI NEW", FLAIR):                                        # a variant name: not the target
        add("999_S_0103", "7/07/2019", d)
    for d in (ADNI3, FLAIR):                                                     # listed in the original plan: left out
        add("999_S_0104", "8/08/2019", d)
    return out


def test_default_ignores_the_adni3_family_and_field_maps(tmp_path):
    cols = PB.find_columns(HEADER)
    chosen, *_ = PB.plan(rows_adni3(), cols, 25)
    assert not any(s.startswith("999_S_01") for s in chosen)                    # the original plan is unchanged
    assert all(w != "fmap" for c in chosen.values() for w, _ in c["images"])


def test_adni3_family_with_field_maps_and_excluded_subjects(tmp_path, capsys):
    f = write(tmp_path, rows_adni3())
    ex = tmp_path / "subjects_001.txt"
    ex.write_text("999_S_0104\n")
    out, share = tmp_path / "out", tmp_path / "share"
    share.mkdir()
    PB.main([str(f), "--out", str(out), "--families", "adni3", "--exclude-subjects", str(ex), "--share", str(share)])
    chosen = {s: v for b in json.loads((out / "batches_adni3.json").read_text()).values() for s, v in b.items()}
    assert (out / "subjects_adni3_001.txt").exists() and not (out / "subjects_001.txt").exists()
    assert set(chosen) == {"999_S_0101", "999_S_0102"}                          # ADNI4 targets and the variant name are not looked for
    assert sorted(w for w, _ in chosen["999_S_0101"]["images"]) == ["flair", "fmap", "main", "t1"]
    assert sorted(w for w, _ in chosen["999_S_0102"]["images"]) == ["flair", "main"]
    text = (share / "plan_batches_summary_adni3.md").read_text()
    assert not (share / "plan_batches_summary.md").exists()                     # the original summary is never overwritten
    assert "left out (listed in --exclude-subjects) | <5" in text and "selected with a field map: ADNI3 Axial MB DTI | <5" in text
    assert "999_S" not in text and not P.output_problems(text)
    assert "Axial MB DTI NEW (<5)" in text                                       # a variant name is listed
    with pytest.raises(SystemExit, match="already holds"):                       # the original lists and earlier lists are not overwritten
        PB.main([str(f), "--out", str(out), "--families", "adni3"])
