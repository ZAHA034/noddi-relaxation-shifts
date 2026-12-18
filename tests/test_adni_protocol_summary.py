"""ADNI protocol summary (decomp/adni/protocol_summary.py): synthetic data only, each check beside a planted fault."""
import json
import math
import pathlib
import re
import sys

import pytest

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "decomp" / "adni"))
import protocol_summary as P  # noqa: E402

RULE_DOC = HERE.parent / "decomp" / "adni" / "GROUPING_RULE.md"
FIXED = ("TE_SPLIT", "MIN_SHELLS", "MIN_B_HIGH", "MIN_GROUP", "MIN_TE_LEVELS", "MIN_TE_SPAN", "MIN_TE_SD", "MIN_PAIR_DIFF")
ID_DATE_PATH = re.compile(r"\d{3}_S_\d{4,5}|I[78]\d{5}|20[0-9]{2}-\d{2}-\d{2}|20[0-9]{6}|/tmp|/home|pytest-of")


def test_selftest_passes(capsys):
    P.selftest()
    assert "selftest passed" in capsys.readouterr().out


def test_written_summary_has_no_id_date_or_path(tmp_path):
    """The file a user would share: written through main(), then read back and checked by an independent pattern."""
    data, out = tmp_path / "ADNI", tmp_path / "summary.md"
    P.make_synthetic(str(data))
    P.main([str(data), "--out", str(out)])
    text = out.read_text(encoding="utf-8")
    assert P.output_problems(text) == []
    assert not ID_DATE_PATH.search(text) and str(tmp_path) not in text
    assert "| SIEMENS | Prisma | 71 | 45 | 24 |" in text
    assert "| 0,1000,2000 | 3 | 1000:48/2000:60 | <5 | <5 |" in text   # GE b rounded to the nearest 50
    assert "Axial MB DTI" in text                                      # series names survive the filter


@pytest.mark.parametrize("planted,kind", [
    ("DTI 941_S_12345", "subject ID"),
    ("DTI 2024-05-01", "date"),
    ("DTI 20240501", "date"),
    ("DTI I1234567", "image ID"),
    ("/home/user/ADNI/dti", "path"),
    ("C:\\ADNI\\dti", "path"),
])
def test_output_check_catches_planted_value(tmp_path, monkeypatch, planted, kind):
    """Planted fault: both earlier layers (text filter, path-token check) are switched off and an identifying value sits
    in a header field. The output check alone must stop the run, and no file may be written."""
    data, out = tmp_path / "ADNI", tmp_path / "summary.md"
    P.make_synthetic(str(data))
    p = next(data.rglob("*Axial_MB_DTI*.json"))
    sc = json.loads(p.read_text())
    sc["SeriesDescription"] = planted
    p.write_text(json.dumps(sc))
    monkeypatch.setattr(P, "safe_text", lambda v, tokens: "not recorded" if v is None else str(v))
    monkeypatch.setattr(P, "leak_check", lambda report, tokens: [])
    assert kind in P.output_problems(planted)
    with pytest.raises(SystemExit, match="nothing was written"):
        P.main([str(data), "--out", str(out)])
    assert not out.exists()


def test_output_check_passes_protocol_text():
    ok = ("| SIEMENS | Prisma | Axial MB DTI PA/AP (MSV21) | 0,500,1000,2000 | 1000:48/2000:60 | shells (s/mm2) |\n"
          "intercept SE inflation sqrt(1 + (mean/SD)^2) = 8.01. Sidecars read: 29105. b >= 1500. TE 83.5 ms.")
    assert P.output_problems(ok) == []


def test_cross_tab_counts_sessions_and_participants(tmp_path):
    """One Prisma participant has two sessions: 25 sessions, 24 participants in the same row."""
    P.make_synthetic(str(tmp_path))
    rep = P.run(str(tmp_path))
    assert "| SIEMENS | Prisma | Axial MB DTI | 71 | 0,500,1000,2000 | 114 | no | 25 | 24 |" in rep
    assert "| SIEMENS | Skyra | Axial DTI | 87 | 0,1000 | 41 | no | <5 | <5 |" in rep


def test_id_planted_in_series_name_is_withheld(tmp_path):
    P.make_synthetic(str(tmp_path))
    p = next(tmp_path.rglob("*Axial_MB_DTI*.json"))
    sc = json.loads(p.read_text())
    sc["SeriesDescription"] = "DTI 941_S_9999"
    p.write_text(json.dumps(sc))
    rep = P.run(str(tmp_path))
    assert "941_S_9999" not in rep and "[withheld]" in rep


def test_leak_check_stops_when_filter_is_disabled(tmp_path, monkeypatch):
    """Planted fault: the text filter and the output check let everything through and a subject folder name sits in a
    header field. The path-token check alone must stop the run."""
    P.make_synthetic(str(tmp_path))
    sid = next(d.name for d in tmp_path.iterdir() if re.match(r"\d{3}_S_\d{4}$", d.name))
    p = next((tmp_path / sid).rglob("*.json"))
    sc = json.loads(p.read_text())
    sc["SeriesDescription"] = f"run {sid}"
    p.write_text(json.dumps(sc))
    monkeypatch.setattr(P, "safe_text", lambda v, tokens: "not recorded" if v is None else str(v))
    monkeypatch.setattr(P, "output_problems", lambda report: [])
    with pytest.raises(SystemExit, match="path component"):
        P.run(str(tmp_path))


def test_small_cells_and_warnings(tmp_path):
    P.make_synthetic(str(tmp_path))
    rep = P.run(str(tmp_path), k=5)
    assert "| GE | SIGNA Premier | 85 | <5 | <5 |" in rep and "| GE | SIGNA Premier | 84 | <5 | <5 |" in rep
    assert "| GE | signa premier | Axial HB dMRI | 0,1000,2000 | 108 | unknown | 85.1 | <5 participants | <5 | no |" in rep
    assert "PatientName (<5)" in rep and "unreadable sidecar: 1" in rep
    rep2 = P.run(str(tmp_path), k=2)
    assert "| GE | SIGNA Premier | 85 | 2 | 2 |" in rep2


def test_main_hides_internal_error_text(tmp_path, monkeypatch):
    def boom(*a, **k):
        raise RuntimeError(f"cannot open {tmp_path}/123_S_4567/file.json")
    monkeypatch.setattr(P, "run", boom)
    with pytest.raises(SystemExit) as e:
        P.main([str(tmp_path)])
    assert "123_S_4567" not in str(e.value) and str(tmp_path) not in str(e.value)


def test_shells_and_te():
    assert P.shells([0, 5, 995, 1005, 2000]) == ("0,1000,2000", 2, "1000:2/2000:1")
    assert P.te_ms({"EchoTime": 0.0855}) == 86 and P.te_ms({"EchoTime": 91}) == 91 and P.te_ms({}) is None
    assert P.te_raw_ms({"EchoTime": 0.0835}) == 83.5          # float noise removed


def _rows(tes):
    return [dict(te_raw=t) for t in sorted(tes)]


def test_te_split_keeps_one_protocol_together():
    """69.8 and 70.2 ms (across a 5 ms bin edge) stay one group; a range over 5 ms is cut at the largest gap."""
    tes = lambda parts: [[r["te_raw"] for r in p] for p in parts]  # noqa: E731
    assert tes(P.split_by_te(_rows([69.8, 70.2]))) == [[69.8, 70.2]]
    assert tes(P.split_by_te(_rows([80, 85]))) == [[80, 85]]                      # exactly 5 ms: not cut
    assert tes(P.split_by_te(_rows([71, 71, 85, 85.5, 91]))) == [[71, 71], [85, 85.5], [91]]
    assert tes(P.split_by_te(_rows([70, 73, 76]))) == [[70], [73, 76]]            # equal gaps: cut at the lowest


def test_count_levels():
    assert P.count_levels([70, 75, 80]) == 2          # 75 is within 5 ms of 70; 80 is not
    assert P.count_levels([69.8, 70.2, 91]) == 2
    assert P.count_levels([70, 80, 95]) == 3


@pytest.mark.parametrize("s,scheme", [
    (dict(model="Prisma_fit", series="Axial MB DTI PA/AP (MSV21)", software="syngo MR XA30", scheme=None), "monopolar"),
    (dict(model="Skyra", series="Axial MB Level 2 dMRI (MSV25)", software="syngo MR XA50", scheme=None), "monopolar"),
    (dict(model="MAGNETOM Vida", series="Axial MB DTI", software="syngo MR XA20", scheme=None), "bipolar"),
    (dict(model="MAGNETOM Vida", series="Axial MB DTI", software="syngo MR XA50", scheme=None), "monopolar"),
    (dict(model="Skyra", series="Axial MB Level 2 DTI PA (MSV22)", software="syngo MR E11", scheme=None), "monopolar"),
    (dict(model="MAGNETOM Vida", series="Axial MB DTI s3 p2", software="Numaris/X VA20A", scheme=None), "bipolar"),
    (dict(manufacturer="GE MEDICAL SYSTEMS", model="SIGNA Premier", series="Axial HB dMRI (MS21)", software="30.1",
          scheme=None), "monopolar"),
    (dict(manufacturer="Philips Medical Systems", model="Ingenia", series="Axial MB dMRI PA (MSV21)", software="5.6.1",
          scheme=None), "monopolar"),
    (dict(manufacturer="SIEMENS", model="Skyra", series="Axial DTI", software="syngo MR E11", scheme=None), "unknown"),
    (dict(model="SIGNA Premier", series="Axial HB dMRI", software="MR30.1", scheme="Bipolar"), "bipolar"),
    (dict(model="Prisma", series="Axial MB DTI", software="syngo MR E11", scheme="Bipolar"), "conflict"),
])
def test_scheme_by_rule(s, scheme):
    assert P.scheme_of(s) == scheme


def test_first_session_only_and_flair_required(tmp_path):
    """Prisma: 24 participants (one with a second session) enter once each. Skyra multi-shell: 23 scanned, 2 without
    FLAIR, so 21 enter. Single-shell Skyra scans are not eligible."""
    P.make_synthetic(str(tmp_path))
    scans, _, _ = P.scan_tree(str(tmp_path))
    chosen, no_flair = P.select_participants(scans)
    g = {(x["model"], x["te"], x["scheme"]): x["n"] for x in P.groups_of(chosen)}
    assert g == {("prisma", 71.0, "monopolar"): 24, ("skyra", 91.0, "monopolar"): 21,
                 ("signa premier", 85.1, "unknown"): 3, ("vida", 91.0, "bipolar"): 3}
    assert no_flair == 2
    assert all(s["_session"][1].startswith("2024") for s in chosen)   # the earlier session, not 2025


def _g(man, te, n, scheme="monopolar"):
    return dict(key=(man, f"m{te}", "s", "0,1000,2000", 108, scheme), man=man, scheme=scheme, te=te, n=n)


@pytest.mark.parametrize("groups,tier", [
    ([_g("SIEMENS", 70, 30), _g("GE", 80, 30), _g("PHILIPS", 95, 30)], "A"),
    ([_g("SIEMENS", 70, 30), _g("SIEMENS", 90, 25)], "B"),
    ([_g("SIEMENS", 70, 30), _g("SIEMENS", 90, 25, "bipolar")], "C"),   # different scheme
    ([_g("GE", 70, 30, "unknown"), _g("GE", 90, 25, "unknown")], "C"),  # scheme unknown: no clean pair
    ([_g("SIEMENS", 70, 30), _g("GE", 90, 25)], "C"),                   # different manufacturer
    ([_g("SIEMENS", 70, 30), _g("SIEMENS", 80, 25)], "C"),              # 10 ms apart: below the pair threshold
    ([_g("SIEMENS", 70, 20), _g("GE", 75, 20), _g("GE", 80, 20)], "C"),  # two levels, span 10 ms
    ([_g("SIEMENS", 70, 19), _g("SIEMENS", 90, 19)], "D"),              # no group reaches 20
])
def test_feasibility_tiers(groups, tier):
    assert P.feasibility(groups)["tier"] == tier


def test_feasibility_size_threshold_is_exact():
    """Mutation guard: 20 participants enter, 19 do not."""
    assert P.feasibility([_g("SIEMENS", 70, 20), _g("SIEMENS", 90, 20)])["tier"] == "B"
    assert P.feasibility([_g("SIEMENS", 70, 20), _g("SIEMENS", 90, 19)])["tier"] == "C"


def test_pair_choice_is_largest_te_difference():
    f = P.feasibility([_g("SIEMENS", 70, 40), _g("SIEMENS", 85, 60), _g("SIEMENS", 90, 21), _g("GE", 100, 30)])
    assert [g["te"] for g in f["pair"]] == [70, 90]


def test_inflation_matches_manuscript_closed_form():
    """Equal weights at the eight ON-Harmony TEs give the extrapolation SE ratio of Table S13(f), 7.14."""
    tes = [70.6, 89, 98, 68, 69.65, 92, 92, 96.4]
    f = P.feasibility([_g("X", t, 20) for t in tes])
    assert round(f["inflation"], 2) == 7.14
    m = sum(tes) / 8
    assert math.isclose(f["sd"], math.sqrt(sum((t - m) ** 2 for t in tes) / 8))   # population SD, not sample SD


def test_eligibility_needs_two_shells_and_one_at_1500():
    base = dict(diffusion=True, te_raw=80.0)
    assert P.eligible(dict(base, nz=[1000, 2000]))
    assert P.eligible(dict(base, nz=[500, 1500]))
    assert not P.eligible(dict(base, nz=[500, 1000]))          # two shells, none at b >= 1500
    assert not P.eligible(dict(base, nz=[2000]))               # one shell
    assert not P.eligible(dict(base, nz=[1000, 2000], te_raw=None))


def _doc_values(text):
    line = next(l for l in text.splitlines() if l.startswith("고정 값:"))
    return {k: float(v) for k, v in re.findall(r"([A-Z_]+)=([0-9.]+)", line)}


def _doc_scheme_rows(text):
    rows = []
    for l in text.splitlines():
        m = re.match(r"^\| `([^`]*)` \| `([^`]*)` \| `([^`]*)` \| `([^`]*)` \| (monopolar|bipolar) \|", l)
        if m:
            rows.append(m.groups())
    return tuple(rows)


def _mismatches(text):
    doc = _doc_values(text)
    bad = sorted(k for k in FIXED if k not in doc or not math.isclose(doc[k], float(getattr(P, k))))
    return bad + (["SCHEME_TABLE"] if _doc_scheme_rows(text) != tuple(P.SCHEME_TABLE) else [])


def test_constants_and_scheme_table_match_grouping_rule_document(monkeypatch):
    text = RULE_DOC.read_text(encoding="utf-8")
    assert _mismatches(text) == []
    monkeypatch.setattr(P, "MIN_GROUP", 19)                  # planted fault: the code drifts from the fixed rule
    assert _mismatches(text) == ["MIN_GROUP"]
    monkeypatch.setattr(P, "MIN_GROUP", 20)
    drifted = P.SCHEME_TABLE[:4] + (("", "vida", "", "xa20", "monopolar"),) + P.SCHEME_TABLE[5:]
    monkeypatch.setattr(P, "SCHEME_TABLE", drifted)
    assert _mismatches(text) == ["SCHEME_TABLE"]


def _s(sess, pe, diffusion=True, series="x"):
    return dict(_session=("s1", sess), pe=pe, diffusion=diffusion, series=series)


def test_reverse_pe_is_found_by_session_and_polarity_not_name():
    main = _s("2024-01-01", "j-")
    assert P.reverse_pe_status(main, [main, _s("2024-01-01", "j", series="Axial MB DTI AP (MSV21)")]) == "yes"
    assert P.reverse_pe_status(main, [main, _s("2024-02-02", "j")]) == "no"            # other session
    assert P.reverse_pe_status(main, [main, _s("2024-01-01", "j-")]) == "no"           # same polarity (mutation guard)
    assert P.reverse_pe_status(main, [main, _s("2024-01-01", "i")]) == "no"            # other axis
    assert P.reverse_pe_status(main, [main, _s("2024-01-01", "j", diffusion=False)]) == "no"   # not a diffusion series
    assert P.reverse_pe_status(main, [main, _s("2024-01-01", None)]) == "unknown"      # partner polarity missing
    nopol = _s("2024-01-01", None)
    assert P.reverse_pe_status(nopol, [nopol, _s("2024-01-01", "j")]) == "unknown"     # main polarity missing


def test_fieldmap_is_found_in_the_same_session():
    main = _s("2024-01-01", "j-")
    assert P.has_fieldmap(main, [main, _s("2024-01-01", None, False, "Axial Field Mapping")])
    assert P.has_fieldmap(main, [main, _s("2024-01-01", None, False, "B0 field map")])
    assert not P.has_fieldmap(main, [main, _s("2024-03-03", None, False, "Field Mapping")])


def test_group_table_counts_distortion_inputs(tmp_path):
    """Prisma: AP (same name stem) for 20 of 24. Skyra: AP with another name for 8 of the 21 entered. Vida: field map."""
    P.make_synthetic(str(tmp_path))
    rep = P.run(str(tmp_path))
    assert "| 0,500,1000,2000 | 114 | monopolar | 71 | 71-71 | 24 | yes | 20 | 0 |" in rep
    assert "| 0,1000,2000 | 108 | monopolar | 91 | 91-91 | 21 | yes | 8 | 0 |" in rep
    assert "| vida | Axial MB DTI | 0,500,1000,2000 | 114 | bipolar | 91 | <5 participants | <5 | no | 0 | <5 |" in rep
    assert ("reverse-PE dMRI, polarity in sidecars 28; reverse-PE dMRI, polarity from series names 0; field map only <5; "
            "polarity unknown 0; neither 20.") in rep


def test_model_is_read_from_the_bids_key_and_the_old_spelling(tmp_path):
    """dcm2niix writes ManufacturersModelName (BIDS). A model that is «not recorded» in a real summary was this bug."""
    for i, key in enumerate(("ManufacturersModelName", "ManufacturerModelName")):
        d = tmp_path / f"9{i}1_S_100{i}" / "s" / "2024-01-0{0}_x".format(i + 1)
        d.mkdir(parents=True)
        (d / "a.json").write_text(json.dumps({key: "Prisma_fit", "EchoTime": 0.071}))
    scans, _, _ = P.scan_tree(str(tmp_path))
    assert sorted(s["model"] for s in scans) == ["Prisma_fit", "Prisma_fit"]


def test_polarity_from_series_name_only_when_the_sidecar_lacks_it():
    main = dict(_session=("s1", "d"), pe=None, pe_axis="j", diffusion=True, series="Axial MB DTI PA (MSV21)",
                n_dw=114, _order=("d", "a"))
    ap = dict(_session=("s1", "d"), pe=None, pe_axis="j", diffusion=True, series="Axial MB DTI AP (MSV21)",
              n_dw=6, _order=("d", "b"))
    assert P.reverse_pe_partner(main, [main, ap]) == (ap, "series name")
    same = dict(ap, series="Axial MB DTI PA (MSV21)")
    assert P.reverse_pe_partner(main, [main, same]) == (None, "unknown")             # names do not oppose
    other_axis = dict(ap, pe_axis="i")
    assert P.reverse_pe_partner(main, [main, other_axis])[0] is None
    m2, a2 = dict(main, pe="j"), dict(ap, pe="j")                                       # both polarities known and equal
    assert P.reverse_pe_partner(m2, [m2, a2])[0] is None                               # names cannot override sidecars


def _strip_participant_keys(data, site_key):
    for f in pathlib.Path(data).rglob("*.json"):
        try:
            sc = json.loads(f.read_text())
        except ValueError:
            continue
        for k in P.PII_KEYS:
            sc.pop(k, None)
        if site_key:
            sc[site_key] = "Site 0"
        f.write_text(json.dumps(sc))


def test_identifying_keys_message_separates_site_keys_from_participant_keys(tmp_path):
    """dcm2niix -ba y keeps scanner-site keys (seen in the 2026-11-26 pilot: DeviceSerialNumber, InstitutionName in every
    sidecar although the conversion used -ba y). Then the summary must not tell the user to rerun with -ba y; a
    participant key (PatientName in the synthetic tree) must still trigger that instruction."""
    data, out = tmp_path / "d", tmp_path / "o.md"
    P.make_synthetic(str(data))
    P.main([str(data), "--out", str(out)])
    sec7 = out.read_text().split("## 7.")[1].split("## 8.")[0]
    assert "PatientName" in sec7 and "Rerun dcm2niix with -ba y" in sec7
    _strip_participant_keys(data, "DeviceSerialNumber")
    P.main([str(data), "--out", str(out)])
    text = out.read_text()
    sec7 = text.split("## 7.")[1].split("## 8.")[0]
    assert "DeviceSerialNumber" in sec7 and "does not remove" in sec7 and "Rerun" not in sec7
    assert "Site 0" not in text and P.output_problems(text) == []
    _strip_participant_keys(data, None)
    for f in pathlib.Path(data).rglob("*.json"):
        try:
            sc = json.loads(f.read_text())
        except ValueError:
            continue
        sc.pop("DeviceSerialNumber", None)
        f.write_text(json.dumps(sc))
    P.main([str(data), "--out", str(out)])
    assert out.read_text().split("## 7.")[1].split("## 8.")[0].strip().splitlines()[-1] == "none"
