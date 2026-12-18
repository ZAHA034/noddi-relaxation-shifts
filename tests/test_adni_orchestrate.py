"""ADNI batch orchestration (decomp/adni/orchestrate.py): synthetic converted trees zipped like an IDA download."""
import json
import os
import pathlib
import re
import sys
import zipfile

import pytest

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "decomp" / "adni"))
import orchestrate as O  # noqa: E402
import protocol_summary as P  # noqa: E402

IDS = re.compile(r"\d{3}_S_\d{4}|20\d\d-\d\d-\d\d")


def _series(root, sid, name, day, img, sc, bvals=None):
    d = root / "ADNI" / sid / name.replace(" ", "_") / f"{day}_10_00_00.0" / img
    d.mkdir(parents=True)
    stem = d / f"{sid}_{img}"
    (stem.parent / (stem.name + ".json")).write_text(json.dumps(sc))
    import nibabel as nib
    import numpy as np
    shape = (6, 6, 5) + ((len(bvals),) if bvals is not None else ())                     # odd slices, like ADNI4 Prisma
    nib.save(nib.Nifti1Image(np.ones(shape, np.int16), np.eye(4)), str(stem.parent / (stem.name + ".nii.gz")))
    if bvals is not None:
        (stem.parent / (stem.name + ".bval")).write_text(" ".join(map(str, bvals)))
        (stem.parent / (stem.name + ".bvec")).write_text("\n".join(" ".join(["0.5"] * len(bvals)) for _ in range(3)))


def make_tree(root):
    """Prisma ADNI4: three with AP (one AP under another name), one without AP. Skyra Level 2: one (not a target)."""
    multi = [0] * 2 + [500] * 2 + [1000] * 3 + [2000] * 3
    plans = [("941_S_1001", "Axial MB DTI AP (MSV21)"), ("941_S_1002", "Axial MB DTI AP (MSV21)"),
             ("941_S_1003", "Some other AP name"), ("941_S_1004", None)]
    for i, (sid, ap) in enumerate(plans):
        day = f"2024-0{i + 1}-11"
        base = dict(Manufacturer="Siemens", ManufacturersModelName="Prisma_fit", SoftwareVersions="syngo MR XA30",
                    EchoTime=0.071, TotalReadoutTime=0.05)
        pol = (dict(PhaseEncodingAxis="j"), dict(PhaseEncodingAxis="j")) if sid == "941_S_1002" else \
            (dict(PhaseEncodingDirection="j"), dict(PhaseEncodingDirection="j-"))      # 1002: XA-like, axis only
        _series(root, sid, "Axial MB DTI PA (MSV21)", day, f"I70{i}", dict(base, SeriesDescription="Axial MB DTI PA (MSV21)",
                                                                           **pol[0]), multi)
        if ap:
            _series(root, sid, ap, day, f"I71{i}", dict(base, SeriesDescription=ap, **pol[1]), [0] + [2000] * 6)
        _series(root, sid, "Accelerated Sagittal MPRAGE (MSV21)", day, f"I72{i}",
                dict(base, SeriesDescription="Accelerated Sagittal MPRAGE (MSV21)", EchoTime=0.003))
        _series(root, sid, "Sagittal 3D FLAIR (MSV22)", day, f"I73{i}",
                dict(base, SeriesDescription="Sagittal 3D FLAIR (MSV22)", EchoTime=0.39))
    _series(root, "941_S_2001", "Axial MB Level 2 dMRI PA (MSV25)", "2025-01-05", "I800",
            dict(Manufacturer="Siemens", ManufacturersModelName="Skyra", SoftwareVersions="syngo MR XA50",
                 SeriesDescription="Axial MB Level 2 dMRI PA (MSV25)", EchoTime=0.091, PhaseEncodingDirection="j"),
            [0] * 2 + [1000] * 3 + [2000] * 3)
    _series(root, "941_S_2001", "Sagittal 3D FLAIR (MSV22)", "2025-01-05", "I801",
            dict(Manufacturer="Siemens", ManufacturersModelName="Skyra", SeriesDescription="Sagittal 3D FLAIR (MSV22)",
                 EchoTime=0.39))


def zip_tree(src, dst_zip):
    with zipfile.ZipFile(dst_zip, "w") as z:
        for p in sorted(src.rglob("*")):
            if p.is_file():
                z.write(p, p.relative_to(src).as_posix())


@pytest.fixture
def batch(tmp_path, monkeypatch):
    monkeypatch.setattr(O, "MIN_BATCH_BYTES", 1000)                                # synthetic tree is about 6 kB
    """Layout initialized; batch 1 zipped into a drop folder (as if IDA Downloader had put it there)."""
    root, share, drop, raw = tmp_path / "zone", tmp_path / "share", tmp_path / "drop", tmp_path / "raw"
    O.init(root)
    raw.mkdir()
    make_tree(raw)
    drop.mkdir()
    zip_tree(raw, drop / "pilot.zip")
    return root, share, drop


def fake_runner(record):
    def run(sd, fsldir, eddy, nthr, gpu, py, th):
        record.append(gpu)
        if (sd / "READY").exists() and not (sd / "rev.json").exists():
            return dict(status="failed", step="eddy", returncode=1)
        (sd / "out").mkdir()
        (sd / "out" / "NDI.nii.gz").write_bytes(b"n")
        return dict(status="done", timing=dict(eddy=100.0, total=300.0), disk_peak=6e8, has_rev=True, eddy=eddy,
                    qc=dict(motion_abs_mean=0.3, wm_median_NDI=0.5), gpu_mem_peak_mib=2100)
    return run


def test_fetch_checks_zips(batch, tmp_path):
    root, share, drop = batch
    c = O.fetch(root, 1, zips_from=drop)
    ok = json.loads((root / "incoming" / "batch_001" / "DOWNLOAD_OK").read_text())
    assert c["ok"] and c["zips"] == 1 and len(ok["zips"][0]["sha256"]) == 64
    bad = tmp_path / "bad"
    bad.mkdir()
    (bad / "broken.zip").write_bytes(b"PK\x03\x04 not really a zip")
    c2 = O.fetch(root, 2, zips_from=bad)
    assert not c2["ok"] and (root / "incoming" / "batch_002" / "DOWNLOAD_BAD").exists()


def test_unsafe_zip_member_is_refused(batch, tmp_path):
    root, _, _ = batch
    evil = tmp_path / "evil"
    evil.mkdir()
    with zipfile.ZipFile(evil / "e.zip", "w") as z:
        z.writestr("../outside.txt", "x")
    assert not O.fetch(root, 3, zips_from=evil)["ok"]


def test_prepare_stages_target_sessions_with_hashed_keys(batch):
    root, _, drop = batch
    O.fetch(root, 1, zips_from=drop)
    c = O.prepare(root, 1, convert=False)
    assert (c["target"], c["staged"], c["with_reverse_pe"], c["without_t1"], c["without_flair"]) == (5, 5, 3, 1, 0)
    ss = O._sessions(root, 1)
    assert all(re.fullmatch(r"[0-9a-f]{12}", s.name) for s in ss)                 # no ID in folder names
    with_rev = [s for s in ss if (s / "rev.json").exists()]
    assert len(with_rev) == 3 and all((s / "main.bvec").exists() for s in ss)
    assert sum((s / "t1.nii.gz").exists() for s in ss) == 4                         # the Skyra session has no MPRAGE
    ready = [json.loads((s / "READY").read_text()) for s in ss]
    assert sorted(r["rev_polarity"] for r in ready if r["has_rev"]) == ["series name", "sidecar", "sidecar"]
    keymap = json.loads((root / "manifests" / "keymap.json").read_text())
    assert len(keymap) == 5 and {v["batch"] for v in keymap.values()} == {"batch_001"}
    assert O.prepare(root, 1, convert=False)["staged"] == 5                          # rerun does not duplicate


def test_reverse_partner_agrees_with_protocol_summary(batch):
    root, _, drop = batch
    O.fetch(root, 1, zips_from=drop)
    O.prepare(root, 1, convert=False)
    scans, _, _ = P.scan_tree(str(root / "images" / "batch_001" / "ADNI"))
    chosen, _ = P.select_participants(scans)
    for s in chosen:
        assert (O.reverse_partner(s, scans) is not None) == (P.reverse_pe_status(s, scans) == "yes")


def test_prepare_needs_a_checked_download(batch):
    root, _, _ = batch
    with pytest.raises(SystemExit, match="DOWNLOAD_OK"):
        O.prepare(root, 9, convert=False)


def test_process_finish_deletes_raw_keeps_results_and_writes_group_summary(batch):
    root, share, drop = batch
    O.fetch(root, 1, zips_from=drop)
    O.prepare(root, 1, convert=False)
    gpus = []
    c = O.process(root, 1, "/F", "eddy_cuda", ("0", "1"), 2, runner=fake_runner(gpus))
    assert c == dict(done=3, failed=2, deferred=0) and set(gpus) <= {"0", "1"} and None not in gpus
    done = [s for s in O._sessions(root, 1) if (s / "DONE").exists()]
    assert all(sorted(p.name for p in s.iterdir()) == ["DONE"] for s in done)        # inputs and work pruned
    f = O.finish(root, 1, share)
    assert f == dict(finished=True, done=3, failed=2)
    for d in ("incoming", "images", "sessions"):
        assert not (root / d / "batch_001").exists()
    assert len(list((root / "results").iterdir())) == 3
    man = json.loads((root / "manifests" / "batch_001.json").read_text())
    assert len(man["zips"]) == 1 and sorted(man["sessions"].values()) == ["done"] * 3 + ["failed"] * 2
    rep = (share / "batch_001_summary.md").read_text()
    assert P.output_problems(rep) == [] and not IDS.search(rep)
    assert "failed: <5 (eddy <5)" in rep and "QC values are summarized only when at least 5" in rep
    assert "| eddy | 100 [100, 100] |" in rep
    assert "Peak GPU memory of eddy_cuda per session (MiB): 2100 [2100, 2100]; sessions measured <5." in rep


def test_finish_waits_for_open_sessions(batch):
    root, share, drop = batch
    O.fetch(root, 1, zips_from=drop)
    O.prepare(root, 1, convert=False)
    assert O.finish(root, 1, share) == dict(finished=False, open=5)
    assert (root / "incoming" / "batch_001").exists()


def test_run_overlaps_and_finishes_batches(batch, tmp_path):
    root, share, drop = batch
    zroot = tmp_path / "zroot"
    (zroot / "batch_001").mkdir(parents=True)
    (drop / "pilot.zip").rename(zroot / "batch_001" / "pilot.zip")
    O.run(root, share, "/F", [1], zips_root=zroot, runner=fake_runner([]), jobs=1, convert=False)
    assert (share / "batch_001_summary.md").exists() and (root / "manifests" / "batch_001.json").exists()


def test_status_and_batches():
    assert O._batches("1-3,5") == [1, 2, 3, 5]


def test_finish_stops_and_deletes_nothing_when_the_summary_holds_an_id(batch, monkeypatch):
    """Planted fault: the summary text carries a subject ID. The output check must stop finish() before any deletion."""
    root, share, drop = batch
    O.fetch(root, 1, zips_from=drop)
    O.prepare(root, 1, convert=False)
    O.process(root, 1, "/F", runner=fake_runner([]))
    monkeypatch.setattr(O, "batch_summary", lambda root, k, k_cell=5: "summary 941_S_1001\n")
    with pytest.raises(SystemExit, match="nothing was deleted"):
        O.finish(root, 1, share)
    assert (root / "incoming" / "batch_001").exists() and not (share / "batch_001_summary.md").exists()


def test_same_polarity_series_is_not_a_reverse_partner():
    main = dict(pe="j", diffusion=True, _session=("s", "d"), n_dw=10, _order=("d", "a"))
    same = dict(pe="j", diffusion=True, _session=("s", "d"), n_dw=6, _order=("d", "b"))
    rev = dict(pe="j-", diffusion=True, _session=("s", "d"), n_dw=6, _order=("d", "c"))
    assert O.reverse_partner(main, [main, same]) is None
    assert O.reverse_partner(main, [main, same, rev]) is rev


def test_adopt_moves_an_unzipped_tree_in(tmp_path):
    root = tmp_path / "zone"
    O.init(root)
    raw = tmp_path / "raw"
    raw.mkdir()
    make_tree(raw)
    O.adopt(root, 1, raw / "ADNI")
    assert not (raw / "ADNI").exists() and (root / "images" / "batch_001" / "ADNI").is_dir()
    assert O.prepare(root, 1, convert=False)["staged"] == 5


def test_participant_is_processed_once_across_batches(tmp_path):
    root = tmp_path / "zone"
    O.init(root)
    for k in (1, 2):
        raw = tmp_path / f"raw{k}"
        raw.mkdir()
        make_tree(raw)
        O.adopt(root, k, raw / "ADNI")
    assert O.prepare(root, 1, convert=False)["staged"] == 5
    c = O.prepare(root, 2, convert=False)
    assert c["staged"] == 0 and c["in_earlier_batch"] == 5


def test_targets_take_adni4_prisma_and_skyra_xa50_only():
    s = lambda model, series: dict(model=model, series=series)  # noqa: E731
    t = O.TARGETS[O.DEFAULT_TARGET]
    assert t(s("Prisma_fit", "Axial MB DTI PA (MSV21)")) and t(s("Skyra", "Axial MB Level 2 dMRI PA (MSV25)"))
    assert not t(s("Skyra", "Axial MB Level 2 DTI PA (MSV22)"))                       # VE11C Skyra, TE 71
    assert not t(s("Prisma", "Axial MB DTI"))                                         # ADNI3 Prisma
    assert not t(s("MAGNETOM Vida", "Axial MB Level 2 dMRI PA (MSV25)"))
    assert not O.TARGETS["prisma-adni4"](s("Skyra", "Axial MB Level 2 dMRI PA (MSV25)"))


def test_prisma_only_target_leaves_skyra_out(batch):
    root, _, drop = batch
    O.fetch(root, 1, zips_from=drop)
    assert O.prepare(root, 1, target="prisma-adni4", convert=False)["staged"] == 4


def test_no_target_session_stops_prepare_and_keeps_raw_data(batch, monkeypatch):
    """A batch in which no session matches the target must stop at prepare and must never be finished (deleted)."""
    root, share, drop = batch
    O.fetch(root, 1, zips_from=drop)
    monkeypatch.setitem(O.TARGETS, "none", lambda s: False)
    with pytest.raises(SystemExit, match="no session matched the processing target"):
        O.prepare(root, 1, target="none", convert=False)
    assert O.finish(root, 1, share)["finished"] is False
    assert (root / "images" / "batch_001").exists() and (root / "incoming" / "batch_001").exists()
    assert not (share / "batch_001_summary.md").exists()


def test_errors_shows_failed_step_with_paths_and_ids_masked(batch):
    root, share, drop = batch
    O.fetch(root, 1, zips_from=drop)
    O.prepare(root, 1, convert=False)

    def failing(sd, *a):
        (sd / "work").mkdir(exist_ok=True)
        (sd / "work" / "steps.log").write_text("$ /Users/someone/fsl/bin/topup --imain=b0s\n"
                                                "topup: image size must be even in /Users/someone/run/x\n"
                                                "subject 941_S_1001 failed\n")
        return dict(status="failed", step="topup", returncode=1)
    O.process(root, 1, "/F", runner=failing)
    O.finish(root, 1, share)
    out = "\n".join(O.errors(root, 1))
    assert "step topup; returncode 1" in out and "<path>" in out and "[line withheld]" in out
    assert "/Users/" not in out and "941_S_1001" not in out and P.output_problems(out) == []


def test_quartiles_stay_inside_the_data():
    """The pilot summary (two sessions) printed a lower quartile of -0.005 s for a 0.00/0.02 s step: the default
    'exclusive' method of statistics.quantiles extrapolates beyond the data for small n. Quartiles must lie in the data range."""
    for vals in ([0.0, 0.02], [9.78, 31.0], [5.0], [1.0, 2.0, 3.0], list(range(25))):
        s = O._q(vals)
        med, rest = s.split(" [")
        lo, hi = (float(x) for x in rest.rstrip("]").split(","))
        assert min(vals) <= lo <= float(med) <= hi <= max(vals), (vals, s)


def test_noddi_medians_withheld_until_the_analysis_plan_is_frozen(batch, monkeypatch):
    """The analysis plan is written after processing starts, so batch summaries must not show white-matter NODDI values
    before ANALYSIS_PLAN.md is frozen; motion QC stays visible."""
    root, share, drop = batch
    O.fetch(root, 1, zips_from=drop)
    O.prepare(root, 1, convert=False)
    O.process(root, 1, "/F", "eddy_cuda", ("1",), 4, runner=fake_runner([]))
    monkeypatch.setattr(O.PL, "plan_frozen", lambda: False)
    rep = O.batch_summary(root, 1, k_cell=2)
    assert "| motion_abs_mean |" in rep and "wm_median" not in rep
    assert "White-matter NDI, ODI and FWF medians are withheld until the analysis plan is frozen" in rep
    monkeypatch.setattr(O.PL, "plan_frozen", lambda: True)
    rep = O.batch_summary(root, 1, k_cell=2)
    assert "| wm_median_NDI | 0.5 [0.5, 0.5] |" in rep and "withheld" not in rep


@pytest.mark.parametrize("members", [{"notice.txt": "x" * 150},                       # IDA served a 290-byte zip (2026-11-26)
                                     {"ADNI/": None},                                   # folder entry only
                                     {}])                                               # empty archive
def test_fetch_refuses_zips_without_images(tmp_path, monkeypatch, members):
    monkeypatch.setattr(O, "MIN_BATCH_BYTES", 0)
    root, drop = tmp_path / "zone", tmp_path / "drop"
    O.init(root)
    drop.mkdir()
    with zipfile.ZipFile(drop / "batch001_dataset.zip", "w") as z:
        for name, text in members.items():
            z.writestr(name, "" if text is None else text)
    c = O.fetch(root, 1, zips_from=drop)
    assert not c["ok"] and (root / "incoming" / "batch_001" / "DOWNLOAD_BAD").exists()
    assert not (root / "incoming" / "batch_001" / "DOWNLOAD_OK").exists()


def test_fetch_refuses_a_batch_far_too_small(tmp_path):
    """Default floor: a batch of images is gigabytes; a few kilobytes under ADNI/ is not a download."""
    root, drop, raw = tmp_path / "zone", tmp_path / "drop", tmp_path / "raw"
    O.init(root)
    raw.mkdir()
    make_tree(raw)
    drop.mkdir()
    zip_tree(raw, drop / "small.zip")
    assert O.MIN_BATCH_BYTES >= 1_000_000
    c = O.fetch(root, 1, zips_from=drop)
    assert not c["ok"] and c["bad"] == 0
    bad = json.loads((root / "incoming" / "batch_001" / "DOWNLOAD_BAD").read_text())
    assert bad["too_small"] is True


def test_refetch_removes_a_leftover_notice_zip_but_keeps_a_partial_download(tmp_path, monkeypatch):
    """wget --continue would append to a leftover IDA notice zip (290 bytes, wrong-IP README, 2026-11-26); a partial
    real download (large) is kept so wget can resume it."""
    root = tmp_path / "zone"
    O.init(root)
    d = root / "incoming" / "batch_001"
    d.mkdir(parents=True)
    with zipfile.ZipFile(d / "batch001_dataset.zip", "w") as z:
        z.writestr("README.txt", "x" * 238)
    (d / "batch002_part.zip").write_bytes(b"\0" * 2_000_000)
    urls = tmp_path / "urls.txt"
    urls.write_text("https://example.invalid/a.zip\n")
    O.fetch(root, 1, urls=urls, wget="true")
    assert not (d / "batch001_dataset.zip").exists() and (d / "batch002_part.zip").exists()


def _prepared(batch):
    root, share, drop = batch
    O.fetch(root, 1, zips_from=drop)
    O.prepare(root, 1, convert=False)
    return root, share


def test_stop_file_defers_sessions_and_leaves_them_ready(batch):
    root, _ = _prepared(batch)
    (root / "STOP").write_text("")
    c = O.process(root, 1, "/F", "eddy_cuda", ("1",), 4, runner=fake_runner([]))
    assert c["done"] == 0 and c["failed"] == 0 and c["deferred"] == 5
    ss = O._sessions(root, 1)
    assert all((s / "READY").exists() and not (s / "DONE").exists() and not (s / "FAILED").exists() for s in ss)
    assert any("stop requested" in line for line in O.status(root))


def test_interrupted_sessions_are_retried_but_real_failures_are_not(batch):
    root, _ = _prepared(batch)
    ss = O._sessions(root, 1)
    (ss[0] / "FAILED").write_text(json.dumps(dict(step="eddy", returncode=-15)))     # killed by the stop signal
    (ss[1] / "FAILED").write_text(json.dumps(dict(step="eddy", returncode=1)))       # a real failure
    ran = []
    def runner(sd, *a):
        ran.append(sd.name)
        return dict(status="done", timing=dict(total=1.0), disk_peak=1, has_rev=True, eddy="eddy_cuda", qc={})
    for s in ss:
        if (s / "FAILED").exists():
            continue
        (s / "out").mkdir()
    (ss[0] / "out").mkdir()
    O.process(root, 1, "/F", "eddy_cuda", ("1",), 4, runner=runner)
    assert ss[0].name in ran and ss[1].name not in ran
    assert (root / "results" / ss[0].name).exists() and (ss[1] / "FAILED").exists()


def test_progress_log_has_times_keys_and_no_ids(batch):
    root, _ = _prepared(batch)
    O.process(root, 1, "/F", "eddy_cuda", ("1",), 4, runner=fake_runner([]))
    log = (root / "logs" / "progress.log").read_text()
    assert log.count("\tstart\t") == 5 and log.count("\tdone\t") == 3 and log.count("\tfailed\t") == 2
    assert re.search(r"^20\d\d-\d\d-\d\d \d\d:\d\d:\d\d\tbatch_001\tstart\t[0-9a-f]{12}$", log, re.M)
    assert not re.search(r"\d{3}_S_\d{4}", log) and "2024-0" not in log            # run times only; no ID, no scan date


def test_run_skips_finished_batches_and_stops_on_request(batch, capsys):
    root, share, drop = batch
    O.fetch(root, 1, zips_from=drop)
    O.prepare(root, 1, convert=False)
    O.process(root, 1, "/F", "eddy_cuda", ("1",), 4, runner=fake_runner([]))
    O.finish(root, 1, share)
    capsys.readouterr()
    O.run(root, share, "/F", [1], runner=fake_runner([]))              # finished batch: no fetch, no prepare
    out = capsys.readouterr().out
    assert "batch_001: already finished; skipped" in out and not (root / "incoming" / "batch_001").exists()
    (root / "STOP").write_text("")
    O.run(root, share, "/F", [2], runner=fake_runner([]))
    out = capsys.readouterr().out
    assert "stopped on request" in out and not (root / "incoming" / "batch_002").exists()


def test_stop_during_processing_leaves_the_batch_open_for_resume(batch, capsys):
    """STOP appears while a batch runs: remaining sessions are deferred, the batch is not finished (raw data kept), and the
    same run command afterwards (STOP removed) processes only what is left and then finishes."""
    root, share, drop = batch
    O.fetch(root, 1, zips_from=drop)
    calls = []
    base = fake_runner([])

    def stopping(sd, *a):
        calls.append(sd.name)
        if len(calls) == 1:
            (root / "STOP").write_text("")
        return base(sd, *a)
    O.run(root, share, "/F", [1], convert=False, eddy="eddy_cuda", gpus=("1",), workers=1, runner=stopping)
    out = capsys.readouterr().out
    assert "stopped on request" in out and "deferred 4" in out
    assert not (root / "manifests" / "batch_001.json").exists() and (root / "incoming" / "batch_001").exists()
    (root / "STOP").unlink()
    O.run(root, share, "/F", [1], convert=False, eddy="eddy_cuda", gpus=("1",), workers=1, runner=stopping)
    assert len(calls) == 5 and (root / "manifests" / "batch_001.json").exists()
    assert "batch_001 finished" in capsys.readouterr().out
