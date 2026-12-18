"""Batch orchestration of the ADNI processing: download, check, convert, stage, process, verify, delete raw data.

Layout under --root (the data zone; AI tools do not read it):
  incoming/batch_NNN/         zips (from an IDA URL list or moved in) and DOWNLOAD_OK or DOWNLOAD_BAD
  images/batch_NNN/           extracted DICOM and dcm2niix outputs
  sessions/batch_NNN/<key>/   role files, READY, then DONE or FAILED; work/ and out/ while running
  results/<key>/              kept outputs of processed sessions (NODDI maps, FA, MD, mask, motion, qc, timing)
  manifests/                  batch_NNN.json (what was downloaded, processed and deleted), keymap.json (key → participant,
                              date; needed later to join diagnoses)
  logs/                       batch_NNN.log (paths and tool messages)
--share lies outside the root and receives only group summaries that pass the output check of protocol_summary.py.
Session keys are hashes, so folder names in the root carry no participant ID.

    python orchestrate.py init    --root R
    python orchestrate.py fetch   --root R --batch 1 (--urls urls_001.txt | --zips-from DIR)
    python orchestrate.py adopt   --root R --batch 1 --images-from DIR   (an ADNI tree already unzipped by hand)
    python orchestrate.py prepare --root R --batch 1 [--no-convert] [--target adni4-prisma-skyra]
    python orchestrate.py process --root R --batch 1 --fsldir F [--eddy eddy_cuda --gpus 0,1 --workers 2]
    python orchestrate.py finish  --root R --batch 1 --share S
    python orchestrate.py run     --root R --share S --fsldir F --batches 1-8 --urls-dir U [--eddy eddy_cuda --gpus 0,1]
    python orchestrate.py status  --root R
    python orchestrate.py errors  --root R --batch 1   (failed steps and log tails, paths and IDs masked; for pasting)

Field-map diagnostic of plan 19-6 (opt-in; without these options every command behaves as before):
    python orchestrate.py prepare --root R --batch 1 --target all --fieldmap --only-keys K.json
    python orchestrate.py process --root R --batch 1 --fsldir F --eddy eddy_cuda --fieldmap --field-sign +1|-1
--only-keys stages only the session keys of the list (fieldmap19.py sample or pilot); --fieldmap needs it, stages the field map
of the session as fmap_mag and fmap_phase (chosen from the sidecars), stops before staging when a field map of the list does not
match the protocol (echo times, manufacturer) and adds has_fmap and fmap_dte_ms to READY. process --fieldmap needs --field-sign
(no default). manifests/fieldmap19.json keeps the key list, the sign, the eddy and the FSL version of the root; a root prepared
from the sample list (the main run) is processed only with the sign, eddy and FSL version of the pilot's sign record
(fmap19_sign.json beside the list, written by fieldmap19.py signcheck).
One download for several roots (plan 19-6): fetch --zips-from DIR --zips-keep, or run --zips-root DIR --zips-keep, links the zips
instead of moving them; DIR must lie outside the root and is never deleted by finish (which deletes the root's incoming/batch_NNN).

Every command prints counts only. Python 3.8+; nibabel and numpy are needed for processing (the AMICO environment).
"""
from __future__ import annotations

import argparse
import collections
import concurrent.futures
import datetime
import hashlib
import json
import math
import os
import pathlib
import queue
import re
import shutil
import statistics
import subprocess
import sys
import threading
import zipfile

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import convert_dicom as C  # noqa: E402
import pipeline as PL  # noqa: E402
import protocol_summary as P  # noqa: E402

T1 = re.compile(r"mprage|spgr|\bt1\b", re.I)
_PRISMA4 = lambda s: ("prisma" in str(s["model"] or "").lower()  # noqa: E731
                      and "axial mb dti" in str(s["series"] or "").lower() and "(msv21)" in str(s["series"] or "").lower())
_SKYRA_XA50 = lambda s: ("skyra" in str(s["model"] or "").lower()  # noqa: E731
                         and "axial mb level 2 dmri" in str(s["series"] or "").lower()
                         and "(msv25)" in str(s["series"] or "").lower())
TARGETS = {
    "adni4-prisma-skyra": lambda s: _PRISMA4(s) or _SKYRA_XA50(s),     # ADNI4 Prisma (TE 71) + Advanced Skyra XA50 (TE 91)
    "prisma-adni4": _PRISMA4,
    "all": lambda s: True,
}
DEFAULT_TARGET = "adni4-prisma-skyra"
SUBDIRS = ("incoming", "images", "sessions", "results", "manifests", "logs")
FMAP_SERIES = re.compile(r"field.?map", re.I)  # plan 19-6: a field-map series of the session (prepare --fieldmap)
FMAP_MARK = PL.FMAP_MARK                      # manifests/: key list, field sign, eddy and FSL version (prepare / process --fieldmap)
# Plan 19-6: the protocol of the field map, from the public ADNI3 protocol documents (ADNI3 Advanced Prisma and Advanced Vida,
# «Field Mapping»: dual-echo GRE, TE1 4.92 ms, TE2 7.38 ms, magnitude and phase reconstructed; Siemens).
FMAP_TE_MS = (4.92, 7.38)
FMAP_TE_TOL_MS = 0.01
FMAP_MANUFACTURER = "siemens"


def bname(k: int) -> str:
    return f"batch_{k:03d}"


def init(root) -> None:
    os.umask(0o077)
    for d in SUBDIRS:
        (pathlib.Path(root) / d).mkdir(parents=True, exist_ok=True)


def logf(root, k):
    return open(pathlib.Path(root) / "logs" / f"{bname(k)}.log", "a", encoding="utf-8")


def sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def safe_members(z: zipfile.ZipFile) -> bool:
    return all(not (m.startswith("/") or ".." in pathlib.PurePosixPath(m).parts or ":" in m.split("/")[0])
               for m in z.namelist())


MIN_BATCH_BYTES = 1_000_000   # a batch of images is gigabytes; IDA once served a valid 290-byte zip (2026-11-26)
STOP_FILE = "STOP"            # <root>/STOP: start no new session; running ones finish, then run() stops (resume = run again)
INTERRUPT_RC = {-15, -9, -2, 130, 137, 143}   # a tool ended by a stop signal: the session is retried, not counted failed
_PLOCK = threading.Lock()


def stop_requested(root) -> bool:
    return (pathlib.Path(root) / STOP_FILE).exists()


def progress(root, *fields) -> None:
    """One timestamped, tab-separated line in logs/progress.log (batch names, session keys, steps; no ID or path)."""
    line = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S") + "\t" + "\t".join(str(f) for f in fields) + "\n"
    with _PLOCK, open(pathlib.Path(root) / "logs" / "progress.log", "a", encoding="utf-8") as fh:
        fh.write(line)


def _interrupted(sd) -> bool:
    try:
        return json.loads((sd / "FAILED").read_text()).get("returncode") in INTERRUPT_RC
    except (OSError, ValueError):
        return False


def zip_ok(path) -> bool:
    """Intact, no unsafe member path, and at least one file under the ADNI/ top folder (an IDA image zip)."""
    try:
        with zipfile.ZipFile(path) as z:
            files = [i for i in z.infolist() if not i.is_dir()]
            return (any(i.filename.split("/")[0] == "ADNI" for i in files) and z.testzip() is None
                    and safe_members(z))
    except (zipfile.BadZipFile, OSError):
        return False


def zip_bytes(path) -> int:
    try:
        with zipfile.ZipFile(path) as z:
            return sum(i.file_size for i in z.infolist() if not i.is_dir())
    except (zipfile.BadZipFile, OSError):
        return 0


def shared_zips_outside(root, folder) -> None:
    """Plan 19-6: a zip folder that several roots link from must lie outside the root (finish deletes what is inside)."""
    src, top = pathlib.Path(folder).resolve(), pathlib.Path(root).resolve()
    if src == top or top in src.parents:
        raise SystemExit("Stopped: the shared zip folder lies inside this root, where finish would delete it; nothing was fetched.")


def fetch(root, k, urls=None, zips_from=None, wget="wget", keep_source=False) -> dict:
    """Download (wget -i) or move zips into incoming/batch_NNN, check each, then write DOWNLOAD_OK or DOWNLOAD_BAD.
    keep_source (plan 19-6: one download that several roots use): the zips of zips_from are hard-linked (copied when a link is not
    possible) instead of moved, so the source folder keeps them; finish() deletes only this root's incoming/batch_NNN. The source
    folder must lie outside the root."""
    root = pathlib.Path(root)
    if keep_source and zips_from:
        shared_zips_outside(root, zips_from)
    d = root / "incoming" / bname(k)
    d.mkdir(parents=True, exist_ok=True)
    for m in ("DOWNLOAD_OK", "DOWNLOAD_BAD"):
        if (d / m).exists():
            (d / m).unlink()
    rc = 0
    with logf(root, k) as log:
        if urls:
            for z in d.glob("*.zip"):           # a leftover IDA notice zip would make wget --continue append to it
                if z.stat().st_size < MIN_BATCH_BYTES:
                    z.unlink()
            r = subprocess.run([wget, "-i", str(urls), "-P", str(d), "--content-disposition", "--tries=3", "--continue",
                                "--no-verbose"], stdout=log, stderr=subprocess.STDOUT)
            rc = r.returncode
        elif zips_from and keep_source:
            for z in sorted(pathlib.Path(zips_from).glob("*.zip")):
                dst = d / z.name
                if dst.exists():                 # a link from an earlier try
                    dst.unlink()
                try:
                    os.link(z, dst)
                except OSError:
                    shutil.copyfile(z, dst)
        elif zips_from:
            for z in sorted(pathlib.Path(zips_from).glob("*.zip")):
                shutil.move(str(z), str(d / z.name))
    zips = sorted(d.glob("*.zip"))
    bad = [z for z in zips if not zip_ok(z)]
    too_small = sum(zip_bytes(z) for z in zips) < MIN_BATCH_BYTES
    if rc or not zips or bad or too_small:
        (d / "DOWNLOAD_BAD").write_text(json.dumps(dict(n_zips=len(zips), n_bad=len(bad), wget_returncode=rc,
                                                        too_small=too_small)))
        return dict(zips=len(zips), bad=len(bad), ok=False)
    info = [dict(name=z.name, bytes=z.stat().st_size, sha256=sha256(z)) for z in zips]
    (d / "DOWNLOAD_OK").write_text(json.dumps(dict(zips=info), indent=1))
    return dict(zips=len(zips), bad=0, ok=True, bytes=sum(i["bytes"] for i in info))


def adopt(root, k, images_from) -> dict:
    """Move an already extracted ADNI tree (for example the pilot unzipped by hand) into images/batch_NNN and mark the
    batch as downloaded and extracted, so prepare() can run on it."""
    root = pathlib.Path(root)
    inc, img = root / "incoming" / bname(k), root / "images" / bname(k)
    if img.exists() and any(img.iterdir()):
        raise SystemExit("Stopped: this batch already holds images; nothing was moved.")
    inc.mkdir(parents=True, exist_ok=True)
    img.mkdir(parents=True, exist_ok=True)
    src = pathlib.Path(images_from)
    shutil.move(str(src), str(img / "ADNI"))
    (img / "EXTRACTED").write_text("adopted")
    (inc / "DOWNLOAD_OK").write_text(json.dumps(dict(zips=[], adopted=True)))
    return dict(adopted=True)


def reverse_partner(main: dict, scans):
    """The reverse phase-encoding diffusion series of the main series' session — the one rule of
    protocol_summary.reverse_pe_partner (sidecar polarity first, series-name AP/PA only when a polarity is missing)."""
    return P.reverse_pe_partner(main, scans)[0]


def _place(src_json: str, dst_dir: pathlib.Path, role: str, exts) -> None:
    """Hard-link (or copy) the files of one series into the staging folder under its role name."""
    stem = src_json[:-5]
    for ext in exts:
        src = stem + ext
        if os.path.exists(src):
            try:
                os.link(src, dst_dir / f"{role}{ext}")
            except OSError:
                shutil.copyfile(src, dst_dir / f"{role}{ext}")


def session_key(s: dict) -> str:
    return hashlib.sha256(f"{s['_subject']}|{s['_session'][1]}".encode()).hexdigest()[:12]


def _json(path):
    try:
        return json.loads(pathlib.Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError, UnicodeDecodeError):
        return None


def _sidecar(path) -> dict:
    try:
        with open(path, encoding="utf-8") as fh:
            sc = json.load(fh)
        return sc if isinstance(sc, dict) else {}
    except (OSError, ValueError, UnicodeDecodeError):
        return {}


def image_type(sc: dict) -> set:
    """The ImageType items of a sidecar (a list in dcm2niix output; a backslash-separated text in some older versions)."""
    v = sc.get("ImageType")
    items = v if isinstance(v, list) else re.split(r"[\\,\s]+", str(v or ""))
    return {str(t).strip().upper() for t in items if str(t).strip()}


def is_phase(sc: dict) -> bool:
    """A phase image by its sidecar: an ImageType item «P» or «PHASE» (dcm2niix); a sidecar without ImageType counts as phase
    only with EchoTime1 and EchoTime2, which dcm2niix writes for the phase difference of a Siemens GRE field map."""
    it = image_type(sc)
    if it:
        return bool(it & {"P", "PHASE"})
    return "EchoTime1" in sc and "EchoTime2" in sc


def fieldmap_roles(main: dict, scans) -> tuple:
    """Plan 19-6: the field map of the main series' session, told apart by the dcm2niix sidecars (file name endings differ between
    versions). Field-map series: name matching FMAP_SERIES, no b-values, the image file present. Phase difference: is_phase;
    magnitude: the others. With several, the phase difference nearest the main series and, of the magnitude series nearest that
    phase difference (a tie goes to the one before the phase difference), the first echo (EchoNumber 1, else the shortest
    EchoTime). «Nearest» by SeriesNumber when every one of them and the main series has it, else by place in the session's
    sidecar order; at equal distance from the main series the phase difference acquired before it is taken. Returns (magnitude
    scan, phase scan, delta TE in ms, status, info): status «none» (no field-map series), «incomplete» (no phase difference, no
    magnitude or no delta TE: pipeline.fieldmap_delta_te) or «ok»; info holds the echo times (ms) and the manufacturers of the
    phase-difference and magnitude sidecars (for fieldmap_protocol)."""
    same = sorted((x for x in scans if x["_session"] == main["_session"]), key=lambda x: x["_order"])
    fm = [x for x in same if not x["diffusion"] and FMAP_SERIES.search(str(x["series"] or ""))
          and os.path.exists(x["_path"][:-5] + ".nii.gz")]
    if not fm:
        return None, None, None, "none", {}
    sc = {id(x): _sidecar(x["_path"]) for x in fm + [main]}

    def num(x, key):
        try:
            return int(sc[id(x)].get(key))
        except (TypeError, ValueError):
            return None
    rank = {id(x): i for i, x in enumerate(same)}
    by_sn = all(num(x, "SeriesNumber") is not None for x in fm + [main])
    at = (lambda x: num(x, "SeriesNumber")) if by_sn else (lambda x: rank[id(x)])  # noqa: E731
    series = (lambda x: num(x, "SeriesNumber")) if by_sn else (lambda x: os.path.dirname(x["_path"]))  # noqa: E731
    phases = [x for x in fm if is_phase(sc[id(x)])]
    mags = [x for x in fm if not is_phase(sc[id(x)])]
    if not phases or not mags:
        return None, None, None, "incomplete", {}
    ph = min(phases, key=lambda x: (abs(at(x) - at(main)), at(x) > at(main), x["_order"]))
    near = min(mags, key=lambda x: (abs(at(x) - at(ph)), at(x) > at(ph), x["_order"]))
    group = [x for x in mags if series(x) == series(near)]
    te = lambda x: PL.echo_ms(sc[id(x)].get("EchoTime"))  # noqa: E731
    mag = min(group, key=lambda x: (num(x, "EchoNumber") != 1, te(x) if te(x) is not None else float("inf"), x["_order"]))
    dte = PL.fieldmap_delta_te(sc[id(ph)], [sc[id(x)] for x in group])
    info = dict(te=PL.fieldmap_echo_times(sc[id(ph)], [sc[id(x)] for x in group]),
                manufacturers=sorted({str(sc[id(x)].get("Manufacturer") or "").strip().lower() for x in [ph] + group}))
    return mag, ph, dte, ("ok" if dte is not None else "incomplete"), info


def fieldmap_protocol(info: dict) -> list:
    """Plan 19-6: how a complete field map differs from the protocol: «echo times» when TE1 or TE2 (ms) is more than
    FMAP_TE_TOL_MS from FMAP_TE_MS, «manufacturer» when a field-map sidecar is not Siemens. Empty when it matches."""
    out = []
    te = info.get("te")
    if not te or any(abs(t - r) > FMAP_TE_TOL_MS + 1e-9 for t, r in zip(te, FMAP_TE_MS)):
        out.append("echo times")
    if not info.get("manufacturers") or any(m != FMAP_MANUFACTURER for m in info["manufacturers"]):
        out.append("manufacturer")
    return out


def key_list_role(path) -> str:
    """Plan 19-6: «pilot» for the pilot list of fieldmap19.py (it holds the expected sign), «main» for any other key list."""
    d = _json(path)
    return "pilot" if isinstance(d, dict) and "expected_sign" in d else "main"


def read_keys(path) -> set:
    """Session keys from a JSON file: a list, or an object with «keys» (fieldmap19.py sample and pilot). Stops when empty."""
    try:
        d = json.loads(pathlib.Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        raise SystemExit("Stopped: the key list could not be read; nothing was prepared.") from None
    keys = d.get("keys") if isinstance(d, dict) else d
    if not isinstance(keys, list) or not keys or not all(isinstance(x, str) and x for x in keys):
        raise SystemExit("Stopped: the key list holds no session key; nothing was prepared.")
    return set(keys)


def prepare(root, k, target=DEFAULT_TARGET, convert=True, dcm2niix="dcm2niix", jobs=4, fieldmap=False, only_keys=None,
            keys_from=None) -> dict:
    """Extract and convert the batch, choose one session per participant by the fixed grouping rule (earliest session
    with an eligible diffusion scan and a FLAIR), keep the target protocol, stage role files and mark READY.
    Plan 19-6 (opt-in): only_keys (a set of session keys) stages only those sessions and counts the others as not_in_sample;
    fieldmap needs keys_from (the key list file: fieldmap19.py sample or pilot; only_keys is read from it when not given),
    records the list in manifests/fieldmap19.json (one list per root), checks the complete field maps of the sessions to stage
    against the protocol (fieldmap_protocol; any difference stops before anything is staged, with counts only), stages the field
    map (fieldmap_roles) as fmap_mag and fmap_phase, adds has_fmap and fmap_dte_ms to READY and counts with_fieldmap and
    fieldmap_incomplete."""
    root = pathlib.Path(root)
    b = bname(k)
    if fieldmap:
        if keys_from is None:
            raise SystemExit("Stopped: --fieldmap needs --only-keys (the sample or pilot list of plan 19-6); nothing was prepared.")
        if only_keys is None:
            only_keys = read_keys(keys_from)
        mark_keys(root, keys_from, len(only_keys))
    inc = root / "incoming" / b
    if not (inc / "DOWNLOAD_OK").exists():
        raise SystemExit("Stopped: this batch has no DOWNLOAD_OK; nothing was prepared.")
    img = root / "images" / b
    img.mkdir(parents=True, exist_ok=True)
    if not (img / "EXTRACTED").exists():
        for z in sorted(inc.glob("*.zip")):
            with zipfile.ZipFile(z) as zf:
                if not safe_members(zf):
                    raise SystemExit("Stopped: a zip holds an unsafe member path; nothing was extracted.")
                zf.extractall(img)
        (img / "EXTRACTED").write_text("ok")
    tree = img / "ADNI" if (img / "ADNI").is_dir() else img
    conv = C.run(str(tree), str(root / "logs" / f"{b}.log"), jobs, dcm2niix) if convert else {}
    scans, _, _ = P.scan_tree(str(tree))
    chosen, no_flair = P.select_participants(scans)
    keep = [s for s in chosen if TARGETS[target](s)]
    kmap_f = root / "manifests" / "keymap.json"
    keymap = json.loads(kmap_f.read_text()) if kmap_f.exists() else {}
    counts = dict(converted=conv.get("converted", 0), conversion_failed=conv.get("failed", 0), entered=len(chosen),
                  target=len(keep), staged=0, with_reverse_pe=0, without_t1=0, without_flair=0, in_earlier_batch=0)
    if only_keys is not None:
        counts["not_in_sample"] = 0
    if fieldmap:
        counts.update(with_fieldmap=0, fieldmap_incomplete=0)
    seen = {(v["subject"], v["batch"]) for v in keymap.values()}
    roles = {}
    if fieldmap:                                  # plan 19-6: the field maps of the list against the protocol, before staging
        bad = collections.Counter()
        for s in keep:
            key = session_key(s)
            if key not in only_keys or any(subj == s["_subject"] and bt != b for subj, bt in seen) \
                    or (root / "sessions" / b / key / "READY").exists():
                continue
            roles[key] = fieldmap_roles(s, scans)
            if roles[key][3] == "ok":
                bad.update(fieldmap_protocol(roles[key][4]))
        if bad:
            raise SystemExit("Stopped: field maps of the list differ from the protocol (" + "; ".join(
                f"{w} {n}" for w, n in sorted(bad.items())) + "); nothing was staged.")
    for s in keep:
        key = session_key(s)
        if only_keys is not None and key not in only_keys:
            counts["not_in_sample"] += 1
            continue
        if any(subj == s["_subject"] and bt != b for subj, bt in seen):
            counts["in_earlier_batch"] += 1                    # one participant is processed once, in its first batch
            continue
        sd = root / "sessions" / b / key
        if (sd / "READY").exists():
            counts["staged"] += 1
            continue
        sd.mkdir(parents=True, exist_ok=True)
        same = [x for x in scans if x["_session"] == s["_session"]]
        rev, rev_src = P.reverse_pe_partner(s, scans)
        t1 = next((x for x in sorted(same, key=lambda x: x["_order"]) if not x["diffusion"]
                   and T1.search(str(x["series"] or ""))), None)
        fl = next((x for x in sorted(same, key=lambda x: x["_order"]) if x["flair"]), None)
        _place(s["_path"], sd, "main", (".nii.gz", ".json", ".bval", ".bvec"))
        if rev is not None:
            _place(rev["_path"], sd, "rev", (".nii.gz", ".json", ".bval"))
        for role, x in (("t1", t1), ("flair", fl)):
            if x is not None:
                _place(x["_path"], sd, role, (".nii.gz", ".json"))
        ready = dict(has_rev=rev is not None, rev_polarity=rev_src, has_t1=t1 is not None, has_flair=fl is not None, te=s["te"],
                     batch=b)
        if fieldmap:
            mag, ph, dte, st, _ = roles[key]
            if st == "ok":
                _place(mag["_path"], sd, "fmap_mag", (".nii.gz", ".json"))
                _place(ph["_path"], sd, "fmap_phase", (".nii.gz", ".json"))
            ready.update(has_fmap=st == "ok", fmap_dte_ms=dte if st == "ok" else None)
            counts["with_fieldmap"] += st == "ok"
            counts["fieldmap_incomplete"] += st == "incomplete"
        (sd / "READY").write_text(json.dumps(ready))
        keymap[key] = dict(subject=s["_subject"], date=s["_session"][1], batch=b)
        counts["staged"] += 1
        counts["with_reverse_pe"] += rev is not None
        counts["without_t1"] += t1 is None
        counts["without_flair"] += fl is None
    kmap_f.write_text(json.dumps(keymap, indent=1))
    if counts["target"] == 0:
        raise SystemExit(f"Stopped: no session matched the processing target (entered {counts['entered']}; target "
                         f"{counts['target']}); nothing was staged. Check sections 0 and 8 of the protocol summary.")
    return counts


def _sessions(root, k):
    d = pathlib.Path(root) / "sessions" / bname(k)
    return sorted(p for p in d.iterdir() if p.is_dir()) if d.exists() else []


def _mark(root) -> tuple:
    f = pathlib.Path(root) / "manifests" / FMAP_MARK
    rec = _json(f) if f.exists() else None
    return f, (rec if isinstance(rec, dict) else None)


def mark_keys(root, keys_from, n: int) -> None:
    """Plan 19-6: prepare --fieldmap records its key list (path, role, size) in manifests/fieldmap19.json; one list per root."""
    f, rec = _mark(root)
    lst = str(pathlib.Path(keys_from).resolve())
    if rec is not None and (rec.get("keys") or {}).get("list") not in (None, lst):
        raise SystemExit("Stopped: this root was prepared with another key list; use a new root; nothing was prepared.")
    rec = dict(rec or {}, keys=dict(list=lst, role=key_list_role(keys_from), n=n))
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps(rec, indent=1))


def fieldmap_mark(root, fieldmap=False, field_sign=None, eddy=None, fsldir=None) -> None:
    """Plan 19-6: one root, one field sign, one eddy, one FSL version. process --fieldmap needs --field-sign +1 or -1 (no default)
    and a root prepared with --fieldmap and a key list; the first process records the sign, the eddy and the FSL version in
    manifests/fieldmap19.json, a later one with another sign, eddy or FSL version stops. A root prepared from the sample list (the
    main run) needs the pilot's sign record (pipeline.FMAP_SIGN_RECORD beside the list) and stops unless its sign, eddy and FSL
    version are the ones given. Without --fieldmap a root without the file is not touched; one with the file stops."""
    f, rec = _mark(root)
    if not fieldmap:
        if field_sign is not None:
            raise SystemExit("Stopped: --field-sign is given only with --fieldmap; nothing was run.")
        if rec is not None:
            raise SystemExit("Stopped: this root was prepared or processed with --fieldmap; give --fieldmap and its field sign; "
                             "nothing was run.")
        return
    if field_sign not in (1, -1):
        raise SystemExit("Stopped: --fieldmap needs --field-sign +1 or -1 (no default); nothing was run.")
    if rec is None or not rec.get("keys"):
        raise SystemExit("Stopped: this root was not prepared with --fieldmap and --only-keys (plan 19-6); nothing was run.")
    ver = PL.fsl_version(fsldir)
    if "field_sign" in rec and rec["field_sign"] != field_sign:
        raise SystemExit("Stopped: this root was processed with the other field sign; use a new root; nothing was run.")
    if "field_sign" in rec and (rec.get("eddy"), rec.get("fsl_version")) != (eddy, ver):
        raise SystemExit("Stopped: this root was processed with another eddy or FSL version; nothing was run.")
    if rec["keys"].get("role") == "main":
        sr = _json(pathlib.Path(rec["keys"]["list"]).parent / PL.FMAP_SIGN_RECORD)
        if not isinstance(sr, dict) or sr.get("field_sign") not in (1, -1):
            raise SystemExit("Stopped: the main run needs the sign the pilot fixed (fieldmap19.py signcheck writes it beside the "
                             "pilot list); nothing was run.")
        if sr["field_sign"] != field_sign:
            raise SystemExit("Stopped: the field sign differs from the one the pilot fixed; nothing was run.")
        if (sr.get("eddy"), sr.get("fsl_version")) != (eddy, ver):
            raise SystemExit("Stopped: the main run must use the eddy and FSL version of the pilot; nothing was run.")
    f.write_text(json.dumps(dict(rec, field_sign=field_sign, eddy=eddy, fsl_version=ver), indent=1))


def process(root, k, fsldir, eddy="eddy_cpu", gpus=(), workers=2, nthr=4, amico_python=None, amico_threads=4,
            runner=None, fieldmap=False, field_sign=None) -> dict:
    """Run pipeline.run_session on READY sessions without DONE or FAILED. Each worker holds one GPU of --gpus while it
    runs (eddy_cuda); with eddy_cpu no GPU is used. Done sessions: outputs move to results/<key>, inputs and work files
    are deleted. Failed sessions keep their files until finish(). fieldmap, field_sign: plan 19-6 (fieldmap_mark;
    passed to the runner only when fieldmap is set)."""
    root = pathlib.Path(root)
    fieldmap_mark(root, fieldmap, field_sign, eddy, fsldir)
    runner = runner or PL.run_session
    fkw = dict(fieldmap=True, field_sign=field_sign) if fieldmap else {}
    for s in _sessions(root, k):                     # sessions cut off by a stop signal are retried
        if (s / "READY").exists() and (s / "FAILED").exists() and _interrupted(s):
            (s / "FAILED").unlink()
            for f in (root / "logs").glob(f"{bname(k)}_{s.name}_*"):
                f.unlink()
            progress(root, bname(k), "retry", s.name)
    todo = [s for s in _sessions(root, k) if (s / "READY").exists() and not (s / "DONE").exists()
            and not (s / "FAILED").exists()]
    slots = queue.Queue()
    for g in (list(gpus) if gpus else [None]) * max(1, workers // max(1, len(gpus) or 1)):
        slots.put(g)
    counts = dict(done=0, failed=0, deferred=0)
    lock = threading.Lock()

    def job(sd):
        if stop_requested(root):
            with lock:
                counts["deferred"] += 1
            progress(root, bname(k), "deferred", sd.name)
            return
        gpu = slots.get()
        if stop_requested(root):
            slots.put(gpu)
            with lock:
                counts["deferred"] += 1
            progress(root, bname(k), "deferred", sd.name)
            return
        progress(root, bname(k), "start", sd.name)
        try:
            res = runner(sd, fsldir, eddy, nthr, gpu, amico_python, amico_threads, **fkw)
        except Exception as e:                                   # noqa: BLE001 — recorded as a failure, never echoed
            res = dict(status="failed", step="exception", error=type(e).__name__)
        finally:
            slots.put(gpu)
        if res.get("status") == "done":
            dst = root / "results" / sd.name
            if dst.exists():
                shutil.rmtree(dst)
            shutil.move(str(sd / "out"), str(dst))
            PL.prune(sd)
            (sd / "DONE").write_text(json.dumps({x: res.get(x) for x in ("timing", "disk_peak", "has_rev", "eddy",
                                                                          "gpu_mem_peak_mib")}))
            (dst / "session.json").write_text(json.dumps(dict(res, batch=bname(k)), indent=1))
        else:
            (sd / "FAILED").write_text(json.dumps({x: res.get(x) for x in ("step", "returncode", "error", "problems",
                                                                          "timing")}))
            (root / "logs" / f"{bname(k)}_{sd.name}_failed.json").write_text((sd / "FAILED").read_text())
            if (sd / "work" / "steps.log").exists():               # kept past finish() for errors()
                shutil.copyfile(sd / "work" / "steps.log", root / "logs" / f"{bname(k)}_{sd.name}_steps.log")
        with lock:
            counts["done" if res.get("status") == "done" else "failed"] += 1
        progress(root, bname(k), "done" if res.get("status") == "done" else "failed", sd.name,
                 (res.get("timing") or {}).get("total", "") if res.get("status") == "done" else res.get("step"))

    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, workers)) as ex:
        list(ex.map(job, todo))
    return counts


def _q(vals, fmt=".3g"):
    vals = sorted(v for v in vals if v is not None)
    if not vals:
        return "-"
    q = statistics.quantiles(vals, n=4, method="inclusive") if len(vals) >= 2 else [vals[0]] * 3   # inside the data range
    return f"{statistics.median(vals):{fmt}} [{q[0]:{fmt}}, {q[2]:{fmt}}]"


def batch_summary(root, k, k_cell=5) -> str:
    """Group-level summary of one batch: counts, time and disk per step, and QC medians across sessions (QC values only
    when at least k_cell sessions are done). No key, ID, path or per-session row."""
    root = pathlib.Path(root)
    b = bname(k)
    done = [json.loads((root / "results" / s.name / "session.json").read_text()) for s in _sessions(root, k)
            if (s / "DONE").exists() and (root / "results" / s.name / "session.json").exists()]
    failed = [json.loads((s / "FAILED").read_text()) for s in _sessions(root, k) if (s / "FAILED").exists()]
    cell = lambda n: f"<{k_cell}" if 0 < n < k_cell else f"{n:,}"  # noqa: E731
    lines = [f"# ADNI processing summary, {b} (group level only)", "",
             f"Script orchestrate.py, pipeline sha256 starts {_script_id(HERE / 'pipeline.py')}; "
             f"eddy: {', '.join(sorted({d.get('eddy') or '?' for d in done})) or '-'}.", "",
             f"Sessions processed: {cell(len(done))}; failed: {cell(len(failed))}"
             + (" (" + "; ".join(f"{st} {cell(n)}" for st, n in sorted(
                 collections.Counter(f.get('step') or '?' for f in failed).items())) + ")" if failed else "")
             + f"; with a reverse phase-encoding series: {cell(sum(1 for d in done if d.get('has_rev')))}.", "",
             "| step | seconds per session: median [quartiles] |", "|---|---|"]
    steps = sorted({s for d in done for s in (d.get("timing") or {})})
    lines += [f"| {s} | {_q([(d.get('timing') or {}).get(s) for d in done])} |" for s in steps]
    lines += ["", f"Peak disk per session (GB): {_q([(d.get('disk_peak') or 0) / 1e9 for d in done])}.", ""]
    gm = [d.get("gpu_mem_peak_mib") for d in done if d.get("gpu_mem_peak_mib") is not None]
    if gm:
        lines += [f"Peak GPU memory of eddy_cuda per session (MiB): {_q(gm, ".0f")}; sessions measured {cell(len(gm))}.", ""]
    if any(d.get("fieldmap") for d in done):                  # plan 19-6 field-map runs only
        fq = [d["qc"] for d in done if d.get("fieldmap_path") and isinstance(d.get("qc"), dict)
              and all(isinstance(d["qc"].get(x), (int, float)) and math.isfinite(d["qc"][x])
                      for x in ("nmi_mag_uncorr", "nmi_mag_corr"))]
        closer = sum(1 for q in fq if q["nmi_mag_corr"] > q["nmi_mag_uncorr"])
        signs = sorted({d.get("field_sign") for d in done if d.get("fieldmap")}, key=str)
        n_top = sum(1 for d in done if not d.get("fieldmap_path") and d.get("has_rev"))
        n_fm = sum(1 for d in done if d.get("fieldmap_path"))
        lines += [f"Field-map correction (plan 19-6), field sign {', '.join(f'{x:+d}' if isinstance(x, int) else '?' for x in signs)}: "
                  f"sessions by correction method: topup {cell(n_top)}, field map {cell(n_fm)}; sessions on the field-map path "
                  f"with both NMI values {cell(len(fq))}; corrected mean b0 closer to the field-map magnitude than the "
                  f"uncorrected one (NMI): {cell(closer)} of {cell(len(fq))}.", ""]
        if len(fq) >= k_cell:
            lines += ["| field-map QC across sessions | median [quartiles] |", "|---|---|"]
            lines += [f"| {x} | {_q([q.get(x) for q in fq])} |" for x in ("nmi_mag_uncorr", "nmi_mag_corr", "field_abs_p95_hz")]
            lines.append("")
    if len(done) >= k_cell:
        frozen = PL.plan_frozen()           # NODDI values only after the analysis plan is frozen (written after processing)
        lines += ["| QC across sessions | median [quartiles] |", "|---|---|"]
        for f in ("motion_abs_mean", "motion_rel_mean") + (("wm_median_NDI", "wm_median_ODI", "wm_median_FWF")
                                                          if frozen else ()):
            lines.append(f"| {f} | {_q([(d.get('qc') or {}).get(f) for d in done])} |")
        if not frozen:
            lines += ["", "White-matter NDI, ODI and FWF medians are withheld until the analysis plan is frozen "
                          "(ANALYSIS_PLAN.md committed with its freeze line)."]
    else:
        lines.append(f"QC values are summarized only when at least {k_cell} sessions are done.")
    return "\n".join(lines) + "\n"


def _script_id(path) -> str:
    h = hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()[:16]
    return "-".join(h[i:i + 4] for i in range(0, 16, 4))


def finish(root, k, share, k_cell=5) -> dict:
    """When every staged session is DONE or FAILED: write the manifest, delete raw and work data of the batch, and write
    the batch summary to --share (after the output check)."""
    root, share = pathlib.Path(root), pathlib.Path(share)
    b = bname(k)
    ss = _sessions(root, k)
    if not ss:
        return dict(finished=False, reason="no staged session; nothing was deleted")
    open_ = [s for s in ss if not ((s / "DONE").exists() or (s / "FAILED").exists())]
    if open_:
        return dict(finished=False, open=len(open_))
    rep = batch_summary(root, k, k_cell)
    bad = P.output_problems(rep)
    if bad:
        raise SystemExit(f"Stopped: the summary would contain the form of a {', '.join(bad)}; nothing was deleted.")
    ok = root / "incoming" / b / "DOWNLOAD_OK"
    manifest = dict(batch=b, finished=datetime.datetime.now().isoformat(timespec="seconds"),
                    zips=json.loads(ok.read_text())["zips"] if ok.exists() else [],
                    sessions={s.name: ("done" if (s / "DONE").exists() else "failed") for s in ss},
                    deleted=[f"incoming/{b}", f"images/{b}", f"sessions/{b}"])
    (root / "manifests" / f"{b}.json").write_text(json.dumps(manifest, indent=1))
    for d in ("incoming", "images", "sessions"):
        shutil.rmtree(root / d / b, ignore_errors=True)
    share.mkdir(parents=True, exist_ok=True)
    (share / f"{b}_summary.md").write_text(rep, encoding="utf-8")
    return dict(finished=True, done=sum(v == "done" for v in manifest["sessions"].values()),
                failed=sum(v == "failed" for v in manifest["sessions"].values()))


def run(root, share, fsldir, batches, urls_dir=None, zips_root=None, **kw) -> None:
    """Batches in order; the next batch downloads while the current one is processed (at most one batch ahead).
    kw zips_keep (plan 19-6): zips are linked from zips_root/batch_NNN, which keeps them (fetch keep_source)."""
    root = pathlib.Path(root)
    if kw.get("zips_keep"):
        if not zips_root:
            raise SystemExit("Stopped: --zips-keep needs --zips-root; nothing was run.")
        shared_zips_outside(root, zips_root)
    for k in [k for k in batches if (root / "manifests" / f"{bname(k)}.json").exists()]:
        print(f"{bname(k)}: already finished; skipped")
        progress(root, bname(k), "skipped (finished before)")
    batches = [k for k in batches if not (root / "manifests" / f"{bname(k)}.json").exists()]
    fetched = {k: threading.Event() for k in batches}
    finished = {k: threading.Event() for k in batches}

    def waiting(ev) -> bool:
        """Wait for an event; False as soon as a stop is requested."""
        while not ev.wait(10):
            if stop_requested(root):
                return False
        return True

    def fetcher():
        for i, k in enumerate(batches):
            if i >= 2 and not waiting(finished[batches[i - 2]]):
                break
            if stop_requested(root):
                break
            inc = root / "incoming" / bname(k)
            if not (inc / "DOWNLOAD_OK").exists():
                urls = pathlib.Path(urls_dir) / f"urls_{k:03d}.txt" if urls_dir else None
                zdir = pathlib.Path(zips_root) / bname(k) if zips_root else None
                if kw.get("zips_keep"):
                    fetch(root, k, urls=urls, zips_from=zdir, keep_source=True)
                else:
                    fetch(root, k, urls=urls, zips_from=zdir)
            fetched[k].set()

    th = threading.Thread(target=fetcher, daemon=True)
    th.start()

    def stopped(k):
        print(f"{bname(k)}: stopped on request; remove {STOP_FILE} and run the same command again to continue.")
        progress(root, bname(k), "stopped on request")
        th.join()                                    # let a download in progress end, so a resume does not race it

    for k in batches:
        if not waiting(fetched[k]) or stop_requested(root):
            stopped(k)
            return
        if not (root / "incoming" / bname(k) / "DOWNLOAD_OK").exists():
            print(f"{bname(k)}: download check failed; stopping before this batch.")
            progress(root, bname(k), "download check failed")
            break
        c = prepare(root, k, kw.get("target", DEFAULT_TARGET), kw.get("convert", True), kw.get("dcm2niix", "dcm2niix"),
                    kw.get("jobs", 4), fieldmap=kw.get("fieldmap", False), only_keys=kw.get("only_keys"),
                    keys_from=kw.get("keys_from"))
        print(f"{bname(k)} prepared: " + "; ".join(f"{a} {v}" for a, v in c.items()))
        progress(root, bname(k), "prepared", c.get("staged"))
        c = process(root, k, fsldir, kw.get("eddy", "eddy_cpu"), kw.get("gpus", ()), kw.get("workers", 2),
                    kw.get("nthr", 4), kw.get("amico_python"), kw.get("amico_threads", 4), kw.get("runner"),
                    fieldmap=kw.get("fieldmap", False), field_sign=kw.get("field_sign"))
        print(f"{bname(k)} processed: done {c['done']}; failed {c['failed']}; deferred {c['deferred']}")
        progress(root, bname(k), "processed", c["done"], c["failed"], c["deferred"])
        if c["deferred"] or stop_requested(root):
            stopped(k)
            return
        c = finish(root, k, share)
        print(f"{bname(k)} finished: " + "; ".join(f"{a} {v}" for a, v in c.items()))
        progress(root, bname(k), "finished")
        finished[k].set()


ABS_PATH = re.compile(r"(?:[A-Za-z]:)?(?:/[^\s/:'\"]+){2,}/?")


def errors(root, k, tail=12) -> list:
    """For each failed session of a batch: the step that failed and the last lines of its tool log, with absolute paths
    replaced by <path>; a line that still looks like an ID, a date or a path after that is withheld. For pasting."""
    root = pathlib.Path(root)
    out = []
    for i, fj in enumerate(sorted((root / "logs").glob(f"{bname(k)}_*_failed.json")), 1):
        key = fj.name[len(bname(k)) + 1:-len("_failed.json")]
        rec = json.loads(fj.read_text())
        out.append(f"--- failed session {i}: step {rec.get('step')}; returncode {rec.get('returncode')}; "
                   f"problems {rec.get('problems') or '-'}")
        log = root / "logs" / f"{bname(k)}_{key}_steps.log"
        for line in (log.read_text(errors="replace").splitlines()[-tail:] if log.exists() else []):
            line = ABS_PATH.sub("<path>", line).replace(key, "<key>")
            out.append(line if not P.output_problems(line) else "[line withheld]")
    return out or ["no failed-session log"]


def status(root) -> list:
    root = pathlib.Path(root)
    out = []
    for d in sorted((root / "sessions").glob("batch_*")) if (root / "sessions").exists() else []:
        ss = [p for p in d.iterdir() if p.is_dir()]
        out.append(f"{d.name}: staged {len(ss)}; done {sum((p / 'DONE').exists() for p in ss)}; "
                   f"failed {sum((p / 'FAILED').exists() for p in ss)}")
    for m in sorted((root / "manifests").glob("batch_*.json")) if (root / "manifests").exists() else []:
        out.append(f"{m.stem}: finished (raw data deleted)")
    if stop_requested(root):
        out.append(f"stop requested ({STOP_FILE} present): no new session starts")
    return out


def _batches(spec: str) -> list:
    out = []
    for part in spec.split(","):
        a, _, z = part.partition("-")
        out += list(range(int(a), int(z or a) + 1))
    return out


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=("init", "fetch", "adopt", "prepare", "process", "finish", "run", "status",
                                        "errors"))
    ap.add_argument("--root", required=True)
    ap.add_argument("--share")
    ap.add_argument("--batch", type=int)
    ap.add_argument("--batches")
    ap.add_argument("--urls")
    ap.add_argument("--urls-dir")
    ap.add_argument("--zips-from")
    ap.add_argument("--zips-root")
    ap.add_argument("--zips-keep", action="store_true", help="plan 19-6: link the zips of --zips-from or --zips-root instead of moving "
                    "them, so one download serves several roots (the folder must lie outside the root; finish never deletes it)")
    ap.add_argument("--images-from")
    ap.add_argument("--target", default=DEFAULT_TARGET, choices=sorted(TARGETS))
    ap.add_argument("--no-convert", action="store_true")
    ap.add_argument("--dcm2niix", default="dcm2niix")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--fsldir", default=os.environ.get("FSLDIR"))
    ap.add_argument("--eddy", default="eddy_cpu", choices=("eddy_cpu", "eddy_cuda"))
    ap.add_argument("--gpus", default="")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--nthr", type=int, default=4)
    ap.add_argument("--amico-python", default=sys.executable)
    ap.add_argument("--amico-threads", type=int, default=4)
    ap.add_argument("--fieldmap", action="store_true", help="plan 19-6: stage (prepare) or use (process) the session's field map")
    ap.add_argument("--field-sign", type=int, choices=(1, -1), help="plan 19-6: sign of the field for eddy, +1 or -1 (no default)")
    ap.add_argument("--only-keys", help="plan 19-6: JSON list of session keys; prepare stages only these")
    a = ap.parse_args(argv)
    os.umask(0o077)
    gpus = tuple(g for g in a.gpus.split(",") if g != "")
    if a.field_sign is not None and not a.fieldmap:
        raise SystemExit("Stopped: --field-sign is given only with --fieldmap; nothing was run.")
    if a.fieldmap and a.command in ("process", "run") and a.field_sign is None:
        raise SystemExit("Stopped: --fieldmap needs --field-sign +1 or -1 (no default); nothing was run.")
    if a.fieldmap and a.command in ("prepare", "run") and not a.only_keys:
        raise SystemExit("Stopped: --fieldmap needs --only-keys (the sample or pilot list of plan 19-6); nothing was run.")
    if a.zips_keep and not ((a.command == "fetch" and a.zips_from) or (a.command == "run" and a.zips_root)):
        raise SystemExit("Stopped: --zips-keep goes with fetch --zips-from or run --zips-root; nothing was run.")
    fm = dict(fieldmap=True) if a.fieldmap else {}
    if a.zips_keep and a.command == "run":
        fm["zips_keep"] = True
    if a.only_keys:
        fm["only_keys"] = read_keys(a.only_keys)
        if a.fieldmap:
            fm["keys_from"] = a.only_keys
    try:
        if a.command == "init":
            init(a.root)
            print("Layout ready.")
        elif a.command == "fetch":
            c = fetch(a.root, a.batch, a.urls, a.zips_from, **(dict(keep_source=True) if a.zips_keep else {}))
            print(f"{bname(a.batch)}: zips {c['zips']}; bad {c['bad']}; " + ("checked" if c["ok"] else "NOT usable"))
        elif a.command == "adopt":
            adopt(a.root, a.batch, a.images_from)
            print(f"{bname(a.batch)}: images moved in and marked.")
        elif a.command == "prepare":
            c = prepare(a.root, a.batch, a.target, not a.no_convert, a.dcm2niix, a.jobs, **fm)
            print(f"{bname(a.batch)} prepared: " + "; ".join(f"{k} {v}" for k, v in c.items()))
        elif a.command == "process":
            c = process(a.root, a.batch, a.fsldir, a.eddy, gpus, a.workers, a.nthr, a.amico_python, a.amico_threads,
                        fieldmap=a.fieldmap, field_sign=a.field_sign)
            print(f"{bname(a.batch)} processed: done {c['done']}; failed {c['failed']}; deferred {c['deferred']}")
        elif a.command == "finish":
            c = finish(a.root, a.batch, a.share)
            print(f"{bname(a.batch)}: " + "; ".join(f"{k} {v}" for k, v in c.items()))
        elif a.command == "run":
            init(a.root)
            run(a.root, a.share, a.fsldir, _batches(a.batches), a.urls_dir, a.zips_root, target=a.target,
                convert=not a.no_convert, dcm2niix=a.dcm2niix, jobs=a.jobs, eddy=a.eddy, gpus=gpus, workers=a.workers, nthr=a.nthr,
                amico_python=a.amico_python, amico_threads=a.amico_threads, field_sign=a.field_sign, **fm)
        elif a.command == "errors":
            print("\n".join(errors(a.root, a.batch)))
        else:
            print("\n".join(status(a.root)) or "nothing staged")
    except SystemExit:
        raise
    except Exception as e:                                       # never echo the message: it may hold a path or an ID
        raise SystemExit(f"Stopped with an internal error of type {type(e).__name__}; see logs/ in the root.") from None


if __name__ == "__main__":
    main()
