"""nf — noise-floor reanalysis: shared helpers (read log, paths)."""
import datetime, hashlib, json, pathlib, os
HERE = pathlib.Path(__file__).resolve().parent.parent
READ_LOG = HERE / "read_log.jsonl"
MTE = HERE.parent / "mte"
REPO = pathlib.Path("<repo>")
WONG = pathlib.Path("data/external/wongkornchaovalit2025/MTE-dMRI")
WORK = pathlib.Path("data/remeasure")
FSLDIR = pathlib.Path("<workspace>/fsl")
SERIES = ("TE62", "TE72", "TE82", "TE92", "TE102", "TE112", "TE122", "TE132", "TE62R2", "TE132R2")
TES = (62, 72, 82, 92, 102, 112, 122, 132)
SUBJECTS = ("sub-01", "sub-02", "sub-03")

def logread(path, why=""):
    p = pathlib.Path(path)
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 22), b""):
            h.update(blk)
    with open(READ_LOG, "a", encoding="utf-8") as fh:
        fh.write(json.dumps(dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
                                 path=str(p), sha256=h.hexdigest(), why=why), ensure_ascii=False) + "\n")
    return p

def dwi_base(sub, s):
    return WONG / sub / "dwi" / f"{sub}_acq-{s}_dwi"
