"""E2-A3 disk rule, synthetic test (no participant file, no AMICO): gate close/wait/open, hard floor, wait limit, footprint shrink.
Free space is faked; gate file and disk.log are redirected to a scratch folder. Output: test_results/phase1_gate.json."""
from __future__ import annotations

import json
import pathlib
import sys
import tempfile
import threading
import time

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402

import e2_lib as L  # noqa: E402
import e2_run as R  # noqa: E402

tmpd = pathlib.Path(tempfile.mkdtemp(prefix="e2gate_", dir=sys.argv[1]))
L.GATE_FILE, L.DISK_LOG, L.GATE_STEP_S = tmpd / "disk_gate.closed", tmpd / "disk.log", 0.5
FREE = {"v": 20.0}
L.free_gb = lambda: FREE["v"]
out = {}

# 1. gate: 9.5 GB closes; waiter blocks; 11 GB keeps it closed; 12.5 GB opens
w = R.Watcher(tmpd / "mem.log")
FREE["v"] = 9.5
res = {}
th = threading.Thread(target=lambda: res.setdefault("waited", L.disk_gate("test waiter")))
th.start()
time.sleep(1.5)
closed_a = L.GATE_FILE.exists() and th.is_alive()
FREE["v"] = 11.0
time.sleep(1.5)
w.sample()
closed_b = L.GATE_FILE.exists() and th.is_alive()
FREE["v"] = 12.5
th.join(5)
ds = L.disk_summary(w.run_id)
out["gate"] = dict(closed_below_10=closed_a, still_closed_at_11=closed_b, opened_at_12_5=not L.GATE_FILE.exists() and not th.is_alive(),
                   waited_s=res.get("waited"), summary=ds, tripped=w.tripped,
                   pass_=bool(closed_a and closed_b and not th.is_alive() and len(ds["disk_waits"]) == 1 and not w.tripped))
# 1b. open gate: no wait at 15 GB
FREE["v"] = 15.0
t0 = time.time()
out["no_wait_when_free"] = dict(waited_s=L.disk_gate("free"), pass_=bool(time.time() - t0 < 0.2))

# 2. hard floor
w2 = R.Watcher(tmpd / "mem2.log")
FREE["v"] = 4.9
w2.sample()
out["floor"] = dict(tripped=w2.tripped, reason=w2.reason, pass_=bool(w2.tripped and w2.reason == "disk floor"))
L.GATE_FILE.unlink(missing_ok=True)

# 3. wait limit (limit set to 2 s for the test) and a waiter aborted by the stop
L.WAIT_LIMIT_S = 2.0
w3 = R.Watcher(tmpd / "mem3.log")
FREE["v"] = 9.0
w3.sample()
t_lim = time.time()
ab = {}
th3 = threading.Thread(target=lambda: ab.setdefault("r", _try()))


def _try():
    try:
        L.disk_gate("limit waiter", stop_check=lambda: w3.tripped)
        return "returned"
    except RuntimeError:
        return "aborted"


th3.start()
while not w3.tripped and time.time() - t_lim < 10:
    time.sleep(0.5)
    w3.sample()
th3.join(5)
out["wait_limit"] = dict(tripped=w3.tripped, reason=w3.reason, after_s=round(time.time() - t_lim, 1), waiter=ab.get("r"),
                         pass_=bool(w3.tripped and w3.reason == "disk wait limit" and ab.get("r") == "aborted"))
L.GATE_FILE.unlink(missing_ok=True)

# 4. footprint: shrink keeps the small fields, deletes y_full.npy, second call is a no-op
wd = tmpd / "sub-x_TE72"
(wd / "sets").mkdir(parents=True)
small = dict(idx=np.arange(5), shape=np.array([2, 2, 2, 3]), roi_flat=np.arange(3), roi_labels=np.array([1, 2, 3]), pred_vals=np.ones((2, 3)),
             pred_names=np.array(["a", "b"]), u_stored=np.ones(3), bvals=np.ones(3), bvecs=np.ones((3, 3)), base_vals=np.ones((3, 3)))
np.savez(wd / "split.npz", E_in=np.ones((5, 3, 8), np.float32), E_en=np.ones((5, 3, 8), np.float32), y=np.ones((5, 3)), **small)
np.save(wd / "y_full.npy", np.ones((2, 2, 2, 3), np.float32))
R.shrink_series(dict(work=str(wd)))
with np.load(wd / "split.npz") as sp:
    keys = sorted(sp.files)
    same = all(np.array_equal(sp[k], v) for k, v in small.items())
R.shrink_series(dict(work=str(wd)))
out["footprint"] = dict(keys=keys, small_fields_equal=same, y_full_deleted=not (wd / "y_full.npy").exists(),
                        pass_=bool(same and keys == sorted(small) and not (wd / "y_full.npy").exists()))
out["disk_log_events"] = [json.loads(x)["event"] for x in L.DISK_LOG.read_text().splitlines()]
out["all_pass"] = all(v["pass_"] for k, v in out.items() if isinstance(v, dict) and "pass_" in v)
L.jdump(out, HERE / "test_results" / "phase1_gate.json")
print(json.dumps({k: (v.get("pass_") if isinstance(v, dict) else v) for k, v in out.items()}, indent=1))
