"""cells — list of cells (RULES.md section 4). A cell's name is also its folder name."""
from __future__ import annotations

import itertools
import zlib

SNRS = (10.0, 20.0, 40.0)
R_A, R_B, R_CHK = 200, 150, 10          # number of repetitions (RULES.md 4.4) — any change in the main run goes into the "change record"


def cid(kind, scen, v, snr, base=None, pv=True):
    s = f"{kind}_{scen}_v{int(round(v * 100)):02d}_snr{'inf' if snr == float('inf') else int(snr)}"
    if base is not None:
        s += f"_te{int(base)}"
    return s + ("" if pv else "_pvoff")


def all_cells(pilot=False):
    cs = []
    for scen, v, snr in itertools.product(("S0", "S1b", "S1e", "S2b", "S2e"), (0.0, 0.10), SNRS):
        cs.append(dict(kind="A", scen=scen, v=v, snr=snr, base=None, pv=True, reps=R_A, group="main"))
    for scen, base, snr in itertools.product(("S2e", "S2b", "S1e"), (70.0, 92.0), SNRS):
        cs.append(dict(kind="B", scen=scen, v=0.10, snr=snr, base=base, pv=True, reps=R_B, group="main"))
    inf = float("inf")
    for scen, pv in itertools.product(("S0", "S1e", "S2e"), (True, False)):        # noise-free check · recovery control
        cs.append(dict(kind="A", scen=scen, v=0.0, snr=inf, base=None, pv=pv, reps=R_CHK, group="check"))
    for base, pv in itertools.product((70.0, 92.0), (True, False)):
        cs.append(dict(kind="B", scen="S2e", v=0.10, snr=inf, base=base, pv=pv, reps=R_CHK, group="check"))
    for c in cs:
        c["id"] = cid(c["kind"], c["scen"], c["v"], c["snr"], c["base"], c["pv"])
        c["seed"] = zlib.crc32(c["id"].encode())
    return cs


if __name__ == "__main__":
    cs = all_cells()
    print(len(cs), "cells", sum(c["reps"] for c in cs), "jobs")
