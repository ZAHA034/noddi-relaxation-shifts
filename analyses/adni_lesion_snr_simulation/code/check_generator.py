"""check_generator — C0 (code check, no fitting, no outcome): SchemeProto given the P2b arrays must reproduce the repository's
synth.Proto("P2b") compartment signals exactly; also summarises the ADNI-like scheme. Writes <outdir>/check_generator.json.
    python -I -B check_generator.py <outdir>
"""
from __future__ import annotations

import json
import os
import pathlib
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402

import lesion_lib as L  # noqa: E402


def main():
    out = pathlib.Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    import config as C  # noqa
    import synth  # noqa
    ref = synth.Proto("P2b")
    mine = L._scheme_proto_class()("P2b_arrays", ref.bvals, ref.bvecs)
    diffs = {}
    for dpar, odi, fd, nu in ((1.7, 0.20, 0, 0.46), (1.53, 0.10, 3, 0.60), (2.04, 0.30, 3, 0.41)):
        k = C.odi_to_kappa(odi)
        diffs[f"E_ic|{dpar}|{odi}|{fd}"] = float(np.abs(mine.E_ic(dpar, k, fd) - ref.E_ic(dpar, k, fd)).max())
        diffs[f"E_ec|{dpar}|{odi}|{fd}|{nu}"] = float(np.abs(mine.E_ec(dpar, dpar * (1 - nu), k, fd) - ref.E_ec(dpar, dpar * (1 - nu), k, fd)).max())
    diffs["E_iso"] = float(np.abs(mine.E_iso() - ref.E_iso()).max())
    c0 = max(diffs.values())

    bvals, bvecs = L.adni_scheme()
    lib = L.Library("ADNI", bvals, bvecs)
    shells = {}
    for b, n in L.SHELLS:
        sel = np.abs(bvals - b) < 1e-9
        d = bvecs[sel]
        shells[f"b{int(b)}"] = dict(n=int(sel.sum()), min_axis_angle_deg=L.min_axis_angle_deg(d),
                                    unit_norm_maxdev=float(np.abs(np.linalg.norm(d, axis=1) - 1).max()),
                                    mean_outer_trace_dev=float(np.abs(np.einsum("ni,nj->ij", d, d) / n - np.eye(3) / 3).max()))
    e = lib.e_ic(1.7, 0.2, 0)
    ok_range = bool(np.all(e >= 0) and np.all(e <= 1 + 1e-12) and np.allclose(e[bvals == 0], 1.0))
    res = dict(C0_identity=dict(max_abs_diff=c0, items=diffs, threshold=1e-12, passed=bool(c0 <= 1e-12)),
               scheme=dict(n_volumes=int(bvals.size), n_b0=int((bvals == 0).sum()), shells=shells,
                           e_ic_in_0_1_and_b0_eq_1=ok_range, b0_count_is_assumption=True))
    json.dump(res, open(out / "check_generator.json", "w"), indent=1)
    print(json.dumps(res, indent=1))
    if not res["C0_identity"]["passed"] or not ok_range:
        sys.exit("C0 FAILED")


if __name__ == "__main__":
    main()
