"""One command line for the analysis stages after processing (the order of RUNBOOK_analysis.md).

    python analyze.py status   <results>                      counts of finished sessions per stage (no value is read)
    python analyze.py tier     <results> --out <share>/tier_summary.md
    python analyze.py wmh      <results> --tools <adni_tools> [--workers 6 --threads 4 --synthseg-slots 2] [--out ...]
    python analyze.py register <results> --fsldir $FSLDIR --method normmi|normmi+bbr [--workers 8] [--out ...]
    python analyze.py masks    <results> [--workers 2] [--out ...]               needs WMH_MODE in the plan's constants line
    python analyze.py dx       <results> --keymap K --dxsum F --ptdemog F [--search-csv F] --out ...
    python analyze.py roi      <results>                                         waits for the freeze
    python analyze.py qc       <results> --out <share>/qc_summary.md [--keymap K --ucd F]     waits for the freeze
    python analyze.py qc-record <results> --decisions <csv with key,pass>        eye-check result into QC_DONE.json
    python analyze.py results  <results> --out <share>/results.md [--keymap K --ucd F --bulk H1=x,H2=y,H5=z]   waits for the freeze and QC_DONE
    python analyze.py posthoc-b0 <results> --out <share>/posthoc_b0.md [--force]    post hoc, exploratory (plan 18-4); waits for the
                                                                                  freeze and QC_DONE; the session table resumes
    python analyze.py posthoc-checks <results> --out <share>/posthoc_checks.md [--force]   post hoc, exploratory (plan 18-5); the same
                                                                                  waits; the session table resumes
    python analyze.py replication <replication results> --out <share>/replication.md   the four readings of plan section 19 on the
                                                                                  replication folder (E2 waived, protocol filter)
    python analyze.py fmap19-sample <replication results> --out <replication results>/_analysis/fmap19_sample.json
                                                                                  the replication sample as session keys for the
                                                                                  field-map run (plan 19-6); stays in the results folder
    python analyze.py fmap19-branch <field-map results> --out <share>/fmap19_branch.md   the fixed reading of the field-map run
                                                                                  (plan 19-6): branch and pre-written sentence

Each subcommand hands over to the module that does the work (adni_tier, wmh_segment, wmh_register, roi_masks, dx_match,
roi_plan, adni_analysis, posthoc_b0, posthoc_checks, replication, fieldmap19); this file only fixes the order and refuses a stage whose earlier stage has not finished. The terminal
gets counts only. STOP: make the file <results>/_analysis/STOP (running sessions finish, no new one starts).
"""
from __future__ import annotations

import argparse
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import adni_common as C  # noqa: E402

STAGES = (("flair, t1, maps", ("flair.nii.gz", "t1.nii.gz", "NDI.nii.gz")), ("wmh segmented", ("wmh/segment.json",)),
          ("registered", ("wmh/register_qc.json",)), ("roi masks", ("roi/roi_masks.json",)))


def status(results) -> dict:
    out = {}
    for name, files in STAGES:
        out[name] = sum(1 for d in C.session_dirs(results) if all((d / f).exists() for f in files))
    out["sessions"] = len(C.session_dirs(results))
    return out


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stage", choices=("status", "tier", "wmh", "register", "masks", "dx", "roi", "qc", "qc-record", "results",
                                     "posthoc-b0", "posthoc-checks", "replication", "fmap19-sample", "fmap19-branch"))
    ap.add_argument("results")
    ap.add_argument("--out")
    ap.add_argument("--decisions")
    ap.add_argument("--keymap")
    ap.add_argument("--ucd")
    ap.add_argument("--bulk", help="reported bulk T2 changes in percent as H1=x,H2=y,H5=z (plan section 16), optional")
    ap.add_argument("--no-boot", action="store_true", help="skip the bootstrap (for a quick look only)")
    a, rest = ap.parse_known_args(argv)
    r = a.results
    try:
        if a.stage == "status":
            print("Status: " + ", ".join(f"{k} {v}" for k, v in status(r).items()) + ".")
        elif a.stage == "tier":
            import adni_tier
            adni_tier.main([r, "--out", a.out] + rest)
        elif a.stage == "wmh":
            import wmh_segment
            wmh_segment.main([r] + (["--out", a.out] if a.out else []) + rest)
        elif a.stage == "register":
            import wmh_register
            wmh_register.main([r] + (["--out", a.out] if a.out else []) + rest)
        elif a.stage == "masks":
            import roi_masks
            roi_masks.main([r] + (["--out", a.out] if a.out else []) + rest)
        elif a.stage == "dx":
            import dx_match
            dx_match.main([r, "--out", a.out] + (["--keymap", a.keymap] if a.keymap else []) + rest)
        elif a.stage == "roi":
            import roi_plan
            roi_plan.main([r] + rest)
        elif a.stage == "qc":
            import adni_analysis as A
            import adni_report as R
            res = A.qc_stage(r, a.keymap, a.ucd)
            R.write(R.render_qc(res), a.out, r, keys=[d.name for d in C.session_dirs(r)])
            pc = res["positive_control"]
            print(f"QC stage: flagged {res['n_flagged']}, random {res['n_random']}; positive control passed: {pc['passed']}.")
        elif a.stage == "qc-record":
            import adni_analysis as A
            rec = A.record_eye_check(r, a.decisions)
            print("QC record written: " + ", ".join(f"{k} {v}" for k, v in rec.items()) + ".")
        elif a.stage == "results":
            import adni_analysis as A
            import adni_report as R
            bulk = {k: float(v) for k, v in (p.split("=") for p in a.bulk.split(","))} if a.bulk else None
            res = A.results_stage(r, bulk, not a.no_boot, a.keymap, a.ucd)
            R.write(R.render(res), a.out, r, keys=[d.name for d in C.session_dirs(r)])
            print(f"Results written: groups analysed {len(res['groups'])}.")
        elif a.stage == "posthoc-b0":
            import posthoc_b0
            posthoc_b0.main([r] + (["--out", a.out] if a.out else []) + (["--no-boot"] if a.no_boot else []) + rest)
        elif a.stage == "posthoc-checks":
            import posthoc_checks
            posthoc_checks.main([r] + (["--out", a.out] if a.out else []) + (["--no-boot"] if a.no_boot else []) + rest)
        elif a.stage == "replication":
            import replication
            replication.main([r] + (["--out", a.out] if a.out else []) + rest)
        elif a.stage in ("fmap19-sample", "fmap19-branch"):
            import fieldmap19
            fieldmap19.main([a.stage.split("-")[1], r] + (["--out", a.out] if a.out else []) + rest)
    except SystemExit:
        raise
    except Exception as e:                                   # never echo the message: it may contain a path or a value
        raise SystemExit(f"Stopped with an internal error of type {type(e).__name__}; nothing was written.") from None


if __name__ == "__main__":
    main()
