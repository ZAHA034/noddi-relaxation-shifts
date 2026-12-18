"""Constants of the ADNI analysis plan (ANALYSIS_PLAN.md, line «분석 고정 값») and the one switch the author still has to set.

Every number the plan fixes lives here once. tests/test_adni_plan_constants.py compares this table with the plan's constants
line: a constant that is changed on only one side makes that test fail.

Open author choices (not constants of the plan yet; the program refuses to run the stages that need them):

  WMH_MODE   the plan's section 4-1 has two variants for the WMH tools and the NAWM exclusion mask:
               union             two tools (segcsvd_WMH and TrUE-Net); NAWM leaves out the union of both binary masks with its
                                 rim; the main WMH ROI is the segcsvd mask.
               liberal-segcsvd   one tool (segcsvd_WMH); NAWM leaves out the voxels with probability >= SEGCSVD_LIBERAL_THR.
               liberal-truenet   one tool (TrUE-Net, the plan's own fallback); NAWM leaves out probability >= TRUENET_LIBERAL_THR.
             The author writes the choice into the constants line of the plan as «WMH_MODE=union» (or the other values). Without
             it, mode() stops the program. liberal-segcsvd also needs «SEGCSVD_LIBERAL_THR=<value>» in that line (the plan has no
             such constant yet; see READINESS.md).
  REG_METHOD  normmi | normmi+bbr: the registration method is written in the same line as «REG_METHOD=normmi+bbr». The code can
             do both; the plan text names BBR (after a normmi start), the code before this change did normmi only.
"""
from __future__ import annotations

import pathlib
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

# (name, value) in the order of the plan's line. Types: int, float.
PLAN_CONSTANTS = {
    "SEGCSVD_THR": 0.35, "TRUENET_THR": 0.5, "TRUENET_LIBERAL_THR": 0.1, "RIM_MM": 3, "RIM_SENS_MM": 6, "PV_MM": 10,
    "SUPERSAMPLE": 3, "F_WMH": 0.5, "F_WMH_CORE": 0.9, "F_NAWM": 0.9, "F_CSF_MAX": 0.1, "MIN_WMH_VOX": 10,
    "MIN_WMH_VOX_SENS": 50, "MIN_NAWM_VOX": 1000, "MOTION_REL_MAX": 1.0, "MASK_COVER_MIN": 0.95, "REG_FLAG_Z": 3,
    "REG_RANDOM_N": 20, "REG_RANDOM_FAIL_MAX": 2, "SYNTHSEG_QC_MIN": 0.65, "UCD_RHO_MIN": 0.7, "CLIP": 1e-4,
    "T2_IN_MS": 82.5, "T2_EN_MS": 52, "CI_PRIMARY": 0.975, "CI_SECONDARY": 0.9875, "CI_OTHER": 0.95, "BOOT": 10000,
    "SEED": 8141, "K_CELL": 5,
}
globals().update(PLAN_CONSTANTS)

# Constants that only draft 2 of the plan has (ANALYSIS_PLAN_draft2.md: registration acceptance limits, section 10-5 lesion band). They are NOT
# part of PLAN_CONSTANTS, so the production check against the plan file that is in use today is unchanged. A test reads draft 2 through an
# explicit test-only path and compares this table with its line; when the author replaces the plan with draft 2, these move into PLAN_CONSTANTS.
DRAFT2_EXTRA = {
    "REG_DICE_MIN": 0.7, "REG_TRANS_MAX_MM": 40, "REG_ROT_MAX_DEG": 30, "REG_NMI_GAIN_MIN": 0,
    "PRED_LES_T2_IN_MS": 71, "PRED_LES_T2_EN_MS": 149, "PRED_REF_T2_IN_MS": 69, "PRED_REF_T2_EN_MS": 60,
    "PRED_PV_LO": 0.65, "PRED_PV_HI": 0.80, "PRED_X_LO": -0.23, "PRED_X_HI": -0.87, "PRED_X_REF_B": -1.22, "PRED_TE_MS": 71,
    "EXCL_DIFF_PP": 10, "BULK_SVD_PCT": 9.84,
}
ADOPT_DRAFT2 = True            # the author sets this to True in the same commit that puts draft 2 in the place of the plan; then these constants join
if ADOPT_DRAFT2:                # PLAN_CONSTANTS and the production check compares them with the plan's line as it does the others
    PLAN_CONSTANTS.update(DRAFT2_EXTRA)
globals().update(DRAFT2_EXTRA)

# not constants of the plan: read from the plan's line when the author has written them there
WMH_MODES = ("union", "liberal-segcsvd", "liberal-truenet")
REG_METHODS = ("normmi", "normmi+bbr")
OPEN_CHOICES = ("WMH_MODE", "REG_METHOD", "SEGCSVD_LIBERAL_THR")

# fixed outside the constants line, used by the analysis and written in other places of the plan
DX_WINDOW_DAYS = 90            # GROUPING_RULE 5
TE_RANGE_FOR_BULK = ((10, 100), (10, 120), (70, 100))     # fits of the manuscript's Table S11 notes (bulk T2 equivalent)
NU_TRUE = 0.46                 # plan 10-1: true NDI of the control signal model
PLAN_NAME = "ANALYSIS_PLAN.md"
LINE_MARK = "분석 고정 값:"


def plan_candidates() -> list:
    """Where the plan can be: next to the code (repository) or, in the pending tree, in the review folder (for the tests)."""
    c = [HERE / PLAN_NAME]
    for up in HERE.parents:
        for rel in ("rev_v17q/adni_plan", "adni_plan"):
            c.append(up / rel / PLAN_NAME)
    return c


def find_plan(override=None):
    if override:
        return pathlib.Path(override)
    return next((p for p in plan_candidates() if p.exists()), None)


def parse_line(text: str) -> dict:
    """The «분석 고정 값» line of the plan -> {name: value-as-string}; empty dict when there is no such line."""
    for ln in text.splitlines():
        if ln.startswith(LINE_MARK):
            body = ln[len(LINE_MARK):]
            return {k.strip(): v.strip() for k, v in (p.split("=", 1) for p in body.split("·") if "=" in p)}
    return {}


def plan_line(path=None) -> dict:
    p = find_plan(path)
    return parse_line(p.read_text(encoding="utf-8")) if p and p.exists() else {}


def _num(s: str):
    f = float(s)
    return int(f) if re.fullmatch(r"[+-]?\d+", s.strip()) else f


def mismatches(line: dict, constants: dict = None) -> list:
    """Names whose value in the plan's line differs from the constants (default PLAN_CONSTANTS), or that exist on only one side (the three
    open choices may be absent from the plan, which is how they are «not chosen»). Pass {**PLAN_CONSTANTS, **DRAFT2_EXTRA} for draft 2."""
    constants = PLAN_CONSTANTS if constants is None else constants
    bad = [k for k, v in constants.items() if k not in line or abs(_num(line[k]) - v) > 1e-12 * max(1.0, abs(v))]
    bad += [k for k in line if k not in constants and k not in OPEN_CHOICES]
    return bad


def _choice(name: str, allowed, path=None):
    v = plan_line(path).get(name)
    if v is None:
        raise SystemExit(f"Stopped: the author has not written {name}=<value> in the plan's constants line yet "
                         f"(allowed: {', '.join(allowed)}); nothing was run.")
    if v not in allowed:
        raise SystemExit(f"Stopped: {name} in the plan's constants line is not one of {', '.join(allowed)}; nothing was run.")
    return v


def wmh_mode(path=None, override=None) -> str:
    """The WMH variant of the plan. override is for tests only (a value given by the caller, still checked)."""
    if override is not None:
        if override not in WMH_MODES:
            raise SystemExit("Stopped: unknown WMH_MODE; nothing was run.")
        return override
    return _choice("WMH_MODE", WMH_MODES, path)


def reg_method(path=None, override=None) -> str:
    if override is not None:
        if override not in REG_METHODS:
            raise SystemExit("Stopped: unknown REG_METHOD; nothing was run.")
        return override
    return _choice("REG_METHOD", REG_METHODS, path)


def liberal_thr(mode: str, path=None) -> float:
    """Threshold of the NAWM exclusion probability map in the one-tool variants."""
    if mode == "liberal-truenet":
        return float(TRUENET_LIBERAL_THR)
    if mode == "liberal-segcsvd":
        v = plan_line(path).get("SEGCSVD_LIBERAL_THR")
        if v is None:
            raise SystemExit("Stopped: WMH_MODE=liberal-segcsvd needs SEGCSVD_LIBERAL_THR=<value> in the plan's constants line; "
                             "nothing was run.")
        return float(v)
    raise SystemExit("Stopped: this WMH_MODE has no liberal threshold; nothing was run.")
