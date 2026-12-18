# Amendments (after PLAN.sha256 was written)

No change to the design, scenarios, sizes, outcomes, checks or wording rules was made after the plan was fixed (PLAN.md still matches PLAN.sha256). Three notes on how the plan was executed:

1. **C3 and the ν level.** PLAN.md section 6 (C3) did not say at which ν level the 1.00–1.30 factor range is checked. The code applied it at both ν levels (0.46 and 0.60). Result: passes at ν 0.46 (factors 1.27 and 1.14), fails at ν 0.60 (0.92 and 0.67). The criterion was not relaxed after seeing this; `checks.C3_factor_range.passed` is false and `checks.all_core_checks_passed` is false. The manuscript's 1.00–1.30 range comes from its own 27-region design, not from a single ν; the plan's headline level is ν 0.46, where the check passes. Read the failure as "the fitted/Eq.(5) factor is not within 1.00–1.30 at ν 0.60 in this generator", not as a failure of the T2 comparison.
2. **Eq. (5) denominator for the C3 failing control.** The control (null contrast, numerator exactly 0) gives factor 0 and is detected as outside the range, as intended.
3. **Pilot.** The pilot (25 replicates/type, 7 scenarios) was run before the full run; its output was only timed and then deleted (out_pilot, work_pilot), not read for outcomes.
