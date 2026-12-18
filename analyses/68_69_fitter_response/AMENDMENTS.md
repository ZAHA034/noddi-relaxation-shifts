# AMENDMENTS — changes after the plans were fixed (2026-12-15 17:39:01 KST)

Each entry: time (UTC), plan, passage, change, reason. Entries are added before the affected outcome is computed.

## A-1 · 2026-12-15T09:16:55+00:00 · PLAN_A Sections 3.4 and 4
Passage: "Noise-free arms at TE 72 under T72 give the same signal at every truth point; they are fitted once per participant" and "less the 72 repeated noise-free TE-72 fits".
Change: void. TE 72 is not among the seven TEs of Section 3.3 (68–132 ms), so no repeated fit exists; the full run is 2,730 fits. TE 72 enters only controls Z and D2-G.
Reason: error in the plan text, found by implementer A before any outcome was computed.

## A-2 · 2026-12-15T09:16:55+00:00 · PLAN_A Section 3.1 (V′₀.₂)
Passage: "A descriptive set V′₀.₂ uses FA ≥ 0.2."
Change: V′₀.₂ is reported as voxel counts only. Section 3.6 fits over V′ only and Section 3.8 defines no V′₀.₂ outcome; fitting it would roughly double the run.
Reason: the plan defines no outcome for the set; recorded before any outcome was computed.

## A-3 · 2026-12-15T09:16:55+00:00 · PLAN_A Section 3.12 (NLS-eq) — record, not a change
The vectorized solver failed NLS-eq (98.6–99.3 % within 1e-8 in G-50 T72 at (95, 60); 100 % in the other two sets); per the plan, scipy `least_squares` is the solver for every control and arm. NLS-eq is not a stop control.


## Entries after analysis A's outcomes were computed (A full run 18:17–19:39 KST; results review REVIEW_results_A.md, sha256 7efd3aa3…)
These entries were written after the outcomes existed. None changes a computed number, a category or a stored reading.

## A-4 · 2026-12-15T10:49:54+00:00 · PLAN_A Section 3.12 (C0) and Section 4 order — record of a fix
The summary step ran before the chain's final C0 "after", so out/A_results.json held the implementer's pre-run C0 "after" (utc 2026-12-15T09:15:34+00:00). The summary step alone was rerun at 19:49 KST (no fits). The previous file is kept as work/A/A_results_before_c0fix.json (sha256 9ff442ff…). The two files differ in exactly two fields: controls.c0_after.utc (now 2026-12-15T10:39:16+00:00, n_diff 0, pass_ true) and meta.utc. New out/A_results.json sha256 95c2972f….

## A-5 · 2026-12-15T10:49:54+00:00 · PLAN_A Section 3.11 (joint clause) — reader wording only
The stored joint clause is "and on the noise level and scheme (W-Q|T72)": the plan's first part is absent (T72 and T0 agree), and "W-Q|T72" is a code key. In reader text it is written "The category depends on the noise level and scheme (the participants' scheme at their own noise level)". The rule that produced it is unchanged.

## A-6 · 2026-12-15T10:49:54+00:00 · PLAN_A Section 3.8 (window summary) — deviation found after the run
The plan's window is "28 ≤ T2en, T2in ≤ 200" for a voxel (one joint window). The code (a_core.py:308–313) applies the T2in and T2en windows separately. At the centre point (G-50, T72, sub-01) the window mean of T2in is 82.163 ms (separate) against 81.673 ms (joint). Voxel arrays exist only at the centre, so the window summary over the grid cannot be recomputed without refits. The window summary is secondary; it is reported with this deviation stated.

## A-7 · 2026-12-15T10:49:54+00:00 · PLAN_A Section 3.12 (RD) — record
Control RD could not fail on the reading words, on participant disagreement or on the joint clause (REVIEW_results_A.md finding 3). The production path was checked instead by the reviewer's probe (work/review/probe_reading.py, .out): correct words for "reaches", "between" and "beyond", the participant-dependent clause, the outside-grid flag and all three joint parts. a_core.reading is unused code.

## Entries for PLAN_B, written before B1's full run and before any B1 or B2 outcome on real data (implementer report IMPL_B.md, sha256 9400706f…)

## B-1 · 2026-12-15T10:50:25+00:00 · PLAN_B Sections 2.2–2.3 (split step) — computation only
The split step leaves the control's scheme-G unit signals at zero (dpar equal to the scheme-G value) because no B outcome uses them, and it does not load FA. Test t_split_wrapper_skips_G_only checks that nothing else changes.

## B-2 · 2026-12-15T10:50:25+00:00 · PLAN_B control X-B — indicator generalized
Voxels shifted exactly get weight 1; voxels partly clipped by the shift get weight (Lp − Lb)/shift. With no partly clipped voxel this equals the plan's indicator. The X-B keep mask is the set of voxels finite in every map of the pipeline; X-B-α uses the finite voxels of set R. The criteria (≤ 1e-5; ≤ 1e-6 for X-B-α) are unchanged. Pilot: X-B ≤ 3.9e-7, X-B-m caught (1.82–4.35), X-B-α 0.0.

## B-3 · 2026-12-15T10:50:25+00:00 · PLAN_B — added descriptive control X-pre
The extra step rebuilds E2's own prediction maps and expects zero difference (pilot: 0.0 over 9 series). It is not a stop control.

## B-4 · 2026-12-15T10:50:25+00:00 · PLAN_B — run mechanics
Resume at set level by checking that each npz loads; the logit-first channel of base_y comes from the extra step's L_base; B2 size cells are indexed 63–83 (main cells 0–62); disk gate stops below 30 GB and resumes at 32 GB, checked every 300 s.

## Entries after analysis B's outcomes were computed (B full chain 19:50–20:26 KST; results review REVIEW_results_B.md, sha256 5393123c…). Written before the corrected outputs are computed. Previous outputs kept as work/B/B1_results_before_fix.json (sha256 62c94a7e…) and work/B/B2_results_before_fix.json (7edadd11…).

## B-5 · 2026-12-15T11:43:41+00:00 · PLAN_B Section 3.4 (B2 "first n exceeding") — code error, corrected
b2.py first_n_exceeding returned the wrong side of its bracket: every stored "n_first_exceeding" value was off by one (review finding 1; at the primary combination 7 and 49 instead of 8 and 50). The function is corrected and tested against a linear search; B2 is regenerated from the same means (no fits). n80 values, powers and the main B2 reading did not use this function.

## B-6 · 2026-12-15T11:43:41+00:00 · PLAN_B Sections 2.4, 2.5, 2.8 and 3.5 — outputs brought in line with the fixed plan
- Attribution clause: the plan's fixed words "(F also differs from R in apparent FISO.)" are appended; the logit-first clause uses the plan's two templates (finding 3).
- Predictions: the 0.90–1.10 window is applied only to H1 in arms R and N, as the plan states; the Q-d prediction is recorded as a direction per pair; H½ is reported as |d̂0 − half-sum| against 0.05, descriptive (finding 4). The previous output applied the window to H1|Q-d and H½, which the plan does not.
- The attribution field (b_F, b_R, share 1 − b_F/b_R) is filled for H0-P5/P6/P7 and H½ (finding 5).
- B2 reading ranges are given over the 12 σ_tot × q combinations with τ_g = 0 and r_e = 0, as the plan states; the 48-combination spans are kept under other names (finding 2).
- Readings require the named controls; clip counts and X-B partial-clipping counts are copied into the results (findings 9, 10).
No fitted number (cells, extrap, pipe, decomposition, control values, B2 powers or n80) is to change; the comparison with the backups is recorded in the fix report.

## B-7 · 2026-12-15T11:43:41+00:00 · Records (no number changes)
- B-2 is not a no-op on these data: per series, 6,947–11,312 voxels are partly clipped (e.g. sub-01 TE72: n_D 94,299, n_exact 81,390, n_partial 7,273, n_unshifted 5,636); the plan's 0/1 indicator would have failed X-B (as plan-review item 6 predicted). Under B-2 the per-unit part of X-B checks masks and the linearity of warp and ROI averaging; its d̂0 part still tests the extrapolation code (X-B-m caught).
- Pilot sets were reused, not deleted (PLAN_B 2.7): R_P7, N_base, N_P7, RM_P7 at TE72 for all three participants and Z; S reproduces them to 0.0. H1|R was recomputed.
- Order: the F sets (including F-H½) and the Q-d TE132 sets were built before S and S-m (plan order: after S, S-m and Z). S passed.
