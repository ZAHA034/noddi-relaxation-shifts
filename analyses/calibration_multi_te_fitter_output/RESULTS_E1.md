# RESULTS — E1r (PLAN.md Section 4): within-person multi-TE consistency

Grade: exploratory. PLAN.md sha256 `acc1709f85255197c784be6ef43405c280036ecbbc77daf61e49adff5aae1b48` [out/e1_runtime.json: plan_sha256]. Deviations and implementation choices: AMENDMENTS.md E1-A1, E1-A2, E1-N1, E1-A3 (and its re-check note), E1-R1 (record of the gate outcome and of disk use). Every number below is copied from the JSON field named in brackets.

## Reading (fixed words, PLAN Section 6)

**E1 not run: control E1-S failed** [out/e1_gate.json: failed = ['E1-S']; out/e1_synthetic.json: E1-S_pass = false].

"A reduced joint multi-TE fit did not pass control E1-S (Supplementary Section S2.7), so the within-person comparison is not reported."

E1-S failed for one participant's noise setting only, on criterion (ii): Pearson r over the 36 cell means of ξ̂ against the true ξ was 0.8990 for sub-03 against the fixed minimum 0.90 [out/e1_synthetic.json: criteria.sub-03.E1-S.ii_pearson, ii_pass = false]. PLAN 4.1 says that E1r is fitted to real data only if E1-L, E1-B and all synthetic controls pass. So no real-data joint fit was computed, R, R_p and the sensitivities S-a to S-d do not exist, and `out/e1_results.json` was not written. The pilot and the main run were not started [out/e1_runtime.json: pilot_run = false, main_run = false, stopped = "gate failed: E1-S"]. The criterion was not changed after the value was seen.

Circularity (PLAN 4.7), stated with every E1 reading: both quantities would come from the same signals of the same people, and the joint fit learns the compartmental T2 difference mainly from the same change of signal shape with TE that moves single-TE NDI. Agreement would not show that these T2 are the tissue's, that the joint model is right, or that d/TE estimates a patient–control relaxation difference, and it would not be independent evidence. Disagreement could come from the tortuosity tie of Proposition 2, the noise floor, misspecification, registration or the fixed orientation dispersion, and E1 cannot tell these apart. Under full agreement of the joint model, R would be expected near E2's fitter ratio (about 0.9 for diffuse changes in the synthetic check), not 1. Because E1 was not run, none of this is reported as a result.

## Controls (PLAN 4.6; E1-0 tolerance and E1-m form from AMENDMENTS E1-A3)

| Control | Result | Pass |
|---|---|---|
| E1-L loader | max abs unit diff 0.0 [out/e1_gate.json: loader.max_abs_unit_diff]; pooled slope diff 1.73e-18 [loader.pooled_slope_diff] | true [loader.pass] |
| E1-B TE62 refit | max abs diff 0.0 over NDI, ODI, FWF in the brain mask, all participants [te62_refit.max_abs_diff] | true [te62_refit.pass_] |
| E1-S synthetic recovery | see table below | false [out/e1_synthetic.json: E1-S_pass] |
| E1-0 zero difference (tol 0.002 per ms) | see table below | true [E1-0_pass] |
| E1-m mutation (T2_in, T2_en exchanged in the predicted-slope step) | see table below | true [E1-m_pass] |

Per participant's noise setting [out/e1_synthetic.json: criteria.<sub>.E1-S.i_ratio, .ii_pearson, .iii_share_at_bound; criteria.<sub>.E1-0.mean_xi_hat; criteria.<sub>.E1-m.R_clean, .R_mutated]:

| Setting | E1-S (i) Σξ̂/Σξ, 0.90–1.11 | E1-S (ii) Pearson r, ≥ 0.90 | E1-S (iii) share at a bound, ≤ 0.05 | E1-0 mean ξ̂ per ms, abs ≤ 0.002 | E1-m clean R / mutated R (> 0 / < 0) |
|---|---|---|---|---|---|
| sub-01 | 0.9742 (pass) | 0.9257 (pass) | 0.0222 (pass) | -0.000894 (pass) | 1.0265 / -1.0352 (pass) |
| sub-02 | 0.9793 (pass) | 0.9338 (pass) | 0.0239 (pass) | -0.000205 (pass) | 1.0575 / -1.0642 (pass) |
| sub-03 | 0.9808 (pass) | 0.8990 (FAIL) | 0.0244 (pass) | -0.000321 (pass) | 1.0778 / -1.0706 (pass) |

Noise settings used: σ_E2 of each series and TE62 s0_wm_median of analysis 64 [out/e1_synthetic.json: by_participant_noise.<sub>.sigma_E2, .s0_wm_median]. Failed joint fits: 0 in E1-S and E1-0 of every setting [by_participant_noise.<sub>.n_failed].
E1 domains (brain mask ∩ stored TE62 f2valid): sub-01 93470, sub-02 97876, sub-03 102434 voxels [out/e1_gate.json: te62_refit.by.<sub>.n_domain].

## Limitation fixed by E1-A3 (stated whatever R is)

With T2_in = T2_en, the clean pipeline (kb_L1 adjustment, shell means, joint fit) returns a negative ξ̂, a bias of the noise-floor adjustment at these noise levels. In the phase-1 stand-in settings it was -0.00064 to -0.00113 per ms [code/e1/phase1/synth_tests.json: results.standin<p>|clean.criteria.E1-0.mean_xi_hat; code/e1/phase1/a3_tests.json: results.standin<p>|0_clean_d1.criteria.E1-0.mean_xi_hat]. That is 22–39 % of the between-unit SD of the TE slopes (0.0029 per ms, analysis 65) and 59–104 % of P3's ξ (+0.0010859 per ms) (AMENDMENTS E1-A3). On the participants' own noise settings it was -0.000205 to -0.000894 per ms [out/e1_synthetic.json: criteria.<sub>.E1-0.mean_xi_hat]. The tolerance 0.002 per ms is larger than P3's ξ, so E1-0 detects only gross errors, not a bias of this size.

## Run

Gate wall time 175 s [out/e1_runtime.json: gate_wall_s]. Peak RSS of the E1 process tree 2050 MB against a limit of 10240 MB [peak_rss_tree_mb, memory_limit_mb]. 3 processes with 2 threads each, CPU only, nice 10 [n_processes, threads_per_process]. Participant files opened by E1: 140 read_log.jsonl lines, each written before its read [n_read_log_lines_e1]. Code hashes: [out/e1_runtime.json: code_sha256].
