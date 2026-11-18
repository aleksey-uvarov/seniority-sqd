# Notes: cheap pair-excitation orders (S3), CSF-span screen (P3), order pool (S4), live runs

Agent: read-only fan-out, started 2026-11-16 03:33 EST.
Labels: CODE = read in code (checkout + path:line); DOC = a document says so; RAW = read/recomputed from a stored record.

Checkouts: MAIN = /Users/rodrigo/Desktop/my_repos/seniority-sqd ; CHEAP = /Users/rodrigo/Desktop/my_repos/seniority-sqd-cheap-pair-excitation-orders
Experiment root (EXP) = MAIN/experiments/cheap_pair_excitation_orders_2026-11-15

## 0. Inventory (RAW, ls at 03:33)
- EXP/end_to_end has 57 arm folders. New since the 11-15 analysis: `n2_10o__fifth_pi__two_state_lowering_vs_own_csf` (02:29), `fe2s2_10o__fifth_pi__two_state_lowering_vs_own_csf` (02:40), `n2_14o_screened__fifth_pi__global_energy_lowering_from_secular_equation` (02:30).
- EXP/end_to_end_analysis files dated 2026-11-15 23:25-23:27 (cells.csv, gates.csv, pairs.csv, runs.csv, r0_seed_noise.csv, null_distribution.csv, table_*.md) -> the analysis predates the 2026-11-16 own-CSF runs.
- EXP/logs/jobs.jsonl last modified 03:21.

(findings appended below as they are obtained)

## 1. DOC: what the report and the declared design say (not yet verified)
REPORT = CHEAP/docs/unsolved/2026-11-15_cheap_pair_excitation_orders.md ; DESIGN = EXP/DECLARED_DESIGN.md

- DOC REPORT header l.3-13: 10o complete, 5 replicates (random 3 per seed); 14o screened pi/4 1e5-1e7 3 reps complete for R0-exact-fast, R3b, Fermi, random; diagonal gap at 14o: 1.10 A (3 reps), 1.50 A (1 rep), cancelled 23:25; R3b-psi0 at 14o never started; 14o 1e8 and pi/5 not run. Code 01c68f49 quoted (NOTE: CHEAP head is 76f8c1a5 per task; report header is stale on the commit).
- DOC REPORT s1: R0-exact-fast bit-identical energies in every 10o cell (170 runs); per-replicate ratios 0.991-1.001 at 14o (9 cells x 3 reps). Pair ordering 2-3 s per 10o pool; R0's whole warm-up 575-581 s N2, 667 s Fe2S2 (1 core); screened 14o pools 35-51 s vs R0 warm-up 11,697 / 15,315 / 20,267 s (5 workers; "corrected 2026-11-16, s6"); unscreened 14o 2.50 A 740 s.
- DOC REPORT s1: screen: unscreened/screened error-ratio medians 0.907-1.023 per cell, 6 of 9 at or below 1 (1.10 A: 1.006/0.982/0.908; 1.50 A: 0.939/1.023/0.983; 2.50 A: 0.968/1.009/0.994 at 1e5/1e6/1e7), 1-5 % more determinants, 17-26 admitted labels the screen drops. CONFOUND stated: unscreened runs rebuild only admitted candidates (donor source round_admitted_candidates), screened runs use round_candidates.
- DOC REPORT s4 table (two-sided rule (a), 5 reps): see report lines 100-120.
- DOC REPORT s4 "How to read the band": r0_seed_noise.csv: R0 vs itself at next replicate's seed, 5 cyclic ratios per cell; spans 0.63-1.71 per ratio at N2 10o, cell medians 0.87-1.12; only 8 of 12 medians in [0.95,1.05] at each cap; Fe2S2 5/5 at pi/4, 4/5 at pi/5.
- DOC REPORT s10 one-sided table: R0-exact-fast pass; R3b pass (0 cells worse anywhere); diag gap N2 10o 1 cell worse at pi/4 (x1.82), 2 at pi/5 (x1.05, x1.12); Fe2S2 0,0; 14o 0 (incomplete); Fermi: N2 10o 1, 2; 14o 2 (x1.10 at 2.50 A); R3b-psi0: N2 6, 2; Fe2S2 5, 2; random: fail (seed 4 passes at 14o). R0 against itself worse than 1.05 in 4 / 3 of 12 N2 10o cells (pi/4 / pi/5).
- DOC REPORT s10: on-demand: R0, R0-exact-fast, R3b need the pool Hamiltonian (all K labels) -> do not qualify. two_state_lowering_vs_own_csf = diagonal gap + coupling <Phi_b|H|Phi_b^{ia}> = +-(ia|ia). 20 s warm-up at N2 10o. Runs started 02:09-02:16; "Results: not yet."
- DOC REPORT s6 correction (2026-11-16): the s6 table's "R0's pair ordering" 313-319 s (10o) and 604 s (Fe2S2), and the s5 table column "R0's warm-up (s, 6 workers)" 6,599/7,681/9,442 are from OLDER, SMALLER pools (466 labels at 10o, seniority <= 6; 1,432-1,620 CSFs at 14o, seniority <= 8). Correct for this study's pools: 575/576/581 s (N2 10o), 667 s (Fe2S2), 11,697/15,315/20,267 s (14o, 5 workers each, 3 geometries at once under memory pressure). The s5 and s6 TABLES themselves still carry the old numbers; only s1 and the s6 correction paragraph carry the new ones.
- DOC DESIGN s9: one-sided rule: a cell fails if median(error_order/error_reference) > 1.05; a pool fails if any cell fails OR every replicate of every cell is above the reference. Reference at 14o pi/5 = R0-exact-fast at pi/5 (no R0 at 14o pi/5; warm-up 3-5.6 h per geometry). 14o: R=3, 1e5-1e7, replicates 1-3, screened.
- DOC DESIGN s9 arms: (a) diagonal gap at screened 14o pi/5, three geometries; (b) two_state_lowering_vs_own_csf at 10o (N2 x3, Fe2S2) pi/5 every budget 5 reps vs existing pi/5 R0 reruns; and screened 14o pi/5.

## 2. CODE: order definitions (CHEAP/ucsf_pair_excitation_orders.py, head 76f8c1a5)
- CODE l.41: `DEFAULT_UCSF_PAIR_EXCITATION_ORDER = "global_energy_lowering"` -> the code default is still R0 (the owner's 11-16 "switch to R0-exact-fast in a later session" is NOT implemented).
- CODE l.53: `ORDERS_NEEDING_POOL_HAMILTONIAN = ("global_energy_lowering_from_secular_equation", "two_state_lowering_vs_pool_ground_state")`.
- CODE l.305-327: R0-exact-fast: `state_couplings(list_CSF, list_CSF)` (H_P over every pool CSF, K x K), `state_couplings(flat_extras, list_CSF)` (every pair-excited CSF against every pool CSF), `np.linalg.eigh(pool_hamiltonian.toarray())` (dense K^3), then `secular_equation_lowerings` (80 bisection steps, blocks of 4,000 pairs x K). R3b: same two coupling builds, then `lowest_eigenpair(pool_hamiltonian)` and `two_state_lowerings(e0, couplings @ ground_state, pair_energies)`.
- CODE l.328-332: diagonal_energy_gap: only diagonal energies `state_couplings(flat_extras, [])` and `state_couplings(list_CSF, [])`: key = eps_pair - eps_csf. Needs only the label's own CSF and its pair-excited CSFs.
- CODE l.333-338: two_state_lowering_vs_own_csf: the same two diagonal builds + `pair_transfer_couplings` (l.208-220: reads the FCIDUMP, `ao2mo.restore(1, ...)` full n^4 ERI array, takes eri[i,a,i,a]) ; key = -two_state_lowerings(E_csf(b), (ia|ia), eps_pair). Needs only the label.
- CODE l.236-243: fermi_level_distances: integer arithmetic on the label's occupations: (i_F - i) + (a - a_F). CHEAP/main.py:268-273 refuses it unless the orbital energies ascend over the window.
- CODE l.228-233: uniform_random_order: `default_rng([seed, label_bitmask(somo)]).permutation` -> label-local by construction (same label, same permutation in every pool).
- CODE l.339-348: two_state_lowering_vs_angle_reference (R3b-psi0), round 1: against psi_ref (generalized two-state with overlap); rebuilt states against the round's psi_0 (psi0_referenced_angles, `reorder_pairs_against_psi0=True`, CHEAP/main.py:2083). Needs psi_ref / psi_0 (a vector over the run's D determinants), not the pool.
- CODE l.27-28 + select_ia_pairs_parallel.order_by_improvement: ties within IMPROVE_TIE_HA (1e-10 Ha per the report/design) ordered by pair index.
- CODE CHEAP/main.py:228-281 `compute_pair_selection`: EVERY non-default order is computed in ONE call over the whole `list_CSF` (the full pool handed to the warm-up), via `pairs_with_pair_excited_csfs(list_CSF, ...)` then `ordered_pairs(order, list_CSF, ...)`. So even the label-local orders are today evaluated for every label of the pool up front (warm-up); there is no on-demand per-label code path in this module. "Label-local" is a property of the formula, not of today's implementation.
- CODE cost of a CSF diagonal energy: `state_couplings` builds a PyCI sparse operator over the CSF's determinants (`_determinant_table`), so <Phi_b|H|Phi_b> costs O(n_det(b)^2) worst case with n_det(b) <= C(s, s/2) for seniority s: exponential only in s (must be named/bounded under the contract). The per-pair extra is one integral (ia|ia).
- CODE test CHEAP/test_suite/test_ucsf_pair_excitation_order.py:173-183 `test_own_csf_coupling_is_the_pair_transfer_exchange_integral`: |<Phi_b|H|Phi_b^ia>| from the determinant Hamiltonian equals |(ia|ia)| to 1e-12 for every pair of every CSF of the H6/STO-3G pool (32 CSFs, seniority 0-6); l.186-194 checks the own-CSF order sorts by its key; l.98-115 R0-exact-fast reproduces R0's order and the dense bordered lowering to 1e-11 Ha on H6. (Tests NOT run by me: read only.)
- CODE CSF-span screen: CHEAP/main.py:1179-1186 (`--csf_span_weight_threshold`: "keep only the CSFs whose weight |c_mu|^2 in the ground state of H in the span of all generated CSFs exceeds this value") and 1836-1846 (`screen_csfs(...)` over all generated CSFs). The screen itself solves H in the span of ALL generated labels (K = every label of the envelope): it is a step that enumerates every label -> outside the tractability contract by construction, independent of the end-to-end evidence.

## 3. RAW: live-run status at 03:34 (jobs.jsonl + ps)
- RAW EXP/logs/runner_end_to_end_10o_own_csf_fifth_pi.log: "44 jobs (0 already done) / done; 0 failed" -> the 10o own-CSF pi/5 batch is complete: 4 warm-ups + 20 sampling + 20 post-processing = 44 (N2 1.10/1.50/2.50 x 5 reps, Fe2S2 x 5 reps). jobs.jsonl has all 44 with exit 0, 02:09:43 -> 02:57:01.
- RAW EXP/logs/runner_end_to_end_14o_screened_fifth_pi.log: "63 jobs (0 already done)" and no "done" line -> running. 63 = 3 rules x 3 geometries x (1 warm-up + 3 sampling + 3 post-processing).
- RAW jobs.jsonl (1029 rows, last 03:21:04): 14o pi/5 finished jobs = 5 of 63, all rule global_energy_lowering_from_secular_equation, geometry 1.10 A: warm-up 866.6 s (end 02:29:50), sample rep 1 925.5 s (02:45:24), pp rep 1 614.7 s (02:55:39), sample rep 2 882.3 s (03:10:22), pp rep 2 639.6 s (03:21:04). Peak tree memory 1.78 / 3.27 / 1.03 / 2.98 / 0.95 GB.
- RAW ps at 03:34: runner pid 83669 `run_cheap_pair_excitation_orders.py --families n2_14o_screened --caps fifth_pi --rules global_energy_lowering_from_secular_equation diagonal_energy_gap two_state_lowering_vs_own_csf --shots 100000 1000000 10000000 --warmup-parallel 2 --max-parallel 7` (elapsed 1:18:48 -> started ~02:15). ONE child chain only: parameter_sweep_naive_grid_search.py (pid 99640, 13 min) -> main.py pid 1007 (5 min, 100 % CPU): 1.10 A, replicate 3, 1e7 shots, R0-exact-fast, pi/5, sample_only.
- RAW `uptime` 03:34: load averages 2.78 2.77 3.05 on 15 cores. CONFLICT with the task text ("running on most cores"): only one compute process is alive; the 14o pi/5 batch is progressing strictly one job at a time although the runner was given --max-parallel 7. (Reason to be read from the runner code.)
- CODE CHEAP/experiments/run_cheap_pair_excitation_orders.py:63-64: family n2_14o_screened: memory_gb=4.5 (warm-up, sampling), memory_gb_pp=2.0; l.443 `--memory-reserve-gb` default 3.0 (the live call does not override it); l.415: `if available_memory_gb() - ramping < job.memory_gb + reserve_gb and (running or n_elsewhere_now): continue` -> while any job runs, a new 14o warm-up or sampling job starts only if free+inactive+speculative+purgeable memory >= 7.5 GiB, a post-processing job only if >= 5.0 GiB.
- RAW vm_stat at 03:35: free 4,047 + inactive 372,712 + speculative 656 + purgeable 8 pages x 16,384 B = 5.76 GiB (machine: 24 GiB). 5.76 < 7.5 -> the memory gate blocks every second warm-up/sampling job. This explains the one-at-a-time progress since 02:57 (10o jobs, memory_gb 1.5 -> 4.5 GiB needed, did run alongside until then). The queue therefore advances in list order: per rule, per geometry: warm-up, then (sample r, pp r) for r = 1..3; rules in the order R0-exact-fast, diagonal_energy_gap, two_state_lowering_vs_own_csf (l.451 loop over args.rules; l.211 geometries in manifest order).
- CODE same file l.87, l.145: for n2_14o families the templates always come from the quarter_pi stored record; the cap flag is then set by l.219. l.73 ORPHAN_S = 7200 s.
- Consequence for the estimate: remaining time depends on whether the memory gate opens. Sequential (as observed) vs up to 7 parallel (as requested by the flag) differ by a large factor; both given in s.6.

## 4. RAW (derived CSV): one-sided verdicts recomputed from EXP/end_to_end_analysis/pairs.csv (2,690 rows) and cells.csv (814 rows)
Script: scratchpad .../iteration0/cheap_pair_orders/one_sided.py ; output one_sided_from_pairs.csv (same folder). Cell medians recomputed from pairs.csv equal cells.csv's `median_ratio_after` exactly (max abs diff 0.0, 814/814 cells merged). Rule applied: cell worse if median(error_order / error_R0, after rotation) > 1.05; pool fails if any cell worse or every replicate of every cell above R0. NOTE pairs.csv is itself an analysis product (experiments/analyze_cheap_pair_excitation_orders_end_to_end.py, 2026-11-15 23:25); raw-record spot-checks in s.5.

Reference "R0 rerun" (10o: 5 replicates; random orders 3 replicates per seed) and "stored R0" (14o: 3 replicates):

| order | N2 10o pi/4 (12 cells) | N2 10o pi/5 (12 cells) | Fe2S2 10o pi/4 (5 cells) | Fe2S2 10o pi/5 (5 cells) | N2 14o screened pi/4 (9 cells, 3 reps) |
|---|---|---|---|---|---|
| R0-exact-fast | 0 worse, all medians 1.000 | 0 worse, 1.000 | 0 worse, 1.000 | 0 worse, 1.000 | 0 worse, medians 0.999-1.000 |
| R3b | 0 worse, medians 0.916-1.048 | 0 worse, 0.940-1.019 | 0 worse, 1.000 | 0 worse, 1.000 | 0 worse, 0.999-1.007 |
| R3b-psi0 | 6 worse (worst 2.448 at 2.50 A 1e5, 1/5 below) | 2 worse (1.062 at 1.10 A 1e4; 1.095 at 2.50 A 1e7) | 5 worse (1.112-1.589; 0/5 below at 1e4-1e7) | 2 worse (1.089 at 1e4, 1.108 at 1e5) | not run |
| diagonal_energy_gap | 1 worse (2.50 A 1e4: 1.823, 0/5 below) | 2 worse (2.50 A 1e6: 1.053, 0/5; 2.50 A 1e7: 1.123, 0/5) | 0 worse (medians 0.534-0.944) | 0 worse (0.954-1.048) | 0 worse but INCOMPLETE: 6 cells, 1.10 A 3 reps, 1.50 A 1 rep, 2.50 A not run |
| fermi_level_distance | 1 worse (1.10 A 1e5: 1.082, 2/5) | 2 worse (1.10 A 1e5: 1.087, 2/5; 2.50 A 1e7: 1.054, 1/5) | not run (frame not energy-ordered) | not run | 2 worse (2.50 A 1e6: 1.083, 0/3; 1e7: 1.098, 0/3) |
| uniform_random seeds 1/2/3/4/5 (3 reps) | 1/3/2/2/6 worse | 1/5/5/3/4 worse | 5/0/2/5/5 worse (seed 2: medians 0.884-1.037 -> passes one-sided here) | 3/1/3/3/3 worse | 2/1/2/0/2 worse (seed 4 passes) |
| two_state_lowering_vs_own_csf | not run | SEE s.5 (new, not in pairs.csv) | not run | SEE s.5 | not run at pi/4; pi/5 queued |

- Agreement with REPORT s10 table: every count matches (diag gap 1 / 2; Fermi 1 / 2 / 2; R3b-psi0 6, 2 / 5, 2; random 1-6, 1-5 / 0-5, 1-3 / 0-2). One nuance the report's summary cell omits: random seed 2 passes one-sided on Fe2S2 at pi/4 (0 worse), but fails at pi/5 (1 worse) and on N2.
- R3b at 14o 2.50 A: k below R0 = 0/3 in all three cells (medians 1.000, 1.007, 1.002) -> "every replicate above" holds at that geometry but not pool-wide (1.10/1.50 A have k>0), so the declared pool rule does not trip.

## 5. RAW (stored records, recomputed by me): two_state_lowering_vs_own_csf at pi/5, 10o, 5 replicates -- NEW, NOT IN THE REPORT (report s10 says "Results: not yet"; no table_fifth_pi_one_sided.md exists in end_to_end_analysis at 03:33)
Script: scratchpad .../iteration0/cheap_pair_orders/own_csf_raw.py (mirrors analyze_cheap_pair_excitation_orders_end_to_end.runs_in: post-processing JSONL `rotation_info.E_after`, R = 3, minus FCI_HA of the analysis script l.36-41). Records: EXP/end_to_end/{n2_10o,fe2s2_10o}__fifth_pi__two_state_lowering_vs_own_csf/<geometry>/replicate_{1..5}/en/Results_*/Results_*/param_sweep_results*.jsonl ; reference = EXP/end_to_end/{n2_10o,fe2s2_10o}__fifth_pi__global_energy_lowering/... (the pi/5 R0 reruns). Seeds equal per pair (asserted). config.en_csf_angle_cap_magnitude = fifth_pi in both arms; config.ucsf_pair_excitation_order = two_state_lowering_vs_own_csf (arm) / absent (R0). Max |<S^2>| after rotation 3.1e-15 (N2), 2.4e-15 (Fe2S2). 60 + 25 runs, all paired.

Ratio = error(own-CSF order) / error(R0), both after the orbital rotation, same seed; median of 5; (k below R0)/5; median errors in mHa; median determinants.

| pool | shots | median ratio | below R0 | per-replicate ratios (rep 1..5) | own-CSF error (mHa) | R0 error (mHa) | determinants own / R0 |
|---|---|---|---|---|---|---|---|
| N2 10o 1.10 A | 1e4 | **1.057** | 1/5 | 1.057 / 1.077 / 1.006 / 0.982 / 1.066 | 2.058 | 1.911 | 2,072 / 2,095 |
| N2 10o 1.10 A | 1e5 | 0.967 | 4/5 | 1.069 / 0.980 / 0.902 / 0.967 / 0.947 | 0.434 | 0.443 | 4,128 / 4,004 |
| N2 10o 1.10 A | 1e6 | **1.061** | 1/5 | 0.891 / 1.061 / 1.200 / 1.012 / 1.063 | 0.173 | 0.171 | 6,401 / 6,448 |
| N2 10o 1.10 A | 1e7 | 0.989 | 3/5 | 0.950 / 0.957 / 1.023 / 1.090 / 0.989 | 0.048 | 0.046 | 8,388 / 8,445 |
| N2 10o 1.50 A | 1e4 | 0.962 | 3/5 | 1.003 / 0.769 / 1.026 / 0.949 / 0.962 | 3.089 | 3.255 | 3,341 / 3,042 |
| N2 10o 1.50 A | 1e5 | **1.078** | 2/5 | 1.078 / 0.990 / 0.924 / 1.107 / 1.237 | 1.059 | 0.957 | 5,910 / 5,817 |
| N2 10o 1.50 A | 1e6 | **1.068** | 1/5 | 0.962 / 1.002 / 1.101 / 1.099 / 1.068 | 0.329 | 0.324 | 7,912 / 7,991 |
| N2 10o 1.50 A | 1e7 | 0.999 | 3/5 | 0.988 / 1.020 / 0.955 / 0.999 / 1.033 | 0.120 | 0.119 | 10,378 / 10,270 |
| N2 10o 2.50 A | 1e4 | 1.012 | 2/5 | 0.887 / 0.950 / 1.012 / 1.100 / 1.040 | 1.415 | 1.382 | 3,021 / 3,074 |
| N2 10o 2.50 A | 1e5 | 0.933 | 5/5 | 0.965 / 0.932 / 0.953 / 0.933 / 0.919 | 0.888 | 0.955 | 5,043 / 5,052 |
| N2 10o 2.50 A | 1e6 | 1.018 | 1/5 | 1.007 / 1.143 / 1.018 / 1.056 / 0.907 | 0.509 | 0.489 | 6,721 / 6,698 |
| N2 10o 2.50 A | 1e7 | **1.086** | 1/5 | 1.089 / 1.086 / 1.118 / 0.945 / 1.065 | 0.247 | 0.242 | 8,427 / 8,388 |
| Fe2S2 10o | 1e3 | 0.986 | 3/5 | 1.007 / 0.970 / 0.937 / 0.986 / 1.068 | 0.583 | 0.585 | 6,492 / 6,352 |
| Fe2S2 10o | 1e4 | 0.954 | 4/5 | 0.936 / 0.982 / 0.931 / 1.025 / 0.954 | 0.363 | 0.373 | 11,082 / 10,702 |
| Fe2S2 10o | 1e5 | 1.048 | 1/5 | 0.976 / 1.067 / 1.133 / 1.048 / 1.027 | 0.237 | 0.223 | 13,894 / 13,440 |
| Fe2S2 10o | 1e6 | 0.981 | 5/5 | 0.985 / 0.958 / 0.981 / 0.973 / 0.985 | 0.203 | 0.207 | 14,918 / 14,728 |
| Fe2S2 10o | 1e7 | 1.001 | 2/5 | 1.001 / 1.001 / 0.999 / 0.999 / 1.001 | 0.203 | 0.203 | 14,962 / 14,988 |

One-sided verdict by the declared rule (DESIGN s9), applied by me:
- N2 10o, pi/5: **5 of 12 cells worse (> 1.05): 1.057, 1.061, 1.078, 1.068, 1.086 -> FAILS** by the letter of the rule. No cell has every replicate above; largest median 1.086 (2.50 A, 1e7, 1/5 below). Absolute size of the misses at the largest budget: 0.247 vs 0.242 mHa (2.50 A), i.e. 0.005 mHa.
- Fe2S2 10o, pi/5: **0 of 5 cells worse (max median 1.048) -> passes.**
- Context: R0 against itself at another seed is worse than 1.05 in 3 of 12 N2 10o cells at pi/5 (s.6 below), so 5/12 is above the noise count by 2 cells but each miss (5.7-8.6 %) is inside the R0-vs-R0 per-cell median band (0.87-1.12 per DOC). The evidence does not separate "own-CSF is slightly worse on N2 10o" from seed noise; with the same rule the diagonal gap has 2 worse cells (1.053, 1.123) at N2 10o pi/5.

### 5b. RAW: own-CSF order vs the diagonal-gap order (same records)
- Fe2S2 10o pi/5: E_after of the own-CSF arm equals the diagonal-gap arm's bit for bit in 22 of 25 runs; max |dE| in the other 3 = 6.4e-5 mHa. The per-replicate ratio lists are the same as cells.csv's diagonal-gap rows (e.g. 1e3: 1.007 / 0.970 / 0.937 / 0.986 / 1.068 in both). => On Fe2S2 the own-CSF arm is NOT independent evidence beyond the diagonal gap: the exchange coupling (ia|ia) almost never changes the order there.
- N2 10o pi/5: 0 of 60 runs identical to the diagonal-gap arm (max |dE| 1.10 mHa): the coupling does change the order on N2.
- Reader check: my reader reproduces pairs.csv `ratio_after` for the diagonal-gap pi/5 arms to 2.2e-16 (85 runs) -> pairs.csv is a faithful transcription of the stored records for those arms.

### 5c. RAW: distribution of the 60 (N2) / 25 (Fe2S2) per-replicate ratios order / R0 at pi/5, 10o (from stored records)
| order | pool | ratios > 1.05 | ratios < 0.95 | above 1 / below 1 | geometric mean | cells worse / cells | cells < 0.95 | per-geometry GM (1.10 / 1.50 / 2.50 A) |
|---|---|---|---|---|---|---|---|---|
| two_state_lowering_vs_own_csf | N2 10o | 21 / 60 | 12 / 60 | 33 / 27 | 1.008 | 5 / 12 | 1 / 12 | 1.012 / 1.009 / 1.003 |
| diagonal_energy_gap | N2 10o | 17 / 60 | 18 / 60 | 29 / 31 | 0.996 | 2 / 12 | 2 / 12 | 0.970 / 0.991 / 1.027 (14 of 20 above 1 at 2.50 A) |
| fermi_level_distance | N2 10o | 14 / 60 | 18 / 60 | 26 / 34 | 0.977 | 2 / 12 | 1 / 12 | 0.971 / 0.965 / 0.995 |
| R3b-psi0 | N2 10o | 14 / 60 | 12 / 60 | 30 / 30 | 1.005 | 2 / 12 | 1 / 12 | 1.002 / 1.018 / 0.996 |
| R3b | N2 10o | 10 / 60 | 8 / 60 | 19 / 21 (20 identical) | 1.013 | 0 / 12 | 1 / 12 | 1.000 / 1.031 / 1.007 |
| R0-exact-fast | N2 10o | 0 | 0 | 0 / 0 (60 identical) | 1.000 | 0 / 12 | 0 | 1.000 x3 |
| R0 against itself (cyclic next-seed pairs, r0_seed_noise.csv) | N2 10o | 22 / 60 | 18 / 60 | - | 1 by construction | 3 / 12 | 1 / 12 | - |
| two_state_lowering_vs_own_csf | Fe2S2 10o | 3 / 25 | 3 / 25 | 10 / 15 | 0.996 | 0 / 5 | 0 | - |
| diagonal_energy_gap | Fe2S2 10o | 3 / 25 | 3 / 25 | 10 / 15 | 0.996 | 0 / 5 | 0 | - |
| R3b-psi0 | Fe2S2 10o | 11 / 25 | 1 / 25 | 20 / 5 | 1.040 | 2 / 5 | 0 | - |
| R0-exact-fast, R3b | Fe2S2 10o | 0 | 0 | 25 identical each | 1.000 | 0 / 5 | 0 | - |
Reading: at N2 10o pi/5 every non-R0 local order has a geometric-mean ratio within 2.3 % of 1 and a count of out-of-band replicates (26-35 of 60) below R0-against-itself's (40 of 60). The cell-level one-sided rule therefore cannot rank the local orders against each other at 10o; the only one-signed features are the diagonal gap at 2.50 A (GM 1.027; 1e7 cell 1.123 with 0/5 below) and R3b-psi0 on Fe2S2 (20 of 25 above).

## 6. RAW: R0 against itself (seed band), EXP/end_to_end_analysis/r0_seed_noise.csv (34 cells; 5 cyclic ratios error(rep a)/error(rep a+1) each)
Recomputed N2 10o pi/5 from the raw R0-rerun records: 12/12 cell medians equal the CSV's to 1.1e-16.
| pool | cap | cell medians outside [0.95, 1.05] | of which > 1.05 | of which < 0.95 | median range | individual ratios outside band | > 1.05 | < 0.95 | ratio range |
|---|---|---|---|---|---|---|---|---|---|
| N2 10o | pi/4 | 4 / 12 | 4 | 0 | 0.984-1.123 | 39 / 60 | 22 | 17 | 0.630-1.527 |
| N2 10o | pi/5 | 4 / 12 | 3 | 1 | 0.866-1.108 | 40 / 60 | 22 | 18 | 0.629-1.709 |
| Fe2S2 10o | pi/4 | 0 / 5 | 0 | 0 | 0.996-1.039 | 7 / 25 | 4 | 3 | 0.750-1.236 |
| Fe2S2 10o | pi/5 | 1 / 5 | 1 (1.086 at 1e3 shots) | 0 | 0.979-1.086 | 11 / 25 | 6 | 5 | 0.671-1.389 |
- N2 10o cells whose R0-vs-R0 median exceeds 1.05: pi/4: 1.10 A 1e4 (1.102), 1.10 A 1e5 (1.059), 1.50 A 1e5 (1.058), 2.50 A 1e6 (1.123); pi/5: 1.10 A 1e4 (1.108), 1.10 A 1e6 (1.074), 1.50 A 1e5 (1.081); below 0.95: 1.50 A 1e4 (0.866).
- Agreement with REPORT s4 ("8 of 12 in band at each cap; Fe2S2 5/5 and 4/5") and s10 ("worse than 1.05 in 4 / 3 of 12") : exact.
- Notable coincidence: three of own-CSF's five "worse" cells at N2 10o pi/5 (1.10 A 1e4, 1.10 A 1e6, 1.50 A 1e5) are the same three cells where R0 against itself is > 1.05. 
- GAP: no seed band exists for N2 14o (the function needs R0 reruns of replicates 1-3 in this study; only 1.10 A replicate 1 was rerun). The 14o one-sided verdicts therefore have no measured noise yardstick; the cyclic ratios are also not independent (each replicate enters two ratios).

## 7. The CSF-span screen (P3): evidence and confounds
- DOC DESIGN s4 decision rule: "The screen goes if the unscreened runs match or beat the screened ones at equal shots (same comparison, unscreened / screened)."
- RAW (cells.csv / pairs.csv, family n2_14o_unscreened, reference "stored R0 screened", pi/4, R = 3, 3 replicates): median error ratio unscreened / screened per cell: 1.10 A: 1.006 (1/3 below) / 0.982 (3/3) / 0.908 (3/3) at 1e5 / 1e6 / 1e7 shots; 1.50 A: 0.939 (2/3) / 1.023 (1/3) / 0.983 (2/3); 2.50 A: 0.968 (2/3) / 1.009 (1/3) / 0.994 (2/3). 0 of 9 cells above 1.05; 6 of 9 at or below 1. 27 individual ratios: 17 below 1, 10 above, geometric mean 0.975, range 0.871-1.077. Median determinants unscreened / screened: 1.011-1.055 (e.g. 111,362 / 105,556 at 1.10 A 1e7; 163,372 / 155,695 at 2.50 A 1e7). Smallest admitted-label Jaccard per cell 0.953-0.967. (REPORT says "1-5 % more determinants"; the largest cell is 5.5 %.)
- RAW spot-check from the stored JSONL records, 1.10 A, 1e7 shots: unscreened 0.4349 / 0.4612 / 0.4227 mHa (109,823 / 111,541 / 111,362 determinants) vs stored screened R0 0.4792 / 0.4950 / 0.4844 mHa (105,305 / 106,527 / 105,556): ratios 0.9076 / 0.9316 / 0.8725, seeds 2213607565 / 2045531778 / 3367219592 equal on both sides. Matches cells.csv (0.908 / 0.932 / 0.872). Records: EXP/end_to_end/n2_14o_unscreened__quarter_pi__global_energy_lowering_from_secular_equation/1.10/replicate_{1,2,3}/en/Results_*/Results_*/param_sweep_results*.jsonl and MAIN/experiments/N2_14o_sweep_end_to_end_no_seniority_cap_2026-10-31/n2_14o_window0-13_end_to_end_..._donors_round_candidates/1.10/replicate_{1,2,3}/en/...
- RAW same-order control (runs.csv): unscreened R0-exact-fast / screened R0-exact-fast gives the same picture: 1.006 / 0.982 / 0.908 ; 0.939 / 1.023 / 0.989 ; 0.968 / 1.009 / 0.994; geometric mean 0.976, 10 of 27 above 1. So the order difference (R0-exact-fast vs R0) is not what drives it.
- CONFOUNDS (RAW, sampling-record configs of the two sides at 1.10 A replicate 1): three settings differ, not one: `csf_span_weight_threshold` None vs 1e-12; `en_csf_angle_donor_source` round_admitted_candidates vs round_candidates; `ucsf_pair_excitation_order` global_energy_lowering_from_secular_equation vs default R0. Same: seed, sector_admission_threshold 1e-6, R = 3, per-state seeding, spin targeting, max_seniority 10.
  1. Donor source (the owner's choice, DESIGN s1 row 7): the unscreened runs rebuild only admitted candidates; the screened runs rebuild every candidate. The comparison therefore measures (no screen + admitted-only donors) against (screen + all-candidate donors). DOC REPORT s1 cites the donor-source effect as "measured 2026-10-20 at uHa level" (docs 2026-10-18_psi0_referenced_angles s7.4) -- that measurement is on another system/size and was NOT re-checked by me. No arm isolates the screen alone (unscreened + round_candidates, or screened + round_admitted_candidates): NOT RUN.
  2. Not common random numbers: CODE CHEAP/main.py:1183-1184 "Per-state seeding indexes the streams by position, so runs with different thresholds do not share streams" -> equal seeds do not pair the unscreened and screened runs; the 3 ratios per cell are ratios of independent runs.
  3. Noise yardstick at 14o (RAW, computed by me from runs.csv, stored screened R0, cyclic ratios of replicates 1-3 per cell): individual R0/R0 ratios span 0.886-1.109, 10 of 27 outside [0.95, 1.05]; cell medians 0.956-1.036. So 8 of the 9 unscreened/screened medians (0.939-1.023) lie inside R0's own seed-to-seed spread; the exception is 1.10 A at 1e7 (0.908; all three replicates 0.873-0.932 while R0/R0 there is 0.968-1.022).
  4. Scope: pi/4 only, R = 3 only, 1e5-1e7 shots only, N2 14o only (no 1e8, no pi/5, no Fe2S2 22e16o where the screen question is hardest); REPORT s8 "Not run: 14o at pi/5 (screened and unscreened)". The live pi/5 batch is SCREENED only -> every pi/5 14o result arriving today is conditional on the screen; there is no unscreened pi/5 arm queued.
- CODE (tractability): the screen needs the ground state of H in the span of ALL generated CSFs (CHEAP/main.py:1179-1186, 1836-1846) = one CSF per label of the whole envelope -> it enumerates every label; under the contract it is not an admissible method step regardless of the end-to-end numbers. Its only role was to make R0's warm-up affordable (REPORT s1: "removes bug ledger O-32's pair-ordering cost, and with it the reason to keep the CSF-span screen").
- What the unscreened run still does up front (CODE CHEAP/main.py:228-281): the warm-up builds all 8,100 UCSFs of the envelope (REPORT s5: 3,244 s warm-up, 8.2 GB peak at 2.50 A, of which pair ordering 740 s). Dropping the screen without on-demand building therefore makes the up-front enumeration larger, not smaller (8,100 vs 1,492-1,753 states).
