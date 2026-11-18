# Code review, second pass (2026-11-18) — sector admission without a pool

Read-only review of what the first pass did not cover (scorers other than exact PT under
admission, `open_shell_sectors.py`, `sector_states_at_admission.py`, `validate_arguments`
against the sweep drivers). Notes are appended as findings arrive; an entry is "READ" (read
only) or "REPRODUCED" (script under the session scratchpad `review2/`).

Status: finished 2026-11-18 (see the summary at the end).

## Findings


## Checked and found correct (appended as they are checked)

- Item 2, `open_shell_sectors.py` (REPRODUCED, `review2/t1_open_shell_sectors.py`, 14 cases, 3,469 sectors): `sector_rank`,
  `sector_at_rank`, `sector_csf` (occupations, dtypes, decimals, coefficients, SOMO/DMO tuples) and
  `sector_determinant_count` (against a brute-force count) agree with `generate_CASCI_space(S_by2=0, l_pair_ex=False,
  l_single_spin_coupling=True)` entry by entry for: windows starting at orbital 1, 2, 3; windows ending before the last
  orbital; seniority lists [0,2,4,6], [0,4], [2,6] and the unsorted [4,0,2]; `sector_at_rank` raises past the end;
  a mask with an open shell outside the window raises ValueError. No defect found in this file.
- Item 1(a)-(c), `adaptive_sample` itself, pool path against no-pool path (REPRODUCED, `review2/t2_pool_vs_no_pool_other_scorers.py`
  on the symmetric H6 chain and `review2/t3_pool_vs_no_pool_irregular_h6.py <threshold>` on an irregular H6 where sectors
  are admitted in 2-3 batches; thresholds 1e-6, 3e-3, 2e-2 Ha^2). Same bag in the same order, same shots per state and
  component, same E0 per round, same active sets, scores equal to the last bit, for: residual_norm without and with amplitude
  access; residual_norm with spin targeting + spin completion between rounds; flat draws; the shared rng (no per-state
  seeding); adaptation 0.6 (a prior share: states admitted later get the seed's mean prior weight = uniform); two seed
  seniorities (0 and 2); run seniorities capped at 4; uniform_sectors (also with first_round_uniform_frac 1/3); exact PT with
  amplitude access; en_config. The mid-run refusal ("round r has n shots for m active states") fires in the same round with
  the same message in both paths. No defect found in the round loop for these scorers. (The states here are fixed random
  states per sector, so this does not test main.py's wiring or the builder: see below.)
- Item 1(a) on the stored 10-orbital runs of the final studies (REPRODUCED, read-only, `review2/t6_stored_final_study_checks.py`
  over 216 N2 + 90 Fe2S2 round_history files of the admission arms): residual_norm's allocation score of a state in its first
  active round (ucsf_support_residuals path) equals its admission D_res (residual_outside_bag path) on all 10,780 newly
  admitted states, worst relative difference 5.0e-13 (N2) / 9.8e-15 (Fe2S2); uniform_sectors: 425 rounds, the active states'
  shots never differ by more than 1; the en / residual_norm / uniform_sectors arms of one (geometry, replicate, budget) share
  round 1 and the round-2 admission scores exactly (170 pairs); shots per round sum to the budget, no shots on inactive rows,
  no duplicate (round, uid), cumulative shots consistent. The sweep manifests show exit 0 for all 90 sample + 90 pp calls of
  the N2 admission arms, so the driver emitted nothing main.py refused for this study.
- Item 1 + 2 + 3 through main.py itself (REPRODUCED, `review2/t4_main_wrapper.py`: main.py run as __main__ on an irregular H6
  with `SectorStatesAtAdmission.states_of_sectors` wrapped). Six runs: residual_norm and uniform_sectors on the whole window
  (batches of 28 + 3 sectors); residual_norm on CSF window 1-4 (5 + 1) and on window 1-5 with --max_seniority 2
  (8 + 1 + 1); uniform_sectors with --seniorities 0,4 (15); residual_norm on window 0-4 with seeds 0-2 at threshold 1e-3
  (3), without per-state seeding. In every batch every built state lists exactly the determinants of its sector (one
  open-shell pattern, inside the window, no repeats), their number equals the uid's ndets (sector_determinant_count),
  state[1] equals occupation_decimals(state[0]), the norm is 1, and the per-CSF fields of the grown pair selection stay
  aligned with index_of_uid. Round files: rows per round = states so far + scored-not-admitted sectors; a sector scored in
  round 2 and admitted in round 3 has both rows.
- Item 3, pair selection by batches (REPRODUCED, `review2/t5_pair_selection_batches.py`, H6, windows 0-5, 1-4, 1-5, 0-4;
  orders fermi_level_distance, diagonal_energy_gap, two_state_lowering_vs_own_csf, uniform_random seed 7): a sector's pairs,
  their order, generator matrices, pair-excitation space and sym_CSF_vec are bit-identical whether its CSF (made by
  open_shell_sectors.sector_csf) is selected alone, in a random batch, or in the list of every sector; the MP2 pool
  (sorted_ia / sorted_ampld, which the builder reads once from the seed selection) is the same for every batch.

## Findings (most severe first is the order of the final report; here in the order found)

- F1 (crash late / guard bypassed; no wrong numbers). `main.py:279` (the frame guard of `fermi_level_distance` inside
  `compute_pair_selection`) is not applied when the UCSFs come from the cache (`main.py:1794`, `cached_ucsfs is not None`:
  no pair selection is computed), and the UCSF cache key does not hold `--fermi_level_distance_in_any_frame`
  (`main.py:1770-1786`; by design, the order is the same index distance). Under admission the guard then fires for the first
  time at round 2, inside `sector_states_fn` -> `pair_selection_of` (`main.py:1939`), after round 1 has been sampled.
  REPRODUCED (`review2/` logs fermi1-5.log; irregular H6, a sidecar of orbital energies that do not ascend): run 1 with the
  flag fills the cache, exit 0; run 2, same command without the flag on that cache: "Loaded 1 UCSFs from cache", round 1
  runs, then ValueError "... needs orbital energies that ascend ..." at round 2 (exit 1); run 3 without the flag on an empty
  cache is refused before any sampling. A fixed-sector run (--seniorities 0, no admission) without the flag on the warm
  cache runs to the end (exit 0), on an empty cache it is refused: the guard depends on the cache state. Who is exposed: a
  command for a non-HF frame (Fe2S2 CASSCF) that omits the flag while a cache entry from a run with the flag exists.
- Item 3, the builder across batches and the rebuild cache (REPRODUCED, `review2/t7_main_wrapper_fresh_builder.py`: main.py on
  the irregular H6, orders fermi_level_distance / diagonal_energy_gap / two_state_lowering_vs_own_csf, windows 0-5 and 1-5,
  seeds 0 and 6; each command run twice on one cache). For every batch the states the grown builder returns equal, to the last
  bit, those of a fresh builder that holds only the seed selection and builds the same batch (so nothing left over from an
  earlier batch enters: batch 2 of 3 sectors after a batch of 28, batch 2 of 1 after 30). Built one sector at a time, a state
  differs only when it has donor rows in the batch (3 states, |dc| up to 9e-3; alone those rows are discarded): the intended
  dependence on the batch's donors, nothing else. The second run of each command reads every batch from the rebuild cache
  ("hit") and gets the same states.
- Item 3, cache keys (READ): the rebuild fingerprint = seed-only UCSF key + the batch's uids + E0 + flags + bag occupations +
  psi_0. Two runs can share an entry only with the same bag and psi_0 bytes and the same uid list; with the same residual a
  different --seniorities list shifts the ranks of a seniority as a block, so two different sector sets cannot give one uid
  list. No collision found. The seed entry is shared with a fixed-sector run over the same seniorities (same key, same
  content: REPRODUCED incidentally, fermi4.log reads the admission run's entry).
- Probes through main.py that ran clean (REPRODUCED, t4 logs): seed sector 2 (15 seeds, the closed-shell sector admitted
  later with a lower rank), seed sector 6, flat draws, --seniorities 4,0,2 (unsorted: ranks follow the given order, as the
  pool's list did).
- Item 2, the shared CSF prototype (REPRODUCED, `review2/t8_shared_prototype_not_mutated.py`): `_first_singlet_coupling` is
  cached for the process and its arrays are shared by every CSF of a seniority across admission batches; after a whole
  main.py run (no cache_dir, order two_state_lowering_vs_own_csf) the cached prototypes of seniority 2, 4, 6 still equal
  fresh `geneological_SD_CSF` output, so nothing mutates them in place.
- Item 4, the final studies' records (READ-ONLY count over the stored jsonl): N2 admission arms 216 sample + 216 pp records,
  Fe2S2 90 + 90, every status "success" (en R=3 and R=5, residual_norm, uniform_sectors): no flag main.py requires was
  omitted and nothing was refused for the configurations actually declared.

## Findings, continued (lower severity; none changes a number)

- F2 (driver and main.py disagree on what an admission configuration is; REPRODUCED by calling the driver's
  `validate_config`, inline script, 10 orbitals / 10 electrons). `experiments/parameter_sweep_naive_grid_search.py:338-348`
  still requires gradual_sector_growth (+ initial_sectors + sector_step) for sector admission and knows none of main.py's new
  rules (`main.py:716-749`, `main.py:836-842`):
    * admission without growth flags (what main.py now takes, and what test_main_runs_sector_admission_end_to_end runs):
      driver says "Invalid ['initial_sectors'] without gradual_sector_growth=True" -> the driver cannot emit the plain form;
    * admission + growth with sector_step 2; with the default pair order; with a pair window wider than the CSF window; with
      csf_span_weight_threshold: the driver validates all four (True) and main.py refuses each. They fail fast (in
      validate_arguments or round_schedule_options, before any state is built), one "failed" record per cell, driver exit 0.
  Consequence: the five older studies that declare admission without a pair order (fe2s2/n2 10o angle_cap_magnitudes,
  fe2s2/n2 10o end_to_end, n2 14o window0-13 end_to_end; default order, some with fixed_reference or round_candidates) can no
  longer be regenerated on main: intended by afa5079b, but nothing in the driver or sqdlab says so before launch.
  Also `studies/n2_10o_final_improved_supercharged_end_to_end.toml:24-25` says main.py "ignores them otherwise" about the
  growth flags; main.py refuses them otherwise (main.py:840).
- F3 (wasted work before a refusal; READ). `utils_sample_reallocation_optimized.py:737-748` builds the admitted sectors'
  states (pair selection, angles, UCSFs, <U|H|U>) and only then `:773-777` refuses the round for having fewer shots than
  active states, although `len(all_uids) + len(newly)` is known before the build. At 14 orbitals a round-3 refusal (thousands
  of sectors) comes after the whole build.
- F4 (performance, stale comment; READ). Under admission the residual_norm scorer does not read the round's
  `residual_outside_bag`: `_make_unseen_residuals` (`:1536-1573`) builds a second PyCI operator over the bag and every unseen
  determinant of every active state (`ucsf_support_residuals` -> `pyci_coupling_to_bag`). The numbers agree (5e-13, see
  above); the cost is the "whole label list" pass that f15a2c67 removed for exact PT. The section comment at `:1496-1497`
  ("ucsf_support_residuals, as admission does") and `round_residual_outside_bag`'s docstring ("a round's admission and its
  allocation scorer ... read the same result") are true for exact PT only.
- F5 (unused work kept from the pool builder; READ). `psi0_referenced_angles.py:408` computes <U|H|U> of every built state
  and stores it in the rebuild cache; the no-pool loop drops it (`sector_states_at_admission.py:51`, `states, _, summary`).
  The grown per-CSF fields (generator matrices, pair-excitation spaces) of every admitted sector stay in memory for the whole
  run though a sector is built once (`sector_states_at_admission.py:45-48`).
- F6 (a check that silently checks nothing; READ, not run). `sqdlab/preparation_states.py:189-191` takes the states of the
  phase check from rows with a recorded `admission_capture_fraction`; runs without a pool never record one
  (`utils_sample_reallocation_optimized.py:750`), so the check covers 0 states for them without saying why.
- F7 (missing guard; READ). `main.py:1931-1933` checks that a SEED state lists its sector's whole determinant set (uid ndets);
  no such check exists for a state built at admission (`utils_sample_reallocation_optimized.py:739-743`), although D_res
  sums over the whole set. It held in every case run here (six windows / seniority sets on H6).

## Summary

No defect that gives wrong numbers was found in the four items. One reproduced defect (F1: the Fermi frame guard depends on
the cache state and can fire at round 2), one reproduced driver / main.py rule mismatch (F2), the rest are cost or
bookkeeping observations.

## Not reached

- `sqdlab/registry.py` beyond the admission, growth, pair-order and Fermi knobs and `driver_args`; `sqdlab/sweep.py`
  `execute` (only `plan` and `cache_key` were read).
- en_bandit scorers (refused under admission); the pool path with `rebuild_candidates_fn` (no longer reachable from main.py).
- The builder with `supplement_en_by_mp2` and with `uniform_random` in a full main.py run (only its pair selection was
  checked by batches).
- Anything at 14 orbitals or above (memory and time of F3-F5 are read from the code, not measured).
- sqdlab readers of the new round files other than the two places named in F6 and in the first pass' C2.
