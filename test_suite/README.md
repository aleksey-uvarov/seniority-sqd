# Tests

```bash
.venv/bin/python -m pytest -q test_suite                         # 230 tests
.venv/bin/python -m pytest -q test_suite --include-long-tests    # + 37 long tests
```

Timed on an Apple-silicon laptop, 2026-12-20, before the rotation engine and resume tests (2026-12-24, timed on a
shared Trillium login node with 4 threads): 199 tests in about 45 s, 10 long ones in about 110 s more. Of the 45 s, the eight `main.py` runs of `test_main_end_to_end.py` take
22 s, the other 158 tests of the code 21 s (fixture setup included), the 31 tests of the notebook library 0.4 s, and the
collection about 3 s.

A test is kept only if it does one of the following:

| tag | the test checks |
|---|---|
| **ref** | a result against an independent reference: PySCF, a dense diagonalization, brute force, a closed form, a hand value, statsmodels or scipy |
| **bug** | a defect that once changed numbers without raising an error (with its entry in `docs/21_CODE__BUG_LEDGER.md` where it has one) |
| **same** | that two routes in this code give the same numbers bit for bit (fast and slow, parallel and serial, cached and computed) |
| **contract** | the output of an entry point or a file that another component parses |
| **golden** | draws recorded from earlier code, which the published runs used |

Not tested: figure appearance (legends, colours, captions, layout), argument plumbing and validation messages, compatibility
with records of retired options, the notebooks (except the dense checks of `notebooks/but_why/` below), and the cluster launchers. The suite of 2026-12-16 (about 1,450 tests, about
14 min) tested those as well; it is in Git history before the commit that replaced it.

**Long tests** (`@pytest.mark.long`; skipped unless `--include-long-tests`) read stored runs under `results/` or
`experiments/`, which a public checkout may not have, or take more than 5 s. In a checkout without the run data they skip.

Seconds are per test function, summed over its parameters (n).

## `test_csfs_and_ucsfs.py`: CSFs, angles, pair selection, UCSFs (26 tests, 5.5 s)

| test | n | tag | why | s |
|---|---|---|---|---|
| `TestCSFMaxSeniority4::test_10orb_10elec` | 1 | ref | CSF count equals the genealogical closed form at (10e,10o) | 0.0 |
| `TestCSFWithCoreElectrons::test_10orb_10elec_actmo1_to_8_maxsen6` | 1 | ref | the same with frozen core orbitals | 0.0 |
| `TestSingleSpinCoupling::test_count_matches_C_nactorb_s` | 1 | ref | one coupling per sector: C(n, s) CSFs | 0.8 |
| `test_reverse_move_flips_two_determinant_csf_once` | 1 | bug R-40 | the sign of a reverse pair move was applied once per determinant | 0.0 |
| `test_forward_move_keeps_the_sign` | 1 | bug R-40 | the forward move must not flip | 0.0 |
| `test_en_reference_energy_matches_pyscf_rhf` | 1 | ref | the reference determinant's energy is PySCF's RHF energy | 0.0 |
| `test_en_amplitude_matches_manual_slater_condon_construction` | 1 | ref | EN amplitude against an explicit Slater-Condon build | 0.0 |
| `test_pair_excitation_matches_the_rotation_the_code_applies` | 4 | ref | the angle's pair excitation is the rotation the UCSF applies | 0.0 |
| `test_psi_ref_is_variationally_below_every_single_coupling` | 1 | ref | the angle reference is the lowest state of its sector | 0.1 |
| `test_direct_rows_reproduce_theta_from_their_own_energies` | 1 | ref | theta = arctan(c2/c1) recomputed from the stored energies | 0.2 |
| `test_donor_theta_is_the_c1_weighted_mean` | 1 | ref | donor angle by hand | 0.0 |
| `test_angle_cap_clips_every_returned_angle_after_the_donor_mean` | 1 | contract | every angle is capped (the method's definition) | 0.2 |
| `test_the_residual_path_reproduces_the_helm_path_exactly` | 1 | same | psi_0-referenced angles through the residual equal the dense route | 0.7 |
| `test_without_the_phase_the_angles_change` | 1 | bug R-2 | the sign gauge is needed: without it the angles differ | 0.1 |
| `Test4Orb4ElecSen2::test_parallel_ia_pairs_match_serial` | 1 | same | parallel pair selection equals the serial one (includes the class setup) | 2.8 |
| `Test4Orb4ElecSen2::test_parallel_sym_vecs_match_serial` | 1 | same | the same for the symmetric CSF vectors | 0.0 |
| `test_noise_level_lowerings_are_ordered_by_pair_index` | 1 | bug | eigensolver noise reordered pairs, hence UCSFs, between runs (CACHE_VERSION 2) | 0.0 |
| `test_lowest_eigenpair_is_reproducible_on_the_sparse_path` | 1 | bug | the same defect, on the sparse eigensolver | 0.0 |
| `test_pyci_couplings_equal_python_elements` | 1 | same | PyCI couplings equal the Python matrix elements | 0.2 |
| `test_secular_lowerings_match_a_dense_solve_including_tiny_and_degenerate_cases` | 1 | ref | pair-order energies against a dense solve | 0.0 |
| `test_fermi_order_runs_where_the_orbital_energies_do_not_ascend` | 1 | contract | the pair order of the current studies runs on non-ascending energies | 0.1 |
| `test_vectorized_diagonal_equals_helm_between_sds_bit_for_bit` | 1 | same | the vectorized Slater-Condon diagonal | 0.0 |
| `test_make_uvec_full_builds_no_full_space_matrices_and_the_same_states` | 1 | same | UCSFs without full-space matrices are the same arrays | 0.1 |

## `test_caches.py`: the CSF/UCSF cache (6 tests, 1.6 s)

| test | n | tag | why | s |
|---|---|---|---|---|
| `test_theta_summary_round_trips` | 1 | contract | the angle summary stored with an entry reads back | 0.0 |
| `test_missing_entry_is_none` | 1 | contract | a miss is a miss, not an error | 0.0 |
| `test_theta_ref_seniority_changes_the_ucsf_key` | 1 | bug O-8 | a key without an input serves a state built from another input | 0.0 |
| `test_en_csf_key_encodes_the_angle_cap_but_other_sources_do_not` | 1 | bug O-8 | the angle cap is part of the key | 0.0 |
| `test_a_second_process_waits_for_the_first_ones_build_and_loads_the_entry` | 1 | contract | concurrent runs build one entry once (real processes) | 1.6 |
| `test_with_releases_the_lock_on_an_exception_and_one_lock_is_held_at_a_time` | 1 | contract | a failed build does not leave the lock held | 0.0 |

## `test_determinant_conventions.py`: conventions across modules (14 tests, 0.1 s)

| test | n | tag | why | s |
|---|---|---|---|---|
| `test_the_converted_vector_gives_pycis_energy_and_the_raw_one_does_not` | 1 | bug R-2 | PyCI to interleaved sign gauge, checked by the energy | 0.0 |
| `test_phase_relates_helm_and_pyci_hamiltonians` | 1 | bug R-2 | the gauge relates the two Hamiltonian matrices | 0.0 |
| `test_phase_fixed_pyci_vector_is_a_helm_eigenvector` | 1 | bug R-2 | the converted ground state is an eigenvector of the other matrix | 0.0 |
| `test_en_scorer_matches_pyci_only_reference` | 1 | ref | EN scores against a PyCI-only computation | 0.0 |
| `test_key_handles_more_than_64_spin_orbitals` | 1 | contract | the one determinant key (`main._sd_to_decimal`) is exact past 64 spin orbitals | 0.0 |
| `test_read_then_enrich_dedup_keeps_every_distinct_determinant` | 1 | bug R-17, R-35 | two key conventions duplicated and dropped determinants (up to +0.016 mHa) | 0.0 |
| `test_built_at_once_or_extended_in_steps_it_is_pyci_sparse_op_bit_for_bit` | 1 | same | the operator built into reserved room is `pyci.sparse_op` | 0.0 |
| `test_path1_sidecar_roundtrip_exact` | 1 | contract | orbital energies read from the FCIDUMP's sidecar file | 0.0 |
| `test_auto_without_sidecar_raises_instead_of_falling_back` | 1 | contract | no silent fallback to the HF reconstruction, wrong for open-shell active spaces | 0.0 |
| `test_pair_pool_does_not_depend_on_orbital_energies` | 2 | contract | EN-CSF and uniform angles do not use orbital energies, so `diag_h1` is harmless there | 0.0 |
| `test_ffsim_string_is_beta_then_alpha` | 1 | bug R-39 | ffsim bitstring order | 0.0 |
| `test_alpha_beta_split_matches_ffsim_for_every_address` | 1 | bug R-39 | the split against ffsim at every address | 0.0 |
| `test_pyci_determinants_go_into_pyscf_layout_without_a_sign_change` | 1 | ref | PyCI vector in PySCF's CI layout, against PySCF's own FCI | 0.0 |

## `test_sector_admission.py`: residual, admission, seeds, CSF-span screen (15 tests, 4.2 s)

| test | n | tag | why | s |
|---|---|---|---|---|
| `test_ucsf_diagonal_energies_are_helm_elements_and_are_cached` | 1 | ref | diagonal energies are Slater-Condon elements | 0.0 |
| `test_the_residuals_match_helm_and_a_candidate_in_the_bag_is_refused` | 1 | ref | residual against element-by-element H psi_0 | 0.0 |
| `test_the_residual_outside_the_bag_is_the_signed_sum_over_the_bag_on_every_determinant_h_connects` | 1 | ref | the same on a wider system, every connected determinant | 0.2 |
| `test_contributions_from_two_bag_determinants_cancel_in_the_residual` | 1 | ref | signed sum, not a sum of magnitudes | 0.0 |
| `test_bitstrings_are_exact_beyond_53_orbitals_and_main_agrees` | 1 | contract | integer bitstrings stay exact past 53 orbitals | 0.0 |
| `test_states_built_at_admission_are_the_pools_rebuilt_states` | 3 | same | states built at admission equal those of a pool of every sector | 0.3 |
| `test_a_growing_bag_gives_residual_outside_bags_bytes_every_round` | 2 | same | the residual kept across rounds (O-67) equals the recomputed one | 2.1 |
| `test_past_the_memory_limit_the_kept_rows_stay_and_later_rows_are_evaluated_every_round` | 1 | same | the same once the memory cap binds | 1.2 |
| `test_the_seed_state_of_the_hf_string_is_the_sector_seed_and_its_reference_bit_for_bit` | 1 | same | the HF determinant as seed equals the sector seed | 0.0 |
| `test_an_open_shell_reference_is_the_determinant_itself_and_nothing_is_diagonalized` | 1 | contract | an open-shell seed is one determinant (the (22e,16o) AF seed) | 0.0 |
| `test_span_ground_state_matches_a_dense_utilcsf_diagonalization` | 1 | ref | CSF-span ground state against a dense solve | 0.2 |
| `test_zero_span_weight_is_zero_fci_weight_on_the_pattern` | 1 | ref | zero span weight only where FCI has zero weight | 0.0 |

## `test_sampling_and_rounds.py`: the adaptive rounds (22 tests, 0.3 s)

| test | n | tag | why | s |
|---|---|---|---|---|
| `test_lowest_scored_rule_gives_the_lowest_funded_state_the_fixed_shots` | 1 | ref | b_min policy on hand-made scores | 0.0 |
| `test_highest_scored_rule_gives_the_top_state_the_fixed_shots` | 1 | ref | b_max policy | 0.0 |
| `test_highest_scored_only_rule_gives_the_top_state_the_fixed_shots_and_no_other_state_any` | 1 | ref | all shots to the top state | 0.0 |
| `test_stop_rule` | 1 | ref | stop at the first round lowering E0 by less than epsilon_1 | 0.0 |
| `test_a_round_beyond_what_the_multinomial_can_draw_is_refused_and_names_the_floor` | 1 | contract | numpy's multinomial limit is refused, not overflowed | 0.0 |
| `test_a_run_draws_what_the_same_run_over_a_pool_of_every_sectors_state_drew` | 4 | golden | the whole loop with admission, draw for draw (H6, recorded at 219b9ba5) | 0.1 |
| `test_a_sector_scored_below_the_threshold_keeps_its_row_and_draws_nothing` | 1 | contract | a refused sector keeps its score and gets no shots | 0.1 |
| `test_admission_and_the_exact_pt_scorer_of_a_round_share_one_residual` | 1 | same | admission and exact PT read one residual | 0.0 |
| `test_a_sector_the_run_does_not_admit_is_neither_scored_nor_built` | 1 | contract | the cost of a round is only the admitted sectors | 0.0 |
| `test_a_run_ends_when_a_round_lowers_the_energy_by_less_than_the_threshold` | 1 | contract | the stopping rule inside the loop | 0.0 |
| `test_only_the_highest_scored_state_is_sampled_and_never_more_than_b` | 1 | contract | b is a per-state cap | 0.0 |
| `test_a_run_ends_when_no_state_reaches_the_floor` | 1 | contract | the score floor ends the run | 0.0 |
| `test_the_not_squared_admission_score_at_the_root_of_the_threshold_admits_the_same_sectors` | 1 | same | sqrt(D_res) > eps2 admits what D_res > eps2^2 admits | 0.0 |
| `test_a_round_whose_solve_fails_ends_the_run_whatever_the_rounds_rule` | 1 | contract | a failed solve is not reported as an energy | 0.0 |
| `test_a_round_past_two_to_the_53_shots_is_split_in_exact_integers` | 1 | contract | an exact integer split of the shots past 2^53 | 0.0 |
| `test_a_states_draws_ignore_the_other_states_shot_count` | 1 | contract | per-state seeding: a state's draws depend on its own seed only | 0.0 |
| `test_samples_nest_across_budgets` | 1 | contract | a smaller budget's draws are a prefix of a larger one's | 0.0 |
| `test_without_the_flag_sample_from_csf_draws_exactly_as_before` | 1 | golden | the \|c\|^2 law draws what the stored runs drew | 0.0 |
| `test_sample_from_csf_draws_every_determinant_alike` | 1 | ref | flat draws: 1/n per determinant | 0.1 |

## `test_spin.py`: spin completion, S^2, singlet-targeted solves (20 tests, 2.7 s; long: 1, 9 s)

| test | n | tag | why | s |
|---|---|---|---|---|
| `test_enrichment_is_the_full_spin_multiplet_of_the_occupation` | 6 | ref | completion gives every M_s = 0 determinant of the occupation | 0.0 |
| `test_enrichment_is_closed` | 1 | ref | completion is idempotent | 0.0 |
| `test_every_round_diagonalizes_a_spin_complete_bag` | 1 | contract | spin targeting needs a set closed under S^2 every round | 0.0 |
| `test_the_vectorized_list_completion_is_the_loop_over_check_and_enrich_ucsf` | 1 | same | vectorized completion equals the loop | 0.0 |
| `test_spin_squared_matches_pyscf_and_has_spin_eigenvalues` | 1 | ref | S^2 against PySCF's `spin_square` | 0.0 |
| `test_the_spin_targeted_solve_returns_the_bags_lowest_singlet` | 2 | ref | against every exact eigenpair of the bag (dense and ARPACK) | 0.8 |
| `test_the_singlet_penalty_is_the_baselines_and_does_not_change_the_energy` | 1 | ref | lambda = 0.2 Ha shifts no singlet energy | 0.0 |
| `test_a_beaten_penalty_raises_and_the_round_loop_does_not_swallow_it` | 1 | contract | a non-singlet root is an error, not a result | 0.0 |
| `test_the_warm_started_chain_finds_the_lowest_of_near_degenerate_singlets` | 1 | ref | warm starts against cold solves at near degeneracy | 1.6 |
| `test_two_open_shells_split_by_twice_the_exchange_integral` | 1 | ref | singlet-triplet splitting = 2K (O-22) | 0.0 |
| `test_en_config_scores_are_the_formula_never_negative_and_bounded_by_the_exact_drop` | 1 | ref | configuration scores against the exact energy lowering | 0.1 |
| `test_sparse_spin_matches_pyscf` | 3 | ref | S^2 of incomplete and open-shell states against PySCF | 0.0 |
| `test_a_warm_start_in_another_symmetry_block_still_gives_the_lowest_singlet` | 1 | bug O-24, long | a warm-started solve stayed in the previous psi_0's symmetry block | 8.6 |

## `test_orbital_rotation.py`: post-sampling orbital rotation (13 tests, 1.3 s)

| test | n | tag | why | s |
|---|---|---|---|---|
| `test_1_1_energy_roundtrip_full_fci` | 2 | ref | energy in the full space is FCI | 0.0 |
| `test_1_4_partial_subspace_energy_is_an_upper_bound` | 1 | ref | variational in a subspace | 0.0 |
| `test_1_5_alpha_beta_not_conflated` | 1 | ref | open-shell case against FCI | 0.0 |
| `test_2_2_analytical_vs_fd_gradient_agreement` | 1 | ref | orbital gradient against finite differences | 0.0 |
| `test_2_3_frozen_energy_is_globally_minimized_at_kappa_zero_for_fci` | 1 | ref | no rotation lowers FCI | 0.0 |
| `test_2_4_optimizer_convergence_n2_partial_subspace` | 2 | ref | the optimizer lowers the N2 subspace energy | 0.3 |
| `test_3_1_rediag_lowers_energy_partial_subspace` | 1 | ref | re-diagonalization after rotation is variational | 0.0 |
| `test_3_2_rediag_on_fci_subspace_is_invariant` | 1 | ref | FCI is invariant under rotation | 0.0 |
| `test_3_2b_rediag_respects_open_shell_occupation` | 1 | ref | open-shell occupations kept | 0.0 |
| `test_3_3_micro_casscf_monotonic_convergence` | 1 | ref | macro-iterations never raise the energy | 1.0 |
| `test_4_1_fcidump_roundtrip` | 1 | contract | the rotated FCIDUMP reads back to the same integrals | 0.0 |

## `test_rotation_threaded_engine.py`: the threaded engine of the rotation (23 tests; long: 2, 32 s)

| test | n | tag | why | s |
|---|---|---|---|---|
| `test_operator_rdms_and_spin_equal_pycis_in_rotated_orbitals` | 2 | ref | operator, RDMs and S^2 against PyCI | 0.3 |
| `test_the_pattern_is_pycis_lower_triangle_and_the_blocks_cover_every_row` | 2 | ref | couplings are PyCI's | 0.0 |
| `test_results_do_not_depend_on_the_thread_count` | 2 | same | 1 thread and several, bit for bit | 1.4 |
| `test_the_solve_finds_pycis_singlet`, `test_the_rotation_agrees_cycle_by_cycle` | 4 | ref | energies and orbitals against the PyCI route | 8.8 |
| `test_without_a_spin_target_it_finds_pycis_lowest_root_on_a_set_not_closed_under_spin` | 1 | ref | the solve of H alone | 0.1 |
| `test_rdm_scratch_is_capped_and_its_block_count_does_not_change_the_rdms` | 1 | same | fewer blocks give the same RDMs | 0.1 |
| `test_joblib_workers_keep_the_jobs_thread_count` | 3 | bug | joblib overrode the job's thread count in its workers | 1.1 |
| `test_the_jobs_thread_count_is_used_when_numbas_is_not_set` | 1 | contract, long | NUMBA, PYCI, OMP thread variables in that order | 9.5 |
| `test_refusals`, `test_a_numba_that_does_not_import_is_refused_before_any_solve` | 3 | contract | refused at the start, not hours later at the rotation | 0.1 |
| `test_main_runs_it_and_each_engine_resumes_the_others_checkpoint` | 1 | same, long | `main.py` with both engines, checkpoints exchanged | 22.4 |
| `test_the_driver_forwards_the_engine_outside_the_resume_key` | 1 | contract | sweep driver flag | 1.1 |

## `test_rotation_resume.py`, `test_rotation_resume_acceptance.py`: rotation checkpoint and resume (34 tests; long: 25)

`test_rotation_resume_acceptance.py` (11 tests, all long, 59 s) runs `main.py`: a rotation cut and resumed equals the
uninterrupted one, and checkpoints of another determinant set or with an altered energy are refused. `test_rotation_resume.py`
(23 tests; 14 long) checks the same through the library, that checkpointing changes no result bit, that an interrupted write
keeps the previous file, and the cap on cycles; six of its long tests need job 3152156's snapshot and skip without it.

## `test_baselines.py`: UCJ-SQD, random-CR, Krylov (17 tests, 3.1 s)

| test | n | tag | why | s |
|---|---|---|---|---|
| `test_the_soft_singlet_penalty_is_the_lowest_root_of_h_plus_lambda_s2_squared_and_reports_its_h` | 1 | ref | penalized solve against a dense solve | 0.5 |
| `test_in_a_space_closed_under_s2_the_soft_penalty_gives_main_pys_exact_singlet` | 1 | same | the baselines' singlet equals the method's | 0.1 |
| `test_where_the_eight_root_davidson_fails_on_a_4_x_4_space_the_solve_is_the_dense_root` | 1 | bug R-57, O-49 | eight Davidson roots of a 16-determinant space did not converge | 0.0 |
| `test_the_penalized_davidson_above_the_dense_cutoff_matches_a_dense_solve` | 1 | ref | iterative penalized solve against dense | 1.5 |
| `test_heavy_hex_truncation_zeroes_only_entries_outside_the_pairs` | 2 | ref | LUCJ pair truncation by hand | 0.0 |
| `test_all_to_all_default_gives_the_old_ucj_state` | 1 | golden | the default UCJ state is unchanged | 0.0 |
| `test_a_written_sample_is_read_back_as_the_same_alpha_and_beta_strings` | 1 | contract | stored UCJ draws read back | 0.0 |
| `test_a_sample_is_refused_when_its_identity_differs_or_is_missing` | 1 | contract | a draw of another run is refused | 0.0 |
| `test_rows_are_read_by_the_package_as_beta_left_alpha_right` | 1 | contract | bit order passed to qiskit-addon-sqd | 0.0 |
| `test_h4_every_iteration_is_variational_and_the_full_space_gives_fci` | 3 | ref | random-CR reaches FCI when every determinant is drawn | 0.3 |
| `test_the_span_state_embedded_in_the_product_of_its_strings_has_the_pyci_energy` | 1 | ref | span solve against PyCI | 0.2 |
| `test_dense_sector_hamiltonian_is_real_symmetric_and_reproduces_fci` | 1 | ref | Krylov Hamiltonian against FCI | 0.2 |
| `test_propagated_states_match_dense_matrix_exponential_and_keep_their_norm` | 1 | ref | time evolution against expm | 0.3 |
| `test_ucj_state_rotation_preserves_molecular_expectation` | 1 | ref | UCJ in the declared orbital basis keeps <H> | 0.0 |

## `test_hci_open_shell_seed.py`: the open-shell HCI seed of [2Fe-2S] (2 tests, 0.1 s)

| test | n | tag | why | s |
|---|---|---|---|---|
| `test_the_af_seed_is_the_one_determinant_aaaaabbbbb_with_the_energy_pyscf_gives_it` | 1 | ref | the seed is `aaaaabbbbb` as `--theta_ref_determinant` parses it; HCI starts there at PySCF's <D\|H\|D> (two determinants before 2026-12-23) | 0.0 |
| `test_both_open_shell_seeds_spin_complete_to_the_same_252_determinants` | 1 | ref | C(10, 5) determinants for `af` and `af_pair`, so their spin-completed curves agree | 0.0 |

## `test_sqdlab.py`: analysis behind the figures and tables (26 tests, 1.8 s; long: 6, 60 s)

| test | n | tag | why | s |
|---|---|---|---|---|
| `test_geometric_summary_and_zero_policy` | 1 | ref | geometric mean and SD by hand | 0.0 |
| `test_paired_exact_resolution_and_bh` | 1 | ref | exact paired test and Benjamini-Hochberg by hand | 0.1 |
| `test_miss_probabilities_by_hand` | 1 | ref | error-bound miss probabilities by hand | 0.0 |
| `test_union_bound_by_hand` | 1 | ref | union bound by hand | 0.0 |
| `test_bounds_cover_the_exact_quantile_of_independent_misses` | 3 | ref | the bound covers the exact quantile | 0.2 |
| `test_subspace_solver_reaches_fci_on_h4` | 1 | ref | the bound's solver reaches FCI | 0.0 |
| `test_paired_t_power_matches_statsmodels_where_that_is_finite` | 1 | ref | power against statsmodels | 0.1 |
| `test_load_runs_joins_dedupes_and_reports` | 1 | contract | the run tables load into one frame without duplicates | 0.1 |
| `test_config_validation` | 1 | contract | a malformed study is refused | 0.0 |
| `test_frame_disagreement_is_an_error` | 1 | contract | runs on different integrals are not compared | 0.0 |
| `test_attach_errors_keeps_the_sign` | 1 | ref | error = E - E_FCI, signed | 0.0 |
| `test_driver_args_reject_inapplicable_missing_and_unknown_knobs` | 1 | contract | sqdlab builds only valid driver calls | 0.0 |
| `test_parse_round_file` | 4 | contract | the round-file names `main.py` writes | 0.0 |
| `test_fci_seniority_weights_known_superposition` | 1 | ref | seniority weights by hand | 0.0 |
| `test_inclusion_probabilities_by_hand` | 1 | ref | probability that a determinant is drawn | 0.0 |
| `test_expected_lowering_and_new_determinants_match_a_simulation_of_the_draws` | 2 | ref | expected values against a simulation | 0.8 |
| `test_two_equally_drawn_disjoint_halves_of_the_target` | 1 | ref | preparation fidelity F_prep = 1/2 by hand | 0.0 |
| `test_summaries_refuse_to_pool_settings_that_vary_inside_a_cell` | 1 | bug | silent pooling of different settings, found by the review of the analysis code | 0.0 |
| `test_the_curve_points_are_the_geometric_mean_over_the_seeds_and_the_mean_dimension` | 1 | ref | baseline curve points by hand | 0.0 |
| `test_the_planted_ratios_and_verdicts_of_a_synthetic_factorial` | 1 | ref | the factorial analysis recovers planted effects | 0.5 |
| `test_states_built_at_admission_give_the_recorded_draws` | 1 | golden, bug O-41, long | rebuilt states give a stored run's draws in every round | 1.7 |
| `test_a_paired_ablation_reads_the_replicates_present_at_every_level_of_each_cell` | 1 | contract, long | pairing on a stored study | 0.0 |
| `test_fci_reference_reproduces_published_value` | 1 | ref, long | the FCI reference energy quoted in the paper | 7.1 |
| `test_every_round_file_on_disk_parses` | 1 | contract, long | every stored round file parses | 1.3 |
| `test_rebuilt_states_of_a_real_run_give_its_new_determinants` | 1 | golden, long | a stored N2 run's states rebuilt | 49.3 |
| `test_missing_seeds_do_not_establish_pairs` | 1 | contract, long | rows without a seed are not paired | 0.1 |

## `test_main_end_to_end.py`: `main.py` as the sweep driver calls it (8 tests, 21.6 s; long: 3, 39 s)

One `main.py` process per production path, on H4, H6 or N2 (10e,10o); each checks the stdout and files the sweep driver
parses, and the tags say what else.

| test | n | tag | why | s |
|---|---|---|---|---|
| `test_a_sampling_call_and_its_post_processing_with_the_rotation_under_the_threshold_policies` | 1 | contract | threshold rounds, `--read_only` post-processing, rotation | 3.0 |
| `test_a_run_stopped_by_its_stop_file_writes_every_output_equal_to_the_same_rounds_of_the_run_without_it` | 1 | same | a stopped run's outputs equal the uninterrupted run's | 2.8 |
| `test_main_runs_sector_admission_end_to_end` | 1 | contract | sector admission | 3.1 |
| `test_main_runs_spin_targeted_solves_end_to_end` | 2 | contract | spin targeting, with and without admission | 2.8 |
| `test_main_the_hf_determinant_reproduces_the_sector_seed_byte_for_byte` | 1 | same | seed determinant against seed sector, byte for byte | 2.9 |
| `test_main_runs_with_psi0_referenced_angles_end_to_end` | 1 | contract | psi_0-referenced angles | 3.1 |
| `test_fixed_sector_cli_keeps_all_sectors_and_cache_replays_identical_draws` | 1 | same | fixed sectors (the ablation arm); a cache hit replays the draws | 3.0 |
| `test_a_run_resumed_after_a_saved_round_writes_every_output_of_the_uninterrupted_run` | 3 | same, long | resume after saved rounds, N2 (10e,10o) | 37.0 |

## `test_but_why_*.py`: the library of `notebooks/but_why.ipynb` (31 tests, 0.4 s)

Seven files, one per module of `notebooks/but_why/`, on H2, H2O (6o, 8e) and small models. They check the numbers the
notebook reports against dense calculations; its stored tables and figures are not tested.

| test | n | tag | why | s |
|---|---|---|---|---|
| `test_but_why_cipsi.py::test_cipsi_grown_to_the_whole_space_reaches_the_fci_energy` | 3 | ref | CIPSI grown to the whole space gives the FCI energy | 0.15 |
| `test_but_why_cipsi.py::test_the_diagonal_energies_are_the_diagonal_of_the_pyci_operator` | 1 | ref | diagonal energies equal the PyCI operator's diagonal | 0.0 |
| `test_but_why_cipsi.py::test_hci_from_a_seed_reaches_the_fci_energy_with_the_dimension_and_spin_of_every_iteration` | 1 | ref | seeded HCI reaches FCI; dimension and spin of every iteration | 0.01 |
| `test_but_why_determinant_sets.py::test_a_ucj_sample_file_in_interleaved_occupation_order_is_read_as_bit_p_is_orbital_p` | 1 | contract | UCJ sample files are read in the determinant convention of the other sets | 0.0 |
| `test_but_why_direct_selection.py::test_ranking_is_the_dense_en_pt2_order` | 1 | ref | direct selection ranks by dense EN-PT2 | 0.01 |
| `test_but_why_direct_selection.py::test_restricting_to_sectors_never_adds_a_determinant_outside_them` | 1 | contract | sector-restricted selection stays in the allowed sectors | 0.0 |
| `test_but_why_exchange.py::test_spin_ladder_of_h2_equals_dense_pyscf` | 1 | ref | spin ladder against dense PySCF | 0.0 |
| `test_but_why_exchange.py::test_spin_ladder_of_the_model_equals_dense_pyscf` | 3 | ref | the same on the model, per minimum seniority | 0.06 |
| `test_but_why_exchange.py::test_spin_ladder_of_an_ionic_class_space_equals_dense_pyscf` | 2 | ref | the same in each ionic-class space | 0.04 |
| `test_but_why_exchange.py::test_a_penalty_below_the_spin_gaps_is_caught_by_the_spin_squared_check` | 1 | contract | a too-small spin penalty shows up as nonzero S^2 | 0.0 |
| `test_but_why_exchange.py::test_the_two_ionic_classes_partition_the_one_double_one_empty_determinants` | 1 | ref | ionic classes against a plain loop, model and [2Fe-2S] | 0.07 |
| `test_but_why_exchange.py::test_every_space_is_closed_under_spin_squared` | 2 | ref | every space is closed under S^2; a broken one is refused | 0.0 |
| `test_but_why_exchange.py::test_the_ionic_spaces_are_nested_between_v_10_and_v_8` | 1 | ref | space sizes by hand (252, 3500, 2800, 6300) | 0.02 |
| `test_but_why_exclusive_determinants.py::test_bit_counters_count_electrons_in_a_block_the_electrons_moved_and_the_block_spin` | 1 | ref | block electron counts and spin by hand | 0.0 |
| `test_but_why_selection_scores.py::test_h2_scores_match_the_integrals_of_the_fcidump` | 1 | ref | H2 scores from the FCIDUMP integrals | 0.0 |
| `test_but_why_selection_scores.py::test_h2o_scores_match_a_dense_calculation` | 1 | ref | H2O scores against a dense calculation | 0.01 |
| `test_but_why_selection_scores.py::test_exact_single_lowering_equals_dense_rediagonalization` | 1 | ref | exact single lowering against a dense rediagonalization | 0.01 |
| `test_but_why_selection_scores.py::test_exact_pair_lowering_equals_dense_rediagonalization` | 1 | ref | the same for a pair | 0.01 |
| `test_but_why_selection_scores.py::test_coefficient_after_adding_matches_the_rediagonalized_vector` | 1 | ref | predicted coefficient against the rediagonalized vector | 0.0 |
| `test_but_why_selection_scores.py::test_growth_to_the_whole_space_reaches_the_fci_energy` | 1 | ref | growth to the whole space gives FCI | 0.0 |
| `test_but_why_spin_completion.py::test_the_number_of_completed_determinants_is_a_binomial_per_pattern` | 1 | ref | completion count is C(n_open, n_alpha) | 0.0 |
| `test_but_why_spin_completion.py::test_the_s_squared_helper_has_the_eigenvalues_s_times_s_plus_one_on_the_whole_space` | 1 | ref | S^2 eigenvalues are S(S+1) | 0.0 |
| `test_but_why_spin_completion.py::test_a_completed_space_is_closed_under_s_squared_and_an_incomplete_one_is_not` | 1 | ref | completion closes the space under S^2 | 0.0 |
| `test_but_why_spin_completion.py::test_the_lowest_state_of_h_in_a_completed_water_space_has_a_definite_spin` | 1 | ref | lowest state in a completed space has a definite spin | 0.0 |
| `test_but_why_spin_completion.py::test_error_at_fixed_dimension_interpolates_a_power_law_exactly_and_is_nan_outside` | 1 | ref | log-log interpolation exact on a power law | 0.0 |
