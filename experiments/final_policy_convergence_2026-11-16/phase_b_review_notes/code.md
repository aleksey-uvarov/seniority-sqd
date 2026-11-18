# Phase B adversarial review: program correctness of the sampling loop and the residual

Reviewer lens: code (sampling loop, residual, exact-PT scorer, round refusal, main.py seed build).
Range reviewed: e89e9d06..afa5079b (commits d1a008f8, 694970d3, f15a2c67, afa5079b). Read-only review, 2026-11-18.
Notes are appended as the review goes.

## Log

- Started: read the diff of utils_sample_reallocation_optimized.py, open_shell_sectors.py, sector_states_at_admission.py.
- Read: adaptive_sample (HEAD), residual_outside_bag, round_residual_outside_bag, make_en_scorer, _round_schedule,
  main.py seed build / validate_arguments / round_schedule_options / write_ucsf_states, psi0_referenced_angles.py,
  sqdlab/ucsf_states.py, the two new test files, PHASE_B_ACCEPTANCE_DESIGN.md, ledger sections 5-5.8.

## Candidate findings (to be confirmed by a check; status updated below)

- C1 (to reproduce): sector_residual_norms sums r_D^2 over EVERY generated determinant with a given open-shell mask, also
  determinants outside the CSF window (a core pair excited, or a pair placed above highest_mo_csf). The pool path summed
  only over the UCSF support (inside the window). With lowest_mo_csf > 0 or highest_mo_csf < n-1 the no-pool D_res is larger
  than the pool's and can admit sectors the pool run would not. Headline runs (10 orbitals, whole window) not affected.
- C2 (to check): sqdlab/ucsf_states.RunStates computes the CSF and UCSF cache keys from args.seniorities; main.py's no-pool
  path keys both entries by --initial_sectors (seniorities_built_here) and the rebuild fingerprint holds that seed-only
  UCSF key. So a no-pool run's states cannot be rebuilt by sqdlab (miss), or are read from an older pool entry.
- C3 (to check): file-name infix: `_sectors{initial}_step{step}` is appended only with --gradual_sector_growth; an admission
  run without that legacy flag has no initial sectors in its export names.

## Checks run

- C1 CONFIRMED (scratch e1_window.py, H6 STO-3G 1.3 A, CSF window orbitals 1-4, bag = the 6 closed-shell window
  determinants, psi_0 at tol 1e-12): sector {1,3}: sector_residual_norms = 5.623e-4 Ha^2, sum of r^2 over the sector's
  in-window determinants (the UCSF support the pool path read) = 4.769e-4 Ha^2 (ratio 1.18); sector {2,4}: 6.089e-4 vs
  5.153e-4 Ha^2 (1.18); sector {1,4}: 7e-33 vs 0. The extra part is r^2 on determinants with the core pair (orbital 0) excited
  or a pair in orbital 5. No filter in residual_outside_bag / sector_residual_norms / main.sector_tag (it tests the open
  shells only). Whole-window runs (10 orbitals) are not affected.
