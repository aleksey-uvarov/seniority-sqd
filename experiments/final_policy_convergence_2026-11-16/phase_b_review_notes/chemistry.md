# Phase B adversarial review, chemistry lens (reviewer notes, written as I go)

Reviewer: one of three independent reviewers. Scope: commits d1a008f8, 694970d3, f15a2c67, afa5079b (HEAD afa5079b, branch main).
Read-only on the repository except this file. Helper scripts live in the session scratchpad, not in the repository.
Status words: CONFIRMED (reproduced or code path unambiguous), PLAUSIBLE (needs a check I could not run), OK (claim checked, correct).

## Log

- 2026-11-18: read the diff of utils_sample_reallocation_optimized.py, open_shell_sectors.py, sector_states_at_admission.py,
  the ledger sections P1, 5.6-5.8 and PHASE_B_ACCEPTANCE_DESIGN.md. Leads to check, not yet findings:
  1. no-pool admission groups r_D^2 by open-shell mask alone; with a CSF window smaller than the FCIDUMP's orbital space a
     determinant outside the window (core pair excited, or a pair in a virtual above the window) carries the same mask as an
     in-window sector.
  2. make_en_scorer mixes two Hamiltonian sources: numerator from the PyCI FCIDUMP, denominator h_DD from args.obt/tbt.
  3. cache key of round_residual_outside_bag is (len(bag), E0).
  4. prior weight of a sector admitted later = mean of the seed states' weights.
  5. sector_determinant_count in the uid versus the determinants the built state lists.

## Checked claims (as verified)

- OK (reproduced, H4 square, H6 chain, H6 random cluster, H6 ring with and without symmetry-adapted MOs; script
  scratchpad `chem/check_residual.py`, `chem/check_small_bags.py`): `residual_outside_bag` equals the off-diagonal block of
  the full-space PyCI operator applied to psi_0 (max difference 7e-17 Ha), in the interleaved convention it equals the
  explicit sum of `Helm_between_SDs(D, I) * phase(I) * c_I` (max difference 3e-17 Ha, 0 sign flips in 40 sampled
  determinants per case while about half of all determinants carry phase -1). Lowest root and lowest singlet (H + lambda S^2,
  spin-closed bag) both checked. So r is Q H psi_0, signed sum, right phase.
- OK (same scripts): `pyci.add_hci(eps=0.0)` misses no determinant with nonzero r. Bags of 1, 2, 5, 25-130 determinants; in
  every case every determinant not generated has full-space r = 0.0 exactly (up to 371 of 399 not generated). A third of
  psi_0 set to exactly 0: the one determinant then not generated has r = 0. Determinants whose contributions cancel are
  generated and listed with |r| ~ 1e-15 Ha (8 of 67 for the H6 chain HF determinant): they add ~1e-30 Ha^2 to a sector.
- OK: `sector_residual_norms` equals the per-mask sum of r_D^2 over ALL determinants of the mask outside the bag computed from
  the full space (max difference 4e-17 Ha^2), no mask invented.
- OK (code read): the core energy cannot enter r (D outside the bag, off-diagonal block only); E_0 returned by both solvers
  includes ecore (`ground_state`: op.solve adds it; `_singlet_ground_state`: vec.H.vec + ecore), h_DD from Helm_between_SDs
  includes Enuc: the exact PT denominator is consistent. obt/tbt and the PyCI Hamiltonian are read from the same FCIDUMP
  (main.py `load_molecular_data(args.input)` and `fcidump_path=args.input`), so numerator and denominator are one Hamiltonian.
- OK (code read): wisdom in main.py is uniform (`shots // len(tagged_states)`), so "a sector admitted later gets the seed states'
  mean prior weight" gives the same normalised prior as the pool run.
