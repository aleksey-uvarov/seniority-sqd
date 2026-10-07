# en-csf angles: donor coverage, and how good the reference psi_ref is (2026-09-19..23)

**Status: closed.** The fixes are on `main`: `09266bee` (psi_ref drawn from the sampled CSF space; `discarded` split
out of `pool`; psi_ref's own angles seeded into the donor table; 15-field pair-selection rows) and `d599f783` (cap).
Notes and notebooks on tag `investigations-2026-09-30`:
`docs/old_investigations/en_csf_theta_selfref_investigation_handoff.md`,
`notebooks/on_picking_a_good_reference_state{,_v2}.ipynb`.

## Question
Why did en-csf leave so many (CSF, i, a) rows with a zero angle, and is the reference state psi_ref behind the
per-CSF angles a good one?

## Findings
- **Donor coverage.** psi_ref's own directly resolved angles never reached the donor pool, so CSFs that could only
  borrow them got zero: 3055 -> 285 `discarded` rows after seeding them (bug ledger R-7). The first seeding passed
  raw c2 through and produced donor angles up to ~2.08 rad on N2 2.50 A, breaking the (-pi/2, pi/2) assumption of
  the donor average (R-8); the seeded values are clipped to +-pi/4. An `arctan` compression worked numerically but was
  rejected for consistency with the existing hard cap.
- **Exported rows** gained `c1_reason`/`c2_reason` (why a coefficient is zero) and readable occupation strings
  `occ_csf`/`occ_csf_ia` in place of the run-local `csf_index`.
- **The reference is the problem at 2.50 A.** |<psi_ref|FCI>| for the lowest-diagonal-energy CSF heuristic:
  0.9677 (1.10 A), 0.8921 (1.50 A), 0.0017 (2.50 A). That psi_ref (`2202220000`) was found in a larger CSF space than
  the one sampled; drawing it from the sampled space instead (R-5) gives the HF determinant for a canonical-HF frame.
  Selecting by <H> rather than overlap fails: the lowest-<H> CSF of a sector often has zero ground-state weight.

## Decision
Keep the coverage fixes and the sampled-space psi_ref (`09266bee`). Better reference rules (overlap with low-bond-
dimension DMRG, per-CSF self-reference, self-consistent reference) were listed, not built
(`docs/unsolved/pt_angles_reference_choice.md`, `docs/31_RESULTS__NEGATIVE_RESULTS.md` B4). Follow-up: the 2026-09-24 page.

## Reproduce
    git checkout investigations-2026-09-30
    # notebooks/on_picking_a_good_reference_state.ipynb: exact FCI vectors for the three N2 geometries and the
    # overlap utilities that reproduce the three numbers above
