# Plan 2026-12-03: seed angles only when a pair exists (A), and a seed given as a reference state (B, future)

**Status (2026-12-03):** A is implemented, uncommitted, and checks A1-A5 pass (ledger O-55; measurements in `experiments/seed_stage_checks_2026-12-03/README.md`). B is ledger O-56, not implemented.

Owner, 2026-12-03. There should be two pathways:
1. Adaptive sector discovery (sector admission), which contains nothing dense.
2. A fixed set of sectors, which may diagonalize in the CSF basis at the start.

The owner's decisions on 2026-12-03:
- **A is implemented now.** It covers the seed's angle reference, and the seed's donors come from the seed states only (D3).
- **B is a possible future extension**, recorded as a stretch-goal entry in the bug ledger and not implemented. "One CSF sector"
  means one spatial configuration (D2).
- **A full adversarial review follows A.** Handoff: `docs/handoff_2026-12-03_seed_angles_without_dense_reference_and_review_of_dense_diagonalizations.md`.

This plan covers implementation and checks only. Do not commit unless the owner asks. Ask before creating a branch or worktree.
The working tree holds uncommitted sqdlab, docs and studies changes from earlier sessions; leave them as they are.

## 0. Decisions

| # | Decision | Owner's choice (2026-12-03) |
|---|---|---|
| D1 | How B's reference is given: an explicit determinant string plus a file, or named rules `hf` / `antiferromagnetic` | Open; B is deferred. The recommendation is the explicit string, because "HF" depends on the orbital frame and the AF determinant needs to know which orbitals belong to which iron. |
| D2 | What "support over one CSF sector" allows | One spatial configuration: open shells and doubly occupied orbitals fixed, any spin coupling. |
| D3 | Where the seed's angles borrow donors from | From the seed states' own direct rows only. Under admission, no list of other sectors is built. |

## 1. Why (measured 2026-12-02 and 12-03)

**The seed's angles go through the fixed-reference path.** In pathway 1, `main.UCSFs_from_pair_amplitudes` calls
`per_csf_thetas.compute_per_csf_thetas` with `psi_ref` from `en_csf_reference_state` (main.py:1971). Two lists of every sector
sit behind that call:
1. **The dense reference.** At Ω_max, `build_seniority_reference_state` builds H densely over every CSF of that seniority and
   diagonalizes it (per_csf_thetas.py:474):
   - [2Fe-2S] (10e,10o): 1 pattern × 42 couplings.
   - (22e,16o): 8,008 × 42 = 336,336 CSFs, about 900 GB.
2. **The donor lists.** `build_donor_theta_table` (per_csf_thetas.py:828) generates the canonical CSF of every sector at the
   donor seniorities. For an Ω_max = 10 reference at (22e,16o) that is seniority 6 (8,008 sectors) and seniority 8 (12,870
   sectors), each coupled to psi_ref.

**Neither result is read when no seed state has a pair, and a seed at Ω_max never has one.** At Ω_max either no orbital is
doubly occupied (nelact ≤ nactorb) or none is empty (nelact > nactorb). Every stored [2Fe-2S] admission run under
`experiments/` logs `[THETA] direct=0 donor=0 pool=0 discarded=0 ref_sen=10 ref_ndets=252`.

**Where the seed does have pairs, the donors are unused.** The N2 studies use seed `"0"` with `theta_ref "0"`, one CSF and
nothing diagonalized. Every one of their seed rows is direct:
- 10o: `direct=25 donor=0`.
- 14o: `direct=45 donor=0`.

The donor lists are built and never read. Donors do matter in pathway 2: its fixed-sector runs log `donor=13,149` to `16,240`,
and that path is unchanged.

**Spin completion already fills a single-determinant seed.** `--enforce_spin_symmetry` requires `--enrich_between_rounds`.
With it, every sampled determinant brings in all determinants of its spatial configuration (`utilcsf.check_and_enrich_ucsf`).
B's single-determinant seeds rely on this.

## 2. A: under sector admission, no seed reference without a pair, and seed donors only

Scope: runs with `--sector_admission_scorer` and `--initial_sectors`, which covers every stored admission run. Pathway 2 is
unchanged.

### A.1 No reference without a seed pair

1. In main.py's admission branch, compute the seed pair selection *before* `en_csf_reference_state` (main.py:1969-1974):
   - `compute_pair_selection` does not depend on the reference for any order in `ORDERS_FROM_THE_SECTOR_ALONE`, which are the
     only orders admission accepts.
   - Hand the result to `UCSFs_from_pair_amplitudes(pair_selection=...)`, which already takes one.
2. If no seed CSF has a selected pair (every `list_list_ia` entry empty), build no psi_ref and call no angle code:
   - `UCSFs_from_pair_amplitudes` takes a new branch for en-csf with no pair anywhere: empty angle lists, then `make_Uvec_full`
     as today, so the states come out as the same arrays.
   - The theta summary has zero counts and says the reference was not built.

### A.2 Seed donors only (D3)

1. When seed states do have pairs, the donor tier borrows only from the direct rows of the seed states themselves. psi_ref's
   own rows count among them when psi_ref is a seed CSF, as N2's closed-shell reference is.
2. Under admission, `build_donor_theta_table` is not called.
3. This needs one change in `compute_per_csf_thetas`:
   - Today `donors_from_these_csfs` requires a `reference_residual` and `psi_ref=None` (the guard at per_csf_thetas.py:1097,
     written for ψ₀).
   - Allow it with a CSF psi_ref and no residual: c1/c2 from `Helm_between_CSFs` as now, then the donor table from these
     CSFs' direct rows.
   - Keep psi_ref's own-row entries exactly as `_seed_donor_table_with_psi_ref` (per_csf_thetas.py:914) gives them.
   - Defaults keep every other caller unchanged.
4. Only main.py's admission branch asks for it. Pathway 2 keeps its donor lists.

### A.3 Records and cache

- **The `[THETA]` line:**
  - Without a seed pair, `ref=not_built_no_seed_pair` replaces ref_sen and E_ref.
  - With pairs, it adds `donors=seed_states`.
- **The UCSF cache key is unchanged**, so stored entries still hit and print their stored summary. Before relying on that:
  - Scan every stored admission UCSF cache entry's theta summary. Expected: every seed has donor = 0, in which case the two
    donor rules give the same angles for every stored key.
  - Add a guard: an admission run that reads a cached entry whose summary shows donor > 0 refuses, naming the entry. Such an
    entry was made under the old rule.

### Checks

Record the test-suite baseline before any change.

- **A1. [2Fe-2S] (10e,10o).** Grid headline cell, replicate 1, from an empty cache:
  - The seed UCSF is byte-identical to the stored cache entry.
  - Sampled-determinant files, round summary and final energies are byte-identical.
  - Only the `[THETA]` line differs.
- **A2. N2 (10e,10o) and N2 (10e,14o) window 0-13** (the seed has pairs; all rows direct):
  - The seed UCSF is byte-identical to the stored entry at every geometry of both.
  - One full 10o cell is byte-identical end to end.
- **A3. (22e,16o) CASSCF carve** with `initial_sectors "10"` and `theta_ref "10"`:
  - Run through the UCSF stage with a scratch script that calls main.py's functions.
  - Report wall time and peak memory, and stop before round 1, which needs about 24 GB.
- **A4. Unit tests:**
  - On H6 with an Ω_max seed (no pair): `build_seniority_reference_state`, `build_donor_theta_table` and the angle code are
    monkeypatched to raise, and the seed build passes.
  - On a seed with pairs: `build_donor_theta_table` raises and the build passes, with angles equal to the old path's wherever
    the old path's rows were all direct.
  - The cache guard refuses an entry with donor > 0.
- **A5.** The full test suite passes, against the recorded baseline.

## 3. B: a seed given as a reference state (FUTURE EXTENSION, not implemented; owner 2026-12-03)

Kept as the design to start from. It is recorded as a stretch-goal entry in the bug ledger.

**Options.** Two ways to give the reference (D1 open; the recommendation is (a)):
- **`--seed_reference_determinant STRING`**: one character per spatial orbital, `2`, `a`, `b` or `0`. Examples:
  - N2 (10e,10o) HF: `2222200000`.
  - [2Fe-2S] (10e,10o) AF: `aaaaabbbbb`, if orbitals 0-4 are one iron's 3d.
- **`--seed_reference_state_file PATH`**: an `.npz` with `occupations` (n × 2·norb, interleaved) and `coefficients`. Signs must
  be in the interleaved (Helm) convention, not PyCI's.

**Rules:**
- **Required with B:** `--sector_admission_scorer`.
- **Refused with B:** `--initial_sectors` and `--theta_ref_*`.
- **The reference itself:**
  - Its electron count equals NELEC, and M_S = 0.
  - It is normalized, with no duplicate determinants.
  - It has one spatial configuration (D2).
  - Core orbitals are doubly occupied and orbitals above the window are empty.
  - Its seniority is one of the run's seniorities.

**Build:**
1. **Sector.** The seed sector is the reference's open-shell pattern, with its uid, rank and stream from `open_shell_sectors`.
2. **Seed CSF.** The reference itself is the "CSF" handed to `compute_pair_selection`, so U(θ) acts on it.
3. **Pairs.** If an applicable pair exists, the angles use psi_ref := the reference, E_ref = ⟨ref|H|ref⟩, own-row θ = cap(c2)
   and seed donors only. Otherwise the seed state is the reference.
4. **Round 1** samples it with b shots, and spin completion fills the configuration.
5. **Seed check.** The check at main.py:2086 and sqdlab's `states_ndets_match` accept a seed whose support is smaller than its
   sector.

**Records:**
- A cache key field `seed_reference`.
- A file token `_seeddet<string>` or `_seedstate<fingerprint>`; check R-54.
- A `[SEED]` stderr line.
- Driver and sqdlab knobs, and `ucsf_states.RunStates` support.

**Checks when it is taken up:**
- N2 10o `2222200000` reproduces the stored `initial_sectors "0"` cells byte for byte.
- [2Fe-2S] 10o `aaaaabbbbb` reproduces the stored `initial_sectors "10"` energies, bags and admitted sectors; round 1's sampled
  counts differ.
- (22e,16o) round 1 starts from 252 determinants instead of about 2.0M. The roughly 98 GB operator at chemical accuracy
  remains.

## 4. Docs and ledger (with A)

- **New ledger entry O-55:** pathway 1's seed angles built two lists of every sector (the dense Ω_max reference and the donor
  lists). Include the measurements of §1. Status: FIXED by A, with its checks.
- **New ledger entry O-56 (OPEN, engineering, stretch goal):** B as in §3, with D2 decided and D1 open.
- **Ledger §4:** the note "theta_ref_seniority silently defaults to Ω_max" points to O-55.
- **`build_seniority_reference_state` docstring** (per_csf_thetas.py:404): "exactly one ACTIVE occupation pattern" holds only
  for nelact = nactorb; 10e in 14o has 1,001 patterns. The no-pair conclusion holds for every nelact anyway, because at Ω_max
  there is no doubly occupied or no empty orbital.
- **docs/20 §3.3 and §3.8:** under admission the seed's reference is built only when a seed state has a pair, and the seed's
  donors are the seed states' own rows.
- **CLI help** of `--theta_ref_seniority`: say the same.

## 5. Not in this plan

- Changing any default.
- Removing `--initial_sectors` or `--theta_ref_*`: stored runs use them.
- B (§3).
- Admission in round 1: the owner kept seed-first on 2026-11-23.
- A matrix-free solver for (22e,16o).
- Pathway 2's donor lists and Ω_max reference: the owner allows a CSF-basis diagonalization at the start there.
