# Sample repetition, zero coefficients and final-state overlaps (2026-10-28)

Owner's hypothesis: adaptive shot allocation and adaptive sector admission both repeat fewer draws and bring in more useful determinants
than UCJ-SQD. Scope (owner): the spin-targeted headline and its latest controls of the three end-to-end studies, every final solve at
eigensolver tolerance 1e-8 (checked on every run), separated by shot budget; plus the mutual overlaps of all final states.

Arms ([benchmark] of each study): headline = D_res > 1e-6 Ha^2 sector admission, exact PT allocation (no amplitude access), psi_0
angles, R = 3 (and R = 5 at N2 (10e,14o)); fixed sectors = every state from round 1, exact PT, fixed-reference angles; uniform baseline =
shots uniform over every state, no rounds, spin-targeted final solve; UCJ-SQD = the benchmark curve (L = 3, split spins on, 5 replicates;
not spin-targeted, frame reopt at Fe2S2); HCI = the [benchmark.hci] grid (not spin-targeted).

The uniform baseline and fixed sectors share one UCSF family (same cache entry, checked state by state; S = 466 at N2 (10e,10o), 512 at
Fe2S2, 1,432/1,544/1,620 at N2 (10e,14o)). The uniform baseline gives every state floor(N / S) shots in one batch; fixed sectors spends
ceil(N / 3) the same way in round 1, then N / 3 per round by the exact-PT score of the previous psi_0, with spin completion between rounds.

Definitions are in the docstrings of the two analysis scripts. In short: f_repeat = 1 - U / N_valid (U the determinants drawn at least
once, N_valid the draws: N, or S * floor(N / S) for the uniform baseline); growth = final dimension - U; its use = E_0(the U drawn
determinants alone) - E_0(final); zero coefficient = |c| < 1e-8 in the final subspace ground state before any orbital rotation (no
coefficient anywhere is exactly 0.0); overlaps |<psi_i|psi_j>| in the QSENSE frame, shown as 1 - |<psi_i|psi_j>|^2; preparation ensembles
rho = sum_j w_j |phi_j><phi_j| with F_prep = <Psi_FCI|rho|Psi_FCI>, F_dist, E_rho = Tr(rho H).

## Results

Per-budget tables and the ensemble tables: `tables.md`. Heatmaps: `figures/<system>_<geometry>_final_state_overlaps.{png,pdf}` (one panel per
budget).

- **Repetition.** At the top budget f_repeat is 0.9998-1.0000 for UCJ-SQD and 0.9944-0.9994 for QSENSE; at the lowest budget 0.98-0.997
  against 0.30-0.95. Within QSENSE the order goes against the hypothesis: uniform baseline < fixed sectors < headline. Sector admission
  repeats most because round 1 funds the initial sectors' state alone with N/R shots (250-550 determinants, 13,000-87,000 draws each);
  exact PT repeats slightly more than uniform allocation.
- **Growth and its use.** UCJ-SQD's alpha x beta product adds 2.6-45x its drawn determinants and lowers E_0 by 0.8-88 mHa (Fe2S2 17-77 mHa,
  a state of the wrong spin). QSENSE spin completion adds 0.03-5x U and lowers E_0 by 0.01-2 mHa at the top budget, up to 39 mHa at the
  lowest. One run is negative (N2 (10e,14o) 2.50 A, uniform, 1e5, replicate 1: -2.4 mHa): the drawn set alone is not spin-complete, its
  lowest root is not a singlet, the final solve is spin-targeted. Adaptive runs without a round export have no raw set.
- **Preparation ensembles.** Uniform over the fixed family: F_prep 0.0001-0.002, F_dist 0.005-0.017, E_rho 1.5-4.6 Ha above E_FCI (hundreds
  of high-energy states, the few good ones at weight 1/S). Shot fractions of the fixed-sector runs: N2 F_prep up to 0.57 (0.005-0.02 at
  2.50 A), E_rho 1.1-2.5 Ha above; Fe2S2 F_prep 0.0008, below uniform: once round 1 has drawn the dominant state (F 0.90) its unseen
  determinants are gone and exact PT funds it no further. Headline: F_prep about R^-1 x F of its round-1 state (Fe2S2 0.31 = 0.90 / 3), E_rho
  0.5-2.2 Ha above. F_prep falls with the budget (more states funded). The UCJ circuit state is the best preparation by these measures at N2
  (F 0.97/0.90/0.17 at 14o, E_rho 48-459 mHa above) yet the worst SQD: preparation fidelity and energy do not predict SQD accuracy.
- **Zero coefficients.** UCJ-SQD's product space is 43-72 % zero at N2 (symmetry-forbidden alpha x beta pairs: FCI weight on them, median
  5e-26). At N2 (10e,10o), which has no CSF-span screen, the uniform baseline and fixed sectors are 72-76 % zero and the headline 0.0-0.4 %:
  admission never funds the states D_res scores zero, so at 1e7 all three QSENSE arms hold about the same number of nonzero determinants
  (7-9k) and the headline needs a 4x smaller subspace for it. At N2 (10e,14o) the CSF-span screen (1e-12, every arm) has already removed
  those states, and every QSENSE arm is 0.2-5 % zero. Fe2S2 (localized orbitals, no symmetry): every QSENSE arm and UCJ-SQD 0-0.2 %. HCI
  0-1 % at the sizes nearest the headline (up to 10 % elsewhere in the Fe2S2 HF-seeded grid, a spin-mixed state).
- **Overlaps** (top budget, medians). The QSENSE arms converge on the same state: replicates agree to 5e-6-7e-4 and arms to 9e-6-3e-3
  (1 - |<.|.>|^2); their
  distance from FCI is each state's own infidelity. N2 UCJ-SQD replicates agree with each other (1e-5-1e-3) but sit ~1e-2 from FCI and
  every QSENSE state (0.46 at N2 (10e,10o) 2.50 A: another spin state). Fe2S2 UCJ-SQD states are orthogonal to FCI and to each other
  (lowest roots of high spin); the HF-seeded HCI states are 0.57 from FCI (spin-mixed), the AF-seeded HCI at 15k determinants 6.6e-3,
  QSENSE 1.2e-3-2.3e-3.

## Checks

QSENSE distinct-drawn counts from round_history equal the round export (first_drawn_round > 0) in all 104 selected runs with one (all
371 exports on disk). Every re-diagonalized QSENSE final state reproduces its record's pre-rotation energy exactly (max |dE| = 0.0 Ha); every
rebuilt UCJ-SQD state its recorded drawn and subspace dimensions, every HCI state its csv/hci.csv dimension and energy (1e-8 Ha); every
state's energy through the FCIDUMP's Hamiltonian matches its solve (max 2e-13 Ha). The Fe2S2 reopt -> CASSCF orbital rotation (RHF bundle)
maps the two frames' FCI ground states onto each other to 4e-13.

## Limits

States are before the final orbital rotation (headline energies elsewhere are after it). N2 (10e,14o) fixed sectors: one replicate, no 1e8.
UCJ-SQD and HCI are not spin-targeted, as the benchmark defines them. Fe2S2 UCJ-SQD zero counts are in its own frame (reopt).

## Files

Current outputs: `repetition_by_run.csv`, `repetition_by_round.csv`, `final_state_coefficients.csv` (= `_baselines` + `_qsense`),
`overlaps.csv`, `processing_gain.csv` and `preparation_ensembles.csv` (`analyze_preparation_ensembles_and_processing_gain.py`,
`run_ensembles_and_processing.log`), `states_not_analysed_{baselines,qsense}.csv` (both empty), `tables.md`, `figures/`, `provenance.json` (one entry per part run),
`rediagonalization_records.jsonl`, `run_baselines.log`, `run_qsense.log`. States: `rediagonalized_final_states/` (main.py --read_only,
rotation off; it also holds 67 re-solves of N2 (10e,10o) settings outside this scope from a first, all-settings pass that was stopped),
`rebuilt_states/` (UCJ-SQD, HCI). From that first pass: `run.log`, `states_not_analysed.csv` (empty). Per-state counts cached in `cache/`.

Tracked: this README, `tables.md` and the four scripts. Everything else (CSVs, logs, figures, states, caches) is git-ignored and on disk
in this folder only. Run 2026-10-28 on 66fec44c with the sqdlab state code then uncommitted, committed as 3d218984 (`provenance.json`
lists the dirty files).

Rerun: `.venv/bin/python analyze_sample_repetition_and_zero_coefficients.py --part all` (cached parts are read back), then
`analyze_preparation_ensembles_and_processing_gain.py`, `summarize_sample_repetition_and_zero_coefficients.py` and `plot_overlap_heatmaps.py`.
