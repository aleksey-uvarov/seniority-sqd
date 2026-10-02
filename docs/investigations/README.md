# Investigations

Closed investigations, one page each: the question, what was run, the headline numbers (copied from the stored
reports, not recomputed), the decision, and how to reproduce. Their code, notes and figures are not on `main`; they
live on the branch `archive/investigations-2026-09-30` (tag `investigations-2026-09-30`):

    git fetch origin archive/investigations-2026-09-30 --tags
    git worktree add ../seniority-sqd-archive investigations-2026-09-30

Raw run output (sweep JSONL/CSV, sampled determinants, UCSF caches) is in neither branch. Each page lists the files its
numbers come from with their sha256, so a copy found later can be checked.

A script graduates to `main` only when a number or figure in the paper depends on it, and then as a
`studies/*.toml` recipe plus tests, not as a loose script.

| page | question | outcome |
|---|---|---|
| [2026-09-15_adaptive_scorer_gauge_and_approximate_scorers](2026-09-15_adaptive_scorer_gauge_and_approximate_scorers.md) | why the oracle-free adaptive scorers lose to uniform sampling | phase-convention bug found and fixed; `loo`/`block` still lose |
| [2026-09-23_en_csf_reference_state_and_donor_coverage](2026-09-23_en_csf_reference_state_and_donor_coverage.md) | why en-csf angles had so many zeros; how good is `psi_ref` | coverage bugs fixed; the reference itself is the problem at 2.50 A |
| [2026-09-24_n2_stretched_wrong_spin_and_mp2](2026-09-24_n2_stretched_wrong_spin_and_mp2.md) | why every 2.50 A en-csf energy is the wrong spin; why MP2 worked | over-rotation of psi_ref's own pairs; MP2 worked by luck of the orbitals |
| [2026-09-29_oracle_fci_angles_saddle_vs_stable_frames](2026-09-29_oracle_fci_angles_saddle_vs_stable_frames.md) | do exact-FCI angles beat perturbative ones | not at 1.10 A; at 2.50 A the self-row cap, not the oracle, is what matters |
| [2026-09-29_psi_ref_self_row_rule_study](2026-09-29_psi_ref_self_row_rule_study.md) | is there a better rule than the pi/4 cap for psi_ref's own angles | no; the cap stays (pre-registered rule) |
| [2026-09-30_paired_allocation_mp2_vs_en_csf_vs_uniform](2026-09-30_paired_allocation_mp2_vs_en_csf_vs_uniform.md) | en-csf (cap) vs MP2 vs uniform angles, seed-paired | en-csf wins most cells; MP2 wins at 2.50 A from 1e6 shots |
| [2026-09-27_n2_en_bandit_goodturing_and_qsense_amp_ablations](2026-09-27_n2_en_bandit_goodturing_and_qsense_amp_ablations.md) | Good-Turing scorer, amplitude access (N2 sweeps) | superseded by the 2026-09-30 re-runs |
| [2026-10-01_fseventsd_memory_and_sweep_pressure](2026-10-01_fseventsd_memory_and_sweep_pressure.md) | why the machine ran out of memory during the 2026-10-01 re-runs; what is `fseventsd` | open: a 35 GB `fseventsd` heap (not caused by the sweep) plus the sweep's workers; cause of the growth unknown |
| [2026-10-01_ucj_ansatz_preparation_input_vs_hf](2026-10-01_ucj_ansatz_preparation_input_vs_hf.md) | how the UCJ-SQD ansatz is prepared (CCSD reference `input` against `hf`, and the unexplained historical Fe2S2 data) | open: pinned for its own investigation; the Fe2S2 UCJ baseline is a placeholder |
