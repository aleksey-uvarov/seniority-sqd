# Oracle-FCI angles experiment -- reproduce (run from the repo root, .venv active)

    python study_amplitudes/oracle_fci_validation.py n2_1_10 n2_2_50      # step 3 (a-d), ~4 min
    python -m pytest -q test_suite/test_oracle_fci_angles.py               # unit tests
    python study_amplitudes/oracle_fci_experiment.py warm                  # build UCSF caches (all arms)
    python study_amplitudes/oracle_fci_experiment.py sample --jobs 12      # stage 1: 260 cells, main.py --sample_only
    python study_amplitudes/oracle_fci_experiment.py analyze --jobs 12     # stage 2 -> results.jsonl
    python study_amplitudes/oracle_fci_experiment.py ceilings              # step 4a -> ceilings.json
    python study_amplitudes/oracle_fci_experiment.py report                # results_table.md + png

One stage-1 cell (arm B, 2.50 A, 1e6 shots, seed 11):
    python main.py hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes/n2_2_50_ccpvdz_10o10e_FCIDUMP \
      0 9 0 9 --mp2_ampld_thrsh 0.0 --shots 1000000 --max_seniority 6 --nparal 1 --orbene_source diag_h1 \
      --pair_amplitude_source en-csf --oracle_fci_angles raw --cache_dir experiments/N2_sweep/oracle_fci_angles/ucsf_cache \
      --seed 11 --sample_only --sample_output <file>
Arms: A --theta_ref_seniority 0 | B --oracle_fci_angles raw | C cap | D zero | E joint | F --theta_ref_hf | A0 = A on old v1 cache entry.
