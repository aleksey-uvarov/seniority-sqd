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

# Self-reference angle rules (2026-09-29; uncommitted) -- reproduce from the repo root, .venv active

Code: `per_csf_thetas.selfref_theta / resolve_selfref_e0_estimate`, `main.py --theta_selfref_rule {raw,cap,mp2,e0}
--theta_selfref_e0 {hf_mp2,fci,value:<x>} --theta_selfref_rule_seed_only_old`, `csf_ucsf_cache.ucsf_cache_key`.
Flag-off check (baseline built BEFORE the edit, then again after; UCSF key a95fa533, coeffs/dets/manifest/samples byte-identical):

    python main.py <n2_2_50 FCIDUMP, saddle> 0 9 0 9 --mp2_ampld_thrsh 0.0 --shots 10000 --max_seniority 6 --nparal 4 \
      --orbene_source diag_h1 --pair_amplitude_source en-csf --theta_ref_seniority 0 --cache_dir <dir> --seed 1 \
      --sample_only --sample_output <dir>/s.txt
    python -m pytest -q test_suite/test_per_csf_thetas.py test_suite/test_csf_ucsf_cache.py      # 47 tests

Step 2, angle level (no sampling):

    python experiments/N2_sweep/n2_pair_amplitude_investigation/generate_angle_conditions.py --orbitals saddle \
      --geometries n2_1_10 n2_1_50 n2_2_50 --conditions en_csf_selfrow_rule_raw en_csf_selfrow_rule_raw_seedcap \
      en_csf_selfrow_rule_mp2 en_csf_selfrow_rule_mp2_seedcap en_csf_selfrow_rule_e0_hf_mp2 en_csf_selfrow_rule_e0_fci \
      en_csf_selfrow_rule_e0_fci_plus_0p1 en_csf_selfrow_rule_e0_fci_plus_0p3
    python .../generate_angle_conditions.py --orbitals stable --geometries n2_2_50 --conditions en_csf oracle_raw <same 8>
    python .../selfref_rule_angle_checks.py                       # -> selfref_rules/{angle_checks.md,angle_checks_summary.csv,hf_rows_*.csv}
    python .../compare_angle_conditions.py --selfref --orbitals saddle stable --geometries n2_1_10 n2_1_50 n2_2_50
    python .../compare_angle_conditions.py --oracle               # re-run after an accidental clobber; identical to HEAD

Step 3, SQD (driver arms: A = raw direct + capped seeding [old arm A], Ab = raw everywhere, G1 = mp2, G1i = mp2 direct
rows only, G2 = e0 hf_mp2, G2d = e0 E_FCI; G1/G2 use --orbene_source auto):

    python study_amplitudes/oracle_fci_experiment.py warm --frame saddle --arms A,C,F,Ab,G1,G1i,G2,G2d
    python study_amplitudes/oracle_fci_experiment.py warm --frame stable --arms A,C,F,Ab,G1,G1i,G2,G2d
    python study_amplitudes/validate_selfref_reproduction.py --frame saddle   # old A/F vs new-code A/F UCSFs
    python study_amplitudes/validate_selfref_reproduction.py --frame stable
    # sampling / post-processing (per frame; A, C, F cells that already existed are skipped, not re-run)
    python study_amplitudes/oracle_fci_experiment.py sample   --frame saddle --arms A,C,F,Ab,G1,G1i,G2,G2d --jobs 10   # 360 new cells
    python study_amplitudes/oracle_fci_experiment.py analyze  --frame saddle --arms A,C,F,Ab,G1,G1i,G2,G2d --jobs 10   # -> results.jsonl (620 rows)
    python study_amplitudes/oracle_fci_experiment.py ceilings --frame saddle --arms A,C,F,Ab,G1,G1i,G2,G2d            # -> ceilings.json (merged; lowest state AND lowest singlet)
    python study_amplitudes/oracle_fci_experiment.py sample   --frame stable --arms A,C,F,Ab,G1,G1i,G2,G2d --jobs 8   # 100 new cells
    python study_amplitudes/oracle_fci_experiment.py analyze  --frame stable --arms A,C,F,Ab,G1,G1i,G2,G2d --jobs 10  # -> stable_HF/results.jsonl (220 rows)
    python study_amplitudes/oracle_fci_experiment.py ceilings --frame stable --arms A,C,F,Ab,G1,G1i,G2,G2d
    python study_amplitudes/oracle_fci_experiment.py report --frame saddle ; ... report --frame stable                    # results_table.md
    python study_amplitudes/selfref_rule_decision.py                                                                       # -> selfref_decision.md
    python experiments/N2_sweep/n2_pair_amplitude_investigation/oracle_sqd_energy_plots.py                                 # + selfref_rule_sqd_energy_error_vs_{shots,dim}
Validation: study_amplitudes/validate_selfref_reproduction.py -> old arm A / F UCSFs identical to the new-code A / F (both frames, max|dcoef| = 0).
Arm A = --theta_selfref_rule raw --theta_selfref_rule_seed_only_old (the pre-cap code); F's stored samples used --theta_ref_hf (== rule cap).

# MP2 (M) and uniform-angle (U) arms, paired seeding, uniform + adaptive allocation (2026-09-29; uncommitted)
Stored sweeps NOT reused: HF_orbitals_sample-only (MP2) and HF_orbitals_uniform_angles_ablation_sample-only hold UCSF cache v1
(random pair order; the uniform-angle entry differs from the current v2 one in 360/466 UCSFs, max |dc| 0.61), the en-csf sweeps
predate the self-reference cap, and all used random per-replicate seeds instead of 11..55.
Arms: M = `--pair_amplitude_source mp2 --mp2_ampld_thrsh 0.0 --orbene_source sidecar --max_seniority 6`
(flags of HF_orbitals_sample-only); U = `--pair_amplitude_source uniform --orbene_source diag_h1 ...` (flags of the uniform-angles
ablation); adaptive = `--adaptive_sampling --adaptive_sampling_scorer en --no_explicit_access_to_qsense_amplitudes
--adaptive_n_rounds 9 --exploration 0.0 --adaptation 1.0 --export_round_history`, no --enrich_between_rounds.
Pairing: `main.py --per_state_seeding` (state i, round r draws from default_rng([seed, r, i]); default off = shared stream),
`oracle_fci_experiment.py --paired` puts runs in paired_uniform/ and paired_adaptive_en_noamp_9rounds/.

    python study_amplitudes/oracle_fci_experiment.py warm --frame saddle --arms M,U,D,F,A,C            # UCSF caches (M, U ~11 min each at 2.50 A)
    python study_amplitudes/oracle_fci_experiment.py sample  --frame saddle --paired --alloc uniform --arms A,F,C,D,M,U --jobs 14   # 360 cells
    python study_amplitudes/oracle_fci_experiment.py analyze --frame saddle --paired --alloc uniform --arms A,F,C,D,M,U --jobs 14
    # timing cells (seed 11, 2.50 A): 24 cells, 30 min wall on 14 cores
    python study_amplitudes/oracle_fci_experiment.py sample  --frame saddle --paired --alloc adaptive --geoms n2_2_50 --arms F,M,C,U,D,A --seeds 11 --jobs 14
    # agreed cut: 2.50 A all shots, 1.10/1.50 A without 1e7, arms F,M,C,U,D (250 cells)
    python study_amplitudes/oracle_fci_experiment.py sample  --frame saddle --paired --alloc adaptive --arms F,M,C,U,D --no_1e7_geoms n2_1_10,n2_1_50 --jobs 14
    python study_amplitudes/oracle_fci_experiment.py analyze --frame saddle --paired --alloc adaptive --arms F,M,C,U,D --no_1e7_geoms n2_1_10,n2_1_50 --jobs 14
    python study_amplitudes/allocation_comparison_report.py                                             # -> allocation_comparison.md
Measured adaptive cell time (14 concurrent, 1 thread each): ~200 s at 1e4, ~560 s at 1e5, ~880 s at 1e6, ~890 s at 1e7.
