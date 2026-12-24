# QSENSE-SQD research toolbox

Research code for sample-based quantum diagonalization (SQD, also called quantum-selected CI, QSCI) with the **QSENSE** sampler, called **SQuAD** in the reports.
Standard SQD prepares one Unitary Cluster Jastrow (UCJ) state, samples determinants from it and diagonalizes the Hamiltonian in the span of the sampled determinants.
QSENSE replaces that state with a family of states whose determinant sets do not overlap: for each pattern of singly occupied orbitals (a *sector*) one singlet configuration state function (CSF), dressed with pair-excitation rotations (a *UCSF*).
The rotation angles come from per-CSF Epstein-Nesbet (EN) perturbation theory and are capped at pi/4 by default.
Samples are drawn classically from the exact amplitudes of these states.

The run decides its own rounds.
Each round diagonalizes the sampled determinants and scores every state against that ground state.
The highest-scored state gets b shots and the others a share in proportion to their scores.
A state joins the sampled set when the norm of the residual of the current ground state on its determinants exceeds a threshold epsilon_2 (Hartree).
The rounds end after the first round that lowers the energy by less than epsilon_1.
Optional steps: spin completion, singlet targeting of every solve, and an orbital rotation inside the sampled determinants.

> Status: active research code. Interfaces and file layouts can change. Not packaged for outside use.

## Where to start

| You want | Open |
|---|---|
| Rules for agents working here | [AGENTS.md](AGENTS.md) (imported by `CLAUDE.md`) |
| Which document answers what | [docs/README.md](docs/README.md) |
| How the code is built, file by file | [docs/20_CODE__ARCHITECTURE.md](docs/20_CODE__ARCHITECTURE.md) |
| A suspected bug, or a known limitation | [docs/21_CODE__BUG_LEDGER.md](docs/21_CODE__BUG_LEDGER.md) (check before debugging) |
| Whether an idea was already tried | [docs/31_RESULTS__NEGATIVE_RESULTS.md](docs/31_RESULTS__NEGATIVE_RESULTS.md) (check before repeating an experiment) |
| One entry per past investigation, with where its data is | [docs/investigations/README.md](docs/investigations/README.md) |
| Open questions, ranked | [docs/unsolved/README.md](docs/unsolved/README.md); closed ones with the reason: [docs/solved/README.md](docs/solved/README.md) |
| The published reports (figures, tables, CSVs) | `results/`, below |

Agent and human readers use the same files.
The three numbered files in `docs/` are written for an agent that must change code or plan an experiment: read the architecture section for the module you touch, search the ledger and the negative results for the name of the flag or approach, then edit.

## Layout

| Folder or file | Holds |
|---|---|
| `main.py` | The QSENSE pipeline: Hamiltonian in, rounds of sampling and diagonalization, energy out |
| `standard_sqd.py`, `random_cr_sqd.py` | Baselines: UCJ-SQD, and random bitstrings with configuration recovery |
| `utilcsf.py`, `per_csf_thetas.py`, `psi0_referenced_angles.py`, `sector_states_at_admission.py`, `select_ia_pairs_parallel.py`, `csf_ucsf_cache.py`, ... | CSFs, UCSFs, angles, pair selection, cache (see the architecture file) |
| `sqdlab/` | Declared studies: sweep driver, report (figures, tables, CSVs), statistics |
| `studies/` | One TOML file per study: the systems, experiments and analyses it declares |
| `results/` | Public reports, one folder per system (below) |
| `hamiltonians/` | FCIDUMP Hamiltonians (N2, [2Fe-2S], H2O, H2), CCSD amplitudes, and the scripts that made them |
| `experiments/` | Scripts, notes and run output of single investigations. Most of it is local and ignored by Git; `docs/investigations/README.md` says what each folder was for |
| `notebooks/` | Plot style used by `sqdlab`, the HCI-versus-SQuAD notebook (`but_why*`), the reference-state notebook, four early notebooks by Alexey Uvarov |
| `test_suite/` | pytest tests |
| `docs/` | Documentation (above) |
| `env/`, `.devcontainer/` | Docker recipe and the macOS PyCI build script |

Notebooks and scripts of the clairvoyant allocation, of sector growth and of work before 2026-10-06 were removed on 2026-12-16 (commit `8edc45113`); they remain in Git history and, for older work, on the tag `investigations-2026-09-30`.

## Environment

Python 3.12 is pinned in `.python-version` (`pyproject.toml` asks for 3.11 or newer).
The repository is used from a virtual environment at `.venv/`; run everything with `.venv/bin/python`.

```bash
brew install uv gcc            # macOS; gcc is used only to build PyCI
uv sync                        # creates .venv/ from pyproject.toml and uv.lock
./env/install_pyci_macos.sh    # PyCI has no macOS wheel: build and install it into .venv
```

`uv sync` removes PyCI again, because it is not a declared dependency: run the PyCI script after every `uv sync`.
Use `.venv/bin/python` (or activate `.venv`) for every command below; avoid `uv run`, which syncs first and would uninstall PyCI.
Docker and the VS Code dev container are described in `env/README.md`.

## Run the pipeline

`main.py` reads an FCIDUMP and takes two windows as positional arguments: the CSF window and the pair-excitation window (lowest and highest orbital, inclusive).
The example is the headline setting of `studies/n2_10o_rounds_and_shots_decided_during_the_run_grid.toml` for N2 (10e,10o) at 1.10 A.
It starts from the closed-shell sector, uses exact PT scores without amplitude access, b = 1e3 shots for the highest-scored state, epsilon_1 = 1e-5 Ha, epsilon_2 = 1e-3 Ha, angles referenced to the previous round's ground state and capped at pi/5, singlet targeting, and a final orbital rotation.
Checked on 2026-12-16: 33 s on a laptop, 2,405 determinants, energy before the rotation -109.04673789 Ha.

```bash
.venv/bin/python main.py hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes/n2_1_10_ccpvdz_10o10e_FCIDUMP 0 9 0 9 \
    --max_seniority 10 --pair_amplitude_source en-csf --theta_ref_seniority 0 --orbene_source sidecar \
    --en_csf_angle_reference previous_round_psi0 --en_csf_angle_cap_magnitude fifth_pi \
    --ucsf_pair_excitation_order fermi_level_distance \
    --seed 1 --per_state_seeding --enrich_samples --enrich_between_rounds --enforce_spin_symmetry \
    --adaptive_sampling --adaptive_sampling_scorer en --no_explicit_access_to_qsense_amplitudes \
    --exploration 0.0 --adaptation 1.0 \
    --rounds_policy until_energy_lowering_below_threshold --rounds_policy_energy_lowering_threshold 1e-5 \
    --shots_per_round_policy fixed_shots_to_highest_scored_state --shots_per_round_policy_fixed_shots 1000 \
    --initial_sectors 0 --sector_admission_scorer support_residual_norm_not_squared --sector_admission_threshold 1e-3 \
    --rotate_orbitals --rotation_gradient_method analytical --rotation_max_macro 20 \
    --cache_dir experiments/my_run/ucsf_cache --output_dir experiments/my_run --rotation_output_dir experiments/my_run
```

Each round prints its admitted states, shots and ground-state energy.
The last line of stdout is the energy before the rotation; the rotated energy is on the `[ROTATION]` line of stderr.
`--output_dir` and `--rotation_output_dir` default to the current directory.
`python main.py --help` lists every flag; the architecture file explains how they combine.

Flags you will meet most:
- states: `--max_seniority` or `--seniorities`, `--pair_amplitude_source` (`mp2`, `en`, `en-csf`, `uniform`), `--en_csf_angle_reference` (`fixed_reference`, `previous_round_psi0`), `--en_csf_angle_cap_magnitude` (`quarter_pi` default), `--ucsf_pair_excitation_order` (`fermi_level_distance` default), `--csf_span_weight_threshold`;
- the seed of an admission run: `--initial_sectors`, or one determinant with `--seed_reference_determinant` and `--seed_reference_name` (for example the antiferromagnetic `aaaaa222222bbbbb` of [2Fe-2S] (22e,16o), `a` alpha, `b` beta, `2` double, `0` empty);
- one-determinant angle reference for fixed sectors: `--theta_ref_determinant` (for example `aaaaabbbbb`, the antiferromagnetic determinant of [2Fe-2S] (10e,10o));
- allocation and rounds: `--adaptive_sampling_scorer`, `--rounds_policy`, `--shots_per_round_policy`, `--shots`, `--seed`, `--per_state_seeding`;
- solve: `--enforce_spin_symmetry` (singlet targeting), `--enrich_samples`, `--split_spins`, `--eigensolver_tol`, `--rotate_orbitals`;
- long runs: `--file_that_stops_the_rounds`, `--resume_after_the_rounds_in_round_psi0_file`, `--residual_couplings_kept_across_rounds_gib`;
- I/O: `--cache_dir`, `--sample_only`, `--read_only`, `--export_round_history`, `--export_subspace_ground_states`.

`--cache_dir` stores CSFs and UCSFs on disk, keyed by a fingerprint of the inputs, so runs that differ only in shots or seed reuse them.
The key does not cover the angle code (ledger O-8): empty the cache after changing it.
Caches are scratch data and ignored by Git.

### Baselines and Hamiltonians

```bash
D=hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes
.venv/bin/python standard_sqd.py $D/n2_1_10_ccpvdz_10o10e_FCIDUMP \
    $D/n2_1_10_ccpvdz_10o10e_t1.txt $D/n2_1_10_ccpvdz_10o10e_t2.npy \
    --shots 10000 --reps 1 --seed 1 --split_spins
```

`standard_sqd.py` builds the UCJ state from CCSD amplitudes with `ffsim`; useful flags are `--reps`, `--split_spins`, `--pool_alpha_and_beta_strings`, `--soft_singlet_penalty`, `--sample_only`, `--sample_input`.
`random_cr_sqd.py` runs SQD from random bitstrings with configuration recovery, one CSV row per recovery iteration; `--reference_determinant aaaaabbbbb` appends one determinant to the random pool.
`hamiltonians/make_fcidump_and_ccsd.py` runs RHF and CCSD for a molecule and writes an FCIDUMP with its T1/T2 files (`--mol`, `--basis`, `--ncas`, `--nelecas`, `--run_casci`, `--fcidump_file`, `--freeze_orbitals`); `--help` explains each.

## Studies and reports

A study is a TOML file in `studies/` that declares systems, experiments and analyses.
`sqdlab` runs the experiments through `experiments/parameter_sweep_naive_grid_search.py` (which calls `main.py` or `standard_sqd.py`) and regenerates the whole report: figures, tables and CSVs under the study's `output_dir`.
Seeds follow from the study's `seed_salt`, the system and the replicate, so every method of a replicate shares them.

```bash
.venv/bin/python -m sqdlab.sweep  studies/<study>.toml <experiment substring> --dry-run    # list the calls; --stage, --replicates, --only
.venv/bin/python -m sqdlab.sweep  studies/<study>.toml --all                            # every experiment outside the extended cut
.venv/bin/python -m sqdlab.report studies/<study>.toml                                     # the whole report
.venv/bin/python -m sqdlab.report studies/<study>.toml --only figures_and_tables           # redraw from the CSVs of the last report
```

To keep the machine busy over many experiments, queue one unit per experiment replicate and let the scheduler start them as cores and memory allow:

```bash
.venv/bin/python -m sqdlab.scheduler queue <folder> studies/<study>.toml --priority 1 --gb-per-process 7 [--split-groups]
.venv/bin/python -m sqdlab.scheduler run <folder> --reserved-gb 6 --attempts 2    # touch <folder>/STOP to start nothing new
```

A unit is done only when its sweep exits 0; a failed or interrupted one starts again, which reruns only its cells without a success row.

`--all` and `queue` skip the experiments with `extended_cut = true` (tuning grids and extensions the manuscript does not use);
add `--regenerate-extended-cut` to run them too. Naming one experiment to `sqdlab.sweep` runs it.

Three main studies:

| Study | System | Report folder |
|---|---|---|
| `studies/n2_10o_rounds_and_shots_decided_during_the_run_grid.toml` | N2 (10e,10o), 1.10, 1.50, 2.50 A | `results/n2/` |
| `studies/n2_14o_window0-13_rounds_and_shots_decided_during_the_run.toml` | N2 (10e,14o), orbitals 0-13 | `results/n2_14o/` |
| `studies/fe2s2_10o_rounds_and_shots_decided_during_the_run_grid.toml` | [2Fe-2S] (10e,10o) | `results/fe2s2/` |

Earlier studies are in `studies/old_adhoc_and_neg/`; `studies/legacy_reference_runs/` names the commits that made the dashed reference runs. Each main study holds the blocks that regenerate its runs (`docs/reference/studies_layout_and_regeneration.md`).

`results/<system>/*_fixed_conditions_in_caption/` is the tracked report of each study: the conditions of a figure sit in its caption.
Its `figures/` has the manuscript figures at the top of `benchmark/`, `ablations/`, `hyperparameter_tuning/`, `diagnostics/` and `rounds_decided_during_the_run/`, and the others in `didnt_make_the_final_cut/` folders.
`csv/`, `raw/` and `tables/` hold the numbers behind them, and the report's own `README.md` lists every figure.
The run output the reports were made from (sweep roots) is under `experiments/`, local only.
Older reports are in `results/*/old_adhoc_and_neg/` and `results/h2o/`; they are ignored by Git.

## Long runs on a cluster

`main.py` writes its own outputs when its rounds end. Since 2026-12-18 a threshold-rounds run that exports round history and subspace ground states also writes the four files a resume reads after every round, into `<output_dir>/rounds_so_far/<export stem>/`; that folder is removed when the run's outputs are written (the empty `rounds_so_far/` stays).
A run killed mid-round (a wall-time limit, the out-of-memory killer) keeps the rounds it finished and resumes from the `round_psi0` file in its `rounds_so_far/<export stem>/`.
`--file_that_stops_the_rounds` ends the rounds after a given round with every output written.
`--resume_after_the_rounds_in_round_psi0_file` replays a finished run's rounds from its `round_psi0` file, bit for bit from the per-state seeds, and continues.
`experiments/ref_scripts/run_fe2s2_22e16o_b_eps2_sweep_trillium.sh` uses both on Trillium for [2Fe-2S] (22e,16o), which is future work: one node per replicate, with `experiments/ref_scripts/guard_rounds_against_wall_time_and_node_memory.py` writing each run's stop file before the wall time or the node's memory would cut a round.
The script header gives the submission commands and the memory estimate.

## Tests and benchmarks

```bash
.venv/bin/python -m pytest -q test_suite
```

The suite runs 197 tests in about 45 s; `--include-long-tests` adds 10 tests that read stored runs or take more than 5 s. [test_suite/README.md](test_suite/README.md) gives the reason for every test.
`benchmark_parallelizations/` has standalone timing scripts for CSF generation and pair selection.

## License

Unless stated otherwise, the source code is licensed under the Apache License, Version 2.0 (see [LICENSE](LICENSE)).
Third-party code and dependencies keep their own licenses.
