"""The baselines' states against the FCI ground state (``[diagnostics] baseline_state_analyses = true``, off by default), for the per-round
state figures (sqdlab.figures: infidelity_by_round, expected_energy_by_round): the UCJ circuit state (the state UCJ-SQD draws from), the
UCJ-SQD subspace ground state of every replicate of the UCJ curves the benchmark figures draw, and the converged HCI state of every
threshold of ``[benchmark.hci]`` (the figures draw the one nearest each final subspace in size).

    csv/baseline_state_fidelity.csv   one row per state (``state``: ucj_circuit, ucj_sqd, hci): its size, E - E_FCI, F = |<psi|Psi_FCI>|^2,
                                      1 - F, the captured FCI weight, <S^2>, the energy check of its layout and, for a rebuilt run, the
                                      energy its record holds
    round_diagnostics.md              (appended) the baseline states that were not analysed, and why

No baseline run saved its state, so each is rebuilt and checked against its record:
- the UCJ circuit state as standard_sqd.py prepares it (ffsim UCJOpSpinBalanced.from_t_amplitudes on the HF determinant, carried to the
  FCIDUMP's orbitals) from the run's CCSD amplitudes: its ``ccsd_preparation`` bundle, else the ``<stem>_t1.txt`` and ``<stem>_t2.npy``
  next to its FCIDUMP (parameter_sweep_standard_sqd.py's default). A complex vector over every determinant (no subspace, so no size
  and no captured weight); its energy through PySCF's Hamiltonian is checked against ffsim's.
- a UCJ-SQD run: its draws (numpy default_rng(seed).choice over |psi_UCJ|^2, standard_sqd.py's call), its subspace (split spins: every
  alpha string drawn by every beta string drawn; else the drawn determinants) and its ground state (split spins: the lowest of
  standard_sqd's Davidson roots; else PyCI's solve). The rebuilt subspace must have the run's recorded dimensions exactly, else the run is
  not reported (round_diagnostics.md); that also checks the amplitudes. Its energy can differ from the record by the solve: the runs
  before 2026-10-26 took one Davidson root, up to ~5e-8 Ha above the lowest of 8 at N2 (10e,14o) (``recorded_energy_difference``).
- an HCI state: experiments.fe2s2_hci_seed_comparison.grow_pyci_hci rerun at the threshold (sqdlab.baselines.hci_state); it must reach
  the dimension and energy of csv/hci.csv.

Every state is compared with the FCI ground state of its own FCIDUMP (sqdlab.round_states.References: UCJ option A of Fe2S2 is in another
frame than QSENSE). <S^2> tells whether a state is a singlet: the split-spin solve takes the lowest root of any spin, and a state of
another spin has F = 0 with the singlet FCI ground state. Expensive: a UCJ-SQD run at 1e8 shots (1e8 draws, about 2.4 GB, and a Davidson
solve of up to about 270k determinants, about a minute; an HCI rerun takes up to 16 s at N2 (10e,14o)). Results are cached per state in
``<report output>/cache/subspace_states``, which the report keeps.
"""
from __future__ import annotations

import hashlib
import json
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from . import subspace_states as kernel
from .baselines import hci_state, run_options
from .benchmark import with_ucj_pooling, UCJ_SUMMARY, ucj_role
from .config import Study
from .layout import REPO_ROOT, display_path, repo_relative
from .load import _read_ucj_csv, load_ucj
from .round_states import ENERGY_CHECK_HA, References, _cached, file_hash, state_row
from .store import read
from .extension_points import ReportInputs, analysis_step

CACHE_VERSION = 1
HCI_RECORD_TOL_HA = 1e-8       # |rebuilt - csv/hci.csv| HCI energy above it: not the same calculation


class RebuildMismatch(ValueError):
    """A rebuilt baseline state that does not match its record (not cached: a later report retries)."""


def enabled(study: Study) -> bool:
    return bool(study.sections.get('diagnostics', {}).get('baseline_state_analyses', False))


def cache_path(cache: Path, kind: str, files: list[Path], **identity: Any) -> Path:
    """Where the result of one baseline state is kept: the contents of the files it is built from and the settings that name it."""
    key = json.dumps({'files': [file_hash(f) for f in files], **identity, 'version': CACHE_VERSION}, sort_keys=True, default=str)
    return cache / f'baseline_{kind}_{hashlib.sha256(key.encode()).hexdigest()[:24]}.json'


def spin_square(vector: np.ndarray, norb: int, nelec: tuple[int, int]) -> float:
    """<S^2> of a (real or complex) full-space vector."""
    import ffsim
    return float(ffsim.spin_square(np.asarray(vector, dtype=complex), norb=norb, nelec=nelec))


# ── UCJ ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def ucj_amplitudes(bundle: Any, fcidump: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray, list[Path]]:
    """(t1, t2, the reference-to-FCIDUMP orbital rotation, the files they come from) of a UCJ-SQD run whose record names the CCSD
    ``bundle`` (its ccsd_preparation, else none), as parameter_sweep_standard_sqd.py gave them to standard_sqd.py."""
    if isinstance(bundle, str) and bundle.strip():
        from .prepare_ucj import load_preparation
        path = REPO_ROOT / repo_relative(bundle)
        with warnings.catch_warnings():         # an unconverged CCSD: the run accepted it (--allow-nonconverged-ccsd)
            warnings.simplefilter('ignore', RuntimeWarning)
            t1, t2, rotation, _ = load_preparation(path, fcidump, allow_nonconverged=True)
        return t1, t2, rotation, [path]
    stem = fcidump.name.rsplit('_FCIDUMP', 1)[0]
    t1_path, t2_path = fcidump.with_name(f'{stem}_t1.txt'), fcidump.with_name(f'{stem}_t2.npy')
    t1 = np.loadtxt(t1_path)
    return t1, np.load(t2_path), np.eye(sum(t1.shape)), [t1_path, t2_path]


def ucj_circuit_state(fcidump: Path, t1: np.ndarray, t2: np.ndarray, rotation: np.ndarray, reps: int) -> np.ndarray:
    """standard_sqd.py's UCJ state (complex, flat; ffsim's layout is PySCF's)."""
    import ffsim
    mol = ffsim.MolecularData.from_fcidump(str(fcidump))
    norb, nelec = mol.norb, mol.nelec
    operator = ffsim.UCJOpSpinBalanced.from_t_amplitudes(t2, n_reps=reps, t1=t1)
    state = ffsim.apply_unitary(ffsim.hartree_fock_state(norb, nelec), operator, norb=norb, nelec=nelec)
    state = ffsim.apply_orbital_rotation(state, rotation, norb, nelec)
    return ffsim.apply_orbital_rotation(state, np.eye(norb), norb, nelec)      # standard_sqd's one measurement frame, kept for its exact draws


def ucj_sqd_state(state: np.ndarray, fcidump: Path, *, shots: int, seed: int, split_spins: bool, tol: float | None) -> dict[str, Any]:
    """A UCJ-SQD run rebuilt from its circuit state (standard_sqd.py's draws, subspace and solve): its determinants as alpha and beta
    strings, coefficients, energy, and the drawn and subspace dimensions."""
    import ffsim
    from standard_sqd import SPLIT_SPIN_DAVIDSON_MAX_CYCLE, SPLIT_SPIN_DAVIDSON_NROOTS
    mol = ffsim.MolecularData.from_fcidump(str(fcidump))
    norb, nelec = mol.norb, mol.nelec
    rng = np.random.default_rng(seed)
    drawn = np.unique(rng.choice(range(state.shape[0]), size=shots, p=np.abs(state) ** 2))
    alpha, beta = ffsim.addresses_to_strings(drawn, norb, nelec, concatenate=False)
    if split_spins:
        import pyscf.ao2mo
        from pyscf.fci import selected_ci
        from pyscf.tools import fcidump as fcidump_io
        strings_a, strings_b = sorted(set(int(a) for a in alpha)), sorted(set(int(b) for b in beta))
        data = fcidump_io.read(str(fcidump), verbose=False)
        solver = selected_ci.SelectedCI()
        solver.max_cycle = SPLIT_SPIN_DAVIDSON_MAX_CYCLE
        if tol is not None:
            solver.conv_tol = tol
        roots = min(SPLIT_SPIN_DAVIDSON_NROOTS, len(strings_a) * len(strings_b))
        energies, vectors = selected_ci.kernel_fixed_space(solver, data['H1'], pyscf.ao2mo.restore(1, data['H2'], norb), norb, data['NELEC'],
                                                           (strings_a, strings_b), ecore=data['ECORE'], nroots=roots)
        lowest = int(np.argmin(np.atleast_1d(energies)))
        if not np.atleast_1d(solver.converged)[lowest]:
            raise RuntimeError(f'split-spin Davidson did not converge ({len(strings_a)} x {len(strings_b)} strings)')
        vector = np.asarray(vectors[lowest] if roots > 1 else vectors)          # (alpha strings, beta strings)
        return dict(alpha=np.repeat(strings_a, len(strings_b)), beta=np.tile(strings_b, len(strings_a)), coefficients=vector.ravel(),
                    energy=float(np.atleast_1d(energies)[lowest]), sampled=len(drawn), dim=vector.size)
    import pyci
    ham = pyci.hamiltonian(str(fcidump))
    wfn = pyci.fullci_wfn(ham.nbasis, *nelec)
    for a, b in zip(alpha, beta):
        wfn.add_det([int(a), int(b)])
    energies, vectors = pyci.sparse_op(ham, wfn).solve(n=1, tol=tol if tol is not None else 1.0e-9)
    dets = wfn.to_det_array()
    return dict(alpha=dets[:, 0, 0], beta=dets[:, 1, 0], coefficients=vectors[0], energy=float(energies[0]), sampled=len(drawn), dim=len(wfn))


def ucj_runs(study: Study, output: Path) -> pd.DataFrame:
    """The replicates of the UCJ-SQD curves the benchmark figures draw (csv/ucj_variants.csv by role, as figures.ucj_best takes them), one
    row per run with its FCIDUMP and CCSD bundle (from its record)."""
    variants = with_ucj_pooling(read(output, 'ucj_variants'))       # a report written before the pooled column: every curve A x B
    curves = ucj_role(variants, 'best_by_source')
    curves = curves if len(curves) else ucj_role(variants, 'headline_best')
    if curves.empty:
        return pd.DataFrame()
    runs = load_ucj(study).merge(curves[UCJ_SUMMARY].drop_duplicates(), on=UCJ_SUMMARY)
    records = pd.concat([_read_ucj_csv(REPO_ROOT / csv_file, lambda *args, **kwargs: None).assign(csv=csv_file)
                         for csv_file in runs.csv.unique()]).rename(columns={'_line': 'line'})
    columns = ['molecule', *(['ccsd_preparation'] if 'ccsd_preparation' in records else [])]
    runs = runs.merge(records[['csv', 'line', *columns]], on=['csv', 'line'], how='left', validate='one_to_one')
    runs['fcidump'] = [next(p for p in study.systems[s].frames[f] if Path(p).name == m) for s, f, m in zip(runs.system, runs.frame, runs.molecule)]
    return runs.assign(ccsd_preparation=runs.get('ccsd_preparation'))


def ucj_circuit_row(state: np.ndarray, fcidump: Path, reference: Any) -> dict:
    """F, 1 - F and E - E_FCI of a UCJ circuit state, with the energy check (PySCF's Hamiltonian against ffsim's)."""
    import ffsim
    mol = ffsim.MolecularData.from_fcidump(str(fcidump))
    energy = float(np.vdot(state, ffsim.linear_operator(mol.hamiltonian, norb=mol.norb, nelec=mol.nelec) @ state).real)
    check = reference.hamiltonian.energy(state) - energy
    fidelity = kernel.fidelity(state, reference.vector) if abs(check) <= ENERGY_CHECK_HA else np.nan
    return dict(state='ucj_circuit', bag_size=np.nan, energy=energy, E_FCI=reference.energy, energy_error=energy - reference.energy,
                fidelity=fidelity, infidelity=1 - fidelity, captured_weight=np.nan, energy_check=check, spin_square=spin_square(state, mol.norb, mol.nelec))


def ucj_rows(study: Study, output: Path, cache: Path, references: References, issues: list[dict]) -> list[dict]:
    """The circuit state of every UCJ curve and the subspace ground state of each of its runs."""
    runs = ucj_runs(study, output)
    rows = []
    if runs.empty:
        return rows
    for (system, frame, source, reps, dump), group in runs.groupby(['system', 'frame', 'source', 'reps', 'fcidump'], sort=False):
        fcidump = REPO_ROOT / dump
        t1, t2, rotation, files = ucj_amplitudes(group.ccsd_preparation.iloc[0], fcidump)
        circuit = {}

        def circuit_state() -> np.ndarray:          # built once per curve, and only when a result is not cached
            if 'state' not in circuit:
                circuit['state'] = ucj_circuit_state(fcidump, t1, t2, rotation, int(reps))
            return circuit['state']

        curve = dict(system=system, frame=frame, source=source, reps=int(reps))
        result = _cached(cache_path(cache, 'ucj_circuit', [fcidump, *files], reps=int(reps)),
                         lambda: ucj_circuit_row(circuit_state(), fcidump, references(dump, system)))
        rows.append({**curve, **result, 'file': display_path(files[0])})
        for _, run in group.iterrows():
            if run.pp_rot != 'none':
                issues.append(dict(file=f'{run.csv}:{run.line}', issue=f'a rotated UCJ-SQD run ({run.pp_rot}) is not rebuilt'))
                continue
            if bool(run.get('pool_alpha_and_beta_strings', False)):       # ucj_sqd_state rebuilds the A x B solve only (2026-11-25)
                issues.append(dict(file=f'{run.csv}:{run.line}', issue='a UCJ-SQD run with the alpha and beta strings pooled (U x U) is not rebuilt'))
                continue
            identity = dict(shots=int(run.shots), seed=int(run.seed), split_spins=bool(run.split_spins), tol=None if pd.isna(run.tol) else float(run.tol))

            def rebuild() -> dict:
                rebuilt = ucj_sqd_state(circuit_state(), fcidump, **identity)
                if (rebuilt['sampled'], rebuilt['dim']) != (int(run.dim_sampled), int(run.dim)):
                    raise RebuildMismatch(f'rebuilt {rebuilt["sampled"]} drawn and {rebuilt["dim"]} subspace determinants, the run recorded '
                                          f'{int(run.dim_sampled)} and {int(run.dim)}')
                reference = references(dump, system)
                hamiltonian = reference.hamiltonian
                addresses = kernel.string_addresses(rebuilt['alpha'], rebuilt['beta'], hamiltonian.norb, hamiltonian.nelec)
                vector = kernel.embed(rebuilt['coefficients'], addresses, hamiltonian.size)
                return dict(**state_row('ucj_sqd', rebuilt['coefficients'], addresses, rebuilt['energy'], reference), sampled_determinants=rebuilt['sampled'],
                            spin_square=spin_square(vector, hamiltonian.norb, hamiltonian.nelec))
            try:
                result = _cached(cache_path(cache, 'ucj_sqd', [fcidump, *files], reps=int(reps), **identity), rebuild)
            except RebuildMismatch as exc:
                issues.append(dict(file=f'{run.csv}:{run.line}', issue=str(exc)))
                continue
            rows.append({**curve, 'split_spins': identity['split_spins'], 'shots': identity['shots'], 'replicate': run.replicate, 'seed': identity['seed'],
                         **result, 'recorded_energy': run.E_before, 'recorded_energy_difference': result['energy'] - run.E_before,
                         'file': f'{run.csv}:{run.line}'})
    return rows


# ── HCI ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def hci_rows(study: Study, output: Path, cache: Path, references: References, issues: list[dict]) -> list[dict]:
    """The converged state of every HCI run of csv/hci.csv (the benchmark's grid)."""
    grid, settings = read(output, 'hci'), study.sections.get('benchmark', {}).get('hci')
    rows = []
    if grid.empty or not settings:
        return rows
    for _, run in grid.sort_values(['system', 'frame', 'seed', 'eps']).iterrows():
        system = study.systems[run.system]
        dump = system.fcidump(run.frame)
        fcidump = REPO_ROOT / dump

        def rebuild() -> dict:
            rebuilt = hci_state(fcidump, system, settings, run.seed, float(run.eps))
            if rebuilt['dim'] != int(run.dim) or abs(rebuilt['energy'] - run.E) > HCI_RECORD_TOL_HA:
                raise RebuildMismatch(f'rebuilt {rebuilt["dim"]} determinants at {rebuilt["energy"]:.10f} Ha, csv/hci.csv holds {int(run.dim)} at {run.E:.10f}')
            reference = references(dump, run.system)
            hamiltonian = reference.hamiltonian
            addresses = kernel.string_addresses(rebuilt['alpha'], rebuilt['beta'], hamiltonian.norb, hamiltonian.nelec)
            vector = kernel.embed(rebuilt['coefficients'], addresses, hamiltonian.size)
            return dict(**state_row('hci', rebuilt['coefficients'], addresses, rebuilt['energy'], reference),
                        spin_square=spin_square(vector, hamiltonian.norb, hamiltonian.nelec))
        identity = dict(run_options(system, settings, run.seed), eps=float(run.eps))
        try:
            result = _cached(cache_path(cache, 'hci', [fcidump], **identity), rebuild)
        except RebuildMismatch as exc:
            issues.append(dict(file=f'HCI {run.system} {run.frame} {run.seed} eps {run.eps:g}', issue=str(exc)))
            continue
        rows.append(dict(system=run.system, frame=run.frame, hci_seed=run.seed, eps=float(run.eps), **result, file=display_path(fcidump)))
    return rows


def run(study: Study, *, output_dir: str | Path | None = None) -> None:
    """Write csv/baseline_state_fidelity.csv (empty when the analyses are off); the states not analysed are listed in round_diagnostics.md."""
    output = Path(output_dir or study.output_dir)
    (output / 'csv').mkdir(parents=True, exist_ok=True)
    rows, issues = [], []
    if enabled(study):
        cache, references = output / 'cache' / 'subspace_states', References(study)
        rows = ucj_rows(study, output, cache, references, issues) + hci_rows(study, output, cache, references, issues)
    states = pd.DataFrame(rows)
    if len(states) and states.fidelity.isna().any():
        issues += [dict(file=f, issue=f'energy check failed ({c:.2e} Ha): the PySCF layout of this state is wrong, F not reported')
                   for f, c in zip(states[states.fidelity.isna()].file, states[states.fidelity.isna()].energy_check)]
    states.to_csv(output / 'csv' / 'baseline_state_fidelity.csv', index=False)
    if issues:
        warnings.warn(f'{len(issues)} baseline states not analysed; see the report\'s round_diagnostics.md', stacklevel=2)
        listed = ''.join(f'\n- `{issue["file"]}`: {issue["issue"]}' for issue in issues)
        with (output / 'round_diagnostics.md').open('a') as handle:
            handle.write(f'\n## Baseline states not analysed ({len(issues)})\n{listed}\n')


@analysis_step(position=70)
def step_of_a_report(inputs: ReportInputs) -> None:
    """The fidelity of the UCJ-SQD and HCI states."""
    run(inputs.study, output_dir=inputs.output)
