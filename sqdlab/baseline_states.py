"""The FCI fidelity and <S^2> of the baselines' states: the UCJ circuit state, every UCJ-SQD subspace ground state and every converged
HCI state. Off unless ``[diagnostics] baseline_state_analyses``; no baseline saved its state, so each is rebuilt and must match its record."""
from __future__ import annotations

import hashlib
import json
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from . import subspace_states as kernel
from .baselines import CACHE_VERSION as HCI_CACHE_VERSION, hci_state, run_options
from .benchmark import with_ucj_solve_settings, UCJ_SUMMARY, ucj_role
from .config import Study
from .layout import REPO_ROOT, display_path, repo_relative
from .load import _read_ucj_csv, load_ucj
from .prepare_ucj import load_preparation
from .round_states import ENERGY_CHECK_HA, Reference, References, state_row
from .store import _cached, file_hash, read
from .extension_points import ReportInputs, analysis_step

CACHE_VERSION = 1
HCI_RECORD_TOL_HA = 1e-8       # |rebuilt - csv/hci.csv| HCI energy above it: not the same calculation


class RebuildMismatch(ValueError):
    """A rebuilt baseline state that does not match its record (not cached: a later report retries)."""


def enabled(study: Study) -> bool:
    """Whether the study declares ``[diagnostics] baseline_state_analyses = true``."""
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
    """(t1, t2, reference-to-FCIDUMP rotation, source files) of a UCJ-SQD run: its CCSD ``bundle`` if named, else the files beside the FCIDUMP."""
    if isinstance(bundle, str) and bundle.strip():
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


def ucj_sqd_state(state: np.ndarray, fcidump: Path, *, shots: int, seed: int, split_spins: bool, tol: float | None,
                  soft_singlet_penalty: float) -> dict[str, Any]:
    """A UCJ-SQD run rebuilt by standard_sqd.py's draws, subspace and solve (its lambda, 0 for any spin): strings, coefficients, energy, dims."""
    import ffsim
    mol = ffsim.MolecularData.from_fcidump(str(fcidump))
    norb, nelec = mol.norb, mol.nelec
    rng = np.random.default_rng(seed)
    drawn = np.unique(rng.choice(range(state.shape[0]), size=shots, p=np.abs(state) ** 2))
    alpha, beta = ffsim.addresses_to_strings(drawn, norb, nelec, concatenate=False)
    if split_spins:
        import pyscf.ao2mo
        from pyscf.tools import fcidump as fcidump_io
        from standard_sqd import lowest_root_in_product_of_strings
        strings_a, strings_b = sorted(set(int(a) for a in alpha)), sorted(set(int(b) for b in beta))
        data = fcidump_io.read(str(fcidump), verbose=False)
        energy, vector, _, _, _ = lowest_root_in_product_of_strings(
            strings_a, strings_b, data['H1'], pyscf.ao2mo.restore(1, data['H2'], norb), norb, data['NELEC'], data['ECORE'],
            eigensolver_tol=tol, soft_singlet_penalty=soft_singlet_penalty or None)
        vector = np.asarray(vector)          # (alpha strings, beta strings)
        return dict(alpha=np.repeat(strings_a, len(strings_b)), beta=np.tile(strings_b, len(strings_a)), coefficients=vector.ravel(),
                    energy=energy, sampled=len(drawn), dim=vector.size)
    import pyci
    from standard_sqd import lowest_root_in_the_span_of_determinants
    ham = pyci.hamiltonian(str(fcidump))
    wfn = pyci.fullci_wfn(ham.nbasis, *nelec)
    for a, b in zip(alpha, beta):
        wfn.add_det([int(a), int(b)])
    energy, vector, _ = lowest_root_in_the_span_of_determinants(pyci.sparse_op(ham, wfn), wfn, ham.ecore, tol=tol if tol is not None else 1.0e-9,
                                                                soft_singlet_penalty=soft_singlet_penalty or None)
    dets = wfn.to_det_array()
    return dict(alpha=dets[:, 0, 0], beta=dets[:, 1, 0], coefficients=vector, energy=energy, sampled=len(drawn), dim=len(wfn))


def ucj_runs(study: Study, output: Path) -> pd.DataFrame:
    """The replicates of the UCJ-SQD curves the benchmark figures draw, one row per run with its FCIDUMP and CCSD bundle."""
    variants = with_ucj_solve_settings(read(output, 'ucj_variants'))       # a report written before a setting: its unrecorded value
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


def ucj_circuit_row(state: np.ndarray, fcidump: Path, reference: Reference) -> dict[str, Any]:
    """F, 1 - F and E - E_FCI of a UCJ circuit state, with the energy check (PySCF's Hamiltonian against ffsim's)."""
    import ffsim
    mol = ffsim.MolecularData.from_fcidump(str(fcidump))
    energy = float(np.vdot(state, ffsim.linear_operator(mol.hamiltonian, norb=mol.norb, nelec=mol.nelec) @ state).real)
    check = reference.hamiltonian.energy(state) - energy
    fidelity = kernel.fidelity(state, reference.vector) if abs(check) <= ENERGY_CHECK_HA else np.nan
    return dict(state='ucj_circuit', bag_size=np.nan, energy=energy, E_FCI=reference.energy, energy_error=energy - reference.energy,
                fidelity=fidelity, infidelity=1 - fidelity, captured_weight=np.nan, energy_check=check, spin_square=spin_square(state, mol.norb, mol.nelec))


def ucj_rows(study: Study, output: Path, cache: Path, references: References, issues: list[dict[str, Any]]) -> list[dict[str, Any]]:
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
            if bool(run.get('pool_alpha_and_beta_strings', False)):       # ucj_sqd_state rebuilds the A x B solve only
                issues.append(dict(file=f'{run.csv}:{run.line}', issue='a UCJ-SQD run with the alpha and beta strings pooled (U x U) is not rebuilt'))
                continue
            identity = dict(shots=int(run.shots), seed=int(run.seed), split_spins=bool(run.split_spins), tol=None if pd.isna(run.tol) else float(run.tol),
                            soft_singlet_penalty=float(run.soft_singlet_penalty))

            def rebuild() -> dict[str, Any]:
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
                # lambda 0 stays out of the key: the cached rebuilds of every earlier run keep their names
                key = {k: v for k, v in identity.items() if k != 'soft_singlet_penalty' or v}
                result = _cached(cache_path(cache, 'ucj_sqd', [fcidump, *files], reps=int(reps), **key), rebuild)
            except RebuildMismatch as exc:
                issues.append(dict(file=f'{run.csv}:{run.line}', issue=str(exc)))
                continue
            rows.append({**curve, 'split_spins': identity['split_spins'], 'shots': identity['shots'], 'replicate': run.replicate, 'seed': identity['seed'],
                         **result, 'recorded_energy': run.E_before, 'recorded_energy_difference': result['energy'] - run.E_before,
                         'file': f'{run.csv}:{run.line}'})
    return rows


# ── HCI ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def hci_rows(study: Study, output: Path, cache: Path, references: References, issues: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """The converged state of every HCI run of csv/hci.csv (the benchmark's grid)."""
    grid, settings = read(output, 'hci'), study.sections.get('benchmark', {}).get('hci')
    rows = []
    if grid.empty or not settings:
        return rows
    for _, run in grid.sort_values(['system', 'frame', 'seed', 'eps']).iterrows():
        system = study.systems[run.system]
        dump = system.fcidump(run.frame)
        fcidump = REPO_ROOT / dump

        def rebuild() -> dict[str, Any]:
            rebuilt = hci_state(fcidump, system, settings, run.seed, float(run.eps))
            if rebuilt['dim'] != int(run.dim) or abs(rebuilt['energy'] - run.E) > HCI_RECORD_TOL_HA:
                raise RebuildMismatch(f'rebuilt {rebuilt["dim"]} determinants at {rebuilt["energy"]:.10f} Ha, csv/hci.csv holds {int(run.dim)} at {run.E:.10f}')
            reference = references(dump, run.system)
            hamiltonian = reference.hamiltonian
            addresses = kernel.string_addresses(rebuilt['alpha'], rebuilt['beta'], hamiltonian.norb, hamiltonian.nelec)
            vector = kernel.embed(rebuilt['coefficients'], addresses, hamiltonian.size)
            return dict(**state_row('hci', rebuilt['coefficients'], addresses, rebuilt['energy'], reference),
                        spin_square=spin_square(vector, hamiltonian.norb, hamiltonian.nelec))
        identity = dict(run_options(system, settings, run.seed), eps=float(run.eps), hci_version=HCI_CACHE_VERSION)
        try:
            result = _cached(cache_path(cache, 'hci', [fcidump], **identity), rebuild)
        except RebuildMismatch as exc:
            issues.append(dict(file=f'HCI {run.system} {run.frame} {run.seed} eps {run.eps:g}', issue=str(exc)))
            continue
        rows.append(dict(system=run.system, frame=run.frame, hci_seed=run.seed, eps=float(run.eps), **result, file=display_path(fcidump)))
    return rows


def run(study: Study, *, output_dir: str | Path | None = None) -> None:
    """Write csv/baseline_state_fidelity.csv (empty when off); list the states not analysed in round_diagnostics.md."""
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
