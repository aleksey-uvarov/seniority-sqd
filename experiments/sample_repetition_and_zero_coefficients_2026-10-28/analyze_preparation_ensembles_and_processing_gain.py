"""Two follow-ups to analyze_sample_repetition_and_zero_coefficients.py (owner, 2026-10-28), same arms and runs:

1. Repetition, growth and its use (part ``processing``), one row per run:
   - f_repeat = 1 - U / N_valid: U the unique raw outcomes (determinants drawn at least once), N_valid the draws, both at the determinant
     level (every draw is a valid determinant here: UCSF supports and the UCJ state are in the (n_alpha, n_beta) sector). N_valid is the
     shots drawn: the run's N for the adaptive arms and UCJ-SQD, S * floor(N / S) for the uniform baseline (its shot_allocation file);
   - growth: d_final - U, the determinants processing added that were never drawn (spin completion; UCJ-SQD: the alpha x beta product);
   - its use: Delta E = E_0(raw) - E_0(final), E_0(raw) the lowest root of the U drawn determinants alone (PyCI, tolerance 1e-8; not
     spin-targeted, a drawn set is not spin-complete), E_0(final) the final subspace energy before rotation (QSENSE spin-targeted, UCJ-SQD
     the lowest split-spin root). The raw set is the uniform baseline's sample file, an adaptive run's round export (first_drawn_round > 0;
     runs without an export have none), UCJ-SQD's redrawn determinants (its seed).
2. Preparation ensembles (part ``ensembles``): the mixture rho = sum_j w_j |phi_j><phi_j| of the UCSF states phi_j (as sampled, before spin
   completion) under three weightings: uniform over the fixed family (every state of the fixed-sector arm, the uniform baseline's
   preparation: both arms build the same family, checked), the shot fractions of each fixed-sector run (rounds 1..R and rounds 2..R alone,
   the exact-PT rounds), and the shot fractions of each headline run (rounds 1..R; states admitted under psi_0 angles need the run's export).
   For each: F_prep = <Psi_FCI|rho|Psi_FCI>, F_dist (sqdlab.subspace_states.preparation_quality) and the expected energy
   E_rho = Tr(rho H) = sum_j w_j <phi_j|H|phi_j> (PyCI on each state's support, core energy included). Next to them: the closed-shell UCSF
   state alone (ucsf_0, the headline's round 1) and the UCJ circuit state (UCJ-SQD's preparation).

Writes processing_gain.csv and preparation_ensembles.csv next to this script (per-state energies cached in cache/).
"""
import argparse
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT))
from analyze_sample_repetition_and_zero_coefficients import (CACHE, IDENTITY, REPO, STUDIES, file_hash, record_config, selected_runs)
from sqdlab import subspace_states as kernel
from sqdlab.baseline_states import ucj_amplitudes, ucj_circuit_row, ucj_circuit_state, ucj_runs, ucj_sqd_state
from sqdlab.config import load_study
from sqdlab.layout import REPO_ROOT, repo_relative
from sqdlab.load import load_runs
from sqdlab.round_states import References, _cached
from sqdlab.rounds import matched_histories
from sqdlab.ucsf_states import RunStates

SOLVER_TOL = 1e-8


def pyci_solve(alpha: np.ndarray, beta: np.ndarray, fcidump: Path) -> float:
    """Lowest root of the determinants (alpha, beta strings), PyCI, tolerance 1e-8."""
    import pyci
    ham = pyci.hamiltonian(str(fcidump))
    wfn = pyci.fullci_wfn(ham.nbasis, *(bin(int(alpha[0])).count('1'), bin(int(beta[0])).count('1')))
    for a, b in zip(alpha, beta):
        wfn.add_det([int(a), int(b)])
    energies, _ = pyci.sparse_op(ham, wfn).solve(n=1, tol=SOLVER_TOL)
    return float(energies[0])


def state_energy(ham, addresses: np.ndarray, amplitudes: np.ndarray, norb: int, nelec: tuple[int, int]) -> float:
    """<phi|H|phi> of a normalized state on its support (PyCI; its matvec leaves out the core energy, added back)."""
    import pyci
    from pyscf.fci import cistring
    nb = cistring.num_strings(norb, nelec[1])
    wfn = pyci.fullci_wfn(ham.nbasis, *nelec)
    for a, b in zip(cistring.addrs2str(norb, nelec[0], addresses // nb), cistring.addrs2str(norb, nelec[1], addresses % nb)):
        wfn.add_det([int(a), int(b)])
    dets = wfn.to_det_array()
    position = {int(x): i for i, x in enumerate(addresses)}
    coefficients = np.asarray(amplitudes)[[position[int(x)] for x in kernel.string_addresses(dets[:, 0, 0], dets[:, 1, 0], norb, nelec)]]
    op = pyci.sparse_op(ham, wfn)
    return float(coefficients @ op(coefficients) + op.ecore)


# ── part 1: repetition, growth, energy gain ──────────────────────────────────────────────────────────────────────────────────────

def drawn_valid(row: pd.Series) -> int:
    """N_valid of a QSENSE run: the shots its sample call drew."""
    if row.method != 'uniform':
        return int(row.shots)
    sample = REPO_ROOT / repo_relative(record_config(row)['read_from'])
    lines = next(sample.parent.glob(f'shot_allocation_*_shots{int(row.shots)}_uniform.txt')).read_text().splitlines()
    total = sum(int(line.split()[-1]) for line in lines if line.startswith('ucsf_'))
    if total != int(next(line for line in lines if line.startswith('TOTAL')).split()[-1]):
        raise ValueError(f'{sample.parent}: shot allocation rows do not sum to its TOTAL')
    return total


def raw_set(study, row: pd.Series, histories: dict) -> tuple[np.ndarray, np.ndarray] | None:
    """(alpha, beta) strings of the determinants a QSENSE run drew, or None when it kept no record of them."""
    if row.method == 'uniform':
        occupations = np.loadtxt(REPO_ROOT / repo_relative(record_config(row)['read_from']), dtype=float).astype(np.int8)
        return kernel.occupation_strings(occupations)
    history = histories.get(tuple(row[IDENTITY]))
    if history is None:
        return None
    name = history.name.replace('round_history_', 'round_psi0_', 1).removesuffix('.csv') + '.npz'
    candidates = [history.with_name(name)]
    for root in study.sections.get('diagnostics', {}).get('subspace_state_roots', []):      # a rerun with an identical round history
        rerun = REPO_ROOT / root / history.parent.relative_to(REPO_ROOT / study.sweep_root)
        if (rerun / history.name).exists() and file_hash(rerun / history.name) == file_hash(history):
            candidates.append(rerun / name)
    for path in candidates:
        if path.exists():
            data = np.load(path)
            drawn = data['first_drawn_round'] > 0
            return data['alpha_strings'][drawn], data['beta_strings'][drawn]
    return None


def processing(key: str, study, runs, samples, chosen, states: pd.DataFrame, repetition: pd.DataFrame) -> list[dict]:
    histories = {tuple(identity[c] for c in IDENTITY): path for path, _, identity in matched_histories(study, runs, samples)[0]}
    final = states[(states.system_key == key) & (states.method_family != 'HCI')]
    rows = []
    for _, row in chosen.sort_values(['fcidump', 'shots']).iterrows():
        unique = repetition[(repetition.system_key == key) & (repetition.arm == row.arm) & (repetition.system == row.system)
                            & (repetition.shots == row.shots) & (repetition.seed == row.seed)].distinct_drawn
        state = final[(final.arm == row.arm) & (final.system == row.system) & (final.shots == row.shots) & (final.seed == row.seed)]
        if len(unique) != 1 or len(state) != 1:
            raise ValueError(f'{key} {row.arm} {row.system} {row.shots:.0e} seed {row.seed}: {len(unique)} repetition rows, {len(state)} states')
        valid, unique, state = drawn_valid(row), int(unique.iloc[0]), state.iloc[0]

        def compute() -> dict:
            drawn = raw_set(study, row, histories)
            if drawn is None:
                return dict(raw_energy=None)
            if len(drawn[0]) != unique:
                raise ValueError(f'{row.jsonl}:{row.line}: raw set {len(drawn[0])}, U = {unique}')
            return dict(raw_energy=pyci_solve(*drawn, REPO_ROOT / row.fcidump))
        start = time.time()
        raw = _cached(CACHE / f'raw_energy_{hashlib.sha256(json.dumps([key, *map(str, row[IDENTITY])]).encode()).hexdigest()[:24]}.json', compute)
        if time.time() - start > 5:
            print(f'  {key} {row.system} {row.arm} {row.shots:.0e} rep {row.replicate}: raw solve {time.time() - start:.0f} s', flush=True)
        rows.append(dict(system_key=key, method_family='QSENSE-SQD', arm=row.arm, system=row.system, shots=row.shots, replicate=row.replicate,
                         seed=row.seed, N_valid=valid, U=unique, d_final=int(state.dim), E_final=state.energy, E_FCI=state.E_FCI, **raw))
    for _, run in ucj_runs(study, REPO_ROOT / study.output_dir).iterrows():
        state = final[(final.arm == 'UCJ-SQD') & (final.system == run.system) & (final.shots == run.shots) & (final.seed == run.seed)].iloc[0]
        fcidump = REPO_ROOT / run.fcidump

        def compute() -> dict:
            t1, t2, rotation, _ = ucj_amplitudes(run.ccsd_preparation, fcidump)
            drawn = ucj_sqd_state(ucj_circuit_state(fcidump, t1, t2, rotation, int(run.reps)), fcidump, shots=int(run.shots), seed=int(run.seed),
                                  split_spins=False, tol=SOLVER_TOL)
            if drawn['sampled'] != int(run.dim_sampled):
                raise ValueError(f'{run.csv}:{run.line}: redrew {drawn["sampled"]}, record {run.dim_sampled}')
            return dict(raw_energy=drawn['energy'])
        start = time.time()
        raw = _cached(CACHE / f'raw_energy_ucj_{hashlib.sha256(json.dumps([file_hash(fcidump), int(run.reps), int(run.shots), int(run.seed)]).encode()).hexdigest()[:24]}.json', compute)
        if time.time() - start > 5:
            print(f'  {key} UCJ-SQD {run.system} {run.shots:.0e} rep {run.replicate}: redraw and raw solve {time.time() - start:.0f} s', flush=True)
        rows.append(dict(system_key=key, method_family='UCJ-SQD', arm='UCJ-SQD', system=run.system, shots=run.shots, replicate=run.replicate,
                         seed=run.seed, N_valid=int(run.shots), U=int(run.dim_sampled), d_final=int(state.dim), E_final=state.energy,
                         E_FCI=state.E_FCI, **raw))
    return rows


# ── part 2: preparation ensembles ────────────────────────────────────────────────────────────────────────────────────────────────

class StateEnergies:
    """<phi|H|phi> and |<Psi_FCI|phi>|^2 of UCSF states, by the content of the state, cached per FCIDUMP."""

    def __init__(self, fcidump: str, reference):
        import pyci
        self.reference, self.path = reference, CACHE / f'ucsf_state_energies_{file_hash(REPO_ROOT / fcidump)}.json'
        self.ham = pyci.hamiltonian(str(REPO_ROOT / fcidump))
        self.known = json.loads(self.path.read_text()) if self.path.exists() else {}

    def __call__(self, addresses: np.ndarray, amplitudes: np.ndarray) -> tuple[float, float]:
        key = hashlib.sha256(addresses.tobytes() + np.round(amplitudes, 14).tobytes()).hexdigest()[:24]
        if key not in self.known:
            h = self.reference.hamiltonian
            energy = state_energy(self.ham, addresses, amplitudes, h.norb, h.nelec)
            fidelity = float(np.dot(self.reference.vector[addresses], amplitudes) ** 2 / np.vdot(self.reference.vector, self.reference.vector).real)
            self.known[key] = (energy, fidelity)
        return tuple(self.known[key])

    def save(self) -> None:
        self.path.write_text(json.dumps(self.known))


def mixture(batches: list[tuple[np.ndarray, np.ndarray, int]], energies: StateEnergies, reference) -> dict:
    """F_prep, F_dist, E_rho of shot batches (addresses, amplitudes, shots)."""
    quality = kernel.preparation_quality(batches, reference.vector)
    weights = np.array([n for *_, n in batches], dtype=float)
    weights /= weights.sum()
    values = np.array([energies(a, c) for a, c, _ in batches])
    if abs(float(weights @ values[:, 1]) - quality['preparation_fidelity']) > 1e-10:
        raise ValueError('F_prep from per-state fidelities and from preparation_quality disagree')
    return dict(**quality, E_rho=float(weights @ values[:, 0]), E_FCI=reference.energy, states=len({a.tobytes() for a, _, _ in batches}))


def vector(state, norb: int, nelec) -> tuple[np.ndarray, np.ndarray]:
    return kernel.ucsf_vector(np.asarray(state[0]), np.asarray(state[2]), norb, nelec)


def ensembles(key: str, study, runs, samples, chosen) -> list[dict]:
    histories = {tuple(identity[c] for c in IDENTITY): path for path, _, identity in matched_histories(study, runs, samples)[0]}
    references, rows = References(study), []
    for system in sorted(chosen.system.unique()):
        here = chosen[chosen.system == system]
        fixed = here[here.arm.str.startswith('fixed sectors')]
        family = RunStates(record_config(fixed.iloc[0]))
        uniform_family = RunStates(record_config(here[here.arm == 'uniform baseline'].iloc[0]))
        if family.uids != uniform_family.uids or any(not np.array_equal(a[2], b[2]) for a, b in zip(family.ucsfs, uniform_family.ucsfs)):
            raise ValueError(f'{key} {system}: the fixed-sector and uniform-baseline families differ')
        fcidump = fixed.iloc[0].fcidump
        reference = references(fcidump, system)
        h = reference.hamiltonian
        energies = StateEnergies(fcidump, reference)
        states = {uid: vector(u, h.norb, h.nelec) for uid, u in zip(family.uids, family.ucsfs)}
        base = dict(system_key=key, system=system)
        rows.append(base | dict(ensemble='uniform over the fixed family', shots=np.nan, replicate=np.nan,
                                **mixture([(*states[u], 1) for u in family.uids], energies, reference)))
        first_round_shown = False
        for _, row in pd.concat([fixed, here[here.arm.str.startswith('headline')]]).sort_values(['arm', 'shots', 'replicate']).iterrows():
            path = histories.get(tuple(row[IDENTITY]))
            history = pd.read_csv(path)
            funded = history[history.shots_round_total > 0]
            # the admitted states of each round (a state admitted in round t keeps round t's angles even if first funded later)
            active = {int(r): g.loc[g.active == 1, 'uid'].astype(str).tolist() for r, g in history.groupby('round')}
            if row.arm.startswith('fixed sectors'):
                by_round = {r: {u: family.ucsfs[family.index_of_uid[u]] for u in uids} for r, uids in active.items()}
            else:
                export = path.with_name(path.name.replace('round_history_', 'round_psi0_', 1).removesuffix('.csv') + '.npz')
                if not export.exists():
                    continue
                run_states = RunStates(record_config(row))
                by_round, missing = run_states.round_preparations(active, history, np.load(export))
                if any(missing.values()):
                    print(f'  {key} {system} {row.arm} {row.shots:.0e} rep {row.replicate}: states not rebuilt, skipped', flush=True)
                    continue
            shots = {(int(r), str(u)): int(n) for r, u, n in zip(funded['round'], funded.uid, funded.shots_round_total)}
            batches = {r: [(*vector(state, h.norb, h.nelec), shots[(r, u)]) for u, state in by_round[r].items() if (r, u) in shots]
                       for r in by_round}
            scopes = {f'{row.arm} (shot fractions, rounds 1-{int(row.rounds)})': sorted(batches)}
            if row.arm.startswith('fixed sectors'):
                scopes[f'{row.arm} (shot fractions, rounds 2-{int(row.rounds)})'] = sorted(batches)[1:]
            elif not first_round_shown:        # the initial sectors' states (fixed-reference angles: the same in every headline run)
                rows.append(base | dict(ensemble='headline round 1 alone (initial sectors)', shots=np.nan, replicate=np.nan,
                                        **mixture(batches[1], energies, reference)))
                first_round_shown = True
            for name, rounds in scopes.items():
                rows.append(base | dict(ensemble=name, shots=row.shots, replicate=row.replicate,
                                        **mixture([b for r in rounds for b in batches[r]], energies, reference)))
        energies.save()
        print(f'  ensembles {key} {system}: {len(states)} family states', flush=True)
    for _, run in ucj_runs(study, REPO_ROOT / study.output_dir).drop_duplicates(['system', 'frame', 'reps']).iterrows():
        fcidump = REPO_ROOT / run.fcidump
        t1, t2, rotation, _ = ucj_amplitudes(run.ccsd_preparation, fcidump)
        state, reference = ucj_circuit_state(fcidump, t1, t2, rotation, int(run.reps)), references(run.fcidump, run.system)
        circuit = ucj_circuit_row(state, fcidump, reference)
        p, q = np.abs(state) ** 2, np.abs(reference.vector) ** 2          # the circuit's determinant distribution and FCI's (own frame)
        rows.append(dict(system_key=key, system=run.system, ensemble=f'UCJ circuit state (L = {int(run.reps)}, frame {run.frame})', shots=np.nan,
                         replicate=np.nan, preparation_fidelity=circuit['fidelity'], distribution_fidelity=float(np.sum(np.sqrt(p * q)) ** 2 / (p.sum() * q.sum())),
                         distribution_support=int((p > 0).sum()), E_rho=circuit['energy'], E_FCI=circuit['E_FCI'], states=1))
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.add_argument('--part', choices=['processing', 'ensembles', 'all'], default='all')
    parser.add_argument('--systems', nargs='*', default=list(STUDIES))
    args = parser.parse_args()
    states = pd.read_csv(OUT / 'final_state_coefficients.csv', dtype={'system': str})
    repetition = pd.read_csv(OUT / 'repetition_by_run.csv', dtype={'system': str})
    gain, prepared = [], []
    for key in args.systems:
        study = load_study(REPO / STUDIES[key])
        runs, samples, _ = load_runs(study)
        chosen = selected_runs(study, runs)
        if args.part in ('processing', 'all'):
            print(f'{key}: processing', flush=True)
            gain += processing(key, study, runs, samples, chosen, states, repetition)
            frame = pd.DataFrame(gain)
            frame['f_repeat'] = 1 - frame.U / frame.N_valid
            frame['added_by_processing'] = frame.d_final - frame.U
            frame['energy_gain'] = frame.raw_energy - frame.E_final
            frame.to_csv(OUT / 'processing_gain.csv', index=False)
        if args.part in ('ensembles', 'all'):
            print(f'{key}: ensembles', flush=True)
            prepared += ensembles(key, study, runs, samples, chosen)
            pd.DataFrame(prepared).to_csv(OUT / 'preparation_ensembles.csv', index=False)


if __name__ == '__main__':
    main()
