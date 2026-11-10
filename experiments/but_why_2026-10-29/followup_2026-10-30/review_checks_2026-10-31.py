"""The numbers behind the corrections of 2026-10-31 (hostile_review_2026-10-31.md and section 10 of docs/unsolved/2026-10-30_why_hci_is_smaller.md), so none of them rests on a
scratchpad. Reads run exports and caches; writes tables/review_*.csv. New projected-space solves go to the module's cache (additive). In memory, stored nowhere: six FCI roots per system and small Fe2S2 HCI growths, seconds each.
No sampling, no main.py. Same Hamiltonian and orbitals as the rest of this folder; energies before the final rotation unless a column says otherwise.

    .venv/bin/python experiments/but_why_2026-10-29/followup_2026-10-30/review_checks_2026-10-31.py
"""
import itertools
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pandas as pd
import pyci
import scipy.linalg
import scipy.sparse.linalg
from scipy.stats import rankdata, spearmanr

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / 'notebooks'))
import but_why_lib as lib
from pyscf import ao2mo, fci
from pyscf.fci import addons, cistring, spin_op
from pyscf.tools import fcidump
from fe2s2_hci_seed_comparison import af_seed_bits
from sqdlab.baselines import hci_state
from sqdlab.config import load_study
from sqdlab.load import load_runs

TABLES = HERE / 'tables'
INTERPRETATION = HERE.parent / 'interpretation_2026-10-30'
ARM, SHOTS = 'fully adaptive', 10**7
KEYS = {'N2 10o 1.50': '1.50', 'N2 10o 2.50': '2.50'}
pd.set_option('display.width', 230, 'display.max_columns', None, 'display.max_rows', None)
error_mha = lambda system, addresses: 1e3 * (lib.subspace_energy(system, addresses) - system.fci.energy)


def study_system(toml: str, name: str) -> lib.System:
    study = load_study(HERE / toml)
    return lib.System(name, study, KEYS[name], load_runs(study)[0])


def save(table: pd.DataFrame, name: str) -> pd.DataFrame:
    table.to_csv(TABLES / f'review_{name}.csv', index=False)
    print(f'\n--- {name}\n{table.to_string(float_format=lambda v: f"{v:.5g}", index=False)}', flush=True)
    return table


def fci_low_roots(systems: dict) -> None:
    """The lowest six roots of any spin, to separate the singlet from what lies near it. E_FCI is the study's cached ground state."""
    rows = []
    for name, s in systems.items():
        data = fcidump.read(str(lib.REPO_ROOT / s.fcidump))
        solver = fci.direct_spin1.FCI()
        solver.conv_tol, solver.max_cycle, solver.nroots, solver.verbose = 1e-11, 400, 6, 0
        energies, vectors = solver.kernel(data['H1'], ao2mo.restore(1, data['H2'], data['NORB']), data['NORB'], s.fci.hamiltonian.nelec, ecore=data['ECORE'])
        rows += [dict(system=name, root=k, error_mha=1e3 * (e - s.fci.energy), spin_square=spin_op.spin_square0(v, data['NORB'], s.fci.hamiltonian.nelec)[0]) for k, (e, v) in enumerate(zip(energies, vectors))]
    save(pd.DataFrame(rows), 'fci_low_roots')


def sz_on_first_af_block(s: lib.System) -> np.ndarray:
    """S_z of the first AF block (one Fe centre) in each determinant."""
    hamiltonian = s.fci.hamiltonian
    first_block = sum(1 << orbital for orbital in s.study.systems[s.key].af_blocks[0])
    strings = cistring.make_strings(range(hamiltonian.norb), hamiltonian.nelec[0]).astype(np.uint64)
    electrons_on_block = np.bitwise_count(strings & np.uint64(first_block)).astype(float)
    alpha_index, beta_index = np.divmod(np.arange(hamiltonian.size), len(strings))
    return 0.5 * (electrons_on_block[alpha_index] - electrons_on_block[beta_index])


def swap_map(s: lib.System) -> np.ndarray:
    """The address of each determinant with alpha and beta exchanged: spin flip, a symmetry of H in any orbitals (not a spatial mirror; file names here say "mirror" for it)."""
    hamiltonian = s.fci.hamiltonian
    n_alpha = cistring.num_strings(hamiltonian.norb, hamiltonian.nelec[0])
    alpha_index, beta_index = np.divmod(np.arange(hamiltonian.size), n_alpha)
    return beta_index * n_alpha + alpha_index


def fe2s2_hci_mirror(s: lib.System) -> pd.DataFrame:
    """AF-seeded HCI against the alpha <-> beta swap: the two Neel determinants carry equal FCI weight and FCI is even under the swap. A state half even, half odd has error of at least half the singlet-triplet gap, since odd
    states lie at or above the triplet. Rival: the lowest root on a converged state's determinants plus their spin-flip images (post hoc, not a grown run)."""
    hamiltonian = s.fci.hamiltonian
    swap = swap_map(s)
    neel = np.argsort(-np.abs(s.fci_coefficients))[:2]
    assert swap[neel[0]] == neel[1]
    sz_on_first_block = sz_on_first_af_block(s)
    hash_16 = lib.file_hash(lib.REPO_ROOT / s.fcidump)
    settings, spec = s.study.sections['benchmark']['hci'], s.study.systems[s.key]
    states = [('cached', {key: value for key, value in np.load(path).items()}) for path in sorted((lib.OUT / 'cache').glob(f'hci_{hash_16}_af_eps*.npz'))]
    states += [('grown here, not stored', hci_state(lib.REPO_ROOT / s.fcidump, spec, settings, 'af', eps)) for eps in (1.24e-4, 1.23e-4)]     # either side of the earlier jump on one image
    rows, by_size = [], {}
    for source, stored in states:
        state = s.state(stored['alpha'], stored['beta'], stored['coefficients'], stored['energy'])
        by_size[len(state.addresses)] = state
        vector = lib.kernel.embed(state.coefficients, state.addresses, hamiltonian.size)
        even, odd = vector + vector[swap], vector - vector[swap]
        part_error = lambda part: 1e3 * (hamiltonian.energy(part / np.linalg.norm(part)) - s.fci.energy) if np.linalg.norm(part) > 1e-8 else np.nan
        closed, _ = lib.subspace_ground_state(s, np.union1d(state.addresses, swap[state.addresses]))
        rows.append(dict(source=source, hci_sds=len(state.addresses), hci_error_mha=1e3 * (state.energy - s.fci.energy), hci_spin_square=s.spin_square(state), hci_infidelity=1 - lib.fidelity_with_reference(state.addresses, state.coefficients, s.fci_coefficients),
                         amplitude_neel_1=vector[neel[0]], amplitude_neel_2=vector[neel[1]], sz_on_first_block=float((vector ** 2 * sz_on_first_block).sum()), weight_at_sz_one_half=float((vector ** 2)[np.abs(np.abs(sz_on_first_block) - 0.5) < 1e-9].sum()), mirror_even_weight=(1 + float(vector @ vector[swap])) / 2,
                         error_of_even_part_mha=part_error(even), error_of_odd_part_mha=part_error(odd), closed_sds=len(closed.addresses), closed_error_mha=1e3 * (closed.energy - s.fci.energy),
                         closed_spin_square=s.spin_square(closed), closed_infidelity=1 - lib.fidelity_with_reference(closed.addresses, closed.coefficients, s.fci_coefficients)))
    small, large = by_size[8206], by_size[15023]
    new = np.setdiff1d(large.addresses, small.addresses)
    print('8,206 inside 15,023:', bool(np.isin(small.addresses, large.addresses).all()), '; new SDs', len(new), ', of them spin-flip images of the 8,206:', int(np.isin(new, swap[small.addresses]).sum()),
          '; weight of the 8,206-SD state on SDs whose image is in its set:', float((small.coefficients ** 2)[np.isin(swap[small.addresses], small.addresses)].sum()))
    return save(pd.DataFrame(rows).sort_values('hci_sds'), 'fe2s2_hci_mirror')


def grown_with_spin_flip_closed_selection(s: lib.System, eps: float, even_root: bool) -> tuple[dict, list[tuple[int, float]]]:
    """AF-seeded HCI whose selection is closed under the swap: both Neel determinants with equal weight from the start, and each selected determinant brings its image. Each iteration solves the lowest root of the even
    sector (even_root; the singlet's sector), or of the whole set, whose lowest root can be odd above about 1e-4 (infidelity 1). (row of the converged state, (SDs, error in mHa) of its iterates). In memory, nothing stored."""
    tolerance = s.study.sections['benchmark']['hci']['tol']
    ham = pyci.hamiltonian(str(lib.REPO_ROOT / s.fcidump))
    wfn = pyci.fullci_wfn(ham.nbasis, *s.fci.hamiltonian.nelec)
    first, second = s.study.systems[s.key].af_blocks
    alpha_up, beta_down, alpha_down, beta_up = af_seed_bits(first, second)
    wfn.add_det([alpha_up, beta_down])
    wfn.add_det([alpha_down, beta_up])
    vector, operator, energy, iterates = np.ones(2) / np.sqrt(2), None, None, []
    while pyci.add_hci(ham, wfn, vector, eps=eps):
        for alpha, beta in zip(*(wfn.to_det_array()[:, k, 0] for k in (0, 1))):
            wfn.add_det([int(beta), int(alpha)])
        if operator is None:
            operator = pyci.sparse_op(ham, wfn)
        else:
            operator.update(ham, wfn)
        determinants = wfn.to_det_array()
        if even_root:
            position = {(int(a), int(b)): k for k, (a, b) in enumerate(zip(determinants[:, 0, 0], determinants[:, 1, 0]))}
            partner = np.array([position[(int(b), int(a))] for a, b in zip(determinants[:, 0, 0], determinants[:, 1, 0])])
            project = lambda x: 0.5 * (x + x[partner])
            start = np.zeros(len(determinants))
            start[:len(vector)] = vector
            values, vectors = scipy.sparse.linalg.eigsh(scipy.sparse.linalg.LinearOperator((len(partner), len(partner)), matvec=lambda x, project=project: project(operator(project(np.asarray(x).ravel()))), dtype=float),
                                                        k=1, which='SA', v0=project(start), tol=lib.SUBSPACE_SOLVER_TOL, ncv=min(len(partner) - 1, 40))
            energy, vector = values[0] + s.fci.hamiltonian.ecore, vectors[:, 0]
        else:
            values, vectors = operator.solve(n=1, tol=tolerance)
            energy, vector = values[0], vectors[0]
        iterates.append((len(determinants), 1e3 * (energy - s.fci.energy)))
    determinants = wfn.to_det_array()
    state = s.state(determinants[:, 0, 0], determinants[:, 1, 0], vector, energy)
    full = lib.kernel.embed(state.coefficients, state.addresses, s.fci.hamiltonian.size)
    neel = np.argsort(-np.abs(s.fci_coefficients))[:2]
    return dict(eps=eps, root='even sector' if even_root else 'any', sds=len(state.addresses), error_mha=1e3 * (state.energy - s.fci.energy), spin_square=s.spin_square(state), neel_weight=float((full[neel] ** 2).sum()),
                weight_at_sz_one_half=float((full ** 2)[np.abs(np.abs(sz_on_first_af_block(s)) - 0.5) < 1e-9].sum()),
                infidelity=1 - lib.fidelity_with_reference(state.addresses, state.coefficients, s.fci_coefficients)), iterates


def fe2s2_rivals_by_cell(s: lib.System, cells: pd.DataFrame, plain: pd.DataFrame) -> None:
    """The 24 Fe2S2 cells of the matched-dimension test against each rival no larger than S: plain converged AF runs, the post hoc spin-flip closure, and grown runs with spin-flip-closed selection, converged and unconverged."""
    rows, iterates = [], []
    for even_root, thresholds in ((True, (3e-4, 2e-4, 1.5e-4, 1.2e-4, 1e-4, 9e-5, 8.8e-5, 8.663085937500001e-05, 8.662109375000001e-05, 8.6e-5, 8.5e-5, 8e-5, 7.5e-5, 7e-5, 6.5e-5, 6e-5)), (False, (1e-4, 9e-5, 8e-5, 7e-5))):
        for eps in thresholds:
            row, its = grown_with_spin_flip_closed_selection(s, eps, even_root)
            rows.append(row)
            iterates += [dict(eps=eps, root=row['root'], sds=n, error_mha=e) for n, e in its]
    grown = save(pd.DataFrame(rows), 'fe2s2_hci_grown_spin_flip_closed')
    iterate_table = pd.DataFrame(iterates)
    fe = cells[cells.system == s.name]
    best = lambda table, size, error, d: table[error][table[size] <= d].min()
    out = fe[['shots', 'rounds', 'replicate', 'd', 's_error_mha', 's_error_after_rotation_mha', 'af_converged_error_mha']].copy()
    out['closure_within_d_mha'] = [best(plain, 'closed_sds', 'closed_error_mha', d) for d in fe.d]
    out['closure_cached_parents_only_mha'] = [best(plain[plain.source == 'cached'], 'closed_sds', 'closed_error_mha', d) for d in fe.d]
    even, any_root = grown[grown.root == 'even sector'], grown[grown.root == 'any']
    out['grown_even_within_d_mha'] = [best(even, 'sds', 'error_mha', d) for d in fe.d]
    out['grown_any_within_d_mha'] = [best(any_root, 'sds', 'error_mha', d) for d in fe.d]
    out['grown_even_iterate_within_d_mha'] = [best(iterate_table[iterate_table.root == 'even sector'], 'sds', 'error_mha', d) for d in fe.d]
    save(out, 'fe2s2_mirror_closed_rival_cells')
    rivals = {'plain AF, converged': 'af_converged_error_mha', 'post hoc closure, cached parents': 'closure_cached_parents_only_mha', 'post hoc closure, with eps 1.23e-4': 'closure_within_d_mha',
              'grown closed, even sector, converged': 'grown_even_within_d_mha', 'grown closed, any root, converged': 'grown_any_within_d_mha', 'grown closed, even sector, iterates': 'grown_even_iterate_within_d_mha'}
    save(pd.DataFrame([dict(rival=label, s_wins_before_rotation=int((out.s_error_mha < out[column]).sum()), s_wins_after_rotation=int((out.s_error_after_rotation_mha < out[column]).sum()),
                            at_r3=int((out.s_error_mha < out[column])[out.rounds == 3].sum()), at_r5=int((out.s_error_mha < out[column])[out.rounds == 5].sum()), cells=len(out)) for label, column in rivals.items()]), 'fe2s2_wins_by_rival')


def pruned_by_own_coefficients(s: lib.System, state: lib.State, target_mha: float) -> np.ndarray:
    """The shortest prefix of a state's own |c| ranking with error below the target, re-diagonalized. Same rule as chem_prune.py: |c| grouped at 7 decimals of its log, so that equal magnitudes leave together."""
    key = np.round(np.log10(np.maximum(np.abs(state.coefficients), 1e-300)), 7)
    levels = np.unique(key)[::-1]
    n = lib.shortest_prefix_meeting(len(levels), lambda k: error_mha(s, state.addresses[key >= levels[k - 1]]) < target_mha)
    return state.addresses[key >= levels[n - 1]]


def both_sides_pruned(base: dict, uncapped: dict, grid: pd.DataFrame) -> None:
    """The same rule on both sides, at the same error, R = 3, N2 without the cap. First one replicate and one parent per system, with spin and infidelity after re-diagonalizing; then replicates 1-3 against up to 7 cached HCI parents no larger than 2.2 |S|."""
    rows, parents_rows = [], []
    for name, hci_sds in (('N2 10o 1.50', 3784), ('N2 10o 2.50', 2836), ('Fe2S2 10o', 15023)):
        s = base[name]
        states = {replicate: lib.qsense_final_state(uncapped.get(name, s), ARM, 3, SHOTS, replicate) for replicate in (1, 2, 3)}
        state = states[2]
        x = grid[(grid.system == name) & (grid.dim == hci_sds)].iloc[0]
        hci = lib.hci_final_state(s, float(x.eps), x.seed)
        hash_16 = lib.file_hash(lib.REPO_ROOT / s.fcidump)
        parents = []
        for path in sorted((lib.OUT / 'cache').glob(f'hci_{hash_16}_{lib.HCI_SEED[name]}_eps*.npz')):
            stored = np.load(path)
            parents.append(s.state(stored['alpha'], stored['beta'], stored['coefficients'], stored['energy']))
        parents.sort(key=lambda p: len(p.addresses))
        for label, target in (('E(S) + 0.1 mHa', 1e3 * (state.energy - s.fci.energy) + 0.1), ('0.8 mHa', 0.8), ('1.6 mHa', 1.6)):
            kept_s, kept_hci = pruned_by_own_coefficients(s, state, target), pruned_by_own_coefficients(s, hci, target)
            solved_s, _ = lib.subspace_ground_state(s, kept_s)
            solved_hci, _ = lib.subspace_ground_state(s, kept_hci)
            rows.append(dict(system=name, target=label, target_mha=target, s_full_sds=len(state.addresses), hci_full_sds=hci_sds, s_pruned_sds=len(kept_s), s_pruned_error_mha=error_mha(s, kept_s), s_spin_square=s.spin_square(solved_s), s_infidelity=1 - lib.fidelity_with_reference(solved_s.addresses, solved_s.coefficients, s.fci_coefficients),
                             hci_pruned_sds=len(kept_hci), hci_pruned_error_mha=error_mha(s, kept_hci), hci_spin_square=s.spin_square(solved_hci), hci_infidelity=1 - lib.fidelity_with_reference(solved_hci.addresses, solved_hci.coefficients, s.fci_coefficients), s_over_hci=len(kept_s) / len(kept_hci)))
            pruned_s = {replicate: len(pruned_by_own_coefficients(s, st, target)) for replicate, st in states.items()}
            eligible = [p for p in parents if 1e3 * (p.energy - s.fci.energy) < target and len(p.addresses) <= 2.2 * len(state.addresses)]
            for k in np.unique(np.linspace(0, len(eligible) - 1, min(len(eligible), 7)).astype(int)):
                p = eligible[k]
                n = len(pruned_by_own_coefficients(s, p, target))
                parents_rows.append(dict(system=name, target=label, parent_sds=len(p.addresses), parent_error_mha=1e3 * (p.energy - s.fci.energy), parent_spin_square=s.spin_square(p), hci_pruned_sds=n, **{f's_over_hci_replicate_{r}': pruned_s[r] / n for r in (1, 2, 3)}))
    save(pd.DataFrame(rows), 'both_sides_pruned')
    save(pd.DataFrame(parents_rows), 'both_sides_pruned_parents')


def n2_250_one_configuration(s: lib.System, capped: lib.System, uncapped: lib.System) -> None:
    """The configurations of FCI weight >= 2e-5 that differ across the 12 N2 2.50 A runs, and each run's error with and without them."""
    configurations = s.fci.configurations
    weight = np.bincount(configurations, weights=s.fci_weights)
    large = np.flatnonzero(weight >= 2e-5)
    runs = [(tag, sy, rounds, replicate) for tag, sy in (('seniority <= 6', capped), ('no seniority cap', uncapped)) for rounds in (3, 5) for replicate in (1, 2, 3)]
    states = {(tag, rounds, replicate): lib.qsense_final_state(sy, ARM, rounds, SHOTS, replicate) for tag, sy, rounds, replicate in runs}
    present = {key: np.isin(large, configurations[st.addresses]) for key, st in states.items()}
    varying = large[np.array(list(present.values())).any(0) & ~np.array(list(present.values())).all(0)]
    print('configurations of weight >= 2e-5:', len(large), ', differing across the 12 runs:', varying.tolist(), 'weights', weight[varying])
    added = np.flatnonzero(np.isin(configurations, varying))
    rows = []
    for key, st in states.items():
        has = bool(np.isin(varying, configurations[st.addresses]).all())
        rows.append(dict(seniorities=key[0], rounds=key[1], replicate=key[2], configuration_in_S=has, s_sds=len(st.addresses), error_mha=1e3 * (st.energy - s.fci.energy),
                         error_with_configuration_mha=error_mha(s, np.union1d(st.addresses, added)), error_without_configuration_mha=error_mha(s, np.setdiff1d(st.addresses, added))))
    save(pd.DataFrame(rows), 'n2_250_one_configuration')
    # how knife-edge "the only one" is: the configurations that differ across the 12 runs, by weight
    every = np.array([np.isin(np.arange(len(weight)), configurations[st.addresses]) for st in states.values()])
    differs = every.any(0) & ~every.all(0)
    save(pd.DataFrame([dict(fci_weight_at_least=cut, configurations_that_differ=int((differs & (weight >= cut)).sum()), their_weight=float(weight[differs & (weight >= cut)].sum())) for cut in (2e-5, 1e-5, 5e-6, 2e-6, 1e-6, 0.0)]), 'n2_250_configurations_that_differ')
    # the draw of this one configuration: P per round, from each run's own preparations, until it is collected
    rows = []
    for tag, sy, rounds, replicate in runs:
        prepared, _ = lib.run_round_preparations(sy, ARM, rounds, SHOTS, replicate)
        history = lib.run_history(sy, ARM, rounds, SHOTS, replicate)
        spaces = lib.run_spaces(sy, ARM, rounds, SHOTS, replicate)
        for r in sorted(prepared):
            before = spaces.bag[:spaces.bag_size_by_round[r - 1]] if r > 1 else np.array([], dtype=np.int64)
            if np.isin(added, before).any():
                break
            now = history[(history['round'] == r) & history.funded]
            inclusion = lib.kernel.inclusion_probabilities([lib.controlled_batch(s, prepared[r][uid], n) for uid, n in zip(now.uid, now.shots_round_total)], s.fci.hamiltonian.size, configurations)
            rows.append(dict(seniorities=tag, rounds=rounds, replicate=replicate, round=r, probability_drawn=float(inclusion[added].max()), drawn=bool(np.isin(added, spaces.bag[:spaces.bag_size_by_round[r]]).any())))
    save(pd.DataFrame(rows), 'n2_250_configuration_draw')
    # how much of the expected fraction of round 4 is this configuration (capped, R = 5, replicate 2: it is not collected before that round)
    prepared, _ = lib.run_round_preparations(capped, ARM, 5, SHOTS, 2)
    history = lib.run_history(capped, ARM, 5, SHOTS, 2)
    spaces = lib.run_spaces(capped, ARM, 5, SHOTS, 2)
    now = history[(history['round'] == 4) & history.funded]
    inclusion = lib.kernel.inclusion_probabilities([lib.controlled_batch(s, prepared[4][uid], n) for uid, n in zip(now.uid, now.shots_round_total)], s.fci.hamiltonian.size, configurations)
    collected = spaces.bag[:spaces.bag_size_by_round[3]]
    admitted = history.label[(history['round'] == 4) & history.admitted].to_numpy()
    available = float(s.sector_weights[admitted].sum() - s.fci_weights[collected].sum())
    print('capped R = 5, replicate 2, round 4: configuration collected before:', bool(np.isin(added, collected).any()), ', its expected contribution to the fraction of the available FCI weight:', float((s.fci_weights * inclusion)[added].sum() / available), ', P(drawn):', float(inclusion[added].max()), ', available:', available)


def fci_zero_thresholds(systems: dict, composition: pd.DataFrame) -> None:
    """How many SDs count as "zero in FCI" at several thresholds, and the share of the uniform arm's solve space they are."""
    rows = []
    for name, s in list(systems.items())[:2]:
        magnitudes = np.abs(s.fci_coefficients)
        for threshold in (1e-13, 1e-12, 1e-11, 1e-10, 1e-9, 1e-8):
            shares = [float((magnitudes[lib.qsense_final_state(s, 'uniform', None, SHOTS, r).addresses] <= threshold).mean()) for r in (1, 2, 3)]
            rows.append(dict(system=name, threshold=threshold, sds_at_or_below=int((magnitudes <= threshold).sum()), uniform_arm_share_low=min(shares), uniform_arm_share_high=max(shares)))
    save(pd.DataFrame(rows), 'fci_zero_thresholds')


def matched_dimension_counts(base: dict, cells: pd.DataFrame) -> None:
    """How much the win counts of the matched-dimension test can say. N2 capped: cells whose rival already lies below the cap's floor, so S loses whichever determinants it picks. Fe2S2: conditions, not
    cells, and the HF pruned row with the nearest parent alone. S is never compared with a pruned or closed rival chosen after the fact without saying so."""
    rows = []
    for name in base:
        s = base[name]
        at_most_six = np.flatnonzero(np.bitwise_count(s.open_shell_patterns.astype(np.uint64)) <= 6)
        floor = error_mha(s, at_most_six)
        n2_capped = cells[(cells.system == name) & (cells.cap != 'no cap')] if name.startswith('N2') else cells.iloc[:0]
        decided_by_floor = n2_capped.hf_converged_error_mha < floor
        rows.append(dict(system=name, cap_floor_mha=floor if name.startswith('N2') else np.nan, capped_cells=len(n2_capped), capped_cells_with_rival_below_floor=int(decided_by_floor.sum()), budgets_of_the_others=sorted(n2_capped.shots[~decided_by_floor].unique().tolist())))
    save(pd.DataFrame(rows), 'matched_dimension_floor_determined')
    fe = cells[cells.system == 'Fe2S2 10o']
    groups = fe.groupby(['shots', 'rounds'])
    print('Fe2S2 cells', len(fe), 'conditions', groups.ngroups, '; spread of S within a condition, largest, mHa:', float((groups.s_error_mha.max() - groups.s_error_mha.min()).max()))
    print('Fe2S2 HF pruned wins: within 2d', int((fe.s_error_mha < fe[['hf_pruned_nearest_error_mha', 'hf_pruned_within_2d_error_mha']].min(axis=1)).sum()), ', nearest parent alone', int((fe.s_error_mha < fe.hf_pruned_nearest_error_mha).sum()))


def size_gap_on_one_scan(base: dict) -> None:
    """|S| / HCI for capped and uncapped runs against the union of every HCI scan on disk, so before and after share a resolution."""
    scans = {name: [pd.read_csv(INTERPRETATION / f'hci_uncapped_scan_{key}.csv').rename(columns={'err': 'error_mha'})[['dim', 'error_mha']]] for name, key in KEYS.items()}
    chem = pd.read_csv(INTERPRETATION / 'hci_chem_scan.csv')
    grid = pd.read_csv(lib.TABLES / 'hci_states.csv', float_precision='round_trip')
    for name in KEYS:
        scans[name].append(chem[(chem.system == name) & (chem.seed == 'hf')].rename(columns={'err_mHa': 'error_mha'})[['dim', 'error_mha']])
        scans[name].append(grid[grid.system == name].assign(error_mha=lambda t: 1e3 * t.energy_error)[['dim', 'error_mha']])
    table = pd.read_csv(TABLES / 'no_cap_vs_capped_runs.csv')
    rows = []
    for x in table.itertuples():
        union = pd.concat(scans[x.system])
        dim = union.dim[union.error_mha <= x.error_mha].min()
        rows.append(dict(system=x.system, seniorities=x.seniority_set, rounds=x.rounds, replicate=x.replicate, s_sds=x.s_sds, error_mha=x.error_mha, hci_sds=dim, s_over_hci=x.s_sds / dim))
    out = save(pd.DataFrame(rows), 'size_gap_on_one_scan')
    print(out.groupby(['system', 'rounds', 'seniorities']).s_over_hci.agg(['min', 'max']).to_string(float_format=lambda v: f'{v:.2f}'))


def conditional_calibration(systems: dict) -> None:
    """The conditional expectation of a round against what it drew, by predicted inclusion probability of each uncollected SD (spin completed), rounds after the first, R = 3, replicate 2. A largest |z| over
    dependent rows says little (under independence, |z| <= 2.9 over 102 is what chance gives two times in three); expected against observed counts in each bin tests the model directly."""
    edges = [0, 1e-3, 1e-2, 0.05, 0.2, 0.5, 0.8, 0.95, 0.999, 1.0000001]
    rows = []
    for name, s in systems.items():
        prepared, _ = lib.run_round_preparations(s, ARM, 3, SHOTS, 2)
        history = lib.run_history(s, ARM, 3, SHOTS, 2)
        spaces = lib.run_spaces(s, ARM, 3, SHOTS, 2)
        expected, observed = np.zeros(len(edges) - 1), np.zeros(len(edges) - 1)
        for r in (2, 3):
            now = history[(history['round'] == r) & history.funded]
            batches = [lib.controlled_batch(s, prepared[r][uid], n) for uid, n in zip(now.uid, now.shots_round_total)]
            inclusion = lib.kernel.inclusion_probabilities(batches, s.fci.hamiltonian.size, s.fci.configurations)
            uncollected = np.ones(s.fci.hamiltonian.size, dtype=bool)
            uncollected[spaces.bag[:spaces.bag_size_by_round[r - 1]]] = False
            realized = np.zeros(s.fci.hamiltonian.size, dtype=bool)
            realized[spaces.bag[spaces.bag_size_by_round[r - 1]:spaces.bag_size_by_round[r]]] = True
            considered = uncollected & (inclusion > 0)
            bins = np.digitize(inclusion[considered], edges) - 1
            expected += np.bincount(bins, weights=inclusion[considered], minlength=len(edges) - 1)
            observed += np.bincount(bins, weights=realized[considered], minlength=len(edges) - 1)
        rows += [dict(system=name, predicted_low=low, predicted_high=min(high, 1.0), expected_new_sds=e, observed_new_sds=o) for low, high, e, o in zip(edges, edges[1:], expected, observed)]
    save(pd.DataFrame(rows), 'conditional_calibration')


def size_gap_by_round(base: dict, capped: dict, uncapped: dict) -> None:
    """|S| / HCI on one HCI scan at every round of every run, since capped and uncapped runs end at different errors: within one family the ratio moves with the error alone."""
    scans = {name: pd.concat([pd.read_csv(INTERPRETATION / f'hci_uncapped_scan_{key}.csv').rename(columns={'err': 'error_mha'})[['dim', 'error_mha']],
                              pd.read_csv(INTERPRETATION / 'hci_chem_scan.csv').query('system == @name and seed == "hf"').rename(columns={'err_mHa': 'error_mha'})[['dim', 'error_mha']],
                              pd.read_csv(lib.TABLES / 'hci_states.csv', float_precision='round_trip').query('system == @name').assign(error_mha=lambda t: 1e3 * t.energy_error)[['dim', 'error_mha']]]) for name, key in KEYS.items()}
    rows = []
    for name in KEYS:
        s = base[name]
        for tag, system in (('seniority <= 6', capped[name]), ('no seniority cap', uncapped[name])):
            for rounds, replicate in itertools.product((3, 5), (1, 2, 3)):
                with np.load(lib.round_export_path(lib.run_row(system, ARM, rounds, SHOTS, replicate), rounds, SHOTS)) as exported:
                    for k, r in enumerate(exported['round']):
                        error = 1e3 * (float(exported['energy'][k]) - s.fci.energy)
                        hci = scans[name].dim[scans[name].error_mha <= error].min()
                        rows.append(dict(system=name, seniorities=tag, rounds=rounds, replicate=replicate, round=int(r), s_sds=int(exported['bag_size'][k]), error_mha=error, hci_sds=hci, s_over_hci=int(exported['bag_size'][k]) / hci))
    table = save(pd.DataFrame(rows), 'size_gap_by_round')
    last = table[table['round'] >= 3]
    for name in KEYS:
        family = last[(last.system == name) & (last.seniorities == 'no seniority cap')]
        slope, intercept = np.polyfit(np.log(family.error_mha), np.log(family.s_over_hci), 1)
        capped_runs = last[(last.system == name) & (last.seniorities == 'seniority <= 6')]
        print(f'{name}: no cap, rounds >= 3: error {family.error_mha.min():.3f}-{family.error_mha.max():.3f} mHa, ln-ln slope {slope:.3f}; capped: error {capped_runs.error_mha.min():.3f}-{capped_runs.error_mha.max():.3f} mHa, ratio {capped_runs.s_over_hci.min():.2f}-{capped_runs.s_over_hci.max():.2f}; '
              f'no-cap line extrapolated to 0.45 mHa: {np.exp(intercept + slope * np.log(0.45)):.2f}')


def conditional_z_scores() -> None:
    """The largest |z| of a round's realized values against their conditional expectation, weight and determinant counts, rounds of runs with recovered preparations: the numbers the docs quote, and the ones they left out."""
    tables = {'R = 3 and 5, tables_2026-10-30': pd.read_csv(lib.TABLES / 'conditional_next_batch.csv', low_memory=False), 'N2 R = 5, followup': pd.read_csv(TABLES / 'n2_round_5_conditional.csv')}
    rows = []
    for source, table in tables.items():
        ok = table[(table.status == 'ok') & (table.preparation == 'actual') & (table.allocation == 'realized allocation')]
        ok = ok[ok.epsilon == ok.epsilon.max()]
        weight_z = (ok.realized_new_weight - ok.expected_new_weight) / ok.expected_new_weight_sd
        count_z = ((ok.realized_new_above_cutoff + ok.realized_new_below_cutoff) - (ok.expected_new_above_cutoff + ok.expected_new_below_cutoff)) / ok.expected_new_determinants_sd
        for level, mask in [('all', ok.level.notna()), ('spin completed', ok.level == 'spin completed'), ('direct draws', ok.level == 'direct draws')]:
            for rounds_label, kept in (('every round', mask), ('after the first', mask & (ok['round'] > 1))):
                rows.append(dict(source=source, level=level, rounds=rounds_label, comparisons=int(kept.sum()), largest_weight_z=float(weight_z[kept].abs().max()), largest_count_z=float(count_z[kept].abs().max())))
    save(pd.DataFrame(rows), 'conditional_z_scores')


def shot_weighted_mass(systems: dict) -> None:
    """Probability on important SDs (|c_FCI| > 1e-3), shot weighted, per determinant and per spatial configuration. Spin completion brings a whole configuration from any drawn member, so the configuration
    is the unit that decides what is collected: probability within a configuration does not."""
    rows = []
    for name, s in systems.items():
        history = lib.run_history(s, ARM, 3, SHOTS, 2)
        prepared, _ = lib.run_round_preparations(s, ARM, 3, SHOTS, 2)
        magnitudes, configurations = np.abs(s.fci_coefficients), s.fci.configurations
        important_configuration = np.zeros(configurations.max() + 1, dtype=bool)
        np.logical_or.at(important_configuration, configurations, magnitudes > 1e-3)
        heavy_configuration = np.bincount(configurations, weights=s.fci_weights) > 1e-6
        shots = sds = whole = heavy = 0.0
        for r, uid, n in zip(history['round'], history.uid, history.shots_round_total):
            if n > 0:
                p = prepared[int(r)][uid]
                shots += n
                sds += n * p.probabilities[magnitudes[p.addresses] > 1e-3].sum()
                whole += n * p.probabilities[important_configuration[configurations[p.addresses]]].sum()
                heavy += n * p.probabilities[heavy_configuration[configurations[p.addresses]]].sum()
        rows.append(dict(system=name, mass_per_determinant=sds / shots, mass_per_configuration=whole / shots, mass_per_configuration_of_fci_weight_above_1e6=heavy / shots))
    save(pd.DataFrame(rows), 'shot_weighted_mass')


def _pair_rotation(vector, norb, nelec, i, a, theta):
    """exp(theta (P_ia - P_ai)) on a flat FCI matrix, P_ia = a+_a,alpha a_i,alpha a+_a,beta a_i,beta, by PySCF's own operators."""
    def pair(u, donor, acceptor):
        n_alpha, n_beta = nelec
        x = addons.des_b(u, norb, (n_alpha, n_beta), donor)
        x = addons.cre_b(x, norb, (n_alpha, n_beta - 1), acceptor)
        x = addons.des_a(x, norb, (n_alpha, n_beta), donor)
        return addons.cre_a(x, norb, (n_alpha - 1, n_beta), acceptor)
    generator = lambda u: pair(u, i, a) - pair(u, a, i)
    once = generator(vector)
    return vector + np.sin(theta) * once + (1 - np.cos(theta)) * generator(once)


def n2_seed_signs(systems: dict, uncapped: dict) -> None:
    """The seniority-0 seed state at each N2 geometry, rebuilt from its own rows of the pair table, and with the signs of the rows flagged intruder=c2 reversed. For the lowest root of [[E1, V], [V, E2]], c2/c1 = (E0 - E1)/V
    has the sign of -V always; the EN amplitude V/(E1 - E2) has the sign of +V once E2 < E1. A statement about these states, no energy claim."""
    rows = []
    for name, geometry in (('N2 10o 1.50', '1_50'), ('N2 10o 2.50', '2_50')):
        s = systems[name]
        hamiltonian = s.fci.hamiltonian
        states = lib.run_states(lib.run_row(s, ARM, 3, SHOTS, 2))
        [table_file] = (REPO / 'experiments/N2_sweep_end_to_end_2026-10-22/n2_10o_end_to_end_HF_sen0-2-4-6_angles-en-csf_pprot-analytical_max20_uniform_baseline_all_states/_cache_warmup').glob(f'n2_{geometry}_*/Results_*/csf_pair_selection_*.csv')
        table = pd.read_csv(table_file)
        table = table[table.seniority == 0]
        theta = {(int(x.i), int(x.a)): float(x.theta) for x in table.itertuples()}
        intruder = {(int(x.i), int(x.a)): isinstance(x.intruder, str) and 'c2' in x.intruder for x in table.itertuples()}
        selection = states.builder.pair_selection
        k = next(i for i, uid in enumerate(states.uids) if uid.endswith('lead_sen=0'))
        occupations, _, amplitudes = states.ucsfs[k]
        addresses, stored = lib.kernel.ucsf_vector(np.asarray(occupations), np.asarray(amplitudes, dtype=float), hamiltonian.norb, hamiltonian.nelec)
        reference = selection['list_CSF'][k]
        reference_addresses, reference_amplitudes = lib.kernel.ucsf_vector(np.asarray(reference[0]), np.asarray(reference[2], dtype=float), hamiltonian.norb, hamiltonian.nelec)
        pairs = [tuple(y[0]) for y in selection['list_list_ia'][k]]

        def build(signed_theta):
            vector = np.zeros(hamiltonian.size)
            vector[reference_addresses] = reference_amplitudes
            vector = vector.reshape(hamiltonian.shape)
            for pair in pairs:
                vector = _pair_rotation(vector, hamiltonian.norb, hamiltonian.nelec, pair[0], pair[1], signed_theta(pair))
            return vector.ravel()
        as_stored = build(lambda pair: theta[pair])
        target = np.zeros(hamiltonian.size)
        target[addresses] = stored
        worst = min(np.abs(as_stored - target).max(), np.abs(as_stored + target).max())
        assert worst < 1e-10, worst
        c = s.fci_coefficients[addresses]
        weight = float((c ** 2).sum())
        for label, vector in (('as stored', as_stored), ('intruder rows reversed', build(lambda pair: -theta[pair] if intruder[pair] else theta[pair])), ('every row reversed', build(lambda pair: -theta[pair]))):
            u = vector[addresses]
            p = u ** 2 / (u @ u)
            rows.append(dict(system=name, state=label, intruder_rows=sum(intruder[pair] for pair in pairs), rotations=len(pairs), rebuild_check=worst, expected_energy_above_fci_mha=1e3 * (hamiltonian.energy(vector / np.linalg.norm(vector)) - s.fci.energy), F_s=float((c @ u) ** 2 / weight / (u @ u)), classical_F=float(np.sqrt(p * c ** 2 / weight).sum() ** 2)))
    save(pd.DataFrame(rows), 'n2_seed_signs')


def pi4_cancellation_classes(fe: lib.System) -> None:
    """Fe2S2 rebuilt candidates: the unreachable configurations after scaling only the capped angles, at several factors. Those that survive every factor vanish at any common magnitude; the rest only at exactly pi/4.
    Then a 2 x 2 block (pairs on 4, 6; empty 7, 9) in its 6-dimensional pair basis: every order of its four rotations and every sign pattern."""
    rows = []
    for scale in (0.99, 0.9, 0.7, 0.5, 0.3):
        x = lib.capped_angle_rows(fe, ARM, 3, SHOTS, 2, scale=scale)
        rows.append(dict(scale=scale, as_built=sum(r['unreachable_configurations'] for r in x), with_capped_scaled=sum(r['unreachable_with_capped_scaled'] for r in x)))
    save(pd.DataFrame(rows), 'pi4_scaling_classes')
    basis = list(itertools.combinations([4, 6, 7, 9], 2))
    position = {c: i for i, c in enumerate(basis)}

    def generator(i, a):
        g = np.zeros((6, 6))
        for c in basis:
            if i in c and a not in c:
                other = tuple(sorted(set(c) - {i} | {a}))
                g[position[other], position[c]] += 1
                g[position[c], position[other]] -= 1
        return g

    def final(order, signs, phi):
        v = np.zeros(6)
        v[position[(4, 6)]] = 1
        for rotation in order:
            v = scipy.linalg.expm(signs[rotation] * phi * generator(*rotation)) @ v
        return v
    rotations = [(6, 9), (6, 7), (4, 7), (4, 9)]
    total = at_pi4 = at_any = 0
    for order in itertools.permutations(rotations):
        for signs in itertools.product((1, -1), repeat=4):
            chosen = dict(zip(rotations, signs))
            total += 1
            at_pi4 += bool((np.abs(final(order, chosen, np.pi / 4)) < 1e-10).any())
            at_any += bool((np.abs(final(order, chosen, 0.5)) < 1e-10).any())
    run_signs = {(6, 9): 1, (6, 7): -1, (4, 7): 1, (4, 9): -1}
    zero_sets = [tuple(basis[i] for i in np.flatnonzero(np.abs(final(order, run_signs, np.pi / 4)) < 1e-10)) for order in itertools.permutations(rotations)]
    no_zero = sum(1 for z in zero_sets if not z)
    print(f'2 x 2 block: {total} order and sign patterns, {at_pi4} with a zero at pi/4, {at_any} with a zero at 0.5 rad as well. ucsf_263 angles in all 24 orders: {no_zero} orders with no zero; zero sets {sorted(set(zero_sets))}')
    v = final(rotations, run_signs, np.pi / 4)
    phi = 0.99 * np.pi / 4
    print('worked example, order as run:', dict(zip(basis, np.round(v, 4))), '; amplitude on pairs 4, 7 at 0.99 pi/4:', round(float(final(rotations, run_signs, phi)[position[(4, 7)]]), 4), '; -sin(phi) cos(2 phi):', round(float(-np.sin(phi) * np.cos(2 * phi)), 4))


def reach_gap(s: lib.System) -> None:
    """Fe2S2: the largest p below 1e-20 and the smallest at or above it, per configuration, over the SDs of A not in S and over all of A; and how the out-of-reach count moves with the threshold."""
    rows = []
    configurations = s.fci.configurations
    for rounds, replicate in itertools.product((3, 5), (2, 3)):
        prepared, _ = lib.run_round_preparations(s, ARM, rounds, SHOTS, replicate)
        history = lib.run_history(s, ARM, rounds, SHOTS, replicate)
        funded = history[history.funded]
        largest = np.zeros(s.fci.hamiltonian.size)
        for r, uid in zip(funded['round'], funded.uid):
            p = prepared[int(r)][uid]
            largest[p.addresses] = np.maximum(largest[p.addresses], p.probabilities)
        by_configuration = np.zeros(configurations.max() + 1)
        np.maximum.at(by_configuration, configurations, largest)
        last = history[(history['round'] == history['round'].max()) & history.admitted]
        admitted = np.flatnonzero(np.isin(s.open_shell_patterns, last.label.to_numpy()))
        missing = np.setdiff1d(admitted, lib.run_spaces(s, ARM, rounds, SHOTS, replicate).solve)
        for label, addresses in (('A not in S', missing), ('all of A', admitted)):
            p = by_configuration[configurations[addresses]]
            rows.append(dict(rounds=rounds, replicate=replicate, set=label, largest_below_1e20=p[p < 1e-20].max(), smallest_above=p[p >= 1e-20].min(), **{f'sds_below_{t:g}': int((p < t).sum()) for t in (1e-20, 1e-8, 1e-6, 1e-4)}))
    save(pd.DataFrame(rows), 'fe2s2_reach_gap')


def sector_projection_sensitivity(systems: dict, uncapped_names=('N2 10o 1.50', 'N2 10o 2.50')) -> None:
    """The per-sector statements of the README against their choices: the 90 % mass cut and the replicate; the "simple fraction" stripes, with the denominator stated; distinct probabilities per kept state; rank correlations
    with and without sectors holding no important SD (their mass is 0 by definition); replicates 2 and 3 of Fe2S2 as near copies."""
    table = pd.read_csv(TABLES / 'sector_projection.csv')
    no_cap = table[(table.seniorities == 'no seniority cap') & (table.rounds == 3)]
    rows = []
    for (name, replicate), r in no_cap.groupby(['system', 'replicate']):
        energy = -r.remaining_lowering_mha
        for cut in (0.5, 0.7, 0.8, 0.9, 0.95, 0.99):
            short = (r.important_sds > 0) & (r.important_mass < cut * r.important_mass_exact_law)
            rows.append(dict(system=name, replicate=replicate, cut=cut, share_of_remaining_energy_in_sectors_not_short=float(energy[~short].sum() / energy.sum())))
    save(pd.DataFrame(rows).pivot(index=['system', 'replicate'], columns='cut', values='share_of_remaining_energy_in_sectors_not_short').reset_index(), 'mass_cut_sensitivity')

    def simple_fraction(x, largest_denominator, tolerance=1e-9):
        return abs(float(Fraction(float(x)).limit_denominator(largest_denominator)) - x) < tolerance
    rows = []
    for (name, replicate), r in no_cap[no_cap.replicate.isin([2, 3])].groupby(['system', 'replicate']):
        r = r[r.important_sds > 0]
        for denominator in (8, 12, 16, 32, 64, 1024):
            hits = sum(simple_fraction(x, denominator) for x in r.important_mass)
            ones = int(np.isclose(r.important_mass, 1, atol=1e-9).sum())
            rows.append(dict(system=name, replicate=replicate, sectors_with_important_sd=len(r), largest_denominator=denominator, simple_fractions=hits, other_than_one=hits - ones, exact_law_simple_fractions=sum(simple_fraction(x, denominator) for x in r.important_mass_exact_law)))
    save(pd.DataFrame(rows), 'mass_stripes')

    rows = []
    for name, s in systems.items():
        prepared, _ = lib.run_round_preparations(s, ARM, 3, SHOTS, 2)
        distinct = [len(np.unique(np.round(p.probabilities[p.probabilities > 1e-20], 12))) for p in prepared[3].values()]
        rows.append(dict(system=name, kept_states=len(distinct), median_distinct_nonzero_probabilities=float(np.median(distinct))))
    save(pd.DataFrame(rows), 'distinct_probabilities')

    def partial(x, y, z):
        x, y, z = rankdata(x), rankdata(y), rankdata(z)
        residual = lambda a: a - np.polyval(np.polyfit(z, a, 1), z)
        return float(np.corrcoef(residual(x), residual(y))[0, 1])
    rows = []
    for name, g in no_cap[(no_cap.replicate == 2) & (no_cap.fci_weight > 1e-20)].groupby('system'):
        c = g[g.available_lowering_first_round_mha < 0]
        d = c[c.important_sds > 0]
        rows.append(dict(system=name, sectors=len(c), with_important_sd=len(d), gain_vs_weight=spearmanr(-c.expected_lowering_mha, c.fci_weight).statistic,
                         gain_vs_mass_all=spearmanr(-c.expected_lowering_mha, c.important_mass).statistic, gain_vs_mass_with_important_sd=spearmanr(-d.expected_lowering_mha, d.important_mass).statistic,
                         partial_mass_given_weight=partial(-d.expected_lowering_mha, d.important_mass, d.fci_weight), partial_F_s_given_weight=partial(-d.expected_lowering_mha, d.F_sector, d.fci_weight),
                         partial_classical_F_given_weight=partial(-d.expected_lowering_mha, d.F_dist_sector, d.fci_weight)))
    save(pd.DataFrame(rows), 'expected_lowering_correlations')

    fe = no_cap[no_cap.system == 'Fe2S2 10o']
    joined = fe[fe.replicate == 2].set_index('uid').join(fe[fe.replicate == 3].set_index('uid'), lsuffix='_2', rsuffix='_3', how='inner')
    print('Fe2S2 R = 3, replicates 2 and 3: kept sectors in common', len(joined), 'of', int((fe.replicate == 2).sum()), ', same important mass to 1e-12:', int((abs(joined.important_mass_2 - joined.important_mass_3) < 1e-12).sum()))


def fe2s2_hf_seed_and_rotated_floor(fe: lib.System, capped: dict) -> None:
    """What the "HF seed" of the Fe2S2 HCI runs is, and capped N2 errors after the final rotation against the floor of the capped space, which is a statement before the rotation only."""
    hamiltonian = fe.fci.hamiltonian
    print('Fe2S2 first determinant in FCIDUMP order: H_dd - E_FCI', round(float(fe.fci.diagonal[0] - fe.fci.energy), 3), 'Ha, |c_FCI|', float(abs(fe.fci_coefficients[0])), ', orbitals', cistring.addr2str(hamiltonian.norb, hamiltonian.nelec[0], 0))
    rows = []
    for name, s in capped.items():
        for replicate in (1, 2, 3):
            row = lib.run_row(s, ARM, 5, SHOTS, replicate)
            rows.append(dict(system=name, rounds=5, replicate=replicate, before_rotation_mha=1e3 * (row.E_before - s.fci.energy), after_rotation_mha=1e3 * (row.E_after - s.fci.energy)))
    save(pd.DataFrame(rows), 'capped_after_rotation')


if __name__ == '__main__':
    base = lib.load_systems()
    capped = {name: study_system('n2_10o_capped_with_export.toml', name) for name in KEYS}
    uncapped = {name: study_system('n2_10o_no_seniority_cap.toml', name) for name in KEYS}
    with_exports = {**uncapped, 'Fe2S2 10o': base['Fe2S2 10o']}     # N2 without the cap at R = 3: replicates with exports; Fe2S2 has no cap
    cells = pd.read_csv(TABLES / 'matched_dimension_cells.csv', float_precision='round_trip')
    grid = pd.read_csv(lib.TABLES / 'hci_states.csv', float_precision='round_trip')
    fci_low_roots(base)
    fe2s2_rivals_by_cell(base['Fe2S2 10o'], cells, fe2s2_hci_mirror(base['Fe2S2 10o']))
    both_sides_pruned(base, uncapped, grid)
    n2_250_one_configuration(base['N2 10o 2.50'], capped['N2 10o 2.50'], uncapped['N2 10o 2.50'])
    fci_zero_thresholds(base, None)
    matched_dimension_counts(base, cells)
    size_gap_on_one_scan(base)
    size_gap_by_round(base, capped, uncapped)
    conditional_z_scores()
    conditional_calibration(with_exports)
    shot_weighted_mass(with_exports)
    n2_seed_signs(with_exports, uncapped)
    pi4_cancellation_classes(base['Fe2S2 10o'])
    reach_gap(base['Fe2S2 10o'])
    sector_projection_sensitivity(with_exports)
    fe2s2_hf_seed_and_rotated_floor(base['Fe2S2 10o'], capped)
    print('\nnew projected-space solves:', lib.NEW_SUBSPACE_SOLVES[0])
