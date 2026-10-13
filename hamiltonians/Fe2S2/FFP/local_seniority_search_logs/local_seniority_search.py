"""Background driver for the local-seniority-sector search: fills the notebooks' caches through the same functions they call
(`search_leading_patterns`, `first_excited_singlet_gap`) with the module's constants, so the cache keys match; the FCIDUMPs and DMRG
bond dimension below must equal the notebooks' `systems` and `bond_dimensions`.
Usage: python local_seniority_search.py SYSTEM ORDER [--curve] [--gap]   (SYSTEM: a key of SYSTEMS; ORDER: FCI, DMRG, or none for no search)."""
import argparse
import os
import sys
import time
from pathlib import Path

import numpy as np

REPOSITORY = Path(__file__).resolve().parents[4]
FE2S2_DIRECTORY = REPOSITORY / 'hamiltonians/Fe2S2/FFP'
N2_14O_DIRECTORY = REPOSITORY / 'hamiltonians/N2_at_different_stretch_distances/14o'
sys.path[:0] = [str(REPOSITORY), str(N2_14O_DIRECTORY)]
from utils_gs_sector_seclection_cheating import ground_state
from exact_state_seniority_analysis import (CHEMICAL_ACCURACY_MHA, FE2S2_DAVIDSON_SETTINGS, cached_result, first_excited_singlet_gap,
                                            pattern_weights, search_leading_patterns)
from sqdlab import dmrg

# label -> (directory the notebook runs in, FCIDUMP relative to it, solver settings, bond dimension of the DMRG order)
SYSTEMS = {'fe2s2_22e16o': (FE2S2_DIRECTORY, 'fe2s2_22e16o_casci_FCIDUMP_20261008', FE2S2_DAVIDSON_SETTINGS, 20)}
SYSTEMS |= {f'n2_14o_{stretch}': (N2_14O_DIRECTORY, f'minimal_examples_no_cheating_orbenes/n2_{stretch}_ccpvdz_14o10e_FCIDUMP', {}, 20)
            for stretch in ('1_10', '1_50', '2_50')}

parser = argparse.ArgumentParser()
parser.add_argument('system', choices=SYSTEMS)
parser.add_argument('order', choices=['FCI', 'DMRG', 'none'])
parser.add_argument('--curve', action='store_true')
parser.add_argument('--gap', action='store_true')
arguments = parser.parse_args()
directory, fcidump, settings, bond_dimension = SYSTEMS[arguments.system]
os.chdir(directory)
fcidump = Path(fcidump)


def log(message: str) -> None:
    print(f'{time.strftime("%H:%M:%S")} {arguments.system} {arguments.order}: {message}', flush=True)


def logged_cached(function, *call_arguments, **keyword_arguments):
    """cached_result, logging the duration of every call that solves (not those read from the cache)."""
    start = time.time()
    result = cached_result(function, *call_arguments, cache_directory=Path('seniority_cache'), **keyword_arguments)
    if time.time() - start > 5:
        log(f'{function.__name__}: {np.asarray(result[0]).ravel()[:1]} ({time.time() - start:.0f} s)')
    return result


energy, civec, norb, nelec = logged_cached(ground_state, fcidump, **settings)
energy, norb, nelec = float(energy), int(norb), tuple(int(n) for n in nelec)
log(f'FCI {energy:.8f}')
if arguments.order != 'none':
    reference = civec if arguments.order == 'FCI' else logged_cached(dmrg.dmrg_civec, fcidump, nelec, bond_dimension)[0]
    _, cuts, k, errors, _ = search_leading_patterns(logged_cached, fcidump, pattern_weights(reference, norb, nelec),
                                                    pattern_weights(civec, norb, nelec), norb, nelec, energy, True,
                                                    CHEMICAL_ACCURACY_MHA, curve=arguments.curve, **settings)
    log(f'fewest leading patterns k = {k} ({len(cuts)} cuts); errors (mHa): {dict(sorted(errors.items()))}')
if arguments.gap:
    log(f'gap {first_excited_singlet_gap(logged_cached, fcidump, civec, energy, True, **settings):.3f} mHa')
log('done')
