import os
import sys
import warnings
import argparse
import subprocess
import fcntl
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Any, Set, Tuple, Union, Optional
from collections.abc import Callable
import numpy as np
from itertools import product
import pyscf.tools.fcidump
import re
import time
from joblib import Parallel, delayed
import json
from tqdm import tqdm
import uuid
from joblib.externals.loky import get_reusable_executor

# Workspace root (parent of this script's own 'experiments' directory) needs
# to be on sys.path to import rotation_stderr_format, since Python only puts
# this script's own directory on sys.path[0] by default.
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from numba_threads import pass_the_jobs_threads_to_numba  # noqa: E402
from rotation_stderr_format import parse_rotation_info_from_stderr  # noqa: E402
from en_csf_angle_options import (  # noqa: E402
    DEFAULT_EN_CSF_ANGLE_CAP_MAGNITUDE,
    DEFAULT_EN_CSF_ANGLE_DONOR_SOURCE,
    DEFAULT_EN_CSF_ANGLE_REFERENCE,
    EN_CSF_ANGLE_CAP,
    EN_CSF_ANGLE_CAP_MAGNITUDES,
    EN_CSF_ANGLE_DONOR_SOURCE_OF_STATES_BUILT_AT_ADMISSION,
    EN_CSF_ANGLE_REFERENCES,
    current_en_csf_angle_cap_magnitude,
    current_en_csf_angle_donor_source,
    current_en_csf_angle_reference,
    en_csf_angle_option_errors,
    recorded_en_csf_angle_cap,
)
from ucsf_pair_excitation_orders import SELECT_IA_PAIRS_ENERGY_LOOP_ORDER, UCSF_PAIR_EXCITATION_ORDERS
from adaptive_round_policies import (  # noqa: E402
    DEFAULT_ROUNDS_POLICY,
    DEFAULT_SHOTS_PER_ROUND_POLICY,
    ROUNDS_POLICIES,
    SCORERS_WITH_AMPLITUDE_ACCESS,
    round_policy_option_errors,
    shots_file_tag,
)
from seed_reference_name import name_errors as seed_reference_name_errors  # noqa: E402

# main.py --rounds_policy, --rounds_policy_energy_lowering_threshold, --shots_per_round_policy and its two settings
# (adaptive_round_policies, 2026-11-19): config keys and main.py flags
ROUND_POLICY_PARAMS = ('rounds_policy', 'rounds_policy_energy_lowering_threshold', 'shots_per_round_policy',
                       'shots_per_round_policy_fixed_shots', 'shots_per_round_policy_score_floor')

# Suppress benign joblib resource_tracker warnings about already-cleaned-up
# memmapping folders (race condition in loky cleanup, data is not affected).
warnings.filterwarnings(
    "ignore",
    message="resource_tracker:.*FileNotFoundError",
    category=UserWarning,
    module="joblib",
)

TIME_WINDOW_HOURS = 24 * 8

def discover_molecule_paths(molecule_input: Union[str, List[str]]) -> List[Path]:
    """
    Convert molecule input to a list of molecule paths.
    
    Args:
        molecule_input: Either:
            - A single file path (str)
            - A directory path containing FCIDUMP files (str)
            - A list of file paths (List[str])
    
    Returns:
        List of Path objects for FCIDUMP files
    """
    if isinstance(molecule_input, list):
        # Already a list, convert to Path objects
        return [Path(p) for p in molecule_input]
    
    path = Path(molecule_input)
    
    if path.is_file():
        # Single file
        return [path]
    elif path.is_dir():
        # Directory - find all FCIDUMP files
        # Look for files ending with '_FCIDUMP' (the standard naming convention)
        fcidump_files = list(path.glob("*_FCIDUMP"))
        
        if not fcidump_files:
            # Fallback: try other patterns
            for pattern in ['*FCIDUMP', '*.FCIDUMP', '*fcidump']:
                fcidump_files.extend(path.glob(pattern))
        
        # Remove duplicates and sort
        fcidump_files = sorted(set(f for f in fcidump_files if f.is_file() and not f.name.startswith('.')))
        
        if not fcidump_files:
            raise FileNotFoundError(f"No FCIDUMP files found in directory: {path}\n"
                                  f"Expected files matching pattern '*_FCIDUMP'")
        else:
            print(f"Found {len(fcidump_files)} FCIDUMP file(s) in {path}:")
            for f in fcidump_files[:5]:  # Show first 5
                print(f"  - {f.name}")
            if len(fcidump_files) > 5:
                print(f"  ... and {len(fcidump_files) - 5} more")
        
        return fcidump_files
    else:
        raise FileNotFoundError(f"Path not found: {molecule_input}")


def extract_stretch_distance(fcidump_path: Path) -> str:
    """Extract stretch distance from filename for organizing results.
    
    Expected format: molecule_<distance>_basis_...
    Example: n2_1_20_ccpvdz_10o10e_FCIDUMP -> '1.20'
    
    Returns:
        String representation of distance (e.g., '1.20A') or 'unknown'
    """
    filename = fcidump_path.stem  # Remove extension
    parts = filename.split('_')
    
    # Try to find distance pattern (e.g., '1_20' or '1_2')
    for i, part in enumerate(parts):
        if i + 1 < len(parts) and part.isdigit():
            next_part = parts[i + 1]
            if next_part.isdigit() and len(next_part) <= 2:
                # Found distance pattern like '1_20'
                distance_str = f"{part}.{next_part}A"
                return distance_str
    
    return 'unknown'


def create_results_dir_for_molecule(molecule_path: Path, base_output_dir: str) -> Path:
    """Create results directory based on molecule's stretch distance.
    
    Args:
        molecule_path: Path to FCIDUMP file
        base_output_dir: Base directory for results
        
    Returns:
        Path to results directory for this molecule
    """
    distance = extract_stretch_distance(molecule_path)
    results_dir = Path(base_output_dir) / f"Results_{distance}_stretch"
    results_dir.mkdir(parents=True, exist_ok=True)
    return results_dir


def read_molecule_info(fcidump_path):
    """Read number of orbitals and electrons from FCIDUMP file."""
    try:
        data = pyscf.tools.fcidump.read(fcidump_path)
        n_orbitals = data['NORB']
        n_electrons = data['NELEC']
        return n_orbitals, n_electrons
    except Exception as e:
        raise RuntimeError(f"Failed to read FCIDUMP file: {fcidump_path}\n"
                         f"Error: {str(e)}\n"
                         f"Make sure you've run Step 1 to generate Hamiltonians first.")

def format_max_seniority(config: Dict[str, Any]) -> str:
    """Human-readable max_seniority value for display/reporting.

    config['max_seniority'] is always a real int under the hood — generate_
    parameter_grid sets it to max(config['seniorities']) for seniorities-set
    configs, since validate_config, config_to_key, and the --max_seniority
    forward to main.py all need a plain int. This only affects how the value
    is *displayed*, flagging that it was derived from --seniorities-sets
    (and is ignored by main.py in favor of --seniorities) rather than set
    directly by the user.
    """
    if config.get('seniorities'):
        return f"{config['max_seniority']} (superseded by seniorities-sets: {list(config['seniorities'])})"
    return str(config.get('max_seniority'))


def enforce_spin_symmetry_conflict(config) -> Optional[str]:
    """Why main.py would refuse this config's --enforce_spin_symmetry (its validate_arguments rules), or None.
    enrich_samples is absent from sample-only configs, which run no final solve; from-samples configs run no rounds."""
    if not config.get('enforce_spin_symmetry'):
        return None
    if config.get('split_spins'):
        return "enforce_spin_symmetry is not implemented with split_spins"
    if config.get('enrich_samples') is False:
        return "enforce_spin_symmetry needs enrich_samples (the final solve needs a spin-complete set)"
    rounds_run = config.get('adaptive_sampling') and not config.get('read_from')
    if rounds_run and not config.get('enrich_between_rounds'):
        return "enforce_spin_symmetry needs enrich_between_rounds with adaptive sampling"
    if rounds_run and config.get('adaptive_sampling_scorer') == 'en_bandit_block':
        return "enforce_spin_symmetry is refused with en_bandit_block"
    return None


def en_csf_angle_option_errors_of_config(config):
    """en_csf_angle_options.en_csf_angle_option_errors for a config (recorded or legacy option values mapped to the current
    ones); none for a read_only (post-processing) config, which builds no UCSFs."""
    if config.get('read_only'):
        return []
    try:
        reference = current_en_csf_angle_reference(config.get('en_csf_angle_reference'))
        cap_magnitude = current_en_csf_angle_cap_magnitude(config.get('en_csf_angle_cap_magnitude'))
    except ValueError as error:
        return [str(error)]
    return en_csf_angle_option_errors(
        reference=reference,
        pair_amplitude_source=config.get('pair_amplitude_source', 'mp2'), avo=bool(config.get('avo')),
        no_pairs=bool(config.get('no_pairs')), adaptive_sampling=bool(config.get('adaptive_sampling')),
        enforce_spin_symmetry=bool(config.get('enforce_spin_symmetry')),
        sector_admission_scorer=config.get('sector_admission_scorer'), cap_magnitude=cap_magnitude)


def validate_config(config, n_orbitals, n_electrons):
    """Check if configuration respects molecular constraints."""
    conflict = enforce_spin_symmetry_conflict(config)
    if conflict:
        print(f"Invalid: {conflict}")
        return False
    # Basic range checks
    if not (0 <= config['lowest_mo_csf'] < config['highest_mo_csf'] < n_orbitals):
        print(f"Invalid CSF range: [{config['lowest_mo_csf']}, {config['highest_mo_csf']}] for n_orbitals={n_orbitals}")
        return False
    if not (0 <= config['lowest_mo_ucsf'] < config['highest_mo_ucsf'] < n_orbitals):
        print(f"Invalid UCSF range: [{config['lowest_mo_ucsf']}, {config['highest_mo_ucsf']}] for n_orbitals={n_orbitals}")
        return False
    if config['lowest_mo_csf'] < config['lowest_mo_ucsf']:
        print(f"Invalid range: lowest_mo_csf ({config['lowest_mo_csf']}) < lowest_mo_ucsf ({config['lowest_mo_ucsf']})")
        return False
    if config['highest_mo_csf'] > config['highest_mo_ucsf']:
        print(f"Invalid range: highest_mo_csf ({config['highest_mo_csf']}) > highest_mo_ucsf ({config['highest_mo_ucsf']})")
        return False
    
    # Calculate max unpaired electrons in CSF active space
    n_active_orbitals = config['highest_mo_csf'] - config['lowest_mo_csf'] + 1
    n_electrons_before_active = config['lowest_mo_csf'] * 2
    n_active_electrons = min(n_electrons - n_electrons_before_active, n_active_orbitals * 2)
    max_unpaired = min(n_active_electrons, n_active_orbitals * 2 - n_active_electrons)
    
    if config['max_seniority'] > max_unpaired:
        print(f"Invalid max_seniority: {format_max_seniority(config)} exceeds max unpaired electrons {max_unpaired} in CSF space")
        print("More info: ")
        print(f"n_active_orbitals={n_active_orbitals}")
        print(f"n_orbitals={n_orbitals}")
        print(f"n_electrons={n_electrons}")
        print(f"n_electrons_before_active_space={n_electrons_before_active}")
        print(f"n_active_electrons={n_active_electrons}")
        return False

    # When an explicit seniorities set is used (main.py --seniorities), validate
    # every individual target seniority: main.py only builds singlet CSFs, so
    # each value must be a non-negative even integer within max_unpaired.
    if config.get('seniorities'):
        for s in config['seniorities']:
            if s < 0 or s % 2 != 0:
                print(f"Invalid seniority {s} in seniorities set {config['seniorities']}: "
                      "must be a non-negative even integer (singlet CSFs only)")
                return False
            if s > max_unpaired:
                print(f"Invalid seniority {s} in seniorities set {config['seniorities']}: "
                      f"exceeds max unpaired electrons {max_unpaired} in CSF space")
                return False

    # "en" builds a closed-shell Aufbau reference (build_closed_shell_onvec in
    # utilcsf.py), which requires an even electron count; main.py would reject
    # this deterministically on every replicate/seed, so skip it here instead
    # of burning a subprocess launch per occurrence.
    if config.get('pair_amplitude_source') == 'en' and n_electrons % 2 != 0:
        print(f"Invalid pair_amplitude_source='en': n_electrons={n_electrons} is odd, "
              "but the closed-shell reference it requires needs an even electron count")
        return False

    # "en-csf" re-derives theta per (CSF,i,a) against a high-seniority psi_ref,
    # while --avo already optimises theta variationally per (CSF,pair); main.py
    # rejects the combination, so drop it here rather than burning a subprocess
    # launch on every --avo true,false sweep.
    if config.get('pair_amplitude_source') == 'en-csf' and config.get('avo'):
        print("Invalid combination: pair_amplitude_source='en-csf' with avo=True "
              "(AVO optimises theta variationally; a perturbative theta would only "
              "replace its initial guess)")
        return False

    # psi_ref's sector must be a realisable singlet seniority of the CSF active
    # space, otherwise generate_CASCI_space sys.exit()s deep inside main.py with
    # a bare "Bombing out!". Same shape as the per-seniority check above.
    tref = config.get('theta_ref_seniority')
    if tref is not None:
        if config.get('pair_amplitude_source') != 'en-csf':
            print(f"Invalid theta_ref_seniority={tref}: only applies to "
                  "pair_amplitude_source='en-csf'")
            return False
        if tref < 0 or tref % 2 != 0:
            print(f"Invalid theta_ref_seniority {tref}: must be a non-negative even "
                  "integer (singlet CSFs only)")
            return False
        if tref > max_unpaired:
            print(f"Invalid theta_ref_seniority {tref}: exceeds max unpaired electrons "
                  f"{max_unpaired} in CSF space")
            return False

    # --theta-ref-hf swaps psi_ref for the literal single HF/Aufbau
    # determinant (per_csf_thetas.build_hf_reference_state) instead of
    # diagonalizing a seniority sector -- main.py rejects it outside en-csf,
    # and rejects combining it with theta_ref_seniority (there is no sector
    # to pick once the reference isn't a diagonalized sector).
    if config.get('theta_ref_hf'):
        if config.get('pair_amplitude_source') != 'en-csf':
            print("Invalid theta_ref_hf=True: only applies to pair_amplitude_source='en-csf'")
            return False
        if tref is not None:
            print("Invalid combination: theta_ref_hf=True with theta_ref_seniority set "
                  "(mutually exclusive)")
            return False

    determinant = config.get('theta_ref_determinant')
    if determinant is not None:
        if (config.get('pair_amplitude_source') != 'en-csf' or tref is not None
                or config.get('theta_ref_hf') or config.get('sector_admission_scorer')
                or config.get('seed_reference_determinant') or config.get('no_pairs')):
            print('Invalid theta_ref_determinant: requires fixed-sector en-csf with no other reference')
            return False
        if (n_electrons % 2 or len(determinant) != n_orbitals or set(determinant) - set('2ab0')
                or sum(c in '2a' for c in determinant) != n_electrons // 2
                or sum(c in '2b' for c in determinant) != n_electrons // 2):
            print('Invalid theta_ref_determinant: orbital count or singlet-Ms electron counts do not match')
            return False

    # --supplement-en-by-mp2 restores the old (pre-fix) `pool`-tier fallback
    # (arctan of the plain MP2 pair amplitude) instead of the default
    # theta=0.0 for a (CSF,i,a) with no direct EN signal and no donor either.
    if config.get('supplement_en_by_mp2'):
        if config.get('pair_amplitude_source') != 'en-csf':
            print("Invalid supplement_en_by_mp2=True: only applies to "
                  "pair_amplitude_source='en-csf'")
            return False

    if config.get('adaptive_sampling'):
        # Sector admission (main.py --sector_admission_scorer): scorer and threshold together, and with them the seed
        # sectors (--initial_sectors), which mean nothing without it.
        admission_settings = [k for k in ('sector_admission_scorer', 'sector_admission_threshold') if config.get(k) is not None]
        if len(admission_settings) == 1:
            print(f"Invalid {admission_settings}: sector admission needs both its scorer and its threshold")
            return False
        if bool(admission_settings) != (config.get('initial_sectors') is not None):
            # a seed determinant (main.py --seed_reference_determinant) is the seed of a config without initial sectors
            if not (admission_settings and config.get('seed_reference_determinant') is not None):
                print("Invalid: sector admission and initial_sectors (its seed sectors) go together")
                return False
        if config.get('seed_reference_determinant') is not None and not admission_settings:
            print("Invalid: seed_reference_determinant is the seed of sector admission, which this config does not have")
            return False
        # main.py --seed_reference_name: required with the determinant (its outputs are named by it), refused without it
        if (config.get('seed_reference_determinant') is None) != (config.get('seed_reference_name') is None):
            print("Invalid: seed_reference_determinant and seed_reference_name go together")
            return False
        if config.get('seed_reference_name') is not None:
            errors = seed_reference_name_errors(config['seed_reference_name'])
            if errors:
                print(f"Invalid seed_reference_name {config['seed_reference_name']}: {'; '.join(errors)}")
                return False
        # the en-csf angle options (main.py --en_csf_angle_reference): the same rules as main.py
        for error in en_csf_angle_option_errors_of_config(config):
            print(f"Invalid {error}")
            return False
    # the rounds and shots-per-round policies: the same rules as main.py (a floor with the highest-scored rule, ...)
    for error in round_policy_errors_of_config(config):
        print(f"Invalid {error}")
        return False

    return True


def seed_reference_pairing_errors(determinants: Optional[List[str]], names: Optional[List[str]]) -> None:
    """ValueError unless --seed-reference-name gives one name per --seed-reference-determinant, distinct, each valid."""
    if determinants is None and names is None:
        return
    if determinants is None or names is None or len(determinants) != len(names):
        raise ValueError(f"--seed-reference-name {names} needs one name per --seed-reference-determinant {determinants}, in its order")
    if len(set(determinants)) != len(determinants) or len(set(names)) != len(names):
        raise ValueError(f"--seed-reference-determinant {determinants} and --seed-reference-name {names}: one name per determinant, "
                         "each listed once")
    errors = [f"{name} {error}" for name in names for error in seed_reference_name_errors(name)]
    if errors:
        raise ValueError("--seed-reference-name: " + "; ".join(errors))


def seed_reference_name_pairs_with_its_determinant(config: Dict[str, Any], param_ranges: Dict[str, List[Any]]) -> bool:
    """--seed-reference-name pairs with --seed-reference-determinant by position (build_param_ranges_from_args): only a
    combination of a name with its own determinant is a configuration."""
    names, determinants = param_ranges.get('seed_reference_name'), param_ranges.get('seed_reference_determinant')
    if names is None or determinants is None:
        return True
    return names.index(config['seed_reference_name']) == determinants.index(config['seed_reference_determinant'])


def ends_by_a_threshold(config) -> bool:
    """A config of --rounds-policy until_energy_lowering_below_threshold: main.py gets neither --shots nor --adaptive_n_rounds."""
    return ROUNDS_POLICIES[config.get('rounds_policy') or DEFAULT_ROUNDS_POLICY].stop_reason is not None


def round_policy_errors_of_config(config) -> List[str]:
    """adaptive_round_policies.round_policy_option_errors on a config (main.py's defaults where a key is missing)."""
    if not any(config.get(k) is not None for k in ROUND_POLICY_PARAMS):
        return []
    return round_policy_option_errors(
        rounds_policy=config.get('rounds_policy') or DEFAULT_ROUNDS_POLICY,
        energy_lowering_threshold=config.get('rounds_policy_energy_lowering_threshold'),
        shots_per_round_policy=config.get('shots_per_round_policy') or DEFAULT_SHOTS_PER_ROUND_POLICY,
        fixed_shots=config.get('shots_per_round_policy_fixed_shots'),
        score_floor=config.get('shots_per_round_policy_score_floor'),
        adaptive_sampling=bool(config.get('adaptive_sampling')),
        adaptation=1.0 if config.get('adaptation') is None else float(config['adaptation']),
        first_round_uniform_frac=config.get('first_round_uniform_frac'),
        total_shots_given=config.get('shots') is not None,
        number_of_rounds_given=config.get('adaptive_n_rounds') is not None,
        allocation_scorer=config.get('adaptive_sampling_scorer'),
        sector_admission=config.get('sector_admission_scorer') is not None)


_ADAPTIVE_ONLY_PARAMS = frozenset({
    'adaptive_sampling_scorer',
    'exploration',
    'adaptation',
    'adaptive_n_rounds',
    'en_bandit_window',
    'en_bandit_beta',
    'en_bandit_skip_unfunded',
    'explicit_access_to_qsense_amplitudes',
    'export_round_history',
    'enrich_between_rounds',
    'first_round_uniform_frac',
    'initial_sectors',
    'seed_reference_determinant',
    'seed_reference_name',
    'sector_admission_scorer',
    'sector_admission_threshold',
    'en_csf_angle_reference',
    'en_csf_angle_donor_source',
    *ROUND_POLICY_PARAMS,
})

_ROTATION_ONLY_PARAMS = frozenset({
    'rotation_gradient_method',
    'rotation_max_macro',
})

# Unlike the two sets above -- which are gated on a BOOLEAN flag
# (adaptive_sampling / rotate_orbitals) -- this one is gated on a STRING
# VALUE (pair_amplitude_source == 'en-csf'). main.py rejects
# --theta_ref_seniority outright for any other source, so sweeping it
# alongside mp2 would otherwise generate duplicate-but-failing configs.
_ENCSF_ONLY_PARAMS = frozenset({
    'theta_ref_seniority',
    'theta_ref_hf',
    'theta_ref_determinant',
    'supplement_en_by_mp2',
    'en_csf_angle_cap_magnitude',
})


def generate_parameter_grid(molecule_path, param_ranges, orbene_input: str = None, orbene_source: str = None, cache_dir: str = None) -> List[Dict[str, Any]]:
    """Generate valid parameter combinations for a single molecule."""
    n_orbitals, n_electrons = read_molecule_info(molecule_path)
    
    configs = []
    seen_keys: set = set()
    refused_angle_option_cells = []
    print(f"Configs for molecule {molecule_path.name} (n_orbitals={n_orbitals}, n_electrons={n_electrons}):")
    for values in product(*param_ranges.values()):
        print(f"  Trying combination: {values}")

        config = dict(zip(param_ranges.keys(), values))
        if not seed_reference_name_pairs_with_its_determinant(config, param_ranges):
            continue      # a name and another position's determinant: not a configuration

        # When adaptive_sampling is False, all adaptive-only parameters are
        # irrelevant at runtime (they are never forwarded to main.py).
        # Normalise them to None so that the many Cartesian-product variants
        # that differ only in those fields collapse to a single config.
        if not config.get('adaptive_sampling'):
            for k in _ADAPTIVE_ONLY_PARAMS:
                if k in config:
                    config[k] = None

        # Same normalisation for rotation-only parameters: irrelevant (never
        # forwarded to main.py) when rotate_orbitals is False.
        if not config.get('rotate_orbitals'):
            for k in _ROTATION_ONLY_PARAMS:
                if k in config:
                    config[k] = None

        # ... and for the en-csf-only parameters, keyed on a string value
        # rather than a bool.
        if config.get('pair_amplitude_source') != 'en-csf':
            for k in _ENCSF_ONLY_PARAMS:
                if k in config:
                    config[k] = None

        # Expand csf_active_space tuple into individual keys so the rest of the
        # pipeline (validate_config, run_single_experiment, …) always works with
        # the flat lowest_mo_csf / highest_mo_csf fields.
        if 'csf_active_space' in config:
            lo, hi = config.pop('csf_active_space')
            config['lowest_mo_csf'] = lo
            config['highest_mo_csf'] = hi

        # When an explicit seniorities set (main.py --seniorities) is used instead
        # of a max_seniority sweep, 'max_seniority' is a [None] placeholder in
        # param_ranges. Derive a real value here purely for validate_config/
        # naming/display — main.py itself ignores --max_seniority once
        # --seniorities is forwarded.
        if config.get('seniorities'):
            config['max_seniority'] = max(config['seniorities'])

        # Store absolute path to avoid issues when loading from different working directories
        config['input_molecule'] = str(molecule_path.absolute())
        if orbene_input is not None:
            config['orbene_input'] = str(orbene_input)
        if orbene_source is not None:
            config['orbene_source'] = str(orbene_source)
        if cache_dir is not None:
            config['cache_dir'] = str(cache_dir)
        # the pi/4 cap rule of the main.py this driver runs (en_csf_angle_options; bug ledger O-31): records without it were
        # made under an older rule, so config_to_key keeps them apart
        if config.get('pair_amplitude_source') == 'en-csf':
            config['en_csf_angle_cap'] = EN_CSF_ANGLE_CAP
        # likewise the donor source of psi_0-referenced angles: main.py's option until 2026-11-18, since then the sectors
        # admitted in the round (sector_states_at_admission). Recorded as the records made while it was an option hold it.
        reference = EN_CSF_ANGLE_REFERENCES.get(config.get('en_csf_angle_reference'))
        if reference is not None and reference.rebuilds_candidates_each_admission_round:
            config['en_csf_angle_donor_source'] = EN_CSF_ANGLE_DONOR_SOURCE_OF_STATES_BUILT_AT_ADMISSION

        # Deduplicate: skip configs whose effective key was already added
        # (can happen after normalising adaptive params above).
        dedup_key = tuple(sorted(config.items()))
        if dedup_key in seen_keys:
            continue
        seen_keys.add(dedup_key)

        angle_option_errors = en_csf_angle_option_errors_of_config(config)
        if angle_option_errors:
            refused_angle_option_cells.append((config, angle_option_errors))
            print(f"Invalid {'; '.join(angle_option_errors)}")
            continue
        if validate_config(config, n_orbitals, n_electrons):
            configs.append(config)

    # A cross product of the angle options (or with the knobs they need) drops some cells, like any other invalid
    # combination; but a requested angle-option value that no cell can use is a misdeclared arm, which must not run
    # nothing and exit 0.
    # a requested value must be a current one: a legacy value (records of runs before 2026-10-20) names another cap rule
    legacy = [(key, value) for key, current in (('en_csf_angle_reference', EN_CSF_ANGLE_REFERENCES),)
              for value in param_ranges.get(key, []) if value is not None and value not in current]
    if legacy:
        sys.exit(f"requested en-csf angle option values {legacy} are not current ones ({sorted(EN_CSF_ANGLE_REFERENCES)}; "
                 "legacy values are read from records only)")
    unusable = [(key, value) for key in ('en_csf_angle_reference',)
                for value in param_ranges.get(key, []) if value is not None
                if not any(config.get(key) == value for config in configs)]
    if unusable:
        for key, value in unusable:
            errors = sorted({e for config, cell_errors in refused_angle_option_cells if config.get(key) == value
                             for e in cell_errors})
            print(f"ERROR: no cell can run {key}={value}: {'; '.join(errors) or 'every cell is invalid'}")
        sys.exit(f"{len(unusable)} requested en-csf angle option value(s) cannot run in any cell; nothing was run")
    return configs


def generate_parameter_grid_multi_molecule(molecule_input: Union[str, List[str]], param_ranges: Dict[str, List[Any]], orbene_input: str = None, orbene_source: str = None, cache_dir: str = None) -> List[Dict[str, Any]]:
    """
    Generate valid parameter combinations across multiple molecules.
    
    Args:
        molecule_input: Either a single molecule path, a directory with FCIDUMP files, or a list of paths
        param_ranges: Dictionary of parameter names to lists of values to try
    
    Returns:
        List of configuration dictionaries, each with 'input_molecule' field
    """
    molecule_paths = discover_molecule_paths(molecule_input)
    
    if not molecule_paths:
        raise ValueError("No molecule files found!")
    
    all_configs = []
    
    print(f"\n{'='*60}")
    print(f"Generating parameter grid for {len(molecule_paths)} molecule(s)...")
    print(f"{'='*60}\n")
    
    for mol_path in molecule_paths:
        print(f"Processing molecule: {mol_path.name}")
        try:
            print(f"  Reading molecule info...")
            configs = generate_parameter_grid(mol_path, param_ranges, orbene_input=orbene_input, orbene_source=orbene_source, cache_dir=cache_dir)
            all_configs.extend(configs)
            print(f"  Generated {len(configs)} valid configurations")
        except Exception as e:
            print(f"  Error processing {mol_path.name}: {e}")
            continue
    
    print(f"\n{'='*60}")
    print(f"Total configurations across all molecules: {len(all_configs)}")
    print(f"{'='*60}\n")
    
    return all_configs


def parse_energy_from_stdout(stdout: str) -> float:
    """Extract energy from stdout, returns None if not found."""
    try:
        return float(stdout.splitlines()[-1])
    except (ValueError, IndexError):
        return None


def parse_csfs_from_stdout(stdout: str) -> int:
    """Extract number of CSFs from stdout.

    generate_CASCI_space (utilcsf.py) prints "Total # of CSF states: {n}" on
    EVERY call, not just the main run's -- pair_amplitude_source="en-csf"
    calls it again internally per donor seniority while building its donor
    table (per_csf_thetas.build_donor_theta_table), so a run's stdout can
    contain several such lines. The main CSF space is always generated
    first, chronologically before any of that internal per-CSF-theta work,
    so the FIRST occurrence is the one that matches the actual sampled CSF
    space; the LAST occurrence used to be picked instead, which for en-csf
    silently reported the size of whichever donor seniority happened to be
    processed last.
    """
    if "Total # of CSF states:" in stdout:
        try:
            return int(stdout.split("Total # of CSF states:")[1].splitlines()[0].strip())
        except (ValueError, IndexError):
            pass
    return None


def parse_sds_from_stdout(stdout: str, marker: str = "===== unique SDs ======") -> tuple:
    """Extract SD seniority-breakdown info from stdout for the given section marker.

    main.py prints two such blocks when --enrich_samples is set: an
    unconditional pre-enrichment one ("===== unique SDs (pre-enrichment) ======",
    the composition check_and_enrich_ucsf's combinatorial cost actually
    depends on) and the always-present final/post-enrichment one
    ("===== unique SDs ======", this function's default marker).
    """
    full_info = ""
    total_pre = None

    if marker in stdout:
        try:
            start = stdout.find(marker) + len(marker)
            end = stdout.find("="*20, start)
            full_info = stdout[start:end].strip()
            total_pre = full_info.split("Total")[-1].strip()
        except (ValueError, IndexError):
            pass

    return full_info, total_pre

def parse_filter_reduction_from_stdout(stdout: str) -> Optional[Tuple[int, int]]:
    """Return (n_total, n_kept) from the [filter] line, or None if absent."""
    import re
    match = re.search(r"\[filter\]\s+(\d+)\s+SDs read\s+→\s+(\d+)\s+kept", stdout)
    if match:
        return int(match.group(1)), int(match.group(2))
    return None


_SPIN_RE = re.compile(
    r"\[SPIN\]\s+<S\^2>=([\-\d.eE+]+)\s+2S\+1=([\-\d.eE+]+)\s+<Sz>=([\-\d.eE+]+)"
)


def parse_spin_info_from_stderr(stderr: str) -> Optional[Dict[str, Any]]:
    """Extract main.py's [SPIN] <S^2>/2S+1/<Sz> summary (of the state diagonalized
    in the sampled subspace) from stderr. main.py prints this line after every
    successful diagonalization (both the pyci and --split_spins paths). None when
    the line is absent: a run that never diagonalized (e.g. --sample_only), or an
    older record whose large active space printed "[SPIN] skipped".
    """
    match = _SPIN_RE.search(stderr)
    if not match:
        return None
    return {
        'S2': float(match.group(1)),
        'multiplicity': float(match.group(2)),
        'Sz': float(match.group(3)),
    }


_NEAR_DEGENERATE_MP2_RE = re.compile(
    r"near-degenerate MP2 pair i=(\d+) a=(\d+) "
    r"deltaE=([\-\d.eE+]+) thrsh=([\-\d.eE+]+) "
    r"ampld_raw=([\-\d.eE+]+) ampld_clipped=([\-\d.eE+]+)"
)


_THETA_RE = re.compile(
    r"\[THETA\]\s+direct=(\d+)\s+donor=(\d+)\s+pool=(\d+)\s+discarded=(\d+)\s+"
    r"(?:ref_sen=(-?\d+)\s+ref_ndets=(\d+)\s+E_ref=(-?[\d.eE+-]+)|ref=(\w+))\s+source=(\w+)"
    r"(?:\s+intruders_direct=(\d+|unrecorded)\s+intruders_donor=(\d+|unrecorded))?"
    r"(?:\s+capped=(\d+|unrecorded))?"
    r"(?:\s+donors=(\w+))?"
)
# main.py --seed_reference_determinant: the seed determinant, its name, its sector and the seed state's support
_SEED_RE = re.compile(
    r"^\[SEED\] reference_determinant=(?P<reference_determinant>[2ab0]+) name=(?P<name>\w+) seniority=(?P<seniority>\d+)"
    r" sector=(?P<sector>\S+) seed_state_ndets=(?P<seed_state_ndets>\d+) selected_pairs=(?P<selected_pairs>\d+)\s*$", re.M)
# main.py --en_csf_angle_reference previous_round_psi0: one line per admission round, the rebuilt angles' tiers
_THETA_REBUILD_RE = re.compile(
    r"\[THETA_REBUILD\]\s+round=(\d+)\s+rebuilt=(\d+)\s+direct=(\d+)\s+donor=(\d+)\s+discarded=(\d+)"
    r"\s+capped=(\d+)\s+cache=(\w+)"
)


def parse_seed_info_from_stderr(stderr: str) -> Optional[Dict[str, Any]]:
    """main.py's [SEED] line (--seed_reference_determinant): the determinant, its name, its seniority and sector uid, the seed
    state's determinants and selected pairs. None without the line."""
    matches = list(_SEED_RE.finditer(stderr or ""))
    if not matches:
        return None
    seed = matches[-1].groupdict()
    return {**seed, **{k: int(seed[k]) for k in ('seniority', 'seed_state_ndets', 'selected_pairs')}}


def parse_theta_tiers_from_stderr(stderr: str) -> Optional[Dict[str, Any]]:
    """Extract the per-CSF-theta tier split emitted by per_csf_thetas.py.

    Only en-csf runs emit this line, so every other source returns None (the
    caller stores null). The last match wins, mirroring parse_spin_info_from_stderr.

    Why this is recorded per config rather than left in the CSVs: shots/seed/
    split_spins do not affect UCSF content, so in a real grid only the first
    config computes UCSFs and the rest hit cache. main.py re-emits the line
    from the cache manifest with source="cache", so every row carries the
    split -- and `source` separates recomputed runs from reused ones.
    """
    matches = list(_THETA_RE.finditer(stderr or ""))
    if not matches:
        return None
    (direct, donor, pool, discarded,
     ref_sen, ref_ndets, e_ref, reference, source, intruders_direct, intruders_donor, capped, donors) = matches[-1].groups()
    total = int(direct) + int(donor) + int(pool) + int(discarded)
    return {
        'direct': int(direct), 'donor': int(donor), 'pool': int(pool),
        'discarded': int(discarded),
        'total': total,
        'donor_fraction': (int(donor) / total) if total else None,
        # a seed with no selected pair builds no reference (main.py seed_selection_and_reference): ref=not_built_no_seed_pair
        'ref_sen': int(ref_sen) if ref_sen is not None else None, 'ref_ndets': int(ref_ndets) if ref_ndets is not None else None,
        'E_ref': float(e_ref) if e_ref is not None else None, 'source': source,
        **({'reference': reference} if reference is not None else {}),
        # the seed's angles under sector admission borrow from the seed states only (donors=seed_states)
        **({'donors': donors} if donors is not None else {}),
        # angles fed by an intruder denominator (per_csf_thetas.intruder_coefficients); None when unrecorded
        'intruders_direct': int(intruders_direct) if intruders_direct not in (None, 'unrecorded') else None,
        'intruders_donor': int(intruders_donor) if intruders_donor not in (None, 'unrecorded') else None,
        # angles above pi/4 before the cap (every angle is capped since 2026-10-20); None when unrecorded
        'capped': int(capped) if capped not in (None, 'unrecorded') else None,
    }


def parse_rebuilt_theta_tiers_from_stderr(stderr: str) -> Optional[List[Dict[str, Any]]]:
    """The [THETA_REBUILD] lines (main.py, psi_0-referenced angles): one dict per admission round with a rebuild, or None
    when there are none. The [THETA] record (theta_tiers) describes the round-1 angles only."""
    rows = [{'round': int(r), 'rebuilt': int(n), 'direct': int(d), 'donor': int(o), 'discarded': int(x), 'capped': int(c),
             'cache': cache}
            for r, n, d, o, x, c, cache in _THETA_REBUILD_RE.findall(stderr or "")]
    return rows or None


def parse_near_degenerate_mp2_warnings_from_stdout(stdout: str) -> List[Dict[str, Any]]:
    """Return one dict per near-degenerate MP2 pair warning found in stdout.

    These warnings come from utilcsf.py's prepare_mp2_amplitudes_actmo, which
    clips the MP2 amplitude for orbital pairs with a small-but-nonzero energy
    gap (see near_degenerate_thrsh there) instead of letting a near-zero
    denominator blow up the amplitude unbounded.
    """
    warnings_found = []
    for match in _NEAR_DEGENERATE_MP2_RE.finditer(stdout):
        i, a, delta_e, thrsh, ampld_raw, ampld_clipped = match.groups()
        warnings_found.append({
            'i': int(i), 'a': int(a),
            'deltaE': float(delta_e), 'threshold': float(thrsh),
            'ampld_raw': float(ampld_raw), 'ampld_clipped': float(ampld_clipped),
        })
    return warnings_found


def parse_split_spins_from_stdout(stdout: str) -> tuple:
    """Extract split-spins information from stdout."""
    unique_single = "N/A"
    total_post = "N/A"
    
    if "unique single-spin SDs" in stdout:
        try:
            start = stdout.find("unique single-spin SDs") + len("unique single-spin SDs")
            end = stdout.find("Total", start)
            unique_single = stdout[start:end].strip()
            
            start2 = stdout.find("Total", stdout.find("unique single-spin SDs")) + len("Total")
            end2 = stdout.find("*"*20, stdout.find("unique single-spin SDs"))
            total_post = stdout[start2:end2].strip()
        except (ValueError, IndexError):
            pass
    
    return unique_single, total_post


def run_single_experiment(config: Dict[str, Any], results_dir: Optional[str] = None, timeout_s: Optional[float] = 86_400) -> Dict[str, Any]:
    """Run a single experiment with given configuration.
    
    Args:
        config: Configuration dictionary
        results_dir: Directory where sampled SD files should be saved (optional)
        timeout_s: Timeout specification for the experiment in seconds (optional)
    """
    cmd, unique_id_for_this_run = main_command(config, results_dir)
    workspace_dir = Path(__file__).resolve().parent.parent
    start_time = time.time()
    print(f"Running command: {' '.join(cmd)}\n")

    try:
        result = subprocess.run(cmd, capture_output=True, text=True, cwd=workspace_dir, timeout=timeout_s)
        return record_of_run(config, result.returncode, result.stdout, result.stderr, time.time() - start_time,
                             f'sampled_sds_{unique_id_for_this_run}.txt' if config.get('sample_only') else None,
                             unique_id_for_this_run)
    except Exception as e:
        return {
            'config': config, 
            'status': 'error', 
            'error': str(e),
            'execution_time': time.time() - start_time
        }


# the studies (results directories or molecules) already warned about an undeclared pair order, once per process
_UNDECLARED_PAIR_ORDER_WARNED: Set[str] = set()


def warn_once_about_an_undeclared_pair_order(study: str) -> None:
    """One stderr warning per ``study`` whose runs declare no UCSF pair order and so get the energy loop's (behaviour unchanged)."""
    if study in _UNDECLARED_PAIR_ORDER_WARNED:
        return
    _UNDECLARED_PAIR_ORDER_WARNED.add(study)
    print(f"WARNING: {study}: no --ucsf-pair-excitation-order declared; the runs fall back to "
          f"{SELECT_IA_PAIRS_ENERGY_LOOP_ORDER}, the dense energy-loop order (review 2026-12-04, D5). Every study declares "
          "its pair order.", file=sys.stderr)


def main_command(config: Dict[str, Any], results_dir: Optional[str] = None) -> Tuple[List[str], str]:
    """The main.py command line of ``config`` and the run's unique id (it names the sample file of a sample-only call)."""

    # Use absolute path to workspace and main.py
    # The workspace root is the parent directory of 'experiments'
    script_dir = Path(__file__).resolve().parent  # /workspace/experiments
    workspace_dir = script_dir.parent  # /workspace
    main_py_path = workspace_dir / "main.py"

    # Verify main.py exists
    if not main_py_path.exists():
        raise FileNotFoundError(f"main.py not found at expected location: {main_py_path}")

    # Convert molecule path to absolute for execution
    molecule_path = Path(config['input_molecule'])
    if not molecule_path.is_absolute():
        molecule_path = workspace_dir / molecule_path
    molecule_path = molecule_path.resolve()



    sen_tag = (
        '-'.join(str(s) for s in config['seniorities']) if config.get('seniorities')
        else str(config['max_seniority'])
    )
    unique_id_for_this_run = (f"{molecule_path.stem}_csf{config['lowest_mo_csf']}-{config['highest_mo_csf']}"
                              + f"_ucsf{config['lowest_mo_ucsf']}-{config['highest_mo_ucsf']}_sen{sen_tag}"
                              + f"_shots{shots_tag_of_config(config)}_avo{config.get('avo', False)}"
                              + f"_amp{config.get('pair_amplitude_source', 'mp2')}")
    if config.get('theta_ref_seniority') is not None:
        unique_id_for_this_run += f"_tref{config['theta_ref_seniority']}"
    if config.get('theta_ref_hf'):
        unique_id_for_this_run += "_trefhf"
    if config.get('theta_ref_determinant'):
        unique_id_for_this_run += f"_trefdet{config['theta_ref_determinant']}"
    if config.get('supplement_en_by_mp2'):
        unique_id_for_this_run += "_suppmp2"
    if 'seed' in config and config['seed'] is not None:
        unique_id_for_this_run += f"_seed{config['seed']}"
    if config.get("sample_only"):
        unique_id_for_this_run += "_sampleonly"
        if config.get("adaptive_sampling"):
            unique_id_for_this_run += f"_scorer{config.get('adaptive_sampling_scorer', 'diagonal')}"
    else:
        unique_id_for_this_run += f"split_spins{config.get('split_spins', False)}_complete_CSFs{config.get('enrich_samples', False)}"
    if config.get('rotate_orbitals'):
        unique_id_for_this_run += f"_rot{config.get('rotation_gradient_method', 'fd')}mm{config.get('rotation_max_macro', 1)}"
    unique_id_for_this_run += f"_{uuid.uuid4().hex[:8]}"  # Ensure uniqueness

    cmd = [
        sys.executable, str(main_py_path), str(molecule_path),
        str(config['lowest_mo_csf']), str(config['highest_mo_csf']),
        str(config['lowest_mo_ucsf']), str(config['highest_mo_ucsf']),
        '--mp2_ampld_thrsh', str(config.get('mp2_ampld_thrsh', 0.0)),
        *([] if ends_by_a_threshold(config) else ['--shots', str(config.get('shots', 1000))]),
        '--max_seniority', str(config.get('max_seniority', 4)),
        '--nparal', str(config.get('nparal', 2)),
    ]

    # Explicit seniority targets (main.py --seniorities) override --max_seniority's
    # contiguous 0..max_seniority range: only the requested seniorities are ever
    # generated, e.g. seniority 10 alone without also generating 0, 2, 4, 6, 8.
    if config.get('seniorities'):
        cmd.extend(['--seniorities', ','.join(str(s) for s in config['seniorities'])])

    # Add orbital energies sidecar if specified
    if config.get('orbene_input') is not None:
        cmd.extend(['--mo_energy_file', str(config['orbene_input'])])
    if config.get('orbene_source') and config['orbene_source'] != 'auto':
        cmd.extend(['--orbene_source', str(config['orbene_source'])])
    if config.get('pair_amplitude_source') and config['pair_amplitude_source'] != 'mp2':
        cmd.extend(['--pair_amplitude_source', str(config['pair_amplitude_source'])])
    # main.py resolves an omitted --theta_ref_seniority to the active space's
    # maximum attainable seniority, so 'auto'/None is forwarded as absence.
    if (config.get('pair_amplitude_source') == 'en-csf'
            and config.get('theta_ref_seniority') not in (None, 'auto')):
        cmd.extend(['--theta_ref_seniority', str(config['theta_ref_seniority'])])
    if config.get('theta_ref_determinant') is not None:
        cmd.extend(['--theta_ref_determinant', config['theta_ref_determinant']])
    if config.get('eigensolver_tol') is not None:
        cmd.extend(['--eigensolver_tol', str(config['eigensolver_tol'])])
    if config.get('csf_span_weight_threshold') is not None:
        cmd.extend(['--csf_span_weight_threshold', str(config['csf_span_weight_threshold'])])
    if config.get('residual_couplings_kept_across_rounds_gib') is not None:
        cmd.extend(['--residual_couplings_kept_across_rounds_gib', str(config['residual_couplings_kept_across_rounds_gib'])])

    # Forward the CSF/UCSF generation cache dir, if configured (see
    # csf_ucsf_cache.py) — lets identical (molecule, active-space, seniority,
    # mp2_ampld_thrsh, avo, pair_amplitude_source) combinations be generated
    # once and reused across the many subprocess invocations that only vary
    # shots/seed/split_spins/enrich_samples/allocation-mode, none of which
    # affect CSF/UCSF content.
    if config.get('cache_dir'):
        cmd.extend(['--cache_dir', str(config['cache_dir'])])

    # Add seed if specified
    if 'seed' in config and config['seed'] is not None:
        cmd.extend(['--seed', str(config['seed'])])

    flag_map = [
        ('no_pairs', '--no_pairs'),
        ('split_spins', '--split_spins'),
        ('enrich_samples', '--enrich_samples'),
        ('avo', '--avo'),
        ('export_allocation', '--export_allocation'),
        ('export_round_history', '--export_round_history'),
        ('export_pair_amplitudes', '--export_pair_amplitudes'),
        ('export_subspace_ground_states', '--export_subspace_ground_states'),
        ('adaptive_sampling', '--adaptive_sampling'),
        ('rotate_orbitals', '--rotate_orbitals'),
        ('theta_ref_hf', '--theta_ref_hf'),
        ('supplement_en_by_mp2', '--supplement_en_by_mp2'),
        ('per_state_seeding', '--per_state_seeding'),
        ('flat_sampling_within_each_state', '--flat_sampling_within_each_state'),
        ('enforce_spin_symmetry', '--enforce_spin_symmetry'),
        ('build_the_ucsf_cache_entry_only', '--build_the_ucsf_cache_entry_only'),
    ]
    cmd.extend([flag for key, flag in flag_map if config.get(key)])
    # not for read_only, which builds no UCSFs (post-processing records carry the sample record's value)
    cap_magnitude = current_en_csf_angle_cap_magnitude(config.get('en_csf_angle_cap_magnitude'))
    if not config.get('read_only') and cap_magnitude != DEFAULT_EN_CSF_ANGLE_CAP_MAGNITUDE:
        cmd.extend(['--en_csf_angle_cap_magnitude', cap_magnitude])
    # likewise the pair order and its seed (read_only builds no UCSFs)
    if not config.get('read_only'):
        # always passed: no order means the energy loop's (what every record without one ran), and main.py's default is
        # fermi_level_distance since 2026-11-19
        if not config.get('ucsf_pair_excitation_order') and not config.get('no_pairs'):
            warn_once_about_an_undeclared_pair_order(results_dir or str(molecule_path))
        cmd.extend(['--ucsf_pair_excitation_order', str(config.get('ucsf_pair_excitation_order') or SELECT_IA_PAIRS_ENERGY_LOOP_ORDER)])
        if config.get('ucsf_pair_excitation_order_seed') is not None:
            cmd.extend(['--ucsf_pair_excitation_order_seed', str(config['ucsf_pair_excitation_order_seed'])])

    if config.get('adaptive_sampling'):
        if config.get('adaptive_sampling_scorer') is not None:
            cmd.extend(['--adaptive_sampling_scorer', str(config['adaptive_sampling_scorer'])])
        if config.get('exploration') is not None:
            cmd.extend(['--exploration', str(config['exploration'])])
        if config.get('adaptation') is not None:
            cmd.extend(['--adaptation', str(config['adaptation'])])
        if config.get('adaptive_n_rounds') is not None:
            cmd.extend(['--adaptive_n_rounds', str(config['adaptive_n_rounds'])])
        for key in ROUND_POLICY_PARAMS:
            if config.get(key) is not None:
                cmd.extend([f'--{key}', str(config[key])])
        if config.get('adaptive_sampling_scorer') in ('en_bandit_loo', 'en_bandit_block', 'en_bandit_loo_goodturing'):
            if config.get('en_bandit_window') is not None:
                cmd.extend(['--en_bandit_window', str(config['en_bandit_window'])])
            if config.get('en_bandit_beta') is not None:
                cmd.extend(['--en_bandit_beta', str(config['en_bandit_beta'])])
            if config.get('en_bandit_skip_unfunded'):
                cmd.append('--en_bandit_skip_unfunded')
        if (config.get('adaptive_sampling_scorer') in SCORERS_WITH_AMPLITUDE_ACCESS
                and config.get('explicit_access_to_qsense_amplitudes') is False):
            cmd.append('--no_explicit_access_to_qsense_amplitudes')
        if config.get('enrich_between_rounds'):
            cmd.append('--enrich_between_rounds')
        if config.get('first_round_uniform_frac') is not None:
            cmd.extend(['--first_round_uniform_frac', str(config['first_round_uniform_frac'])])
        # Not forwarded: the growth schedule and the donor source in the configs of samples drawn until 2026-11-17
        # (gradual_sector_growth, sector_step, en_csf_angle_donor_source), which main.py no longer has; such a config
        # reaches here only to post-process its sample (read_only).
        if config.get('initial_sectors') is not None:
            cmd.extend(['--initial_sectors', str(config['initial_sectors'])])
        if config.get('seed_reference_determinant') is not None:
            cmd.extend(['--seed_reference_determinant', str(config['seed_reference_determinant'])])
        if config.get('seed_reference_name') is not None:
            cmd.extend(['--seed_reference_name', str(config['seed_reference_name'])])
        if config.get('sector_admission_scorer') is not None:
            cmd.extend(['--sector_admission_scorer', str(config['sector_admission_scorer'])])
        if config.get('sector_admission_threshold') is not None:
            cmd.extend(['--sector_admission_threshold', str(config['sector_admission_threshold'])])
        # not for read_only: no UCSFs are built there, and legacy sample records carry retired values main.py refuses
        if not config.get('read_only'):
            reference = current_en_csf_angle_reference(config.get('en_csf_angle_reference'))
            if reference != DEFAULT_EN_CSF_ANGLE_REFERENCE:
                cmd.extend(['--en_csf_angle_reference', reference])

    if config.get('rotate_orbitals'):
        if config.get('rotation_gradient_method') is not None:
            cmd.extend(['--rotation_gradient_method', str(config['rotation_gradient_method'])])
        if config.get('rotation_max_macro') is not None:
            cmd.extend(['--rotation_max_macro', str(config['rotation_max_macro'])])
        if results_dir:
            cmd.extend(['--rotation_output_dir', str(results_dir)])
        if config.get('rotation_engine') is not None:
            cmd.extend(['--rotation_engine', str(config['rotation_engine'])])
        # one run's files (driver --rotation-checkpoint / --rotation-resume-from, one rotated call only)
        if config.get('rotation_checkpoint') is not None:
            cmd.extend(['--rotation_checkpoint', str(config['rotation_checkpoint'])])
        if config.get('rotation_resume_from') is not None:
            cmd.extend(['--rotation_resume_from', str(config['rotation_resume_from'])])

    if (config.get('export_allocation') or config.get('export_round_history')
            or config.get('export_pair_amplitudes') or config.get('export_subspace_ground_states')) and results_dir:
        cmd.extend(['--output_dir', str(results_dir)])

    if config.get('sample_only'):
        if results_dir:
            sample_output_path = Path(results_dir) / f'sampled_sds_{unique_id_for_this_run}.txt'
        else:
            sample_output_path = Path(f'sampled_sds_{unique_id_for_this_run}.txt')
        cmd.extend(['--sample_only', '--sample_output', str(sample_output_path)])

    if config.get('read_only'):
        cmd.append('--read_only')
    if config.get('read_from'):
        cmd.extend(['--read_from', str(config['read_from'])])

    return cmd, unique_id_for_this_run


def with_one_runs_rotation_files(configs: List[Dict[str, Any]], checkpoint: Optional[str], resume_from: Optional[str],
                                 n_replicates: int) -> List[Dict[str, Any]]:
    """``configs`` with the driver's --rotation-checkpoint / --rotation-resume-from put in the config of the one rotated run
    (main_command forwards them to main.py). These name one run's files, so they are refused for a call that would make
    several rotated main.py calls (several configs or replicates) or none. Not in config_to_key: a resumed run completes
    the same cell."""
    if checkpoint is None and resume_from is None:
        return configs
    rotated = [c for c in configs if c.get('rotate_orbitals')]
    if len(rotated) != 1 or len(configs) != 1 or n_replicates != 1:
        raise SystemExit(f"--rotation-checkpoint/--rotation-resume-from name one run's files, but this call has "
                         f"{len(configs)} config(s), {len(rotated)} rotated, and {n_replicates} replicate(s); restrict it "
                         "to one rotated run (e.g. one_run_pp.py)")
    # absolute: main.py runs in the repository root, not in the caller's directory
    extra = {k: str(Path(v).resolve()) for k, v in (('rotation_checkpoint', checkpoint), ('rotation_resume_from', resume_from))
             if v is not None}
    return [{**configs[0], **extra}]


def shots_tag_of_config(config) -> str:
    """main.py's ``_shots`` token of a config: N, or the score-driven rule and its fixed shots (adaptive_round_policies.shots_file_tag)."""
    return shots_file_tag(config.get('shots'), config.get('shots_per_round_policy') or DEFAULT_SHOTS_PER_ROUND_POLICY,
                          config.get('shots_per_round_policy_fixed_shots'), config.get('shots_per_round_policy_score_floor'))


_ROUNDS_LINE = re.compile(r"^\[ROUNDS\] rounds=(?P<rounds>\d+) shots=(?P<shots>\d+) stop=(?P<stop>\S+)\s*$", re.M)


def parse_rounds_info_from_stderr(stderr: str) -> Optional[Dict[str, Any]]:
    """main.py's ``[ROUNDS] rounds=<R> shots=<shots> stop=<reason>`` line of an adaptive sampling call (2026-11-19): the rounds of its
    round summary, the shots it drew and why it ended (``None``: it ran its --adaptive_n_rounds). The last such line, or None."""
    matches = list(_ROUNDS_LINE.finditer(stderr or ""))
    if not matches:
        return None
    last = matches[-1]
    return {'rounds': int(last['rounds']), 'shots': int(last['shots']), 'stop': None if last['stop'] == 'None' else last['stop']}


def record_of_run(config: Dict[str, Any], returncode: int, stdout: str, stderr: str, execution_time: float,
                  sds_file: Optional[str], unique_id_for_this_run: str = '') -> Dict[str, Any]:
    """The JSONL record of one finished main.py call of ``config``, from its return code, stdout and stderr (also for a call made
    outside this driver, from its saved output): status, energy, parsed diagnostics and ``stderr``; ``sds_file``, the sample file
    a sample-only call wrote."""
    success = returncode == 0
    energy = parse_energy_from_stdout(stdout) if success and not config.get('sample_only') else None
    num_csfs = parse_csfs_from_stdout(stdout) if success else None
    full_info_sds, total_sds_pre = parse_sds_from_stdout(stdout) if success else ("", None)
    full_info_sds_pre_enrichment, total_sds_pre_enrichment = (
        parse_sds_from_stdout(stdout, marker="===== unique SDs (pre-enrichment) ======")
        if success else ("", None)
    )
    filter_reduction = parse_filter_reduction_from_stdout(stdout) if success else None
    near_degenerate_mp2_warnings = parse_near_degenerate_mp2_warnings_from_stdout(stdout)
    if near_degenerate_mp2_warnings:
        print(f"WARNING: {len(near_degenerate_mp2_warnings)} near-degenerate MP2 pair(s) "
              f"clipped in this run (config: {unique_id_for_this_run})")

    unique_single_spin, total_sds_post = (
        parse_split_spins_from_stdout(stdout)
        if success and config.get('split_spins') and not config.get('sample_only')
        else ("N/A", "N/A")
    )

    rotation_info = (
        parse_rotation_info_from_stderr(stderr)
        if success and config.get('rotate_orbitals')
        else None
    )

    spin_info = parse_spin_info_from_stderr(stderr) if success else None
    theta_tiers = parse_theta_tiers_from_stderr(stderr) if success else None
    theta_tiers_rebuilt = parse_rebuilt_theta_tiers_from_stderr(stderr) if success else None
    rounds_info = parse_rounds_info_from_stderr(stderr) if success else None
    seed_info = parse_seed_info_from_stderr(stderr) if success else None

    return {
        'config': config,
        'status': 'success' if success else 'failed',
        'returncode': returncode,
        'calculated_ground_state_energy': energy,
        'execution_time': execution_time,
        'num CSFs': num_csfs,
        'full info SDs': full_info_sds,
        'Total SDs (pre-split-spins)': total_sds_pre,
        'full info SDs (pre-enrichment)': full_info_sds_pre_enrichment,
        'Total SDs (pre-enrichment)': total_sds_pre_enrichment,
        'SDs before filter': filter_reduction[0] if filter_reduction else None,
        'SDs after filter': filter_reduction[1] if filter_reduction else None,
        'unique single-spin SDs': unique_single_spin,
        'Total SDs (post-split-spins)': total_sds_post,
        'near_degenerate_mp2_warnings': near_degenerate_mp2_warnings,
        'rotation_info': rotation_info,
        'spin_info': spin_info,
        'theta_tiers': theta_tiers,
        'theta_tiers_rebuilt': theta_tiers_rebuilt,
        'rounds_info': rounds_info,
        # only a run with a seed determinant has the key, so every other record keeps its fields
        **({'seed_info': seed_info} if seed_info is not None else {}),
        'stderr': stderr,
        'associated SDs file': sds_file
    }

def format_error_output(result: Dict[str, Any]) -> Dict[str, Any]:
    """Format error output for readability."""
    if result['status'] == 'success':
        return result
    
    cfg = result['config']
    formatted = {
        'status': result['status'],
        'config_summary': {
            'molecule': Path(cfg['input_molecule']).name,
            'CSF_range': f"[{cfg['lowest_mo_csf']}-{cfg['highest_mo_csf']}]",
            'UCSF_range': f"[{cfg['lowest_mo_ucsf']}-{cfg['highest_mo_ucsf']}]",
            'seniority': format_max_seniority(cfg),
            'shots': cfg['shots'],
            'mp2_ampld_thrsh': cfg.get('mp2_ampld_thrsh', 0.0),
            'pair_amplitude_source': cfg.get('pair_amplitude_source', 'mp2'),
            'theta_ref_seniority': cfg.get('theta_ref_seniority'),
            'theta_ref_determinant': cfg.get('theta_ref_determinant'),
            'options': {k: v for k, v in cfg.items() if k in ['no_pairs', 'split_spins', 'enrich_samples', 'avo'] and v}
        }
    }
    
    if 'execution_time' in result:
        formatted['execution_time'] = f"{result['execution_time']:.2f}s"
    if 'error' in result:
        formatted['error'] = result['error']
    if 'returncode' in result and result['returncode'] != 0:
        formatted['returncode'] = result['returncode']
    
    # Handle stderr with traceback extraction
    stderr = result.get('stderr', '').strip()
    if stderr:
        error_lines = stderr.split('\n')
        traceback_indices = [i for i, line in enumerate(error_lines) if 'Traceback' in line]
        
        if traceback_indices:
            start = traceback_indices[0]
            traceback_lines = error_lines[start:] if len(error_lines[start:]) <= 15 else error_lines[-15:]
            formatted['error_traceback'] = '\n'.join(traceback_lines)
            
            # Extract final error message
            for line in reversed(error_lines):
                if line.strip() and not line.startswith(' '):
                    formatted['error_message'] = line.strip()
                    break
        else:
            formatted['stderr'] = stderr[:500] + "... (truncated)" if len(stderr) > 500 else stderr
    
    return formatted


def analyze_results(results):
    """Analyze results and print summary statistics.
    
    Args:
        results: List of result dictionaries
    """
    successful = [r for r in results if r['status'] == 'success']
    failed = [r for r in results if r['status'] == 'failed']
    errors = [r for r in results if r['status'] == 'error']
    
    print(f"\n{'='*60}")
    print(f"Results Analysis:")
    print(f"{'='*60}")
    print(f"Total runs: {len(results)}")
    print(f"Successful: {len(successful)} ({100*len(successful)/len(results):.1f}%)")
    print(f"Failed: {len(failed)} ({100*len(failed)/len(results):.1f}%)")
    print(f"Errors: {len(errors)} ({100*len(errors)/len(results):.1f}%)")

    runs_with_near_degenerate = [r for r in results if r.get('near_degenerate_mp2_warnings')]
    if runs_with_near_degenerate:
        total_pairs_clipped = sum(len(r['near_degenerate_mp2_warnings']) for r in runs_with_near_degenerate)
        print(f"\n⚠️  Near-degenerate MP2 pairs clipped: {total_pairs_clipped} pair(s) "
              f"across {len(runs_with_near_degenerate)}/{len(results)} run(s) "
              f"(see 'near_degenerate_mp2_warnings' in the JSONL results for details)")

    # Group results by molecule
    molecules_in_results = set()
    for r in results:
        if 'config' in r and 'input_molecule' in r['config']:
            molecules_in_results.add(Path(r['config']['input_molecule']).name)
    
    if len(molecules_in_results) > 1:
        print(f"\nResults by molecule:")
        for mol_name in sorted(molecules_in_results):
            mol_results = [r for r in results if Path(r['config']['input_molecule']).name == mol_name]
            mol_successful = [r for r in mol_results if r['status'] == 'success']
            print(f"  {mol_name}: {len(mol_results)} runs, {len(mol_successful)} successful")
    
    if successful:
        energies = [r['calculated_ground_state_energy'] for r in successful if r.get('calculated_ground_state_energy') is not None]
        if energies:
            print(f"\nEnergy statistics:")
            print(f"  Best (lowest) energy: {min(energies):.6f}")
            print(f"  Mean energy: {np.mean(energies):.6f}")
            print(f"  Std deviation: {np.std(energies):.6f}")
            
            # Find best configuration
            best_idx = energies.index(min(energies))
            best_config = successful[best_idx]['config']
            print(f"\nBest configuration:")
            print(f"  Molecule: {Path(best_config['input_molecule']).name}")
            print(f"  CSF range: [{best_config['lowest_mo_csf']}-{best_config['highest_mo_csf']}]")
            print(f"  UCSF range: [{best_config['lowest_mo_ucsf']}-{best_config['highest_mo_ucsf']}]")
            print(f"  Seniority: {format_max_seniority(best_config)}")
            print(f"  Shots: {best_config['shots']}")
            
            # If multiple molecules, show best for each
            if len(molecules_in_results) > 1:
                print(f"\nBest energy per molecule:")
                for mol_name in sorted(molecules_in_results):
                    mol_successful = [r for r in successful 
                                     if Path(r['config']['input_molecule']).name == mol_name 
                                     and r.get('calculated_ground_state_energy') is not None]
                    if mol_successful:
                        mol_energies = [r['calculated_ground_state_energy'] for r in mol_successful]
                        best_mol_energy = min(mol_energies)
                        print(f"  {mol_name}: {best_mol_energy:.6f}")
    
    if failed or errors:
        print(f"\n{'='*60}")
        print(f"Common error messages:")
        print(f"{'='*60}")
        error_counts = {}
        for r in failed + errors:
            formatted = format_error_output(r)
            error_msg = formatted.get('error_message', formatted.get('error', formatted.get('stderr', 'Unknown error')))
            if error_msg:
                # Truncate long error messages
                error_key = error_msg[:100] if len(error_msg) > 100 else error_msg
                error_counts[error_key] = error_counts.get(error_key, 0) + 1
        
        for error_msg, count in sorted(error_counts.items(), key=lambda x: x[1], reverse=True)[:5]:
            print(f"\n[{count} occurrences] {error_msg}")
    
    print(f"{'='*60}\n")


def growth_schedule_beyond_sector_admission(config):
    """Whether a config of sector admission also has a growth schedule that holds sectors back: a recorded sector_step that
    does not open every seniority of the run at round 2 from its initial sectors (runs until 2026-11-17, whose candidates
    were then the open sectors' pre-built states). False without a recorded step, and for a step that opens them all, which
    is what sector admission alone does. sqdlab.registry.growth_step_beyond_sector_admission is the same rule for the runs
    table (test_sector_admission checks the two agree)."""
    step = config.get('sector_step')
    seniorities = config.get('seniorities') or (range(0, config['max_seniority'] + 1, 2)
                                                if config.get('max_seniority') is not None else None)
    if step is None or config.get('initial_sectors') is None:
        return False
    if seniorities is None:
        return True      # the seniorities are not recorded: the step is kept as it is
    initial = [int(sector) for sector in str(config['initial_sectors']).split('-')]
    return not all(any(abs(int(sector) - seed) <= int(step) for seed in initial) for sector in seniorities)


def config_to_key(config, include_seed=False):
    """Convert a config dict to a hashable key for comparison.

    Includes input_molecule (its file name) to distinguish between identical parameters on different molecules.
    By default seeds are excluded for legacy launchers that assign fresh seeds on restart.
    include_seed=True opts into exact seeded resume matching for the orchestrator.
    """
    key_params = ['orbene_source', 'orbene_input', 'input_molecule', 'lowest_mo_csf', 'highest_mo_csf', 'lowest_mo_ucsf', 'highest_mo_ucsf',
                  'max_seniority', 'seniorities', 'shots', 'mp2_ampld_thrsh', 'no_pairs', 'split_spins',
                  'enrich_samples', 'avo', 'pair_amplitude_source', 'theta_ref_seniority',
                  'theta_ref_hf', 'theta_ref_determinant', 'supplement_en_by_mp2',
                  'clairvoyant', 'clairvoyant_cutoff',
                  'approx_clairvoyance_exp', 'exp_gamma',
                  'approx_clairvoyance_boltzmann', 'boltzmann_beta',
                  'adaptive_sampling', 'adaptive_sampling_scorer',
                  'exploration', 'adaptation', 'adaptive_n_rounds',
                  'en_bandit_window', 'en_bandit_beta', 'en_bandit_skip_unfunded',
                  'explicit_access_to_qsense_amplitudes', "sen_greater_than",
                  'rotate_orbitals', 'rotation_gradient_method', 'rotation_max_macro',
                  'eigensolver_tol', 'enrich_between_rounds', 'enforce_spin_symmetry', 'per_state_seeding',
                  'flat_sampling_within_each_state', 'exploration_first_round',
                  'initial_sectors', 'seed_reference_determinant', 'seed_reference_name', 'sector_expansions', 'sector_step',
                  'first_round_share',
                  'first_round_uniform_frac', 'gradual_sector_growth', 'csf_span_weight_threshold',
                  'sector_admission_scorer', 'sector_admission_threshold', 'en_csf_angle_reference',
                  'en_csf_angle_donor_source', 'en_csf_angle_cap', 'en_csf_angle_cap_magnitude',
                  'ucsf_pair_excitation_order', 'ucsf_pair_excitation_order_seed', *ROUND_POLICY_PARAMS,
                  'build_the_ucsf_cache_entry_only']
    if include_seed:
        key_params.append('seed')
    # The sample UUID distinguishes independent post-processing inputs. The molecule by its file name: records keep the absolute
    # path of the checkout that ran them, so a results directory moved from a worktree into the main folder still resumes.
    config = {**config, 'orbene_source': config.get('orbene_source') or 'auto',
              'input_molecule': Path(config['input_molecule']).name if config.get('input_molecule') else None,
              'read_from': Path(config['read_from']).name if config.get('read_from') else None}
    key_params.append('read_from')
    # Growth rows written before --gradual_sector_growth (2026-10-07) switched it on through initial_sectors alone, and
    # main.py then defaulted sector_expansions (retired since) and sector_step to 2: fill them, so the two TOML forms of
    # such a row (settings omitted or written out) key alike. Those rows have no sector admission (2026-10-14).
    if (config.get('initial_sectors') is not None and 'gradual_sector_growth' not in config
            and config.get('sector_admission_scorer') is None):
        config = {**config, 'gradual_sector_growth': True,
                  **{k: 2 for k in ('sector_expansions', 'sector_step') if config.get(k) is None}}
    # Sector admission: the rows made until 2026-11-17 carry the growth schedule that was its envelope, the rows made since
    # (main.py has no schedule any more) carry none. A schedule that opened every seniority at round 2 is no schedule, so
    # such a row and a row without one are the same run and key alike.
    if config.get('sector_admission_scorer') is not None and not growth_schedule_beyond_sector_admission(config):
        config = {**config, 'gradual_sector_growth': None, 'sector_step': None}
    # Keys added after results already exist: False and absent (rows written
    # before the key existed) mean the same run, so both map to None --
    # otherwise every pre-existing row would look pending.
    falsy_as_none = {'enrich_between_rounds', 'enforce_spin_symmetry', 'per_state_seeding', 'flat_sampling_within_each_state',
                     'exploration_first_round', 'gradual_sector_growth', 'build_the_ucsf_cache_entry_only'}
    # en-csf angle options (en_csf_angle_options): legacy values map to the current ones, and the default and absent (rows
    # written before the option) are one run. The cap rule (en_csf_angle_cap, 2026-10-20) of an en-csf row: recorded, or
    # the legacy one its reference value implies; rows of different rules are different runs.
    if config.get('pair_amplitude_source') == 'en-csf':
        config = {**config, 'en_csf_angle_cap': recorded_en_csf_angle_cap(config.get('en_csf_angle_cap'),
                                                                          config.get('en_csf_angle_reference'))}
    if config.get('en_csf_angle_reference') is not None:
        reference = current_en_csf_angle_reference(config['en_csf_angle_reference'])
        config = {**config, 'en_csf_angle_reference': None if reference == DEFAULT_EN_CSF_ANGLE_REFERENCE else reference}
    if config.get('en_csf_angle_donor_source') is not None:      # recorded, never requested (generate_parameter_grid)
        donor_source = current_en_csf_angle_donor_source(config['en_csf_angle_donor_source'])
        config = {**config, 'en_csf_angle_donor_source': None if donor_source == DEFAULT_EN_CSF_ANGLE_DONOR_SOURCE
                  else donor_source}
    # the cap magnitude (2026-11-11): pi/4 and absent (rows written before the option) are one run
    if config.get('en_csf_angle_cap_magnitude') is not None:
        cap_magnitude = current_en_csf_angle_cap_magnitude(config['en_csf_angle_cap_magnitude'])
        config = {**config, 'en_csf_angle_cap_magnitude': None if cap_magnitude == DEFAULT_EN_CSF_ANGLE_CAP_MAGNITUDE
                  else cap_magnitude}
    # the pair order (2026-11-15): the energy loop's and absent (rows written before the option) are one run
    if config.get('ucsf_pair_excitation_order') == SELECT_IA_PAIRS_ENERGY_LOOP_ORDER:
        config = {**config, 'ucsf_pair_excitation_order': None}
    # the default rounds and shots-per-round policies (2026-11-19) and absent (rows written before the options) are one run
    if config.get('rounds_policy') == DEFAULT_ROUNDS_POLICY:
        config = {**config, 'rounds_policy': None}
    if config.get('shots_per_round_policy') == DEFAULT_SHOTS_PER_ROUND_POLICY:
        config = {**config, 'shots_per_round_policy': None}
    def _hashable(v):
        # 'seniorities' is a tuple in freshly-generated configs but comes back
        # as an unhashable JSON list when a config is round-tripped through a
        # JSONL results file (json.loads has no tuple type).
        return tuple(v) if isinstance(v, list) else v
    return tuple(_hashable((config.get(k) or None) if k in falsy_as_none else config.get(k, None))
                 for k in key_params)


def _results_files_next_to(results_file):
    """Every existing JSONL file in ``results_file``'s directory, ``results_file`` included."""
    results_path = Path(results_file)
    candidate_files = list(results_path.parent.glob("*.jsonl")) if results_path.parent.exists() else []
    if results_path not in candidate_files:
        candidate_files.append(results_path)
    return [f for f in candidate_files if f.exists()]


def en_csf_angle_cap_rules_of_sampling_records(results_file, of=lambda config: recorded_en_csf_angle_cap(
        config.get('en_csf_angle_cap'), config.get('en_csf_angle_reference'))):
    """The pi/4 cap rules (en_csf_angle_options.recorded_en_csf_angle_cap) of the en-csf records that sampled (not
    read_only) in ``results_file``'s directory; with ``of``, that value of each such record instead (e.g. its cap
    magnitude)."""
    rules = set()
    for path in _results_files_next_to(results_file):
        with open(path) as f:
            for line in f:
                try:
                    config = json.loads(line)['config'] if line.strip() else None
                    if config and config.get('pair_amplitude_source') == 'en-csf' and not config.get('read_only'):
                        rules.add(of(config))
                except (json.JSONDecodeError, KeyError, TypeError, ValueError):
                    continue
    return rules


def load_completed_configs(results_file, include_seed=False):
    """Load configurations that have already been run from the results file.

    Scans all JSONL files in the same directory as ``results_file``, regardless
    of filename prefix.  This ensures that re-runs with a different sweep
    descriptor (e.g. an expanded shots range) still pick up previously
    completed configurations and avoid redundant work.

    Returns:
        tuple: (completed_set, failed_set) where
            - completed_set: Set of config keys whose status was 'success'
            - failed_set:    Set of config keys whose status was not 'success'
                             (these will be re-run)
    """
    completed = set()
    failed = set()

    existing_files = _results_files_next_to(results_file)

    if not existing_files:
        return completed, failed

    if len(existing_files) == 1:
        print(f"Loading existing results from {existing_files[0]}...")
    else:
        print(f"Loading existing results from {len(existing_files)} file(s) in {Path(results_file).parent}:")
        for f in sorted(existing_files):
            print(f"  - {f.name}")

    for candidate in existing_files:
        with open(candidate, 'r') as f:
            for line_num, line in enumerate(f, 1):
                if line.strip():
                    try:
                        result = json.loads(line)
                        config_key = config_to_key(result['config'], include_seed=include_seed)
                        if result.get('status') == 'success':
                            completed.add(config_key)
                        else:
                            failed.add(config_key)
                    except json.JSONDecodeError as e:
                        print(f"Warning: Skipping malformed line {line_num} in {candidate.name}: {e}")
                    except (ValueError, TypeError) as e:
                        # e.g. an en-csf angle option value this code does not know (another branch's driver): skipping it
                        # could leave nothing completed and truncate the file another driver still appends to
                        sys.exit(f"{candidate}: line {line_num} holds a record this driver cannot read ({e}); "
                                 "use another output directory or this record's code")
                    except KeyError as e:
                        print(f"Warning: Skipping line {line_num} in {candidate.name} missing 'config': {e}")

    print(f"Found {len(completed)} successful and {len(failed)} failed configurations.")
    return completed, failed


def filter_pending_configs(all_configs, completed_configs, failed_configs=None, include_seed=False):
    """Filter out configs that have already been run successfully.

    Configs whose previous run failed are included in the returned list and
    flagged for relaunch.  A summary is printed so the caller can see which
    configs are brand-new and which are being retried.

    Args:
        all_configs: List of all config dicts
        completed_configs: Set of config keys that finished with status 'success'
        failed_configs: Set of config keys that finished with a non-success status
                        (will be relaunched). Defaults to empty set.

    Returns:
        List of configs that still need to be run
    """
    if failed_configs is None:
        failed_configs = set()

    pending_new = []
    pending_relaunch = []

    for config in all_configs:
        key = config_to_key(config, include_seed=include_seed)
        if key in completed_configs:
            continue  # already done successfully
        elif key in failed_configs:
            pending_relaunch.append(config)
        else:
            pending_new.append(config)

    if pending_relaunch:
        print(f"\n  Relaunching {len(pending_relaunch)} previously-failed configuration(s):")
        for cfg in pending_relaunch:
            mol = Path(cfg.get('input_molecule', 'unknown')).name
            print(f"    - {mol}  csf=[{cfg.get('lowest_mo_csf')}-{cfg.get('highest_mo_csf')}]"
                  f"  ucsf=[{cfg.get('lowest_mo_ucsf')}-{cfg.get('highest_mo_ucsf')}]"
                  f"  sen={format_max_seniority(cfg)}  shots={cfg.get('shots')}")

    if pending_new:
        print(f"\n  New (unseen) configurations to run: {len(pending_new)}")

    return pending_relaunch + pending_new


def load_results(jsonl_file):
    """Load results from JSON Lines file.

    Scans all JSONL files in the same directory as ``jsonl_file``, regardless
    of filename prefix, so that results spread across multiple sweep runs
    (e.g. after a shots-range change) are all returned together.

    Args:
        jsonl_file: Path to .jsonl file with one JSON object per line

    Returns:
        List of result dictionaries
    """
    results_path = Path(jsonl_file)

    # Collect all JSONL files in the same directory.
    if results_path.parent.exists():
        candidate_files = list(results_path.parent.glob("*.jsonl"))
    else:
        candidate_files = []

    # Always include the exact target (even if the directory doesn't exist yet)
    if results_path not in candidate_files:
        candidate_files.append(results_path)

    existing_files = [f for f in candidate_files if f.exists()]
    if not existing_files:
        # Fall back to the original path so the caller gets a clear
        # FileNotFoundError with the expected filename.
        existing_files = [results_path]

    results = []
    for fpath in sorted(existing_files):
        with open(fpath, 'r') as f:
            for line in f:
                if line.strip():  # Skip empty lines
                    results.append(json.loads(line))
    return results

# ==========================  stuff for when we already have SDs ==========================

def matchmaker(jsonl_dir, text_dir, scorer_filter: Optional[str] = None):
    """
    Preconditions: 1) jsonl_dir contains JSONL files with execution data from runs with the sample_only flag enabled.
    Each line will have the conditions used to generate some sampled SDs, and the name of the file
    where those SDs were stored.
    2) text_dir contains all the sampled SD files referenced in the jsonl files.

    What this does: confirm that for each run in the jsonl files, the associated SD file exists in text_dir and is non empty

    returns: list of tuples (config_dict, sd_file_path) for each successful match
    Note: the paths will be Path objects, so we dont have to deal with the horrors of relative vs absolute paths

    Args:
        scorer_filter: If set, only include entries whose config has
            adaptive_sampling_scorer == scorer_filter.  This lets you target
            a specific scorer (e.g. 'product_space_en') and skip older runs
            that used a different scorer (e.g. 'diagonal', 'en').
    """
    jsonl_dir_path = Path(jsonl_dir)
    text_dir_path = Path(text_dir)
    
    if not jsonl_dir_path.exists():
        raise FileNotFoundError(f"JSONL directory not found: {jsonl_dir_path}")
    if not text_dir_path.exists():
        raise FileNotFoundError(f"Text directory not found: {text_dir_path}")
    
    # Find all JSONL files in the directory
    jsonl_files = sorted(jsonl_dir_path.rglob("*.jsonl"))
    
    if not jsonl_files:
        print(f"Warning: No .jsonl files found in {jsonl_dir_path}")
        return []
    
    couples = []
    matched_count = 0
    missing_count = 0
    empty_count = 0
    total_lines = 0
    
    print(f"\n{'='*60}")
    print(f"Matchmaking between JSONL files and SD files...")
    print(f"{'='*60}")
    print(f"JSONL directory: {jsonl_dir_path}")
    print(f"SD directory: {text_dir_path}")
    print(f"Found {len(jsonl_files)} JSONL file(s)")
    print()
    
    # Process each JSONL file
    for jsonl_file in jsonl_files:
        print(f"Processing: {jsonl_file.name}")
        
        with open(jsonl_file, 'r') as f:
            for line_num, line in enumerate(f, 1):
                if not line.strip():
                    continue
                
                total_lines += 1
                    
                try:
                    result = json.loads(line)
                    
                    # Check if this was a sample_only run
                    if not result.get('config', {}).get('sample_only'):
                        continue

                    # Apply scorer filter if specified
                    if scorer_filter is not None:
                        entry_scorer = result.get('config', {}).get('adaptive_sampling_scorer')
                        if entry_scorer != scorer_filter:
                            continue

                    # Get the associated SD file name
                    sd_filename = result.get('associated SDs file')
                    if not sd_filename:
                        print(f"  Warning: {jsonl_file.name}:{line_num} has no 'associated SDs file' field")
                        continue
                    
                    # Construct full path to SD file
                    sd_file_path = text_dir_path / sd_filename
                    
                    # Check if file exists
                    if not sd_file_path.exists():
                        # 'associated SDs file' is recorded unconditionally for sample_only
                        # configs regardless of whether the run succeeded (see
                        # run_single_experiment), so a missing file here usually just means
                        # that run's main.py crashed before it got to sampling (e.g. an
                        # import error on the cluster) rather than the file being lost.
                        print(f"  Warning: SD file not found: {sd_filename}")
                        missing_count += 1
                        continue
                    
                    # Check if file is non-empty
                    if sd_file_path.stat().st_size == 0:
                        print(f"  Warning: SD file is empty: {sd_filename}")
                        empty_count += 1
                        continue
                    
                    # Successful match!
                    couples.append((result['config'], sd_file_path))
                    matched_count += 1
                    
                except json.JSONDecodeError as e:
                    print(f"  Warning: Skipping malformed JSON in {jsonl_file.name}:{line_num}: {e}")
                except Exception as e:
                    print(f"  Warning: Error processing {jsonl_file.name}:{line_num}: {e}")
    
    print(f"\n{'='*60}")
    print(f"Matchmaking Results:")
    print(f"{'='*60}")
    print(f"JSONL files processed: {len(jsonl_files)}")
    print(f"Total lines read: {total_lines}")
    print(f"Successful matches: {matched_count}")
    print(f"Missing SD files: {missing_count}")
    print(f"Empty SD files: {empty_count}")
    print(f"Total couples: {len(couples)}")
    print(f"{'='*60}\n")
    
    return couples


def couples_therapist(
    couples: List[Tuple],
    path_remapper: Optional[Callable[[Dict[str, Any]], Dict[str, Any]]] = None,
) -> List[Dict[str, Any]]:
    """
    Given a list of tuples (config_dict, sd_file_path), this function will generate a list of config_dicts
    (a la generate_parameter_grid) that can be used to run the full experiments.
    IMPOERTANT: we nned --read_only flag and --read_from <sd_file_path> to be added to each config_dict
    """
    full_configs = []
    
    print(f"\n{'='*60}")
    print(f"Couples Therapy: Converting sample configs to full run configs")
    print(f"{'='*60}")
    print(f"Processing {len(couples)} couples...")
    print()
    
    for config_dict, sd_file_path in couples:
        # Create a copy of the config
        full_config = config_dict.copy()
        
        # Remove sample_only flag
        full_config['sample_only'] = False
        
        # Remove the sample_output field if it exists
        if 'sample_output' in full_config:
            del full_config['sample_output']
        
        # Add read_only and read_from fields
        full_config['read_only'] = True
        full_config['read_from'] = str(sd_file_path.resolve())

        if path_remapper is not None:          # ← new
            full_config = path_remapper(full_config)
        
        full_configs.append(full_config)
    
    print(f"Generated {len(full_configs)} full run configurations")
    print(f"{'='*60}\n")
    
    return full_configs

def generate_param_grid_from_samples(
    jsonl_dir: str,
    text_dir: str,
    scorer_filter: Optional[str] = None,
    path_remapper: Optional[Callable[[Dict[str, Any]], Dict[str, Any]]] = None,
) -> List[Dict[str, Any]]:
    couples = matchmaker(jsonl_dir, text_dir, scorer_filter=scorer_filter)
    full_configs = couples_therapist(couples, path_remapper=path_remapper)
    return full_configs

def augment_param_grid(base_configs: List[Dict[str, Any]], extra_param_ranges: Dict[str, List[Any]], keys_to_override: List[str]) -> List[Dict[str, Any]]:
    """
    Given a base list of configurations and additional parameter ranges,
    generate an augmented list of configurations by combining each base config
    with all combinations of the extra parameters.
    """
    for config in base_configs:
        for key in keys_to_override:
            if key in config:
                del config[key]

    augmented_configs = []
    for base_config in base_configs:
        for values in product(*extra_param_ranges.values()): 
            extra_params = dict(zip(extra_param_ranges.keys(), values))
            new_config = base_config.copy()
            new_config.update(extra_params)
            augmented_configs.append(new_config)

    print(f"\n{'='*60}\nAugmented parameter grid:")
    for config in augmented_configs:
        print(config)
    print(f"{'='*60}\n")

    return augmented_configs


def _split_or_none(text, cast):
    """Comma-separated values cast one by one; None when the flag was not given."""
    return None if text is None else [cast(v.strip()) for v in text.split(',') if v.strip()]


def parse_args():
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description='Run parameter sweep over molecular configurations',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Sample-only mode (Step 2): Generate SD samples
  python parameter_sweep_naive_grid_search.py \\
      --molecule-input hamiltonians/N2_at_different_stretch_distances/ \\
      --sample-only \\
      --output-dir experiments/bond_breaking_results \\
      --n-jobs 8

  # Full mode (Step 3): Compute eigenvalues from existing samples
  python parameter_sweep_naive_grid_search.py \\
      --molecule-input hamiltonians/N2_at_different_stretch_distances/ \\
      --jsonl-dir experiments/bond_breaking_results \\
      --sds-dir experiments/bond_breaking_results \\
      --output-dir experiments/bond_breaking_results \\
      --n-jobs 8
        """
    )
    
    # Input/Output
    parser.add_argument('--molecule-input', type=str, default=None,
                       help='Path to molecule file, directory, or comma-separated list')
    parser.add_argument('--orbene-input', type=str, default=None,
                       help='Path to a .npy sidecar holding active-window orbital energies '
                            '(mycas.mo_energy[active]). Passed as --mo_energy_file to main.py. '
                            'If omitted, main.py falls back to its own auto-detection.')
    parser.add_argument('--orbene-source', type=str, default='auto',
                       choices=['auto', 'sidecar', 'diag_h1', 'broken'],
                       help='Forwarded to main.py --orbene_source. Use "sidecar" for the '
                            'fixed (correct) orbital energies and "broken" to reproduce the '
                            'original HF reconstruction, for an A/B comparison.')
    parser.add_argument("--orbitals-dir", type=str, default=None,
                       help="Directory containing .n_orbitals files for each molecule (optional)")
    parser.add_argument('--cache-dir', type=str, default=None,
                       help='Directory for the on-disk CSF/UCSF generation cache (forwarded to '
                            'main.py --cache_dir; see csf_ucsf_cache.py). When set, configs that '
                            'differ only in shots/seed/split_spins/enrich_samples/allocation-mode '
                            '(none of which affect CSF/UCSF content) reuse a single generated '
                            'result instead of regenerating it per subprocess. Disabled (default) '
                            'when omitted.')
    parser.add_argument('--output-dir', type=str, default='experiments',
                       help='Base output directory for results (default: experiments)')
    parser.add_argument('--match-seed', action='store_true',
                       help='Include the RNG seed in resume matching; requires --replicates 1.')
    parser.add_argument('--results-file', type=str, default=None,
                       help='Output JSONL file name (default: auto-generated with timestamp)')
    
    # Mode selection
    parser.add_argument('--sample-only', action='store_true',
                       help='Only sample SDs without computing eigenvalues (Step 2)')
    parser.add_argument('--from-samples', action='store_true',
                       help='Load from existing samples and compute eigenvalues (Step 3)')
    parser.add_argument('--build-the-ucsf-cache-entry-only', action='store_true',
                       help='main.py --build_the_ucsf_cache_entry_only: each run builds (or finds) its UCSF cache entry in '
                            '--cache-dir and stops there (a warm-up; with --sample-only)')
    parser.add_argument('--path-pattern', type=str, default=None,
                       help='Regex pattern applied to path fields (input_molecule, orbene_input) '
                            'in configs loaded from JSONL. Use with --path-replacement to translate '
                            'cluster-absolute paths to local ones, e.g. '
                            '--path-pattern "^/cluster/scratch" --path-replacement "/local/workspace"')
    parser.add_argument('--path-replacement', type=str, default='',
                       help='Replacement string for --path-pattern (supports regex backreferences). '
                            'Default: empty string (i.e. strip the matched prefix).')
    parser.add_argument('--jsonl-dir', type=str, default=None,
                       help='Directory with JSONL files from sample_only runs (for --from-samples)')
    parser.add_argument('--sds-dir', type=str, default=None,
                       help='Directory with SD text files (for --from-samples)')
    parser.add_argument('--scorer-filter', type=str, default=None,
                       help='Only process sample-only entries whose adaptive_sampling_scorer matches '
                            'this value (e.g. "product_space_en"). Useful with --from-samples to '
                            'target a specific scorer and skip older runs. (default: None = all scorers)')
    
    # Parameter ranges (comma-separated lists)
    parser.add_argument('--lowest-mo-csf', type=str, default='2,4',
                       help='Comma-separated values for lowest_mo_csf (default: "2,4")')
    parser.add_argument('--highest-mo-csf', type=str, default='5,7',
                       help='Comma-separated values for highest_mo_csf (default: "5,7")')
    parser.add_argument('--csf-active-spaces', type=str, default=None,
                       help='JSON-encoded list of [lowest_mo_csf, highest_mo_csf] pairs, '
                            'e.g. "[[2,8],[4,7]]". When provided, supersedes '
                            '--lowest-mo-csf and --highest-mo-csf: the pairs are used '
                            'directly as the CSF active-space dimension of the grid '
                            'instead of computing their full cartesian product.')
    parser.add_argument('--lowest-mo-ucsf', type=str, default='0',
                       help='Comma-separated values for lowest_mo_ucsf (default: "0")')
    parser.add_argument('--highest-mo-ucsf', type=str, default='auto',
                       help='Comma-separated values for highest_mo_ucsf (default: "auto" = n_orbitals-1)')
    parser.add_argument('--max-seniority', type=str, default='2',
                       help='Comma-separated values for max_seniority (default: "2")')
    parser.add_argument('--seniorities-sets', type=str, default=None,
                       help='JSON-encoded list of explicit seniority-target lists, '
                            'e.g. "[[10],[0,4,10]]". When provided, supersedes '
                            '--max-seniority as the seniority dimension of the grid: '
                            'each inner list is forwarded directly as main.py '
                            '--seniorities (only those seniorities are generated, '
                            'instead of the contiguous 0..max_seniority range).')
    parser.add_argument('--shots', type=str, default='1000,10000,100000,1000000',
                       help='Comma-separated values for shots (default: "1000,10000,100000,1000000")')
    parser.add_argument('--mp2-ampld-thrsh', type=str, default='0.0',
                       help='Comma-separated values for mp2_ampld_thrsh (default: "0.0")')
    parser.add_argument('--csf-span-weight-threshold', type=str, default=None,
                       help='Comma-separated values for main.py --csf_span_weight_threshold (Q-SENSE epsilon_1 screen of the CSFs '
                            'by their weight in the CSF-span ground state). Default: omitted, every CSF kept')
    parser.add_argument('--seed', type=str, default=None,
                       help='Comma-separated values for RNG seed, or None for no seed (default: None)')
    
    # Boolean flags
    parser.add_argument('--no-pairs', action='store_true',
                       help='Skip making UCSFs and sample from CSFs instead')
    parser.add_argument('--split-spins', type=str, default='true,false',
                       help='Comma-separated true/false for split_spins (default: "true,false")')
    parser.add_argument('--enrich-samples', type=str, default='false,true',
                       help='Comma-separated true/false for enrich_samples (default: "false,true")')
    parser.add_argument('--avo', type=str, default='false',
                       help='Comma-separated true/false for avo (default: "false")')
    parser.add_argument('--pair-amplitude-source', type=str, default='mp2',
                       help='Comma-separated mp2/en/en-csf values for main.py '
                            '--pair_amplitude_source (default: "mp2"). "en" needs an '
                            'even-electron-count molecule (closed-shell reference; see '
                            'build_closed_shell_onvec in utilcsf.py). "en-csf" computes a '
                            'separate rotation angle per (CSF,i,a) against a high-seniority '
                            'reference state (see per_csf_thetas.py); it uses the MP2 pool '
                            'internally, has no even-electron requirement, and cannot be '
                            'combined with --avo.')
    parser.add_argument('--theta-ref-seniority', type=str, default=None,
                       help='Comma-separated seniority sector(s) for en-csf psi_ref, or "auto" '
                            '(default) to use the maximum attainable seniority of the CSF '
                            'active space. Only enters the grid when "en-csf" is among '
                            '--pair-amplitude-source, so it never multiplies mp2/en runs. '
                            'Mutually exclusive with --theta-ref-hf.')
    parser.add_argument('--theta-ref-determinant', type=str, default=None,
                       help='One literal 2/a/b/0 determinant as the fixed-sector en-csf angle reference; '
                            'excludes the seniority/HF references and sector admission.')
    parser.add_argument('--theta-ref-hf', type=str, default='false',
                       help='Comma-separated true/false: use the literal single HF/Aufbau '
                            'determinant as en-csf psi_ref instead of diagonalizing a '
                            'seniority sector (default: "false"). Only enters the grid when '
                            '"en-csf" is among --pair-amplitude-source. Mutually exclusive '
                            'with --theta-ref-seniority.')
    parser.add_argument('--supplement-en-by-mp2', type=str, default='false',
                       help='Comma-separated true/false: for en-csf, when a (CSF,i,a) has no '
                            'direct EN signal and no donor either ("pool" tier), use '
                            'arctan(MP2 pool amplitude) instead of the default theta=0.0 '
                            '(default: "false" -- see per_csf_thetas.compute_per_csf_thetas '
                            'for why the MP2 fallback is not a physically motivated default). '
                            'Only enters the grid when "en-csf" is among '
                            '--pair-amplitude-source.')
    
    # Allocation modes (mutually exclusive; each creates separate grid entries)
    
    # Output options
    parser.add_argument('--export-allocation', action='store_true',
                       help='Export the shot allocation dictionary to a text file in the results directory')
    parser.add_argument('--export-round-history', action='store_true',
                       help='Export per-round, per-state adaptive scores and shot-allocation '
                            'breakdown to a CSV file in the results directory. Forwarded as '
                            '--export_round_history to main.py; only valid when '
                            '--adaptive-sampling is true (main.py raises otherwise, since '
                            'non-adaptive allocation has no rounds to record).')
    parser.add_argument('--export-subspace-ground-states', action='store_true',
                       help='Export the subspace ground states (psi_0 after every adaptive round in a sampling call; the '
                            'final eigenvector before and after the orbital rotation, with the rotation matrix, in a '
                            'diagonalizing call) as .npz files in the results directory. Forwarded as '
                            '--export_subspace_ground_states to main.py; not part of the resume key.')
    parser.add_argument('--export-pair-amplitudes', action='store_true',
                       help='Export the global (i,a) pair-amplitude pool and each CSF\'s '
                            'selected-pair/rotation-angle table to CSV files in the results '
                            'directory. Forwarded as --export_pair_amplitudes to main.py; '
                            'debug/investigative use, unavailable on a UCSF cache hit.')

    # Orbital rotation options
    parser.add_argument('--rotate-orbitals', type=str, default='false',
                       help='Comma-separated true/false for rotate_orbitals (default: "false"). '
                            'Pass "true,false" to sweep both rotated and unrotated runs in the '
                            'same grid. Forwarded as main.py --rotate_orbitals.')
    parser.add_argument('--rotation-gradient-method', type=str, default='fd',
                       help='Comma-separated gradient method(s) for the rotation optimizer: '
                            'fd, analytical (default: "fd"). Only used when --rotate-orbitals '
                            'includes true.')
    parser.add_argument('--rotation-max-macro', type=str, default='1',
                       help='Comma-separated max micro-CASSCF (rotate + re-diag) cycle count(s) '
                            '(default: "1", the original single-shot behavior). Only used when '
                            '--rotate-orbitals includes true. Forwarded as main.py '
                            '--rotation_max_macro.')
    parser.add_argument('--rotation-engine', choices=['threaded', 'pyci'], default=None,
                       help='Forwarded as main.py --rotation_engine for every rotated run when given (default: main.py\'s, '
                            'threaded). Not part of the resume key: both engines solve the same problem to the same '
                            'tolerance. The record\'s rotation_info names the engine that ran.')
    parser.add_argument('--rotation-checkpoint', type=str, default=None,
                       help='Forwarded as main.py --rotation_checkpoint (a per-cycle .npz of the orbital rotation). One '
                            'path for one run: refused unless the call makes exactly one rotated main.py call (one '
                            'config, --replicates 1, e.g. one_run_pp.py). Not part of the resume key.')
    parser.add_argument('--rotation-resume-from', type=str, default=None,
                       help='Forwarded as main.py --rotation_resume_from (continue a stopped rotation from that .npz). '
                            'Same one-run restriction as --rotation-checkpoint; the record\'s config keeps the path, and '
                            'its rotation_info the file\'s sha256 and the cycles it held. Not part of the resume key.')

    # Adaptive sampling options
    parser.add_argument('--adaptive-sampling', type=str, default='false',
                       help='Comma-separated true/false values for adaptive_sampling (default: '
                            '"false"). Pass "true,false" to sweep both the uniform baseline and '
                            'adaptive reallocation (one config per --adaptive-sampling-scorer) in '
                            'the same run. Adaptive reallocation requires an allocation mode other '
                            'than uniform as prior distribution unless exploration+adaptation == 1.0.')
    parser.add_argument('--adaptive-sampling-scorer', type=str, default='diagonal',
                       help='Comma-separated scorer(s) for adaptive reallocation: '
                            'diagonal, en, en_bandit_loo, en_bandit_block, '
                            'en_bandit_loo_goodturing (default: "diagonal")')
    parser.add_argument('--exploration', type=str, default='0.0',
                       help='Comma-separated exploration fraction(s) for adaptive sampling '
                            '(default: "0.0")')
    parser.add_argument('--adaptation', type=str, default='1.0',
                       help='Comma-separated adaptation fraction(s) for adaptive sampling '
                            '(default: "1.0")')
    parser.add_argument('--adaptive-n-rounds', type=str, default='4',
                       help='Comma-separated number(s) of rounds for adaptive sampling '
                            '(default: "4")')
    parser.add_argument('--en-bandit-window', type=str, default='1',
                       help='Comma-separated sliding-window length(s) W for the EN-bandit UCB '
                            'average: only the last W rounds contribute to G_hat, so the scorer '
                            'forgets stale estimates as the budget landscape shifts. '
                            'Only used when --adaptive-sampling-scorer=en_bandit_loo, en_bandit_block, '
                            'or en_bandit_loo_goodturing (default: "1")')
    parser.add_argument('--en-bandit-beta', type=str, default='0.0',
                       help='Comma-separated UCB exploration coefficient(s) beta for EN-bandit: '
                            'UCB_alpha = G_alpha + beta*sqrt(ln T / n_alpha). Higher beta = more '
                            'exploration of under-sampled states; beta=0 is pure greedy. '
                            'Only used when --adaptive-sampling-scorer=en_bandit_loo, en_bandit_block, '
                            'or en_bandit_loo_goodturing (default: "0.0")')
    parser.add_argument('--en-bandit-skip-unfunded', type=str, default='false',
                       help='Comma-separated true/false values controlling whether an EN-bandit '
                            'round with zero shots for a state is excluded from that state\'s '
                            'sliding-window history (true) instead of being recorded as a '
                            'fabricated 0.0 score (false, the default; at window=1 that fabricated '
                            'zero is an absorbing state). Forwarded to main.py as '
                            '--en_bandit_skip_unfunded when true. Only used when '
                            '--adaptive-sampling-scorer=en_bandit_loo, en_bandit_block, or '
                            'en_bandit_loo_goodturing (default: "false")')
    parser.add_argument('--enrich-between-rounds', type=str, default='false',
                       help='Comma-separated true/false values: spin-complete each adaptive '
                            'round\'s newly sampled determinants before that round\'s intermediate '
                            'diagonalization (forwarded to main.py as --enrich_between_rounds when '
                            'true). A SAMPLING-time setting -- it changes the scorer\'s psi_0 and so '
                            'the shot allocation -- unlike --enrich-samples, which is applied '
                            'post-hoc. Only used with --adaptive-sampling true (default: "false")')
    parser.add_argument('--enforce-spin-symmetry', type=str, default='false',
                       help='Comma-separated true/false values: every diagonalization returns the lowest singlet (main.py '
                            '--enforce_spin_symmetry): the final one, which needs --enrich-samples true, and with --adaptive-sampling '
                            'true every round\'s, which needs --enrich-between-rounds true (default: "false")')
    parser.add_argument('--first-round-uniform-frac', type=str, default=None,
                       help='Comma-separated decimals or fractions in (0, 1), e.g. "0.25,1/3": round 1 is one uniform pool of ceil(u*N) shots, '
                            'the other rounds split the rest evenly (main.py --first_round_uniform_frac). Only used with --adaptive-sampling '
                            'true (default: an even 1/R share in round 1)')
    parser.add_argument('--initial-sectors', type=str, default=None,
                       help='Comma-separated seniority-sector sets, each written 0-2-4 (dash separated): the seed of sector '
                            'admission, whose states are built before round 1 and that round 1 allocates over (main.py '
                            '--initial_sectors). Only with --sector-admission-scorer')
    parser.add_argument('--seed-reference-determinant', type=str, default=None,
                       help='Comma-separated determinants, one character per spatial orbital (2, a, b, 0), e.g. 2222200000: the '
                            'seed of sector admission as one determinant, which is also the en-csf angle reference (main.py '
                            '--seed_reference_determinant, which wins over --initial_sectors and --theta_ref_*). Only with '
                            '--sector-admission-scorer and --seed-reference-name')
    parser.add_argument('--seed-reference-name', type=str, default=None,
                       help='Comma-separated names, one per --seed-reference-determinant and in its order, e.g. AF_seed: '
                            'main.py --seed_reference_name, the token _<name> of its export file names. Required with '
                            '--seed-reference-determinant, refused without it; one name per determinant')
    parser.add_argument('--sector-admission-scorer', type=str, default=None,
                       help='Comma-separated sector admission scorers (main.py --sector_admission_scorer: '
                            'support_residual_norm). Only with --initial-sectors and --sector-admission-threshold')
    parser.add_argument('--sector-admission-threshold', type=str, default=None,
                       help='Comma-separated thresholds, in the admission scorer\'s units (main.py --sector_admission_threshold). '
                            'Only with --sector-admission-scorer')
    parser.add_argument('--rounds-policy', type=str, default=None,
                       help='main.py --rounds_policy (adaptive_round_policies.ROUNDS_POLICIES): until_energy_lowering_below_threshold ends '
                            'each run when a round lowers E0 by less than --rounds-policy-energy-lowering-threshold; such a run gets '
                            'neither --shots nor --adaptive_n_rounds (both ignored here). One value per call (default: a fixed number of rounds)')
    parser.add_argument('--rounds-policy-energy-lowering-threshold', type=str, default=None,
                       help='Comma-separated epsilon_1 values, Ha (main.py --rounds_policy_energy_lowering_threshold)')
    parser.add_argument('--shots-per-round-policy', type=str, default=None,
                       help='Comma-separated main.py --shots_per_round_policy values (fixed_shots_to_lowest_scored_state, '
                            'fixed_shots_to_highest_scored_state, fixed_shots_to_highest_scored_state_only); with the threshold '
                            'rounds policy')
    parser.add_argument('--shots-per-round-policy-fixed-shots', type=str, default=None,
                       help='Comma-separated b values, shots (main.py --shots_per_round_policy_fixed_shots)')
    parser.add_argument('--shots-per-round-policy-score-floor', type=str, default=None,
                       help='Comma-separated score floors in the allocation score\'s unit (main.py --shots_per_round_policy_score_floor; '
                            'the lowest-scored rule only). Configs of the highest-scored rule with a floor are skipped as invalid')
    parser.add_argument('--en-csf-angle-reference', type=str, default=None,
                       help='Comma-separated en-csf angle references (main.py --en_csf_angle_reference: '
                            f'{", ".join(sorted(EN_CSF_ANGLE_REFERENCES))}; en_csf_angle_options.py)')
    parser.add_argument('--en-csf-angle-cap-magnitude', type=str, default=None,
                       help='Comma-separated en-csf angle caps (main.py --en_csf_angle_cap_magnitude: '
                            f'{", ".join(sorted(EN_CSF_ANGLE_CAP_MAGNITUDES))}; default: quarter_pi). One value per results '
                            'directory: main.py writes no file token for it')
    parser.add_argument('--ucsf-pair-excitation-order', type=str, default=None,
                       help='Comma-separated orders of each UCSF\'s pair rotations (main.py --ucsf_pair_excitation_order: '
                            f'{", ".join(UCSF_PAIR_EXCITATION_ORDERS)}; default: {SELECT_IA_PAIRS_ENERGY_LOOP_ORDER}, what every '
                            'record without an order ran, not main.py\'s default). One '
                            'value per results directory: main.py writes no file token for it')
    parser.add_argument('--ucsf-pair-excitation-order-seed', type=str, default=None,
                       help='Comma-separated seeds of --ucsf-pair-excitation-order uniform_random (main.py '
                            '--ucsf_pair_excitation_order_seed). One value per results directory')
    parser.add_argument('--per-state-seeding', type=str, default='false',
                       help='Comma-separated true/false values: draw each state\'s shots (per round) '
                            'from its own RNG stream default_rng([seed, round, state]) instead of one '
                            'stream shared by all states (forwarded to main.py as --per_state_seeding '
                            'when true). Runs that share a seed then share every draw their allocations '
                            'allow, which makes comparisons across scorers/budgets paired; the law of each '
                            'run is unchanged (docs/per_state_seeding.tex). Needs --seed or --replicates '
                            '(default: "false")')
    parser.add_argument('--flat-sampling-within-each-state', type=str, default='false',
                       help='Comma-separated true/false values: draw each state\'s shots with probability 1/n over the n '
                            'determinants it lists instead of |c|^2 (forwarded to main.py as '
                            '--flat_sampling_within_each_state when true; default: "false")')
    parser.add_argument('--explicit-access-to-qsense-amplitudes', type=str, default='true',
                       help='Comma-separated true/false values controlling whether the "en", "en_config" and "residual_norm" scorers '
                            'weights each unseen determinant\'s EN correction by its true sampling '
                            'probability (true, the default) or treats every unseen determinant '
                            'equally (false, an ablation). Forwarded to main.py as '
                            '--no_explicit_access_to_qsense_amplitudes when false. Only used when '
                            '--adaptive-sampling-scorer is en, en_config or residual_norm (default: "true")')
    parser.add_argument('--eigensolver-tol', type=str, default=None,
                       help='Comma-separated ARPACK tol value(s), forwarded as main.py '
                            '--eigensolver_tol. Applies to every method (uniform included, via '
                            'the final diagonalization), not just adaptive scorers. Omitted '
                            '(default None) reproduces each main.py call site\'s own historical '
                            'literal.')

    # Execution settings
    parser.add_argument('--n-jobs', type=int, default=8,
                       help='Number of parallel jobs (default: 8)')
    parser.add_argument('--sequential', action='store_true',
                       help='Run sequentially instead of parallel')
    parser.add_argument('--per-distance-folders',
                        action=argparse.BooleanOptionalAction, default=True,
                        help='Organize results into per-stretch-distance subfolders '
                             '(default: True). Pass --no-per-distance-folders to write '
                             'everything directly into --output-dir.')
    parser.add_argument("--replicates", type=int, default=1,
                       help="Number of replicates for each parameter combination (default: 1)")
    parser.add_argument('--residual-couplings-kept-across-rounds-gib', type=float, default=None,
                        help='Forwarded to main.py --residual_couplings_kept_across_rounds_gib (memory for the couplings a '
                             'round residual keeps; 0 keeps none). Not part of a run\'s identity: results are the same to the '
                             'last bit. Omitted: main.py\'s own value.')
    parser.add_argument('--nparal', type=int, default=None,
                   help='OS processes per worker passed to main.py as --nparal (a nested joblib '
                        'loky pool, not threads); each of --n-jobs outer workers spawns its own '
                        'nparal-way inner pool, so total concurrent processes can reach '
                        'n_jobs * nparal (default: n_jobs/n_jobs = 1)')

    args = parser.parse_args()
    if args.export_subspace_ground_states and not (args.sample_only or args.from_samples):
        # main.py exports the rounds' psi_0 in a sample-only call and the final state in a read_only one, never in one full call
        parser.error('--export-subspace-ground-states needs --sample-only or --from-samples')
    return args


def parse_bool_list(bool_str: str) -> List[bool]:
    """Parse comma-separated boolean string."""
    return [s.strip().lower() in ('true', '1', 'yes') for s in bool_str.split(',')]


def parse_int_list(int_str: str) -> List[int]:
    """Parse comma-separated integer string."""
    return [int(s.strip()) for s in int_str.split(',')]


def parse_float_list(float_str: str) -> List[float]:
    """Parse comma-separated float string."""
    return [float(s.strip()) for s in float_str.split(',')]


def parse_str_list(str_str: str, choices: Optional[Tuple[str, ...]] = None) -> List[str]:
    """Parse comma-separated string list, optionally validated against choices."""
    values = [s.strip() for s in str_str.split(',')]
    if choices is not None:
        bad = [v for v in values if v not in choices]
        if bad:
            raise ValueError(f"Invalid value(s) {bad}; must be one of {choices}")
    return values


def parse_csf_active_spaces(s: str) -> List[Tuple[int, int]]:
    """Parse a JSON-encoded list of [lowest_mo_csf, highest_mo_csf] pairs.

    Expected format: "[[2,8],[4,7]]"
    Each inner list/tuple is (lowest_mo_csf, highest_mo_csf).
    """
    parsed = json.loads(s)
    return [(int(lo), int(hi)) for lo, hi in parsed]


def parse_seniorities_sets(s: str) -> List[Tuple[int, ...]]:
    """Parse a JSON-encoded list of explicit seniority-target lists.

    Expected format: "[[10],[0,4,10]]"
    Each inner list is one set of target seniorities, forwarded directly as
    main.py's --seniorities (comma-joined). This supersedes --max-seniority's
    contiguous 0..max_seniority range for that grid entry — only the listed
    seniorities are ever generated (e.g. seniority 10 alone, without also
    generating 0, 2, 4, 6, 8).
    """
    parsed = json.loads(s)
    return [tuple(int(x) for x in group) for group in parsed]


def build_allocation_mode_list():
    """The allocation modes of a sweep, one dimension of the parameter grid: only the uniform one since 2026-11-18, when the
    allocations fitted to the exact FCI state (clairvoyant, exponential and Boltzmann models; main.py flags) were removed."""
    return [('uniform',)]


def expand_allocation_mode(config):
    """Expand an 'allocation_mode' tuple into individual config keys.

    If the config was loaded from a JSONL file (no 'allocation_mode' key),
    it is returned unchanged.
    """
    mode = config.pop('allocation_mode', None)
    if mode is None:
        return config  # already has individual keys (e.g. loaded from JSONL)

    if mode[0] != 'uniform':
        raise ValueError(f"Unknown allocation mode: {mode[0]}")
    # The keys of the removed allocation modes stay in every record, False: records written before 2026-11-18 hold them, and
    # the resume key (config_to_key) and sqdlab's prior knob read them.
    config['clairvoyant'] = False
    config['approx_clairvoyance_exp'] = False
    config['approx_clairvoyance_boltzmann'] = False

    return config


def round_policy_ranges(args) -> Dict[str, List[Any]]:
    """The grid dimensions of the rounds and shots-per-round policies that the call sets (main.py's defaults otherwise); invalid
    combinations (a floor with the highest-scored rule) are dropped by validate_config."""
    ranges = {'rounds_policy': _split_or_none(getattr(args, 'rounds_policy', None), str),
              'rounds_policy_energy_lowering_threshold': _split_or_none(getattr(args, 'rounds_policy_energy_lowering_threshold', None), float),
              'shots_per_round_policy': _split_or_none(getattr(args, 'shots_per_round_policy', None), str),
              'shots_per_round_policy_fixed_shots': _split_or_none(getattr(args, 'shots_per_round_policy_fixed_shots', None), int),
              'shots_per_round_policy_score_floor': _split_or_none(getattr(args, 'shots_per_round_policy_score_floor', None), float)}
    return {name: values for name, values in ranges.items() if values is not None}


def build_param_ranges_from_args(args, n_orbitals: int) -> Dict[str, List[Any]]:
    """Build parameter ranges dictionary from command-line arguments."""
    # Parse all lists
    lowest_mo_ucsf_list = parse_int_list(args.lowest_mo_ucsf)

    # CSF active-space pairs: --csf-active-spaces supersedes --lowest-mo-csf /
    # --highest-mo-csf.  When the new argument is absent we fall back to the
    # legacy behaviour: full cartesian product of the two separate lists.
    if getattr(args, 'csf_active_spaces', None):
        csf_active_space_list = parse_csf_active_spaces(args.csf_active_spaces)
    else:
        lowest_mo_csf_list = parse_int_list(args.lowest_mo_csf)
        highest_mo_csf_list = parse_int_list(args.highest_mo_csf)
        csf_active_space_list = list(product(lowest_mo_csf_list, highest_mo_csf_list))
    highest_mo_ucsf_list = [n_orbitals - 1] if args.highest_mo_ucsf == 'auto' else parse_int_list(args.highest_mo_ucsf)

    # Explicit seniorities sets (--seniorities-sets) supersede --max-seniority as
    # the seniority dimension of the grid. When present, 'max_seniority' becomes
    # a single-element [None] placeholder — generate_parameter_grid derives a
    # real value from each seniorities tuple purely for validation/naming, since
    # main.py ignores --max_seniority once --seniorities is forwarded.
    seniorities_sets_list = (
        parse_seniorities_sets(args.seniorities_sets) if getattr(args, 'seniorities_sets', None) else None
    )
    max_seniority_list = [None] if seniorities_sets_list is not None else parse_int_list(args.max_seniority)
    shots_list = parse_int_list(args.shots)
    # --rounds-policy until_energy_lowering_below_threshold: main.py gets no --shots and no --adaptive_n_rounds (round_policy_ranges)
    rounds_policy_list = _split_or_none(getattr(args, 'rounds_policy', None), str)
    if rounds_policy_list is not None and len(rounds_policy_list) != 1:
        raise ValueError(f"--rounds-policy takes one value per call, got {rounds_policy_list}")
    threshold_ends_runs = rounds_policy_list is not None and ends_by_a_threshold({'rounds_policy': rounds_policy_list[0]})
    if threshold_ends_runs:
        shots_list = [None]
    mp2_ampld_thrsh_list = parse_float_list(args.mp2_ampld_thrsh)
    csf_span_weight_threshold_list = (parse_float_list(args.csf_span_weight_threshold)
                                      if getattr(args, 'csf_span_weight_threshold', None) is not None else None)
    enrich_samples_list = parse_bool_list(args.enrich_samples)
    enforce_spin_symmetry_list = parse_bool_list(getattr(args, 'enforce_spin_symmetry', 'false'))
    split_spins = parse_bool_list(args.split_spins)
    avo_list = parse_bool_list(args.avo)
    pair_amplitude_source_list = parse_str_list(args.pair_amplitude_source, choices=('mp2', 'en', 'en-csf', 'uniform'))
    theta_ref_seniority_list = (
        [None] if args.theta_ref_seniority in (None, 'auto')
        else [None if v == 'auto' else int(v) for v in args.theta_ref_seniority.split(',')]
    )
    theta_ref_hf_list = parse_bool_list(getattr(args, 'theta_ref_hf', 'false'))
    supplement_en_by_mp2_list = parse_bool_list(getattr(args, 'supplement_en_by_mp2', 'false'))
    en_csf_angle_cap_magnitude_list = _split_or_none(getattr(args, 'en_csf_angle_cap_magnitude', None), str)
    if en_csf_angle_cap_magnitude_list is not None:
        unknown = sorted(set(en_csf_angle_cap_magnitude_list) - set(EN_CSF_ANGLE_CAP_MAGNITUDES))
        if unknown:
            raise ValueError(f"unknown --en-csf-angle-cap-magnitude {unknown}; known: {sorted(EN_CSF_ANGLE_CAP_MAGNITUDES)}")
    ucsf_pair_excitation_order_list = _split_or_none(getattr(args, 'ucsf_pair_excitation_order', None), str)
    if ucsf_pair_excitation_order_list is not None:
        unknown = sorted(set(ucsf_pair_excitation_order_list) - set(UCSF_PAIR_EXCITATION_ORDERS))
        if unknown:
            raise ValueError(f"unknown --ucsf-pair-excitation-order {unknown}; known: {list(UCSF_PAIR_EXCITATION_ORDERS)}")
        if len(ucsf_pair_excitation_order_list) > 1:
            raise ValueError("--ucsf-pair-excitation-order: one order per results directory (main.py's file names carry no token)")
    ucsf_pair_excitation_order_seed_list = _split_or_none(getattr(args, 'ucsf_pair_excitation_order_seed', None), int)
    if ucsf_pair_excitation_order_seed_list is not None:
        if len(ucsf_pair_excitation_order_seed_list) > 1:
            raise ValueError("--ucsf-pair-excitation-order-seed: one seed per results directory")
        if ucsf_pair_excitation_order_list != ['uniform_random']:
            raise ValueError("--ucsf-pair-excitation-order-seed only goes with --ucsf-pair-excitation-order uniform_random")
    seed_list = [None] if args.seed is None else parse_int_list(args.seed)
    per_state_seeding_list = parse_bool_list(getattr(args, 'per_state_seeding', 'false'))
    flat_sampling_within_each_state_list = parse_bool_list(getattr(args, 'flat_sampling_within_each_state', 'false'))
    if True in per_state_seeding_list and seed_list == [None] and getattr(args, 'replicates', 1) <= 1:
        raise ValueError("--per-state-seeding true needs --seed (or --replicates, which assigns seeds)")
    eigensolver_tol_list = (
        [None] if getattr(args, 'eigensolver_tol', None) is None
        else parse_float_list(args.eigensolver_tol)
    )

    allocation_modes = build_allocation_mode_list()

    export_allocation = getattr(args, 'export_allocation', False)
    export_round_history = getattr(args, 'export_round_history', False)
    export_pair_amplitudes = getattr(args, 'export_pair_amplitudes', False)
    export_subspace_ground_states = getattr(args, 'export_subspace_ground_states', False)

    # Build adaptive sampling dimension. --adaptive-sampling is a comma-separated
    # bool list (like --split-spins/--avo/--enrich-samples) so "true,false" sweeps
    # both the uniform baseline and adaptive reallocation in the same grid.
    adaptive_sampling_list = parse_bool_list(getattr(args, 'adaptive_sampling', 'false'))
    if threshold_ends_runs and False in adaptive_sampling_list:
        # such a call gives main.py no --shots, which a run without adaptive sampling needs
        raise ValueError("--rounds-policy until_energy_lowering_below_threshold needs --adaptive-sampling true only")
    if True in adaptive_sampling_list:
        adaptive_scorer_list = [s.strip() for s in args.adaptive_sampling_scorer.split(',')]
        exploration_list = parse_float_list(args.exploration)
        if any(e != 0 for e in exploration_list):
            raise ValueError("--exploration is retired; use --first-round-uniform-frac")
        adaptation_list = parse_float_list(args.adaptation)
        adaptive_n_rounds_list = [None] if threshold_ends_runs else parse_int_list(args.adaptive_n_rounds)
        en_bandit_window_list = parse_int_list(args.en_bandit_window)
        en_bandit_beta_list = parse_float_list(args.en_bandit_beta)
        en_bandit_skip_unfunded_list = parse_bool_list(
            getattr(args, 'en_bandit_skip_unfunded', 'false'))
        explicit_access_to_qsense_amplitudes_list = parse_bool_list(
            getattr(args, 'explicit_access_to_qsense_amplitudes', 'true'))
        enrich_between_rounds_list = parse_bool_list(
            getattr(args, 'enrich_between_rounds', 'false'))
        initial_sectors_list = _split_or_none(getattr(args, 'initial_sectors', None), str)
        seed_reference_determinant_list = _split_or_none(getattr(args, 'seed_reference_determinant', None), str)
        seed_reference_name_list = _split_or_none(getattr(args, 'seed_reference_name', None), str)
        seed_reference_pairing_errors(seed_reference_determinant_list, seed_reference_name_list)
        first_round_uniform_frac_list = _split_or_none(getattr(args, 'first_round_uniform_frac', None), str)
        sector_admission_scorer_list = _split_or_none(getattr(args, 'sector_admission_scorer', None), str)
        sector_admission_threshold_list = _split_or_none(getattr(args, 'sector_admission_threshold', None), float)
        en_csf_angle_reference_list = _split_or_none(getattr(args, 'en_csf_angle_reference', None), str)
    else:
        adaptive_scorer_list = None
        exploration_list = None
        adaptation_list = None
        adaptive_n_rounds_list = None
        en_bandit_window_list = None
        en_bandit_beta_list = None
        en_bandit_skip_unfunded_list = None
        explicit_access_to_qsense_amplitudes_list = None
        enrich_between_rounds_list = None
        initial_sectors_list = first_round_uniform_frac_list = seed_reference_determinant_list = seed_reference_name_list = None
        sector_admission_scorer_list = sector_admission_threshold_list = None
        en_csf_angle_reference_list = None

    # Build orbital-rotation dimension, same "true,false" sweep pattern as
    # adaptive_sampling above. Not offered for --sample-only: main.py exits
    # (after writing the sample file) before it ever reaches diagonalization,
    # so --rotate_orbitals has nothing to act on in that mode.
    rotate_orbitals_list = parse_bool_list(getattr(args, 'rotate_orbitals', 'false'))
    if True in rotate_orbitals_list:
        rotation_gradient_method_list = [s.strip() for s in args.rotation_gradient_method.split(',')]
        rotation_max_macro_list = parse_int_list(args.rotation_max_macro)
    else:
        rotation_gradient_method_list = None
        rotation_max_macro_list = None

    if args.sample_only:
        print("Constructing without enrich_samples and split_spins since --sample-only was specified")
    # keys in grid order; --sample-only has no enrich_samples, split_spins or rotation (main.py exits after sampling)
    param_ranges = {
        'csf_active_space': csf_active_space_list,
        'lowest_mo_ucsf': lowest_mo_ucsf_list,
        'highest_mo_ucsf': highest_mo_ucsf_list,
        'max_seniority': max_seniority_list,
        'shots': shots_list,
        'mp2_ampld_thrsh': mp2_ampld_thrsh_list,
        'no_pairs': [args.no_pairs],
        **({} if args.sample_only else {'enrich_samples': enrich_samples_list}),
        'enforce_spin_symmetry': enforce_spin_symmetry_list,
        'avo': avo_list,
        'pair_amplitude_source': pair_amplitude_source_list,
        **({} if args.sample_only else {'split_spins': split_spins}),
        'seed': seed_list,
        'per_state_seeding': per_state_seeding_list,
        'flat_sampling_within_each_state': flat_sampling_within_each_state_list,
        'nparal': [args.nparal if args.nparal is not None else 1],
        'allocation_mode': allocation_modes,
        'export_allocation': [export_allocation],
        'export_round_history': [export_round_history],
        'export_pair_amplitudes': [export_pair_amplitudes],
        'export_subspace_ground_states': [export_subspace_ground_states],
        'eigensolver_tol': eigensolver_tol_list,
    }
    if args.sample_only:
        param_ranges['sample_only'] = [True]
    if getattr(args, 'build_the_ucsf_cache_entry_only', False):
        if not (args.sample_only and getattr(args, 'cache_dir', None)):
            raise ValueError("--build-the-ucsf-cache-entry-only goes with --sample-only and --cache-dir")
        param_ranges['build_the_ucsf_cache_entry_only'] = [True]
    if seniorities_sets_list is not None:
        param_ranges['seniorities'] = seniorities_sets_list
    if csf_span_weight_threshold_list is not None:
        param_ranges['csf_span_weight_threshold'] = csf_span_weight_threshold_list
    # Only a grid dimension when en-csf is actually being swept: otherwise
    # it would multiply every mp2/en config into byte-identical duplicates
    # (generate_parameter_grid normalises it away, but not adding it at all
    # is cheaper and clearer).
    if 'en-csf' in pair_amplitude_source_list:
        param_ranges['theta_ref_seniority'] = theta_ref_seniority_list
        param_ranges['theta_ref_hf'] = theta_ref_hf_list
        if getattr(args, 'theta_ref_determinant', None) is not None:
            param_ranges['theta_ref_determinant'] = [args.theta_ref_determinant]
        param_ranges['supplement_en_by_mp2'] = supplement_en_by_mp2_list
        if en_csf_angle_cap_magnitude_list is not None:
            param_ranges['en_csf_angle_cap_magnitude'] = en_csf_angle_cap_magnitude_list
    if ucsf_pair_excitation_order_list is not None:
        param_ranges['ucsf_pair_excitation_order'] = ucsf_pair_excitation_order_list
    if ucsf_pair_excitation_order_seed_list is not None:
        param_ranges['ucsf_pair_excitation_order_seed'] = ucsf_pair_excitation_order_seed_list
    param_ranges['adaptive_sampling'] = adaptive_sampling_list
    if True in adaptive_sampling_list:
        param_ranges['adaptive_sampling_scorer'] = adaptive_scorer_list
        param_ranges['exploration'] = exploration_list
        param_ranges['adaptation'] = adaptation_list
        param_ranges['adaptive_n_rounds'] = adaptive_n_rounds_list
        if any(s in ('en_bandit_loo', 'en_bandit_block', 'en_bandit_loo_goodturing') for s in adaptive_scorer_list):
            param_ranges['en_bandit_window'] = en_bandit_window_list
            param_ranges['en_bandit_beta'] = en_bandit_beta_list
            param_ranges['en_bandit_skip_unfunded'] = en_bandit_skip_unfunded_list
        if any(s in SCORERS_WITH_AMPLITUDE_ACCESS for s in adaptive_scorer_list):
            param_ranges['explicit_access_to_qsense_amplitudes'] = explicit_access_to_qsense_amplitudes_list
        param_ranges['enrich_between_rounds'] = enrich_between_rounds_list
        for _name, _values in (('initial_sectors', initial_sectors_list),
                               ('seed_reference_determinant', seed_reference_determinant_list),
                               ('seed_reference_name', seed_reference_name_list),
                               ('first_round_uniform_frac', first_round_uniform_frac_list),
                               ('sector_admission_scorer', sector_admission_scorer_list),
                               ('sector_admission_threshold', sector_admission_threshold_list),
                               ('en_csf_angle_reference', en_csf_angle_reference_list)):
            if _values is not None:
                param_ranges[_name] = _values
        param_ranges.update(round_policy_ranges(args))
    if not args.sample_only:
        param_ranges['rotate_orbitals'] = rotate_orbitals_list
        if True in rotate_orbitals_list:
            param_ranges['rotation_gradient_method'] = rotation_gradient_method_list
            param_ranges['rotation_max_macro'] = rotation_max_macro_list

    return param_ranges

def remap_config_paths(
    config: Dict[str, Any],
    pattern: str,
    replacement: str,
    fields: Optional[List[str]] = None,
) -> Dict[str, Any]:
    """Apply re.sub(pattern, replacement) to path-valued fields in a config dict.

    Useful when SD files were generated on a cluster with different absolute
    paths and need to be replayed locally.

    Args:
        config:      Config dict to patch (shallow-copied; original is not mutated).
        pattern:     Regex pattern to match inside path strings.
        replacement: Replacement string (supports backreferences like \\1).
        fields:      Which fields to remap. Defaults to the two that carry
                     cluster-absolute paths: ['input_molecule', 'orbene_input'].
                     'read_from' is intentionally excluded — couples_therapist
                     already sets it to the local sd_file_path.
    """
    if fields is None:
        fields = ['input_molecule', 'orbene_input']
    config = config.copy()
    for field in fields:
        val = config.get(field)
        if val is not None:
            config[field] = re.sub(pattern, replacement, str(val))
    return config

if __name__ == "__main__":
    
    # Parse command-line arguments
    args = parse_args() if len(sys.argv) > 1 else None

    print(f"\n{'='*60}")
    print(f"Parameter Sweep Configuration aaaaa")
    print(f"{'='*60}\n")
    
    # ============================================
    # MOLECULE INPUT OPTIONS
    # ============================================
    if args and args.molecule_input:
        # CLI mode: use command-line arguments
        molecule_input = args.molecule_input
        orbene_input = args.orbene_input  # None if not provided
        orbene_source = args.orbene_source
        cache_dir = args.cache_dir  # None if not provided (caching disabled)
    else:
        # Config mode: use default configuration
        # Option 1: Single molecule file
        # molecule_input = "hamiltonians/N2_2A_10o10e_FCIDUMP"
        
        # Option 2: Directory containing FCIDUMP files
        molecule_input = "/workspace/hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_with_orbenes_and_orbital_rotations"

        # Option 3: List of specific molecule paths
        # molecule_input = [
        #     "hamiltonians/N2_2A_10o10e_FCIDUMP",
        #     "hamiltonians/H2O_FCIDUMP",
        #     "hamiltonians/LiH_FCIDUMP",
        # ]

        # Per-molecule sidecar auto-detection: each rotated-basis FCIDUMP in this
        # directory has its own "<...>_orbenes.npy" sidecar (a non-standard name),
        # symlinked to the "<FCIDUMP path>_mo_energy.npy" convention main.py's
        # auto-detection looks for, so orbene_input is left unset here (a single
        # global path wouldn't be correct across the 3 different geometries).
        orbene_input = None
        # 'sidecar' (not 'auto'): main.py raises FileNotFoundError instead of
        # silently falling back to the Path-2 (diag_h1) approximate orbital
        # energies if any geometry's "_mo_energy.npy" sidecar symlink is ever
        # missing/broken — fail loudly rather than quietly using approximate orbene.
        orbene_source = 'sidecar'
        # Kept alongside the sweep's own results (not the shared top-level default)
        # so the whole experiment — results + the CSF/UCSF cache that produced
        # them — is self-contained under one folder for later analysis.
        cache_dir = "experiments/N2_compare_all_new_orbenes_and_rotated/ucsf_cache"

    # Discover all molecule paths to sweep over
    molecule_paths = discover_molecule_paths(molecule_input)
    print(f"Discovered {len(molecule_paths)} molecule(s) for parameter sweep!")
    if not molecule_paths:
        print("Error: No molecule files found!")
        exit(1)
    
    # Get n_orbitals and n_electrons from first molecule
    n_orbitals, n_electrons = read_molecule_info(molecule_paths[0])
    print(f"Number of orbitals: {n_orbitals}, Number of electrons: {n_electrons}")
    
    # Validate that all molecules have the same number of orbitals and electrons
    if len(molecule_paths) > 1:
        print(f"\nValidating {len(molecule_paths)} molecules have matching dimensions...")
        for mol_path in molecule_paths[1:]:
            mol_orbs, mol_elecs = read_molecule_info(mol_path)
            if mol_orbs != n_orbitals or mol_elecs != n_electrons:
                raise ValueError(
                    f"Molecule dimension mismatch!\n"
                    f"  {molecule_paths[0].name}: {n_orbitals} orbitals, {n_electrons} electrons\n"
                    f"  {mol_path.name}: {mol_orbs} orbitals, {mol_elecs} electrons\n"
                    f"All molecules must have the same number of orbitals and electrons."
                )
        print("✓ All molecules have matching dimensions\n")

    # Build parameter ranges from CLI or config defaults
    if args:
        # CLI mode
        param_ranges = build_param_ranges_from_args(args, n_orbitals)
        output_base_dir = args.output_dir
        PARALLELIZATION = "sequential" if args.sequential else "joblib-loky"
        N_JOBS = args.n_jobs
        use_per_distance_folders = args.per_distance_folders
        n_replicates = args.replicates
    else:

        output_base_dir = "experiments/fe2s2_rotated_dmrg_ref"
        PARALLELIZATION = "joblib-loky"  # Options: "joblib-loky", "sequential"
        # Verified via /proc thread-level CPU-tick sampling that nparal=8 is idle
        # during the adaptive-sampling/EN-scoring phase (single-threaded Python
        # loop) — it only matters for CSF/UCSF generation, which the cache now
        # skips almost every run. So concurrency across configs, not nparal, is
        # what actually uses the 12 available cores. Capped at 4 (not 8-12) to
        # leave memory headroom: ~4.5GB free and large-shots (up to 10M) configs
        # can spike per-worker RSS well above the ~230MB seen at shots=1000.
        N_JOBS = 4
        use_per_distance_folders = True
        n_replicates = 3  # replicate_1/replicate_2 already completed; resume logic skips
                          # both, this run adds replicate_3 with fresh seeds.

        # Config mode
        param_ranges = {
            'csf_active_space': [(0, 9)],  # list of (lowest_mo_csf, highest_mo_csf) tuples
            'lowest_mo_ucsf': [0],
            'highest_mo_ucsf': [9],
            # Explicit seniorities sets (main.py --seniorities) supersede max_seniority's
            # contiguous 0..max_seniority range (see generate_parameter_grid). Sweeping
            # both the full contiguous range and a seniority-6-only set here for comparison.
            'max_seniority': [None],
            'seniorities': [(8,10), (6, 8, 10)],
            'shots': [1000, 10_000, 100_000, 1_000_000, 10_000_000],
            'no_pairs': [False],
            'split_spins': [False],
            'enrich_samples': [True],
            'avo': [False],
            'sample_only': [False],
            'seed': [42],
            'nparal': [8],
            'allocation_mode': build_allocation_mode_list(),
            'export_allocation': [True],
            'output_dir': [output_base_dir],
            'adaptive_sampling': [False, True],
            'adaptive_sampling_scorer': ["en", "en_bandit_loo", "en_bandit_block"] ,  # only relevant when adaptive_sampling=True; ignored otherwise
            'exploration': [0],
            'adaptation': [1.0],
            'adaptive_n_rounds': [4, 12],
            'en_bandit_window': [3, 1],   # sliding-window length W; only used when scorer='en_bandit_loo' or 'en_bandit_block'
            'en_bandit_beta': [0.0],   # UCB exploration coefficient β; only used when scorer='en_bandit_loo' or 'en_bandit_block'
        }

    # ============================================
    # VALIDATE ADAPTIVE SAMPLING PREREQUISITES
    # ============================================
    if True in param_ranges.get('adaptive_sampling', [False]):
        if param_ranges.get('exploration', [0.0])[0] + param_ranges.get('adaptation', [1.0])[0] != 1.0:
            print("ERROR: --adaptive-sampling requires exploration + adaptation == 1.0 (the only prior is the uniform one)")
            sys.exit(1)
        if any(s in ('en_bandit_loo', 'en_bandit_block', 'en_bandit_loo_goodturing') for s in param_ranges.get('adaptive_sampling_scorer', [])):
            bad_rounds = [n for n in param_ranges.get('adaptive_n_rounds', [4]) if n < 2]
            if bad_rounds:
                print(f"WARNING: en_bandit scorer with adaptive_n_rounds={bad_rounds} — "
                      "UCB never fires when n_rounds=1 (round 0 always falls back to uniform). "
                      "Consider using adaptive_n_rounds >= 2.")

    # ============================================
    # CONFIGURATION GENERATION OPTIONS
    # ============================================
    
    if args and args.from_samples:
        # Option B: Load from existing sampled SDs
        if not args.jsonl_dir or not args.sds_dir:
            print("Error: --from-samples requires --jsonl-dir and --sds-dir")
            sys.exit(1)
        scorer_filter = getattr(args, 'scorer_filter', None)
        if scorer_filter:
            print(f"Scorer filter active: only processing entries with adaptive_sampling_scorer='{scorer_filter}'")
        print(f"Loading configurations from existing sample in {args.jsonl_dir} and {args.sds_dir}...")

        path_remapper: Optional[Callable[[Dict[str, Any]], Dict[str, Any]]] = None
        if args.path_pattern is not None:
            _pat, _rep = args.path_pattern, args.path_replacement
            path_remapper = lambda cfg: remap_config_paths(cfg, _pat, _rep)

        configs = generate_param_grid_from_samples(
            args.jsonl_dir, args.sds_dir,
            scorer_filter=scorer_filter,
            path_remapper=path_remapper,
        )

        print(f"Loaded {len(configs)} configurations from samples.")
        if not configs:
            raise ValueError("No valid sample records with determinant files were found")
        # rotate_orbitals/rotation_gradient_method are diagonalization-only knobs
        # (main.py applies them after SD sampling), same category as split_spins/
        # enrich_samples above -- but unlike those two, --sample-only runs never
        # populate them in param_ranges (see the "Not offered for --sample-only"
        # branch above), so the loaded configs never carry them either. Without
        # adding them here, config.get('rotate_orbitals') is always falsy and
        # --rotate-orbitals/--rotation-gradient-method silently have no effect
        # in --from-samples mode.
        keys_that_dont_affect_how_we_sample_SD_but_affect_how_we_process_them = ['split_spins', 'enrich_samples', 'rotate_orbitals']
        if 'rotation_gradient_method' in param_ranges:
            keys_that_dont_affect_how_we_sample_SD_but_affect_how_we_process_them.append('rotation_gradient_method')
        if 'rotation_max_macro' in param_ranges:
            keys_that_dont_affect_how_we_sample_SD_but_affect_how_we_process_them.append('rotation_max_macro')
        configs = augment_param_grid(configs,
                                     {k: param_ranges[k] for k in keys_that_dont_affect_how_we_sample_SD_but_affect_how_we_process_them}, 
                                     keys_that_dont_affect_how_we_sample_SD_but_affect_how_we_process_them)
        # the processing knobs just crossed in can conflict with a sample's --enforce_spin_symmetry: drop those cells
        # here rather than launch runs main.py refuses (which would stay 'failed' and relaunch on every resume)
        for config in configs:
            conflict = enforce_spin_symmetry_conflict(config)
            if conflict:
                print(f"Skipping a from-samples config: {conflict}")
        configs = [config for config in configs if not enforce_spin_symmetry_conflict(config)]
        # Override nparal from CLI — JSONL configs carry the cluster value (e.g. 42)
        # which OOMs locally. Must happen after augment_param_grid since that
        # rebuilds configs from scratch and would restore the cluster value.
        if args.nparal is not None:
            for cfg in configs:
                cfg['nparal'] = args.nparal
        # the processing call decides, not the sample record: a sample written without it still gets its final state; a
        # split-spin cell (main.py has no export there) is processed without it
        for cfg in configs:
            cfg['export_subspace_ground_states'] = args.export_subspace_ground_states and not cfg.get('split_spins')
        if args.export_subspace_ground_states and any(cfg.get('split_spins') for cfg in configs):
            print("--export-subspace-ground-states: split-spin cells are processed without it (not implemented there)")
    else:
        # Option A: Generate fresh parameter grid across multiple molecules
        print(f"Generating parameter grid for sample only mode across multiple molecules...")
        configs = generate_parameter_grid_multi_molecule(molecule_input, param_ranges, orbene_input=orbene_input, orbene_source=orbene_source, cache_dir=cache_dir)

    # Expand allocation_mode tuples into individual config keys
    configs = [expand_allocation_mode(c) for c in configs]
    # a run-level setting like nparal, outside key_params: it changes memory and speed, never results
    if args.residual_couplings_kept_across_rounds_gib is not None:
        for cfg in configs:
            cfg['residual_couplings_kept_across_rounds_gib'] = args.residual_couplings_kept_across_rounds_gib

    # Drop adaptive-sampling configs that are invalid or redundant:
    #
    # Case 1 (wisdom > 0): adaptive + uniform prior is invalid — the wisdom
    #   budget would just replay the uniform prior, giving no benefit.  Keep
    #   only configs that have a meaningful non-uniform prior.
    #
    # Case 2 (wisdom == 0, i.e. exploration + adaptation == 1.0): the prior is
    #   completely ignored at runtime (wisdom budget = 0, round-0 adaptation
    #   falls back to uniform regardless of the prior).  So all non-uniform
    #   prior variants are *identical* to the uniform one — keep only the
    #   uniform-prior config and drop the duplicates.
    pre_filter = len(configs)

    def _wisdom_zero(c):
        return (c.get('exploration', 0.0) + c.get('adaptation', 0.0)) >= 1.0 - 1e-10

    def _has_nonuniform_prior(c):
        return c.get('clairvoyant') or c.get('approx_clairvoyance_exp') or c.get('approx_clairvoyance_boltzmann')

    configs = [
        c for c in configs
        if not c.get('adaptive_sampling')          # not adaptive → always keep
        or (not _wisdom_zero(c) and _has_nonuniform_prior(c))  # wisdom > 0 → needs non-uniform prior
        or (_wisdom_zero(c) and not _has_nonuniform_prior(c))  # wisdom == 0 → keep only the uniform-prior variant
    ]
    n_dropped = pre_filter - len(configs)
    if n_dropped:
        print(f"Dropped {n_dropped} redundant/invalid adaptive config(s):")
        print(f"  - adaptive + uniform prior + wisdom > 0  (prior has no role without wisdom budget)")
        print(f"  - adaptive + non-uniform prior + wisdom == 0  (prior is unused; kept uniform variant instead)")

    # Normalise en_bandit_window / en_bandit_beta / en_bandit_skip_unfunded to
    # None for the scorers in SCORERS_WITH_AMPLITUDE_ACCESS: main.py ignores those three
    # parameters for them, so every (en, window=w, beta=β, skip_unfunded=s)
    # variant is functionally identical.  Setting them to None and then
    # deduplicating by config key collapses all such variants to a single
    # canonical entry.  Same idea in reverse for
    # explicit_access_to_qsense_amplitudes: main.py only consults it for
    # those scorers (see ReoptScorerArgs), so every (en_bandit_*,
    # explicit_access_to_qsense_amplitudes=X) variant is functionally
    # identical -- normalise it to None for any other scorer.
    # None is safe downstream:
    #   - run_single_experiment guards --en_bandit_window/--en_bandit_beta/
    #     --en_bandit_skip_unfunded behind
    #     `scorer in ('en_bandit_loo', 'en_bandit_block', 'en_bandit_loo_goodturing')`,
    #     and --no_explicit_access_to_qsense_amplitudes behind SCORERS_WITH_AMPLITUDE_ACCESS,
    #     so None is never forwarded to the CLI.
    #   - config_to_key already uses config.get(k, None) as its default.
    #   - JSONL serialises None as null; pd.to_numeric(..., errors='coerce')
    #     in the analysis notebook converts null → NaN cleanly.
    # Same idea for rotation_gradient_method/rotation_max_macro: both are
    # no-ops unless rotate_orbitals is True, so every (rotate_orbitals=False,
    # rotation_gradient_method=X, rotation_max_macro=Y) variant is
    # functionally identical -- normalise both to None and dedup below.
    _pre_en_dedup = len(configs)
    _seen_keys: set = set()
    _deduped = []
    for _c in configs:
        if _c.get('adaptive_sampling') and _c.get('adaptive_sampling_scorer') in SCORERS_WITH_AMPLITUDE_ACCESS:
            _c = {**_c, 'en_bandit_window': None, 'en_bandit_beta': None, 'en_bandit_skip_unfunded': None}
        elif _c.get('adaptive_sampling'):
            _c = {**_c, 'explicit_access_to_qsense_amplitudes': None}
        if not _c.get('rotate_orbitals'):
            _c = {**_c, 'rotation_gradient_method': None, 'rotation_max_macro': None}
        _key = config_to_key(_c, include_seed=True)
        if _key not in _seen_keys:
            _seen_keys.add(_key)
            _deduped.append(_c)
    configs = _deduped
    _en_dedup_dropped = _pre_en_dedup - len(configs)
    if _en_dedup_dropped:
        print(f"Dropped {_en_dedup_dropped} duplicate config(s) "
              f"(en_bandit_window/beta normalised to None for {SCORERS_WITH_AMPLITUDE_ACCESS}, "
              f"explicit_access_to_qsense_amplitudes normalised to None for "
              f"the other scorers, rotation_gradient_method/rotation_max_macro "
              f"normalised to None when rotate_orbitals=False).")

    print(f"Generated {len(configs)} valid configurations.")
    if args:
        if args.rotation_engine is not None:
            configs = [{**c, 'rotation_engine': args.rotation_engine} if c.get('rotate_orbitals') else c for c in configs]
        configs = with_one_runs_rotation_files(configs, args.rotation_checkpoint, args.rotation_resume_from, n_replicates)
        
    # ============================================
    # REPLICATE LOOP
    # ============================================
    match_seed = bool(args and args.match_seed)
    if match_seed and n_replicates != 1:
        raise ValueError("--match-seed requires --replicates 1; launch each seeded replicate separately")
    any_failures = False
    for replicate_idx in range(1, n_replicates + 1):
        if n_replicates > 1:
            print(f"\n{'='*60}")
            print(f"REPLICATE {replicate_idx} / {n_replicates}")
            print(f"{'='*60}\n")

        # When called with --from-samples and a single replicate the caller
        # already passes the specific replicate directory as --output-dir, so
        # we must NOT add another replicate_N level (that would double-nest).
        if args and getattr(args, 'from_samples', False) and n_replicates == 1:
            replicate_base_dir = Path(output_base_dir)
        else:
            replicate_base_dir = Path(output_base_dir) / f"replicate_{replicate_idx}" if n_replicates > 1 else Path(output_base_dir)

        # ============================================
        # ORGANIZE BY DISTANCE IF REQUESTED
        # ============================================
        if use_per_distance_folders and len(molecule_paths) > 0:
            # Group configs by molecule/distance
            configs_by_distance = {}
            for config in configs:
                mol_path = Path(config['input_molecule'])
                distance = extract_stretch_distance(mol_path)
                if distance not in configs_by_distance:
                    configs_by_distance[distance] = []
                configs_by_distance[distance].append(config)
            
            print(f"\n{'='*60}")
            print(f"Organizing {len(configs)} configs into {len(configs_by_distance)} distance folders")
            for dist, cfgs in sorted(configs_by_distance.items()):
                print(f"  {dist}: {len(cfgs)} configs")
            print(f"{'='*60}\n")
        else:
            # Single folder for all results
            configs_by_distance = {'all': configs}
        
        # ============================================
        # RUN SWEEP FOR EACH DISTANCE GROUP
        # ============================================
        for distance_label, distance_configs in configs_by_distance.items():
            if use_per_distance_folders:
                results_dir = replicate_base_dir / f"Results_{distance_label}_stretch"
                results_dir.mkdir(parents=True, exist_ok=True)
            else:
                results_dir = replicate_base_dir
                results_dir.mkdir(parents=True, exist_ok=True)
            
            print(f"\n{'='*60}")
            print(f"Processing distance group: {distance_label} (replicate {replicate_idx}/{n_replicates})")
            print(f"Results directory: {results_dir}")
            print(f"{'='*60}\n")
            
            # Build descriptive sweep identifier (mirrors unique_id_for_this_run pattern)
            if distance_configs:
                _rv = lambda vals: str(vals[0]) if len(vals) == 1 else f"{vals[0]}-{vals[-1]}"
                _mol_stem = Path(distance_configs[0]['input_molecule']).stem
                _csf_lo  = _rv(sorted({c['lowest_mo_csf']   for c in distance_configs}))
                _csf_hi  = _rv(sorted({c['highest_mo_csf']  for c in distance_configs}))
                _ucsf_lo = _rv(sorted({c['lowest_mo_ucsf']  for c in distance_configs}))
                _ucsf_hi = _rv(sorted({c['highest_mo_ucsf'] for c in distance_configs}))
                _sen     = _rv(sorted({c['max_seniority']   for c in distance_configs}))
                _shots   = (_rv(sorted({shots_tag_of_config(c) for c in distance_configs}))      # bmax100000, ...
                            if any(ends_by_a_threshold(c) for c in distance_configs)
                            else _rv(sorted({c['shots']           for c in distance_configs})))
                _mode    = "sampleonly" if distance_configs[0].get('sample_only') else "full"
                _scorers = sorted({c.get('adaptive_sampling_scorer', '-') for c in distance_configs if c.get('adaptive_sampling')})
                _scorer_tag = f"_scorer{'_'.join(_scorers)}" if _scorers else ""
                sweep_descriptor = (
                    f"{_mol_stem}_csf{_csf_lo}-{_csf_hi}_ucsf{_ucsf_lo}-{_ucsf_hi}"
                    f"_sen{_sen}_shots{_shots}_{_mode}{_scorer_tag}"
                )
            else:
                sweep_descriptor = "sweep"

            # Use JSON Lines format (.jsonl) for streaming results
            timestamp = time.strftime("%Y%m%d%H")
            if args and args.results_file:
                results_file = results_dir / args.results_file
            else:
                results_file = results_dir / f"param_sweep_results_{sweep_descriptor}_{timestamp}.jsonl"
            
            # ============================================
            # CRASH RECOVERY: Check for existing results
            # ============================================
            completed_configs, failed_configs = load_completed_configs(str(results_file), include_seed=match_seed)
            # en-csf runs under the current pi/4 cap rule must not share a results directory (and file names) with runs
            # made under an older one (bug ledger O-31; owner 2026-10-20: fresh sweep roots). It sees finished records
            # only: a driver of the old code still running in the same directory is not detected.
            other_cap_rules = en_csf_angle_cap_rules_of_sampling_records(str(results_file)) - {EN_CSF_ANGLE_CAP}
            if other_cap_rules and any(c.get('pair_amplitude_source') == 'en-csf' and not c.get('read_only')
                                       for c in distance_configs):
                sys.exit(f"{results_dir} holds en-csf runs made under the pi/4 cap rule(s) {sorted(other_cap_rules)}; "
                         f"runs under the current rule ({EN_CSF_ANGLE_CAP}) would overwrite their files. Use a fresh "
                         "output directory (sweep root).")
            # likewise one cap magnitude per directory (main.py's file names carry no token for it)
            magnitude_of = lambda c: current_en_csf_angle_cap_magnitude(c.get('en_csf_angle_cap_magnitude'))
            magnitudes = (en_csf_angle_cap_rules_of_sampling_records(str(results_file), of=magnitude_of)
                          | {magnitude_of(c) for c in distance_configs
                             if c.get('pair_amplitude_source') == 'en-csf' and not c.get('read_only')})
            if len(magnitudes) > 1:
                sys.exit(f"{results_dir} would hold en-csf runs of several angle cap magnitudes {sorted(magnitudes)}, whose "
                         "files have the same names. One magnitude per output directory.")
            # likewise one pair order (and seed) per directory (main.py's file names carry no token for it either)
            order_of = lambda c: (c.get('ucsf_pair_excitation_order') or SELECT_IA_PAIRS_ENERGY_LOOP_ORDER,
                                  c.get('ucsf_pair_excitation_order_seed'))
            pair_orders = (en_csf_angle_cap_rules_of_sampling_records(str(results_file), of=order_of)
                           | {order_of(c) for c in distance_configs if not c.get('read_only')})
            if len(pair_orders) > 1:
                sys.exit(f"{results_dir} would hold runs of several UCSF pair orders {sorted(map(str, pair_orders))}, whose "
                         "files have the same names. One pair order per output directory.")

            if completed_configs or failed_configs:

                # `completed_configs` / `failed_configs` are sets of tuples produced by
                # config_to_key, which only includes the keys that matter for comparison
                # (export_allocation and output_dir are excluded by design).
                # filter_pending_configs calls config_to_key on each distance_config before
                # checking membership, so we can pass the sets directly.
                original_count = len(distance_configs)
                distance_configs = filter_pending_configs(distance_configs, completed_configs, failed_configs, include_seed=match_seed)
                print(f"\n{'='*60}")
                print(f"🔄 RESUMING FROM PREVIOUS RUN")
                print(f"{'='*60}")
                print(f"Original configs:         {original_count}")
                print(f"Already completed:        {len(completed_configs)}")
                print(f"Failed (will relaunch):   {len(failed_configs)}")
                print(f"Pending (new + relaunch): {len(distance_configs)}")
                print(f"{'='*60}\n")
                
                if len(distance_configs) == 0:
                    print("✅ All configurations already completed!")
                    try:
                        all_results = load_results(str(results_file))
                        analyze_results(all_results)
                    except Exception as e:
                        print(f"⚠️  Warning: Failed to load or analyze existing results: {e}")
                    continue
            else:
                print("Starting new parameter sweep...")
                with open(results_file, "w") as f:
                    pass  # Create empty file

            # When running replicates, ignore any seed from the config and assign a
            # fresh random seed to each config so that replicates are truly independent.
            # The seed is stored in the config dict and therefore automatically reported
            # in the JSONL results file.
            if n_replicates > 1:
                _replicate_rng = np.random.default_rng()
                distance_configs = [
                    {**cfg, 'seed': int(_replicate_rng.integers(0, 2**31))}
                    for cfg in distance_configs
                ]
                print(
                    f"ℹ️  Replicates enabled — assigned fresh random seeds to "
                    f"{len(distance_configs)} config(s) for replicate {replicate_idx}/{n_replicates} "
                    f"(seeds recorded in results file)"
                )

            all_results = []
            completed = 0
            failed = 0
            errors = 0
            
            print(f"\n{'='*60}")
            print(f"Running {len(distance_configs)} configs with {PARALLELIZATION} (n_jobs={N_JOBS})")
            print(f"{'='*60}\n")
            
            # ============================================
            # OPTIMIZED PARALLEL EXECUTION with joblib
            # ============================================
            def process_and_save(cfg):
                """Run experiment and save result immediately.

                Multiple loky worker PROCESSES call this concurrently against the same
                results_file, each doing its own open(..., "a"); a plain append is not atomic
                for a multi-KB line (this dict embeds full subprocess stderr), so two workers
                finishing close together can interleave and corrupt the line between them.
                flock is a real cross-process lock (unlike a threading.Lock, which wouldn't
                span separate processes) and serializes the write+flush.
                """
                result = run_single_experiment(cfg, results_dir=results_dir)
                line = json.dumps(result) + "\n"
                with open(results_file, "a") as f:
                    fcntl.flock(f.fileno(), fcntl.LOCK_EX)
                    try:
                        f.write(line)
                        f.flush()
                    finally:
                        fcntl.flock(f.fileno(), fcntl.LOCK_UN)
                return result
            
            def print_result_and_progress(result, idx):
                """Print formatted result and current progress."""
                print(json.dumps(format_error_output(result), indent=2))
                
                # Count from all_results collected so far
                successes = sum(1 for r in all_results if r['status'] == 'success')
                failures = sum(1 for r in all_results if r['status'] == 'failed')
                errs = sum(1 for r in all_results if r['status'] == 'error')
                
                print(f"\nProgress: {idx}/{len(distance_configs)} - Success: {successes}, Failed: {failures}, Errors: {errs}\n")
            
            if PARALLELIZATION == "joblib-loky":
                pass_the_jobs_threads_to_numba()
                # Configure joblib with memory management and cleanup.
                # max_nbytes=None disables memmapping (uses pickling instead),
                # which avoids resource_tracker FileNotFoundError warnings that
                # appear when loky cleans up /tmp/joblib mmap folders before the
                # tracker can inspect them (benign race condition, but noisy).
                results = Parallel(
                    n_jobs=N_JOBS, 
                    backend='loky', 
                    verbose=10,
                    max_nbytes=None,  # Disable memmapping; pickle data instead
                    pre_dispatch='2*n_jobs'  # Limit pre-dispatched tasks
                )(
                    delayed(process_and_save)(cfg) for cfg in distance_configs
                )
                # Explicitly shut down the loky worker pool to force cleanup
                get_reusable_executor().shutdown(wait=True)
                for idx, result in enumerate(results, 1):
                    all_results.append(result)
                    print_result_and_progress(result, idx)
            
            elif PARALLELIZATION == "sequential":
                for idx, config in enumerate(tqdm(distance_configs, desc="Running experiments"), 1):
                    result = process_and_save(config)
                    all_results.append(result)
                    print_result_and_progress(result, idx)
            
            # Final counts from all_results
            completed = sum(1 for r in all_results if r['status'] == 'success')
            failed = sum(1 for r in all_results if r['status'] == 'failed')
            errors = sum(1 for r in all_results if r['status'] == 'error')
            any_failures |= bool(failed or errors)
            
            # ============================================
            # ANALYZE RESULTS & SAVE SUMMARY
            # ============================================
            analyze_results(all_results)
            
            summary = {
                'distance_label': distance_label,
                'replicate': replicate_idx,
                'total_configs': len(distance_configs),
                'completed': completed,
                'failed': failed,
                'errors': errors,
                'parallelization': {
                    'method': PARALLELIZATION,
                    'n_jobs': N_JOBS
                },
                'results_file': str(results_file),
                'molecules': [str(p) for p in molecule_paths if extract_stretch_distance(p) == distance_label]
            }
            
            
            print(f"\n{'='*60}")
            print(f"Sweep complete for {distance_label} (replicate {replicate_idx}/{n_replicates})!")
            print(f"Results: {results_file}")
            print(f"{'='*60}")
    sys.exit(1 if any_failures else 0)
