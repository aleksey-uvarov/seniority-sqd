"""Sample-based Krylov quantum diagonalization (SKQD; Yu et al., arXiv:2501.09702), emulated classically.

The split-spin UCJ-SQD baseline of standard_sqd.py with the UCJ state replaced by the d Krylov states
psi_k = exp(-i k dt H) psi_0, k = 0..d-1, with psi_0 a single determinant. The states are propagated exactly in double
precision (psi_k = exp(-i dt H) psi_{k-1}, scipy's expm_multiply on ffsim's linear operator of the FCIDUMP Hamiltonian in
the (n_alpha, n_beta) sector), the shots are split equally over the d states, the samples are pooled, and the solve is the
split-spin solve of standard_sqd.py (product of the unique sampled alpha and beta strings, PySCF SelectedCI). Sampling,
string conversion and solver settings are those of standard_sqd.py, so the two baselines differ only in the sampled
distribution.

Stdout ends like standard_sqd.py --split_spins: the number of unique sampled determinants, the product dimension, the energy.
"""
import argparse
import fcntl
import hashlib
import importlib.metadata
import json
import platform
import resource
import sys
import time
from pathlib import Path

import ffsim
import numpy as np
import pyscf
import pyscf.ao2mo
import scipy
import scipy.sparse.linalg as spla
from pyscf.fci import selected_ci
from pyscf.tools import fcidump as pyscf_fcidump

from standard_sqd import SPLIT_SPIN_DAVIDSON_MAX_CYCLE, SPLIT_SPIN_DAVIDSON_NROOTS, ffsim_string_to_alpha_beta

PI_OVER_SPECTRAL_RANGE = "pi_over_spectral_range"
INITIAL_DETERMINANT_CHOICES = ("aufbau", "lowest_diagonal_energy")
# Determinants whose diagonal energies lie within this of the lowest count as tied: the spin-flipped partner of an open-shell
# determinant has the same <D|H|D> in a restricted orbital basis, and so do determinants related by a point-group symmetry.
# The tie goes to the lowest ffsim address (lowest alpha string index, then lowest beta string index).
DIAGONAL_ENERGY_TIE_TOLERANCE = 1e-9
# scipy's onenormest (inside expm_multiply on a LinearOperator) draws random columns from the global numpy RNG; the norm
# estimate sets the Taylor degree and the number of substeps, so it is seeded for last-bit reproducible states (the global
# RNG state is restored afterwards). The Lanczos start vector of the spectral-range solves is seeded likewise.
GLOBAL_NUMPY_SEED_FOR_SCIPY_ONENORMEST = 0
SPECTRAL_RANGE_START_VECTOR_SEED = 0
SPECTRAL_RANGE_EIGSH_TOLERANCE = 0.0  # ARPACK: 0 means machine precision
KRYLOV_STATE_CACHE_FORMAT_VERSION = 1


def parse_krylov_time_step(text: str):
    """--krylov_time_step: a positive float in atomic units of time, or pi_over_spectral_range."""
    if text == PI_OVER_SPECTRAL_RANGE:
        return text
    try:
        value = float(text)
    except ValueError:
        raise argparse.ArgumentTypeError(f"expected a positive float or {PI_OVER_SPECTRAL_RANGE}, got {text!r}")
    if not np.isfinite(value) or value <= 0:
        raise argparse.ArgumentTypeError(f"the Krylov time step must be finite and positive, got {text!r}")
    return value


def time_step_label(time_step_spec) -> str:
    """The spec as it appears in cache file names and diagnostics: pi_over_spectral_range, or repr of the float."""
    return time_step_spec if time_step_spec == PI_OVER_SPECTRAL_RANGE else repr(float(time_step_spec))


def real_sector_hamiltonian_operator(hamiltonian_operator: spla.LinearOperator) -> spla.LinearOperator:
    """The real-symmetric FCIDUMP Hamiltonian as a real LinearOperator (ffsim's is complex-typed), for symmetric Lanczos."""
    return spla.LinearOperator(hamiltonian_operator.shape, dtype=float,
                               matvec=lambda vector: np.real(hamiltonian_operator.matvec(vector)))


def sector_spectral_range(hamiltonian_operator: spla.LinearOperator):
    """(E_min, E_max, lowest eigenvector) of H in the (n_alpha, n_beta) sector: Lanczos to machine precision from a seeded
    random start vector (a symmetric start vector can be orthogonal to an extremal state of the other spin-flip parity)."""
    real_operator = real_sector_hamiltonian_operator(hamiltonian_operator)
    start_vector = np.random.default_rng(SPECTRAL_RANGE_START_VECTOR_SEED).standard_normal(real_operator.shape[0])
    lowest_energies, lowest_vectors = spla.eigsh(real_operator, k=1, which="SA", v0=start_vector,
                                                 tol=SPECTRAL_RANGE_EIGSH_TOLERANCE)
    highest_energies = spla.eigsh(real_operator, k=1, which="LA", v0=start_vector, tol=SPECTRAL_RANGE_EIGSH_TOLERANCE,
                                  return_eigenvectors=False)
    return float(lowest_energies[0]), float(highest_energies[0]), lowest_vectors[:, 0]


def initial_determinant_address(initial_determinant: str, diagonal: np.ndarray, norb: int, nelec: tuple):
    """(ffsim address of psi_0, addresses tied for the lowest diagonal energy). aufbau: ffsim's Hartree-Fock determinant
    (the lowest orbitals of the FCIDUMP order occupied); lowest_diagonal_energy: the determinant with the lowest
    <D|H|D> in the sector, ties broken as in DIAGONAL_ENERGY_TIE_TOLERANCE."""
    if initial_determinant == "aufbau":
        address = int(np.argmax(np.abs(ffsim.hartree_fock_state(norb, nelec))))
        return address, [address]
    if initial_determinant == "lowest_diagonal_energy":
        tied = np.flatnonzero(diagonal <= diagonal.min() + DIAGONAL_ENERGY_TIE_TOLERANCE)
        return int(tied[0]), [int(a) for a in tied]
    raise ValueError(f"unknown initial determinant {initial_determinant!r}; expected one of {INITIAL_DETERMINANT_CHOICES}")


def propagate_krylov_states(hamiltonian_operator: spla.LinearOperator, hamiltonian_trace: float, initial_state: np.ndarray,
                            time_step: float, krylov_dimension: int) -> np.ndarray:
    """(d, dim) array whose row k is psi_k = exp(-i dt H) psi_{k-1} = exp(-i k dt H) psi_0, each step the action of the
    exponential to double precision (Al-Mohy and Higham's algorithm); the trace preconditions the shift."""
    generator = (-1j * time_step) * hamiltonian_operator
    generator_trace = -1j * time_step * hamiltonian_trace
    states = np.empty((krylov_dimension, initial_state.size), dtype=complex)
    states[0] = initial_state
    global_numpy_rng_state = np.random.get_state()
    np.random.seed(GLOBAL_NUMPY_SEED_FOR_SCIPY_ONENORMEST)
    try:
        for k in range(1, krylov_dimension):
            states[k] = spla.expm_multiply(generator, states[k - 1], traceA=generator_trace)
    finally:
        np.random.set_state(global_numpy_rng_state)
    return states


def determinant_description(address: int, diagonal: np.ndarray, norb: int, nelec: tuple) -> dict:
    """Alpha and beta strings (orbital 0 rightmost, PySCF/ffsim convention), occupied orbitals, the occupation pattern with
    orbital 0 first (* doubly occupied, ^ alpha, v beta, _ empty; as standard_sqd.pretty_print_bitstring prints it), and
    <D|H|D> including the core energy."""
    alpha_strings, beta_strings = ffsim.addresses_to_strings([address], norb, nelec, concatenate=False)
    alpha, beta = int(alpha_strings[0]), int(beta_strings[0])
    symbols = {(1, 1): "*", (1, 0): "^", (0, 1): "v", (0, 0): "_"}
    return {
        "address": int(address),
        "alpha_string": format(alpha, f"0{norb}b"),
        "beta_string": format(beta, f"0{norb}b"),
        "alpha_occupied_orbitals": [p for p in range(norb) if alpha >> p & 1],
        "beta_occupied_orbitals": [p for p in range(norb) if beta >> p & 1],
        "occupation_pattern_orbital_0_first": "".join(symbols[(alpha >> p & 1, beta >> p & 1)] for p in range(norb)),
        "diagonal_energy": float(diagonal[address]),
    }


def compute_krylov_states(mol_data, initial_determinant: str, time_step_spec, krylov_dimension: int):
    """Arrays and metadata of the Krylov states of one (FCIDUMP, psi_0, dt, d): states, E_min, E_max, dt, psi_0's address."""
    norb, nelec = mol_data.norb, mol_data.nelec
    hamiltonian = mol_data.hamiltonian
    if np.iscomplexobj(hamiltonian.one_body_tensor) or np.iscomplexobj(hamiltonian.two_body_tensor):
        raise NotImplementedError("standard_skqd.py expects the real integrals of a FCIDUMP")
    hamiltonian_operator = ffsim.linear_operator(hamiltonian, norb=norb, nelec=nelec)

    start = time.perf_counter()
    diagonal = ffsim.diag(hamiltonian, norb, nelec)  # PySCF make_hdiag + core energy, in ffsim address order
    initial_address, tied_addresses = initial_determinant_address(initial_determinant, diagonal, norb, nelec)
    diagonal_seconds = time.perf_counter() - start

    start = time.perf_counter()
    lowest_energy, highest_energy, lowest_vector = sector_spectral_range(hamiltonian_operator)
    spectral_range_seconds = time.perf_counter() - start
    if time_step_spec == PI_OVER_SPECTRAL_RANGE:
        time_step = np.pi / (highest_energy - lowest_energy)
    else:
        time_step = float(time_step_spec)

    initial_state = np.zeros(ffsim.dim(norb, nelec), dtype=complex)
    initial_state[initial_address] = 1.0
    start = time.perf_counter()
    states = propagate_krylov_states(hamiltonian_operator, float(np.sum(diagonal)), initial_state, time_step,
                                     krylov_dimension)
    propagation_seconds = time.perf_counter() - start

    metadata = {
        "norb": norb, "nelec": list(nelec), "sector_dimension": int(initial_state.size),
        "krylov_initial_determinant": initial_determinant, "krylov_time_step_spec": time_step_label(time_step_spec),
        "krylov_dimension": krylov_dimension,
        "initial_determinant": determinant_description(initial_address, diagonal, norb, nelec),
        "addresses_tied_for_lowest_diagonal_energy": tied_addresses,
        "lowest_diagonal_energy": float(diagonal.min()),
        "initial_determinant_weight_in_sector_ground_state": float(abs(lowest_vector[initial_address]) ** 2),
        "sector_ground_state_spin_square": float(ffsim.spin_square(lowest_vector, norb, nelec)),
        "krylov_state_norm_max_deviation": float(np.max(np.abs(np.linalg.norm(states, axis=1) - 1.0))),
        "spectral_range_eigsh_tolerance": SPECTRAL_RANGE_EIGSH_TOLERANCE,
        "global_numpy_seed_for_scipy_onenormest": GLOBAL_NUMPY_SEED_FOR_SCIPY_ONENORMEST,
        "computation_seconds": {"diagonal": diagonal_seconds, "spectral_range": spectral_range_seconds,
                                "propagation": propagation_seconds},
        "computed_with_versions": library_versions(),
    }
    return {"states": states, "initial_address": initial_address, "sector_lowest_energy": lowest_energy,
            "sector_highest_energy": highest_energy, "time_step": time_step, "metadata": metadata}


def krylov_states(fcidump, mol_data, initial_determinant: str, time_step_spec, krylov_dimension: int, cache_dir=None):
    """compute_krylov_states, through one .npz per (FCIDUMP sha256, psi_0, dt spec, d) in cache_dir when given. Parallel
    runs share it: the first computes under an exclusive lock and publishes atomically, the others wait and load; every run
    then reads the file, so a cache miss and a hit return the same bits. Adds cache_path and cache_hit."""
    digest = hashlib.sha256(Path(fcidump).read_bytes()).hexdigest()
    if cache_dir is None:
        result = compute_krylov_states(mol_data, initial_determinant, time_step_spec, krylov_dimension)
        result["metadata"]["fcidump_sha256"] = digest
        return {**result, "cache_path": None, "cache_hit": False}

    cache_dir = Path(cache_dir)
    cache_dir.mkdir(parents=True, exist_ok=True)
    bundle = cache_dir / (f"{digest}_{initial_determinant}_dt-{time_step_label(time_step_spec)}_d{krylov_dimension}"
                          f"_v{KRYLOV_STATE_CACHE_FORMAT_VERSION}.npz")
    with bundle.with_suffix(".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        cache_hit = bundle.exists()
        if not cache_hit:
            result = compute_krylov_states(mol_data, initial_determinant, time_step_spec, krylov_dimension)
            metadata = {**result["metadata"], "fcidump_sha256": digest, "fcidump": str(Path(fcidump).resolve()),
                        "cache_format_version": KRYLOV_STATE_CACHE_FORMAT_VERSION}
            # Atomic publication: an interrupted computation cannot masquerade as a cache hit.
            temporary = bundle.with_suffix(".tmp")
            with temporary.open("wb") as stream:
                np.savez(stream, states=result["states"], initial_address=result["initial_address"],
                         sector_lowest_energy=result["sector_lowest_energy"],
                         sector_highest_energy=result["sector_highest_energy"], time_step=result["time_step"],
                         metadata=json.dumps(metadata))
            temporary.replace(bundle)
        with np.load(bundle, allow_pickle=False) as data:
            metadata = json.loads(str(data["metadata"]))
            loaded = {"states": data["states"].copy(), "initial_address": int(data["initial_address"]),
                      "sector_lowest_energy": float(data["sector_lowest_energy"]),
                      "sector_highest_energy": float(data["sector_highest_energy"]), "time_step": float(data["time_step"]),
                      "metadata": metadata}
    expected = {"fcidump_sha256": digest, "krylov_initial_determinant": initial_determinant,
                "krylov_time_step_spec": time_step_label(time_step_spec), "krylov_dimension": krylov_dimension,
                "sector_dimension": ffsim.dim(mol_data.norb, mol_data.nelec)}
    mismatched = {key: (metadata.get(key), value) for key, value in expected.items() if metadata.get(key) != value}
    if mismatched or loaded["states"].shape != (krylov_dimension, expected["sector_dimension"]):
        raise ValueError(f"Krylov state cache {bundle} does not match this run: {mismatched}")
    return {**loaded, "cache_path": str(bundle), "cache_hit": cache_hit}


def krylov_state_energy_expectation_max_drift(states: np.ndarray, hamiltonian_operator: spla.LinearOperator) -> float:
    """max_k |<psi_k|H|psi_k> - <psi_0|H|psi_0>|: zero for exact propagation, a check on the states a run samples."""
    energies = [np.vdot(state, hamiltonian_operator @ state).real for state in states]
    return float(max(abs(energy - energies[0]) for energy in energies))


def shots_per_krylov_state(shots: int, krylov_dimension: int) -> list:
    """floor(shots / d) per state, the remainder one each to the first states."""
    return [shots // krylov_dimension + (1 if k < shots % krylov_dimension else 0) for k in range(krylov_dimension)]


def sample_krylov_states(states: np.ndarray, shots: int, seed) -> tuple:
    """(shots per state, unique sampled addresses per state). One generator, seeded once and used state after state, draws
    each state's shots from |psi_k|^2 (renormalized) with the rng.choice call of standard_sqd.py."""
    rng = np.random.default_rng(seed)
    shots_per_state = shots_per_krylov_state(shots, states.shape[0])
    unique_addresses_per_state = []
    for state, state_shots in zip(states, shots_per_state):
        probabilities = np.abs(state) ** 2
        probabilities /= probabilities.sum()
        unique_addresses_per_state.append(np.unique(rng.choice(state.size, size=state_shots, p=probabilities)))
    return shots_per_state, unique_addresses_per_state


def split_spin_solve(fcidump, ci_strs_a: list, ci_strs_b: list, eigensolver_tol=None) -> tuple:
    """(lowest energy, number of roots, convergence tolerance used) in the product of the sorted unique alpha and beta
    strings: the split-spin solve of standard_sqd.py (PySCF SelectedCI kernel_fixed_space, lowest of up to
    SPLIT_SPIN_DAVIDSON_NROOTS roots, SPLIT_SPIN_DAVIDSON_MAX_CYCLE iterations, raises if the lowest root did not
    converge)."""
    fcidump_data = pyscf_fcidump.read(str(fcidump))
    eri = pyscf.ao2mo.restore(1, fcidump_data["H2"], fcidump_data["NORB"])

    myci = selected_ci.SelectedCI()
    myci.max_cycle = SPLIT_SPIN_DAVIDSON_MAX_CYCLE
    if eigensolver_tol is not None:
        myci.conv_tol = eigensolver_tol
    nroots = min(SPLIT_SPIN_DAVIDSON_NROOTS, len(ci_strs_a) * len(ci_strs_b))
    energies, _ = selected_ci.kernel_fixed_space(myci, fcidump_data["H1"], eri, fcidump_data["NORB"], fcidump_data["NELEC"],
                                                 (ci_strs_a, ci_strs_b), ecore=fcidump_data["ECORE"], nroots=nroots)
    lowest = int(np.argmin(np.atleast_1d(energies)))
    if not np.atleast_1d(myci.converged)[lowest]:
        raise RuntimeError(f"Split-spin Davidson did not converge in {myci.max_cycle} iterations "
                           f"({len(ci_strs_a)} x {len(ci_strs_b)} strings, lowest of {nroots} roots)")
    return float(np.atleast_1d(energies)[lowest]), nroots, float(myci.conv_tol)


def library_versions() -> dict:
    return {"ffsim": importlib.metadata.version("ffsim"), "scipy": scipy.__version__, "pyscf": pyscf.__version__,
            "numpy": np.__version__, "python": platform.python_version()}


def peak_resident_set_size_bytes() -> int:
    """ru_maxrss is in bytes on macOS and in kilobytes on Linux."""
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return int(peak if sys.platform == "darwin" else peak * 1024)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("fcidump", help="Path to the FCIDUMP file")
    parser.add_argument("--shots", help="Total number of measurements, split equally over the Krylov states", type=int,
                        default=1000)
    parser.add_argument("--seed", help="RNG seed (one generator, used state after state)", type=int, default=None)
    parser.add_argument("--eigensolver_tol", type=float, default=None,
                        help="Tolerance of the split-spin solve; omitted preserves the solver default")
    parser.add_argument("--split_spins", action="store_true",
                        help="Treat alpha and beta configurations separately (required: the only mode implemented)")
    parser.add_argument("--krylov_dimension", type=int, default=15, help="Number d of Krylov states, k = 0..d-1")
    parser.add_argument("--krylov_time_step", type=parse_krylov_time_step, default=PI_OVER_SPECTRAL_RANGE,
                        help=f"dt in atomic units of time, or {PI_OVER_SPECTRAL_RANGE}: pi / (E_max - E_min) of H in the "
                             "(n_alpha, n_beta) sector (Yu et al.)")
    parser.add_argument("--krylov_initial_determinant", choices=INITIAL_DETERMINANT_CHOICES, default="aufbau",
                        help="psi_0: the aufbau determinant of the FCIDUMP orbital order, or the determinant with the "
                             "lowest diagonal energy <D|H|D> in the sector")
    parser.add_argument("--krylov_state_cache_dir", default=None,
                        help="Directory of cached Krylov states (one .npz per FCIDUMP sha256, psi_0, dt spec and d; "
                             "safe to share between parallel runs)")
    parser.add_argument("--diagnostics_json", default=None, help="Write the run's diagnostics to this JSON file")
    return parser


def main(argv=None):
    run_start = time.perf_counter()
    parser = build_parser()
    args = parser.parse_args(argv)
    if not args.split_spins:
        parser.error("standard_skqd.py implements only the split-spin solve; pass --split_spins")
    if args.eigensolver_tol is not None and (not np.isfinite(args.eigensolver_tol) or args.eigensolver_tol <= 0):
        parser.error("--eigensolver_tol must be finite and positive")
    if args.shots < 1:
        parser.error("--shots must be positive")
    if args.krylov_dimension < 1:
        parser.error("--krylov_dimension must be positive")

    mol_data = ffsim.MolecularData.from_fcidump(args.fcidump)
    norb, nelec = mol_data.norb, mol_data.nelec
    if nelec[0] != nelec[1]:
        raise NotImplementedError("standard_skqd.py, like standard_sqd.py --split_spins, needs n_alpha == n_beta")

    diagnostics = {
        "status": "started", "command": sys.argv if argv is None else ["standard_skqd.py", *argv],
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "fcidump": str(Path(args.fcidump).resolve()), "shots": args.shots, "seed": args.seed,
        "eigensolver_tol": args.eigensolver_tol, "versions": library_versions(), "timings_seconds": {},
    }
    try:
        start = time.perf_counter()
        krylov = krylov_states(args.fcidump, mol_data, args.krylov_initial_determinant, args.krylov_time_step,
                               args.krylov_dimension, args.krylov_state_cache_dir)
        diagnostics["timings_seconds"]["krylov_states_compute_or_load"] = time.perf_counter() - start
        metadata = krylov["metadata"]
        diagnostics.update({
            "krylov_state_cache_path": krylov["cache_path"], "krylov_state_cache_hit": krylov["cache_hit"],
            "krylov_dimension": args.krylov_dimension, "krylov_time_step_spec": time_step_label(args.krylov_time_step),
            "krylov_time_step": krylov["time_step"], "sector_lowest_energy": krylov["sector_lowest_energy"],
            "sector_highest_energy": krylov["sector_highest_energy"],
            "sector_spectral_range": krylov["sector_highest_energy"] - krylov["sector_lowest_energy"],
            "krylov_states": metadata,
            "krylov_state_energy_expectation_max_drift": krylov_state_energy_expectation_max_drift(
                krylov["states"], ffsim.linear_operator(mol_data.hamiltonian, norb=norb, nelec=nelec)),
        })
        print(f"[SKQD] dt = {krylov['time_step']:.10g} a.u., E_min = {krylov['sector_lowest_energy']:.10f}, "
              f"E_max = {krylov['sector_highest_energy']:.10f}, psi_0 = "
              f"{metadata['initial_determinant']['occupation_pattern_orbital_0_first']} "
              f"(<D|H|D> = {metadata['initial_determinant']['diagonal_energy']:.10f}), "
              f"Krylov state cache {'hit' if krylov['cache_hit'] else 'miss' if krylov['cache_path'] else 'off'}",
              file=sys.stderr)

        start = time.perf_counter()
        shots_per_state, unique_addresses_per_state = sample_krylov_states(krylov["states"], args.shots, args.seed)
        chosen_amplitudes = np.unique(np.concatenate(unique_addresses_per_state))
        strings = ffsim.addresses_to_strings(chosen_amplitudes, norb=norb, nelec=nelec,
                                             bitstring_type=ffsim.BitstringType.STRING)
        ci_dets = [ffsim_string_to_alpha_beta(x, norb) for x in strings]
        ci_strs_a = sorted({a for a, _ in ci_dets})  # PySCF needs unique, sorted strings
        ci_strs_b = sorted({b for _, b in ci_dets})
        diagnostics["timings_seconds"]["sampling"] = time.perf_counter() - start
        diagnostics.update({
            "shots_per_krylov_state": shots_per_state,
            "unique_addresses_per_krylov_state": [int(a.size) for a in unique_addresses_per_state],
            "unique_addresses_pooled": int(chosen_amplitudes.size),
            "unique_alpha_strings": len(ci_strs_a), "unique_beta_strings": len(ci_strs_b),
            "product_dimension": len(ci_strs_a) * len(ci_strs_b),
        })
        print("Unique strings sampled:", len(chosen_amplitudes))
        print("unique single-spin SDs")
        print(len(ci_strs_a), len(ci_strs_b))
        print("Total", len(ci_strs_a) * len(ci_strs_b))

        start = time.perf_counter()
        energy, nroots, conv_tol = split_spin_solve(args.fcidump, ci_strs_a, ci_strs_b, args.eigensolver_tol)
        diagnostics["timings_seconds"]["solve"] = time.perf_counter() - start
        diagnostics.update({
            "energy": energy, "energy_minus_sector_lowest_energy": energy - krylov["sector_lowest_energy"],
            "solver": {"nroots": nroots, "max_cycle": SPLIT_SPIN_DAVIDSON_MAX_CYCLE,
                       "conv_tol": conv_tol},
            "status": "success",
        })
    except Exception as error:
        diagnostics["status"] = f"failed: {type(error).__name__}: {error}"
        raise
    finally:
        diagnostics["timings_seconds"]["total"] = time.perf_counter() - run_start
        diagnostics["peak_resident_set_size_bytes"] = peak_resident_set_size_bytes()
        if args.diagnostics_json:
            Path(args.diagnostics_json).parent.mkdir(parents=True, exist_ok=True)
            Path(args.diagnostics_json).write_text(json.dumps(diagnostics, indent=2) + "\n")

    print(len(chosen_amplitudes))
    print(len(ci_strs_a) * len(ci_strs_b))
    print(energy)


if __name__ == "__main__":
    main()
