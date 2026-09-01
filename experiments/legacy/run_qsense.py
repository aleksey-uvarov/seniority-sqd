#!/usr/bin/env python
"""
CLI runner for the Q-SENSE algorithm.

Sweeps over combinations of --max-seniority, --lowest-csf, and --highest-csf
and writes results to a CSV file.

Example
-------
python run_qsense.py \\
    --fcidump hamiltonians/Fe2S2/fe2s2_10e10o_FCIDUMP \\
    --max-seniority 0 2 4 \\
    --lowest-csf 0 \\
    --highest-csf 7 9 \\
    --output results.csv
"""

import argparse
import csv
import itertools
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pyci
from scipy.linalg import eigh

sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent))

from utilcsf import Helm_between_CSFs
from main import (
    load_molecular_data,
    CSFs,
    UCSFs_from_pair_amplitudes,
    ucsfs_from_avo,
    spinorb_to_ab_bitstrings,
    seniority,
    ab_bitstrings_to_spinorb,
)


# ── multiprocessing helpers ──────────────────────────────────────────────────

_G: dict = {}


def _init_H_worker(ucsfs, Enuc, obt, tbt, N):
    _G["ucsfs"] = ucsfs
    _G["Enuc"] = Enuc
    _G["obt"] = obt
    _G["tbt"] = tbt
    _G["N"] = N


def _compute_row(mu):
    u, E, o, t, N = _G["ucsfs"], _G["Enuc"], _G["obt"], _G["tbt"], _G["N"]
    return [(mu, nu, Helm_between_CSFs(E, o, t, u[mu], u[nu])) for nu in range(mu, N)]


def _build_H_parallel(ucsfs, Enuc, obt, tbt, n_jobs):
    N = len(ucsfs)
    H = np.zeros((N, N), dtype=float)
    with Pool(n_jobs, initializer=_init_H_worker, initargs=(ucsfs, Enuc, obt, tbt, N)) as pool:
        for row_results in pool.imap_unordered(_compute_row, range(N)):
            for mu, nu, val in row_results:
                H[mu, nu] = val
                H[nu, mu] = val
    return H


# ── FCI solver ───────────────────────────────────────────────────────────────

def solve_fci(fcidump_path, occs):
    hamiltonian = pyci.hamiltonian(fcidump_path)
    wfn = pyci.fullci_wfn(hamiltonian.nbasis, *occs)
    wfn.add_all_dets()
    op = pyci.sparse_op(hamiltonian, wfn)
    eigvals, eigvecs = op.solve(n=1, tol=1e-15)
    return float(eigvals[0]), eigvecs


# ── overlap helper ───────────────────────────────────────────────────────────

def build_qsense_vector(c_coeffs, ucsf_list, wfn, n_dets):
    psi = np.zeros(n_dets, dtype=float)
    for c_mu, ucsf in zip(c_coeffs, ucsf_list):
        on_list, idx_list, amplitudes = ucsf
        for sd_vec, amp in zip(on_list, amplitudes):
            a_str, b_str = spinorb_to_ab_bitstrings(sd_vec)
            det_idx = wfn.index_det(np.array([a_str, b_str], dtype=np.uint64))
            if det_idx < 0:
                continue
            psi[det_idx] += c_mu * amp
    return psi


# ── main logic ───────────────────────────────────────────────────────────────

def run_sweep(
    fcidump_path: str,
    max_seniorities: list,
    lowest_csf_values: list,
    highest_csf_values: list,
    # fixed parameters
    lowest_mo_ucsf: int = None,   # defaults to lowest_csf
    highest_mo_ucsf: int = None,  # defaults to highest_csf
    coeffs_method: str = "mp2",
    mp2_ampld_thrsh: float = 0.0,
    n_parallel: int = 8,
    unfiltered_ucsfs: bool = True,
    output_csv: str = "qsense_results.csv",
):
    print(f"Loading molecular data from: {fcidump_path}")
    fcidump_data, Enuc, obt, tbt, orbene, nelec, obt_spatial = load_molecular_data(fcidump_path)
    n_spatial_mo = obt_spatial.shape[0]
    print(f"  Enuc={Enuc:.6f}  nelec={nelec}  n_spatial_mo={n_spatial_mo}")

    print("Solving FCI...")
    fci_energy, fci_eigvec = solve_fci(fcidump_path, (nelec // 2, nelec // 2))
    print(f"  FCI energy: {fci_energy:.10f} Ha")

    # Reconstruct FCI wfn for overlap calculation
    hamiltonian = pyci.hamiltonian(fcidump_path)
    wfn_fci = pyci.fullci_wfn(hamiltonian.nbasis, nelec // 2, nelec // 2)
    wfn_fci.add_all_dets()
    n_fci_dets = len(wfn_fci)
    psi_fci = fci_eigvec.ravel()

    fieldnames = [
        "max_seniority",
        "lowest_mo_csf",
        "highest_mo_csf",
        "csf_type",          # "filtered" or "unfiltered"
        "n_ucsfs",
        "dim_H",
        "E_ground_Ha",
        "error_vs_fci_Ha",
        "fidelity",
        "runtime_s",
    ]
    # Seniority-breakdown columns are appended dynamically per row.

    rows = []

    for lowest_mo_csf, highest_mo_csf in itertools.product(lowest_csf_values, highest_csf_values):
        if highest_mo_csf <= lowest_mo_csf:
            print(f"Skipping invalid window [{lowest_mo_csf}, {highest_mo_csf}]")
            continue

        low_ucsf = lowest_mo_ucsf if lowest_mo_ucsf is not None else lowest_mo_csf
        high_ucsf = highest_mo_ucsf if highest_mo_ucsf is not None else highest_mo_csf

        excluded_mo = list(range(low_ucsf)) + list(range(high_ucsf + 1, n_spatial_mo))
        no_external_pairs = (lowest_mo_csf == low_ucsf and highest_mo_csf == high_ucsf)
        l_include_ia_in_CAS = not no_external_pairs

        print(f"\n{'='*70}")
        print(f"  CSF window=[{lowest_mo_csf},{highest_mo_csf}]  UCSF window=[{low_ucsf},{high_ucsf}]")
        print(f"{'='*70}")

        # Generate CSFs for the maximum seniority across all requested values
        max_max_sen = max(max_seniorities)
        print(f"  Generating CSFs up to seniority {max_max_sen}...")
        list_CSF, list_SOMO_DMO = CSFs(
            n_spatialmo=n_spatial_mo,
            nelec=nelec,
            actmo_start=lowest_mo_csf,
            actmo_end=highest_mo_csf,
            max_seniority=max_max_sen,
            l_pair_ex=False,
        )

        # Deduplicate
        unique_somo_sets = set()
        filtered_CSFs, filtered_SOMO = [], []
        for csf, somo in zip(list_CSF, list_SOMO_DMO):
            key = (somo[0], somo[1])
            if key not in unique_somo_sets:
                unique_somo_sets.add(key)
                filtered_CSFs.append(csf)
                filtered_SOMO.append(somo)

        csfs_by_sen_unf = {}
        somos_by_sen_unf = {}
        for csf, somo in zip(list_CSF, list_SOMO_DMO):
            s = seniority(csf[0][0])
            csfs_by_sen_unf.setdefault(s, []).append(csf)
            somos_by_sen_unf.setdefault(s, []).append(somo)

        csfs_by_sen_f = {}
        somos_by_sen_f = {}
        for csf, somo in zip(filtered_CSFs, filtered_SOMO):
            s = seniority(csf[0][0])
            csfs_by_sen_f.setdefault(s, []).append(csf)
            somos_by_sen_f.setdefault(s, []).append(somo)

        for max_sen in max_seniorities:
            print(f"\n  -- max_seniority={max_sen} --")

            # Collect CSFs up to this seniority
            csfs_filt, somos_filt = [], []
            csfs_unfilt, somos_unfilt = [], []
            for s in range(0, max_sen + 1, 2):
                csfs_filt.extend(csfs_by_sen_f.get(s, []))
                somos_filt.extend(somos_by_sen_f.get(s, []))
                if unfiltered_ucsfs:
                    csfs_unfilt.extend(csfs_by_sen_unf.get(s, []))
                    somos_unfilt.extend(somos_by_sen_unf.get(s, []))

            print(f"     filtered CSFs={len(csfs_filt)}, unfiltered CSFs={len(csfs_unfilt)}")

            t0 = time.perf_counter()

            # ── Generate UCSFs ──
            if coeffs_method == "mp2":
                ucsfs_f = UCSFs_from_pair_amplitudes(
                    list_CSF=csfs_filt,
                    list_SOMO_DMO=somos_filt,
                    actmo_start=lowest_mo_csf,
                    actmo_end=highest_mo_csf,
                    Enuc=Enuc,
                    obt=obt,
                    tbt=tbt,
                    orbene=orbene,
                    mp2_ampld_thrsh=mp2_ampld_thrsh,
                    nparal=n_parallel,
                    excluded_mo=excluded_mo,
                    l_include_ia_in_CAS=l_include_ia_in_CAS,
                )
                ucsfs_u = None
                if unfiltered_ucsfs:
                    ucsfs_u = UCSFs_from_pair_amplitudes(
                        list_CSF=csfs_unfilt,
                        list_SOMO_DMO=somos_unfilt,
                        actmo_start=lowest_mo_csf,
                        actmo_end=highest_mo_csf,
                        Enuc=Enuc,
                        obt=obt,
                        tbt=tbt,
                        orbene=orbene,
                        mp2_ampld_thrsh=0.0,
                        nparal=n_parallel,
                        excluded_mo=excluded_mo,
                        l_include_ia_in_CAS=l_include_ia_in_CAS,
                    )
            elif coeffs_method == "avo":
                ucsfs_f = ucsfs_from_avo(
                    list_CSF=csfs_filt,
                    actmo_start=lowest_mo_csf,
                    actmo_end=highest_mo_csf,
                    Enuc=Enuc,
                    obt=obt,
                    tbt=tbt,
                    orbene=orbene,
                    mp2_ampld_thrsh=mp2_ampld_thrsh,
                    nparal=n_parallel,
                )
                ucsfs_u = None
                if unfiltered_ucsfs:
                    ucsfs_u = ucsfs_from_avo(
                        list_CSF=csfs_unfilt,
                        actmo_start=lowest_mo_csf,
                        actmo_end=highest_mo_csf,
                        Enuc=Enuc,
                        obt=obt,
                        tbt=tbt,
                        orbene=orbene,
                        mp2_ampld_thrsh=0.0,
                        nparal=n_parallel,
                    )
            else:
                raise ValueError(f"Unknown coeffs_method: {coeffs_method!r}")

            # ── Build H matrices ──
            H_f = _build_H_parallel(ucsfs_f, Enuc, obt, tbt, n_parallel)
            H_u = None
            if unfiltered_ucsfs and ucsfs_u:
                H_u = _build_H_parallel(ucsfs_u, Enuc, obt, tbt, n_parallel)

            # ── Diagonalize ──
            evals_f, evecs_f = eigh(H_f)
            E0_f = float(evals_f[0])
            c0_f = evecs_f[:, 0]

            evals_u, evecs_u, E0_u, c0_u = None, None, None, None
            if H_u is not None:
                evals_u, evecs_u = eigh(H_u)
                E0_u = float(evals_u[0])
                c0_u = evecs_u[:, 0]

            elapsed = time.perf_counter() - t0

            # ── Fidelity ──
            psi_f = build_qsense_vector(c0_f, ucsfs_f, wfn_fci, n_fci_dets)
            fidelity_f = float(np.dot(psi_f, psi_fci) ** 2)

            fidelity_u = None
            if ucsfs_u and c0_u is not None:
                psi_u = build_qsense_vector(c0_u, ucsfs_u, wfn_fci, n_fci_dets)
                fidelity_u = float(np.dot(psi_u, psi_fci) ** 2)

            # ── Seniority weights ──
            sen_weights_f = {}
            for s in range(0, max_sen + 1, 2):
                mask = np.array([
                    seniority(ucsfs_f[i][0][np.argmax(np.abs(ucsfs_f[i][2]))]) == s
                    for i in range(len(ucsfs_f))
                ])
                sen_weights_f[s] = float(np.sum(c0_f[mask] ** 2))

            sen_weights_u = {}
            if ucsfs_u and c0_u is not None:
                for s in range(0, max_sen + 1, 2):
                    mask = np.array([
                        seniority(ucsfs_u[i][0][np.argmax(np.abs(ucsfs_u[i][2]))]) == s
                        for i in range(len(ucsfs_u))
                    ])
                    sen_weights_u[s] = float(np.sum(c0_u[mask] ** 2))

            def make_row(csf_type, n_ucsfs, dim_H, E0, weights, fidelity):
                row = {
                    "max_seniority": max_sen,
                    "lowest_mo_csf": lowest_mo_csf,
                    "highest_mo_csf": highest_mo_csf,
                    "csf_type": csf_type,
                    "n_ucsfs": n_ucsfs,
                    "dim_H": dim_H,
                    "E_ground_Ha": E0,
                    "error_vs_fci_Ha": E0 - fci_energy,
                    "fidelity": fidelity,
                    "runtime_s": elapsed,
                }
                for s, w in weights.items():
                    row[f"sen_{s}_weight"] = w
                return row

            rows.append(make_row(
                "filtered", len(ucsfs_f), H_f.shape[0], E0_f,
                sen_weights_f, fidelity_f,
            ))
            print(f"     [filtered]   E={E0_f:.10f}  err={E0_f-fci_energy:.6f}  fidelity={fidelity_f:.8f}")

            if E0_u is not None:
                rows.append(make_row(
                    "unfiltered", len(ucsfs_u), H_u.shape[0], E0_u,
                    sen_weights_u, fidelity_u,
                ))
                print(f"     [unfiltered] E={E0_u:.10f}  err={E0_u-fci_energy:.6f}  fidelity={fidelity_u:.8f}")

    # ── Write CSV ────────────────────────────────────────────────────────────
    if not rows:
        print("No results generated.")
        return

    # Collect all column names (seniority weight columns vary by run)
    all_keys = list(fieldnames)
    for row in rows:
        for k in row:
            if k not in all_keys:
                all_keys.append(k)

    with open(output_csv, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=all_keys, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            # Fill missing seniority columns with empty string
            writer.writerow({k: row.get(k, "") for k in all_keys})

    print(f"\nResults written to: {output_csv}")
    print(f"FCI reference energy: {fci_energy:.10f} Ha")


# ── CLI ───────────────────────────────────────────────────────────────────────

def parse_args():
    parser = argparse.ArgumentParser(
        description="Run Q-SENSE sweeping over max_seniority and CSF MO windows.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--fcidump",
        required=True,
        help="Path to the FCIDUMP file.",
    )
    parser.add_argument(
        "--max-seniority",
        nargs="+",
        type=int,
        default=[0, 2, 4],
        metavar="N",
        help="One or more max-seniority values (must be even non-negative integers).",
    )
    parser.add_argument(
        "--lowest-csf",
        nargs="+",
        type=int,
        default=[0],
        metavar="N",
        help="One or more values for the lowest MO index used in CSF generation.",
    )
    parser.add_argument(
        "--highest-csf",
        nargs="+",
        type=int,
        default=[9],
        metavar="N",
        help="One or more values for the highest MO index used in CSF generation.",
    )
    parser.add_argument(
        "--lowest-ucsf",
        type=int,
        default=None,
        metavar="N",
        help="Lowest MO index for pair rotations (defaults to --lowest-csf value).",
    )
    parser.add_argument(
        "--highest-ucsf",
        type=int,
        default=None,
        metavar="N",
        help="Highest MO index for pair rotations (defaults to --highest-csf value).",
    )
    parser.add_argument(
        "--coeffs-method",
        choices=["mp2", "avo"],
        default="mp2",
        help="Method to compute pair-rotation amplitudes.",
    )
    parser.add_argument(
        "--mp2-threshold",
        type=float,
        default=0.0,
        metavar="THRESH",
        help="Discard MP2 pair amplitudes below this threshold.",
    )
    parser.add_argument(
        "--n-parallel",
        type=int,
        default=8,
        metavar="N",
        help="Number of parallel workers.",
    )
    parser.add_argument(
        "--no-unfiltered",
        action="store_true",
        default=False,
        help="Skip the unfiltered (pre-deduplication) UCSF calculation.",
    )
    parser.add_argument(
        "--output",
        default="qsense_results.csv",
        help="Path for the output CSV file.",
    )
    return parser.parse_args()


def main():
    args = parse_args()

    # Validate seniority values
    for s in args.max_seniority:
        if s < 0 or s % 2 != 0:
            print(f"Error: max_seniority values must be even non-negative integers, got {s}.")
            sys.exit(1)

    run_sweep(
        fcidump_path=args.fcidump,
        max_seniorities=sorted(set(args.max_seniority)),
        lowest_csf_values=sorted(set(args.lowest_csf)),
        highest_csf_values=sorted(set(args.highest_csf)),
        lowest_mo_ucsf=args.lowest_ucsf,
        highest_mo_ucsf=args.highest_ucsf,
        coeffs_method=args.coeffs_method,
        mp2_ampld_thrsh=args.mp2_threshold,
        n_parallel=args.n_parallel,
        unfiltered_ucsfs=not args.no_unfiltered,
        output_csv=args.output,
    )


if __name__ == "__main__":
    main()
