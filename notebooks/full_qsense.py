import argparse
import csv
import os
import sys
import numpy as np
import pyci
from multiprocessing import Pool
from scipy.linalg import eigh

import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from utilcsf import *
from main import (
    load_molecular_data,
    CSFs,
    UCSFs_from_pair_amplitudes,
    ucsfs_from_avo,
    spinorb_to_ab_bitstrings,
    ab_bitstrings_to_spinorb,
    seniority,
)


def load_and_solve_fci(fcidump_path, occs):
    """Load FCIDUMP and solve FCI problem using PyCI."""
    print(f"Loading FCIDUMP from: {fcidump_path}")
    hamiltonian = pyci.hamiltonian(fcidump_path)
    wfn_fci = pyci.fullci_wfn(hamiltonian.nbasis, *occs)
    wfn_fci.add_all_dets()
    op = pyci.sparse_op(hamiltonian, wfn_fci)
    eigvals, eigvecs = op.solve(n=1, tol=1e-15)
    fci_energy = eigvals[0]
    print(f"FCI Energy: {fci_energy}")
    return fci_energy, eigvecs


# ── H-matrix parallelization helpers ─────────────────────────────────────────
_G = {}

def _init_H_worker(ucsfs, Enuc, obt, tbt, N):
    _G['ucsfs'] = ucsfs
    _G['Enuc']  = Enuc
    _G['obt']   = obt
    _G['tbt']   = tbt
    _G['N']     = N

def _compute_row(mu):
    """Compute upper-triangle row mu of the H matrix."""
    u, E, o, t, N = _G['ucsfs'], _G['Enuc'], _G['obt'], _G['tbt'], _G['N']
    return [(mu, nu, Helm_between_CSFs(E, o, t, u[mu], u[nu]))
            for nu in range(mu, N)]

def build_H_parallel(ucsfs, Enuc, obt, tbt, n_jobs):
    """Build symmetric H matrix using mp.Pool with row-wise tasks."""
    N = len(ucsfs)
    H = np.zeros((N, N), dtype=float)
    with Pool(n_jobs, initializer=_init_H_worker,
              initargs=(ucsfs, Enuc, obt, tbt, N)) as pool:
        for row_results in pool.imap_unordered(_compute_row, range(N)):
            for mu, nu, val in row_results:
                H[mu, nu] = val
                H[nu, mu] = val
    return H


def build_qsense_vector(c_coeffs, ucsf_list, wfn, n_dets):
    """Expand QSENSE state Σ_μ c_μ |φ_μ⟩ into the full determinant basis."""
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


if __name__ == "__main__":

    parser = argparse.ArgumentParser(description="Q-SENSE: Quantum SENiority-based Subspace Expansion")
    parser.add_argument("--fcidump",           default="/workspace/hamiltonians/Fe2S2/fe2s2_10e10o_FCIDUMP",
                        help="Path to FCIDUMP file")
    parser.add_argument("--lowest-mo-csf",     type=int,   default=0,
                        help="Lowest active MO index for CSF excitations (0-indexed)")
    parser.add_argument("--highest-mo-csf",    type=int,   default=9,
                        help="Highest active MO index for CSF excitations (0-indexed)")
    parser.add_argument("--lowest-mo-ucsf",    type=int,   default=0,
                        help="Lowest MO index for pair excitations (0-indexed)")
    parser.add_argument("--highest-mo-ucsf",   type=int,   default=9,
                        help="Highest MO index for pair excitations (0-indexed)")
    parser.add_argument("--max-seniority",     type=int,   nargs="+", default=[10],
                        help="Max seniority values to sweep over (must be even)")
    parser.add_argument("--coeffs-method",     choices=["mp2", "avo"], default="mp2",
                        help="Pair rotation method: 'mp2' (fast) or 'avo' (variational)")
    parser.add_argument("--mp2-ampld-thrsh",   type=float, default=0.0,
                        help="MP2 amplitude threshold; pairs below this are discarded")
    parser.add_argument("--n-parallel",        type=int,   default=8,
                        help="Number of parallel workers")
    parser.add_argument("--output-csv",         default=None,
                        help="Path to CSV file where results and configuration are saved")
    args = parser.parse_args()

    FCIDUMP_PATH    = args.fcidump
    LOWEST_MO_CSF   = args.lowest_mo_csf
    HIGHEST_MO_CSF  = args.highest_mo_csf
    LOWEST_MO_UCSF  = args.lowest_mo_ucsf
    HIGHEST_MO_UCSF = args.highest_mo_ucsf
    MAX_SENIORITY   = args.max_seniority
    COEFFS_METHOD   = args.coeffs_method
    MP2_AMPLD_THRSH = args.mp2_ampld_thrsh
    N_PARALLEL      = args.n_parallel
    OUTPUT_CSV      = args.output_csv

    # ── Step 1: Load molecular data ───────────────────────────────────────────────
    print("Loading molecular data...")
    fcidump_data, Enuc, obt, tbt, orbene, nelec, obt_spatial = load_molecular_data(FCIDUMP_PATH)

    n_spatial_mo = obt_spatial.shape[0]

    print(f"Nuclear repulsion energy : {Enuc:.6f} Ha")
    print(f"Number of electrons      : {nelec}")
    print(f"Number of spatial MOs    : {n_spatial_mo}")

    fci_ground_state_energy, fci_eigvec = load_and_solve_fci(FCIDUMP_PATH, (nelec // 2, nelec // 2))

    # ── Step 2: Generate CSFs ─────────────────────────────────────────────────────
    max_max_sen = max(MAX_SENIORITY)

    print(f"\nGenerating CSFs with max seniority = {max_max_sen}...")
    list_CSF, list_SOMO_DMO = CSFs(
        n_spatialmo   = n_spatial_mo,
        nelec         = nelec,
        actmo_start   = LOWEST_MO_CSF,
        actmo_end     = HIGHEST_MO_CSF,
        max_seniority = max_max_sen,
        l_pair_ex     = False,
    )
    print(f"Total CSFs generated: {len(list_CSF)}")

    # Count and report by seniority
    sen_counts = {}
    for csf in list_CSF:
        sen = seniority(csf[0][0])
        sen_counts[sen] = sen_counts.get(sen, 0) + 1
    print("\nCSF counts by seniority:")
    for sen in sorted(sen_counts.keys()):
        print(f"  Seniority {sen}: {sen_counts[sen]} CSFs")

    # Organise CSFs and SOMOs into dicts keyed by seniority
    csfs_by_seniority  = {sen: [csf  for csf  in list_CSF                          if seniority(csf[0][0])  == sen] for sen in sen_counts}
    somos_by_seniority = {sen: [somo for csf, somo in zip(list_CSF, list_SOMO_DMO) if seniority(csf[0][0])  == sen] for sen in sen_counts}

    # ── Step 3: Apply pair rotations to get UCSFs ─────────────────────────────────
    excluded_mo = (
        list(range(LOWEST_MO_UCSF))
        + list(range(HIGHEST_MO_UCSF + 1, n_spatial_mo))
    )

    no_external_pairs    = (LOWEST_MO_CSF == LOWEST_MO_UCSF and HIGHEST_MO_CSF == HIGHEST_MO_UCSF)
    l_include_ia_in_CAS  = not no_external_pairs
    if no_external_pairs:
        print("\nNote: CSF and UCSF windows are identical — intra-active pairs will be "
              "screened by energy lowering (l_include_ia_in_CAS=False).")

    ucsfs_by_maxsen  = {}
    n_csfs_by_maxsen = {}

    for max_sen in MAX_SENIORITY:
        print(f"\n{'='*60}")
        print(f"  Generating UCSFs for max seniority = {max_sen}")
        print(f"{'='*60}")

        csfs  = []
        somos = []
        for s in range(0, max_sen + 1, 2):
            csfs.extend(csfs_by_seniority.get(s, []))
            somos.extend(somos_by_seniority.get(s, []))
        n_csfs_by_maxsen[max_sen] = len(csfs)
        print(f"  CSFs: {len(csfs)}")

        if COEFFS_METHOD == 'mp2':
            ucsfs_by_maxsen[max_sen] = UCSFs_from_pair_amplitudes(
                list_CSF            = csfs,
                list_SOMO_DMO       = somos,
                actmo_start         = LOWEST_MO_CSF,
                actmo_end           = HIGHEST_MO_CSF,
                Enuc                = Enuc,
                obt                 = obt,
                tbt                 = tbt,
                orbene              = orbene,
                mp2_ampld_thrsh     = MP2_AMPLD_THRSH,
                nparal              = N_PARALLEL,
                excluded_mo         = excluded_mo,
                l_include_ia_in_CAS = l_include_ia_in_CAS,
            )
        elif COEFFS_METHOD == 'avo':
            ucsfs_by_maxsen[max_sen] = ucsfs_from_avo(
                list_CSF        = csfs,
                actmo_start     = LOWEST_MO_CSF,
                actmo_end       = HIGHEST_MO_CSF,
                Enuc            = Enuc,
                obt             = obt,
                tbt             = tbt,
                orbene          = orbene,
                mp2_ampld_thrsh = MP2_AMPLD_THRSH,
                nparal          = N_PARALLEL,
            )
        else:
            raise ValueError(f"Unknown COEFFS_METHOD: {COEFFS_METHOD!r}. Choose 'mp2' or 'avo'.")

        print(f"  UCSFs generated: {len(ucsfs_by_maxsen[max_sen])}")

    # ── Step 4: Contract amplitudes to build the H matrix ────────────────────────
    H_mats = {}

    for max_sen in MAX_SENIORITY:
        print(f"\n{'='*60}")
        print(f"  Building H matrix for max seniority = {max_sen}")
        print(f"{'='*60}")
        ucsfs = ucsfs_by_maxsen[max_sen]
        H = build_H_parallel(ucsfs, Enuc, obt, tbt, N_PARALLEL)
        H_mats[max_sen] = H
        print(f"  Shape: {H.shape},  symmetric: {np.allclose(H, H.T)}")

    # ── Step 5: Diagonalize the H matrix ─────────────────────────────────────────
    results_by_maxsen = {}

    for max_sen in MAX_SENIORITY:
        print(f"\n{'='*60}")
        print(f"  Diagonalizing for max seniority = {max_sen}")
        print(f"{'='*60}")

        H      = H_mats[max_sen]
        ucsfs  = ucsfs_by_maxsen[max_sen]
        evals, evecs = eigh(H)
        E0  = evals[0]
        c0  = evecs[:, 0]

        print(f"  dim(H) = {H.shape[0]},  E_ground = {E0:.10f} Ha  "
              f"(err = {E0 - fci_ground_state_energy:.6f})")

        sen_weights = {}
        for s in range(0, max_sen + 1, 2):
            mask   = np.array([seniority(ucsfs[i][0][np.argmax(np.abs(ucsfs[i][2]))]) == s
                               for i in range(len(ucsfs))])
            weight = np.sum(c0[mask] ** 2)
            sen_weights[s] = weight
            print(f"    Seniority {s}: weight = {weight:.8f}")

        results_by_maxsen[max_sen] = {
            'eigenvalues': evals, 'eigenvectors': evecs,
            'E_ground': E0, 'c0': c0,
            'ucsfs': ucsfs, 'dim_H': H.shape[0],
            'sen_weights': sen_weights,
        }

    # ── Summary table ─────────────────────────────────────────────────────────────
    print(f"\n{'='*70}")
    print(f"  {'Max Sen':>7}  {'dim(H)':>6}  {'E_ground':>18}  {'Error (Ha)':>12}")
    print(f"  {'-'*7}  {'-'*6}  {'-'*18}  {'-'*12}")
    for max_sen in MAX_SENIORITY:
        r    = results_by_maxsen[max_sen]
        err  = r['E_ground'] - fci_ground_state_energy
        print(f"  {max_sen:>7d}  {r['dim_H']:>6d}  {r['E_ground']:>18.10f}  {err:>12.6f}")
    print(f"{'='*70}")
    print(f"  FCI energy: {fci_ground_state_energy:.10f} Ha")

    # ── Step 6: QSENSE vs FCI eigenvector overlap ─────────────────────────────────
    hamiltonian_fci = pyci.hamiltonian(FCIDUMP_PATH)
    wfn_fci         = pyci.fullci_wfn(hamiltonian_fci.nbasis, nelec // 2, nelec // 2)
    wfn_fci.add_all_dets()
    n_fci_dets = len(wfn_fci)
    psi_fci    = fci_eigvec.ravel()
    print(f"\nFCI basis size: {n_fci_dets} determinants")

    for max_sen in MAX_SENIORITY:
        r = results_by_maxsen[max_sen]
        print(f"\n{'='*65}")
        print(f"  QSENSE vs FCI — max seniority = {max_sen}")
        print(f"{'='*65}")

        psi_q    = build_qsense_vector(r['c0'], r['ucsfs'], wfn_fci, n_fci_dets)
        overlap  = np.dot(psi_q, psi_fci)
        fidelity = overlap ** 2
        print(f"  ||Ψ_QSENSE||         = {np.linalg.norm(psi_q):.10f}")
        print(f"  ⟨Ψ_QSENSE|Ψ_FCI⟩    = {overlap:.10f}")
        print(f"  |⟨Ψ_QSENSE|Ψ_FCI⟩|² = {fidelity:.10f}")
        print(f"  FCI coverage          = {fidelity * 100:.6f}%")
        r['fidelity'] = fidelity

    # ── FCI weight by seniority sector ────────────────────────────────────────────
    det_array = wfn_fci.to_det_array()
    norb      = hamiltonian_fci.nbasis

    fci_weight_by_sen = {}
    for i in range(n_fci_dets):
        a_str, b_str = det_array[i, 0].item(), det_array[i, 1].item()
        sd  = ab_bitstrings_to_spinorb(a_str, b_str, norb)
        sen = seniority(sd)
        fci_weight_by_sen[sen] = fci_weight_by_sen.get(sen, 0.0) + psi_fci[i] ** 2

    print("\nFCI ground state weight by seniority sector:")
    print(f"  {'Seniority':>9}  {'Weight':>12}  {'Cumulative':>12}")
    print(f"  {'-'*9}  {'-'*12}  {'-'*12}")
    cumul = 0.0
    for sen in sorted(fci_weight_by_sen.keys()):
        w      = fci_weight_by_sen[sen]
        cumul += w
        print(f"  {sen:>9d}  {w:>12.8f}  {cumul:>12.8f}")
    print(f"\n  Total weight: {sum(fci_weight_by_sen.values()):.10f}")

    # ── Save results to CSV ───────────────────────────────────────────────────────
    if OUTPUT_CSV is not None:
        all_sen_levels = sorted({s for max_sen in MAX_SENIORITY
                                   for s in results_by_maxsen[max_sen]['sen_weights']})
        fieldnames = [
            'fcidump', 'lowest_mo_csf', 'highest_mo_csf',
            'lowest_mo_ucsf', 'highest_mo_ucsf',
            'coeffs_method', 'mp2_ampld_thrsh', 'n_parallel',
            'fci_energy', 'max_seniority', 'n_csfs', 'dim_H',
            'E_ground', 'error_ha', 'fidelity',
        ] + [f'qsense_sen_weight_{s}' for s in all_sen_levels]

        rows = []
        for max_sen in MAX_SENIORITY:
            r = results_by_maxsen[max_sen]
            row = {
                'fcidump':         FCIDUMP_PATH,
                'lowest_mo_csf':   LOWEST_MO_CSF,
                'highest_mo_csf':  HIGHEST_MO_CSF,
                'lowest_mo_ucsf':  LOWEST_MO_UCSF,
                'highest_mo_ucsf': HIGHEST_MO_UCSF,
                'coeffs_method':   COEFFS_METHOD,
                'mp2_ampld_thrsh': MP2_AMPLD_THRSH,
                'n_parallel':      N_PARALLEL,
                'fci_energy':      fci_ground_state_energy,
                'max_seniority':   max_sen,
                'n_csfs':          n_csfs_by_maxsen[max_sen],
                'dim_H':           r['dim_H'],
                'E_ground':        r['E_ground'],
                'error_ha':        r['E_ground'] - fci_ground_state_energy,
                'fidelity':        r.get('fidelity', float('nan')),
            }
            for s in all_sen_levels:
                row[f'qsense_sen_weight_{s}'] = r['sen_weights'].get(s, 0.0)
            rows.append(row)

        os.makedirs(os.path.dirname(os.path.abspath(OUTPUT_CSV)), exist_ok=True)
        with open(OUTPUT_CSV, 'w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(rows)
        print(f"\nResults saved to: {OUTPUT_CSV}")


