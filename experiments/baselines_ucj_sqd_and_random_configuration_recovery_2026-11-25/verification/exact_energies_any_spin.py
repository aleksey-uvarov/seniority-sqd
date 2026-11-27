"""The lowest roots of H in the full (5 alpha, 5 beta) space of the four systems, with no spin constraint, against E_ref.

A product of alpha and beta strings is not spin-adapted, so random-CR and UCJ-SQD (split spins on) are variational against the
lowest root of ANY spin in the M_S = 0 space, while their `error` column is taken against E_ref, the exact singlet energy of the grid
reports. This prints the lowest four roots and their <S^2> (pyscf direct_spin1, no spin penalty) next to E_ref.

Run from the repository root:
    OMP_NUM_THREADS=2 PYTHONPATH=. .venv/bin/python \
        experiments/baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25/verification/exact_energies_any_spin.py
"""
import numpy as np
import pyscf.ao2mo
import pyscf.tools.fcidump
from pyscf.fci import direct_spin1, spin_op

N2_DIR = "hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes"
SYSTEMS = {
    "1.10": (f"{N2_DIR}/n2_1_10_ccpvdz_10o10e_FCIDUMP", -109.0482316438802),
    "1.50": (f"{N2_DIR}/n2_1_50_ccpvdz_10o10e_FCIDUMP", -108.92301971830987),
    "2.50": (f"{N2_DIR}/n2_2_50_ccpvdz_10o10e_FCIDUMP", -108.75703369194126),
    "fe2s2 CASSCF": ("hamiltonians/Fe2S2/FFP/fe2s2_10e10o_casscf_FCIDUMP_20260805", -116.51718030417176),
    "fe2s2 reopt": ("hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_20260827_reopt_FCIDUMP", -116.51718030417176),
}

for name, (path, e_ref) in SYSTEMS.items():
    data = pyscf.tools.fcidump.read(path)
    norb, nelec = data["NORB"], (data["NELEC"] // 2, data["NELEC"] // 2)
    eri = pyscf.ao2mo.restore(1, data["H2"], norb)
    solver = direct_spin1.FCI()
    solver.conv_tol, solver.max_cycle, solver.max_space = 1e-12, 2000, 40
    e, c = solver.kernel(data["H1"], eri, norb, nelec, ecore=data["ECORE"], nroots=4)
    s2 = [spin_op.spin_square0(v, norb, nelec)[0] for v in c]
    print(f"{name}: E_ref {e_ref:.10f}; lowest roots {np.round(e, 10).tolist()}, <S^2> {np.round(s2, 4).tolist()}; "
          f"E_lowest - E_ref = {e[0] - e_ref:.3e} Ha; converged {list(np.atleast_1d(solver.converged))}")
