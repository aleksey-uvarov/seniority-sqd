"""
Fe2S2 (22e,16o) CASCI carve in its RHF frame, with CCSD amplitudes: the (22e,16o) counterpart of
fe2s2_10e10o_casscf_20260827_reopt_* (make_fcidump_and_ccsd.py --fcidump_file).

`make_fcidump_and_ccsd.py --fcidump_file fe2s2_22e16o_casci_FCIDUMP_20261008` does not converge the RHF here (plain DIIS stops
at -115.9486 Ha after 50 cycles; level shift and damping do not help), so this script converges it with second-order SCF
(Newton): every guess tried (hcore, lowest-h1-diagonal occupation, uniform) reaches the same E = -116.05121312 Ha, internally
stable. It then reuses make_fcidump_and_ccsd's own CCSD and writers, so the outputs follow the same conventions:

    fe2s2_22e16o_casci_20261008_reopt_FCIDUMP                 the carve in the RHF canonical orbitals (same Hamiltonian)
    fe2s2_22e16o_casci_20261008_reopt_FCIDUMP_mo_energy.npy   RHF orbital energies (MP2 sidecar)
    fe2s2_22e16o_casci_20261008_reopt_t1.txt / _t2.npy        RHF-CCSD amplitudes
    fe2s2_22e16o_casci_20261008_reopt_scf_provenance.json     convergence and stability

RHF is a poor reference for this antiferromagnetic singlet (RHF is externally unstable towards UHF), so CCSD may not converge;
the script says so and still writes the amplitudes, as make_fcidump_and_ccsd.py does.
Run from the repository root: python hamiltonians/Fe2S2/FFP/22e16o_reopt_rhf_ccsd.py
"""
import json
import sys
from pathlib import Path

from pyscf import tools

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from hamiltonians.make_fcidump_and_ccsd import run_ccsd, save_results, setup_casci

directory = Path(__file__).resolve().parent
fcidump = directory / 'fe2s2_22e16o_casci_FCIDUMP_20261008'
output_prefix = str(directory / 'fe2s2_22e16o_casci_20261008_reopt')

mean_field = tools.fcidump.to_scf(str(fcidump)).newton()
mean_field.max_cycle = 500
mean_field.kernel()
_, _, internally_stable, externally_stable = mean_field.stability(internal=True, external=True, return_status=True)
if not (mean_field.converged and internally_stable):
    raise RuntimeError(f'RHF converged={mean_field.converged}, internally stable={internally_stable}')
print(f'RHF: E = {mean_field.e_tot:.8f} Ha, internally stable, externally stable = {externally_stable}')

ccsd, t1, t2 = run_ccsd(mean_field, frozen_orbitals=[])
print(f'CCSD: E = {ccsd.e_tot:.8f} Ha, converged = {ccsd.converged}')

norb, nelec = mean_field.mol.nao, mean_field.mol.nelectron
for path in save_results(setup_casci(mean_field, norb, nelec), mean_field, t1, t2, output_prefix):
    print(f'wrote {path}')
provenance = {'source_fcidump': fcidump.name, 'scf': 'RHF, second-order (newton), hcore guess', 'e_rhf': float(mean_field.e_tot),
              'rhf_converged': bool(mean_field.converged), 'rhf_internally_stable': bool(internally_stable),
              'rhf_externally_stable': bool(externally_stable), 'e_ccsd': float(ccsd.e_tot), 'ccsd_converged': bool(ccsd.converged)}
Path(output_prefix + '_scf_provenance.json').write_text(json.dumps(provenance, indent=1))
print(f'wrote {output_prefix}_scf_provenance.json')
