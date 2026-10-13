"""Cross-check of E_1: the 3 lowest singlets of a FCIDUMP from state-averaged SU2 DMRG (block2), then each root refined alone.
Usage: python dmrg_excited_singlets.py FCIDUMP FCI_ENERGY MAX_BOND_DIMENSION"""
import shutil, sys, tempfile, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[4]))   # the repository root
from sqdlab.references import _integrals
from pyblock2.driver.core import DMRGDriver, SymmetryTypes
path, fci_energy, top = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
(norb, nelec, ms2), ecore, h1e, eri = _integrals(path)
scratch = tempfile.mkdtemp(prefix='block2_excited_')
start = time.time()
try:
    driver = DMRGDriver(scratch=scratch, symm_type=SymmetryTypes.SU2, n_threads=6, stack_mem=int(10e9))
    driver.initialize_system(n_sites=norb, n_elec=nelec, spin=ms2, orb_sym=None)
    mpo = driver.get_qc_mpo(h1e=h1e, g2e=eri, ecore=ecore, iprint=0)
    ket = driver.get_random_mps(tag='KET', bond_dim=min(250, top), nroots=3)
    schedule = [d for d in (250, 500, 1000, 1500, 2000) if d < top] + [top]
    bond_dims = sum(([d] * 4 for d in schedule), [])
    noises = [1e-4] * (len(bond_dims) - 8) + [1e-6] * 4 + [0] * 4
    energies = driver.dmrg(mpo, ket, n_sweeps=len(bond_dims), bond_dims=bond_dims, noises=noises,
                           thrds=[1e-8] * (len(bond_dims) - 4) + [1e-10] * 4, iprint=0)
    print(f'state-averaged, BD {top}: E = {np.round(energies, 8)}; gaps (mHa) {np.round(1e3 * (np.array(energies) - fci_energy), 4)}', flush=True)
    for root in range(3):   # refine each root alone (no state averaging)
        single = driver.split_mps(ket, root, f'R{root}')
        e = driver.dmrg(mpo, single, n_sweeps=8, bond_dims=[top] * 8, noises=[1e-6] * 4 + [0] * 4, thrds=[1e-10] * 8,
                        proj_mpss=[driver.load_mps(f'P{r}') for r in range(root)] if root else None, proj_weights=[5.0] * root if root else None, iprint=0)
        driver.copy_mps(single, f'P{root}')
        print(f'root {root} refined: E = {e:.10f}; E - E_FCI = {1e3 * (e - fci_energy):.4f} mHa ({time.time() - start:.0f} s)', flush=True)
finally:
    shutil.rmtree(scratch, ignore_errors=True)
