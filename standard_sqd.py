import utilcsf
import sqd
import argparse
import pyscf
import pyscf.tools
import numpy as np
import sys
sys.path.append('../')
from utilcsf import *
import pickle
import ffsim
import pyscf.cc
import framesqd
import scipy.sparse.linalg as spla


def tbt_phys_to_helgaker(tbt: np.ndarray) -> np.ndarray:
    """Given a two-body tensor in the physicist notation
    h_{pqrs} a*_ps a*_qt a_rt a_ss
    return a two-body tensor for the Helgaker notation:
    g_{pqrs} e_{pqrs} = g_pqrs a*_ps a*_rt a_st a_qs
    """
    return tbt.transpose((0, 2, 3, 1))


def tbt_helgaker_to_phys(tbt):
    return tbt.transpose((0, 3, 2, 1))

# def ccsd_t(self, t1=None, t2=None, eris=None):
#     from pyscf.cc import ccsd_t
#     if t1 is None: t1 = self.t1
#     if t2 is None: t2 = self.t2
#     if eris is None: eris = self.ao2mo(self.mo_coeff)
#     return ccsd_t.kernel(self, eris, t1, t2, self.verbose)

def ccsd_tensors(obt, tbt, nelec, orbene):
    # raise NotImplementedError()
    mol = pyscf.gto.M()
    # mol.nelectron = nelec
    # mol.incore_anyway = True
    # mol.verbose = 0
    # mol.build()
    #
    # mf = pyscf.scf.RHF(mol)
    #
    # mf.get_hcore = lambda *args: obt  # One-electron integrals
    # mf.get_ovlp = lambda *args: np.eye(obt.shape[0])  # Assume orthonormal MOs
    # mf._eri = pyscf.ao2mo.restore(1, tbt, obt.shape[0])  # Packed two-electron integrals
    # mf.mo_coeff = np.eye(obt.shape[0])  # Already in MO basis
    # mf.mo_energy = orbene  # Dummy orbital energies
    # mf.mo_occ = np.zeros(obt.shape[0])
    # mf.mo_occ[:nelec // 2] = 2  # Occupy the lowest orbitals
    # if nelec % 2 != 0:
    #     mf.mo_occ[:nelec // 2 + 1] = 1

    mol.build(
        atom=[["N", [0, 0, 0]], ["N", [0, 0, 1.1]]],
        basis="sto-3g",
    )

    scf = pyscf.scf.RHF(mol).run()
    # scf.get_hcore = lambda *args: obt
    # scf.get_ovlp = lambda *args: np.eye(obt.shape[0])
    # scf._eri = pyscf.ao2mo.restore(1, tbt, obt.shape[0])  # Packed two-electron integrals
    # scf._eri = tbt

    ccsd = pyscf.cc.CCSD(scf)
    ccsd.kernel()
    return ccsd.t1, ccsd.t2




if __name__=="__main__":
    filnam_pyscf_phys_spatial = sys.argv[1] # path to the input file
    actmo_start = int(sys.argv[2]) # lowest active MO
    actmo_end = int(sys.argv[3]) # highest active MO
    # threshold to remove small amps, use 0.00
    mp2_ampld_thrsh = float(sys.argv[4])
    # number of parallel processes to use, use 2
    nparal = int(sys.argv[5])
    n_shots = 10000

    with open(filnam_pyscf_phys_spatial, 'rb') as f:
        Enuc, obt_spatial, tbt_spatial, orbene, nelec, nactmo, nactel = pickle.load(f)


    tbt_helgaker = tbt_phys_to_helgaker(tbt_spatial)

    mol_data = ffsim.MolecularData(Enuc, obt_spatial, tbt_spatial,
                                   obt_spatial.shape[0], nelec)

    norb = mol_data.norb
    mol_hamiltonian = mol_data.hamiltonian
    hamiltonian = ffsim.linear_operator(mol_hamiltonian, norb=norb,
                                        nelec=(nelec // 2, nelec // 2))

    t1, t2 = ccsd_tensors(obt_spatial, tbt_spatial, nelec, orbene)

    rotations = [np.eye(obt_spatial.shape[0])]
    operator = ffsim.UCJOpSpinBalanced.from_t_amplitudes(t2, n_reps=1, t1=t1)
    reference_state = ffsim.hartree_fock_state(norb, (nelec // 2, nelec // 2))
    ansatz_state = ffsim.apply_unitary(reference_state, operator,
                                       norb=norb, nelec=(nelec // 2, nelec // 2))

    states = [ansatz_state]
    p_distributions = [abs(state) ** 2 for state in states]

    dimensions = [sqd.expected_unique(p, n_shots) for p in p_distributions]
    print(dimensions)
    print(sum(dimensions))


    t0 = int(time.time())
    print("start time", t0)

    H, S = framesqd.sqd_eigenvalue_problem(hamiltonian,
                                           ansatz_state,
                                           rotations, dimensions,
                                           norb, (nelec // 2, nelec // 2))

    energies = spla.eigsh(H, which="SA", k=10, return_eigenvectors=False)
    print("SQD energy:", np.min(energies))

    overlap_rank = np.linalg.matrix_rank(S, 1e-10, hermitian=True)
    # print(int(time.time()))
    if overlap_rank == S.shape[0]:
        print("full rank")
    #     energies = spla.eigsh(H, M=S, k=10, which="SA",
    #                           return_eigenvectors=False)
    #     print("SQD energy:", np.min(energies))
    #     sqd_energy = np.min(energies)
    else:
        print("deficient rank")
        print(overlap_rank)
    #     Q, R, P = linalg.qr(S, pivoting=True)
    #     P = np.eye(P.size)[P]
    #     rank = max(np.where(abs(np.diag(R)) > 1e-10)[0]) + 1
    #     H_projected = (Q.T.conj() @ H @ P.T)[:rank, :rank]
    #     S_projected = R[:rank, :rank]
    #     energies = linalg.eig(H_projected, S_projected, right=False).real
    #     print("SQD energy:", np.min(energies))
    #     sqd_energy = np.min(energies)

    print("total time", int(time.time()) - t0)