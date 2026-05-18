from openfermion import FermionOperator, hermitian_conjugated, get_fermion_operator
import sys, os
sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from main import fcidump_to_utilcsf
import numpy as np

# Define Hamiltonian symbolically
e0 = np.pi / 2
e1 = np.pi 
NORB = 4  # 4 spin orbitals
H = FermionOperator('0^ 0', e0) + FermionOperator('1^ 1', e0)   + FermionOperator("2^ 2", e1) + FermionOperator("3^ 3", e1)  # on-site energies

# Ensure Hermiticity
H = H + hermitian_conjugated(H)


# Initialize zero tensors
h1 = np.zeros((NORB, NORB))
h2 = np.zeros((NORB, NORB, NORB, NORB))

# Parse the FermionOperator terms
for term, coeff in H.terms.items():
    if len(term) == 2:  # one-body term: a†_p a_q
        p, q = term[0][0], term[1][0]
        h1[p, q] = coeff
    elif len(term) == 4:  # two-body term: a†_p a†_q a_r a_s
        p, q, r, s = term[0][0], term[1][0], term[2][0], term[3][0]
        h2[p, q, r, s] = coeff

Ecore = 0.0
print("One-body integrals (h1):")
print(h1)
print("Two-body integrals (h2):")
print(h2)

dump_data = {
    "ECORE": Ecore,
    "H1": h1,
    "H2": h2,
    "NORB": NORB,
    "NELEC": 2
}

Enuc, obt_spatial, tbt_spatial, orbene, nelec = fcidump_to_utilcsf(dump_data)

print("obt:")
for i in range(obt_spatial.shape[0]):
    print(obt_spatial[i])
print("tbt:")
for i in range(tbt_spatial.shape[0]):
    print(tbt_spatial[i])
