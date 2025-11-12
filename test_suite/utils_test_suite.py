from collections.abc import Iterable
import numpy as np
from openfermion import FermionOperator, hermitian_conjugated

def check_identity_of_two_nested_iterables(a, b):
    # First, check length equality if both have __len__
    try:
        if len(a) != len(b):
            return False
    except TypeError:
        # Some iterables (like generators) don't have len()
        # In that case, we'll compare by iterating fully
        pass

    # Try to iterate through both
    try:
        iter_a, iter_b = iter(a), iter(b)
    except TypeError:
        # Non-iterable -> fall back to direct comparison
        return a == b

    # Peek one element to decide whether it's nested
    a_first = next(iter_a, None)
    b_first = next(iter_b, None)
    if a_first is None and b_first is None:
        return True  # both empty
    if a_first is None or b_first is None:
        return False  # one empty

    # If elements are themselves iterables (not strings/bytes), recurse
    def is_iterable(x):
        return isinstance(x, Iterable) and not isinstance(x, (str, bytes))

    # Recreate the iterators since we consumed one element
    iter_a = iter([a_first] + list(iter_a))
    iter_b = iter([b_first] + list(iter_b))

    for sub_a, sub_b in zip(iter_a, iter_b):
        if is_iterable(sub_a) and is_iterable(sub_b):
            if not check_identity_of_two_nested_iterables(sub_a, sub_b):
                return False
        elif sub_a != sub_b:
            return False

    # If all pairs match and lengths match, return True
    try:
        next(iter_a)
        next(iter_b)
        return False  # extra elements exist
    except StopIteration:
        return True




def fermion_operator_to_spatial_integrals(H: FermionOperator, n_spin_orb: int):
    """
    Convert a FermionOperator (in spin-orbital basis) into spatial-orbital
    one- and two-electron integrals (h1, h2).

    Parameters
    ----------
    H : FermionOperator
        Second-quantized Hamiltonian in spin-orbital representation.
    n_spin_orb : int
        Total number of spin orbitals (must be even).

    Returns
    -------
    h1_spatial : np.ndarray
        One-electron integrals in spatial orbital basis (shape: (n_spatial, n_spatial)).
    h2_spatial : np.ndarray
        Two-electron integrals in spatial orbital basis (shape: (n_spatial, n_spatial, n_spatial, n_spatial)).
    """
    assert n_spin_orb % 2 == 0, "Number of spin orbitals must be even."
    n_spatial = n_spin_orb // 2

    # Initialize spin-orbital tensors
    h1_spin = np.zeros((n_spin_orb, n_spin_orb))
    h2_spin = np.zeros((n_spin_orb, n_spin_orb, n_spin_orb, n_spin_orb))

    # Extract coefficients
    for term, coeff in H.terms.items():
        if len(term) == 2:
            p, q = term[0][0], term[1][0]
            h1_spin[p, q] += coeff
        elif len(term) == 4:
            p, q, r, s = term[0][0], term[1][0], term[2][0], term[3][0]
            h2_spin[p, q, r, s] += coeff

    # Convert to spatial integrals
    h1_spatial = np.zeros((n_spatial, n_spatial))
    h2_spatial = np.zeros((n_spatial, n_spatial, n_spatial, n_spatial))

    for p in range(n_spatial):
        for q in range(n_spatial):
            h1_spatial[p, q] = 0.5 * (h1_spin[2*p, 2*q] + h1_spin[2*p+1, 2*q+1])

    # Two-electron terms: average over spin blocks
    for p in range(n_spatial):
        for q in range(n_spatial):
            for r in range(n_spatial):
                for s in range(n_spatial):
                    val = 0.0
                    # αααα, ααββ, ββαα, ββββ contributions
                    spin_combos = [
                        (2*p, 2*q, 2*r, 2*s),
                        (2*p, 2*q+1, 2*r, 2*s+1),
                        (2*p+1, 2*q, 2*r+1, 2*s),
                        (2*p+1, 2*q+1, 2*r+1, 2*s+1)
                    ]
                    for (i,j,k,l) in spin_combos:
                        val += h2_spin[i, j, k, l]
                    h2_spatial[p, q, r, s] = 0.25 * val

    return h1_spatial, h2_spatial



def write_fcidump(filename, h1, h2, nelec, ecore=0.0):
    """
    Write an FCIDUMP file compatible with PySCF / Molpro.
    """
    n_orb = h1.shape[0]
    with open(filename, "w") as f:
        f.write(f"&FCI NORB={n_orb}, NELEC={nelec}, MS2=0,\n")
        f.write("ORBSYM=" + " ".join(["1"] * n_orb) + ",\n")
        f.write("ISYM=1,\n")
        f.write("/\n")

        # Two-electron integrals (physicist’s notation <pq|rs>)
        for p in range(n_orb):
            for q in range(n_orb):
                for r in range(n_orb):
                    for s in range(n_orb):
                        v = h2[p, q, r, s]
                        if abs(v) > 1e-12:
                            f.write(f"{v:22.14e} {p+1:3d} {q+1:3d} {r+1:3d} {s+1:3d}\n")

        # One-electron integrals
        for p in range(n_orb):
            for q in range(n_orb):
                v = h1[p, q]
                if abs(v) > 1e-12:
                    f.write(f"{v:22.14e} {p+1:3d} {q+1:3d} 0 0\n")

        # Core energy
        f.write(f"{ecore:22.14e} 0 0 0 0\n")

