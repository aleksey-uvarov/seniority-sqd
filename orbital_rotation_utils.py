# orbital_rotation_utils.py: adapted from Toby's Q-SENSE orbital rotation functions,
# with MPI stripped (single-process) and import/dense-array bugs fixed.
#
# Note: utilcsf.py:3818 has its own, unrelated orthogonal_transform_obt_tbt (different
# signature, O(N^8) einsum, spin-orbital-only output) used by EGS_func_of_orbrot*. Kept
# separate intentionally -- not the same code path as this module.

import numpy as np
import os
import sys
import uuid
from typing import List, Literal, NotRequired, Optional, Tuple, TypedDict, Union
from scipy.linalg import expm
from scipy.optimize import minimize
import scipy.sparse as sparse
import pyci
import pyscf.ao2mo
import pyscf.tools.fcidump
from utilcsf import obt_phys_spatial_to_spin, tbt_phys_spatial_to_spin
from rotation_stderr_format import format_rotation_summary_line, format_rotation_fcidump_line
from utils_sample_reallocation_optimized import ground_state

# Type contracts used throughout this module.
# Pairs: spatial-orbital index pairs allowed to rotate, e.g. [[2, 4], [3, 9]].
Pairs = List[List[int]]
# SparseOrDense: RDMs and integral arrays here may be a plain ndarray or a
# scipy sparse matrix -- every consumer below branches on sparse.issparse(...).
SparseOrDense = Union[np.ndarray, sparse.spmatrix]
GradientMethod = Literal["fd", "analytical"]


class RotationResult(TypedDict):
    x_opt: np.ndarray
    E_frozen_opt: float
    obt_rot_spatial: np.ndarray
    tbt_rot_spatial: np.ndarray
    converged: bool
    n_iterations: int
    grad_norm_final: float
    list_orb_rot: Pairs


class MicroCasscfResult(TypedDict):
    converged: bool
    n_macro: int
    E_final: float
    energy_history: List[float]
    wfn: "pyci.wavefunction"
    coeffs: np.ndarray
    obt_spatial: np.ndarray
    tbt_spatial: np.ndarray
    ham: Optional["pyci.hamiltonian"]
    orbital_rotation: np.ndarray
    S2_before: NotRequired[float]
    S2_after: NotRequired[float]


def flatten_tbt4D_to_V2D(tbt: np.ndarray) -> np.ndarray:
    """
    Transpose the tbt from pyscf in the convention of tbt[p,q,r,s] = <p(1)q(2)|r(2)s(1)>
    to the standard convention of tbt_strd[p,q,r,s] = <p(1)q(2)|s(2)r(1)> and
    flatten it to a 2D matrix to be contracted with rdm2 in the same standard index convention
    """

    tbt_strd = tbt.transpose(0,1,3,2)
    ndim = tbt_strd.shape[0]
    v2d = tbt_strd.reshape(ndim**2,ndim**2)

    return v2d


def orbital_rotation_matrix(x_orbrot: np.ndarray, list_orb_rot: Pairs, n_spatialmo: int) -> np.ndarray:
    """O = expm(kappa), kappa antisymmetric with kappa[i, j] = x for each pair (i, j): the rotated orbital j is
    sum_p O[p, j] phi_p, so h_new = O.T @ h @ O (orthogonal_transform_obt_tbt)."""
    kappa_mat = np.zeros([n_spatialmo, n_spatialmo])

    for ix, (iorb, jorb) in enumerate(list_orb_rot):
        kappa_mat[iorb, jorb] = x_orbrot[ix]
        kappa_mat[jorb, iorb] = -x_orbrot[ix]

    return expm(kappa_mat)


def orthogonal_transform_obt_tbt(
    x_orbrot: np.ndarray, list_orb_rot: Pairs, obt_spatial: np.ndarray, tbt_phys_spatial: np.ndarray,
    l_return_tbt2D: bool = False, l_return_spatial: bool = False,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Optimized orbital transformation using 4-step O(N^5) contraction.
    """

    if l_return_tbt2D and l_return_spatial:
        raise ValueError("Cannot return both 2D tbt and spatial integrals.")


    Omat = orbital_rotation_matrix(x_orbrot, list_orb_rot, obt_spatial.shape[0])

    # 1-body: h_new = O.T @ h @ O (Standard matrix multiplication)
    obt_spatial_trans = Omat.T @ obt_spatial @ Omat

    # 2-body: 4-step transformation (O(N^5))
    # We rotate one index at a time to stay within O(N^5)
    # Note: Using Omat instead of Omat.T depends on your indexing convention; 
    # for 'pa,qb,rc,sd', Omat is correct.
    
    # Step 1: Rotate p index
    temp = np.tensordot(Omat, tbt_phys_spatial, axes=(0, 0)) # a,q,r,s
    # Step 2: Rotate q index
    temp = np.tensordot(Omat, temp, axes=(0, 1)).transpose(1, 0, 2, 3) # a,b,r,s
    # Step 3: Rotate r index
    temp = np.tensordot(Omat, temp, axes=(0, 2)).transpose(1, 2, 0, 3) # a,b,c,s
    # Step 4: Rotate s index
    tbt_spatial_trans = np.tensordot(Omat, temp, axes=(0, 3)).transpose(1, 2, 3, 0) # a,b,c,d

    if l_return_spatial:
        return obt_spatial_trans, tbt_spatial_trans

    # Final inflation to spin-orbitals
    obt_phys_spin_trans = obt_phys_spatial_to_spin(obt_spatial_trans)
    tbt_phys_spin_trans = tbt_phys_spatial_to_spin(tbt_spatial_trans)

    if l_return_tbt2D:
        tbt_phys_spin_trans_2D = flatten_tbt4D_to_V2D(tbt_phys_spin_trans)
        return obt_phys_spin_trans, tbt_phys_spin_trans_2D
    else:
        return obt_phys_spin_trans, tbt_phys_spin_trans


def _contract_rdm_int(rdm: SparseOrDense, v_integrals: SparseOrDense) -> float:
    """Elementwise-multiply-and-sum an RDM against integrals of matching shape."""
    a = rdm.toarray() if sparse.issparse(rdm) else np.asarray(rdm)
    b = v_integrals.toarray() if sparse.issparse(v_integrals) else np.asarray(v_integrals)
    return float(np.sum(a * b))


def contract_rdm1_int1e(rdm1: SparseOrDense, obt: SparseOrDense) -> float:
    """1-RDM contracted against 1-electron integrals: sum_pq rdm1_pq * obt_pq."""
    return _contract_rdm_int(rdm1, obt)


def contract_rdm2_int2e(rdm2_2d: SparseOrDense, tbt2d: SparseOrDense) -> float:
    """
    2-RDM (flattened N**2 x N**2) contracted against 2-electron integrals in
    the same flattened convention (see flatten_tbt4D_to_V2D). The 0.5 factor
    is already embedded in the tbt convention, so no extra scaling here.
    """
    return _contract_rdm_int(rdm2_2d, tbt2d)

def get_generalized_fock(
    obt: SparseOrDense, tbt2D: SparseOrDense, rdm1: SparseOrDense, rdm2: SparseOrDense, n_spinorbs: int,
) -> np.ndarray:
    """
    Generalized Fock, spin-orbital basis: F_pi = sum_q h_pq gamma_iq
    + 2 sum_qrs g_pqrs Gamma_iqrs.
    """
    h = obt.toarray() if sparse.issparse(obt) else np.asarray(obt)
    g1 = rdm1.toarray() if sparse.issparse(rdm1) else np.asarray(rdm1)
    F1 = h @ g1.T  # F1_pi = sum_q h_pq gamma_iq

    V = tbt2D.toarray() if sparse.issparse(tbt2D) else np.asarray(tbt2D)
    G = rdm2.toarray() if sparse.issparse(rdm2) else np.asarray(rdm2)
    # X[pq,iq] = sum_rs V_{pq,rs} Gamma_{iq,rs]; F2_pi = sum_q X[pq,iq]
    X = V @ G.T
    F2 = np.zeros((n_spinorbs, n_spinorbs))
    for q in range(n_spinorbs):
        F2 += X[q::n_spinorbs, q::n_spinorbs]

    return F1 + 2.0 * F2

def get_constrained_orbital_gradient(
    obt: SparseOrDense, tbt2D: SparseOrDense, rdm1: SparseOrDense, rdm2: SparseOrDense,
    n_spinmo: int, list_orb_rot: Pairs,
) -> np.ndarray:
    """
    Spatial-orbital energy gradient 2*(F_kl - F_lk) for each pair in
    list_orb_rot, from the spin-summed generalized Fock (get_generalized_fock).
    """
    # 1. Calculate the full spin-orbital Generalized Fock Matrix (2N x 2N)
    Fmat = get_generalized_fock(obt, tbt2D, rdm1, rdm2, n_spinmo)
    
    # Map to Spatial Fock Matrix safely using 2D slicing
    F_alpha = Fmat[0::2, :][:, 0::2]
    F_beta  = Fmat[1::2, :][:, 1::2]
    F_spatial = F_alpha + F_beta
    
    # Vectorized gradient extraction
    pairs = np.array(list_orb_rot)
    k_idx = pairs[:, 0]
    l_idx = pairs[:, 1]
    
    return 2.0 * (F_spatial[k_idx, l_idx] - F_spatial[l_idx, k_idx])


def fixed_rdm_orbital_objective(
    x_current: np.ndarray, list_orb_rot: Pairs, E_nuc: float, obt_spatial: np.ndarray, tbt_spatial: np.ndarray,
    rdm1: SparseOrDense, rdm2: SparseOrDense, verbose: bool = False,
) -> Tuple[float, np.ndarray]:
    """
    Objective function for the orbital rotation macro-step.
    The 1-RDM and 2-RDM are held completely constant (frozen wavefunction).
    Nuclear repulsion energy (E_nuc) is added for complete energy tracking.

    The energy E_total is exact at any x_current. The gradient is the exact
    "current-frame" derivative (d/dy of an additional small rotation applied
    on top of x_current) rather than the exact d/dx_current in the original
    x-coordinates -- these agree only to first order in x_current, since the
    rotation generators for different orbital pairs don't commute. Verified
    numerically (bench_h4): relative error is ~1e-9 at x=0, growing roughly
    linearly with |x| (~5e-3 at |x|=0.01, ~2e-2 at |x|=0.1).

    This keeps a line-search optimizer SAFE (it rejects any trial step that
    doesn't decrease the exact energy, so it can never make things worse),
    but does NOT guarantee good convergence QUALITY: verified adversarially
    on a scattered (non-sequential) N2 determinant subset that the biased
    search direction can steer L-BFGS-B into a materially worse local
    minimum than the "fd" gradient_method finds from the same start (~0.8
    Ha worse in one stress case, both runs reporting converged=True). Treat
    "analytical" as a faster but lower-quality option; "fd" is the safe
    default for that reason.
    """

    n_spinmo = 2 * obt_spatial.shape[0]

    # 1. Transform integrals to the newly proposed orbital basis (O(N^5))
    obt_rot, tbt2D_rot = orthogonal_transform_obt_tbt(
        x_current, list_orb_rot, obt_spatial, tbt_spatial, l_return_tbt2D=True
    )
    
    # 2. Calculate the Electronic Energy using the frozen RDMs
    E_elec = contract_rdm1_int1e(rdm1, obt_rot) + contract_rdm2_int2e(rdm2, tbt2D_rot)
    
    # 3. Add Nuclear Repulsion to get Total Energy. Enuc doesn't affect gradient.
    E_total = E_elec + E_nuc

    # 4. Calculate the analytical gradient based on the rotated integrals and frozen RDMs
    grad_vector = get_constrained_orbital_gradient(
        obt_rot, tbt2D_rot, rdm1, rdm2, n_spinmo, list_orb_rot
    )

    # 5. Conditional tracking logs (stderr: callers like main.py's --rotate_orbitals
    # CLI path depend on stdout carrying nothing but the final energy)
    if verbose:
        grad_norm = np.linalg.norm(grad_vector)
        print(f"   Orbital Step | E_total: {E_total:<16.10f} | Grad Norm: {grad_norm:<12.8f}", file=sys.stderr)
        sys.stderr.flush()

    return E_total, grad_vector


def _blocked_to_interleaved(a: np.ndarray, nbasis: int) -> np.ndarray:
    """
    pyci.spinize_rdms returns spin-orbitals in blocked order (alpha =
    indices 0..nbasis-1, beta = indices nbasis..2*nbasis-1). This repo's
    convention (obt_phys_spatial_to_spin / tbt_phys_spatial_to_spin) is
    interleaved (even = alpha, odd = beta). Remap every axis.
    """
    inv_perm = np.empty(2 * nbasis, dtype=int)
    inv_perm[0::2] = np.arange(nbasis)
    inv_perm[1::2] = nbasis + np.arange(nbasis)
    return a[np.ix_(*([inv_perm] * a.ndim))]


def extract_rdms_from_pyci(wfn: "pyci.wavefunction", coeffs: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """
    Extract the 1- and 2-RDM of a PyCI wave function in generalized
    (spin-orbital) form, matching the physicist-notation, interleaved
    (even=alpha, odd=beta) convention used by orthogonal_transform_obt_tbt
    / obt_phys_spatial_to_spin.

    Returns
    -------
    rdm1 : ndarray, shape (2*nbasis, 2*nbasis)
    rdm2_2d : ndarray, shape ((2*nbasis)**2, (2*nbasis)**2)
    """
    nbasis = wfn.nbasis
    d1, d2 = pyci.compute_rdms(wfn, coeffs)
    rdm1_blocked, rdm2_blocked = pyci.spinize_rdms(d1, d2)
    rdm1 = _blocked_to_interleaved(rdm1_blocked, nbasis)
    rdm2 = _blocked_to_interleaved(rdm2_blocked, nbasis)
    n_spinmo = 2 * nbasis
    rdm2_2d = rdm2.reshape(n_spinmo**2, n_spinmo**2)
    return rdm1, rdm2_2d


def optimize_orbitals_for_sqd(
    obt_spatial: np.ndarray, tbt_spatial: np.ndarray, Enuc: float, rdm1: np.ndarray, rdm2_2d: np.ndarray,
    list_orb_rot: Optional[Pairs] = None, gradient_method: GradientMethod = "fd",
    max_iter: int = 100, verbose: bool = True,
) -> RotationResult:
    """
    Minimize the frozen-RDM electronic energy over an orbital rotation
    κ(x), x indexing the spatial-orbital pairs in list_orb_rot. RDMs are
    held fixed throughout -- this is a surrogate objective, not the final
    (re-diagonalized) energy; see rediag_in_rotated_frame.

    gradient_method: "fd" (default, recommended) uses scipy's own numerical
    differentiation of the (exact) energy. "analytical" uses
    fixed_rdm_orbital_objective's generalized-Fock gradient instead -- see
    that function's docstring for why "fd" is the safer default.

    verbose only logs per-step progress under gradient_method="analytical"
    (fixed_rdm_orbital_objective's own logging); the "fd" path has no
    comparable per-step hook into scipy's numerical differentiation.

    Returns a dict: x_opt, E_frozen_opt, obt_rot_spatial, tbt_rot_spatial,
    converged, n_iterations, grad_norm_final, list_orb_rot.
    """
    n_spatial = obt_spatial.shape[0]
    if list_orb_rot is None:
        list_orb_rot = [[i, j] for i in range(n_spatial) for j in range(i + 1, n_spatial)]
    x0 = np.zeros(len(list_orb_rot))

    if gradient_method == "fd":
        def objective(x):
            obt_rot, tbt2D_rot = orthogonal_transform_obt_tbt(
                x, list_orb_rot, obt_spatial, tbt_spatial, l_return_tbt2D=True
            )
            return Enuc + contract_rdm1_int1e(rdm1, obt_rot) + contract_rdm2_int2e(rdm2_2d, tbt2D_rot)

        res = minimize(objective, x0, jac=False, method="L-BFGS-B", options={"maxiter": max_iter})

    elif gradient_method == "analytical":
        def objective(x):
            return fixed_rdm_orbital_objective(
                x, list_orb_rot, Enuc, obt_spatial, tbt_spatial, rdm1, rdm2_2d, verbose=verbose
            )

        res = minimize(objective, x0, jac=True, method="L-BFGS-B", options={"maxiter": max_iter})
    else:
        raise ValueError(f"Unknown gradient_method: {gradient_method!r}")

    obt_rot_spatial, tbt_rot_spatial = orthogonal_transform_obt_tbt(
        res.x, list_orb_rot, obt_spatial, tbt_spatial, l_return_spatial=True
    )

    return {
        "x_opt": res.x,
        "E_frozen_opt": float(res.fun),
        "obt_rot_spatial": obt_rot_spatial,
        "tbt_rot_spatial": tbt_rot_spatial,
        "converged": bool(res.success),
        "n_iterations": int(res.nit),
        "grad_norm_final": float(np.linalg.norm(res.jac)) if res.jac is not None else float("nan"),
        "list_orb_rot": list_orb_rot,
    }


def write_rotated_fcidump(
    obt_rot_spatial: np.ndarray, tbt_rot_spatial: np.ndarray, Enuc: float, nelec: int, output_fcidump_path: str,
) -> None:
    """
    Write obt_rot_spatial/tbt_rot_spatial (physicist notation, the
    orthogonal_transform_obt_tbt(l_return_spatial=True) convention) out as
    a chemist-notation FCIDUMP. Inverse of fcidump_orbene.py's
    g_transformed = 0.5 * g_raw.transpose(0,2,3,1): verified numerically
    that transpose(0,3,1,2) (not (0,2,3,1) again) is the correct inverse.
    """
    nbasis = obt_rot_spatial.shape[0]
    eri_chemist = 2.0 * tbt_rot_spatial.transpose(0, 3, 1, 2)
    pyscf.tools.fcidump.from_integrals(
        output_fcidump_path, obt_rot_spatial, eri_chemist, nbasis, nelec, nuc=Enuc, ms=0
    )


def rediag_in_rotated_frame(
    obt_rot_spatial: np.ndarray, tbt_rot_spatial: np.ndarray, Enuc: float,
    wfn_old: "pyci.wavefunction", tol: float = 1.0e-9, total_spin: Optional[int] = None,
) -> Tuple[float, np.ndarray, "pyci.hamiltonian", "pyci.wavefunction"]:
    """
    Re-diagonalize H(kappa_opt) in the same determinant set as wfn_old.
    Guaranteed E_diag(kappa_opt) <= E_frozen(kappa_opt) <= E_frozen(0)
    == E_diag(0) (variational principle; see task write-up).

    Builds pyci.hamiltonian directly from arrays (ecore, one_mo, two_mo) --
    a documented public constructor (pyci's API docs give the operator it
    represents, O = sum_pqrs g_pqrs a+_p a+_q a_s a_r, but not the literal
    two_mo array axis order). two_mo's layout here (two_mo = 2.0 *
    tbt_rot_spatial.transpose(0, 1, 3, 2)) was worked out from pyci's
    FCIDUMP-parsing source and is pinned by
    test_rediag_two_mo_matches_file_loaded_hamiltonian -- if a pyci upgrade
    ever changes it, that test fails loudly instead of silently giving wrong
    energies. np.ascontiguousarray guards the raw buffer pointer on the C++
    side, which has no stride handling of its own.

    With ``total_spin`` (main.py --enforce_spin_symmetry; only 0) the re-diagonalization is the lowest singlet
    (utils_sample_reallocation_optimized.ground_state): the orbital rotation is spin-free and the determinant set
    stays closed under S^2, so the guarantee above holds within the singlets.

    Returns E_diag, coeffs, ham_rot, wfn_rot.
    """
    two_mo = 2.0 * tbt_rot_spatial.transpose(0, 1, 3, 2)
    ham_rot = pyci.hamiltonian(Enuc, np.ascontiguousarray(obt_rot_spatial), np.ascontiguousarray(two_mo))
    wfn_rot = pyci.fullci_wfn(ham_rot.nbasis, wfn_old.nocc_up, wfn_old.nocc_dn)
    wfn_rot.add_dets_from_wfn(wfn_old)
    op_rot = pyci.sparse_op(ham_rot, wfn_rot)
    e_diag, coeffs = ground_state(op_rot, wfn_rot, ham_rot.ecore, tol=tol, total_spin=total_spin)
    return e_diag, coeffs, ham_rot, wfn_rot


def micro_casscf(
    obt_spatial: np.ndarray, tbt_spatial: np.ndarray, Enuc: float,
    wfn_initial: "pyci.wavefunction", coeffs_initial: np.ndarray,
    gradient_method: GradientMethod = "fd", max_macro: int = 1, energy_tol: float = 1e-8,
    eigensolver_tol: float = 1.0e-9,
    verbose: bool = True,
    total_spin: Optional[int] = None,
) -> MicroCasscfResult:
    """
    Alternate rotate (frozen RDMs) -> re-diag (fixed orbitals) within the
    fixed sampled determinant set until the energy stops improving.
    Monotonically lowers E_diag each cycle (variational principle). This is
    main.py --rotate_orbitals's only code path; max_macro=1 (default) is
    the single-shot case, no separate one-shot logic elsewhere.
    ``orbital_rotation`` is the product of every cycle's rotation, U = O_1 O_2 ... O_n: the final orbital j is
    sum_p U[p, j] phi_p in the input orbitals, and the final integrals are U.T @ h @ U.
    """
    wfn, coeffs = wfn_initial, coeffs_initial
    obt_cur, tbt_cur = obt_spatial, tbt_spatial
    ham_rot = None
    e_prev = None
    energy_history = []
    converged = False
    orbital_rotation = np.eye(obt_spatial.shape[0])

    for it in range(max_macro):
        rdm1, rdm2_2d = extract_rdms_from_pyci(wfn, coeffs)
        rot = optimize_orbitals_for_sqd(
            obt_cur, tbt_cur, Enuc, rdm1, rdm2_2d, gradient_method=gradient_method, verbose=verbose
        )
        e_diag, coeffs, ham_rot, wfn = rediag_in_rotated_frame(
            rot["obt_rot_spatial"], rot["tbt_rot_spatial"], Enuc, wfn, tol=eigensolver_tol, total_spin=total_spin
        )
        obt_cur, tbt_cur = rot["obt_rot_spatial"], rot["tbt_rot_spatial"]
        orbital_rotation = orbital_rotation @ orbital_rotation_matrix(rot["x_opt"], rot["list_orb_rot"], obt_cur.shape[0])
        energy_history.append(e_diag)
        if verbose:
            print(f"[micro-CASSCF] iter {it}: E={e_diag:.10f}", file=sys.stderr)

        if e_prev is not None and abs(e_prev - e_diag) < energy_tol:
            converged = True
            break
        e_prev = e_diag

    return {
        "converged": converged, "n_macro": it + 1, "E_final": e_diag,
        "energy_history": energy_history, "wfn": wfn, "coeffs": coeffs,
        "obt_spatial": obt_cur, "tbt_spatial": tbt_cur, "ham": ham_rot, "orbital_rotation": orbital_rotation,
    }


def compute_rotated_orbital_energies(
    obt_rot_spatial: np.ndarray, tbt_rot_spatial: np.ndarray, rdm1: np.ndarray, rdm2_2d: np.ndarray, nbasis: int,
) -> np.ndarray:
    """
    Diagonal of the spin-summed generalized Fock in the rotated frame --
    a proxy for orbital energies, built from the same physicist-convention
    spin-orbital Fock used by the rotation gradient (get_generalized_fock),
    not fcidump_orbene.py's PySCF-chemist-convention Fock (a different,
    unrelated construction used only for MP2 amplitude denominators).
    """
    obt_spin = obt_phys_spatial_to_spin(obt_rot_spatial)
    tbt_spin_2d = flatten_tbt4D_to_V2D(tbt_phys_spatial_to_spin(tbt_rot_spatial))
    n_spinmo = 2 * nbasis
    Fmat = get_generalized_fock(obt_spin, tbt_spin_2d, rdm1, rdm2_2d, n_spinmo)
    F_spatial = Fmat[0::2, :][:, 0::2] + Fmat[1::2, :][:, 1::2]
    return np.diag(F_spatial)


def load_spatial_integrals_from_fcidump(fcidump_path: str) -> Tuple[float, np.ndarray, np.ndarray]:
    """
    Enuc, obt_spatial, tbt_spatial (physicist notation, the convention this
    module's functions use), read directly from an FCIDUMP -- the inputs
    micro_casscf/run_rotation_and_report need. Unlike
    fcidump_orbene.fcidump_to_utilcsf, this resolves no orbital-energy
    sidecar (orbene feeds only MP2 pair-amplitude generation elsewhere,
    which callers of this module don't need) and returns no nelec (callers
    already have it from their own wavefunction/molecular-data object).
    """
    dump_data = pyscf.tools.fcidump.read(fcidump_path)
    Enuc = dump_data["ECORE"]
    obt_spatial = dump_data["H1"]
    tbt_spatial = 0.5 * pyscf.ao2mo.restore(
        1, dump_data["H2"], dump_data["NORB"]
    ).transpose(0, 2, 3, 1)
    return Enuc, obt_spatial, tbt_spatial


def pyci_spin_square(wfn, coeffs: np.ndarray) -> float:
    """Compute <S²> from a blocked-spin PyCI vector using ||S+ psi||².

    Only determinants reached by one spin flip are stored; no full FCI-vector
    embedding is needed. Spatial orbital rotations use the same alpha/beta
    orbitals, so this expression applies before and after orbital optimization.
    """
    raised = {}
    dets = wfn.to_det_array()
    coeffs = np.asarray(coeffs).reshape(-1)
    if len(dets) != len(coeffs) or not len(dets):
        raise ValueError("Spin expectation needs one coefficient per determinant")
    norm = float(np.vdot(coeffs, coeffs).real)
    if norm == 0:
        raise ValueError("Spin expectation of a zero vector is undefined")
    for det, coefficient in zip(dets, coeffs):
        alpha, beta = (sum(int(word) << (64 * i) for i, word in enumerate(row)) for row in det)
        nalpha, nbeta = alpha.bit_count(), beta.bit_count()
        candidates = beta & ~alpha
        while candidates:
            bit = candidates & -candidates
            candidates ^= bit
            below = bit - 1
            parity = nalpha + (beta & below).bit_count() + (alpha & below).bit_count()
            key = (alpha | bit, beta ^ bit)
            raised[key] = raised.get(key, 0.0) + (-1 if parity % 2 else 1) * coefficient
    ms = (nalpha - nbeta) / 2
    return float(ms * (ms + 1) + sum(abs(c) ** 2 for c in raised.values()) / norm)


def run_rotation_and_report(
    obt_spatial: np.ndarray, tbt_spatial: np.ndarray, Enuc: float,
    wfn: "pyci.wavefunction", coeffs: np.ndarray, e_before: float,
    gradient_method: GradientMethod, max_macro: int,
    output_dir: str, filename_tag: str,
    eigensolver_tol: float = 1.0e-9,
    total_spin: Optional[int] = None,
) -> MicroCasscfResult:
    """
    Shared orchestration for the --rotate_orbitals CLI path (main.py and
    standard_sqd.py both call this): run micro_casscf, assert the
    variational guarantee against e_before, write the rotated FCIDUMP +
    orbital-energy sidecar to output_dir, and log the [ROTATION] summary to
    stderr. stdout is untouched -- callers keep printing e_before themselves
    so downstream tooling that parses stdout by fixed line position is
    unaffected.

    filename_tag is embedded in the output filename for traceability (e.g.
    "shots1000_reps1_seed42_fd"); max_macro and a random suffix are appended
    automatically so callers don't need to include them.
    """
    if max_macro < 1:
        # micro_casscf's `for it in range(max_macro): ...` loop never binds
        # `it`/`e_diag` when max_macro <= 0, so its final `return` raises a
        # confusing UnboundLocalError deep inside this module instead of a
        # clear error at the call site. Every CLI that reaches this function
        # gets this validation for free rather than each needing its own.
        raise ValueError(f"max_macro must be >= 1, got {max_macro}.")

    s2_before = pyci_spin_square(wfn, coeffs)
    micro_result = micro_casscf(
        obt_spatial, tbt_spatial, Enuc, wfn, coeffs,
        gradient_method=gradient_method, max_macro=max_macro,
        eigensolver_tol=eigensolver_tol, total_spin=total_spin,
    )
    E_rot = micro_result["E_final"]
    s2_after = pyci_spin_square(micro_result["wfn"], micro_result["coeffs"])
    micro_result.update(S2_before=s2_before, S2_after=s2_after)
    assert E_rot <= e_before + 1e-8, (
        f"micro-CASSCF final energy {E_rot} exceeds the unrotated start "
        f"{e_before} -- violates the variational guarantee."
    )

    # Unique per invocation: sweep scripts point --rotation_output_dir at one
    # shared results dir for every config in a sweep (many shots/reps/seed/
    # gradient-method/max-macro cells, often run concurrently via joblib), so
    # a fixed name would let concurrent runs clobber each other's exported
    # artifact. max_macro is embedded explicitly (not just folded into the
    # random suffix) since it's otherwise the one call parameter that
    # wouldn't otherwise appear anywhere in the filename -- but filename_tag
    # is caller-supplied and not guaranteed to cover every dimension a given
    # sweep driver varies (e.g. main.py's callers sweep several config
    # dimensions --rotate_orbitals's own filename never encoded), so the full
    # 128-bit uuid4 (not a truncated prefix) is the actual collision backstop,
    # not just cosmetic entropy on top of an otherwise-unique name.
    rot_path = os.path.join(
        output_dir,
        f"rotated_FCIDUMP_{filename_tag}_mm{max_macro}_{uuid.uuid4().hex}",
    )
    write_rotated_fcidump(
        micro_result["obt_spatial"], micro_result["tbt_spatial"], Enuc,
        micro_result["wfn"].nocc, rot_path,
    )
    rdm1_rot, rdm2_2d_rot = extract_rdms_from_pyci(micro_result["wfn"], micro_result["coeffs"])
    orbene_rot = compute_rotated_orbital_energies(
        micro_result["obt_spatial"], micro_result["tbt_spatial"], rdm1_rot, rdm2_2d_rot,
        micro_result["obt_spatial"].shape[0],
    )
    np.save(rot_path + "_mo_energy.npy", orbene_rot)

    print(format_rotation_summary_line(e_before, E_rot, micro_result["n_macro"], micro_result["converged"]),
          file=sys.stderr)
    print(f"[ROTATION] S2_before={s2_before:.12g} S2_after={s2_after:.12g}", file=sys.stderr)
    print(format_rotation_fcidump_line(rot_path), file=sys.stderr)
    return micro_result
