# orbital_rotation_utils.py: adapted from Toby's Q-SENSE orbital rotation functions,
# with MPI stripped (single-process) and import/dense-array bugs fixed.
#
# Note: utilcsf.py:3818 has its own, unrelated orthogonal_transform_obt_tbt (different
# signature, O(N^8) einsum, spin-orbital-only output) used by EGS_func_of_orbrot*. Kept
# separate intentionally -- not the same code path as this module.

import hashlib
import importlib
import io
import numpy as np
import os
import sys
import tempfile
import uuid
from typing import List, Literal, NotRequired, Optional, Tuple, TypedDict, Union
from scipy.linalg import expm
from scipy.optimize import minimize
import scipy.sparse as sparse
import pyci
import pyscf.ao2mo
import pyscf.tools.fcidump
from utilcsf import obt_phys_spatial_to_spin, tbt_phys_spatial_to_spin
from rotation_stderr_format import format_rotation_summary_line, format_rotation_fcidump_line, format_rotation_resume_line, format_rotation_engine_line
from utils_sample_reallocation_optimized import ground_state

# Type contracts used throughout this module.
# Pairs: spatial-orbital index pairs allowed to rotate, e.g. [[2, 4], [3, 9]].
Pairs = List[List[int]]
# SparseOrDense: RDMs and integral arrays here may be a plain ndarray or a
# scipy sparse matrix -- every consumer below branches on sparse.issparse(...).
SparseOrDense = Union[np.ndarray, sparse.spmatrix]
THREADED_ENGINE_MAX_ORBITALS = 31    # rotation_threaded_ci keys a determinant by 2 * norb bits of an int64
GradientMethod = Literal["fd", "analytical"]
RotationEngine = Literal["pyci", "threaded"]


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
    engine: NotRequired[str]
    # None, or (resumed run) path, sha256, cycles_before, check_energy, check_tolerance of --rotation_resume_from
    resumed_from: Optional[dict]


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
    obt_spatial_trans, tbt_spatial_trans = _transform_spatial_integrals(Omat, obt_spatial, tbt_phys_spatial)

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


def _transform_spatial_integrals(
    Omat: np.ndarray, obt_spatial: np.ndarray, tbt_phys_spatial: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray]:
    """O.T h O and the matching 4-index transform of the physicist-notation spatial tbt (O(N^5)): the integrals in the
    orbitals phi'_j = sum_p O[p, j] phi_p. orthogonal_transform_obt_tbt's body, unchanged."""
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
    return obt_spatial_trans, tbt_spatial_trans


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
    threaded_ci: Optional["ThreadedCI"] = None,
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

    ``threaded_ci`` (rotation_threaded_ci.ThreadedCI over wfn_old's determinants) solves without a PyCI operator;
    the wave function returned is then wfn_old itself, in its own order (PyCI's add_dets_from_wfn reorders).

    Returns E_diag, coeffs, ham_rot, wfn_rot.
    """
    two_mo = 2.0 * tbt_rot_spatial.transpose(0, 1, 3, 2)
    ham_rot = pyci.hamiltonian(Enuc, np.ascontiguousarray(obt_rot_spatial), np.ascontiguousarray(two_mo))
    if threaded_ci is not None:
        e_diag, coeffs = threaded_ci.solve(obt_rot_spatial, two_mo, Enuc, tol)
        return e_diag, coeffs, ham_rot, wfn_old
    wfn_rot = pyci.fullci_wfn(ham_rot.nbasis, wfn_old.nocc_up, wfn_old.nocc_dn)
    wfn_rot.add_dets_from_wfn(wfn_old)
    op_rot = pyci.sparse_op(ham_rot, wfn_rot)
    e_diag, coeffs = ground_state(op_rot, wfn_rot, ham_rot.ecore, tol=tol, total_spin=total_spin)
    return e_diag, coeffs, ham_rot, wfn_rot


def rotate_spatial_integrals(
    orbital_rotation: np.ndarray, obt_spatial: np.ndarray, tbt_spatial: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray]:
    """The spatial integrals (micro_casscf's obt_cur/tbt_cur convention) in the orbitals phi'_j = sum_p U[p, j] phi_p:
    U.T h U and the matching 4-index transform, U = ``orbital_rotation`` (micro_casscf's cumulative rotation)."""
    return _transform_spatial_integrals(np.asarray(orbital_rotation, dtype=float), obt_spatial, tbt_spatial)


def determinant_fingerprint(wfn: "pyci.wavefunction") -> str:
    """sha256 hex of the wave function's determinant array (``wfn.to_det_array()``, C-contiguous bytes, in the wave
    function's own order) followed by the ASCII bytes of ``"nbasis={nbasis},nocc_up={nocc_up},nocc_dn={nocc_dn}"``.
    main.py adds the determinants in the sample file's order (PyCI's add_det keeps insertion order), so the same samples
    give the same fingerprint in another process; PyCI's add_dets_from_wfn reorders, so it is taken of the wave function
    passed into micro_casscf, never of a re-diagonalization's copy."""
    h = hashlib.sha256(np.ascontiguousarray(wfn.to_det_array()).tobytes())
    h.update(f"nbasis={wfn.nbasis},nocc_up={wfn.nocc_up},nocc_dn={wfn.nocc_dn}".encode("ascii"))
    return h.hexdigest()


def file_sha256(path: str) -> str:
    """sha256 hex of a file's bytes."""
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_rotation_checkpoint(
    path: str, *, orbital_rotation: np.ndarray, energy_history: List[float], determinant_fingerprint: str,
    fcidump_sha256: str, gradient_method: str, converged: bool,
) -> None:
    """The --rotation_checkpoint .npz, written atomically: a temporary file in the same directory, then os.replace, so a
    job killed mid-write leaves the previous checkpoint intact."""
    directory = os.path.dirname(os.path.abspath(path))
    fd, tmp = tempfile.mkstemp(prefix=".rotation_checkpoint_", suffix=".npz.tmp", dir=directory)
    try:
        with os.fdopen(fd, "wb") as f:
            np.savez(
                f,
                orbital_rotation=np.asarray(orbital_rotation, dtype=np.float64),
                energy_history=np.asarray(energy_history, dtype=np.float64).reshape(-1),
                determinant_fingerprint=np.array(determinant_fingerprint),
                fcidump_sha256=np.array(fcidump_sha256),
                gradient_method=np.array(gradient_method),
                converged=np.array(bool(converged)),
            )
            f.flush()
            os.fsync(f.fileno())
        os.replace(tmp, path)
    except BaseException:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise


class RotationResume(TypedDict):
    orbital_rotation: np.ndarray
    energy_history: List[float]
    converged: bool
    determinant_fingerprint: Optional[str]
    fcidump_sha256: Optional[str]
    gradient_method: Optional[str]
    path: str
    sha256: str


def load_rotation_resume(path: str) -> RotationResume:
    """Read a --rotation_resume_from .npz: ``orbital_rotation`` (n, n) and ``energy_history`` (k >= 1,) required;
    ``converged``, ``determinant_fingerprint``, ``fcidump_sha256``, ``gradient_method`` optional (a file built from a
    run's recovered U and energies has no fingerprints). The file is read into memory whole, so a --rotation_checkpoint
    naming the same path may overwrite it afterwards; ``path``/``sha256`` record which file it was."""
    with open(path, "rb") as f:
        raw = f.read()
    with np.load(io.BytesIO(raw), allow_pickle=False) as data:
        missing = {"orbital_rotation", "energy_history"} - set(data.files)
        if missing:
            raise ValueError(f"rotation resume file {path} lacks {sorted(missing)}")
        orbital_rotation = np.array(data["orbital_rotation"], dtype=np.float64)
        energy_history = [float(e) for e in np.asarray(data["energy_history"], dtype=np.float64).reshape(-1)]
        optional = {key: (str(data[key]) if key in data.files else None)
                    for key in ("determinant_fingerprint", "fcidump_sha256", "gradient_method")}
        converged = bool(data["converged"]) if "converged" in data.files else False
    n = orbital_rotation.shape[0]
    if orbital_rotation.ndim != 2 or orbital_rotation.shape != (n, n):
        raise ValueError(f"rotation resume file {path}: orbital_rotation has shape {orbital_rotation.shape}, not (n, n)")
    deviation = float(np.max(np.abs(orbital_rotation.T @ orbital_rotation - np.eye(n))))
    if not np.isfinite(deviation) or deviation > 1e-10:
        raise ValueError(f"rotation resume file {path}: orbital_rotation is not orthogonal (max|U^T U - I| = {deviation:.3g})")
    if not energy_history or not np.all(np.isfinite(energy_history)):
        raise ValueError(f"rotation resume file {path}: energy_history must hold at least one finite energy")
    return {"orbital_rotation": orbital_rotation, "energy_history": energy_history, "converged": converged,
            **optional, "path": os.path.abspath(path), "sha256": hashlib.sha256(raw).hexdigest()}


def resume_check_tolerance(eigensolver_tol: float, energies: List[float], Enuc: float) -> float:
    """Largest |E_check - E_stored| a resume accepts: 2 * eigensolver_tol * max |E - Enuc|.

    Both energies are Rayleigh quotients of vectors the eigensolver accepted for the lowest root of the same Hamiltonian
    (the operator excludes the core energy Enuc): ARPACK/PyCI stop when the residual is ||r|| <= tol * |theta|, and a
    Rayleigh quotient with residual ||r|| lies within ||r|| of an eigenvalue (gap-free bound). Two such solves, which may
    start from different vectors (PyCI's add_dets_from_wfn reorders the determinants, and the fixed random start follows
    that order), differ by at most the sum of both bounds. Rotating the integrals once by U instead of cycle by cycle
    changes them at rounding level (~1e-15 relative), far below this. The energy error is in fact second order in the
    residual (the stored [2Fe-2S] re-solves agree to ~1e-13 Ha), so this bound is loose but follows from eigensolver_tol
    alone; it still fails on a skipped or repeated cycle (>= 1e-4 Ha per cycle there). It assumes the stored energies
    were solved at the same --eigensolver_tol."""
    return 2.0 * eigensolver_tol * max(abs(e - Enuc) for e in energies)


def new_threaded_ci(wfn: "pyci.wavefunction", total_spin: Optional[int]) -> "ThreadedCI":
    """The threaded engine over ``wfn``'s determinants. numba is imported only here: PyCI runs do not need it."""
    from rotation_threaded_ci import ThreadedCI
    return ThreadedCI(wfn, total_spin)


def require_the_rotation_engine(engine: str) -> None:
    """Raise unless ``engine`` can run here; the CLIs call it before any solve, not hours later at the rotation."""
    if engine != "threaded":
        return
    try:
        importlib.import_module("numba")      # imported, not only looked up: numba refuses a NumPy newer than it supports
    except ImportError as error:
        raise ValueError(f"--rotation_engine threaded (the default) needs numba, which does not import here ({error}): install "
                         "a numba that supports this NumPy, or pass --rotation_engine pyci (same energies within the "
                         "eigensolver tolerance, serial)") from error


def micro_casscf(
    obt_spatial: np.ndarray, tbt_spatial: np.ndarray, Enuc: float,
    wfn_initial: "pyci.wavefunction", coeffs_initial: np.ndarray,
    gradient_method: GradientMethod = "fd", max_macro: int = 1, energy_tol: float = 1e-8,
    eigensolver_tol: float = 1.0e-9,
    verbose: bool = True,
    total_spin: Optional[int] = None,
    checkpoint_path: Optional[str] = None,
    fcidump_sha256: Optional[str] = None,
    resume: Optional[RotationResume] = None,
    threaded_ci: Optional["ThreadedCI"] = None,
) -> MicroCasscfResult:
    """
    Alternate rotate (frozen RDMs) -> re-diag (fixed orbitals) within the
    fixed sampled determinant set until the energy stops improving.
    Monotonically lowers E_diag each cycle (variational principle). This is
    main.py --rotate_orbitals's only code path; max_macro=1 (default) is
    the single-shot case, no separate one-shot logic elsewhere.
    ``orbital_rotation`` is the product of every cycle's rotation, U = O_1 O_2 ... O_n: the final orbital j is
    sum_p U[p, j] phi_p in the input orbitals, and the final integrals are U.T @ h @ U.

    ``checkpoint_path`` (main.py --rotation_checkpoint): after every finished cycle, write_rotation_checkpoint with the
    cumulative U, every cycle's energy since the original start, determinant_fingerprint(wfn_initial) and
    ``fcidump_sha256`` (required with it).

    ``resume`` (load_rotation_resume; main.py --rotation_resume_from): continue a run stopped after
    len(energy_history) cycles. A cycle depends only on (integrals, determinant set) -- its RDMs come from the previous
    solve, L-BFGS starts from x = 0, the solve has no warm start -- so the integrals are rotated once by the stored U and
    the ground state in wfn_initial's determinants is solved there (the resume check: it must reproduce
    energy_history[-1] within resume_check_tolerance, and stored fingerprints must match this run's, else ValueError).
    max_macro stays the total cap: at most max_macro - len(energy_history) further cycles, none if the stored run had
    converged; e_prev starts at energy_history[-1], so the first resumed cycle can meet energy_tol. The result's
    energy_history, n_macro and orbital_rotation cover the whole run (stored + new); ``resumed_from`` names the file.

    ``threaded_ci`` (new_threaded_ci(wfn_initial, total_spin); main.py --rotation_engine threaded): every solve and RDM
    comes from it instead of PyCI. Same eigenproblem, start vector and tolerance, so energies agree within the eigensolver
    tolerance and either engine may resume the other's checkpoint.
    """
    if resume is None and max_macro < 1:
        raise ValueError(f"max_macro must be >= 1, got {max_macro}.")
    if checkpoint_path is not None and fcidump_sha256 is None:
        raise ValueError("a rotation checkpoint needs the input FCIDUMP's sha256 (fcidump_sha256)")
    fingerprint = determinant_fingerprint(wfn_initial) if (checkpoint_path is not None or resume is not None) else None
    ham_rot = None
    e_diag = None
    resume_info = None
    if resume is None:
        wfn, coeffs = wfn_initial, coeffs_initial
        obt_cur, tbt_cur = obt_spatial, tbt_spatial
        e_prev = None
        energy_history = []
        converged = False
        orbital_rotation = np.eye(obt_spatial.shape[0])
    else:
        source = f"{resume.get('path')} (sha256 {resume.get('sha256')})"
        if resume.get("determinant_fingerprint") is not None and resume["determinant_fingerprint"] != fingerprint:
            raise ValueError(f"rotation resume file {source} was written for another determinant set (fingerprint "
                             f"{resume['determinant_fingerprint']}, this run's {fingerprint}); refusing to resume")
        if resume.get("fcidump_sha256") is not None:
            if fcidump_sha256 is None:
                raise ValueError(f"rotation resume file {source} records its FCIDUMP's sha256 but this run's is unknown; "
                                 "cannot check the Hamiltonian, refusing to resume")
            if resume["fcidump_sha256"] != fcidump_sha256:
                raise ValueError(f"rotation resume file {source} was written for another FCIDUMP (sha256 "
                                 f"{resume['fcidump_sha256']}, this run's {fcidump_sha256}); refusing to resume")
        if resume.get("gradient_method") is not None and resume["gradient_method"] != gradient_method:
            raise ValueError(f"rotation resume file {source} was written with gradient_method "
                             f"{resume['gradient_method']!r}, this run's is {gradient_method!r}; refusing to resume")
        orbital_rotation = np.array(resume["orbital_rotation"], dtype=np.float64)
        if orbital_rotation.shape != obt_spatial.shape:
            raise ValueError(f"rotation resume file {source}: orbital_rotation has shape {orbital_rotation.shape}, the "
                             f"integrals {obt_spatial.shape}")
        energy_history = [float(e) for e in resume["energy_history"]]
        obt_cur, tbt_cur = rotate_spatial_integrals(orbital_rotation, obt_spatial, tbt_spatial)
        e_diag, coeffs, ham_rot, wfn = rediag_in_rotated_frame(
            obt_cur, tbt_cur, Enuc, wfn_initial, tol=eigensolver_tol, total_spin=total_spin, threaded_ci=threaded_ci
        )
        tolerance = resume_check_tolerance(eigensolver_tol, [e_diag, energy_history[-1]], Enuc)
        deviation = abs(e_diag - energy_history[-1])
        if verbose:
            print(f"[micro-CASSCF] resume from {source}: {len(energy_history)} cycle(s) done, "
                  f"check E={e_diag:.12f} vs stored {energy_history[-1]:.12f} (|dE|={deviation:.3g}, tol {tolerance:.3g})",
                  file=sys.stderr)
        if not deviation <= tolerance:
            raise ValueError(f"rotation resume check failed: the ground state in the stored orbitals of {source} is "
                             f"{e_diag!r}, the stored last cycle's {energy_history[-1]!r} (|dE| = {deviation:.3g} > "
                             f"{tolerance:.3g} = 2 * eigensolver_tol * |E - Enuc|): another determinant set, Hamiltonian "
                             "or orbital rotation; refusing to resume")
        e_prev = energy_history[-1]
        converged = bool(resume.get("converged", False))
        resume_info = {"path": resume.get("path"), "sha256": resume.get("sha256"), "cycles_before": len(energy_history),
                       "check_energy": e_diag, "check_tolerance": tolerance}

    first = len(energy_history)
    for it in range(first, first if converged else max(first, max_macro)):
        rdm1, rdm2_2d = (extract_rdms_from_pyci(wfn, coeffs) if threaded_ci is None
                         else threaded_ci.rdms_interleaved(coeffs))
        rot = optimize_orbitals_for_sqd(
            obt_cur, tbt_cur, Enuc, rdm1, rdm2_2d, gradient_method=gradient_method, verbose=verbose
        )
        e_diag, coeffs, ham_rot, wfn = rediag_in_rotated_frame(
            rot["obt_rot_spatial"], rot["tbt_rot_spatial"], Enuc, wfn, tol=eigensolver_tol, total_spin=total_spin,
            threaded_ci=threaded_ci,
        )
        obt_cur, tbt_cur = rot["obt_rot_spatial"], rot["tbt_rot_spatial"]
        orbital_rotation = orbital_rotation @ orbital_rotation_matrix(rot["x_opt"], rot["list_orb_rot"], obt_cur.shape[0])
        energy_history.append(e_diag)
        if verbose:
            print(f"[micro-CASSCF] iter {it}: E={e_diag:.10f}", file=sys.stderr)

        converged = e_prev is not None and abs(e_prev - e_diag) < energy_tol
        if checkpoint_path is not None:
            write_rotation_checkpoint(
                checkpoint_path, orbital_rotation=orbital_rotation, energy_history=energy_history,
                determinant_fingerprint=fingerprint, fcidump_sha256=fcidump_sha256,
                gradient_method=gradient_method, converged=converged,
            )
        if converged:
            break
        e_prev = e_diag

    return {
        "converged": converged, "n_macro": len(energy_history), "E_final": e_diag,
        "energy_history": energy_history, "wfn": wfn, "coeffs": coeffs,
        "obt_spatial": obt_cur, "tbt_spatial": tbt_cur, "ham": ham_rot, "orbital_rotation": orbital_rotation,
        "resumed_from": resume_info,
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
    fcidump_path: Optional[str] = None,
    checkpoint_path: Optional[str] = None,
    resume_from: Optional[str] = None,
    engine: RotationEngine = "threaded",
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

    checkpoint_path / resume_from (main.py --rotation_checkpoint / --rotation_resume_from; see micro_casscf) need
    fcidump_path, the input FCIDUMP whose sha256 the checkpoint records and a resume file is checked against. With
    neither, nothing changes. A resumed run's rotated FCIDUMP holds the final orbitals relative to the input FCIDUMP
    (micro_casscf's integrals are U.T h U of the input ones), and one more "[ROTATION] resumed_from=..." line names the
    file it continued.

    engine (--rotation_engine): "threaded" (default since 2026-12-24) takes every solve, RDM and <S^2> of the rotation from
    rotation_threaded_ci; "pyci" from PyCI, serial. Past THREADED_ENGINE_MAX_ORBITALS orbitals PyCI is used either way. The
    engine that ran is in the last "[ROTATION] engine=..." line and the result's ``engine``.
    """
    if engine not in ("pyci", "threaded"):
        raise ValueError(f"Unknown rotation engine: {engine!r}")
    if engine == "threaded" and wfn.nbasis > THREADED_ENGINE_MAX_ORBITALS:
        print(f"[ROTATION] {wfn.nbasis} orbitals: the threaded engine takes at most {THREADED_ENGINE_MAX_ORBITALS}, using PyCI",
              file=sys.stderr)
        engine = "pyci"
    require_the_rotation_engine(engine)
    if max_macro < 1:
        # micro_casscf's `for it in range(max_macro): ...` loop never binds
        # `it`/`e_diag` when max_macro <= 0, so its final `return` raises a
        # confusing UnboundLocalError deep inside this module instead of a
        # clear error at the call site. Every CLI that reaches this function
        # gets this validation for free rather than each needing its own.
        raise ValueError(f"max_macro must be >= 1, got {max_macro}.")

    resume_options = {}
    if checkpoint_path is not None or resume_from is not None:
        if fcidump_path is None:
            raise ValueError("a rotation checkpoint or resume needs the input FCIDUMP's path (fcidump_path)")
        resume_options = dict(
            checkpoint_path=checkpoint_path, fcidump_sha256=file_sha256(fcidump_path),
            resume=load_rotation_resume(resume_from) if resume_from is not None else None,
        )

    threaded_ci = new_threaded_ci(wfn, total_spin) if engine == "threaded" else None

    def spin_square(state_wfn, state_coeffs):
        return pyci_spin_square(state_wfn, state_coeffs) if threaded_ci is None else threaded_ci.spin_square(state_coeffs)

    s2_before = spin_square(wfn, coeffs)
    micro_result = micro_casscf(
        obt_spatial, tbt_spatial, Enuc, wfn, coeffs,
        gradient_method=gradient_method, max_macro=max_macro,
        eigensolver_tol=eigensolver_tol, total_spin=total_spin, threaded_ci=threaded_ci, **resume_options,
    )
    E_rot = micro_result["E_final"]
    s2_after = spin_square(micro_result["wfn"], micro_result["coeffs"])
    micro_result.update(S2_before=s2_before, S2_after=s2_after, engine=engine)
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
    rdm1_rot, rdm2_2d_rot = (extract_rdms_from_pyci(micro_result["wfn"], micro_result["coeffs"]) if threaded_ci is None
                             else threaded_ci.rdms_interleaved(micro_result["coeffs"]))
    orbene_rot = compute_rotated_orbital_energies(
        micro_result["obt_spatial"], micro_result["tbt_spatial"], rdm1_rot, rdm2_2d_rot,
        micro_result["obt_spatial"].shape[0],
    )
    np.save(rot_path + "_mo_energy.npy", orbene_rot)

    print(format_rotation_summary_line(e_before, E_rot, micro_result["n_macro"], micro_result["converged"]),
          file=sys.stderr)
    print(f"[ROTATION] S2_before={s2_before:.12g} S2_after={s2_after:.12g}", file=sys.stderr)
    print(format_rotation_fcidump_line(rot_path), file=sys.stderr)
    if micro_result.get("resumed_from") is not None:
        print(format_rotation_resume_line(**micro_result["resumed_from"]), file=sys.stderr)
    if threaded_ci is None:
        print(format_rotation_engine_line(engine), file=sys.stderr)
    else:
        import numba
        print(format_rotation_engine_line(engine, numba.get_num_threads(), numba.__version__), file=sys.stderr)
    return micro_result
