"""Threaded selected-CI engine for the orbital rotation's macro cycles (--rotation_engine threaded, the default).

The rotation's determinant set never changes across macro cycles; only the integrals do. PyCI (qc_pyci 0.6.4.dev8) rebuilds
its operator every cycle, and its build, matvec and RDMs are serial. Here (numba):

  * Pattern       -- for every determinant, the earlier determinants of the set one single or double excitation away (the
                     lower triangle: H is real symmetric). Once per set.
  * values        -- the matrix element of every coupling, recomputed each cycle from the integrals by the Slater rules.
  * sigma_stored  -- y = O x from the stored lower triangle, each element used for (i, j) and (j, i). Blocks of rows run in
                     parallel, each into its own output vector (N_BLOCKS of them), which are then summed.
  * rdms          -- gamma_pq = <a+_p a_q>, Gamma_pqrs = <a+_p a+_q a_s a_r> in one threaded pass over the pattern.
  * ThreadedCI    -- the above behind the calls micro_casscf makes: solve (utils_sample_reallocation_optimized.
                     _singlet_ground_state's algorithm: same penalty, ARPACK start vector, tolerance, dense branch and <S^2>
                     check; without a spin target the same solve of H alone) and RDMs in extract_rdms_from_pyci's layout.

Operators are O = sum h_pq a+_p a_q + 1/4 sum A_pqrs a+_p a+_q a_s a_r in spin orbitals (A antisymmetric in pq and in rs);
H, S^2 and H + lambda S^2 all have this form. Determinant key: alpha bits 0..nb-1, beta bits nb..2nb-1 (blocked spin
orbitals). Creation operators are ordered by spin-orbital index, so the phase is the parity of the occupied spin orbitals
below the one acted on (PyCI's convention). Keys are int64: nb <= 31. Memory: 12 bytes per pair of coupled
determinants (as PyCI's operator), plus N_BLOCKS vectors. The blocks do not depend on the thread count, so neither does any
result, to the last bit. The RDM pass has one Gamma, (2 nb)^4 doubles, per block: 0.5 GB at 16 orbitals; rdm_block_count
uses fewer blocks (so at most that many threads) from 23 orbitals on, to stay within RDM_SCRATCH_BYTES.
Threads: NUMBA_NUM_THREADS, else the job's PYCI_NUM_THREADS or OMP_NUM_THREADS (so runs sharing a node keep their share),
else every core. Measurements: experiments/rotation_speedup_2026-12-22/REPORT.md (main checkout).
"""
import os
from typing import Optional, Tuple

import numba as nb
import numpy as np
from numba import njit, prange
from scipy.sparse.linalg import ArpackError, LinearOperator, eigsh

from numba_threads import jobs_thread_count
from utils_sample_reallocation_optimized import DENSE_SPIN_SOLVE_MAX_DETS, SPIN_PENALTY_HA, SPIN_TOL, SpinTargetingError


N_BLOCKS = 64      # blocks of rows with their own output in sigma_stored and rdms: the most threads those two passes use
RDM_SCRATCH_BYTES = 2 * 1024**3      # cap on rdms' per-block Gamma arrays


# ── bit helpers ──────────────────────────────────────────────────────────────

@njit(inline="always", cache=True)
def _popcount(x):
    x = x - ((x >> 1) & 0x5555555555555555)
    x = (x & 0x3333333333333333) + ((x >> 2) & 0x3333333333333333)
    x = (x + (x >> 4)) & 0x0F0F0F0F0F0F0F0F
    return ((x * 0x0101010101010101) & 0x7FFFFFFFFFFFFFFF) >> 56


@njit(inline="always", cache=True)
def _lowest_bit_index(x):
    i = 0
    while (x >> i) & 1 == 0:
        i += 1
    return i


@njit(inline="always", cache=True)
def _sign_below(k, p):
    """(-1)^(number of occupied spin orbitals of k below p)."""
    return 1.0 - 2.0 * (_popcount(k & ((np.int64(1) << p) - 1)) & 1)


@njit(inline="always", cache=True)
def _bits(k, out):
    n = 0
    while k:
        b = _lowest_bit_index(k)
        out[n] = b
        n += 1
        k &= k - 1
    return n


# ── pattern ──────────────────────────────────────────────────────────────────

@njit(inline="always", cache=True)
def _lookup(sorted_keys, order, key):
    j = np.searchsorted(sorted_keys, key)
    if j < sorted_keys.shape[0] and sorted_keys[j] == key:
        return order[j]
    return -1


@njit(cache=True)
def _row_connections(row, key, nso, nbasis, sorted_keys, order, out, write):
    """Determinants of the set before ``row`` that are one single or double (Ms-conserving) excitation from its ``key``;
    writes them to ``out`` if ``write``. Returns the count."""
    occ = np.empty(64, np.int64)
    vir = np.empty(64, np.int64)
    no = _bits(key, occ)
    full = (np.int64(1) << nso) - 1
    nv = _bits(full & ~key, vir)
    cnt = 0
    # singles
    for a in range(no):
        oa = occ[a]
        for r in range(nv):
            vr = vir[r]
            if (oa < nbasis) != (vr < nbasis):
                continue
            j = _lookup(sorted_keys, order, key ^ (np.int64(1) << oa) ^ (np.int64(1) << vr))
            if 0 <= j < row:
                if write:
                    out[cnt] = j
                cnt += 1
    # doubles
    for a in range(no):
        oa = occ[a]
        for b in range(a + 1, no):
            ob = occ[b]
            nbeta_occ = (oa >= nbasis) + (ob >= nbasis)
            k2 = key ^ (np.int64(1) << oa) ^ (np.int64(1) << ob)
            for r in range(nv):
                vr = vir[r]
                for s in range(r + 1, nv):
                    vs = vir[s]
                    if (vr >= nbasis) + (vs >= nbasis) != nbeta_occ:
                        continue
                    j = _lookup(sorted_keys, order, k2 ^ (np.int64(1) << vr) ^ (np.int64(1) << vs))
                    if 0 <= j < row:
                        if write:
                            out[cnt] = j
                        cnt += 1
    return cnt


@njit(parallel=True, cache=True)
def _count_rows(keys, nso, nbasis, sorted_keys, order):
    n = keys.shape[0]
    counts = np.empty(n, np.int64)
    dummy = np.empty(1, np.int32)
    for i in prange(n):
        counts[i] = _row_connections(i, keys[i], nso, nbasis, sorted_keys, order, dummy, False)
    return counts


@njit(parallel=True, cache=True)
def _fill_rows(keys, nso, nbasis, sorted_keys, order, indptr, indices):
    n = keys.shape[0]
    for i in prange(n):
        _row_connections(i, keys[i], nso, nbasis, sorted_keys, order, indices[indptr[i]:indptr[i + 1]], True)
        indices[indptr[i]:indptr[i + 1]].sort()


@njit(parallel=True, cache=True)
def _first_missing_spin_flip(keys, nbasis, sorted_keys, order):
    """Index of a determinant one of whose pair spin flips (an open alpha-only orbital p and an open beta-only orbital
    q exchange spins: the off-diagonal action of S-S+) is not in the set, or -1. A set is closed under S^2 iff it is
    closed under these flips (every spin coupling of an open-shell pattern is reached by a chain of them)."""
    n = keys.shape[0]
    mask = (np.int64(1) << nbasis) - 1
    bad = np.full(n, False)
    for i in prange(n):
        k = keys[i]
        a = k & mask
        b = (k >> nbasis) & mask
        a_only = a & ~b
        b_only = b & ~a
        x = a_only
        while x and not bad[i]:
            p = _lowest_bit_index(x)
            y = b_only
            while y:
                q = _lowest_bit_index(y)
                flipped = (a ^ (np.int64(1) << p) ^ (np.int64(1) << q)) | (
                    (b ^ (np.int64(1) << p) ^ (np.int64(1) << q)) << nbasis)
                if _lookup(sorted_keys, order, flipped) < 0:
                    bad[i] = True
                    break
                y &= y - 1
            x &= x - 1
    for i in range(n):
        if bad[i]:
            return i
    return -1


def validate_keys(keys: np.ndarray, nbasis: int) -> None:
    """Refuse keys the int64 bit kernels cannot represent: 2 nbasis <= 62, no bits at or above 2 nbasis, one
    (n_alpha, n_beta) for every determinant."""
    if not 1 <= nbasis <= 31:
        raise ValueError(f"int64 keys need 1 <= nbasis <= 31, got nbasis={nbasis}")
    if keys.ndim != 1 or len(keys) == 0:
        raise ValueError("keys must be a non-empty 1-D array")
    if np.any(keys < 0) or np.any(keys >> (2 * nbasis)):
        raise ValueError(f"keys have bits at or above 2 * nbasis = {2 * nbasis}")
    mask = np.int64((1 << nbasis) - 1)
    n_up, n_dn = _popcount_array(keys & mask), _popcount_array(keys >> nbasis)
    if np.any(n_up != n_up[0]) or np.any(n_dn != n_dn[0]):
        raise ValueError("determinants with different (n_alpha, n_beta) in one set")


@njit(parallel=True, cache=True)
def _popcount_array(x):
    out = np.empty(x.shape[0], np.int64)
    for i in prange(x.shape[0]):
        out[i] = _popcount(x[i])
    return out


def keys_from_det_array(dets: np.ndarray, nbasis: int) -> np.ndarray:
    """PyCI det array (n, 2, nword) -> int64 keys alpha | beta << nbasis."""
    if 2 * nbasis > 62:
        raise ValueError(f"int64 keys need 2 * nbasis <= 62, got nbasis={nbasis}")
    a = dets[:, 0, 0].astype(np.int64)
    b = dets[:, 1, 0].astype(np.int64)
    return a | (b << nbasis)


class Pattern:
    """Couplings of a fixed determinant set: CSR (indptr int64, indices int32) of the strict lower
    triangle: row i lists the coupled determinants j < i."""

    def __init__(self, keys: np.ndarray, nbasis: int):
        self.keys = np.ascontiguousarray(keys, dtype=np.int64)
        validate_keys(self.keys, nbasis)
        self.nbasis = nbasis
        self.nso = 2 * nbasis
        order = np.argsort(self.keys, kind="stable")
        sorted_keys = self.keys[order]
        if np.any(sorted_keys[1:] == sorted_keys[:-1]):
            raise ValueError("duplicate determinants in the set")
        if len(self.keys) >= 2**31:
            raise ValueError("int32 column indices need fewer than 2^31 determinants")
        self._sorted_keys, self._order = sorted_keys, order.astype(np.int64)
        counts = _count_rows(self.keys, self.nso, nbasis, sorted_keys, order.astype(np.int64))
        self.indptr = np.zeros(len(self.keys) + 1, np.int64)
        np.cumsum(counts, out=self.indptr[1:])
        self.indices = np.empty(self.indptr[-1], np.int32)
        _fill_rows(self.keys, self.nso, nbasis, sorted_keys, order.astype(np.int64), self.indptr, self.indices)

    def assert_closed_under_spin_squared(self) -> None:
        """Raise ValueError unless the set is closed under S^2 (the repo's spin_squared_matrix refuses such sets too).
        On an open set the pattern's S^2 is P S^2 P, which does not commute with P H P: H + lambda S^2 would then not
        target a singlet of H. Call before any singlet-targeted solve."""
        i = _first_missing_spin_flip(self.keys, self.nbasis, self._sorted_keys, self._order)
        if i >= 0:
            raise ValueError(f"the determinants are not closed under S^2 (a spin flip of determinant {i}, key "
                             f"{int(self.keys[i])}, is missing)")

    def blocks(self, count: int = N_BLOCKS) -> np.ndarray:
        """count + 1 row bounds that split the couplings (and one diagonal element per row) about evenly."""
        work = self.indptr + np.arange(len(self.indptr))
        bounds = np.searchsorted(work, np.linspace(0, work[-1], count + 1))
        bounds[0], bounds[-1] = 0, len(self.keys)
        return bounds.astype(np.int64)

    @property
    def nnz(self) -> int:
        return int(self.indptr[-1])

    @property
    def nbytes(self) -> int:
        return self.indptr.nbytes + self.indices.nbytes + self.keys.nbytes


# ── operators in spin orbitals ───────────────────────────────────────────────

def antisymmetrize(g_phys: np.ndarray) -> np.ndarray:
    """A with 1/4 sum A_pqrs a+p a+q a_s a_r == 1/2 sum g_pqrs a+p a+q a_s a_r, antisymmetric in pq and in rs."""
    return 0.5 * (g_phys - g_phys.transpose(0, 1, 3, 2) - g_phys.transpose(1, 0, 2, 3) + g_phys.transpose(1, 0, 3, 2))


def spin_orbital_operator(h_spatial: np.ndarray, g_spatial_phys: np.ndarray):
    """Spin-free spatial (h_pq, g_pqrs with O = sum h a+a + 1/2 sum g_pqrs a+p a+q a_s a_r per spin) -> blocked spin
    orbital (h, A)."""
    n = h_spatial.shape[0]
    h = np.zeros((2 * n, 2 * n))
    h[:n, :n] = h_spatial
    h[n:, n:] = h_spatial
    g = np.zeros((2 * n,) * 4)
    for s in (0, 1):
        for t in (0, 1):
            g[s * n:(s + 1) * n, t * n:(t + 1) * n, s * n:(s + 1) * n, t * n:(t + 1) * n] = g_spatial_phys
    return np.ascontiguousarray(h), np.ascontiguousarray(antisymmetrize(g))


def spin_squared_operator(nbasis: int):
    """S^2 = Sz^2 + (S+ S- + S- S+)/2 as a spin-orbital (h, A): products of one-body operators B C = sum B_pq C_rs
    (delta_qr a+p a_s + a+p a+r a_s a_q)."""
    n = nbasis
    nso = 2 * n
    sz = np.zeros((nso, nso))
    sz[np.arange(n), np.arange(n)] = 0.5
    sz[np.arange(n, nso), np.arange(n, nso)] = -0.5
    sp = np.zeros((nso, nso))                       # S+ = sum_k a+_{k alpha} a_{k beta}
    sp[np.arange(n), np.arange(n, nso)] = 1.0
    sm = sp.T.copy()
    h = np.zeros((nso, nso))
    g = np.zeros((nso,) * 4)

    def add_product(B, C, w):
        nonlocal h, g
        h += w * (B @ C)
        # a+p a+r a_s a_q with coefficient B_pq C_rs -> g_{p r q s} = 2 B_pq C_rs in 1/2 sum g a+ a+ a a
        g += w * 2.0 * np.einsum("pq,rs->prqs", B, C)

    add_product(sz, sz, 1.0)
    add_product(sp, sm, 0.5)
    add_product(sm, sp, 0.5)
    return np.ascontiguousarray(h), np.ascontiguousarray(antisymmetrize(g))


# ── matrix elements and sigma ────────────────────────────────────────────────────────────────────

@njit(parallel=True, cache=True)
def diagonal(keys, h, A):
    n = keys.shape[0]
    out = np.empty(n)
    for i in prange(n):
        occ = np.empty(64, np.int64)
        no = _bits(keys[i], occ)
        v = 0.0
        for x in range(no):
            p = occ[x]
            v += h[p, p]
            for y in range(x + 1, no):
                v += A[p, occ[y], p, occ[y]]
        out[i] = v
    return out


def compact_tables(h, A, nbasis):
    """Cache-sized views of a spin-orbital (h, A) for values_compact. With creation and annihilation pairs sorted
    (r < s, a < b, blocked order puts alpha first), an Ms-conserving double reads only A[aa aa], A[bb bb] or
    A[a b a b] (n^4 each); a single reads A[r, m, a, m] (Sg[r, a, m], (2n)^3)."""
    n = nbasis
    Taa = np.ascontiguousarray(A[:n, :n, :n, :n])
    Tbb = np.ascontiguousarray(A[n:, n:, n:, n:])
    Tab = np.ascontiguousarray(A[:n, n:, :n, n:])
    m = np.arange(2 * n)
    Sg = np.ascontiguousarray(A[:, m, :, m].transpose(1, 2, 0))     # Sg[r, a, m] = A[r, m, a, m]
    return np.ascontiguousarray(h), Taa, Tbb, Tab, Sg


@njit(inline="always", cache=True)
def _element_compact(ki, kj, h, Taa, Tbb, Tab, Sg, n):
    diff = ki ^ kj
    rem = kj & diff
    add = ki & diff
    if _popcount(diff) == 2:
        a = _lowest_bit_index(rem)
        r = _lowest_bit_index(add)
        k = kj ^ (np.int64(1) << a)
        sign = _sign_below(kj, a) * _sign_below(k, r)
        v = h[r, a]
        spect = k
        while spect:
            v += Sg[r, a, _lowest_bit_index(spect)]
            spect &= spect - 1
        return sign * v
    a = _lowest_bit_index(rem)
    b = _lowest_bit_index(rem & (rem - 1))
    r = _lowest_bit_index(add)
    s = _lowest_bit_index(add & (add - 1))
    k1 = kj ^ (np.int64(1) << a)
    sign = _sign_below(kj, a)
    k2 = k1 ^ (np.int64(1) << b)
    sign *= _sign_below(k1, b)
    sign *= _sign_below(k2, s)
    k3 = k2 | (np.int64(1) << s)
    sign *= _sign_below(k3, r)
    if b < n:
        return sign * Taa[r, s, a, b]
    if a >= n:
        return sign * Tbb[r - n, s - n, a - n, b - n]
    return sign * Tab[r, s - n, a, b - n]


@njit(parallel=True, cache=True)
def values_compact(keys, indptr, indices, h, Taa, Tbb, Tab, Sg, n, out):
    """The matrix element of every coupling of the pattern, from compact_tables."""
    nrow = keys.shape[0]
    for i in prange(nrow):
        ki = keys[i]
        for t in range(indptr[i], indptr[i + 1]):
            out[t] = _element_compact(ki, keys[indices[t]], h, Taa, Tbb, Tab, Sg, n)


@njit(parallel=True, cache=True)
def sigma_stored(indptr, indices, vals, diag, bounds, buffers, x, y):
    """y = O x from O's diagonal and strict lower triangle. ``buffers`` (blocks, n) is scratch: block b writes rows below
    bounds[b + 1] of buffers[b] only, so no two threads write to one place."""
    n = indptr.shape[0] - 1
    n_blocks = bounds.shape[0] - 1
    for b in prange(n_blocks):
        out = buffers[b]
        out[:bounds[b + 1]] = 0.0
        for i in range(bounds[b], bounds[b + 1]):
            xi = x[i]
            acc = diag[i] * xi
            for t in range(indptr[i], indptr[i + 1]):
                j = indices[t]
                v = vals[t]
                acc += v * x[j]
                out[j] += v * xi
            out[i] += acc
    step = 4096
    for s in prange((n + step - 1) // step):
        lo = s * step
        hi = min(lo + step, n)
        y[lo:hi] = 0.0
        for b in range(n_blocks):
            for i in range(lo, min(hi, bounds[b + 1])):
                y[i] += buffers[b, i]


# ── RDMs ─────────────────────────────────────────────────────────────────────

@njit(parallel=True, cache=True)
def _rdm_blocks(keys, indptr, indices, c, nso, bounds):
    """Per block, half of each RDM: the terms with bra i > ket j, and half the diagonal ones. RDM = half + its transpose."""
    nchunk = bounds.shape[0] - 1
    g1 = np.zeros((nchunk, nso, nso))
    g2 = np.zeros((nchunk, nso, nso, nso, nso))
    for ch in prange(nchunk):
        G1 = g1[ch]
        G2 = g2[ch]
        occ = np.empty(64, np.int64)
        for i in range(bounds[ch], bounds[ch + 1]):
            ki = keys[i]
            ci = c[i]
            # diagonal
            w = 0.5 * ci * ci
            no = _bits(ki, occ)
            for x in range(no):
                p = occ[x]
                G1[p, p] += w
                for y in range(x + 1, no):
                    q = occ[y]
                    G2[p, q, p, q] += w
                    G2[q, p, q, p] += w
                    G2[p, q, q, p] -= w
                    G2[q, p, p, q] -= w
            # bra i, ket j
            for t in range(indptr[i], indptr[i + 1]):
                j = indices[t]
                kj = keys[j]
                diff = ki ^ kj
                rem = kj & diff
                add = ki & diff
                if _popcount(diff) == 2:
                    a = _lowest_bit_index(rem)
                    r = _lowest_bit_index(add)
                    k = kj ^ (np.int64(1) << a)
                    w = ci * c[j] * _sign_below(kj, a) * _sign_below(k, r)
                    G1[r, a] += w
                    spect = k
                    while spect:
                        m = _lowest_bit_index(spect)
                        G2[r, m, a, m] += w
                        G2[m, r, m, a] += w
                        G2[r, m, m, a] -= w
                        G2[m, r, a, m] -= w
                        spect &= spect - 1
                else:
                    a = _lowest_bit_index(rem)
                    b = _lowest_bit_index(rem & (rem - 1))
                    r = _lowest_bit_index(add)
                    s = _lowest_bit_index(add & (add - 1))
                    k1 = kj ^ (np.int64(1) << a)
                    sign = _sign_below(kj, a)
                    k2 = k1 ^ (np.int64(1) << b)
                    sign *= _sign_below(k1, b)
                    sign *= _sign_below(k2, s)
                    k3 = k2 | (np.int64(1) << s)
                    sign *= _sign_below(k3, r)
                    w = ci * c[j] * sign
                    G2[r, s, a, b] += w
                    G2[s, r, b, a] += w
                    G2[r, s, b, a] -= w
                    G2[s, r, a, b] -= w
    return g1, g2


def rdm_block_count(nso: int) -> int:
    """Blocks of the RDM pass: N_BLOCKS, or as many Gamma arrays as RDM_SCRATCH_BYTES holds. A function of the orbital count
    only, so the RDMs do not depend on the thread count."""
    return max(1, min(N_BLOCKS, RDM_SCRATCH_BYTES // (8 * nso**4)))


def rdms(pattern: Pattern, c: np.ndarray):
    """(gamma_pq = <a+p a_q>, Gamma_pqrs = <a+p a+q a_s a_r>) in blocked spin orbitals."""
    g1, g2 = _rdm_blocks(pattern.keys, pattern.indptr, pattern.indices, np.ascontiguousarray(c, dtype=float),
                         pattern.nso, pattern.blocks(rdm_block_count(pattern.nso)))
    g1, g2 = g1.sum(axis=0), g2.sum(axis=0)
    return g1 + g1.T, g2 + g2.transpose(2, 3, 0, 1)


# ── the engine micro_casscf calls ────────────────────────────────────────────

def use_the_jobs_thread_count() -> None:
    """numba's threads: NUMBA_NUM_THREADS when set, else the first of PYCI_NUM_THREADS, OMP_NUM_THREADS that is set."""
    if "NUMBA_NUM_THREADS" in os.environ:
        return
    count = jobs_thread_count()
    if count is not None:
        nb.set_num_threads(min(count, nb.config.NUMBA_NUM_THREADS))


class ThreadedCI:
    """Ground state and RDMs over ``wfn``'s determinants, kept in ``wfn``'s own order, for any spatial integrals.

    ``total_spin``: 0 solves for the lowest singlet (the set must be closed under S^2), None for the lowest root of any spin.
    One instance serves a whole rotation: the pattern and the array of element values are allocated once."""

    def __init__(self, wfn, total_spin: Optional[int]):
        if total_spin not in (None, 0):
            raise NotImplementedError(f"spin-targeted solves target singlets only (H + lambda S^2), got total_spin={total_spin}")
        use_the_jobs_thread_count()
        self.singlet = total_spin == 0
        if self.singlet and wfn.nocc_up != wfn.nocc_dn:
            raise SpinTargetingError(f"no singlet has M_s = {(wfn.nocc_up - wfn.nocc_dn) / 2}")
        self.nbasis = wfn.nbasis
        self.pattern = Pattern(keys_from_det_array(wfn.to_det_array(), wfn.nbasis), wfn.nbasis)
        if self.singlet:
            try:
                self.pattern.assert_closed_under_spin_squared()
            except ValueError as error:
                raise SpinTargetingError(str(error)) from error
        self._s2 = spin_squared_operator(self.nbasis)
        self._values = np.empty(self.pattern.nnz)
        self._buffers = None      # sigma_stored's scratch, allocated at the first ARPACK solve
        self._vector = None       # the vector self._blocked_rdms belongs to
        self._blocked_rdms = None

    def _rdms_of(self, coeffs: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        """rdms of ``coeffs``, kept for the last vector: a cycle asks for the energy, <S^2> and RDMs of the same one."""
        if self._vector is None or not np.array_equal(self._vector, coeffs):
            self._blocked_rdms = rdms(self.pattern, coeffs)
            self._vector = np.array(coeffs, dtype=float)
        return self._blocked_rdms

    def _expectation(self, operator: Tuple[np.ndarray, np.ndarray], coeffs: np.ndarray) -> float:
        (h, A), (g1, g2) = operator, self._rdms_of(coeffs)
        return float(np.sum(h * g1) + 0.25 * np.sum(A * g2)) / float(np.dot(coeffs, coeffs))

    def spin_square(self, coeffs: np.ndarray) -> float:
        """<S^2> of the vector (orbital_rotation_utils.pyci_spin_square's value). On a set not closed under S^2 too: the
        expectation value needs only the couplings inside the set."""
        return self._expectation(self._s2, coeffs)

    def rdms_interleaved(self, coeffs: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        """(rdm1, rdm2_2d) in extract_rdms_from_pyci's layout: interleaved spin orbitals, the 2-RDM flattened to a matrix."""
        nso = 2 * self.nbasis
        blocked = np.arange(nso).reshape(2, self.nbasis).T.reshape(-1)      # interleaved index -> blocked index
        g1, g2 = self._rdms_of(coeffs)
        return g1[np.ix_(blocked, blocked)], g2[np.ix_(blocked, blocked, blocked, blocked)].reshape(nso**2, nso**2)

    def solve(self, one_mo: np.ndarray, two_mo: np.ndarray, ecore: float, tol: float) -> Tuple[float, np.ndarray]:
        """(<H> with ``ecore``, vector) of the target root; ``one_mo``/``two_mo`` as pyci.hamiltonian takes them.
        Raises SpinTargetingError when a singlet was asked for and it cannot return one, as singlet_ground_state does."""
        hamiltonian = spin_orbital_operator(one_mo, two_mo)
        h, A = ((a + SPIN_PENALTY_HA * b for a, b in zip(hamiltonian, self._s2)) if self.singlet else hamiltonian)
        p, vals = self.pattern, self._values
        diag = diagonal(p.keys, h, A)
        values_compact(p.keys, p.indptr, p.indices, *compact_tables(h, A, self.nbasis), self.nbasis, vals)
        n = len(p.keys)
        if n < DENSE_SPIN_SOLVE_MAX_DETS:
            penalized = np.diag(diag)
            rows = np.repeat(np.arange(n), np.diff(p.indptr))
            penalized[rows, p.indices] = penalized[p.indices, rows] = vals
            vec = np.linalg.eigh(penalized)[1][:, 0]
        else:
            bounds = p.blocks()
            if self._buffers is None:
                self._buffers = np.empty((N_BLOCKS, n))

            def matvec(x):
                y = np.empty(n)
                sigma_stored(p.indptr, p.indices, vals, diag, bounds, self._buffers, np.ascontiguousarray(x, dtype=float).reshape(-1), y)
                return y

            start = np.random.default_rng(0).standard_normal(n)
            start /= np.linalg.norm(start)
            try:
                vec = eigsh(LinearOperator((n, n), dtype=float, matvec=matvec), k=1, which="SA", v0=start, tol=tol)[1][:, 0]
            except ArpackError as error:
                if not self.singlet:
                    raise
                raise SpinTargetingError(f"the singlet-targeted ARPACK solve failed: {error}") from error
        vec = np.ascontiguousarray(vec, dtype=float)
        spin = self.spin_square(vec) if self.singlet else 0.0
        if not abs(spin) <= SPIN_TOL:
            raise SpinTargetingError(f"the singlet-targeted solve returned <S^2> = {spin:.3g}: a spin-S root lies more than "
                                     f"{SPIN_PENALTY_HA} S(S+1) Ha below the set's lowest singlet (raise SPIN_PENALTY_HA), or "
                                     f"the solve tolerance is too loose")
        return self._expectation(hamiltonian, vec) + ecore, vec
