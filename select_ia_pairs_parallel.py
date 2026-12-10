"""
select_ia_pairs_parallel.py
===========================
Drop-in replacement for `select_ia_pairs_for_CSF_E0_with_sym_CSF` from utilscsf.

WHY THIS EXISTS
---------------
The original function has a serial outer loop over all CSFs:

    for iCSF in range(nCSF):          # <-- serial, nCSF = 1516 for sen=6
        for ia_pair in grouped_ia_pairs:   # <-- serial, ~tens of pairs
            ... build augmented H, diagonalize ...

Each (iCSF, ia_pair) iteration is fully independent — it only reads shared
read-only data (list_CSF, Hmat_CSF, E0_CSF, Enuc, obt, tbt).  The `nparal`
argument in the original only parallelizes the sub-H-matrix build inside each
(iCSF, ia_pair) step, which is a small matrix (a handful of extra rows/cols on
top of the nCSF×nCSF base).  That gives poor parallel efficiency because:
  - The sub-matrices are tiny (nCSF + a few rows), dominated by the serial
    overhead of spawning workers.
  - The outer loop stays serial, so 1515/1516 of the work is sequential.

THE FIX
-------
Parallelize over iCSF using multiprocessing.Pool.  Each worker:
  1. Receives its CSF index (and all read-only data via an initializer).
  2. Runs the full ia-pair screening loop for that one CSF.
  3. Returns (iCSF, list_ex_space, list_ia_pair, list_genmat, sym_CSF_vec).

Inside each worker we use the *serial* H-matrix build (nparal=1) for the
small augmented matrices — nesting Pool inside Pool deadlocks on most OSes.
The large base Hmat_CSF is built once in the main process with nparal workers
before any forking, exactly as before.

USAGE
-----
(The pair selection without Step 1 and the energy loop, for the other orders of main.py
--ucsf_pair_excitation_order, is a separate section below; the orders are in ucsf_pair_excitation_orders.py.)

This file defines one public function:

    select_ia_pairs_for_CSF_E0_with_sym_CSF_parallel(
        list_CSF, list_SOMO_DMO, grouped_ia_pairs,
        Enuc, obt, tbt,
        l_include_ia_in_CAS, actmo_start, actmo_end,
        l_axial_sym=False, list_sym_sign=[],
        Ethrsh=1.0e-3, list_mo_exclud=[],
        nparal=1, debug=False
    )

The signature is identical to the original so it can be swapped in without
changing any call sites.  `nparal` now controls:
  - The number of parallel workers for building the large base Hmat_CSF
    (unchanged from original).
  - The number of parallel workers for the outer CSF loop (new).

HOW TO INTEGRATE
----------------
In utilscsf.py (or wherever the original lives), add at the top:

    from select_ia_pairs_parallel import (
        select_ia_pairs_for_CSF_E0_with_sym_CSF_parallel as
        select_ia_pairs_for_CSF_E0_with_sym_CSF,
    )

Or just paste the contents of this file into utilscsf.py and rename the
function (or alias the old one).

IMPORTANT NOTES
---------------
* The axial-symmetry branch (l_axial_sym=True) is also parallelized; the
  worker handles both branches.  For Fe2S2 l_axial_sym is always False so
  that branch has had less testing — inspect the output carefully if you ever
  enable it.

* The order of results in list_list_ex_space etc. is preserved: workers
  return (iCSF, ...) tuples and results are sorted by iCSF before assembly.

* Memory: each worker gets a copy of (list_CSF, Hmat_CSF, grouped_ia_pairs,
  obt, tbt) via the Pool initializer (shared memory on fork-based systems,
  copied on spawn-based ones like macOS default).  For 1516 CSFs and a
  1516×1516 float64 matrix that's ~18 MB per worker — negligible.
"""

import sys
import numpy as np
from multiprocessing import Pool, get_context

# ── Deterministic screening ───────────────────────────────────────────────────
# Each CSF's selected pairs are ordered by the energy they lower, and that order is the
# order their (non-commuting) rotations are applied in, so it defines the UCSF. The
# lowering of a weakly coupled pair is ~1e-13 Ha, i.e. eigensolver noise, so the solver
# must start from a fixed vector (OpenFermion's get_ground_state uses ARPACK's random one)
# and near-equal lowerings must be ordered by something other than their noise.
IMPROVE_TIE_HA = 1e-10       # lowerings closer than this are ties, ordered by pair index
DENSE_BELOW = 64             # dimension below which a dense solve is cheaper than ARPACK
_START_SEED = 20260925       # seeds the generic component of every starting vector
_START_MIX = 1e-3            # weight of that component next to a warm start


def _start_vector(n, warm=None):
    """Fixed ARPACK starting vector: a seeded generic vector (never symmetry-orthogonal to the
    ground state), or a warm start (zero-padded) plus a small multiple of it, so it is never
    an exact eigenvector (on which ARPACK would restart from a random vector)."""
    v0 = np.random.default_rng(_START_SEED).standard_normal(n)
    if warm is not None:
        v0 *= _START_MIX / np.linalg.norm(v0)
        v0[:len(warm)] += warm
    return v0 / np.linalg.norm(v0)


def lowest_eigenpair(hmat, warm=None):
    """Lowest eigenvalue and eigenvector of a real symmetric matrix, deterministically."""
    n = hmat.shape[0]
    if n < DENSE_BELOW:
        values, vectors = np.linalg.eigh(hmat.toarray() if hasattr(hmat, "toarray") else hmat)
        return float(values[0]), vectors[:, 0]
    from scipy.sparse.linalg import eigsh
    values, vectors = eigsh(hmat, k=1, which="SA", v0=_start_vector(n, warm), maxiter=10 ** 7)
    return float(values[0]), vectors[:, 0]


def order_by_improvement(pairs, improvements, tol=IMPROVE_TIE_HA):
    """``pairs`` sorted by ascending energy lowering; lowerings within ``tol`` of the first
    of their run count as tied and are ordered by pair index, so solver noise cannot
    reorder them."""
    order = sorted(range(len(pairs)), key=lambda k: improvements[k])
    groups, anchor = [], None
    for k in order:
        if anchor is None or improvements[k] - anchor > tol:
            groups.append([])
            anchor = improvements[k]
        groups[-1].append(k)
    return [pairs[k] for group in groups for k in sorted(group, key=lambda k: pairs[k])]


# ── Pairs without the pool energy loop (main.py --ucsf_pair_excitation_order) ─────
# global_energy_lowering is the order above: Step 1 and the per-pair energy loop, so a UCSF needs
# every pool CSF (bug ledger O-32). The other orders (ucsf_pair_excitation_orders.py) keep the
# pairs global_energy_lowering keeps with Ethrsh = 0 (pairs_with_pair_excited_csfs) and order
# them by their own key; pair_excitation_spaces_in_order then builds the UCSF inputs in that order.


def _sector_local_worker_init(list_CSF, grouped_ia_pairs, list_mo_exclud):
    """Per-worker state of the selection without the energy loop (no Hamiltonian is needed)."""
    import os
    for _var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[_var] = "2"  # as _worker_init
    import utilcsf as _u
    _W['list_CSF']                 = list_CSF
    _W['grouped_ia_pairs']         = grouped_ia_pairs
    _W['list_mo_exclud']           = list_mo_exclud
    # prepare_UCSF_for_one_CSF at zero angles, without its unread identity rotation
    _W['pair_excitation_space_and_generators_of_one_CSF'] = _u.pair_excitation_space_and_generators_of_one_CSF
    _W['PairScreenOfOneCSF'] = _u.PairScreenOfOneCSF


def _pairs_and_pair_excited_csfs(iCSF):
    """The pool's pair groups that excite CSF iCSF, in pool order, and each one's pair-excited CSFs: Step 3's screen of the
    normal branch of _process_one_csf (exclusion, then a non-empty excitation space), without its energy."""
    CSF = _W['list_CSF'][iCSF]
    list_mo_exclud = _W['list_mo_exclud']
    screen = _W['PairScreenOfOneCSF'](CSF)
    kept, extras = [], []
    for ia_pair in _W['grouped_ia_pairs']:
        if any(pair[0] in list_mo_exclud or pair[1] in list_mo_exclud for pair in ia_pair):
            continue
        # a group no pair of which enters the space leaves the reference alone: not kept, so not built
        if not screen.group_can_excite([ia_pair]):
            continue
        list_pair_ex_space, _ = _W['pair_excitation_space_and_generators_of_one_CSF'](CSF, [ia_pair])
        if len(list_pair_ex_space) > 1:
            kept.append(ia_pair)
            extras.append(list_pair_ex_space[1:])
    return kept, extras


def _pair_excitation_space_in_order(item):
    """One CSF's pair-excited space and one generator per pair group, for the groups in the given
    order: the final build of _process_one_csf's normal branch, with the order supplied."""
    CSF, list_ia_pair = item
    list_pair_ex_space, list_genmat = _W['pair_excitation_space_and_generators_of_one_CSF'](CSF, list_ia_pair)
    sym_CSF_vec = np.zeros(len(list_pair_ex_space))
    sym_CSF_vec[0] = 1.0
    return list_pair_ex_space, list_genmat, sym_CSF_vec


def _map_sector_local(function, items, list_CSF, grouped_ia_pairs, list_mo_exclud, nparal):
    """``function`` over ``items`` with nparal workers (serially in this process for nparal = 1)."""
    initargs = (list_CSF, grouped_ia_pairs, list_mo_exclud)
    if nparal > 1:
        with get_context('forkserver').Pool(processes=nparal, initializer=_sector_local_worker_init,
                                            initargs=initargs) as pool:
            return pool.map(function, items, chunksize=1)
    _sector_local_worker_init(*initargs)
    return [function(item) for item in items]


def pairs_with_pair_excited_csfs(list_CSF, grouped_ia_pairs, actmo_start, actmo_end, list_mo_exclud=[], nparal=1):
    """(per CSF its pair groups with a non-empty excitation space, in pool order; per CSF and pair group its pair-excited
    CSFs, the extra CSFs of _process_one_csf), without Step 1 or the energy loop (no axial symmetry).

    With Ethrsh = 0 and l_include_ia_in_CAS (main.py's call), global_energy_lowering keeps exactly these for every group
    inside the CSF window [actmo_start, actmo_end], whatever its lowering. A group outside the window it keeps only if its
    lowering is nonzero, which only its energy loop knows; here such a group is kept, and the count of them is printed (0
    when the CSF and UCSF windows coincide, as in every study so far).
    """
    results = _map_sector_local(_pairs_and_pair_excited_csfs, range(len(list_CSF)),
                                list_CSF, grouped_ia_pairs, list_mo_exclud, nparal)
    list_list_ia_pair = [kept for kept, _ in results]
    list_list_extra_CSF = [extras for _, extras in results]
    n_outside_window = sum(
        1 for groups in list_list_ia_pair for group in groups
        if not all(actmo_start <= pair[0] and pair[1] <= actmo_end for pair in group))
    print(f'  Pairs without the energy loop: {sum(len(g) for g in list_list_ia_pair)} pairs over '
          f'{len(list_CSF)} CSFs; {n_outside_window} outside the CSF window [{actmo_start}, {actmo_end}] '
          '(global_energy_lowering would keep those only if they lower the pool energy)')
    return list_list_ia_pair, list_list_extra_CSF


def pair_excitation_spaces_in_order(list_CSF, list_list_ia_pair, nparal=1):
    """(list_list_ex_space, list_list_genmat, list_sym_CSF_vec) for pairs already in their final
    order, shaped as select_ia_pairs_for_CSF_E0_with_sym_CSF_parallel returns them."""
    results = _map_sector_local(_pair_excitation_space_in_order, list(zip(list_CSF, list_list_ia_pair)),
                                [], [], [], nparal)
    list_list_ex_space = [ex_space for ex_space, _, _ in results]
    list_list_genmat = [genmat for _, genmat, _ in results]
    list_sym_CSF_vec = [sym_vec for _, _, sym_vec in results]
    return list_list_ex_space, list_list_genmat, list_sym_CSF_vec


# ── Module-level globals used by worker processes ─────────────────────────────
# Populated by _worker_init; never written after that.
_W = {}


def _worker_init(list_CSF, list_SOMO_DMO, Hmat_CSF, E0_CSF, psi_GS_CSF,
                 grouped_ia_pairs, Enuc, obt, tbt,
                 l_include_ia_in_CAS, actmo_start, actmo_end,
                 l_axial_sym, list_sym_sign,
                 Ethrsh, list_mo_exclud, debug):
    """Initialise per-worker read-only state (called once per worker process)."""
    import os
    for _var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[_var] = "2"  # Avoid nested parallelism inside workers (inefficient and can deadlock)
    _W['list_CSF']            = list_CSF
    _W['list_SOMO_DMO']       = list_SOMO_DMO
    _W['Hmat_CSF']            = Hmat_CSF
    _W['E0_CSF']              = E0_CSF
    _W['psi_GS_CSF']          = psi_GS_CSF
    _W['grouped_ia_pairs']    = grouped_ia_pairs
    _W['Enuc']                = Enuc
    _W['obt']                 = obt
    _W['tbt']                 = tbt
    _W['l_include_ia_in_CAS'] = l_include_ia_in_CAS
    _W['actmo_start']         = actmo_start
    _W['actmo_end']           = actmo_end
    _W['l_axial_sym']         = l_axial_sym
    _W['list_sym_sign']       = list_sym_sign
    _W['Ethrsh']              = Ethrsh
    _W['list_mo_exclud']      = list_mo_exclud
    _W['debug']               = debug

    # Import utilscsf functions inside the worker so we don't have to pass
    # them as arguments (they're not picklable).
    # Adjust the import path if utilscsf lives elsewhere.
    import utilcsf as _u
    _W['prepare_UCSF_for_one_CSF']         = _u.prepare_UCSF_for_one_CSF
    _W['combine_two_list_ex_spaces']        = _u.combine_two_list_ex_spaces
    _W['construct_Hmat_CSFs']              = _u.construct_Hmat_CSFs
    _W['Helm_between_CSFs']               = _u.Helm_between_CSFs
    _W['make_list_genmat_for_sym_CSF']     = _u.make_list_genmat_for_sym_CSF


def _process_one_csf(iCSF):
    """
    Worker function: screen ia pairs for a single CSF index.

    Returns
    -------
    tuple (iCSF, list_ex_space, list_ia_pair, list_genmat, sym_CSF_vec)
    """
    # Unpack worker-local read-only state
    list_CSF            = _W['list_CSF']
    list_SOMO_DMO       = _W['list_SOMO_DMO']
    Hmat_CSF            = _W['Hmat_CSF']
    E0_CSF              = _W['E0_CSF']
    psi_GS_CSF          = _W['psi_GS_CSF']
    grouped_ia_pairs    = _W['grouped_ia_pairs']
    Enuc                = _W['Enuc']
    obt                 = _W['obt']
    tbt                 = _W['tbt']
    l_include_ia_in_CAS = _W['l_include_ia_in_CAS']
    actmo_start         = _W['actmo_start']
    actmo_end           = _W['actmo_end']
    l_axial_sym         = _W['l_axial_sym']
    list_sym_sign       = _W['list_sym_sign']
    Ethrsh              = _W['Ethrsh']
    list_mo_exclud      = _W['list_mo_exclud']
    debug               = _W['debug']

    prepare_UCSF_for_one_CSF     = _W['prepare_UCSF_for_one_CSF']
    combine_two_list_ex_spaces    = _W['combine_two_list_ex_spaces']
    construct_Hmat_CSFs          = _W['construct_Hmat_CSFs']
    Helm_between_CSFs            = _W['Helm_between_CSFs']
    make_list_genmat_for_sym_CSF  = _W['make_list_genmat_for_sym_CSF']

    nCSF = len(list_CSF)

    list_ia_one_CSF = []
    list_improve    = []

    # ── Axial-symmetry branch (degenerate CSF pair) ───────────────────────────
    if l_axial_sym and list_sym_sign[iCSF] != 0:
        CSF1 = list_CSF[iCSF]
        CSF2 = list_CSF[iCSF + 1]

        for ia_pair in grouped_ia_pairs:
            # Check exclusion
            l_ia_exclud = any(
                pair[0] in list_mo_exclud or pair[1] in list_mo_exclud
                for pair in ia_pair
            )
            if l_ia_exclud:
                print(f'[CSF {iCSF}] {ia_pair} contains mo in list_mo_exclud. Skipping.')
                continue

            UCSF1, Uvec1, list_pair_ex_space1, Umat1, _ = \
                prepare_UCSF_for_one_CSF(CSF1, [ia_pair], [0.0], False)
            UCSF2, Uvec2, list_pair_ex_space2, Umat2, _ = \
                prepare_UCSF_for_one_CSF(CSF2, [ia_pair], [0.0], False)

            if len(list_pair_ex_space1) != len(list_pair_ex_space2):
                print(f'Strange: sym pair ex-spaces differ in size for ia_pair {ia_pair}. '
                      'Bombing out!')
                sys.exit()

            list_pair_ex_combine, list_corspnd, _ = combine_two_list_ex_spaces(
                list_pair_ex_space1, list_pair_ex_space2, list_sym_sign[iCSF], False)

            if len(list_pair_ex_space1) == 1:
                continue  # No excited CSFs

            list_extra_CSF = (list_pair_ex_space1[1:]
                              + list_pair_ex_combine[len(list_pair_ex_space1) + 1:])
            if len(list_extra_CSF) == 0:
                print('No extra CSFs in excitation. Bombing out!')
                sys.exit()

            ndim_with_extra_CSF = nCSF + len(list_extra_CSF)
            Hmat_CSF_extra = np.zeros([ndim_with_extra_CSF, ndim_with_extra_CSF])
            Hmat_CSF_extra[:nCSF, :nCSF] = Hmat_CSF

            # Use serial build inside worker (nesting pools deadlocks)
            Hmat_extra = construct_Hmat_CSFs(list_extra_CSF, Enuc, obt, tbt)
            Hmat_CSF_extra[nCSF:, nCSF:] = Hmat_extra

            for iextra, CSFextra in enumerate(list_extra_CSF):
                for jCSF, CSForig in enumerate(list_CSF):
                    Helm = Helm_between_CSFs(Enuc, obt, tbt, CSForig, CSFextra)
                    Hmat_CSF_extra[nCSF + iextra, jCSF] = Helm
                    Hmat_CSF_extra[jCSF, nCSF + iextra] = Helm

            E0_extra, _ = lowest_eigenpair(Hmat_CSF_extra, warm=psi_GS_CSF)
            improve = E0_extra - E0_CSF

            if improve > 1.0e-8:
                print(f'Strange! E0 larger with extra CSFs by {improve}. Bombing out!')
                sys.exit()

            l_ia_in_AS = all(
                actmo_start <= pair[0] and pair[1] <= actmo_end
                for pair in ia_pair
            )
            if abs(improve) > Ethrsh or (l_include_ia_in_CAS and l_ia_in_AS):
                list_improve.append(improve)
                list_ia_one_CSF.append(ia_pair)

    # ── Normal (non-symmetric) branch ─────────────────────────────────────────
    else:
        CSF = list_CSF[iCSF]

        for ia_pair in grouped_ia_pairs:
            l_ia_in_AS  = True
            l_ia_exclud = False
            for pair in ia_pair:
                if pair[0] < actmo_start or pair[1] > actmo_end:
                    l_ia_in_AS = False
                if pair[0] in list_mo_exclud or pair[1] in list_mo_exclud:
                    l_ia_exclud = True
            if l_ia_exclud:
                continue

            UCSF, Uvec, list_pair_ex_space, Umat, _ = \
                prepare_UCSF_for_one_CSF(CSF, [ia_pair], [0.0], False)

            if len(list_pair_ex_space) == 1:
                continue  # No excited CSFs

            list_extra_CSF      = list_pair_ex_space[1:]
            ndim_with_extra_CSF = nCSF + len(list_extra_CSF)

            Hmat_CSF_extra = np.zeros([ndim_with_extra_CSF, ndim_with_extra_CSF])
            Hmat_CSF_extra[:nCSF, :nCSF] = Hmat_CSF

            # Serial build inside worker
            Hmat_extra = construct_Hmat_CSFs(list_extra_CSF, Enuc, obt, tbt)
            Hmat_CSF_extra[nCSF:, nCSF:] = Hmat_extra

            for iextra, CSFextra in enumerate(list_extra_CSF):
                for jCSF, CSForig in enumerate(list_CSF):
                    Helm = Helm_between_CSFs(Enuc, obt, tbt, CSForig, CSFextra)
                    Hmat_CSF_extra[nCSF + iextra, jCSF] = Helm
                    Hmat_CSF_extra[jCSF, nCSF + iextra] = Helm

            E0_extra, _ = lowest_eigenpair(Hmat_CSF_extra, warm=psi_GS_CSF)
            improve = E0_extra - E0_CSF

            if improve > 1.0e-8:
                print(f'Strange! E0 larger with extra CSFs by {improve}. Bombing out!')
                sys.exit()

            if abs(improve) > Ethrsh or (l_include_ia_in_CAS and l_ia_in_AS):
                list_improve.append(improve)
                list_ia_one_CSF.append(ia_pair)

    # ── Order selected pairs by energy improvement (ascending; ties by pair index) ─
    sorted_list_ia_one_CSF = order_by_improvement(list_ia_one_CSF, list_improve)

    list_zero_theta = [0.0] * len(sorted_list_ia_one_CSF)

    # ── Build genmat (same logic as original, but for one CSF) ───────────────
    if l_axial_sym and list_sym_sign[iCSF] != 0:
        CSF1      = list_CSF[iCSF]
        CSF2      = list_CSF[iCSF + 1]
        SOMO_DMO1 = list_SOMO_DMO[iCSF]
        SOMO_DMO2 = list_SOMO_DMO[iCSF + 1]
        list_regroupped_ia, list_genmat, list_pair_ex_combine, sym_CSF_vec = \
            make_list_genmat_for_sym_CSF(
                CSF1, CSF2, SOMO_DMO1, SOMO_DMO2,
                list_sym_sign[iCSF],
                sorted_list_ia_one_CSF, list_zero_theta, False)
        list_ex_space = list_pair_ex_combine
        list_ia_pair  = list_regroupped_ia
    else:
        CSF = list_CSF[iCSF]
        UCSF, Uvec, list_pair_ex_space, Umat, list_genmat = \
            prepare_UCSF_for_one_CSF(CSF, sorted_list_ia_one_CSF, list_zero_theta, False)
        list_ex_space = list_pair_ex_space
        list_ia_pair  = sorted_list_ia_one_CSF
        sym_CSF_vec   = np.zeros(len(list_pair_ex_space))
        sym_CSF_vec[0] = 1.0

    return iCSF, list_ex_space, list_ia_pair, list_genmat, sym_CSF_vec


# ── Public replacement function ───────────────────────────────────────────────

def select_ia_pairs_for_CSF_E0_with_sym_CSF_parallel(
        list_CSF, list_SOMO_DMO, grouped_ia_pairs,
        Enuc, obt, tbt,
        l_include_ia_in_CAS, actmo_start, actmo_end,
        l_axial_sym=False, list_sym_sign=[],
        Ethrsh=1.0e-3, list_mo_exclud=[],
        nparal=1, debug=False):
    """
    Parallelized drop-in replacement for
    ``select_ia_pairs_for_CSF_E0_with_sym_CSF``.
    """
    # Lazy import so this file can be imported without utilcsf on the path
    # (the workers import it themselves).
    import utilcsf as _u

    if debug:
        print('\nIn select_ia_pairs_for_CSF_E0_with_sym_CSF_parallel')

    # ── Step 1: Build the base Hmat_CSF (parallel, as in original) ───────────
    if nparal > 1:
        Hmat_CSF = _u.construct_Hmat_CSFs_paral_triu(list_CSF, Enuc, obt, tbt, nparal)
    else:
        Hmat_CSF = _u.construct_Hmat_CSFs(list_CSF, Enuc, obt, tbt)

    E0_CSF, psi_GS_CSF = lowest_eigenpair(Hmat_CSF)
    if debug:
        print(f'E0 of original CSF space: {E0_CSF}')

    nCSF = len(list_CSF)

    # ── Step 2: Build the list of CSF indices to process ─────────────────────
    # Axial-symmetry skips every second CSF that was already handled as a
    # partner — replicate that skip logic here.
    csf_indices = []
    skip_next = False
    for iCSF in range(nCSF):
        if skip_next:
            skip_next = False
            continue
        csf_indices.append(iCSF)
        if l_axial_sym and list_sym_sign and abs(list_sym_sign[iCSF]) == 1:
            skip_next = True  # Next CSF is this one's symmetry partner

    # ── Step 3: Parallel dispatch over CSF indices ────────────────────────────
    print(f'  Dispatching {len(csf_indices)} CSFs across {nparal} workers ...')

    if nparal > 1:
        with get_context('forkserver').Pool(
            processes=nparal,
            initializer=_worker_init,
            initargs=(
                list_CSF, list_SOMO_DMO, Hmat_CSF, E0_CSF, psi_GS_CSF,
                grouped_ia_pairs, Enuc, obt, tbt,
                l_include_ia_in_CAS, actmo_start, actmo_end,
                l_axial_sym, list_sym_sign,
                Ethrsh, list_mo_exclud, debug,
            ),
        ) as pool:
            raw_results = pool.map(_process_one_csf, csf_indices, chunksize=1)
    else:
        # Serial fallback (identical to original, useful for debugging)
        _worker_init(
            list_CSF, list_SOMO_DMO, Hmat_CSF, E0_CSF, psi_GS_CSF,
            grouped_ia_pairs, Enuc, obt, tbt,
            l_include_ia_in_CAS, actmo_start, actmo_end,
            l_axial_sym, list_sym_sign,
            Ethrsh, list_mo_exclud, debug,
        )
        raw_results = [_process_one_csf(i) for i in csf_indices]

    # ── Step 4: Reassemble results in original CSF order ─────────────────────
    # raw_results is a list of (iCSF, ex_space, ia_pair, genmat, sym_vec)
    # already in order (pool.map preserves input order), but sort for safety.
    raw_results.sort(key=lambda x: x[0])

    list_list_ex_space = []
    list_list_ia_pair  = []
    list_list_genmat   = []
    list_sym_CSF_vec   = []

    for _, ex_space, ia_pair, genmat, sym_vec in raw_results:
        list_list_ex_space.append(ex_space)
        list_list_ia_pair.append(ia_pair)
        list_list_genmat.append(genmat)
        list_sym_CSF_vec.append(sym_vec)

    # ── Sanity checks (same as original) ─────────────────────────────────────
    assert len(list_list_ex_space) == len(list_list_ia_pair)
    assert len(list_list_ia_pair)  == len(list_list_genmat)
    assert len(list_list_genmat)   == len(list_sym_CSF_vec)
    print(f'Number of sym-adapted CSF basis: {len(list_list_ex_space)}')

    return list_list_ex_space, list_list_ia_pair, list_list_genmat, list_sym_CSF_vec