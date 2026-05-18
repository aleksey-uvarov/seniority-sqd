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
from multiprocessing import Pool

# ── Module-level globals used by worker processes ─────────────────────────────
# Populated by _worker_init; never written after that.
_W = {}


def _worker_init(list_CSF, list_SOMO_DMO, Hmat_CSF, E0_CSF,
                 grouped_ia_pairs, Enuc, obt, tbt,
                 l_include_ia_in_CAS, actmo_start, actmo_end,
                 l_axial_sym, list_sym_sign,
                 Ethrsh, list_mo_exclud, debug):
    """Initialise per-worker read-only state (called once per worker process)."""
    _W['list_CSF']            = list_CSF
    _W['list_SOMO_DMO']       = list_SOMO_DMO
    _W['Hmat_CSF']            = Hmat_CSF
    _W['E0_CSF']              = E0_CSF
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

    # Import utilcsf functions inside the worker so we don't have to pass
    # them as arguments (they're not picklable).
    # Adjust the import path if utilcsf lives elsewhere.
    import utilcsf as _u
    _W['prepare_UCSF_for_one_CSF']         = _u.prepare_UCSF_for_one_CSF
    _W['combine_two_list_ex_spaces']        = _u.combine_two_list_ex_spaces
    _W['construct_Hmat_CSFs']              = _u.construct_Hmat_CSFs
    _W['Helm_between_CSFs']               = _u.Helm_between_CSFs
    _W['get_ground_state']                = _u.get_ground_state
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
    get_ground_state             = _W['get_ground_state']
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

            E0_extra, _ = get_ground_state(Hmat_CSF_extra)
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

            E0_extra, _ = get_ground_state(Hmat_CSF_extra)
            improve = E0_extra - E0_CSF

            if improve > 1.0e-8:
                print(f'Strange! E0 larger with extra CSFs by {improve}. Bombing out!')
                sys.exit()

            if abs(improve) > Ethrsh or (l_include_ia_in_CAS and l_ia_in_AS):
                list_improve.append(improve)
                list_ia_one_CSF.append(ia_pair)

    # ── Sort selected pairs by energy improvement (ascending, as original) ────
    if list_ia_one_CSF:
        _, sorted_ia = zip(*sorted(zip(list_improve, list_ia_one_CSF)))
        sorted_list_ia_one_CSF = list(sorted_ia)
    else:
        sorted_list_ia_one_CSF = []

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

    Parameters are identical to the original.  ``nparal`` now controls both:
      * the parallel build of the large base Hmat_CSF (same as before), AND
      * the number of worker processes for the outer CSF loop (new).

    The two uses of nparal happen at different times so there is no nesting:
      1. Main process builds Hmat_CSF with nparal workers (Pool closed).
      2. Main process opens a new Pool(nparal) to dispatch CSF workers.
      3. Each CSF worker uses serial H builds internally (no sub-pools).
    """
    # Lazy import so this file can be imported without utilcsf on the path
    # (the workers import it themselves).
    import utilcsf as _u

    if debug:
        print('\nIn select_ia_pairs_for_CSF_E0_with_sym_CSF_parallel')

    # ── Step 0: Normalise grouped_ia_pairs once ───────────────────────────────
    # group_mp2_amplitudes with l_no_groupping=True may return numpy arrays
    # (e.g. array([3., 7.])) instead of plain Python int lists.  Convert once
    # here so workers never see numpy scalars when iterating over pairs.
    grouped_ia_pairs = [
        [[int(p[0]), int(p[1])] for p in group]
        for group in grouped_ia_pairs
    ]

    # ── Step 1: Build the base Hmat_CSF (parallel, as in original) ───────────
    if nparal > 1:
        Hmat_CSF = _u.construct_Hmat_CSFs_paral_triu(list_CSF, Enuc, obt, tbt, nparal)
    else:
        Hmat_CSF = _u.construct_Hmat_CSFs(list_CSF, Enuc, obt, tbt)

    E0_CSF, psi_GS_CSF = _u.get_ground_state(Hmat_CSF)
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
        with Pool(
            processes=nparal,
            initializer=_worker_init,
            initargs=(
                list_CSF, list_SOMO_DMO, Hmat_CSF, E0_CSF,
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
            list_CSF, list_SOMO_DMO, Hmat_CSF, E0_CSF,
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
