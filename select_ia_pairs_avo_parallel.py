"""
select_ia_pairs_AVO_parallel.py
===============================
Drop-in replacement for `select_ia_pairs_AVO_1by1` from util_CSF_and_UCSF_2.

WHY THIS EXISTS
---------------
The original AVO (1-by-1 Adaptive Variational Optimization) routine has a
serial outer loop over every CSF:

    for iCSF, CSF in enumerate(list_CSF):     # <-- serial, nCSF = 1516 for sen=6
        while pool_iapair:                    # greedy selection
            for pair in pool_iapair:          # <-- BFGS optimize each candidate
                opt_E_UCSF_manual(...)         #     (scipy.optimize.minimize)

Each iCSF is fully independent: it reads only the shared, read-only data
(group_mp2_iapair, group_mp2_ampld, Enuc, obt, tbt) and produces its own
six per-CSF outputs.  The `nparal` argument in the original only reaches the
*inner* `prepare_UCSF_for_one_CSF` call at the very end of each CSF — a small
matrix build — so 1515/1516 of the work (the greedy BFGS loop) stays serial.

This mirrors the situation we already fixed for the PT/MP2 path in
`select_ia_pairs_parallel.py`.  The AVO per-CSF cost is *much* higher than the
PT one (a BFGS minimisation per candidate pair, repeated greedily), so the
fixed forkserver/spawn overhead is negligible even at low seniority — parallel
efficiency here should be better than the PT case, not worse.

THE FIX
-------
Parallelise over iCSF with a forkserver Pool.  Each worker:
  1. Receives all read-only data once via an initializer (tiny payload — no
     big Hmat to ship, unlike the PT path).
  2. Runs the full greedy AVO loop for one CSF.
  3. Returns its six per-CSF outputs tagged with iCSF.
Results are reassembled in CSF order, identical to the serial routine.

Inside each worker the inner `prepare_UCSF_for_one_CSF` is forced to nparal=1
(no nested Pools — that deadlocks on most OSes).

USAGE
-----
Identical signature to the original, so it swaps in without touching call sites:

    select_ia_pairs_AVO_1by1_parallel(
        list_CSF, group_mp2_iapair, group_mp2_ampld,
        Enuc, obt, tbt,
        Ethrsh=1.0e-3, nparal=1, debug=False,
        lazy_eval_of_pair_excitations=True)

In main.py, either alias on import:

    from select_ia_pairs_AVO_parallel import (
        select_ia_pairs_AVO_1by1_parallel as select_ia_pairs_AVO_1by1,
    )

or change the call inside `ucsfs_from_avo` to use the parallel name.  Nothing
else in `ucsfs_from_avo` needs to change: it consumes the same six return
lists, in the same CSF order.

NOTES
-----
* `nparal` now drives the OUTER CSF loop.  The inner per-CSF matrix build runs
  serially inside each worker.
* Worker thread caps (OMP/MKL/OpenBLAS) are set to 1 below.  Those env vars
  only fully take effect if exported *before* Python starts (in your launch
  script) — setting them in the initializer is a best-effort backstop, exactly
  as discussed for the PT path.  The budget equation still holds:
        n_jobs (joblib over configs)  x  nparal (this pool)  x  OMP  <=  192
* The empty-pool early return preserves the ORIGINAL behaviour byte-for-byte,
  including its quirk of returning `list_CSF` as the first element (see comment
  in the driver).  Flagging, not silently changing it.
"""

import sys
import copy
import numpy as np
from multiprocessing import get_context

# ── Module-level globals populated by the worker initializer ──────────────────
# Read-only after _worker_init; never written during processing.
_W = {}


def _worker_init(group_mp2_iapair, group_mp2_ampld,
                 Enuc, obt, tbt,
                 Ethrsh, lazy_eval_of_pair_excitations, debug):
    """Initialise per-worker read-only state (called once per worker process)."""
    import os
    # Cap nested math threads: the outer Pool is the parallelism layer here.
    # NB: authoritative control is the launch-script export (these run late).
    for _var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[_var] = "1"

    _W['group_mp2_iapair']               = group_mp2_iapair
    _W['group_mp2_ampld']                = group_mp2_ampld
    _W['Enuc']                           = Enuc
    _W['obt']                            = obt
    _W['tbt']                            = tbt
    _W['Ethrsh']                         = Ethrsh
    _W['lazy_eval_of_pair_excitations']  = lazy_eval_of_pair_excitations
    _W['debug']                          = debug

    # Import the AVO module inside the worker so we don't pickle functions.
    # Every helper the original calls (overlap_CSFs, Helm_between_CSFs, etc.)
    # resolves in this module's namespace, so we grab them all from here.
    import util_CSF_and_UCSF_2 as _u
    _W['_u'] = _u


def _process_one_csf_avo(iCSF_and_CSF):
    """
    Worker function: run the full greedy AVO optimisation for a single CSF.

    This is a faithful copy of the per-CSF body of `select_ia_pairs_AVO_1by1`
    (the loop body for one iCSF), with the inner prepare_UCSF nparal forced to 1.

    Returns
    -------
    tuple (iCSF, pair_ex_space, group_pairs, genmat, theta_UCSF,
           sym_CSF_vec, UCSF_opt)
    """
    iCSF, CSF = iCSF_and_CSF

    group_mp2_iapair              = _W['group_mp2_iapair']
    group_mp2_ampld               = _W['group_mp2_ampld']
    Enuc                          = _W['Enuc']
    obt                           = _W['obt']
    tbt                           = _W['tbt']
    Ethrsh                        = _W['Ethrsh']
    lazy_eval_of_pair_excitations = _W['lazy_eval_of_pair_excitations']
    debug                         = _W['debug']
    _u                            = _W['_u']

    Helm_between_CSFs          = _u.Helm_between_CSFs
    E_UCSF_manual              = _u.E_UCSF_manual
    overlap_CSFs               = _u.overlap_CSFs
    opt_E_UCSF_manual          = _u.opt_E_UCSF_manual
    prepare_UCSF_one_CSF_manual = _u.prepare_UCSF_one_CSF_manual
    prepare_UCSF_for_one_CSF   = _u.prepare_UCSF_for_one_CSF

    # ── Greedy 1-by-1 selection for this CSF ─────────────────────────────────
    pool_iapair = copy.deepcopy(group_mp2_iapair)   # mutated below; per-worker copy
    UCSF_old = copy.deepcopy(CSF)
    E_no_extra_excitations = Helm_between_CSFs(Enuc, obt, tbt, UCSF_old, UCSF_old)
    list_ia_for_one_UCSF = []

    while len(pool_iapair) != 0:
        list_of_pairs_with_improve = []
        list_of_improve = []
        list_one_ia_theta = []

        for ipair, pair in enumerate(pool_iapair):
            list_one_ampld = [group_mp2_ampld[group_mp2_iapair.index(pair)]]

            E_UCSF_mp2, UCSF_mp2 = E_UCSF_manual(
                UCSF_old, [pair], list_one_ampld, Enuc, obt, tbt)

            if lazy_eval_of_pair_excitations:
                if np.isclose(E_UCSF_mp2, E_no_extra_excitations):
                    continue
                Selm = overlap_CSFs(UCSF_old, UCSF_mp2)
                if np.isclose(Selm, 1.0):
                    continue

            UCSF_opt, vec_theta_opt, improve = opt_E_UCSF_manual(
                UCSF_old, [pair], list_one_ampld, Enuc, obt, tbt)
            # Redefine improve relative to UCSF_old (not the MP2 guess), as original.
            improve = Helm_between_CSFs(Enuc, obt, tbt, UCSF_opt, UCSF_opt) \
                - E_no_extra_excitations

            if lazy_eval_of_pair_excitations:
                if abs(improve) < Ethrsh:
                    continue

            list_of_pairs_with_improve.append(pair)
            list_of_improve.append(improve)
            list_one_ia_theta.append(vec_theta_opt[0])

        if len(list_of_pairs_with_improve) == 0:
            UCSF_new = UCSF_old
            break

        idx_best = np.argmin(list_of_improve)
        ia_pair_max = list_of_pairs_with_improve[idx_best]
        theta_best = list_one_ia_theta[idx_best]
        best_improve = list_of_improve[idx_best]

        UCSF_new = prepare_UCSF_one_CSF_manual(UCSF_old, [ia_pair_max], [theta_best])
        E_UCSF_new = Helm_between_CSFs(Enuc, obt, tbt, UCSF_new, UCSF_new)

        if not np.isclose((E_UCSF_new - E_no_extra_excitations), best_improve):
            # Preserve original fail-fast behaviour, but raise so the parent
            # Pool surfaces it instead of a worker calling sys.exit() silently.
            raise RuntimeError(
                f'[CSF {iCSF}] Energy inconsistency: '
                f'E_UCSF_new={E_UCSF_new}, '
                f'diff={E_UCSF_new - E_no_extra_excitations}, '
                f'expected improve={best_improve}')

        list_ia_for_one_UCSF.append([ia_pair_max, theta_best, best_improve])
        pool_iapair.remove(ia_pair_max)

        if debug:
            print(f'[CSF {iCSF}] Selected pair {ia_pair_max} '
                  f'improve {best_improve}; remaining {len(pool_iapair)}')

        UCSF_old = UCSF_new

    # ── Assemble per-CSF outputs ─────────────────────────────────────────────
    list_ia_pair_one_UCSF = []
    list_theta_one_UCSF = []
    list_group_pairs = []

    for item in list_ia_for_one_UCSF:
        list_ia_pair_one_UCSF.append(item[0][0])
        list_theta_one_UCSF.append(item[1])
        list_group_pairs.append([item[0][0]])

    UCSF_final = prepare_UCSF_one_CSF_manual(CSF, list_group_pairs, list_theta_one_UCSF)
    Selm = overlap_CSFs(UCSF_final, UCSF_new)
    assert np.isclose(Selm, 1.0)

    # Inner build forced to nparal=1 — no nested Pools inside a worker.
    UCSF_matrix, Uvec, list_pair_ex_space, Umat, list_genmat = \
        prepare_UCSF_for_one_CSF(CSF, list_group_pairs, list_theta_one_UCSF, 1, False)
    Selm = overlap_CSFs(UCSF_final, UCSF_matrix)

    sym_CSF_vec = np.zeros(len(list_pair_ex_space))
    sym_CSF_vec[0] = 1.0

    return (iCSF, list_pair_ex_space, list_group_pairs, list_genmat,
            list_theta_one_UCSF, sym_CSF_vec, UCSF_final)


# ── Public replacement function ───────────────────────────────────────────────

def select_ia_pairs_AVO_1by1_parallel(list_CSF,
                                       group_mp2_iapair,
                                       group_mp2_ampld,
                                       Enuc,
                                       obt,
                                       tbt,
                                       Ethrsh=1.0e-3,
                                       nparal=1,
                                       debug=False,
                                       lazy_eval_of_pair_excitations=True):
    """
    Parallelised drop-in for ``select_ia_pairs_AVO_1by1``.

    ``nparal`` now controls the number of worker processes for the OUTER CSF
    loop.  The inner per-CSF matrix build runs serially inside each worker.
    Return values, types, and CSF ordering match the original exactly.
    """
    if debug:
        print('\nIn select_ia_pairs_AVO_1by1_parallel')

    # ── Same guards as the original ──────────────────────────────────────────
    for group in group_mp2_iapair:
        assert len(group) == 1

    if len(group_mp2_iapair) == 0:
        # NOTE: this mirrors the ORIGINAL early return exactly, including its
        # quirk of returning `list_CSF` as the first element (the other five
        # are empty).  If that first element should be `[]` it is a pre-existing
        # bug in select_ia_pairs_AVO_1by1 — left unchanged here on purpose.
        print('No ia pairs from MP2. Returning original CSFs.')
        return list_CSF, [], [], [], [], []

    nCSF = len(list_CSF)
    indexed_csfs = list(enumerate(list_CSF))
    print(f'  Dispatching {nCSF} CSFs across {nparal} workers (AVO 1-by-1) ...')

    initargs = (group_mp2_iapair, group_mp2_ampld, Enuc, obt, tbt,
                Ethrsh, lazy_eval_of_pair_excitations, debug)

    if nparal > 1:
        with get_context('forkserver').Pool(
            processes=nparal,
            initializer=_worker_init,
            initargs=initargs,
        ) as pool:
            raw_results = pool.map(_process_one_csf_avo, indexed_csfs, chunksize=1)
    else:
        # Serial fallback (handy for debugging / exact-match verification).
        _worker_init(*initargs)
        raw_results = [_process_one_csf_avo(x) for x in indexed_csfs]

    # ── Reassemble in CSF order (pool.map preserves order; sort for safety) ──
    raw_results.sort(key=lambda r: r[0])

    list_list_pair_ex_space = []
    list_list_group_pairs   = []
    list_list_genmat        = []
    list_list_theta_UCSF    = []
    list_sym_CSF_vec        = []
    list_UCSF_opt           = []

    for (_, pair_ex_space, group_pairs, genmat,
         theta_UCSF, sym_vec, ucsf_opt) in raw_results:
        list_list_pair_ex_space.append(pair_ex_space)
        list_list_group_pairs.append(group_pairs)
        list_list_genmat.append(genmat)
        list_list_theta_UCSF.append(theta_UCSF)
        list_sym_CSF_vec.append(sym_vec)
        list_UCSF_opt.append(ucsf_opt)

    assert len(list_list_pair_ex_space) == nCSF

    return (list_list_pair_ex_space, list_list_group_pairs, list_list_genmat,
            list_list_theta_UCSF, list_sym_CSF_vec, list_UCSF_opt)