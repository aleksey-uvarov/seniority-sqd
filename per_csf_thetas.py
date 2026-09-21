"""
per_csf_thetas.py
=================

Per-CSF perturbative rotation angles, used by ``--pair_amplitude_source
en-csf`` in main.py.

Background
----------
The historical non-AVO path assigns ONE angle per (i,a) orbital pair, shared
by every CSF: main.py looks it up from the global pool table built by
``prepare_grouped_ia_pair_amplitudes``.  Per-CSF variation comes only from
*which* pairs are selected, never from *how far* each CSF is rotated.  On top
of that, the pool amplitude ``H_ia / dE`` is fed to ``expm()`` directly as an
angle, valid only in the small-amplitude limit -- hence
``_clip_near_degenerate_amplitude`` in utilcsf.py.

This module computes theta per (CSF, i, a) instead, from two Epstein-Nesbet
first-order coefficients relative to a high-seniority reference state
``psi_ref``::

    E_r   = <psi_ref|H|psi_ref>
    c1    = <psi_ref|H|Phi>      / (E_r - <Phi|H|Phi>)
    c2    = <psi_ref|H|Phi^(ia)> / (E_r - <Phi^(ia)|H|Phi^(ia)>)
    theta = arctan2(c2 * sign(c1), abs(c1))        in (-pi/2, pi/2)

``arctan2`` with the sign folded onto the numerator keeps theta in the
principal branch while preserving the correct *relative* sign of Phi and
Phi^(ia).  Plain ``arctan(c2/c1)`` conflates quadrants; bare
``atan2(c2, c1)`` can return cos(theta) < 0, flipping the reference CSF's
global sign.  Because arctan is bounded, no near-degeneracy clipping is
needed here.

Three routes ("tiers")
----------------------
H is a two-body operator, so <psi_ref|H|X> vanishes identically unless X is
within a double excitation of psi_ref.  With psi_ref at seniority Omega_max
that makes c1 = c2 = 0 *exactly* for every CSF more than rank 2 away, which
for a 10e/10o active space is the entire Omega <= 4 sector.  Each theta
therefore takes exactly one of three routes, recorded per row as ``tier``:

``direct``  both |c1| and |c2| above THETA_COEF_THRSH -- the formula above.
            The only tier where the new method actually applies.
``donor``   c1 = c2 = 0; reuse the |c1|-weighted mean theta of the connected
            (Omega_max-2 / Omega_max-4) CSFs admitting the same (i,a).
            Borrowed, not derived for this CSF.
``pool``    no donor for that (i,a) either; fall back to arctan(pool
            amplitude).  Normally zero -- a nonzero count means the donor
            seniorities are wrong for this active space.

On a full 0..10 Fe2S2 run the split is roughly 3:1 donor-to-direct, because
low-seniority CSFs have more doubly-occupied orbitals and hence more valid
pairs.  Any energy comparison against ``mp2`` must be read against that
split, or the PT2 formula and the donor heuristic are inseparable.  Hence
``theta_summary`` is emitted on stderr and persisted in the UCSF cache
manifest so every run reports it, not just the one that missed cache.

A three-state alternative (diagonalising H in span{psi_ref, Phi, Phi^(ia)})
is discussed in docs/three_state_theta_alternative.tex -- including why it
does *not* simply reduce to c2/c1, and why its eigenvector-selection rule
needs care.

Known limitation
----------------
U = prod_I exp(theta_I T_I), so with several pairs selected for one CSF the
reference weight is prod_I cos(theta_I), not cos(theta).  Each theta_I is
derived as though it were the only rotation, so many selected pairs
over-rotate.  This is already true of the pool path (not a regression), but
per-CSF angles can be larger.  ``prod_cos_theta`` is not exported as its own
column because it is recoverable from the selection CSV directly::

    df.groupby("csf_index").theta.apply(lambda t: np.cos(t).prod())
"""

import sys
from collections import Counter, defaultdict
from multiprocessing import get_context

import numpy as np

import utilcsf as _u


# Below this, a coefficient counts as zero and the pair falls through to the
# donor tier.  Slater-Condon returns *exact* 0.0 for disconnected states (see
# Helm_between_SDs' `len(discoin) > 4` short circuit), so this only guards
# genuine-but-negligible couplings whose ratio would otherwise blow up.
THETA_COEF_THRSH = 1e-12

TIER_DIRECT = "direct"
TIER_DONOR = "donor"
TIER_POOL = "pool"
TIERS = (TIER_DIRECT, TIER_DONOR, TIER_POOL)


# --------------------------------------------------------------------------
# Small structural helpers
# --------------------------------------------------------------------------

def max_attainable_seniority(nactorb, nelact):
    """Largest seniority realisable in this active space.

    Mirrors ``N_SOMO_max`` in utilcsf.generate_CASCI_space so 'auto' resolves
    to exactly the sector that function would accept.
    """
    return int(min(2 * nactorb - nelact, nelact))


def spatial_occupation(onvec):
    """Per-spatial-orbital occupation (0, 1 or 2) of one determinant."""
    onvec = np.asarray(onvec)
    return (onvec[0::2] + onvec[1::2]).astype(int)


def csf_spatial_occupation(CSF):
    """Per-spatial-orbital occupation of a CSF.

    Every determinant in a CSF shares one spatial-orbital occupation pattern
    (utilcsf.make_pair_ex_space_fast asserts exactly this), so the first
    determinant is representative.
    """
    return spatial_occupation(CSF[0][0])


def seniority_of_occupation(occ):
    """Number of singly-occupied spatial orbitals."""
    return int(np.count_nonzero(np.asarray(occ) == 1))


def rank_between(occ_a, occ_b):
    """Number of electrons that must move to turn occ_a into occ_b.

    Equals half the L1 distance between the two occupation vectors.  H is a
    two-body operator, so <A|H|B> is identically zero once this exceeds 2 --
    which lets us skip the matrix-element evaluation entirely.
    """
    return int(np.abs(np.asarray(occ_a) - np.asarray(occ_b)).sum() // 2)


MAX_SENIORITY_CHANGE = 4


def seniority_coupling_possible(ref_sen, sen, max_change=MAX_SENIORITY_CHANGE):
    """Can a two-body H connect a seniority-`ref_sen` state to a seniority-`sen` one?

    H is two-body, so it connects states differing by at most a double
    excitation.  Moving one electron changes the seniority of its source and
    destination orbital by +/-1 each, so a single excitation shifts seniority by
    at most 2 and a double by at most 4.  Beyond that the matrix element is
    exactly zero.

    This replaces an occupation-pattern rank screen.  That screen compared
    against `psi_ref[0][0]`'s occupation, which is only representative when the
    whole reference shares one pattern -- true iff `nactorb == nelact`, and
    false in general (10e/12o at Omega_max spans 66 patterns, 14e/10o spans
    210).  Seniority, unlike the occupation pattern, IS constant across
    `psi_ref`: it is built from a single `list_seniority=[sen]` sector.

    Strictly weaker than the rank screen -- it can let through a pair that rank
    would have excluded -- but a false positive only costs one matrix element
    that returns 0.0 anyway, whereas a false negative silently discards a real
    coupling.  On Fe2S2 10e/10o the two agree exactly.
    """
    return abs(int(ref_sen) - int(sen)) <= max_change


def pair_is_applicable(occ, i, a):
    """True when the paired excitation i -> a is defined for this occupation.

    Requires spatial orbital i doubly occupied and a empty, matching the
    filter utilcsf.make_pair_ex_space_fast applies when it builds the
    excitation space (it also rejects any pair touching a SOMO, which this
    condition already implies).
    """
    n = len(occ)
    if not (0 <= i < n and 0 <= a < n):
        return False
    return occ[i] == 2 and occ[a] == 0


def combine_duplicate_dets(CSF, tol=1e-14):
    """Merge repeated determinants inside a CSF triplet, summing coefficients.

    utilcsf.LC_CSFs concatenates without merging, so combining 42 seniority-10
    CSFs there yields ~5000 entries covering only ~252 distinct determinants.
    Helm_between_LCSDs is an unfiltered O(n_bra * n_ket) double loop, so
    leaving the duplicates in place would cost roughly 20x more per matrix
    element for an identical result.
    """
    onlist, idxlist, coefs = CSF
    merged = {}
    order = []
    for det, idx, coef in zip(onlist, idxlist, coefs):
        if idx in merged:
            merged[idx][1] += float(coef)
        else:
            merged[idx] = [det, float(coef)]
            order.append(idx)

    out_on, out_idx, out_coef = [], [], []
    for idx in order:
        det, coef = merged[idx]
        if abs(coef) <= tol:
            continue
        out_on.append(det)
        out_idx.append(idx)
        out_coef.append(coef)
    return [out_on, out_idx, np.array(out_coef)]


def theta_from_coefs(c1, c2):
    """theta = arctan2(c2 * sign(c1), |c1|), i.e. the principal branch.

    Keeps theta in (-pi/2, pi/2) so cos(theta) > 0 and the reference CSF
    never picks up a spurious global sign flip, while still reproducing the
    correct *relative* sign of Phi and Phi^(ia).

    Note this angle is blind to H12 = <Phi|H|Phi^(ia)>, the very coupling the
    rotation resums. Diagonalising the 3x3 in span{psi_ref, Phi, Phi^(ia)}
    would capture it -- but it does NOT reduce to c2/c1 in general, and it
    needs an explicit eigenvector-selection rule. See
    docs/three_state_theta_alternative.tex.
    """
    return float(np.arctan2(c2 * np.sign(c1), abs(c1)))


def csf_pair_excitation(CSF, i, a):
    """|Phi^(ia)> with the phase convention the generator matrix rotates onto.

    Deliberately routed through prepare_UCSF_for_one_CSF rather than moving
    occupations by hand: the sign of theta is only meaningful if c2 is
    computed against the *same* Phi^(ia) that exp(theta * T) produces, and
    that phase is fixed inside make_iapair_genmat_fast.  Returns None when
    the pair yields no excited CSF.
    """
    _, _, list_pair_ex_space, _, _ = _u.prepare_UCSF_for_one_CSF(
        CSF, [[[i, a]]], [0.0], False)
    if len(list_pair_ex_space) < 2:
        return None
    return list_pair_ex_space[1]


# --------------------------------------------------------------------------
# Reference state
# --------------------------------------------------------------------------

def build_seniority_reference_state(n_spatialmo, nelec, actmo_start, actmo_end,
                                    seniority, Enuc, obt, tbt, nparal=1,
                                    verbose=True):
    """psi_ref = lowest eigenvector of H in the full seniority-`seniority` CSF space.

    ``l_single_spin_coupling=False`` is load-bearing.  Ten singly-occupied
    orbitals couple to a singlet in 42 independent ways; all 42 share one
    orbital-occupation pattern and differ only in spin coupling.  Passing
    True would truncate to ``list_CSF_prototype[:1]`` -- the lexicographically
    first alpha assignment, i.e. the branching path that climbs to
    intermediate S = 5/2 and returns.  That is an arbitrary pick among 42, and
    the one furthest from the low-spin couplings expected to dominate a
    singlet ground state.  main.py rightly passes True for the *sampled* CSFs;
    psi_ref must not inherit it.

    Returns (psi_ref, info) where info carries ref_sen / ref_ncsf / ref_ndets
    / E_ref for the [THETA] summary line.
    """
    nactorb = actmo_end - actmo_start + 1
    nelact = nelec - actmo_start * 2
    sen = int(seniority)

    # l_pair_ex=True so psi_ref is the FULL seniority-`sen` sector this function
    # documents, not a subset.  l_pair_ex selects whether every doubly-occupied
    # orbital placement is enumerated or only the lowest-index one; at sen ==
    # Omega_max it is provably a no-op (Omega_max leaves no virtual orbitals, so
    # there is exactly one placement), which is why every shipped run is
    # unaffected.  It matters only for --theta_ref_seniority < Omega_max, where
    # False silently halved the reference space.
    # generate_CASCI_space mutates its list_seniority argument in place, so
    # hand it a throwaway list.
    list_CSF, _ = _u.generate_CASCI_space(
        n_spatialmo, nelec, nactorb, nelact, 0, [sen],
        l_pair_ex=True, l_single_spin_coupling=False, debug=False)

    if len(list_CSF) == 0:
        raise ValueError(
            f"No CSFs at seniority {sen} for nactorb={nactorb}, nelact={nelact}; "
            f"cannot build a reference state (max attainable is "
            f"{max_attainable_seniority(nactorb, nelact)})")

    Hmat = _u.construct_Hmat_CSFs_paral_triu(list_CSF, Enuc, obt, tbt, nparal=nparal)
    evals, evecs = np.linalg.eigh(Hmat)

    psi_ref = combine_duplicate_dets(_u.LC_CSFs(list_CSF, evecs[:, 0]))

    norm = _u.overlap_CSFs(psi_ref, psi_ref)
    if not np.isclose(norm, 1.0, atol=1e-8):
        raise ValueError(f"psi_ref is not normalised (<psi_ref|psi_ref> = {norm})")

    info = {
        "ref_sen": sen,
        "ref_ncsf": len(list_CSF),
        "ref_ndets": len(psi_ref[0]),
        "E_ref": float(evals[0]),
    }
    if verbose:
        print(f"psi_ref: seniority {sen}, {len(list_CSF)} spin couplings, "
              f"{len(psi_ref[0])} determinants, E_ref = {evals[0]:.10f}")
    return psi_ref, info


def build_hf_reference_state(n_spatialmo, nelec, actmo_start, actmo_end,
                             Enuc, obt, tbt, verbose=True):
    """psi_ref = the literal closed-shell HF/Aufbau determinant (seniority 0).

    Unlike build_seniority_reference_state, this does NOT diagonalise
    anything: it is the single lowest-orbital-energy-ordered determinant
    (core doubly occupied, then the lowest nelact/2 active orbitals doubly
    occupied, everything else empty) -- the same construction
    build_closed_shell_onvec (main.py) uses for pair_amplitude_source="en".
    Requires canonical-HF-ordered orbitals (lowest orbital energy first) for
    this to actually BE the HF determinant rather than an arbitrary
    seniority-0 occupation pattern.

    Cheap (no Hmat build/diagonalisation), and a genuinely different
    reference from the seniority-Omega_max ground state: donor coverage for
    it relies on connected_donor_seniorities' ref_sen+2/+4 branch, since
    ref_sen=0 leaves nothing below to donate from.
    """
    nactorb = actmo_end - actmo_start + 1
    nelact = nelec - actmo_start * 2
    if nelact % 2 != 0:
        raise ValueError(
            f"build_hf_reference_state requires a closed-shell active space "
            f"(even nelact), got nelact={nelact}")

    onvec = np.zeros(2 * n_spatialmo)
    onvec[0:nelec] = 1.0
    psi_ref = [[onvec], [0], np.array([1.0])]

    E_ref = float(_u.Helm_between_CSFs(Enuc, obt, tbt, psi_ref, psi_ref))

    info = {"ref_sen": 0, "ref_ncsf": 1, "ref_ndets": 1, "E_ref": E_ref}
    if verbose:
        print(f"psi_ref: literal HF/Aufbau determinant (seniority 0, 1 determinant, "
              f"no diagonalisation), E_ref = {E_ref:.10f}")
    return psi_ref, info


def connected_donor_seniorities(ref_sen):
    """Seniorities H can reach from a seniority-`ref_sen` reference.

    H is two-body, so only rank-1 and rank-2 excitations are coupled, i.e.
    seniority +/-2 and +/-4 relative to ref_sen -- symmetric in both
    directions (seniority_coupling_possible is `abs(ref_sen - sen) <= 4`,
    with no assumption about which side ref_sen sits on).

    For a psi_ref at the maximum attainable seniority (the historical case,
    e.g. Fe2S2 at Omega_max=10), ref_sen+2/+4 exceed every realisable
    seniority and build_donor_theta_table's `except SystemExit` skips them,
    so this is unchanged from the old ref_sen-2/-4-only behaviour there.
    For a low-seniority reference (e.g. the literal HF/Aufbau determinant at
    ref_sen=0, see build_hf_reference_state), the CSFs actually needing a
    donor sit ABOVE ref_sen, and ref_sen-2/-4 alone would be negative and
    contribute nothing -- silently starving every disconnected CSF down to
    the `pool` fallback. Including the upward pair fixes that.
    """
    return sorted({s for s in (ref_sen - 4, ref_sen - 2, ref_sen + 2, ref_sen + 4) if s >= 0})


# --------------------------------------------------------------------------
# Coefficient evaluation (shared by the donor build and the main loop)
# --------------------------------------------------------------------------

_W = {}


def _theta_worker_init(psi_ref, E_ref, ref_sen, Enuc, obt, tbt):
    """Hand each worker the big read-only state once (mirrors _hmat_worker_init)."""
    import os
    for _var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[_var] = "1"
    _W['psi_ref'] = psi_ref
    _W['E_ref'] = E_ref
    _W['ref_sen'] = int(ref_sen)
    _W['Enuc'] = Enuc
    _W['obt'] = obt
    _W['tbt'] = tbt


def _eval_one_csf(item):
    """Evaluate c1/c2 for one CSF against every requested (i,a).

    item = (tag, CSF, [(i, a), ...])
    Returns (tag, occ, E_csf, H_ref_csf, [per-pair dict, ...]) with the pair
    results in the same order they were requested, so callers can align them
    against list_list_genmat.
    """
    tag, CSF, pairs = item
    psi_ref = _W['psi_ref']
    E_ref = _W['E_ref']
    ref_sen = _W['ref_sen']
    Enuc, obt, tbt = _W['Enuc'], _W['obt'], _W['tbt']

    occ = csf_spatial_occupation(CSF)
    E_csf = _u.Helm_between_CSFs(Enuc, obt, tbt, CSF, CSF)

    # Seniority screening: a two-body H shifts seniority by at most 4, so
    # beyond that the coupling is exactly zero and the (expensive)
    # Helm_between_CSFs call is pure waste.  See seniority_coupling_possible
    # for why this is screened on seniority rather than occupation pattern.
    connected = seniority_coupling_possible(ref_sen, seniority_of_occupation(occ))
    H_ref_csf = (_u.Helm_between_CSFs(Enuc, obt, tbt, psi_ref, CSF)
                 if connected else 0.0)
    c1 = _safe_ratio(H_ref_csf, E_ref - E_csf)

    results = []
    for (i, a) in pairs:
        rec = {"i": i, "a": a, "c1": c1, "c2": 0.0, "E_csf": E_csf,
               "E_csf_ia": None, "H_ref_csf": H_ref_csf, "H_ref_csf_ia": 0.0,
               "applicable": False}

        if not pair_is_applicable(occ, i, a):
            results.append(rec)
            continue

        CSF_ia = csf_pair_excitation(CSF, i, a)
        if CSF_ia is None:
            results.append(rec)
            continue

        rec["applicable"] = True
        occ_ia = csf_spatial_occupation(CSF_ia)
        E_csf_ia = _u.Helm_between_CSFs(Enuc, obt, tbt, CSF_ia, CSF_ia)
        H_ref_csf_ia = (_u.Helm_between_CSFs(Enuc, obt, tbt, psi_ref, CSF_ia)
                        if seniority_coupling_possible(
                            ref_sen, seniority_of_occupation(occ_ia)) else 0.0)

        rec["E_csf_ia"] = E_csf_ia
        rec["H_ref_csf_ia"] = H_ref_csf_ia
        rec["c2"] = _safe_ratio(H_ref_csf_ia, E_ref - E_csf_ia)
        results.append(rec)

    return tag, occ, E_csf, H_ref_csf, results


def _safe_ratio(num, den):
    """num/den, returning 0.0 for a vanishing numerator or denominator.

    A zero numerator is the physically meaningful case here (disconnected by
    Slater-Condon).  A vanishing denominator means psi_ref is degenerate with
    the state it is perturbing, where a first-order coefficient is undefined;
    returning 0.0 routes that pair to the donor tier rather than emitting a
    divergent angle.
    """
    if abs(num) <= THETA_COEF_THRSH or abs(den) <= THETA_COEF_THRSH:
        return 0.0
    return float(num) / float(den)


def _map_csfs(items, nparal):
    """Run _eval_one_csf over `items`, in coarse chunks across `nparal` workers."""
    if not items:
        return []
    if nparal <= 1:
        return [_eval_one_csf(it) for it in items]

    from joblib import Parallel, delayed

    chunk_size = (len(items) + nparal - 1) // nparal
    chunks = [items[c:c + chunk_size] for c in range(0, len(items), chunk_size)]
    chunk_results = Parallel(
        n_jobs=nparal, backend='loky',
        initializer=_theta_worker_init,
        initargs=(_W['psi_ref'], _W['E_ref'], _W['ref_sen'],
                  _W['Enuc'], _W['obt'], _W['tbt']),
    )(delayed(_chunk_eval)(chunk) for chunk in chunks)
    return [r for chunk in chunk_results for r in chunk]


def _chunk_eval(chunk):
    return [_eval_one_csf(it) for it in chunk]


# --------------------------------------------------------------------------
# Donor table
# --------------------------------------------------------------------------

def build_donor_theta_table(n_spatialmo, nelec, actmo_start, actmo_end,
                            donor_seniorities, pool_pairs, nparal=1,
                            verbose=True):
    """(i,a) -> [(theta, |c1|), ...] harvested from the connected seniorities.

    Generated independently of --seniorities/--max_seniority, so `en-csf`
    still works for a run that only samples Omega <= 4 and therefore contains
    no directly-connected CSFs of its own.  ``l_single_spin_coupling=True``
    here (unlike psi_ref): one canonical CSF per occupation pattern is enough
    to characterise a pair, and the full spin-coupling set would multiply the
    donor build cost for no extra information about (i,a).

    l_pair_ex=True here (unlike the sampling call site in main.py): the
    sampled CSFs use one canonical doubly-occupied placement per SOMO
    combination because the pair-excitation unitaries exp(theta T_ia) span
    alternative placements at circuit time.  The donor table, however, is
    purely classical -- exhaustively enumerating all DMO placements ensures
    every applicable (i,a) pair can find a donor with nonzero c1, avoiding
    fallback to the uninformed theta=0 pool tier.

    Paper note: "One canonical doubly-occupied placement is retained per
    singly-occupied orbital combination, since the pair-excitation unitaries
    span alternative placements; the perturbative angles are computed over
    the complete occupation-pattern space of the donor seniority sectors."
    """
    nactorb = actmo_end - actmo_start + 1
    nelact = nelec - actmo_start * 2
    table = defaultdict(list)

    for sen in donor_seniorities:
        try:
            list_CSF, _ = _u.generate_CASCI_space(
                n_spatialmo, nelec, nactorb, nelact, 0, [int(sen)],
                l_pair_ex=True, l_single_spin_coupling=True, debug=False)
        except SystemExit:
            # generate_CASCI_space sys.exit()s on an unrealisable seniority.
            # A donor sector that does not exist is not fatal -- the tier
            # waterfall simply falls through to `pool` for those pairs.
            if verbose:
                print(f"  donor seniority {sen} unrealisable in this active space; skipping")
            continue

        items = []
        for k, CSF in enumerate(list_CSF):
            occ = csf_spatial_occupation(CSF)
            applicable = [(i, a) for (i, a) in pool_pairs
                          if pair_is_applicable(occ, i, a)]
            if applicable:
                items.append(((sen, k), CSF, applicable))

        n_direct = 0
        for _tag, _occ, _E, _H, recs in _map_csfs(items, nparal):
            for rec in recs:
                if not rec["applicable"]:
                    continue
                if abs(rec["c1"]) <= THETA_COEF_THRSH or abs(rec["c2"]) <= THETA_COEF_THRSH:
                    continue
                table[(rec["i"], rec["a"])].append(
                    (theta_from_coefs(rec["c1"], rec["c2"]), abs(rec["c1"])))
                n_direct += 1

        if verbose:
            print(f"  donor seniority {sen}: {len(list_CSF)} CSFs -> "
                  f"{n_direct} directly-coupled (CSF,i,a) donors")

    return dict(table)


def donor_theta(donor_table, i, a):
    """|c1|-weighted mean of the donor thetas for (i,a), or None if none exist.

    Weighting by |c1| keeps a donor that barely appears in psi_ref from
    dominating the average.  A plain arithmetic mean is fine here (no circular
    averaging needed) because every theta already lies in (-pi/2, pi/2).
    """
    donors = donor_table.get((i, a))
    if not donors:
        return None
    thetas = np.array([t for t, _ in donors], dtype=float)
    weights = np.array([w for _, w in donors], dtype=float)
    total = weights.sum()
    if total <= 0.0:
        return float(thetas.mean())
    return float((thetas * weights).sum() / total)


# --------------------------------------------------------------------------
# Main entry point
# --------------------------------------------------------------------------

def compute_per_csf_thetas(list_CSF, list_list_ia, psi_ref, ref_info,
                           Enuc, obt, tbt, n_spatialmo, nelec,
                           actmo_start, actmo_end, pool_lookup,
                           nparal=1, want_rows=False, verbose=True,
                           supplement_en_by_mp2=False):
    """Per-(CSF, i, a) rotation angles, shaped for utilcsf.make_Uvec_full.

    Parameters
    ----------
    list_list_ia : the per-CSF selected pair *groups* from
        select_ia_pairs_for_CSF_E0_with_sym_CSF.  With l_no_groupping=True
        (what main.py uses) every group is a singleton [[i, a]].
    pool_lookup : {(i, a): amplitude} for the `pool` fallback tier.
    supplement_en_by_mp2 : bool, default False
        What to do for a (CSF, i, a) with no direct EN coefficients and no
        donor either -- i.e. psi_ref carries LITERALLY NO information about
        this pair, from this CSF or any nearby one. Default (False) is
        theta=0.0: don't rotate at all when there is nothing to justify a
        rotation. True restores the old behavior, arctan(pool_lookup(i,a)) --
        substituting a plain-MP2 (orbital-energy-denominator) angle for a
        quantity that was supposed to come from EN perturbation theory
        relative to psi_ref. That substitution has no derivation connecting
        it to psi_ref: MP2 and this EN-per-CSF scheme are different
        perturbation theories with different H0/reference choices, and
        pasting one's answer over the other's "no information" verdict
        overstates how much psi_ref-informed signal a `pool`-heavy run
        (see the `pool` count in the [THETA] summary) actually contains. Kept
        only for reproducing pre-existing runs/comparisons that relied on it.

    Returns
    -------
    (list_list_theta, theta_summary, theta_rows)
        `list_list_theta[iCSF][k]` aligns with `list_list_ia[iCSF][k]` and
        hence with list_list_genmat.  `theta_summary` is always built (the
        tier is decided anyway, so counting is free) and is what gets printed
        to stderr and persisted in the UCSF cache manifest.  `theta_rows` is
        None unless `want_rows`, since the full 12-column table is only needed
        for --export_pair_amplitudes.
    """
    if len(list_list_ia) != len(list_CSF):
        raise ValueError(
            f"list_list_ia has {len(list_list_ia)} entries but list_CSF has "
            f"{len(list_CSF)}; expected one selected-pair group list per CSF")

    E_ref = float(ref_info["E_ref"])
    # psi_ref spans one seniority sector, so its seniority is well defined even
    # though its occupation pattern is not (see seniority_coupling_possible).
    ref_sen = int(ref_info["ref_sen"])

    # Populate the parent's own _W so a serial run (nparal <= 1) sees the same
    # state the workers would, and so _map_csfs can forward it as initargs.
    _theta_worker_init(psi_ref, E_ref, ref_sen, Enuc, obt, tbt)

    pool_pairs = sorted(pool_lookup.keys())
    donor_sens = connected_donor_seniorities(int(ref_info["ref_sen"]))
    if verbose:
        print(f"Building donor theta table from seniorities {donor_sens} ...")
    donor_table = build_donor_theta_table(
        n_spatialmo, nelec, actmo_start, actmo_end, donor_sens,
        pool_pairs, nparal=nparal, verbose=verbose)

    # Flatten the per-CSF requests, preserving order within each CSF.
    items = []
    for icsf, pair_groups in enumerate(list_list_ia):
        pairs = []
        for group in pair_groups:
            if len(group) != 1:
                raise ValueError(
                    f"CSF {icsf} has a pair group of size {len(group)}; en-csf "
                    "assumes l_no_groupping=True (singleton groups). Grouped "
                    "pairs would need an aggregation rule for theta.")
            i, a = group[0]
            pairs.append((int(i), int(a)))
        items.append((icsf, list_CSF[icsf], pairs))

    if verbose:
        n_pairs = sum(len(it[2]) for it in items)
        print(f"Computing per-CSF thetas for {len(items)} CSFs / {n_pairs} pairs ...")

    evaluated = _map_csfs(items, nparal)

    list_list_theta = [None] * len(list_CSF)
    theta_rows = [] if want_rows else None
    counts = Counter()

    for icsf, occ, E_csf, H_ref_csf, recs in evaluated:
        sen = seniority_of_occupation(occ)
        thetas = []
        for rec in recs:
            i, a = rec["i"], rec["a"]
            c1, c2 = rec["c1"], rec["c2"]

            if abs(c1) > THETA_COEF_THRSH and abs(c2) > THETA_COEF_THRSH:
                theta = theta_from_coefs(c1, c2)
                tier = TIER_DIRECT
            else:
                borrowed = donor_theta(donor_table, i, a)
                if borrowed is not None:
                    theta = borrowed
                    tier = TIER_DONOR
                elif supplement_en_by_mp2:
                    # arctan of the pool amplitude, not the raw amplitude:
                    # the pool value is a first-order coefficient, and using
                    # it directly as an angle would be the bug this whole
                    # path exists to remove. Opt-in only (see
                    # supplement_en_by_mp2's docstring above) -- psi_ref has
                    # no opinion here, so this substitutes a DIFFERENT
                    # perturbation theory's (MP2's) opinion instead.
                    theta = float(np.arctan(pool_lookup.get((i, a), 0.0)))
                    tier = TIER_POOL
                else:
                    # Default: no direct signal, no donor -- psi_ref has
                    # nothing to say about this pair, so don't rotate.
                    theta = 0.0
                    tier = TIER_POOL

            counts[tier] += 1
            thetas.append(theta)
            if want_rows:
                theta_rows.append((
                    icsf, sen, i, a, theta, c1, c2, tier,
                    E_csf, rec["E_csf_ia"], H_ref_csf, rec["H_ref_csf_ia"]))

        list_list_theta[icsf] = thetas

    if any(t is None for t in list_list_theta):
        missing = [k for k, t in enumerate(list_list_theta) if t is None]
        raise RuntimeError(f"No thetas produced for CSF indices {missing[:10]}")

    theta_summary = {
        TIER_DIRECT: counts[TIER_DIRECT],
        TIER_DONOR: counts[TIER_DONOR],
        TIER_POOL: counts[TIER_POOL],
        "ref_sen": int(ref_info["ref_sen"]),
        "ref_ndets": int(ref_info["ref_ndets"]),
        "E_ref": E_ref,
    }
    return list_list_theta, theta_summary, theta_rows


# --------------------------------------------------------------------------
# [THETA] summary line -- written to stderr, parsed by the sweep driver
# --------------------------------------------------------------------------

def format_theta_summary(summary, source="computed"):
    """Render the one-line [THETA] record.

    Goes to stderr, never stdout: the sweep driver parses stdout's last line
    as the energy.
    """
    return (f"[THETA] direct={summary[TIER_DIRECT]} donor={summary[TIER_DONOR]} "
            f"pool={summary[TIER_POOL]} ref_sen={summary['ref_sen']} "
            f"ref_ndets={summary['ref_ndets']} E_ref={summary['E_ref']:.10f} "
            f"source={source}")


def print_theta_summary(summary, source="computed", stream=None):
    print(format_theta_summary(summary, source),
          file=stream if stream is not None else sys.stderr)
