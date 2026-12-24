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
    theta = arctan(c2 / c1)                        in (-pi/2, pi/2)

theta is the direction of the line through (c1, c2), not of the point:
(c1, c2) and (-c1, -c2) are the same state, so only the ratio -- the relative
weight and relative sign of Phi and Phi^(ia) -- is physical, and bare
``arctan2(c2, c1)`` would be wrong (see theta_from_coefs).  Because arctan is
bounded, a vanishing denominator cannot blow the angle up (no near-degeneracy
clipping in that sense).

Every angle compute_per_csf_thetas returns, whatever its tier, is capped at
pi/4 (clip_to_quarter_pi; owner, 2026-10-20, bug ledger O-31), or at
``angle_cap`` when given (main.py --en_csf_angle_cap_magnitude, 2026-11-11:
at exactly pi/4, cos = sin makes routes of a UCSF's gate expansion cancel,
bug ledger O-36).  The cap is
an empirical regularizer, not a validity condition of the theory: projected
onto span{Phi, Phi^(ia)}, the first-order wavefunction psi_ref + c1 Phi +
c2 Phi^(ia) gives exactly tan(theta) = c2/c1, so theta > pi/4 is the
first-order prediction whenever |c2| > |c1|, even with both far below 1
(H6 with psi_0 angles: c1 = 5e-4, c2 = 1.2e-2).  It was chosen on the
energies, one replicate: capping every angle lowered the spin-targeted
N2 14o error at 1.10 / 1.50 A and left 2.50 A unchanged after the rotation
(docs/solved/2026-10-18_psi0_referenced_angles.md § 7.3, § 7.5); the
uncapped closed-shell angles had 122 above pi/4 at 2.50 A, up to 1.56 rad.  It caps
each pair's angle, not the weight left on Phi, which with several pairs is
prod cos(theta_I) (see "Known limitation").  The cap is applied to the angle
that is used, after the donor mean: the table holds the uncapped direct
angles of the connected CSFs (the entries seeded from psi_ref's own rows are
formed capped, see _seed_donor_table_with_psi_ref).  Before 2026-10-20 only
psi_ref's own row and those seeded entries were capped
(en_csf_angle_options.LEGACY_EN_CSF_ANGLE_CAP).

Four routes ("tiers")
---------------------
H is a two-body operator, so <psi_ref|H|X> vanishes identically unless X is
within a double excitation of psi_ref.  With psi_ref at seniority Omega_max
that makes c1 = c2 = 0 *exactly* for every CSF more than rank 2 away, which
for a 10e/10o active space is the entire Omega <= 4 sector.  Each theta
therefore takes exactly one of four routes, recorded per row as ``tier``:

``direct``     both |c1| and |c2| above THETA_COEF_THRSH -- the formula
               above.  The only tier where the new method actually applies.
               For the sampled CSF that IS psi_ref, c1 is the self-reference
               singularity, so theta = c2 instead (unbounded, unlike arctan),
               then the pi/4 cap every angle gets.
``donor``      c1 or c2 = 0; reuse the |c1|-weighted mean theta of the
               connected (ref_sen +/-2 / +/-4; with psi_0, around every
               seniority it holds, or the round's candidates) CSFs admitting the same (i,a),
               PLUS psi_ref's own directly-resolved theta for that pair when
               it has one (see _seed_donor_table_with_psi_ref -- psi_ref's
               own c1 is always the self-reference singularity, so it needs
               a separate, post-hoc path into the donor pool rather than
               going through the ordinary c1-based harvesting).  Borrowed,
               not derived for this CSF.
``pool``       no donor for that (i,a) either, but ``supplement_en_by_mp2``
               is opted in -- fall back to arctan(pool amplitude), i.e. a
               DIFFERENT perturbation theory's (MP2's) answer substituted in.
               Off by default; see supplement_en_by_mp2's own docstring for
               why.
``discarded``  no donor either, and no supplement -- psi_ref has nothing to
               say about this (CSF, i, a) from any angle, so theta=0.0: no
               rotation applied, not a value borrowed from somewhere else.
               This is the *default* outcome of "no donor", and is normally
               the bulk of a low-seniority reference's tier split -- see
               c1_reason/c2_reason in the exported CSV for exactly which
               Slater-Condon or degeneracy condition caused it, per row.

On a full 0..10 Fe2S2 run the split is roughly 3:1 donor-to-direct, because
low-seniority CSFs have more doubly-occupied orbitals and hence more valid
pairs.  Any energy comparison against ``mp2`` must be read against that
split, or the PT2 formula and the donor heuristic are inseparable.  Hence
``theta_summary`` is emitted on stderr and persisted in the UCSF cache
manifest so every run reports it, not just the one that missed cache.

A three-state alternative (diagonalising H in span{psi_ref, Phi, Phi^(ia)})
is discussed in docs/three_state_theta_alternative.tex (git show 437cf4b8d:<path>) -- including why it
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

    df.groupby("occ_csf").theta.apply(lambda t: np.cos(t).prod())

(grouping on the readable occupation string rather than a run-local row
index -- see occ_string -- since nothing outside this one run's memory could
ever resolve a bare integer index back to a CSF anyway).

generate_CASCI_space flag policy
--------------------------------
Three call sites build CSF lists for this pipeline, and they have to agree
on what "the space" is -- otherwise the perturbation theory silently relates
states drawn from different bases:

    call site                            l_pair_ex  l_single_spin_coupling
    main.py CSFs() -- the sampled CSFs   False      True
    build_seniority_reference_state      False      True, except at Omega_max
    build_donor_theta_table              False      True

``l_pair_ex=False`` at all three: one canonical doubly-occupied placement
per SOMO combination.  The sampled CSFs require it because the
pair-excitation unitaries exp(theta T_ia) span the alternative placements at
circuit time, so enumerating them classically would double-count.  psi_ref
requires it to stay inside the sampled space -- see
build_seniority_reference_state.  The donor table does not strictly require
it (it is classical scaffolding, never itself rotated) but matches anyway;
build_donor_theta_table documents the donor coverage that costs.

``l_single_spin_coupling=True`` at all three except psi_ref at Omega_max,
which keeps the full genealogical set so that the diagonalization there has
more than one state to act on.  That exception is safe precisely because no
active pair excitation can touch an all-SOMO psi_ref, so it never needs to
be comparable to a sampled CSF in the pair-excitation sense.

Changing any one of these in isolation is the bug class this section exists
to prevent.  psi_ref previously ran at l_pair_ex=True /
l_single_spin_coupling=False and could therefore be a CSF the sampled set
did not contain at all, which left compute_per_csf_thetas' is_ref_csf check
permanently false for it.
"""

import sys
import warnings
from collections import Counter, defaultdict
from multiprocessing import get_context

import numpy as np

import utilcsf as _u


# Below this, a coefficient counts as zero and the pair falls through to the
# donor tier.  Slater-Condon returns *exact* 0.0 for disconnected states (see
# Helm_between_SDs' `len(discoin) > 4` short circuit), so this only guards
# genuine-but-negligible couplings whose ratio would otherwise blow up.
#
# It is a ZERO TEST, applied to numerators and denominators (Ha) and to the
# dimensionless coefficients alike -- not the near-degeneracy guard of the MP2
# pipeline.  utilcsf._clip_near_degenerate_amplitude clips an amplitude used
# DIRECTLY as an angle when |denominator| < 1e-5 Ha (near_degenerate_thrsh),
# and otherwise leaves it uncapped.  Here every angle that is a ratio of two
# coefficients goes through arctan and is therefore bounded without any such
# guard; the only angles that are NOT (psi_ref's own row, and the donor
# entries seeded from it) are raw ratios, unbounded, and capped by
# clip_to_quarter_pi (the own row with every returned angle, the seeded entries
# as they are formed).  See the module docstring for the cap on every angle.
THETA_COEF_THRSH = 1e-12

# Magnitude cap of every en-csf angle (same value as the MP2 near-degeneracy
# clip and the `uniform` pair source's constant angle).
THETA_CAP = 0.25 * np.pi

TIER_DIRECT = "direct"
TIER_DONOR = "donor"
TIER_POOL = "pool"
TIER_DISCARDED = "discarded"
TIERS = (TIER_DIRECT, TIER_DONOR, TIER_POOL, TIER_DISCARDED)
# [THETA] markers of the seed's angles under sector admission (bug ledger O-55)
REFERENCE_NOT_BUILT_NO_SEED_PAIR = "not_built_no_seed_pair"
SEED_STATES_AS_DONORS = "seed_states"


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


def occ_string(occ):
    """Readable per-spatial-orbital occupation label, e.g. '2222200000'.

    One digit per spatial orbital -- 2 doubly occupied, 1 singly occupied
    (SOMO), 0 empty -- so a row in the exported CSV shows directly why
    pair_is_applicable(occ, i, a) did or didn't hold, without the reader
    having to reconstruct occ by hand from seniority + i + a.
    """
    return "".join(str(int(o)) for o in occ)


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
    """theta = arctan(c2 / c1): the angle of the line through (c1, c2).

    One pair rotation gives cos(theta) Phi + sin(theta) Phi^(ia); theta points
    that vector along (c1, c2), the first-order wavefunction's component in
    span{Phi, Phi^(ia)}.  A state is fixed only up to norm and global sign, so
    (c1, c2) and (-c1, -c2) are the same state and only c2/c1 is physical: the
    relative weight and the relative sign (interference) of Phi and Phi^(ia).
    The sign of c1 alone follows the sign conventions of Phi and psi_ref.

    Of the two rotations that reach that line, theta and theta + pi, arctan's
    branch (-pi/2, pi/2) is the smaller one: continuous with theta = 0 (no
    rotation), and cos(theta) > 0, so Phi keeps its sign.  With several pairs
    in the product the theta + pi branch is not even the same state.  Bare
    arctan2(c2, c1) is the angle of the point instead: theta + pi whenever
    c1 < 0, with the sign of c2 and a magnitude near pi, so the pi/4 cap would
    pin it at pi/4 with the wrong sign.  The form used until 2026-10-21,
    arctan2(c2 * sign(c1), |c1|), is this arctan (equal to within one ulp).

    Callers pass only |c1|, |c2| > THETA_COEF_THRSH (c1 = 0 divides by zero).

    Note this angle is blind to H12 = <Phi|H|Phi^(ia)>, the very coupling the
    rotation resums. Diagonalising the 3x3 in span{psi_ref, Phi, Phi^(ia)}
    would capture it -- but it does NOT reduce to c2/c1 in general, and it
    needs an explicit eigenvector-selection rule. See
    docs/three_state_theta_alternative.tex (git show 437cf4b8d:<path>).
    """
    return float(np.arctan(c2 / c1))


def clip_angle(theta, cap):
    """sign(theta) * min(|theta|, cap)."""
    return float(np.sign(theta)) * min(abs(theta), cap)


def clip_to_quarter_pi(c2):
    """sign(c2) * min(|c2|, pi/4): a raw first-order ratio used as an angle, hard-capped.

    Forms the angles that are NOT passed through arctan -- psi_ref's own row in
    compute_per_csf_thetas and the donor entries seeded from it -- and caps
    every angle compute_per_csf_thetas returns (the module docstring).  Same form and
    same cap as utilcsf._clip_near_degenerate_amplitude, but UNCONDITIONAL: that
    function only clips when |denominator| < 1e-5 Ha and otherwise returns the
    raw ratio, which would not have caught the failure this exists for.  On N2
    2.50 A (HF psi_ref) the four pi->pi* pairs of the HF CSF have a denominator
    of +0.089 Ha but a coupling of 0.122 Ha, so c2 = 1.37 rad; used raw, five such
    angles leave an amplitude of ~9e-4 on the reference determinant, which
    carries ~12% of the FCI weight.
    compute_per_csf_thetas clips with clip_angle at its ``angle_cap`` (THETA_CAP by default).
    """
    return clip_angle(c2, THETA_CAP)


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
    """psi_ref at seniority `seniority`: single CSF below Omega_max, else diagonalized.

    Below Omega_max, several occupation patterns share that seniority, and a
    diagonalized (multi-CSF) psi_ref would then share support with the
    sampled CSFs of that sector -- pair excitations preserve seniority
    exactly, so a sampled CSF's excited partner generically lands back inside
    psi_ref's span, breaking the "X is external to psi_ref" assumption RSPT's
    c1/c2 need. A single CSF (the lowest-diagonal-energy one) only overlaps
    with a sampled CSF identical to it, restoring that assumption
    (supersedes build_hf_reference_state, which did this but only for
    seniority 0).

    At Omega_max, WHEN nelact <= nactorb (so Ndmo = 0 there), no ACTIVE
    orbital is doubly occupied -- every active electron is a SOMO -- so no
    active orbital satisfies pair_is_applicable's occ[i]==2, and no
    active-space pair excitation ever touches psi_ref: the above bug cannot
    occur. (There is one such occupation pattern only for nelact == nactorb;
    for nelact < nactorb there are C(nactorb, nelact), e.g. 1,001 for 10e in
    14o.) For nelact > nactorb no active orbital is empty instead, and the
    conclusion is the same. Under sector admission main.py's
    seed_selection_and_reference therefore builds no reference for such a
    seed (bug ledger O-55); the fixed sectors still call this function.
    The is_ref_csf overlap check is likewise harmless there even though psi_ref
    is multi-CSF: CSFs are mutually orthonormal at individual-CSF
    granularity (disjoint determinants across seniorities AND across
    occupation patterns within a seniority; orthonormal genealogical spin
    functions within one pattern), so the only sampled CSFs psi_ref overlaps
    are the ones sharing its occupation pattern -- i.e. at Omega_max -- and
    no active (i,a) is applicable to those either, leaving c2 == 0 and the
    raw-c2 branch a no-op.  Diagonalizing across the spin couplings then
    gives the correlated singlet ground state (e.g. Fe2S2's Omega_max=10
    reference), at a cost: a dense H over every CSF of every Omega_max
    pattern. One pattern (nelact == nactorb, Fe2S2 10o) is 42 CSFs; N2
    (10e,14o) is 1,001 x 42 = 42,042 (14 GB) and (22e,16o) 8,008 x 42 =
    336,336 (905 GB). Under sector admission --seed_reference_determinant
    avoids it; otherwise main.py warns before building it (bug ledger O-57).

    That last argument needs one more condition than "Omega_max", because
    occ spans ALL spatial orbitals, not just the active ones: a frozen-core
    orbital (i < actmo_start) always has occ==2 and an out-of-active virtual
    (a > actmo_end) always has occ==0, so a core->virtual pair IS applicable
    to an Omega_max psi_ref -- and prepare_mp2_amplitudes_actmo deliberately
    puts core->virtual pairs in the pool (see its docstring), with
    remove_mp2_amplitudes applying only an amplitude threshold, never an
    active-space restriction.  It is safe here only because every shipped
    run feeds an FCIDUMP that IS the active space (N2/Fe2S2 10o10e:
    NORB=10, actmo_start=0, actmo_end=9), leaving no core and no external
    virtual for such a pair to use.  Killing either end suffices --
    actmo_start == 0 or actmo_end == n_spatialmo - 1.  A run with a genuine
    frozen core AND external virtuals would break the no-op claim and needs
    rechecking here.

    (For nelact > nactorb, Omega_max = 2*nactorb - nelact leaves
    nelact - nactorb doubly-occupied orbitals and more than one occupation
    pattern, so neither of those two guarantees holds -- no such active
    space is currently run through here, but the Omega_max branch would
    need the same single-CSF treatment as the sectors below it.)

    Flag choice follows directly from the above: below Omega_max psi_ref is
    searched in the SAME space main.py samples from (l_pair_ex=False,
    l_single_spin_coupling=True -- see its CSFs() call site), so that the
    winner is always itself a sampled CSF; at Omega_max the full
    spin-coupling set is kept, which is what makes the diagonalization
    meaningful.  l_pair_ex=False throughout: it is the consistency
    requirement below Omega_max and a provable no-op at Omega_max whenever
    Ndmo == 0.

    Returns (psi_ref, info) where info carries ref_sen / ref_ncsf / ref_ndets
    / E_ref for the [THETA] summary line.
    """
    nactorb = actmo_end - actmo_start + 1
    nelact = nelec - actmo_start * 2
    sen = int(seniority)
    omega_max = max_attainable_seniority(nactorb, nelact)

    # One canonical spin coupling below Omega_max (match the sampled space),
    # the full set at Omega_max (feeds the diagonalization).  See docstring.
    single_coupling = sen != omega_max

    # generate_CASCI_space mutates its list_seniority argument in place, so
    # hand it a throwaway list.
    list_CSF, _ = _u.generate_CASCI_space(
                                    n_spatialmo,
                                    nelec, nactorb, nelact, 0, [sen],
                                    l_pair_ex=False,
                                    l_single_spin_coupling=single_coupling,
                                    debug=False)

    if len(list_CSF) == 0:
        raise ValueError(
            f"No CSFs at seniority {sen} for nactorb={nactorb}, nelact={nelact}; "
            f"cannot build a reference state (max attainable is {omega_max})")

    if sen == omega_max:
        Hmat = _u.construct_Hmat_CSFs_paral_triu(list_CSF, Enuc, obt, tbt, nparal=nparal)
        evals, evecs = np.linalg.eigh(Hmat)
        psi_ref = combine_duplicate_dets(_u.LC_CSFs(list_CSF, evecs[:, 0]))
        E_ref = float(evals[0])
        n_candidates = len(list_CSF)
    else:
        E_csfs = [_u.Helm_between_CSFs(Enuc, obt, tbt, CSF, CSF) for CSF in list_CSF]
        k_min = int(np.argmin(E_csfs))
        E_ref = float(E_csfs[k_min])
        psi_ref = combine_duplicate_dets(list_CSF[k_min])
        n_candidates = 1

    norm = _u.overlap_CSFs(psi_ref, psi_ref)
    if not np.isclose(norm, 1.0, atol=1e-8):
        raise ValueError(f"psi_ref is not normalised (<psi_ref|psi_ref> = {norm})")

    info = {
        "ref_sen": sen,
        "ref_ncsf": n_candidates,
        "ref_ndets": len(psi_ref[0]),
        "E_ref": E_ref,
    }
    if verbose:
        label = (f"{len(list_CSF)} spin couplings diagonalized" if sen == omega_max
                 else f"lowest-diagonal-energy of {len(list_CSF)} candidate CSFs")
        print(f"psi_ref: seniority {sen}, {label}, "
              f"{len(psi_ref[0])} determinants, E_ref = {E_ref:.10f}")
    return psi_ref, info


def build_hf_reference_state(n_spatialmo, nelec, actmo_start, actmo_end,
                             Enuc, obt, tbt, verbose=True):
    """Deprecated: use build_seniority_reference_state(seniority=0) instead.

    That now picks the single lowest-diagonal-energy seniority-0 CSF -- for
    canonical-HF-ordered orbitals (required here too), the same determinant
    this function builds, but with a real generate_CASCI_space determinant
    index. This function hand-builds psi_ref with a placeholder index (0),
    so compute_per_csf_thetas's overlap-based is_ref_csf check never matches
    it against the sampled CSF list: the direct-tier treatment of psi_ref's own
    pair excitations does NOT apply on this path, unlike its replacement. Since
    the own row is now capped at pi/4 (clip_to_quarter_pi) exactly as the donor
    seeding does, the ANGLES of the two paths coincide (verified on N2 1.10/1.50/
    2.50 A, both orbital frames: max |dtheta| = 0); only the tier labels differ
    (this path reports the HF CSF's own pairs as `donor`, not `direct`).

    psi_ref = the literal closed-shell HF/Aufbau determinant (seniority 0).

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
    warnings.warn(
        "build_hf_reference_state is deprecated and no longer receives the "
        "direct-tier self-reference fix (see docstring) -- use "
        "build_seniority_reference_state(seniority=0) instead.",
        DeprecationWarning, stacklevel=2)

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

    """
    return sorted({s for s in (ref_sen - 4, ref_sen - 2, ref_sen + 2, ref_sen + 4) if s >= 0})


# --------------------------------------------------------------------------
# Coefficient evaluation (shared by the donor build and the main loop)
# --------------------------------------------------------------------------

_W = {}


def _theta_worker_init(psi_ref, E_ref, ref_sen, Enuc, obt, tbt, reference_residual=None, reference_seniorities=None):
    """Hand each worker the big read-only state once (mirrors _hmat_worker_init).

    ``reference_residual`` (r(d) = <d|H|psi_ref> as a utils_sample_reallocation_optimized.InterleavedDeterminantVector),
    when given, serves <psi_ref|H|X> = sum_d c^X_d r(d) instead of Helm_between_CSFs(psi_ref, X). ``reference_seniorities`` are the seniorities psi_ref holds (default: ref_sen alone);
    a CSF is coupled to psi_ref when H can connect it to any of them.
    """
    import os
    for _var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[_var] = "1"
    if reference_residual is not None:
        # the only form of a vector in the CSF coefficients' (interleaved) phase convention: a PyCI-ordered one would
        # add terms with wrong relative signs and give wrong angles without any error
        from utils_sample_reallocation_optimized import InterleavedDeterminantVector
        if not isinstance(reference_residual, InterleavedDeterminantVector):
            raise TypeError("reference_residual must be an InterleavedDeterminantVector, got "
                            f"{type(reference_residual).__name__}")
    _W['psi_ref'] = psi_ref
    _W['E_ref'] = E_ref
    _W['ref_sen'] = int(ref_sen)
    _W['Enuc'] = Enuc
    _W['obt'] = obt
    _W['tbt'] = tbt
    _W['reference_residual'] = reference_residual
    _W['ref_seniorities'] = (tuple(int(s) for s in reference_seniorities) if reference_seniorities is not None
                             else (int(ref_sen),))
    if _W.get('_diagonal_energy_memo_owner') is not obt:
        _W['_diagonal_energy_memo'] = {}
        _W['_diagonal_energy_memo_owner'] = obt


def _reference_can_couple(seniority):
    """H can connect a seniority-``seniority`` CSF to psi_ref (to any seniority psi_ref holds)."""
    return any(seniority_coupling_possible(s, seniority) for s in _W['ref_seniorities'])


def _reference_coupling(CSF):
    """<psi_ref|H|CSF>: Helm_between_CSFs, or the reference residual when one was given."""
    residual = _W.get('reference_residual')
    if residual is None:
        return _u.Helm_between_CSFs(_W['Enuc'], _W['obt'], _W['tbt'], _W['psi_ref'], CSF)
    return residual.contract_with_csf(CSF)


def _diagonal_energy(CSF):
    """<CSF|H|CSF>. With a reference residual (psi_ref changes every round, the CSFs do not) it is memoized per
    Hamiltonian in this process: serially (nparal 1) a run computes each CSF's diagonal energy once over all its rounds;
    loky workers are started afresh whenever psi_ref changes (every rebuild), so with nparal > 1 they recompute."""
    if _W.get('reference_residual') is None:
        return _u.Helm_between_CSFs(_W['Enuc'], _W['obt'], _W['tbt'], CSF, CSF)
    key = (tuple(int(d) for d in CSF[1]), np.asarray(CSF[2], dtype=float).tobytes())
    memo = _W['_diagonal_energy_memo']
    if key not in memo:
        memo[key] = _u.Helm_between_CSFs(_W['Enuc'], _W['obt'], _W['tbt'], CSF, CSF)
    return memo[key]


def _eval_one_csf(item):
    """Evaluate c1/c2 for one CSF against every requested (i,a).

    item = (tag, CSF, [(i, a), ...])
    Returns (tag, occ, E_csf, H_ref_csf, [per-pair dict, ...]) with the pair
    results in the same order they were requested, so callers can align them
    against list_list_genmat.
    """
    tag, CSF, pairs = item
    E_ref = _W['E_ref']

    occ = csf_spatial_occupation(CSF)
    occ_str = occ_string(occ)
    E_csf = _diagonal_energy(CSF)

    # Seniority screening: a two-body H shifts seniority by at most 4, so
    # beyond that the coupling is exactly zero and the (expensive)
    # Helm_between_CSFs call is pure waste.  See seniority_coupling_possible
    # for why this is screened on seniority rather than occupation pattern.
    connected = _reference_can_couple(seniority_of_occupation(occ))
    H_ref_csf = _reference_coupling(CSF) if connected else 0.0
    c1 = _safe_ratio(H_ref_csf, E_ref - E_csf)
    c1_reason = _zero_reason(H_ref_csf, E_ref, E_csf, "csf not connected")

    results = []
    for (i, a) in pairs:
        rec = {"i": i, "a": a, "c1": c1, "c2": 0.0, "E_csf": E_csf,
               "E_csf_ia": None, "H_ref_csf": H_ref_csf, "H_ref_csf_ia": 0.0,
               "applicable": False, "c1_reason": c1_reason,
               "c2_reason": "not applicable",
               "occ_csf": occ_str, "occ_csf_ia": None}

        if not pair_is_applicable(occ, i, a):
            results.append(rec)
            continue

        CSF_ia = csf_pair_excitation(CSF, i, a)
        if CSF_ia is None:
            results.append(rec)
            continue

        rec["applicable"] = True
        occ_ia = csf_spatial_occupation(CSF_ia)
        rec["occ_csf_ia"] = occ_string(occ_ia)
        E_csf_ia = _diagonal_energy(CSF_ia)
        H_ref_csf_ia = (_reference_coupling(CSF_ia)
                        if _reference_can_couple(seniority_of_occupation(occ_ia)) else 0.0)

        rec["E_csf_ia"] = E_csf_ia
        rec["H_ref_csf_ia"] = H_ref_csf_ia
        rec["c2"] = _safe_ratio(H_ref_csf_ia, E_ref - E_csf_ia)
        rec["c2_reason"] = _zero_reason(H_ref_csf_ia, E_ref, E_csf_ia, "csf_ia not connected")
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


def _zero_reason(H_ref, E_ref, E_x, not_connected_label):
    """Why _safe_ratio(H_ref, E_ref - E_x) came out 0.0, for the exported CSV.

    Mirrors _safe_ratio's own guard, split into its two distinct physical
    causes: a vanishing numerator means H does not connect the two states
    (Slater-Condon rank>4, or an in-range coupling that still happens to
    vanish by symmetry) -- `not_connected_label` names which of the two
    states (CSF or CSF^(ia)) that is. A vanishing denominator means the two
    states are energy-degenerate, where the RSPT ratio is undefined
    regardless of the numerator (this is the self-reference singularity
    build_seniority_reference_state's single-CSF fix exists to avoid).
    """
    if abs(H_ref) <= THETA_COEF_THRSH:
        return not_connected_label
    if abs(E_ref - E_x) <= THETA_COEF_THRSH:
        return "denominator vanishes"
    return "ok"


def intruder_coefficients(c1, H_ref_csf, c2, H_ref_csf_ia):
    """Which of c1 = H_ref_csf/(E_ref - E_csf) and c2 = H_ref_csf_ia/(E_ref - E_csf_ia) have an intruder denominator:
    E_x below E_ref, so E_ref - E_x > 0 (a normal excitation has E_ref - E_x < 0). A nonzero coefficient with the sign of
    its coupling has a positive denominator, so the exported row alone decides it; a coefficient _safe_ratio zeroed (or
    None, on the padded rows of other sources) has none. Returns "c1", "c2", "c1 c2" or ""."""
    return " ".join(name for name, c, h in (("c1", c1, H_ref_csf), ("c2", c2, H_ref_csf_ia))
                    if c is not None and h is not None and c != 0.0 and np.sign(c) == np.sign(h))


def _map_csfs(items, nparal):
    """Run _eval_one_csf over `items`, in coarse chunks across `nparal` workers."""
    if not items:
        return []
    if nparal <= 1:
        return [_eval_one_csf(it) for it in items]

    from joblib import Parallel, delayed

    chunk_size = (len(items) + nparal - 1) // nparal
    chunks = [items[c:c + chunk_size] for c in range(0, len(items), chunk_size)]
    # one opaque argument: joblib compares a reused loky pool's initargs with ==, which raises on two different psi_ref
    # (lists holding numpy arrays); an object compares by identity. It is reused while _W holds the same objects, so the
    # calls of one compute_per_csf_thetas (one per donor sector, then the CSFs) share one pool; a new reference starts one
    arguments = (_W['psi_ref'], _W['E_ref'], _W['ref_sen'], _W['Enuc'], _W['obt'], _W['tbt'],
                 _W.get('reference_residual'), _W.get('ref_seniorities'))
    previous = _W.get('_worker_arguments')
    if previous is None or any(a is not b for a, b in zip(previous.arguments, arguments)):
        _W['_worker_arguments'] = _ThetaWorkerArguments(arguments)
    chunk_results = Parallel(
        n_jobs=nparal, backend='loky',
        initializer=_theta_worker_init_from,
        initargs=(_W['_worker_arguments'],),
    )(delayed(_chunk_eval)(chunk) for chunk in chunks)
    return [r for chunk in chunk_results for r in chunk]


class _ThetaWorkerArguments:
    """_theta_worker_init's arguments as one object (equality by identity; see _map_csfs)."""
    __slots__ = ("arguments",)

    def __init__(self, arguments):
        self.arguments = arguments


def _theta_worker_init_from(worker_arguments):
    _theta_worker_init(*worker_arguments.arguments)


def _chunk_eval(chunk):
    return [_eval_one_csf(it) for it in chunk]


# --------------------------------------------------------------------------
# Donor table
# --------------------------------------------------------------------------

_DONOR_SECTOR_CSFS = {}


def donor_csf_items(n_spatialmo, nelec, actmo_start, actmo_end, sen, pool_pairs, remember=False):
    """(list_CSF, items) of one donor seniority sector: its canonical CSFs (l_pair_ex=False, l_single_spin_coupling=True),
    and the ``((sen, k), CSF, applicable pool pairs)`` request of every CSF with at least one applicable pair. None when
    the seniority is unrealisable in the active space. ``remember``: keep the sector's CSFs for the rest of the process (the
psi_0 rebuild asks for the same sectors every round); otherwise they are freed with the result unless already kept."""
    key = (n_spatialmo, nelec, actmo_start, actmo_end, int(sen))
    if key in _DONOR_SECTOR_CSFS:
        list_CSF = _DONOR_SECTOR_CSFS[key]
    else:
        nactorb = actmo_end - actmo_start + 1
        nelact = nelec - actmo_start * 2
        try:
            list_CSF, _ = _u.generate_CASCI_space(
                                            n_spatialmo, nelec, nactorb, nelact, 0, [int(sen)],
                                            l_pair_ex=False,
                                            l_single_spin_coupling=True,
                                            debug=False)
        except SystemExit:
            list_CSF = None
        if remember:
            _DONOR_SECTOR_CSFS[key] = list_CSF
    if list_CSF is None:
        return None
    items = []
    for k, CSF in enumerate(list_CSF):
        occ = csf_spatial_occupation(CSF)
        applicable = [(i, a) for (i, a) in pool_pairs
                      if pair_is_applicable(occ, i, a)]
        if applicable:
            items.append(((sen, k), CSF, applicable))
    return list_CSF, items


def donor_seniorities_for(reference_seniorities):
    """The donor seniorities of a reference holding ``reference_seniorities``: the union of connected_donor_seniorities
    over them (one seniority: exactly connected_donor_seniorities of it)."""
    return sorted(set().union(*(connected_donor_seniorities(int(s)) for s in reference_seniorities)))


def build_donor_theta_table(n_spatialmo, nelec, actmo_start, actmo_end,
                            donor_seniorities, pool_pairs, nparal=1,
                            verbose=True, intruder_entries=None):
    """(i,a) -> [(theta, |c1|), ...] harvested from the connected seniorities.

    ``intruder_entries`` (a Counter), when given, counts per (i,a) the entries whose c1 or c2 has an intruder
    denominator (intruder_coefficients).

    Generated independently of --seniorities/--max_seniority, so `en-csf`
    still works for a run that only samples Omega <= 4 and therefore contains
    no directly-connected CSFs of its own.

    Both flags match every other call site in this pipeline -- l_pair_ex=
    False, l_single_spin_coupling=True; see the module docstring's flag
    policy for why that consistency matters.

    ``l_single_spin_coupling=True`` is free here: one canonical CSF per
    occupation pattern is enough to characterise a pair, and the full
    spin-coupling set would multiply the donor build cost for no extra
    information about (i,a).

    ``l_pair_ex=False`` is NOT free, and is a deliberate trade.  Enumerating
    every doubly-occupied placement instead (l_pair_ex=True) lets strictly
    more (i,a) pairs find a donor with nonzero c1; restricting to the
    canonical placement leaves some pairs with no donor at all in the
    low-seniority sectors, and those fall through to `discarded` (theta=0.0,
    no rotation).  Measured on a 6o/6e CAS against a 15-pair pool, counting
    the distinct (i,a) reachable from each donor sector::

        sector     l_pair_ex=False         l_pair_ex=True
        Omega=0     1 CSF,    9/15 pairs   20 CSFs,  15/15 pairs
        Omega=2    15 CSFs,  13/15 pairs   90 CSFs,  15/15 pairs
        Omega=4    15 CSFs,  15/15 pairs   30 CSFs,  15/15 pairs

    The extra `discarded` rows that restriction produces are honest ones:
    they record that psi_ref had nothing to say about that (CSF, i, a),
    rather than borrowing an angle derived from a doubly-occupied placement
    the sampled space never contains.  Flipping this back to True buys
    coverage at the cost of that guarantee -- update the module docstring's
    table and the paper note below if you do.

    Paper note: "One canonical doubly-occupied placement is retained per
    singly-occupied orbital combination throughout -- for the sampled CSFs,
    for the reference state, and for the donor sectors -- since the
    pair-excitation unitaries span the alternative placements; pairs left
    without a donor under that restriction are assigned a zero angle rather
    than one borrowed from outside the sampled space."
    """
    table = defaultdict(list)

    for sen in donor_seniorities:
        donor_sector = donor_csf_items(n_spatialmo, nelec, actmo_start, actmo_end, sen, pool_pairs)
        if donor_sector is None:
            # generate_CASCI_space sys.exit()s on an unrealisable seniority.
            # A donor sector that does not exist is not fatal -- the tier
            # waterfall simply falls through to `pool` for those pairs.
            if verbose:
                print(f"  donor seniority {sen} unrealisable in this active space; skipping")
            continue
        list_CSF, items = donor_sector

        n_direct = add_direct_rows_to_donor_table(table, _map_csfs(items, nparal), intruder_entries)
        if verbose:
            print(f"  donor seniority {sen}: {len(list_CSF)} CSFs -> "
                  f"{n_direct} directly-coupled (CSF,i,a) donors")

    return dict(table)


def add_direct_rows_to_donor_table(table, evaluated, intruder_entries=None):
    """Append every directly-resolved (CSF, i, a) of ``evaluated`` (_map_csfs output) to ``table`` as (theta, |c1|) and
    return how many. ``intruder_entries`` as in build_donor_theta_table."""
    n_direct = 0
    for _tag, _occ, _E, _H, recs in evaluated:
        for rec in recs:
            if not rec["applicable"]:
                continue
            if abs(rec["c1"]) <= THETA_COEF_THRSH or abs(rec["c2"]) <= THETA_COEF_THRSH:
                continue
            table.setdefault((rec["i"], rec["a"]), []).append((theta_from_coefs(rec["c1"], rec["c2"]), abs(rec["c1"])))
            n_direct += 1
            if intruder_entries is not None and intruder_coefficients(rec["c1"], rec["H_ref_csf"], rec["c2"], rec["H_ref_csf_ia"]):
                intruder_entries[(rec["i"], rec["a"])] += 1
    return n_direct


def _seed_donor_table_with_psi_ref(donor_table, psi_ref, pool_pairs, intruder_entries=None, angle_cap=None):
    """Add psi_ref's own directly-resolved (i,a) thetas as donors, in place.

    psi_ref's own c1 is always the self-reference singularity (E_ref - E_csf
    == 0 for CSF == psi_ref exactly), so it can never survive
    build_donor_theta_table's ordinary c1-based filter no matter which
    seniorities are in donor_seniorities -- connected_donor_seniorities
    deliberately never includes ref_sen itself, and even if it did, the
    generic per-CSF pipeline would zero psi_ref's row out the same way.
    compute_per_csf_thetas' own is_ref_csf branch sidesteps exactly this by
    using c2 as theta, capped like every returned angle, with no c1; this
    seeds the same escape hatch into the donor table, post-hoc, for every OTHER CSF that
    cannot connect to psi_ref directly but shares an (i,a) pair psi_ref
    itself resolves.

    Weighted by |c2|, the same role |c1| plays for every other donor entry
    (a magnitude-based measure of how strongly this source's information
    should count) -- there is no c1 here to weight by.

    theta is clip_to_quarter_pi(c2) = sign(c2) * min(|c2|, pi/4), NOT raw c2: the
    value compute_per_csf_thetas' own is_ref_csf row ends with after the cap
    on every returned angle, so the two values for a given (psi_ref, i, a)
    agree.  The first-order angle of this row would be arctan(c2)
    (theta_from_coefs(1, c2)); the rule uses c2 itself and bounds it with the
    cap (kept, owner 2026-10-20).  Unlike the other donor entries it is capped
    before the donor mean (owner, 2026-10-20): raw, c2 is unbounded (up to ~2
    rad at N2 2.50 A) and weighted by |c2|, so it would carry the mean of its
    pair past pi/4 whatever the other donors say, and donor_theta assumes
    entries in (-pi/2, pi/2).  How much the two orders differ at N2 14o is not
    measured.
    (Until the fix that introduced clip_to_quarter_pi the own row passed raw c2
    straight through, on the argument that it is applied to exactly one CSF and
    never touches donor_theta's weighted average. That argument missed that a
    raw angle above pi/4 rotates the reference CSF's own weight away: on N2
    2.50 A the HF CSF's four pi->pi* pairs have |c2| ~ 1.37 and the sampled
    UCSF kept ~9e-4 of its amplitude on the HF determinant.) In the donor pool
    a raw value would also get averaged with -- or substitute for -- other
    CSFs' thetas, and donor_theta's own docstring assumes every entry already
    lies in (-pi/2, pi/2) ("no circular averaging needed"); raw c2 broke that
    invariant too (observed on N2's 2.50 A stretch: |theta| reached ~2.08 rad,
    both for this seeded entry directly and for every other CSF that then
    borrowed it).
    The cap has the same form and value as utilcsf._clip_near_degenerate_amplitude
    but is unconditional -- that function only clips when |denominator| < 1e-5 Ha,
    which is not the failure mode here (denominators of ~0.09 Ha already give
    |c2| > 1) -- and is a hard cap, not a smooth compression like arctan.

    At Omega_max (e.g. Fe2S2's default reference) psi_ref's occupation has no
    doubly-occupied orbital left to source a pair excitation from, so no
    (i,a) is ever applicable and this is a no-op -- correct, since the
    self-reference bug this whole mechanism works around provably cannot
    occur there either (see build_seniority_reference_state).

    ``angle_cap`` (None: THETA_CAP) is compute_per_csf_thetas' cap, so the seeded entries are capped as the own row is.

    Mutates donor_table in place (and ``intruder_entries``, as build_donor_theta_table does); returns the number of
    (i,a) entries added.
    """
    cap = THETA_CAP if angle_cap is None else float(angle_cap)
    _, _, _, _, recs = _eval_one_csf((None, psi_ref, pool_pairs))
    n_seeded = 0
    for rec in recs:
        if not rec["applicable"]:
            continue
        c2 = rec["c2"]
        if abs(c2) <= THETA_COEF_THRSH:
            continue
        theta = clip_angle(c2, cap)
        donor_table.setdefault((rec["i"], rec["a"]), []).append((theta, abs(c2)))
        n_seeded += 1
        if intruder_entries is not None and intruder_coefficients(None, None, c2, rec["H_ref_csf_ia"]):
            intruder_entries[(rec["i"], rec["a"])] += 1
    return n_seeded


def donor_theta(donor_table, i, a):
    """|c1|-weighted mean of the donor thetas for (i,a), or None if none exist.

    Weighting by |c1| keeps a donor that barely appears in psi_ref from
    dominating the average.  It is a plain arithmetic mean of angles in
    (-pi/2, pi/2).  For one pair rotation theta and theta + pi give the same
    state up to sign, so entries near +pi/2 and -pi/2 are close states whose
    mean is near 0 (no circular averaging); the |c1| weighting keeps such
    entries small (hostile review 2026-10-20, not changed).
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
                           supplement_en_by_mp2=False, reference_residual=None, donors_from_these_csfs=False,
                           angle_cap=None):
    """Per-(CSF, i, a) rotation angles, shaped for utilcsf.make_Uvec_full.

    Parameters
    ----------
    angle_cap : float, optional
        The largest |theta| returned (radians), every tier, after the donor mean; also the cap of psi_ref's own row and of
        the donor entries seeded from it. None (default): THETA_CAP, pi/4 (main.py --en_csf_angle_cap_magnitude,
        en_csf_angle_options.EN_CSF_ANGLE_CAP_MAGNITUDES).
    donors_from_these_csfs : bool, default False
        Needs either a ``reference_residual`` and ``psi_ref=None`` (psi_0-referenced angles) or a CSF ``psi_ref`` and no
        residual (the seed's angles under sector admission, main.py seed_selection_and_reference). Two passes: c1/c2 for
        every row of ``list_CSF`` first, then the donor table from the rows of ``list_CSF`` that qualify for the direct tier
        (not from the canonical CSFs of the donor seniority sectors, whose couplings are then not computed), then the
        borrowing. Borrowed angles never become donor entries, and nothing depends on the order of ``list_CSF`` (the donors of
        every psi_0-referenced state since 2026-11-18, sector_states_at_admission; bug ledger O-29). With a CSF psi_ref its
        own rows enter the table as _seed_donor_table_with_psi_ref gives them, never through c1 (a self-reference), and the
        summary says ``donors="seed_states"``.
        False (default): unchanged.
    reference_residual : utils_sample_reallocation_optimized.InterleavedDeterminantVector, optional
        r(d) = <d|H|psi_ref> on every determinant the angles need (psi0_referenced_angles builds it with from_pyci).
        psi_ref as a determinant expansion (e.g. a round's SQD ground state psi_0, main.py
        --en_csf_angle_reference previous_round_psi0): <psi_ref|H|X> comes from it instead of Helm_between_CSFs, and
        ``ref_info`` must then carry ``reference_seniorities`` (the seniorities psi_ref holds), which set both the
        coupling screen and the donor seniorities (donor_seniorities_for). With ``psi_ref=None`` (psi_0, which is not a
        sampled CSF) no CSF is treated as psi_ref (is_ref_csf) and the donor table is not seeded from psi_ref's own rows:
        the self-reference row those two paths exist for does not occur. With a CSF psi_ref as well (the closed-shell
        reference served through its residual) both paths apply as without the residual, and the angles are those of
        the Helm_between_CSFs path. None (default): unchanged.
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
        overstates how much psi_ref-informed signal a `discarded`-heavy run
        (see the `discarded` count in the [THETA] summary) actually contains.
        Kept only for reproducing pre-existing runs/comparisons that relied
        on it.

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

    cap = THETA_CAP if angle_cap is None else float(angle_cap)
    E_ref = float(ref_info["E_ref"])
    # psi_ref spans one seniority sector, so its seniority is well defined even
    # though its occupation pattern is not (see seniority_coupling_possible).
    ref_sen = int(ref_info["ref_sen"])

    reference_seniorities = None
    if reference_residual is not None:
        if "reference_seniorities" not in ref_info:
            raise ValueError("a reference_residual needs ref_info['reference_seniorities'], the seniorities psi_ref holds")
        reference_seniorities = tuple(int(s) for s in ref_info["reference_seniorities"])

    # Populate the parent's own _W so a serial run (nparal <= 1) sees the same
    # state the workers would, and so _map_csfs can forward it as initargs.
    _theta_worker_init(psi_ref, E_ref, ref_sen, Enuc, obt, tbt, reference_residual, reference_seniorities)

    if donors_from_these_csfs and (reference_residual is None) == (psi_ref is None):
        raise ValueError("donors_from_these_csfs needs a reference_residual and psi_ref=None (psi_0-referenced angles), or a "
                         "CSF psi_ref and no reference_residual (the seed's angles under sector admission)")
    pool_pairs = sorted(pool_lookup.keys())
    intruder_donor_entries = Counter()
    if donors_from_these_csfs:
        donor_table = {}      # filled from the direct rows of list_CSF once they are evaluated, below
    else:
        donor_sens = donor_seniorities_for(_W['ref_seniorities'])
        if verbose:
            print(f"Building donor theta table from seniorities {donor_sens} ...")
        donor_table = build_donor_theta_table(
                                        n_spatialmo, nelec, actmo_start, actmo_end, donor_sens,
                                        pool_pairs, nparal=nparal, verbose=verbose,
                                        intruder_entries=intruder_donor_entries)
    n_seeded = (0 if psi_ref is None
                else _seed_donor_table_with_psi_ref(donor_table, psi_ref, pool_pairs, intruder_donor_entries, cap))
    if verbose:
        print(f"  psi_ref itself seeded {n_seeded} additional (i,a) donors "
              f"(bypasses the c1 self-reference guard; see "
              f"_seed_donor_table_with_psi_ref)")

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

    def csf_is_psi_ref(CSF):
        # psi_ref is a single CSF: only the sampled CSF identical to it overlaps with it
        return psi_ref is not None and abs(_u.overlap_CSFs(psi_ref, CSF)) > THETA_COEF_THRSH

    if donors_from_these_csfs:
        # psi_ref's own c1 is a self-reference: its rows are in the table through _seed_donor_table_with_psi_ref only
        add_direct_rows_to_donor_table(donor_table, [e for e in evaluated if not csf_is_psi_ref(list_CSF[e[0]])],
                                       intruder_donor_entries)

    list_list_theta = [None] * len(list_CSF)
    theta_rows = [] if want_rows else None
    counts = Counter()

    for icsf, occ, E_csf, H_ref_csf, recs in evaluated:
        sen = seniority_of_occupation(occ)
        # only the sampled CSF identical to psi_ref overlaps with it, not merely same-seniority CSFs (a coarser
        # grouping than the per-orbital pattern pair excitations preserve).
        is_ref_csf = csf_is_psi_ref(list_CSF[icsf])
        thetas = []
        for rec in recs:
            i, a = rec["i"], rec["a"]
            c1, c2 = rec["c1"], rec["c2"]

            direct_theta = None
            if is_ref_csf:
                # Phi IS psi_ref here, so c1 is a self-reference (RSPT
                # doesn't apply). Use c2 as the angle, like MP2's amplitude; the
                # cap below clips it (clip_angle, pi/4 by default): raw, it can be far
                # above pi/4 and rotates psi_ref's own weight away. The exported
                # c2 column keeps the raw ratio; theta is its clip. Same value
                # _seed_donor_table_with_psi_ref stores for this pair.
                if abs(c2) > THETA_COEF_THRSH:
                    direct_theta = c2
            elif abs(c1) > THETA_COEF_THRSH and abs(c2) > THETA_COEF_THRSH:
                direct_theta = theta_from_coefs(c1, c2)

            if direct_theta is not None:
                theta = direct_theta
                tier = TIER_DIRECT
                if intruder_coefficients(None if is_ref_csf else c1, H_ref_csf, c2, rec["H_ref_csf_ia"]):
                    counts["intruders_direct"] += 1
            else:
                borrowed = donor_theta(donor_table, i, a)
                if borrowed is not None:
                    theta = borrowed
                    tier = TIER_DONOR
                    if intruder_donor_entries[(i, a)]:
                        counts["intruders_donor"] += 1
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
                    # Distinct from TIER_POOL: no value was borrowed from
                    # anywhere, this is a hard theta=0.0.
                    theta = 0.0
                    tier = TIER_DISCARDED

            # every angle, of every tier, capped (module docstring; pi/4 unless angle_cap): after the donor mean, so the
            # donor table keeps the uncapped direct angles
            if abs(theta) > cap:
                counts["capped"] += 1
                theta = clip_angle(theta, cap)
            counts[tier] += 1
            thetas.append(theta)
            if want_rows:
                theta_rows.append((
                    sen, i, a, theta, c1, rec["c1_reason"],
                    c2, rec["c2_reason"], tier,
                    E_csf, rec["E_csf_ia"], H_ref_csf, rec["H_ref_csf_ia"],
                    rec["occ_csf"], rec["occ_csf_ia"]))

        list_list_theta[icsf] = thetas

    if any(t is None for t in list_list_theta):
        missing = [k for k, t in enumerate(list_list_theta) if t is None]
        raise RuntimeError(f"No thetas produced for CSF indices {missing[:10]}")

    theta_summary = {
        TIER_DIRECT: counts[TIER_DIRECT],
        TIER_DONOR: counts[TIER_DONOR],
        TIER_POOL: counts[TIER_POOL],
        TIER_DISCARDED: counts[TIER_DISCARDED],
        "ref_sen": int(ref_info["ref_sen"]),
        "ref_ndets": int(ref_info["ref_ndets"]),
        "E_ref": E_ref,
        # angles an intruder denominator (E_x below E_ref; intruder_coefficients) fed: direct ones computed from such a
        # c1/c2, donor ones averaged over at least one such donor entry
        "intruders_direct": counts["intruders_direct"],
        "intruders_donor": counts["intruders_donor"],
        # angles above the cap (pi/4 unless angle_cap) before it, of every tier
        "capped": counts["capped"],
    }
    if reference_residual is not None:
        # only on this path, so the summaries (and UCSF cache manifests) of the default path are unchanged
        theta_summary["reference_seniorities"] = list(reference_seniorities)
    if donors_from_these_csfs and psi_ref is not None:
        theta_summary["donors"] = SEED_STATES_AS_DONORS      # the seed's angles under sector admission
    return list_list_theta, theta_summary, theta_rows


def theta_summary_without_a_reference():
    """The summary of a seed with no selected pair: no reference was built and no angle computed (main.py
    seed_selection_and_reference, sector admission). Its [THETA] line has ``ref=not_built_no_seed_pair`` where the others
    have ref_sen, ref_ndets and E_ref."""
    return {TIER_DIRECT: 0, TIER_DONOR: 0, TIER_POOL: 0, TIER_DISCARDED: 0, "reference": REFERENCE_NOT_BUILT_NO_SEED_PAIR,
            "intruders_direct": 0, "intruders_donor": 0, "capped": 0}


# --------------------------------------------------------------------------
# [THETA] summary line -- written to stderr, parsed by the sweep driver
# --------------------------------------------------------------------------

def format_theta_summary(summary, source="computed"):
    """Render the one-line [THETA] record.

    Goes to stderr, never stdout: the sweep driver parses stdout's last line
    as the energy.
    """
    # TIER_DISCARDED is read with .get(..., 0): a manifest cached before this
    # tier was split out of TIER_POOL won't have the key, and should report
    # discarded=0 rather than crash on re-emission from cache.
    reference = (f"ref={summary['reference']} " if "reference" in summary else
                 f"ref_sen={summary['ref_sen']} ref_ndets={summary['ref_ndets']} E_ref={summary['E_ref']:.10f} ")
    return (f"[THETA] direct={summary[TIER_DIRECT]} donor={summary[TIER_DONOR]} "
            f"pool={summary[TIER_POOL]} discarded={summary.get(TIER_DISCARDED, 0)} "
            f"{reference}"
            f"source={source} "
            # a cache manifest written before the intruder counts has neither key
            f"intruders_direct={summary.get('intruders_direct', 'unrecorded')} "
            f"intruders_donor={summary.get('intruders_donor', 'unrecorded')} "
            # a manifest written before every angle was capped (2026-10-20) has no count: its angles were not all capped
            f"capped={summary.get('capped', 'unrecorded')}"
            # the seed's angles under sector admission (2026-12-03): the donors are the seed states' own rows
            + (f" donors={summary['donors']}" if "donors" in summary else ""))


def print_theta_summary(summary, source="computed", stream=None):
    print(format_theta_summary(summary, source),
          file=stream if stream is not None else sys.stderr)
