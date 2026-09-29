"""
oracle_fci_angles.py
====================

"Oracle" pair-rotation angles for ``--pair_amplitude_source en-csf
--oracle_fci_angles {raw,cap,zero,joint}`` in main.py.

Purpose: an experiment, not a method.  Everything about a run stays identical
to en-csf -- same sampled CSFs, same selected (i,a) pairs per CSF, same
placements and coupling -- and only the angle VALUES change, so the SQD energy
can be compared against a run whose angles are as good as an angle derived from
the exact ground state can be.  If the oracle does not beat the perturbative
reference, the reference/angle choice is not what limits the energy.

For each (Phi, i, a), with |FCI> the spin-pure singlet FCI ground state::

    c1    = <Phi|FCI>
    c2    = <Phi^(ia)|FCI>
    theta = atan2(c2 * sign(c1), |c1|)          (same convention as en-csf)

so that ``cos(t) Phi + sin(t) Phi^(ia)`` has the same Phi : Phi^(ia) ratio as
FCI.  Variants:

``raw``    theta as above (|theta| < pi/2).
``cap``    |theta| clipped to pi/4, like utilcsf._clip_near_degenerate_amplitude.
``zero``   every theta = 0 (no pair rotations: the floor).
``joint``  the whole per-CSF theta vector maximises |<U(theta) Phi|FCI>|^2 for
           the ACTUAL product-of-rotations U the pipeline builds, starting from
           the ``raw`` ratios (see joint_optimize_thetas).

Phase conventions -- the part that can silently ruin this
---------------------------------------------------------
1. Determinant gauge.  CSF coefficients, Helm_between_SDs and the generator
   matrices all use INTERLEAVED spin-orbital order (a0 b0 a1 b1 ...); pyscf/pyci
   use alpha-string then beta-string.  The two differ by a per-determinant sign
   D_d = (-1)^(sum over occupied beta j of #occupied alpha i > j) (see
   utils_sample_reallocation_optimized.pyci_to_interleaved_phase and
   docs/adaptive_scorer_gauge_and_floors.md), so the FCI vector is converted as
   c_interleaved = D * c_pyscf before ANY overlap with a CSF.  Skipping this is
   invisible for single-determinant states (HF) and wrong for every CSF.
2. Phi^(ia).  Defined as U(pi/2) Phi, computed by the SAME UCSF machinery the
   pipeline uses (utilcsf.prepare_UCSF_for_one_CSF), i.e. T_ia Phi with
   T_ia = a+_{a up} a+_{a dn} a_{i dn} a_{i up} - h.c. in that code's own sign
   convention.  per_csf_thetas.csf_pair_excitation returns a basis state of the
   same space; tests/test_oracle_fci_angles.py asserts the two agree in sign.
"""

import sys
from collections import Counter

import numpy as np

import utilcsf as _u

ORACLE_VARIANTS = ("raw", "cap", "zero", "joint")

# |c| below this counts as zero.  Matches the task spec (1e-10), looser than
# per_csf_thetas.THETA_COEF_THRSH (1e-12): FCI coefficients carry solver noise.
DEGENERATE_THRSH = 1e-10
THETA_CAP = 0.25 * np.pi

# Tier labels for the exported per-row CSV (a free-form string column there).
TIER_ORACLE = "oracle"
TIER_ORACLE_ZERO = "oracle-degenerate"


# --------------------------------------------------------------------------
# Spin-pure FCI ground state
# --------------------------------------------------------------------------

def solve_singlet_fci(fcidump_path, expected_energy=None, energy_tol=1e-6,
                      s2_tol=1e-8, nroots=4):
    """Spin-pure singlet FCI ground state of an FCIDUMP, in pyscf addressing.

    Uses pyscf direct_spin1 with a tight convergence and several roots.  A
    single loosely converged root is NOT enough: at N2 2.50 A the S=1, 2, 3
    states lie only 1.6 / 5.0 / 11.2 mHa above the singlet, and a single
    Davidson root converged to ~1e-6 comes back with <S^2> ~ 0.04 (this is
    what direct_spin1 gave in notebooks/on_picking_a_good_reference_state).
    The lowest root is required to be the pure singlet; anything else raises.

    Returns dict(E, civec, ss, norb, nelec=(neleca, nelecb), roots=[(E, S2)..]).
    """
    import pyscf.ao2mo
    import pyscf.fci
    import pyscf.tools.fcidump

    data = pyscf.tools.fcidump.read(fcidump_path)
    norb = int(data["NORB"])
    nelec = int(data["NELEC"])
    neleca, nelecb = nelec // 2, nelec - nelec // 2
    eri = pyscf.ao2mo.restore(1, data["H2"], norb)

    solver = pyscf.fci.direct_spin1.FCI()
    solver.max_cycle = 500
    solver.conv_tol = 1e-13
    solver.lindep = 1e-15
    solver.nroots = nroots
    energies, civecs = solver.kernel(data["H1"], eri, norb, (neleca, nelecb),
                                     ecore=data["ECORE"])
    roots = [(float(e), float(pyscf.fci.spin_op.spin_square(c, norb, (neleca, nelecb))[0]))
             for e, c in zip(energies, civecs)]

    e0, ss0 = roots[0]
    if ss0 > s2_tol:
        raise ValueError(
            f"lowest FCI root of {fcidump_path} is not a pure singlet: <S^2> = "
            f"{ss0:.3e} (roots: {roots})")
    if expected_energy is not None and abs(e0 - expected_energy) > energy_tol:
        raise ValueError(
            f"FCI energy {e0:.8f} differs from the expected {expected_energy:.8f} "
            f"by more than {energy_tol}")
    civec = np.asarray(civecs[0], dtype=float)
    civec = civec / np.linalg.norm(civec)
    return dict(E=e0, civec=civec, ss=ss0, norb=norb, nelec=(neleca, nelecb),
                roots=roots)


def interleaved_gauge_signs(norb, neleca, nelecb):
    """D[addr_a, addr_b] = +-1 converting pyscf's blocked sign to the interleaved one."""
    import pyscf.fci.cistring as cs

    def occ_matrix(nel):
        n = cs.num_strings(norb, nel)
        occ = np.zeros((n, norb), dtype=np.int64)
        for addr in range(n):
            s = cs.addr2str(norb, nel, addr)
            occ[addr] = [(s >> k) & 1 for k in range(norb)]
        return occ

    occ_a, occ_b = occ_matrix(neleca), occ_matrix(nelecb)
    alpha_above = occ_a.sum(axis=1, keepdims=True) - np.cumsum(occ_a, axis=1)  # (na, norb)
    n_swaps = alpha_above @ occ_b.T                                              # (na, nb)
    return 1.0 - 2.0 * (n_swaps % 2)


def fci_lookup_interleaved(civec, norb, nelec):
    """{(alpha_str, beta_str): coefficient} of the FCI vector in the CSF code's gauge."""
    import pyscf.fci.cistring as cs
    neleca, nelecb = nelec
    signed = civec * interleaved_gauge_signs(norb, neleca, nelecb)
    strs_a = cs.make_strings(range(norb), neleca)
    strs_b = cs.make_strings(range(norb), nelecb)
    lookup = {}
    for ia, a in enumerate(strs_a):
        row = signed[ia]
        for ib, b in enumerate(strs_b):
            if row[ib] != 0.0:
                lookup[(int(a), int(b))] = float(row[ib])
    return lookup


# --------------------------------------------------------------------------
# Overlaps and Phi^(ia)
# --------------------------------------------------------------------------

def _det_key(onvec):
    onvec = np.asarray(onvec)
    norb = len(onvec) // 2
    mask = 1 << np.arange(norb, dtype=np.uint64)
    return int(mask @ onvec[0::2].astype(np.uint64)), int(mask @ onvec[1::2].astype(np.uint64))


def overlap_with_lookup(state, lookup):
    """<state|FCI> for a utilcsf state [onlist, idxlist, coefs] (real coefficients)."""
    onlist, _idx, coefs = state
    total = 0.0
    for onvec, c in zip(onlist, coefs):
        total += float(c) * lookup.get(_det_key(onvec), 0.0)
    return total


def pair_excited_state(CSF, i, a):
    """Phi^(ia) = U(pi/2) Phi from the pipeline's own UCSF code, or None if undefined.

    exp(theta T) Phi = cos(theta) Phi + sin(theta) T Phi, so theta = pi/2 gives
    T Phi exactly, in whatever sign convention that code applies -- which is the
    one the sampled UCSFs are built with.
    """
    UCSF, _Uvec, space, _Umat, list_genmat = _u.prepare_UCSF_for_one_CSF(
        CSF, [[[i, a]]], [0.5 * np.pi], False)
    if len(space) < 2 or len(list_genmat) == 0:
        return None
    return UCSF


# --------------------------------------------------------------------------
# Angles
# --------------------------------------------------------------------------

def theta_from_overlaps(c1, c2, cap=False):
    """atan2(c2 sign(c1), |c1|), 0 if both are negligible; sign(0) counts as +1.

    en-csf's theta_from_coefs uses np.sign, for which sign(0) = 0 turns
    atan2(0, 0) into 0 even when c2 is large.  Here |c1| < thrsh <= |c2| is a
    legitimate (theta = +-pi/2) case that has to be counted, not silently zeroed.
    """
    if abs(c1) < DEGENERATE_THRSH and abs(c2) < DEGENERATE_THRSH:
        return 0.0
    s = -1.0 if c1 < 0 else 1.0
    theta = float(np.arctan2(c2 * s, abs(c1)))
    if cap:
        theta = float(np.sign(theta)) * min(abs(theta), THETA_CAP)
    return theta


_W = {}


def _init_worker(lookup):
    _W["lookup"] = lookup


def _eval_csf(item):
    """(tag, [rec per pair]) with c1, c2 and bookkeeping; no theta yet."""
    from per_csf_thetas import csf_spatial_occupation, pair_is_applicable, occ_string
    tag, CSF, pairs = item
    lookup = _W["lookup"]
    occ = csf_spatial_occupation(CSF)
    c1 = overlap_with_lookup(CSF, lookup)
    recs = []
    for (i, a) in pairs:
        rec = dict(i=i, a=a, c1=c1, c2=0.0, applicable=False,
                   occ_csf=occ_string(occ), occ_csf_ia=None)
        if pair_is_applicable(occ, i, a):
            state = pair_excited_state(CSF, i, a)
            if state is not None:
                rec["applicable"] = True
                rec["c2"] = overlap_with_lookup(state, lookup)
                occ_ia = occ.copy()
                occ_ia[i], occ_ia[a] = 0, 2
                rec["occ_csf_ia"] = occ_string(occ_ia)
        recs.append(rec)
    return tag, recs


def _chunk(chunk):
    return [_eval_csf(it) for it in chunk]


def _map(items, lookup, nparal):
    _init_worker(lookup)
    if nparal <= 1 or len(items) < 2:
        return [_eval_csf(it) for it in items]
    from joblib import Parallel, delayed
    size = (len(items) + nparal - 1) // nparal
    chunks = [items[k:k + size] for k in range(0, len(items), size)]
    out = Parallel(n_jobs=nparal, backend="loky", initializer=_init_worker,
                   initargs=(lookup,))(delayed(_chunk)(c) for c in chunks)
    return [r for chunk in out for r in chunk]


def compute_oracle_thetas(list_CSF, list_list_ia, lookup, variant, E_fci,
                          nparal=1, want_rows=False, verbose=True):
    """Per-(CSF, i, a) oracle angles, shaped like per_csf_thetas.compute_per_csf_thetas.

    Returns (list_list_theta, theta_summary, theta_rows).  theta_summary reuses
    the en-csf keys so the cache manifest / [THETA] printer need no changes
    (direct = nonzero oracle theta, discarded = theta forced to 0), plus
    ``oracle_cases`` with the finer counts.  For variant "joint" the returned
    angles are the RAW ratios; UCSFs_from_pair_amplitudes hands them to
    joint_optimize_thetas as the starting point.
    """
    from per_csf_thetas import seniority_of_occupation, csf_spatial_occupation
    if variant not in ORACLE_VARIANTS:
        raise ValueError(f"unknown oracle variant {variant!r}; choose from {ORACLE_VARIANTS}")
    if len(list_list_ia) != len(list_CSF):
        raise ValueError("list_list_ia and list_CSF differ in length")

    items = []
    for icsf, groups in enumerate(list_list_ia):
        pairs = []
        for group in groups:
            if len(group) != 1:
                raise ValueError("oracle angles assume singleton pair groups (l_no_groupping=True)")
            pairs.append((int(group[0][0]), int(group[0][1])))
        items.append((icsf, list_CSF[icsf], pairs))
    if verbose:
        print(f"Computing oracle-FCI thetas ({variant}) for {len(items)} CSFs / "
              f"{sum(len(it[2]) for it in items)} pairs ...")

    evaluated = _map(items, lookup, nparal)
    cases = Counter()
    cases_by_sen = {}
    list_list_theta = [None] * len(list_CSF)
    rows = [] if want_rows else None
    for icsf, recs in evaluated:
        sen = seniority_of_occupation(csf_spatial_occupation(list_CSF[icsf]))
        thetas = []
        for rec in recs:
            c1, c2 = rec["c1"], rec["c2"]
            raw = theta_from_overlaps(c1, c2, cap=False)
            small1, small2 = abs(c1) < DEGENERATE_THRSH, abs(c2) < DEGENERATE_THRSH
            if not rec["applicable"]:
                case = "not_applicable"
            elif small1 and small2:
                case = "both_negligible"
            elif small1:
                case = "c1_negligible"
            elif small2:
                case = "c2_negligible"
            else:
                case = "regular"
            cap_fires = case in ("regular", "c1_negligible") and abs(raw) > THETA_CAP
            if cap_fires:
                cases["cap_fires"] += 1
                cases_by_sen[(sen, "cap_fires")] = cases_by_sen.get((sen, "cap_fires"), 0) + 1
            cases[case] += 1
            cases_by_sen[(sen, case)] = cases_by_sen.get((sen, case), 0) + 1

            if variant == "zero":
                theta = 0.0
            elif variant == "cap":
                theta = theta_from_overlaps(c1, c2, cap=True)
            else:
                theta = raw
            thetas.append(theta)
            if want_rows:
                rows.append((sen, rec["i"], rec["a"], theta, c1, "oracle", c2, "oracle",
                             TIER_ORACLE if theta != 0.0 else TIER_ORACLE_ZERO,
                             None, None, None, None, rec["occ_csf"], rec["occ_csf_ia"]))
        list_list_theta[icsf] = thetas

    n_zero = sum(1 for th in list_list_theta for t in th if t == 0.0)
    n_all = sum(len(th) for th in list_list_theta)
    summary = {
        "direct": n_all - n_zero, "donor": 0, "pool": 0, "discarded": n_zero,
        "ref_sen": -1, "ref_ndets": 0, "E_ref": float(E_fci),
        "oracle_variant": variant,
        "oracle_cases": {k: int(v) for k, v in cases.items()},
        "oracle_cases_by_sen": {f"{s}:{k}": int(v) for (s, k), v in sorted(cases_by_sen.items())},
    }
    return list_list_theta, summary, rows


def format_oracle_summary(summary, source="computed"):
    cases = summary["oracle_cases"]
    return (f"[ORACLE] variant={summary['oracle_variant']} "
            + " ".join(f"{k}={cases.get(k, 0)}" for k in
                       ("regular", "both_negligible", "c1_negligible", "c2_negligible",
                        "not_applicable", "cap_fires"))
            + (" joint[n=%d sum_ovl2_ratio=%.6f sum_ovl2_joint=%.6f max_gain=%.3e]"
               % tuple(summary["oracle_joint"][k] for k in
                       ("n_csf_with_weight", "sum_overlap2_ratio", "sum_overlap2_joint", "max_gain"))
               if "oracle_joint" in summary else "")
            + f" E_fci={summary['E_ref']:.10f} source={source}")


def print_oracle_summary(summary, source="computed", stream=None):
    print(format_oracle_summary(summary, source), file=stream if stream is not None else sys.stderr)


# --------------------------------------------------------------------------
# Joint (ansatz-ceiling) optimisation
# --------------------------------------------------------------------------

def apply_rotations(genmats, thetas, vec):
    """U(theta) vec = exp(th_K G_K) ... exp(th_1 G_1) vec, without forming U.

    Same product order as utilcsf.make_and_apply_U_matrix (later pairs
    left-multiply), which also skips zero-norm generators; test_suite checks
    the two agree.  expm_multiply on the sparse generator avoids that
    function's dense expm + determinant per pair, which dominates the cost of
    an optimisation that evaluates U hundreds of times.
    """
    from scipy.sparse.linalg import expm_multiply
    v = np.asarray(vec, dtype=float)
    for G, th in zip(genmats, thetas):
        if G.nnz == 0 or th == 0.0:
            continue
        v = expm_multiply(float(th) * G.tocsc(), v)
    return v


def _joint_one(args):
    icsf, genmats, space, inivec, th0, lookup, maxiter = args
    from scipy.optimize import minimize
    b = np.array([overlap_with_lookup(s, lookup) for s in space])
    if not np.any(np.abs(b) > DEGENERATE_THRSH):
        return icsf, list(th0), 0.0, 0.0     # FCI has no weight on this CSF's space

    def neg_overlap2(theta):
        return -float(np.dot(b, apply_rotations(genmats, theta, inivec)) ** 2)

    th0 = np.asarray(th0, dtype=float)
    f0 = -neg_overlap2(th0)
    res = minimize(neg_overlap2, th0, method="BFGS", options=dict(maxiter=maxiter, gtol=1e-9))
    best = res.x if -res.fun >= f0 else th0
    return icsf, [float(t) for t in best], f0, max(-res.fun, f0)


def joint_optimize_thetas(list_CSF, list_list_ia, list_list_pair_ex_space,
                          list_list_genmat, list_sym_CSF_vec, thetas0, lookup,
                          nparal=1, verbose=True, maxiter=200):
    """Per-CSF theta vector maximising |<U(theta) Phi|FCI>|^2, U the pipeline's own.

    U is applied from the SAME generator matrices UCSFs_from_pair_amplitudes
    uses, so the product ordering and the signs are exactly the sampled
    ansatz's (apply_rotations).  Starting point: the raw ratio angles
    (thetas0).  Returns (list_list_theta, report) where report holds, per CSF,
    (icsf, overlap^2 at the ratio angles, overlap^2 at the optimum, n_params).

    |<.|FCI>|^2 is the overlap of the CSF's whole rotated state (all
    determinants), which is what sampling from that UCSF can reach.  A CSF
    whose pair-excitation space carries no FCI weight is returned unchanged.
    """
    jobs = []
    for icsf in range(len(list_CSF)):
        genmats = list_list_genmat[icsf]
        th0 = list(thetas0[icsf])
        if len(genmats) == 0 or len(th0) == 0:
            continue
        # main.py hands make_Uvec_full [[a] for a in list_sym_CSF_vec], and that
        # function starts from its [0] element -- i.e. list_sym_CSF_vec[icsf] itself.
        jobs.append((icsf, genmats, list_list_pair_ex_space[icsf],
                     np.asarray(list_sym_CSF_vec[icsf], dtype=float), th0, lookup, maxiter))
    if nparal > 1 and len(jobs) > 1:
        from joblib import Parallel, delayed
        results = Parallel(n_jobs=nparal, backend="loky")(delayed(_joint_one)(j) for j in jobs)
    else:
        results = [_joint_one(j) for j in jobs]

    out = [list(t) for t in thetas0]
    report = {}
    for icsf, best, f0, f1 in results:
        out[icsf] = best
        report[icsf] = (icsf, f0, f1, len(best))
    if verbose:
        moved = [r for r in report.values() if r[2] > 0.0]
        if moved:
            gain = np.array([r[2] - r[1] for r in moved])
            print(f"joint oracle: {len(moved)}/{len(list_CSF)} CSFs carry FCI weight; mean overlap^2 "
                  f"gain over ratio angles {gain.mean():.3e}, max {gain.max():.3e}")
    return out, list(report.values())


def joint_summary(report):
    """Scalars for theta_summary["oracle_joint"] (cached, printed on the [ORACLE] line).

    overlap^2 = |<U(theta) Phi|FCI>|^2 of one CSF's whole rotated state, summed over
    the CSFs that carry FCI weight; ``ratio`` = the atan2 angles, ``joint`` = optimum.
    """
    rows = [r for r in report if r[2] > 0.0]
    return {"n_csf_with_weight": len(rows),
            "sum_overlap2_ratio": float(sum(r[1] for r in rows)),
            "sum_overlap2_joint": float(sum(r[2] for r in rows)),
            "max_gain": float(max((r[2] - r[1] for r in rows), default=0.0))}
