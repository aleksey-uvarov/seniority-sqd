"""Compare HCI initialized from a closed-shell (Hartree-Fock) determinant vs. an
open-shell, antiferromagnetic (Neel) seed, for both PyCI and PySCF's selected-CI
implementations, on the Fe2S2 (10e,10o) active space.

Motivation: the Fe2S2 ground state is a strongly-correlated antiferromagnetic
singlet built mostly from a resonance between the two "spin-up on Fe1 /
spin-down on Fe2" Neel determinants -- a much better zeroth-order reference
than the closed-shell HF determinant HCI otherwise starts from. Seeding HCI
with a Neel determinant should let it reach a given accuracy with a smaller
selected-determinant space.

Seeds: 'hf'; 'af', the one Neel determinant alpha on Fe1, beta on Fe2
(aaaaabbbbb, the reference of Random-CR and of the fixed-sector angles; owner,
2026-12-23); 'af_pair', it and its spin-flipped partner (the 'af' seed before).

ORBITAL-TO-Fe-CENTER ASSUMPTION (read before trusting the open-shell results)
-------------------------------------------------------------------------
The open-shell seed assumes active orbitals 0-4 live on one Fe center and 5-9
on the other. This is NOT verified by orbital symmetry (Fe2S2 here runs with
symmetry off) -- it is inferred from hamiltonians/Fe2S2/FFP/fe2s210o10e_for_qsense.py:
  * active_pick = [2,3,4,5,6,13,14,15,16,17], i.e. two separate blocks of 5
    global MOs, which that script's own comments identify as the Fe-3d subset
    per Li & Chan's README (one block of 5 d-orbitals per Fe center).
  * CASSCF has no active<->active rotation freedom in this problem
    (internal_rotation=False, nvir=0) -- only active<->core (Fe3d<->S3p)
    mixing is possible -- so the native active-orbital order preserves
    active_pick's grouping unshuffled.
This holds for the CANONICAL fe2s2_10e10o_FCIDUMP unconditionally. The
with_orbital_rotations*/FCIDUMP variants apply a full, unconstrained
(45-parameter, every orbital pair free) active<->active rotation that CAN
mix across the two Fe blocks -- but empirically does not always do so.
Reconstructing each variant's actual 10x10 rotation matrix (from its saved
optimizer result, validated against the rotated FCIDUMP's H1) shows:
  * with_orbital_rotations_dmrg_ref/ (attempt5, DMRG bond-dim-100 cost):
    near block-diagonal in the {0-4}/{5-9} partition -- max cross-block
    |element| ~3e-3 vs ~0.85 in-block (cross-block norm ~0.0006% of total).
    FE1_ORBS/FE2_ORBS below remain valid here to ~1e-3: a single Slater
    determinant is exactly invariant (up to an overall phase) under any
    rotation that mixes occupied orbitals only among themselves within one
    spin channel, which is what a within-block rotation does -- it never
    turns an occupied orbital into a virtual one for either spin channel.
  * with_orbital_rotations/ (attempt4, FCI cost): substantially cross-mixed
    -- max cross-block |element| ~0.79, comparable to the largest in-block
    element (~0.75; cross-block norm ~23% of total). FE1_ORBS/FE2_ORBS
    below are NOT valid on this file -- re-derive the split before using
    the AF seed there.
Moral: "the parametrization allows cross-block mixing" is not the same
claim as "this particular converged rotation used it" -- check each new
rotated variant's own matrix before assuming either way.

PYSCF CAVEAT
------------
pyscf.hci (the standalone C-extension HCI package referenced in early sketches
of this comparison) is not installed in this environment and appears to be an
unmaintained, pre-pyscf-2.x extension -- `import pyscf.hci` fails here. This
module instead uses the HCI-like grower that ships inside pyscf itself,
`pyscf.fci.selected_ci.SelectedCI` (already used elsewhere in this repo, e.g.
main.py's split_spins path), which supports the same custom-seed-via-ci0
mechanism the sketch wanted. One structural difference to keep in mind when
comparing determinant counts: pyscf's SelectedCI keeps a RECTANGULAR product
space (every pair of its selected alpha and beta strings), unlike PyCI's
genuinely sparse determinant list -- so `num_dets` for the PySCF rows here
(na*nb) is an upper bound on the actually-relevant determinants, not a like-
for-like count against PyCI's.
"""
import itertools
from pathlib import Path

import numpy as np
import pandas as pd
import pyci
from pyscf import ao2mo, tools
from pyscf.fci import selected_ci as pyscf_sci
from pyscf.fci.selected_ci import SCIvector

REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_FCIDUMP = REPO_ROOT / "hamiltonians/Fe2S2/fe2s2_10e10o_FCIDUMP"
DEFAULT_OCCS = (5, 5)
DEFAULT_FE1_ORBS = tuple(range(0, 5))
DEFAULT_FE2_ORBS = tuple(range(5, 10))


def orbs_to_bits(orb_indices):
    bits = 0
    for i in orb_indices:
        bits |= (1 << i)
    return bits


def _as_sci_vector(coeffs, ci_strs):
    """Tag a coefficient array with its (alpha_strs, beta_strs) index, the way
    pyscf.fci.selected_ci needs for a custom ci0 seed."""
    civec = np.asarray(coeffs, dtype=float).view(SCIvector)
    civec._strs = ci_strs
    return civec


def af_seed_bits(fe1_orbs=DEFAULT_FE1_ORBS, fe2_orbs=DEFAULT_FE2_ORBS):
    """The two Ms=0 Neel determinants: alpha-up-on-Fe1/beta-up-on-Fe2, and its
    spin-flipped partner."""
    alpha_up, beta_dn = orbs_to_bits(fe1_orbs), orbs_to_bits(fe2_orbs)
    alpha_dn, beta_up = orbs_to_bits(fe2_orbs), orbs_to_bits(fe1_orbs)
    return alpha_up, beta_dn, alpha_dn, beta_up


def open_shell_seed_determinants(seed, fe1_orbs=DEFAULT_FE1_ORBS, fe2_orbs=DEFAULT_FE2_ORBS):
    """The (alpha, beta) bit strings of an open-shell seed: 'af' alpha on Fe1 and beta on Fe2; 'af_pair' also its spin flip."""
    alpha_up, beta_dn, alpha_dn, beta_up = af_seed_bits(fe1_orbs, fe2_orbs)
    if seed == "af":
        return [(alpha_up, beta_dn)]
    if seed == "af_pair":
        return [(alpha_up, beta_dn), (alpha_dn, beta_up)]
    raise ValueError(f"unknown open-shell seed {seed!r}, expected 'af' or 'af_pair'")


def add_seed(wfn, seed, fe1_orbs=DEFAULT_FE1_ORBS, fe2_orbs=DEFAULT_FE2_ORBS):
    """Add the seed space to an empty PyCI wavefunction: the HF determinant ('hf') or the open-shell seed's determinants."""
    if seed == "hf":
        wfn.add_hartreefock_det()
        return
    if seed not in ("af", "af_pair"):
        raise ValueError(f"unknown seed {seed!r}, expected 'hf', 'af' or 'af_pair'")
    assert len(fe1_orbs) == wfn.nocc_up == wfn.nocc_dn == len(fe2_orbs), (
        "AF seed needs occs[0] == occs[1] == len(fe1_orbs) == len(fe2_orbs)")
    for alpha, beta in open_shell_seed_determinants(seed, fe1_orbs, fe2_orbs):
        wfn.add_det([alpha, beta])


# ---------------------------------------------------------------------------
# PyCI
# ---------------------------------------------------------------------------

def run_pyci_hci(fcidump_path, occs, eps, seed="hf", fe1_orbs=DEFAULT_FE1_ORBS,
                  fe2_orbs=DEFAULT_FE2_ORBS, tol=1.0e-9):
    """Grow a determinant space with pyci.add_hci, seeded from the closed-shell
    HF determinant ('hf') or an open-shell AF seed ('af', 'af_pair'; add_seed).
    Returns a DataFrame with the (num_dets, energy) trajectory, one row per
    growth iteration (row 0 = the seed space, before any HCI selection).
    """
    return grow_pyci_hci(fcidump_path, occs, eps, seed, fe1_orbs, fe2_orbs, tol)[0]


def grow_pyci_hci(fcidump_path, occs, eps, seed="hf", fe1_orbs=DEFAULT_FE1_ORBS,
                  fe2_orbs=DEFAULT_FE2_ORBS, tol=1.0e-9):
    """run_pyci_hci's trajectory, with the converged wavefunction (its
    determinants) and ground-state vector."""
    ham = pyci.hamiltonian(str(fcidump_path))
    wfn = pyci.fullci_wfn(ham.nbasis, *occs)
    add_seed(wfn, seed, fe1_orbs, fe2_orbs)

    op = pyci.sparse_op(ham, wfn)
    e_vals, e_vecs = op.solve(n=1, tol=tol)

    sizes = [len(wfn)]
    energies = [e_vals[0]]
    dets_added = 1
    while dets_added:
        dets_added = pyci.add_hci(ham, wfn, e_vecs[0], eps=eps)
        op.update(ham, wfn)
        e_vals, e_vecs = op.solve(n=1, tol=tol)
        sizes.append(len(wfn))
        energies.append(e_vals[0])

    return pd.DataFrame({"num_dets": sizes, "energy": energies}), wfn, e_vecs[0]


def spin_complete_pyci(wfn, done):
    """Add to ``wfn`` every determinant with the spatial occupation (closed and open shells) and the alpha count of one of its
    determinants, as utilcsf.spin_complete_determinant_list does for main.py; the occupation patterns in ``done`` are skipped and
    the new ones recorded."""
    dets = wfn.to_det_array()[:, :, 0]
    for a, b in zip(dets[:, 0].tolist(), dets[:, 1].tolist()):
        closed, open_shells = a & b, a ^ b
        if (closed, open_shells) in done:
            continue
        done.add((closed, open_shells))
        bits = [p for p in range(wfn.nbasis) if open_shells >> p & 1]
        for combo in itertools.combinations(bits, wfn.nocc_up - bin(closed).count("1")):
            up = sum(1 << p for p in combo)
            wfn.add_det(np.array([[closed | up], [closed | (open_shells & ~up)]], dtype=np.uint64))


def grow_pyci_hci_singlet(fcidump_path, occs, eps, seed="hf", fe1_orbs=DEFAULT_FE1_ORBS,
                          fe2_orbs=DEFAULT_FE2_ORBS, tol=1.0e-9):
    """grow_pyci_hci with main.py's spin targeting (--enforce_spin_symmetry) at every iteration (owner, 2026-11-23: HCI with
    and without the singlet enforced): the determinant set is spin completed (spin_complete_pyci) and solved for its lowest
    singlet (main.py's utils_sample_reallocation_optimized.ground_state(..., total_spin=0): the lowest root of H + S^2), and
    pyci.add_hci selects with that singlet vector. Stops when an iteration adds nothing; the dimension is the completed one.
    Checked in the session of 2026-11-23 (scratchpad hci_singlet/): where the completed set's lowest root is a singlet the
    energies agree to 2e-13 Ha."""
    from utils_sample_reallocation_optimized import ground_state
    ham = pyci.hamiltonian(str(fcidump_path))
    wfn = pyci.fullci_wfn(ham.nbasis, *occs)
    add_seed(wfn, seed, fe1_orbs, fe2_orbs)
    done = set()
    spin_complete_pyci(wfn, done)
    op = pyci.sparse_op(ham, wfn)
    energy, vector = ground_state(op, wfn, ham.ecore, tol=tol, total_spin=0)
    sizes, energies = [len(wfn)], [energy]
    while True:
        before = len(wfn)
        pyci.add_hci(ham, wfn, vector, eps=eps)
        spin_complete_pyci(wfn, done)
        if len(wfn) == before:
            break
        op.update(ham, wfn)
        start = np.concatenate([vector, np.zeros(len(wfn) - before)])        # warm start, as main.py's rounds
        energy, vector = ground_state(op, wfn, ham.ecore, tol=tol, total_spin=0, c0=start)
        sizes.append(len(wfn))
        energies.append(energy)
    return pd.DataFrame({"num_dets": sizes, "energy": energies}), wfn, vector


def grow_pyci_hci_spin_completed(fcidump_path, occs, eps, seed="hf", fe1_orbs=DEFAULT_FE1_ORBS,
                                 fe2_orbs=DEFAULT_FE2_ORBS, tol=1.0e-9):
    """grow_pyci_hci with the determinant set spin completed (spin_complete_pyci) after every pyci.add_hci (owner, 2026-12-11): the
    selection sees the completed set. The solve is PyCI's lowest root of any spin, as grow_pyci_hci, not the singlet of
    grow_pyci_hci_singlet. Stops when an iteration adds nothing; the dimension is the completed one. Compared with completing the
    plain set afterwards, the sets are 20-25 % smaller at equal eps on [2Fe-2S] and the same on N2 10o
    (experiments/determinant_set_comparison_2026-12-10/in_loop_spin_completion_check.py)."""
    ham = pyci.hamiltonian(str(fcidump_path))
    wfn = pyci.fullci_wfn(ham.nbasis, *occs)
    add_seed(wfn, seed, fe1_orbs, fe2_orbs)
    done = set()
    spin_complete_pyci(wfn, done)
    op = pyci.sparse_op(ham, wfn)
    e_vals, e_vecs = op.solve(n=1, tol=tol)
    sizes, energies = [len(wfn)], [e_vals[0]]
    while True:
        before = len(wfn)
        pyci.add_hci(ham, wfn, e_vecs[0], eps=eps)
        spin_complete_pyci(wfn, done)
        if len(wfn) == before:
            break
        op.update(ham, wfn)
        e_vals, e_vecs = op.solve(n=1, tol=tol)
        sizes.append(len(wfn))
        energies.append(e_vals[0])
    return pd.DataFrame({"num_dets": sizes, "energy": energies}), wfn, e_vecs[0]


def run_pyci_hci_convergence_curve(fcidump_path, occs, eps_list, seed="hf",
                                    fe1_orbs=DEFAULT_FE1_ORBS, fe2_orbs=DEFAULT_FE2_ORBS,
                                    tol=1.0e-9):
    """Run run_pyci_hci to convergence at each eps in eps_list, keeping only
    the converged (final-iteration) point from each run -- not the full
    per-iteration trajectory.

    Returns
    -------
    pd.DataFrame
        Columns: ['eps', 'num_sds', 'energy'], one row per eps, sorted by
        descending eps (ascending num_sds), so consecutive rows trace out a
        dimension-vs-eps convergence curve.
    """
    rows = []
    for eps in eps_list:
        traj = run_pyci_hci(fcidump_path, occs, eps, seed=seed,
                             fe1_orbs=fe1_orbs, fe2_orbs=fe2_orbs, tol=tol)
        rows.append({
            "eps": eps,
            "num_sds": traj["num_dets"].iloc[-1],
            "energy": traj["energy"].iloc[-1],
        })
    return pd.DataFrame(rows).sort_values("eps", ascending=False).reset_index(drop=True)


def fci_reference(fcidump_path, occs, tol=1.0e-12):
    ham = pyci.hamiltonian(str(fcidump_path))
    wfn = pyci.fullci_wfn(ham.nbasis, *occs)
    wfn.add_all_dets()
    op = pyci.sparse_op(ham, wfn)
    e_vals, _ = op.solve(n=1, tol=tol)
    return e_vals[0]


# ---------------------------------------------------------------------------
# PySCF (pyscf.fci.selected_ci -- see PYSCF CAVEAT in the module docstring)
# ---------------------------------------------------------------------------

def af_seed_pyscf(fe1_orbs=DEFAULT_FE1_ORBS, fe2_orbs=DEFAULT_FE2_ORBS, seed="af"):
    dets = open_shell_seed_determinants(seed, fe1_orbs, fe2_orbs)
    strs_a = np.array([alpha for alpha, _ in dets])
    strs_b = np.array([beta for _, beta in dets])
    coeffs = np.eye(len(dets)) / np.sqrt(len(dets))   # each alpha string with its own beta string only
    return _as_sci_vector(coeffs, (strs_a, strs_b))


def run_pyscf_hci(fcidump_path, occs, eps, seed="hf", fe1_orbs=DEFAULT_FE1_ORBS,
                   fe2_orbs=DEFAULT_FE2_ORBS):
    """Grow a selected-CI space with pyscf.fci.selected_ci.SelectedCI, seeded
    from either PySCF's own default (closed-shell HF-like growth, 'hf') or an
    open-shell AF seed via a custom ci0 ('af', 'af_pair'). Returns a DataFrame with
    the (num_dets, energy) trajectory -- num_dets = na*nb, the full selected
    alpha x beta product space (see PYSCF CAVEAT above) -- and the final
    converged energy.

    The trajectory is recovered by lightly wrapping myci.eig (the Davidson
    solve kernel_float_space calls once per growth cycle) to record its
    result; this does not change any of the growth/selection logic.
    """
    fcidump_data = tools.fcidump.read(str(fcidump_path))
    norb = fcidump_data["NORB"]
    h1e = fcidump_data["H1"]
    eri = ao2mo.restore(1, fcidump_data["H2"], norb)
    ecore = fcidump_data["ECORE"]

    if seed == "hf":
        ci0 = None
    elif seed in ("af", "af_pair"):
        assert len(fe1_orbs) == occs[0] == occs[1] == len(fe2_orbs), (
            "AF seed needs occs[0] == occs[1] == len(fe1_orbs) == len(fe2_orbs)")
        ci0 = af_seed_pyscf(fe1_orbs, fe2_orbs, seed)
    else:
        raise ValueError(f"unknown seed {seed!r}, expected 'hf', 'af' or 'af_pair'")

    myci = pyscf_sci.SelectedCI()
    myci.select_cutoff = eps
    myci.ci_coeff_cutoff = eps

    trajectory = []
    orig_eig = myci.eig

    def eig_tracked(*args, **kwargs):
        e, c = orig_eig(*args, **kwargs)
        na, nb = len(myci._strs[0]), len(myci._strs[1])
        e_val = e[0] if isinstance(e, (list, np.ndarray)) else e
        trajectory.append((na * nb, float(e_val) + ecore))
        return e, c

    myci.eig = eig_tracked

    e_final, _ = myci.kernel(h1e, eri, norb, occs, ci0=ci0, ecore=ecore)

    return pd.DataFrame(trajectory, columns=["num_dets", "energy"]), float(e_final)


# ---------------------------------------------------------------------------
# Comparison driver
# ---------------------------------------------------------------------------

def compare_all(fcidump_path=DEFAULT_FCIDUMP, occs=DEFAULT_OCCS, eps=1e-4,
                 fe1_orbs=DEFAULT_FE1_ORBS, fe2_orbs=DEFAULT_FE2_ORBS,
                 fci_energy=None, verbose=True):
    """Run all four (solver, seed) combinations at a single eps and return
    (summary_df, trajectories) where trajectories maps
    '<solver>_<seed>' -> DataFrame(num_dets, energy)."""
    if fci_energy is None:
        fci_energy = fci_reference(fcidump_path, occs)
    if verbose:
        print(f"FCI reference energy: {fci_energy:.10f} Ha")

    trajectories = {}
    rows = []

    for seed in ("hf", "af"):
        traj = run_pyci_hci(fcidump_path, occs, eps, seed=seed,
                             fe1_orbs=fe1_orbs, fe2_orbs=fe2_orbs)
        trajectories[f"pyci_{seed}"] = traj
        rows.append({
            "solver": "pyci", "seed": seed, "eps": eps,
            "final_num_dets": int(traj["num_dets"].iloc[-1]),
            "final_energy": float(traj["energy"].iloc[-1]),
            "error_vs_fci": float(traj["energy"].iloc[-1] - fci_energy),
        })
        if verbose:
            r = rows[-1]
            print(f"PyCI  seed={seed:>2}  E={r['final_energy']:.10f}  "
                  f"err={r['error_vs_fci']:+.2e}  ndets={r['final_num_dets']}")

    for seed in ("hf", "af"):
        traj, e_final = run_pyscf_hci(fcidump_path, occs, eps, seed=seed,
                                       fe1_orbs=fe1_orbs, fe2_orbs=fe2_orbs)
        trajectories[f"pyscf_{seed}"] = traj
        rows.append({
            "solver": "pyscf", "seed": seed, "eps": eps,
            "final_num_dets": int(traj["num_dets"].iloc[-1]),
            "final_energy": e_final,
            "error_vs_fci": float(e_final - fci_energy),
        })
        if verbose:
            r = rows[-1]
            print(f"PySCF seed={seed:>2}  E={r['final_energy']:.10f}  "
                  f"err={r['error_vs_fci']:+.2e}  ndets={r['final_num_dets']}")

    summary = pd.DataFrame(rows)
    return summary, trajectories, fci_energy


def plot_comparison(trajectories, fci_energy, save_path=None):
    import matplotlib.pyplot as plt

    styles = {
        "pyci_hf":   dict(color="tab:blue",   marker="o", ls="-",  label="PyCI, closed-shell (HF) seed"),
        "pyci_af":   dict(color="tab:blue",   marker="o", ls="--", label="PyCI, open-shell (AF) seed"),
        "pyscf_hf":  dict(color="tab:orange", marker="s", ls="-",  label="PySCF, closed-shell (HF) seed"),
        "pyscf_af":  dict(color="tab:orange", marker="s", ls="--", label="PySCF, open-shell (AF) seed"),
    }

    fig, ax = plt.subplots(figsize=(6, 5))
    for key, traj in trajectories.items():
        err = np.abs(traj["energy"].to_numpy() - fci_energy)
        err = np.maximum(err, 1e-14)  # keep strictly positive for log scale
        ax.loglog(traj["num_dets"], err, **styles[key])
    ax.axhline(1.6e-3, linestyle=":", color="red", label="chemical accuracy")
    ax.set_xlabel("Number of determinants (na*nb for PySCF, see module docstring)")
    ax.set_ylabel("|E - E_FCI| (Ha)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    if save_path is not None:
        fig.savefig(save_path, dpi=150)
    return fig, ax


if __name__ == "__main__":
    summary, trajectories, fci_energy = compare_all(eps=1e-3)
    print()
    print(summary.to_string(index=False))
    out_path = REPO_ROOT / "experiments" / "fe2s2_hci_seed_comparison.png"
    plot_comparison(trajectories, fci_energy, save_path=out_path)
    print(f"\nSaved convergence plot to {out_path}")
