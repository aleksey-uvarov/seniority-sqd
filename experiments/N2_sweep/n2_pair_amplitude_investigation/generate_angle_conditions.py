"""
generate_angle_conditions.py
============================

Compute the per-(CSF, i, a) rotation angle theta for several angle "conditions"
(MP2, EN, EN-CSF before/after the 2026-09-24 psi_ref fix, ...) on the SAME set of
sampled CSFs and selected pairs, and write each as a csf_pair_selection CSV in
exactly the schema main.py's --export_pair_amplitudes produces
(main.write_csf_pair_selection). Output is therefore readable by
visualize_pair_amplitudes_n2.py and compare_angle_conditions.py alike.

Why this exists
---------------
main.py only exports these tables on a UCSF-cache MISS, from one code version,
for one pair_amplitude_source at a time. Comparing angle schemes (and the same
scheme before/after a bug fix) that way means juggling warm-up dirs and cache
invalidation. This script computes every condition directly from utilcsf /
per_csf_thetas -- the same functions main.py calls -- without importing main.py
(so no pyci/sqd needed), and stamps provenance into a manifest next to the CSVs.

What is shared across conditions (so differences are ONLY the angle rule)
-------------------------------------------------------------------------
* Sampled CSFs: utilcsf.generate_CASCI_space(..., l_pair_ex=False,
  l_single_spin_coupling=True), seniorities 0,2,4,6 -- main.py's CSFs() call.
* Pair pool: utilcsf.prepare_grouped_ia_pair_amplitudes("mp2", ...) with
  mp2_ampld_thrsh=0.0, grouped with l_no_groupping=True -- what main.py uses for
  mp2 and en-csf. (The `en` condition uses its own, smaller EN pool, exactly as
  main.py does for pair_amplitude_source="en"; its row set is therefore a subset.)
* Pair selection: utilcsf.select_ia_pairs_for_CSF_E0_with_sym_CSF with the
  arguments UCSFs_from_pair_amplitudes passes (Ethrsh=0.0, no axial symmetry).

Conditions
----------
mp2             theta = MP2 pool amplitude <aa|ii>/(e_i - e_a), shared per (i,a).
                Orbital energies from the FCIDUMP's _mo_energy.npy sidecar (what
                main.py's default orbene_source="auto" resolves to). Degenerate
                pairs are hard-set to pi/4 (l_no_sym=True), as in main.py.
en              theta = EN pool amplitude relative to the closed-shell Aufbau
                determinant (utilcsf.build_closed_shell_onvec), shared per (i,a).
en_csf          per_csf_thetas.compute_per_csf_thetas at the CURRENT code
                (psi_ref, donor table and sampled CSFs all l_pair_ex=False /
                l_single_spin_coupling=True, commit d5f0eabf onward).
en_csf_prefix   Same code, with the two generate_CASCI_space calls inside
                per_csf_thetas forced back to their pre-d5f0eabf flags: psi_ref
                searched with l_pair_ex=True / l_single_spin_coupling=False, donor
                table with l_pair_ex=True / l_single_spin_coupling=True. Reproduces
                the tier counts of the sweeps run before the fix (N2 1.10 A:
                direct 32 / donor 3158 / discarded 285).
en_selfref      EXPLORATORY, not in main.py: every CSF is its own reference.
                theta = arctan(<Phi^(ia)|H|Phi> / (E_Phi - E_Phi^(ia))), i.e. the
                first-order EN coefficient of Phi^(ia) in Phi's own perturbed
                state. Phi^(ia) uses per_csf_thetas.csf_pair_excitation, so the
                phase convention matches exp(theta T_ia). No global psi_ref.
zero            theta = 0 for every selected pair (no rotation). Baseline.
en_csf_hfdet    EN-CSF with psi_ref = the literal Aufbau HF determinant from the deprecated
                per_csf_thetas.build_hf_reference_state (main.py --theta_ref_hf). Same HF
                determinant as en_csf's psi_ref, but psi_ref is not matched to the sampled HF
                CSF, so its OWN pairs go through the donor tier (clipped to pi/4) instead of the
                raw self-reference c2 that en_csf uses.
en_csf_selfrow_rule_*
                EN-CSF with a different angle for psi_ref's OWN pairs (main.py --theta_selfref_rule;
                en_csf itself is rule "cap"): _raw = c2 (raw everywhere; _raw_seedcap = raw direct rows, capped donor seeding = what the code did
                before the cap patch, i.e. SQD arm A), _mp2 = the MP2 pool amplitude, _e0_* =
                arctan(V/(E_est - E_Phi')) with E_est = E_Phi + MP2 pair energies of the HF CSF's
                own pairs (_hf_mp2), E_FCI (_fci, DIAGNOSTIC), E_FCI + 0.1 / + 0.3 Ha (_fci_plus_*,
                sensitivity scan); _mp2_seedcap applies mp2 to the direct rows only and keeps the cap in
                the donor seeding. All other rows differ from en_csf only through the donor entries
                that psi_ref seeds.
oracle_raw      ORACLE, not a method: theta = atan2(c2 sign(c1), |c1|) with c1 = <Phi|FCI>,
oracle_cap      c2 = <Phi^(ia)|FCI> from the spin-pure singlet FCI ground state (see
oracle_joint    oracle_fci_angles.py). _cap clips |theta| to pi/4; _joint maximises
                |<U(theta) Phi|FCI>|^2 over each CSF's whole theta vector for the pipeline's own
                product of rotations, starting from _raw. Same rows as the other conditions.

Usage
-----
From the repo root:

    python experiments/N2_sweep/n2_pair_amplitude_investigation/generate_angle_conditions.py \
        --orbitals saddle stable --conditions mp2 en en_csf en_csf_prefix en_selfref zero

    # check the generator against main.py's own exports before trusting it:
    python .../generate_angle_conditions.py --orbitals saddle --validate

Output: angle_conditions/<orbitals>/<condition>/<orbitals>_<mol>_<condition>.csv
        angle_conditions/<orbitals>/<condition>/manifest_<mol>.json
Nothing existing is overwritten except files this script itself wrote before.
"""

from __future__ import annotations

import argparse
import contextlib
import csv
import glob
import hashlib
import io
import json
import os
import subprocess
import sys
import time
from typing import Dict, List, Tuple

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, REPO)

import pyscf.tools.fcidump  # noqa: E402
import utilcsf as u  # noqa: E402
import per_csf_thetas as pct  # noqa: E402
import oracle_fci_angles as oracle  # noqa: E402
from fcidump_orbene import fcidump_to_utilcsf  # noqa: E402

HAM_ROOT = os.path.join(REPO, "hamiltonians", "N2_at_different_stretch_distances", "10o")
ORBITAL_SETS = {
    # RHF as converged by make_fcidump_and_ccsd.py before the stability repair:
    # an internal-instability saddle point at 1.50 and 2.50 A.
    "saddle": os.path.join(HAM_ROOT, "minimal_examples_no_cheating_orbenes"),
    # Same geometries after following the internal instability to a stable RHF
    # (see <mol>_scf_provenance.json: e_tot vs e_tot_unrepaired).
    "stable": os.path.join(HAM_ROOT, "minimal_example_no_cheating_orbenes_ensure_local_HF_stability"),
}
GEOMETRIES = ["n2_1_10", "n2_1_50", "n2_2_50"]
SENIORITIES = [0, 2, 4, 6]
# condition -> (theta_selfref_rule, --theta_selfref_e0 spec, seed_only_old)
SELFROW_RULE_CONDITIONS = {
    "en_csf_selfrow_rule_raw":              ("raw", None, False),
    "en_csf_selfrow_rule_raw_seedcap":      ("raw", None, True),   # = the pre-cap code = SQD arm A
    "en_csf_selfrow_rule_mp2":              ("mp2", None, False),
    "en_csf_selfrow_rule_mp2_seedcap":      ("mp2", None, True),
    "en_csf_selfrow_rule_e0_hf_mp2":        ("e0", "hf_mp2", False),
    "en_csf_selfrow_rule_e0_fci":           ("e0", "fci", False),
    "en_csf_selfrow_rule_e0_fci_plus_0p1":  ("e0", "fci+0.1", False),
    "en_csf_selfrow_rule_e0_fci_plus_0p3":  ("e0", "fci+0.3", False),
}
ALL_CONDITIONS = ["mp2", "en", "en_csf", "en_csf_prefix", "en_selfref", "zero",
                  "en_csf_hfdet", "oracle_raw", "oracle_cap", "oracle_joint"]
SELFROW_CONDITIONS = list(SELFROW_RULE_CONDITIONS)     # opt-in: not in the default --conditions
OUT_ROOT = os.path.join(HERE, "angle_conditions")

# main.write_csf_pair_selection's header, verbatim.
CSV_HEADER = ["seniority", "i", "a", "theta",
              "c1", "c1_reason", "c2", "c2_reason", "tier",
              "E_csf", "E_csf_ia", "H_ref_csf", "H_ref_csf_ia",
              "occ_csf", "occ_csf_ia",
              "pair_amplitude_source", "theta_ref_seniority"]


# ----------------------------------------------------------------------------
# Small helpers
# ----------------------------------------------------------------------------

@contextlib.contextmanager
def quiet():
    """utilcsf prints a lot; keep stdout for this script's own progress lines."""
    with contextlib.redirect_stdout(io.StringIO()):
        yield


def git_state() -> Dict[str, str]:
    def run(*cmd):
        try:
            return subprocess.check_output(cmd, cwd=REPO, stderr=subprocess.DEVNULL).decode().strip()
        except Exception:
            return "unavailable"
    return {"commit": run("git", "rev-parse", "--short", "HEAD"),
            "per_csf_thetas_dirty": run("git", "status", "--porcelain", "per_csf_thetas.py") or "clean"}


def file_sha(path: str) -> str:
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()[:12]


@contextlib.contextmanager
def forced_casci_flags(l_pair_ex: bool, l_single_spin_coupling: bool):
    """Temporarily force both flags on every utilcsf.generate_CASCI_space call.

    Used only for en_csf_prefix, to reproduce per_csf_thetas' pre-d5f0eabf
    behaviour with today's code instead of keeping a second copy of the module.
    Restored on exit even if the body raises.
    """
    orig = u.generate_CASCI_space

    def patched(*args, **kwargs):
        kwargs["l_pair_ex"] = l_pair_ex
        kwargs["l_single_spin_coupling"] = l_single_spin_coupling
        return orig(*args, **kwargs)

    u.generate_CASCI_space = patched
    try:
        yield
    finally:
        u.generate_CASCI_space = orig


# ----------------------------------------------------------------------------
# System setup shared by every condition
# ----------------------------------------------------------------------------

class System:
    """Integrals, sampled CSFs, pair pool and selected pairs for one geometry."""

    def __init__(self, fcidump_path: str, nparal: int = 1):
        self.fcidump_path = fcidump_path
        dump = pyscf.tools.fcidump.read(fcidump_path, verbose=0)
        sidecar = fcidump_path + "_mo_energy.npy"
        with quiet():
            (self.Enuc, h1, g2, self.orbene, self.nelec) = fcidump_to_utilcsf(
                dump, mo_energy_file=sidecar if os.path.exists(sidecar) else None)
        self.orbene_source = "sidecar" if os.path.exists(sidecar) else "diag_h1"
        self.obt = u.obt_phys_spatial_to_spin(h1)
        self.tbt = u.tbt_phys_spatial_to_spin(g2)
        self.norb = h1.shape[0]
        self.actmo_start, self.actmo_end = 0, self.norb - 1
        self.nparal = nparal

        with quiet():
            self.list_CSF, self.list_SOMO_DMO = u.generate_CASCI_space(
                self.norb, self.nelec, self.norb, self.nelec, 0, list(SENIORITIES),
                l_pair_ex=False, l_single_spin_coupling=True)
        self._selection_cache = {}
        self._fci = None
        self._exact_full = None

    def fci(self):
        """(E_fci, interleaved-gauge FCI lookup) of the spin-pure singlet ground state."""
        if self._fci is None:
            f = oracle.solve_singlet_fci(self.fcidump_path)
            self._fci = (f["E"], oracle.fci_lookup_interleaved(f["civec"], f["norb"], f["nelec"]))
        return self._fci

    def exact_full(self):
        """(list_list_pair_ex_space, list_list_ia, list_list_genmat, list_sym_CSF_vec) from the
        real selection function -- needed by oracle_joint, which optimises U built from the genmats."""
        if self._exact_full is None:
            ampld, pairs = self.pool("mp2")
            with quiet():
                _g_ampld, g_pairs, _g_ecorr = u.group_mp2_amplitudes(
                    list(ampld), [list(p) for p in pairs], [0.0] * len(ampld), l_no_groupping=True)
                self._exact_full = u.select_ia_pairs_for_CSF_E0_with_sym_CSF(
                    self.list_CSF, self.list_SOMO_DMO, g_pairs, self.Enuc, self.obt, self.tbt,
                    True, self.actmo_start, self.actmo_end, False, list_sym_sign=[], Ethrsh=0.0,
                    list_mo_exclud=[], nparal=self.nparal, debug=False)
        return self._exact_full

    def pool(self, source: str) -> Tuple[List[float], List[List[int]]]:
        """Sorted (amplitude, pair) pool, as prepare_grouped_ia_pair_amplitudes builds it."""
        onvec_ref = u.build_closed_shell_onvec(self.norb, self.nelec) if source == "en" else None
        with quiet():
            ampld, pairs, _ecorr = u.prepare_grouped_ia_pair_amplitudes(
                source, self.actmo_start, self.actmo_end, self.Enuc, self.obt, self.tbt,
                self.orbene, onvec_ref, 0.0, list(range(self.actmo_start, self.actmo_end + 1)))
        return list(ampld), [list(p) for p in pairs]

    def pool_full(self, source: str):
        """(ampld, pairs, Ecorr): pool() plus the per-pair MP2 energies, aligned and sorted alike."""
        onvec_ref = u.build_closed_shell_onvec(self.norb, self.nelec) if source == "en" else None
        with quiet():
            ampld, pairs, ecorr = u.prepare_grouped_ia_pair_amplitudes(
                source, self.actmo_start, self.actmo_end, self.Enuc, self.obt, self.tbt,
                self.orbene, onvec_ref, 0.0, list(range(self.actmo_start, self.actmo_end + 1)))
        return list(ampld), [list(p) for p in pairs], list(ecorr)

    def selection(self, source: str, exact: bool = False):
        """list_list_ia as UCSFs_from_pair_amplitudes computes it.

        UCSFs_from_pair_amplitudes calls select_ia_pairs_for_CSF_E0_with_sym_CSF
        with l_include_ia_in_CAS=True. For a pair with both orbitals inside the
        active space that flag keeps the pair whenever it yields an excited CSF,
        whatever the energy improvement; the improvement only sets the ORDER of
        the pairs. When every pool pair is active-active (true for these
        full-space 10o10e FCIDUMPs), the selection is therefore exactly "pairs
        where i is doubly occupied and a is empty in this CSF", which is what the
        fast path below computes. The row order differs from main.py's; rows are
        keyed by (occ_csf, i, a) everywhere downstream, and --validate checks the
        row SET against main.py's own exports. exact=True (or any pair leaving
        the active space) runs the real, much slower selection function instead.
        """
        pool_source = "en" if source == "en" else "mp2"
        if pool_source not in self._selection_cache:
            ampld, pairs = self.pool(pool_source)
            lookup = dict(zip(map(tuple, pairs), ampld))
            all_active = all(self.actmo_start <= i and a <= self.actmo_end for i, a in pairs)
            if all_active and not exact:
                list_list_ia = []
                for CSF in self.list_CSF:
                    occ = pct.csf_spatial_occupation(CSF)
                    list_list_ia.append([[[i, a]] for i, a in pairs if pct.pair_is_applicable(occ, i, a)])
            else:
                with quiet():
                    _g_ampld, g_pairs, _g_ecorr = u.group_mp2_amplitudes(
                        list(ampld), [list(p) for p in pairs], [0.0] * len(ampld), l_no_groupping=True)
                    _ex, list_list_ia, _genmat, _sym = u.select_ia_pairs_for_CSF_E0_with_sym_CSF(
                        self.list_CSF, self.list_SOMO_DMO, g_pairs, self.Enuc, self.obt, self.tbt,
                        True, self.actmo_start, self.actmo_end, False, list_sym_sign=[], Ethrsh=0.0,
                        list_mo_exclud=[], nparal=self.nparal, debug=False)
            self._selection_cache[pool_source] = (list_list_ia, lookup)
        return self._selection_cache[pool_source]


# ----------------------------------------------------------------------------
# Row builders
# ----------------------------------------------------------------------------

def _pool_rows(sysm: System, list_list_ia, theta_of_pair, tier: str):
    """Rows for sources with one shared angle per (i,a) (mp2, en, zero).

    Mirrors main._pad_selection_rows: only seniority/i/a/theta/tier/occ strings
    are filled.
    """
    rows = []
    for CSF, groups in zip(sysm.list_CSF, list_list_ia):
        occ = pct.csf_spatial_occupation(CSF)
        sen = pct.seniority_of_occupation(occ)
        occ_csf = pct.occ_string(occ)
        for group in groups:
            i, a = group[0]
            if pct.pair_is_applicable(occ, i, a):
                occ_ia = occ.copy(); occ_ia[i], occ_ia[a] = 0, 2
                occ_csf_ia = pct.occ_string(occ_ia)
            else:
                occ_csf_ia = None
            rows.append((sen, i, a, float(theta_of_pair(i, a)), None, None, None, None, tier,
                         None, None, None, None, occ_csf, occ_csf_ia))
    return rows


def _resolve_e0_spec(sysm: System, spec: str, psi_ref, info):
    """--theta_selfref_e0 spec -> number. `fci+<x>` (generator only) = E_FCI + x Ha, passed on as value:<E>."""
    if spec.startswith("fci+"):
        spec = f"value:{sysm.fci()[0] + float(spec[4:])!r}"
    _amp, pairs, ecorr = sysm.pool_full("mp2")
    return pct.resolve_selfref_e0_estimate(spec, psi_ref=psi_ref, E_ref=info["E_ref"], pool_pairs=pairs,
                                           pool_ecorr=ecorr, e_fci=sysm.fci()[0] if spec == "fci" else None)


def _en_csf_rows(sysm: System, prefix: bool, selfrow=None):
    """selfrow = (theta_selfref_rule, e0 spec or None, seed_only_old) or None for the default (cap)."""
    list_list_ia, pool_lookup = sysm.selection("mp2")
    n, ne = sysm.norb, sysm.nelec
    psi_flags = (True, False) if prefix else None
    donor_flags = (True, True) if prefix else None

    ctx = forced_casci_flags(*psi_flags) if psi_flags else contextlib.nullcontext()
    with ctx, quiet():
        psi_ref, info = pct.build_seniority_reference_state(
            n, ne, sysm.actmo_start, sysm.actmo_end, 0, sysm.Enuc, sysm.obt, sysm.tbt,
            nparal=sysm.nparal, verbose=False)
    kw, extra_rule = {}, {}
    if selfrow is not None:
        rule, e0_spec, seed_old = selfrow
        e0 = _resolve_e0_spec(sysm, e0_spec, psi_ref, info) if rule == "e0" else None
        kw = dict(theta_selfref_rule=rule, theta_selfref_e0_estimate=e0,
                  theta_selfref_seed_rule="cap" if seed_old else None)
        extra_rule = {"theta_selfref_rule": rule, "theta_selfref_e0": e0_spec,
                      "theta_selfref_e0_estimate": e0, "theta_selfref_rule_seed_only_old": seed_old,
                      "E_ref": info["E_ref"], "E_fci": sysm.fci()[0]}
    ctx = forced_casci_flags(*donor_flags) if donor_flags else contextlib.nullcontext()
    with ctx, quiet():
        _thetas, summary, rows = pct.compute_per_csf_thetas(
            sysm.list_CSF, list_list_ia, psi_ref, info, sysm.Enuc, sysm.obt, sysm.tbt,
            n, ne, sysm.actmo_start, sysm.actmo_end, pool_lookup,
            nparal=sysm.nparal, want_rows=True, verbose=False, **kw)
    extra = {"psi_ref_occ": pct.occ_string(pct.csf_spatial_occupation(psi_ref)),
             "theta_summary": summary, **extra_rule}
    return rows, extra


def _en_csf_hfdet_rows(sysm: System):
    import warnings
    list_list_ia, pool_lookup = sysm.selection("mp2")
    n, ne = sysm.norb, sysm.nelec
    with quiet(), warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        psi_ref, info = pct.build_hf_reference_state(
            n, ne, sysm.actmo_start, sysm.actmo_end, sysm.Enuc, sysm.obt, sysm.tbt, verbose=False)
        _t, summary, rows = pct.compute_per_csf_thetas(
            sysm.list_CSF, list_list_ia, psi_ref, info, sysm.Enuc, sysm.obt, sysm.tbt,
            n, ne, sysm.actmo_start, sysm.actmo_end, pool_lookup,
            nparal=sysm.nparal, want_rows=True, verbose=False)
    return rows, {"psi_ref_occ": pct.occ_string(pct.csf_spatial_occupation(psi_ref)),
                  "theta_summary": summary}


def _oracle_rows(sysm: System, variant: str):
    E_fci, lookup = sysm.fci()
    if variant == "joint":
        space, list_list_ia, genmat, symvec = sysm.exact_full()
        ll, summary, rows = oracle.compute_oracle_thetas(
            sysm.list_CSF, list_list_ia, lookup, "joint", E_fci, nparal=sysm.nparal, want_rows=True,
            verbose=False)
        ll, report = oracle.joint_optimize_thetas(
            sysm.list_CSF, list_list_ia, space, genmat, symvec, ll, lookup,
            nparal=sysm.nparal, verbose=False)
        summary["oracle_joint"] = oracle.joint_summary(report)
        flat = [t for th in ll for t in th]
        rows = [r[:3] + (t,) + r[4:9] + r[9:] for r, t in zip(rows, flat)]
    else:
        list_list_ia, _ = sysm.selection("mp2")
        _ll, summary, rows = oracle.compute_oracle_thetas(
            sysm.list_CSF, list_list_ia, lookup, variant, E_fci, nparal=sysm.nparal,
            want_rows=True, verbose=False)
    # tier: "oracle" if the final theta is nonzero, else "oracle-degenerate"
    rows = [r[:8] + (oracle.TIER_ORACLE if r[3] != 0.0 else oracle.TIER_ORACLE_ZERO,) + r[9:] for r in rows]
    return rows, {"E_fci": E_fci, "oracle_summary": summary}


def _selfref_rows(sysm: System):
    list_list_ia, _ = sysm.selection("mp2")
    rows, eps = [], pct.THETA_COEF_THRSH
    for CSF, groups in zip(sysm.list_CSF, list_list_ia):
        occ = pct.csf_spatial_occupation(CSF)
        sen = pct.seniority_of_occupation(occ)
        E_phi = u.Helm_between_CSFs(sysm.Enuc, sysm.obt, sysm.tbt, CSF, CSF)
        for group in groups:
            i, a = group[0]
            X = pct.csf_pair_excitation(CSF, i, a) if pct.pair_is_applicable(occ, i, a) else None
            if X is None:
                rows.append((sen, i, a, 0.0, None, None, 0.0, "not applicable", "discarded",
                             E_phi, None, None, None, pct.occ_string(occ), None))
                continue
            E_x = u.Helm_between_CSFs(sysm.Enuc, sysm.obt, sysm.tbt, X, X)
            H_x = u.Helm_between_CSFs(sysm.Enuc, sysm.obt, sysm.tbt, X, CSF)
            c = pct._safe_ratio(H_x, E_phi - E_x)
            reason = pct._zero_reason(H_x, E_phi, E_x, "csf_ia not connected")
            rows.append((sen, i, a, float(np.arctan(c)), None, None, c, reason,
                         "direct" if abs(c) > eps else "discarded",
                         E_phi, E_x, None, H_x, pct.occ_string(occ),
                         pct.occ_string(pct.csf_spatial_occupation(X))))
    return rows


def build_condition(sysm: System, cond: str):
    """(rows, pair_amplitude_source label, theta_ref_seniority, extra manifest info)."""
    if cond == "mp2":
        list_list_ia, lookup = sysm.selection("mp2")
        return _pool_rows(sysm, list_list_ia, lambda i, a: lookup[(i, a)], "pool"), "mp2", None, {}
    if cond == "en":
        list_list_ia, lookup = sysm.selection("en")
        return _pool_rows(sysm, list_list_ia, lambda i, a: lookup[(i, a)], "pool"), "en", None, {}
    if cond == "zero":
        list_list_ia, _ = sysm.selection("mp2")
        return _pool_rows(sysm, list_list_ia, lambda i, a: 0.0, "zero"), "zero", None, {}
    if cond in ("en_csf", "en_csf_prefix"):
        rows, extra = _en_csf_rows(sysm, prefix=(cond == "en_csf_prefix"))
        return rows, "en-csf", 0, extra
    if cond in SELFROW_RULE_CONDITIONS:
        rows, extra = _en_csf_rows(sysm, prefix=False, selfrow=SELFROW_RULE_CONDITIONS[cond])
        return rows, "en-csf", 0, extra
    if cond == "en_selfref":
        return _selfref_rows(sysm), "en-selfref", None, {}
    if cond == "en_csf_hfdet":
        rows, extra = _en_csf_hfdet_rows(sysm)
        return rows, "en-csf", "hf", extra
    if cond.startswith("oracle_"):
        rows, extra = _oracle_rows(sysm, cond.split("_", 1)[1])
        return rows, "oracle-fci-" + cond.split("_", 1)[1], None, extra
    raise ValueError(f"unknown condition {cond!r}")


def write_rows(path: str, rows, source: str, tref) -> None:
    """Same formatting as main.write_csf_pair_selection."""
    g = lambda v: "" if v is None else f"{v:.15g}"
    s = lambda v: "" if v is None else v
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(CSV_HEADER)
        for (sen, i, a, theta, c1, c1r, c2, c2r, tier, E, Eia, H, Hia, occ, occia) in rows:
            w.writerow([sen, i, a, g(theta), g(c1), s(c1r), g(c2), s(c2r), tier,
                        g(E), g(Eia), g(H), g(Hia), s(occ), s(occia), source,
                        "" if tref is None else tref])


# ----------------------------------------------------------------------------
# Validation against main.py's own exports
# ----------------------------------------------------------------------------

WARMUP = os.path.join(HERE, "..", "_cache_warmup")
REFERENCE_EXPORTS = {
    # (orbitals, condition) -> glob template for a main.py --export_pair_amplitudes CSV
    ("saddle", "mp2"): "HF_orbitals_{mol}/Results_*/csf_pair_selection_*ampmp2*.csv",
    ("saddle", "en_csf"): "HF_orbitals_en_csf_sen0_ref_{mol}/Results_*/csf_pair_selection_*ampen-csf*.csv",
    ("stable", "en_csf"): "stable_HF_orbitals_en_csf_sen0_ref_{mol}/Results_*/csf_pair_selection_*ampen-csf*.csv",
}


def _keyed(rows_or_path, occ_by_index=None):
    """{(occ_csf, i, a): (theta, tier)} from generated rows or an exported CSV.

    Exports written before occ_csf existed (e.g. the 2026-09-22 MP2 warm-up)
    carry a run-local csf_index instead; it indexes main.py's CSFs() list, which
    is generated in the same order as System.list_CSF, so occ_by_index maps it.
    """
    if isinstance(rows_or_path, str):
        with open(rows_or_path) as f:
            out = {}
            for r in csv.DictReader(f):
                occ = r.get("occ_csf") or occ_by_index[int(r["csf_index"])]
                out[(occ, int(r["i"]), int(r["a"]))] = (float(r["theta"]), r["tier"])
            return out
    return {(r[13], int(r[1]), int(r[2])): (float(r[3]), r[8]) for r in rows_or_path}


def validate(orbitals: str, cond: str, mol: str, rows, sysm: "System") -> str:
    tmpl = REFERENCE_EXPORTS.get((orbitals, cond))
    if tmpl is None:
        return "no main.py export to validate against"
    hits = sorted(glob.glob(os.path.join(WARMUP, tmpl.format(mol=mol))))
    if not hits:
        return "main.py export missing (cache hit at warm-up time?)"
    occ_by_index = [pct.occ_string(pct.csf_spatial_occupation(c)) for c in sysm.list_CSF]
    ref, new = _keyed(hits[-1], occ_by_index), _keyed(rows)
    if set(ref) != set(new):
        return f"ROW SET MISMATCH: {len(set(ref) ^ set(new))} keys differ"
    dth = max(abs(ref[k][0] - new[k][0]) for k in ref)
    ntier = sum(ref[k][1] != new[k][1] for k in ref)
    ok = dth < 1e-10 and ntier == 0
    return f"{'OK' if ok else 'MISMATCH'}: {len(ref)} rows, max|dtheta|={dth:.1e}, tier mismatches={ntier}"


# ----------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--orbitals", nargs="+", default=["saddle", "stable"], choices=list(ORBITAL_SETS))
    ap.add_argument("--geometries", nargs="+", default=GEOMETRIES)
    ap.add_argument("--conditions", nargs="+", default=ALL_CONDITIONS, choices=ALL_CONDITIONS + SELFROW_CONDITIONS)
    ap.add_argument("--validate", action="store_true",
                    help="compare against main.py's own exports where they exist")
    ap.add_argument("--nparal", type=int, default=1)
    args = ap.parse_args()

    git = git_state()
    for orb in args.orbitals:
        for mol in args.geometries:
            dump = os.path.join(ORBITAL_SETS[orb], f"{mol}_ccpvdz_10o10e_FCIDUMP")
            if not os.path.exists(dump):
                print(f"[skip] {orb}/{mol}: {dump} not found")
                continue
            t0 = time.time()
            sysm = System(dump, nparal=args.nparal)
            print(f"[{orb}/{mol}] {len(sysm.list_CSF)} sampled CSFs, orbene={sysm.orbene_source} "
                  f"({time.time() - t0:.0f}s setup)", flush=True)
            for cond in args.conditions:
                t1 = time.time()
                try:
                    rows, source, tref, extra = build_condition(sysm, cond)
                except ValueError as err:
                    if cond not in SELFROW_RULE_CONDITIONS:
                        raise
                    # the rule's own guards (E_est not below E_Phi', theta outside (-pi/2, pi/2)):
                    # record the refusal, do not write a CSV, keep going
                    print(f"  {cond:14s} REFUSED: {err}", flush=True)
                    out_dir = os.path.join(OUT_ROOT, orb, cond)
                    os.makedirs(out_dir, exist_ok=True)
                    with open(os.path.join(out_dir, f"manifest_{mol}.json"), "w") as f:
                        json.dump({"condition": cond, "orbitals": orb, "geometry": mol,
                                   "refused": str(err), "git": git}, f, indent=2)
                    continue
                out_dir = os.path.join(OUT_ROOT, orb, cond)
                os.makedirs(out_dir, exist_ok=True)
                # self-describing, so the files stay unambiguous once uploaded flat / out of their folders
                # (same naming in compare_angle_conditions.load)
                csv_path = os.path.join(out_dir, f"{orb}_{mol}_{cond}.csv")
                write_rows(csv_path, rows, source, tref)
                tiers = {}
                for r in rows:
                    tiers[r[8]] = tiers.get(r[8], 0) + 1
                manifest = {
                    "condition": cond, "orbitals": orb, "geometry": mol,
                    "fcidump": os.path.relpath(dump, REPO), "fcidump_sha256_12": file_sha(dump),
                    "orbene_source": sysm.orbene_source, "seniorities": SENIORITIES,
                    "n_rows": len(rows), "tiers": tiers, "git": git,
                    "generated": time.strftime("%Y-%m-%dT%H:%M:%S"), **extra,
                }
                if args.validate:
                    manifest["validation"] = validate(orb, cond, mol, rows, sysm)
                with open(os.path.join(out_dir, f"manifest_{mol}.json"), "w") as f:
                    json.dump(manifest, f, indent=2, default=str)
                msg = f"  {cond:14s} rows={len(rows):5d} tiers={tiers} ({time.time() - t1:.0f}s)"
                if args.validate:
                    msg += f"  validation: {manifest['validation']}"
                print(msg, flush=True)


if __name__ == "__main__":
    main()
