"""Validate the oracle-FCI angles (oracle_fci_angles.py) BEFORE any SQD run.

Step-3 checks of the oracle-angles experiment, on the N2 10o10e frames the
en-csf baseline uses:

  a) |<HF CSF|FCI>|            reproduce 0.9677 (1.10 A) / ~0.0020 (2.50 A)
  b) sum_c |<c|FCI>|^2 over ALL singlet CSFs of each seniority sector
                              == P(Omega) from the determinant weights, to 1e-8
                              (phase/ordering test).  Negative control: the same
                              sum WITHOUT the interleaved-gauge fix.
  c) for every (sampled CSF, single applicable pair): the oracle theta is the
     argmax over t of |<U(t) Phi|FCI>| with U(t) built by the pipeline's own UCSF
     code (sign test).
  d) toy: FCI := U(t) Phi for known t -> the oracle recovers t.

Usage: python study_amplitudes/oracle_fci_validation.py [n2_1_10 n2_2_50 ...]
"""
import json
import os
import sys
import time

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, ROOT)

import oracle_fci_angles as O   # noqa: E402
import per_csf_thetas as P      # noqa: E402
import utilcsf as U             # noqa: E402

_HAM_ROOT = os.path.join(ROOT, "hamiltonians/N2_at_different_stretch_distances/10o")
FRAMES = {"saddle": "minimal_examples_no_cheating_orbenes",
          "stable": "minimal_example_no_cheating_orbenes_ensure_local_HF_stability"}
HAM = os.path.join(_HAM_ROOT, FRAMES["saddle"])     # set by main(frame)
EXPECTED_E = {"n2_1_10": -109.048232, "n2_2_50": -108.757034}
EXPECTED_HF_OVERLAP = {"n2_1_10": 0.9677, "n2_2_50": 0.0020}
QUOTED_P = {"n2_2_50": {0: 0.410, 2: 0.274, 4: 0.314}}


def sector_csfs(norb, nelec, sen, all_placements, all_couplings):
    csfs, _ = U.generate_CASCI_space(norb, nelec, norb, nelec, 0, [sen],
                                     l_pair_ex=all_placements,
                                     l_single_spin_coupling=not all_couplings, debug=False)
    return csfs


def det_seniority_weights(civec, norb, nelec):
    import pyscf.fci.cistring as cs
    na, nb = nelec
    strs_a, strs_b = cs.make_strings(range(norb), na), cs.make_strings(range(norb), nb)
    w = np.zeros(norb + 1)
    for ia, a in enumerate(strs_a):
        for ib, b in enumerate(strs_b):
            c = civec[ia, ib]
            if c != 0.0:
                w[bin(int(a) ^ int(b)).count("1")] += c * c
    return w


def main(mols, frame="saddle"):
    global HAM
    HAM = os.path.join(_HAM_ROOT, FRAMES[frame])
    results = {}
    for mol in mols:
        t0 = time.time()
        path = os.path.join(HAM, f"{mol}_ccpvdz_10o10e_FCIDUMP")
        # The quoted energies / overlaps / P(Omega) are for the saddle-frame active space. The stable
        # frame is a DIFFERENT 10o/10e problem (its 10 active orbitals span another subspace of the
        # 28 MOs), so it has its own FCI energy and nothing to compare against.
        exp_e = EXPECTED_E.get(mol) if frame == "saddle" else None
        fci = O.solve_singlet_fci(path, expected_energy=exp_e)
        norb, nelec_ab = fci["norb"], fci["nelec"]
        nelec = sum(nelec_ab)
        lookup = O.fci_lookup_interleaved(fci["civec"], norb, nelec_ab)
        # negative control: FCI amplitudes WITHOUT the D gauge
        import pyscf.fci.cistring as cs
        sa = cs.make_strings(range(norb), nelec_ab[0]); sb = cs.make_strings(range(norb), nelec_ab[1])
        lookup_nogauge = {(int(a), int(b)): float(fci["civec"][ia, ib])
                          for ia, a in enumerate(sa) for ib, b in enumerate(sb)}
        out = dict(E_fci=fci["E"], S2=fci["ss"], roots=fci["roots"])
        print(f"\n=== {mol}: E_FCI = {fci['E']:.8f}  <S^2> = {fci['ss']:.2e}   "
              f"(roots: {[(round(e, 6), round(s, 2)) for e, s in fci['roots']]})")

        # (a) HF / reference-CSF overlaps -----------------------------------
        # Three different "sen0 reference" determinants exist at stretched geometries:
        #  * Aufbau HF (orbitals 0..nocc-1 doubly occupied);
        #  * the lowest-DIAGONAL-energy sen0 CSF over ALL placements (l_pair_ex=True) -- what
        #    notebooks/on_picking_a_good_reference_state used, source of the 0.0017/0.0020 figure;
        #  * psi_ref of the CURRENT pipeline (--theta_ref_seniority 0), which searches only the
        #    sampled space (l_pair_ex=False: one canonical placement) and so returns Aufbau HF.
        from main import load_molecular_data
        _, Enuc, obt, tbt, _orbene, _nel, _ = load_molecular_data(path, orbene_source="diag_h1")
        sen0 = sector_csfs(norb, nelec, 0, True, True)
        occ_of = lambda c: P.occ_string(P.csf_spatial_occupation(c))
        aufbau = "2" * (nelec // 2) + "0" * (norb - nelec // 2)
        hf = next(c for c in sen0 if occ_of(c) == aufbau)
        e_diag = [U.Helm_between_CSFs(Enuc, obt, tbt, c, c) for c in sen0]
        lowest_all = sen0[int(np.argmin(e_diag))]
        pipe_ref, pipe_info = P.build_seniority_reference_state(
            norb, nelec, 0, norb - 1, 0, Enuc, obt, tbt, nparal=1, verbose=False)
        ov_hf = O.overlap_with_lookup(hf, lookup)
        ov_low = O.overlap_with_lookup(lowest_all, lookup)
        ov_pipe = O.overlap_with_lookup(pipe_ref, lookup)
        out.update(hf_overlap=abs(ov_hf), lowest_diag_all_placements_overlap=abs(ov_low),
                   lowest_diag_all_placements_occ=occ_of(lowest_all), pipeline_psi_ref_overlap=abs(ov_pipe),
                   pipeline_psi_ref_occ=occ_of(pipe_ref), pipeline_psi_ref_E=pipe_info["E_ref"])
        exp = EXPECTED_HF_OVERLAP.get(mol) if frame == "saddle" else None
        print(f"(a) Aufbau HF {aufbau}: |<HF|FCI>| = {abs(ov_hf):.6f} "
              f"(E_diag {U.Helm_between_CSFs(Enuc, obt, tbt, hf, hf):.6f})")
        print(f"    lowest-diag sen0 CSF over ALL placements {occ_of(lowest_all)} "
              f"(E_diag {min(e_diag):.6f}): |<c|FCI>| = {abs(ov_low):.6f}   expected {exp}   "
              f"{'n/a' if exp is None else ('PASS' if abs(abs(ov_low) - exp) < 6e-4 else 'CHECK')}")
        print(f"    psi_ref of the current pipeline (build_seniority_reference_state, sen 0) "
              f"{occ_of(pipe_ref)} (E {pipe_info['E_ref']:.6f}): |<psi_ref|FCI>| = {abs(ov_pipe):.6f}")

        # (b) sector sums --------------------------------------------------
        weights = det_seniority_weights(fci["civec"], norb, nelec_ab)
        out["sector"] = {}
        tot, tot_ng = 0.0, 0.0
        for sen in range(0, min(nelec, norb) + 1, 2):
            csfs = sector_csfs(norb, nelec, sen, True, True)
            s = sum(O.overlap_with_lookup(c, lookup) ** 2 for c in csfs)
            s_ng = sum(O.overlap_with_lookup(c, lookup_nogauge) ** 2 for c in csfs)
            p = float(weights[sen])
            tot += s; tot_ng += s_ng
            out["sector"][sen] = dict(n_csfs=len(csfs), csf_sum=s, det_weight=p,
                                      no_gauge_sum=s_ng)
            q = QUOTED_P.get(mol, {}).get(sen) if frame == "saddle" else None
            print(f"(b) Omega={sen:2d}: {len(csfs):5d} CSFs  sum|<c|FCI>|^2 = {s:.10f}  "
                  f"P(det weights) = {p:.10f}  diff {abs(s - p):.1e}  "
                  f"{'PASS' if abs(s - p) < 1e-8 else 'FAIL'}"
                  + (f"   quoted {q}" if q is not None else "")
                  + f"   [no-gauge control: {s_ng:.6f}]")
        print(f"(b) total over sectors = {tot:.10f} (with gauge)   {tot_ng:.6f} (no gauge control)")
        out["sector_total"] = tot

        # (c) sign test: oracle theta == argmax_t |<U(t)Phi|FCI>| ------------
        # exactly the CSFs main.py samples with --max_seniority 6: canonical DMO
        # placement, one (first) coupling per SOMO set
        sampled = []
        for sen in (0, 2, 4, 6):
            sampled += U.generate_CASCI_space(norb, nelec, norb, nelec, 0, [sen], l_pair_ex=False,
                                              l_single_spin_coupling=True, debug=False)[0]
        from scipy.optimize import minimize_scalar
        n_pairs, worst, worst_struct, worst_sign, n_skip = 0, 0.0, 0.0, 0.0, 0
        ts = np.linspace(-0.5 * np.pi + 1e-3, 0.5 * np.pi - 1e-3, 4001)
        for CSF in sampled:
            occ = P.csf_spatial_occupation(CSF)
            c1 = O.overlap_with_lookup(CSF, lookup)
            for i in range(norb):
                for a in range(i + 1, norb):
                    if not P.pair_is_applicable(occ, i, a):
                        continue
                    exc = O.pair_excited_state(CSF, i, a)
                    if exc is None:
                        continue
                    c2 = O.overlap_with_lookup(exc, lookup)
                    if abs(c1) < 1e-6 or abs(c2) < 1e-6:
                        n_skip += 1          # argmax ill-conditioned; counted, not tested
                        continue
                    n_pairs += 1
                    # structure: pipeline's U(0.3) Phi == cos Phi + sin Phi^(ia)
                    U03, *_ = U.prepare_UCSF_for_one_CSF(CSF, [[[i, a]]], [0.3], False)
                    worst_struct = max(worst_struct, abs(
                        O.overlap_with_lookup(U03, lookup) - (np.cos(0.3) * c1 + np.sin(0.3) * c2)))
                    f = lambda t: -abs(np.cos(t) * c1 + np.sin(t) * c2)
                    t0_ = ts[np.argmin([f(t) for t in ts])]
                    # bounded search around the grid optimum (Brent's bracket needs f(xb) < f(xa), f(xc),
                    # which fails on the flat tops of |cos t c1 + sin t c2| when c1 or c2 is tiny)
                    res = minimize_scalar(f, bounds=(t0_ - 2e-3, t0_ + 2e-3), method="bounded",
                                          options=dict(xatol=1e-13))
                    theta = O.theta_from_overlaps(c1, c2)
                    worst = max(worst, abs(res.x - theta))
        print(f"(c) {n_pairs} (CSF,pair) with |c1|,|c2|>1e-6 ({n_skip} skipped, ill-conditioned): "
              f"max |argmax_t - theta_oracle| = {worst:.2e}  "
              f"{'PASS' if worst < 1e-6 else 'FAIL'};  max |<U(0.3)Phi|FCI> - (cos c1 + sin c2)| = "
              f"{worst_struct:.1e}  {'PASS' if worst_struct < 1e-10 else 'FAIL'}")
        out["sign_test"] = dict(n=n_pairs, skipped=n_skip, max_argmax_err=worst,
                                max_structure_err=worst_struct)

        # (d) toy ----------------------------------------------------------
        worst_toy, n_toy = 0.0, 0
        for CSF in sampled[:60]:
            occ = P.csf_spatial_occupation(CSF)
            for i in range(norb):
                for a in range(i + 1, norb):
                    if not P.pair_is_applicable(occ, i, a):
                        continue
                    for t in (-1.2, -0.4, 0.1, 0.9, 1.4):
                        state, *_ = U.prepare_UCSF_for_one_CSF(CSF, [[[i, a]]], [t], False)
                        toy = {O._det_key(d): float(c) for d, c in zip(state[0], state[2])}
                        c1t = O.overlap_with_lookup(CSF, toy)
                        exc = O.pair_excited_state(CSF, i, a)
                        c2t = O.overlap_with_lookup(exc, toy)
                        worst_toy = max(worst_toy, abs(O.theta_from_overlaps(c1t, c2t) - t))
                        n_toy += 1
                    break
                else:
                    continue
                break
        print(f"(d) toy FCI = U(t) Phi: {n_toy} cases, max |theta_oracle - t| = {worst_toy:.2e}  "
              f"{'PASS' if worst_toy < 1e-10 else 'FAIL'}")
        out["toy_max_err"] = worst_toy
        out["seconds"] = time.time() - t0
        results[mol] = out
    return results


if __name__ == "__main__":
    args = sys.argv[1:]
    frame = "saddle"
    if "--frame" in args:
        k = args.index("--frame"); frame = args[k + 1]; del args[k:k + 2]
    mols = args or ["n2_1_10", "n2_2_50"]
    res = main(mols, frame)
    tag = "" if frame == "saddle" else "_stable"
    out_path = os.path.join(ROOT, "study_amplitudes", f"oracle_fci_validation_results{tag}.json")
    with open(out_path, "w") as fh:
        json.dump(res, fh, indent=1, default=float)
    print("\nwrote", out_path)
