"""Phase 0, part B: EN-CSF angles referenced to the round-1 psi_0 instead of the closed-shell HF determinant, shot-free.

For one geometry and one total budget N:
  1. Round 1 of a seed-{0} run: sample the seniority-0 UCSF (cached, HF-referenced) with N/3 shots, diagonalize the distinct
     determinants (PyCI, as the pipeline does): psi_0, E_0.
  2. sigma = H psi_0 on the whole determinant space (PySCF, same alpha-then-beta convention as PyCI); r(d) = sigma(d) * D_d in
     the interleaved convention of the CSF coefficients (D_d = pyci_to_interleaved_phase). <psi_0|H|X> = sum_d c^X_d r(d).
  3. per_csf_thetas.compute_per_csf_thetas with psi_ref := psi_0, E_ref := E_0, ref_sen = 0 (psi_0 is pure seniority 0), the
     <psi_ref|H|X> calls served by step 2 instead of Helm_between_CSFs, and no self-seeding of the donor table (psi_0 is not a
     sampled CSF, so there is no self-reference row). Seniority-0 CSFs keep their HF angles (the seed state is not rebuilt).
  4. make_Uvec_full with the new angles; compare with the cached (HF-referenced) UCSFs on the states and shots of the stored
     D_res > 1e-6 exact-PT run at budget N (replicate 1):
       unreachable FCI weight (p = 0 in an admitted state), expected FCI weight captured with those shots,
       and the variational energy (HF frame, no rotation) of Monte Carlo samples drawn with those shots.
--validate-hf: run step 3 with psi_ref := the HF determinant through the same residual path and compare with the angles
main.py's own Helm path gave (part A); this checks the conventions end to end.

usage: phase0_psi0_angles.py <code_dir> <fcidump> <pairsel.pkl> <hf.pkl> <cache_dir> <ucsf_key> <fci.npz> <ucsf_states.csv>
                      <shots_total> <seed> <out.json> [--validate-hf] [--tight-tol]
"""


def main():
    import sys, os, time, json, pickle, itertools
    argv = [a for a in sys.argv[1:] if not a.startswith("--")]
    flags = {a for a in sys.argv[1:] if a.startswith("--")}
    (code_dir, fcidump, pairsel_pkl, hf_pkl, cache_dir, ucsf_key, fci_npz, ucsf_states_csv, shots_total, seed, out_json) = argv
    shots_total, seed = int(shots_total), int(seed)
    sys.path.insert(0, code_dir); os.chdir(code_dir)
    import numpy as np, pandas as pd, pyci
    from pyscf import fci as pyscf_fci
    from pyscf.fci import cistring
    from pyscf.tools import fcidump as pyscf_fcidump
    import utilcsf, per_csf_thetas
    from utilcsf import make_Uvec_full
    from utils_sample_reallocation_optimized import pyci_to_interleaved_phase

    T = {}
    P = pickle.load(open(pairsel_pkl, "rb")); HF = pickle.load(open(hf_pkl, "rb"))
    list_CSF, list_list_ia = P["list_CSF"], P["list_list_ia"]
    norb, nelec = P["n_spatialmo"], P["nelec"]; nel = nelec // 2
    strs = cistring.make_strings(range(norb), nel); na = len(strs)
    addr = np.full(1 << norb, -1, dtype=np.int64); addr[strs] = np.arange(na)
    pw = 1 << np.arange(norb)


    def onvecs_to_index(onv):
        onv = np.asarray(onv) > 0.5
        return addr[onv[:, 0::2] @ pw] * na + addr[onv[:, 1::2] @ pw]


    # cached (HF-referenced) UCSFs
    dets_c = np.load(f"{cache_dir}/{ucsf_key}/dets.npy"); coeffs_c = np.load(f"{cache_dir}/{ucsf_key}/coeffs.npy")
    offsets = json.load(open(f"{cache_dir}/{ucsf_key}/manifest.json"))["offsets"]
    idx_c = onvecs_to_index(dets_c)
    seniority_of_state = [int((np.asarray(c[0][0])[0::2] != np.asarray(c[0][0])[1::2]).sum()) for c in list_CSF]

    # --- step 1: round-1 psi_0 -------------------------------------------------------------------------------------------
    rng = np.random.default_rng(seed)
    ham = pyci.hamiltonian(fcidump)
    tol = 1e-12 if "--tight-tol" in flags else 1e-8
    t = time.perf_counter()
    if "--validate-hf" in flags:
        hf_onv = np.zeros(2 * norb); hf_onv[:nelec] = 1.0
        bag_onv = hf_onv[None, :]; psi_pyci = np.array([1.0])
        E0 = float(HF["psi_ref_info"]["E_ref"])
    else:
        sl = slice(offsets[0], offsets[1]); p0 = coeffs_c[sl] ** 2; p0 /= p0.sum()
        n1 = -(-shots_total // 3)
        counts = rng.multinomial(n1, p0)
        bag_onv = dets_c[sl][counts > 0]
        wfn = pyci.fullci_wfn(ham.nbasis, nel, nel)
        for o in bag_onv:
            wfn.add_det(np.array([[int((o[0::2] > .5) @ pw)], [int((o[1::2] > .5) @ pw)]], dtype=np.uint64))
        occ = wfn.to_occ_array()  # PyCI's own order
        op = pyci.sparse_op(ham, wfn); e, v = op.solve(n=1, tol=tol)
        E0, psi_pyci = float(e[0]), v[0]
        # reorder bag_onv to PyCI's order
        bag_onv = np.zeros((len(wfn), 2 * norb))
        for k in range(len(wfn)):
            for i in occ[k][0]: bag_onv[k, 2 * i] = 1
            for i in occ[k][1]: bag_onv[k, 2 * i + 1] = 1
    T["round1_bag_and_solve"] = time.perf_counter() - t
    bag_idx = onvecs_to_index(bag_onv)

    # --- step 2: sigma = H psi_0 over the whole space (PySCF) -----------------------------------------------------------
    t = time.perf_counter()
    d = pyscf_fcidump.read(fcidump)
    h2e = pyscf_fci.direct_spin1.absorb_h1e(d["H1"], d["H2"], norb, (nel, nel), 0.5)
    psi_full = np.zeros(na * na); psi_full[bag_idx] = psi_pyci
    sigma = pyscf_fci.direct_spin1.contract_2e(h2e, psi_full.reshape(na, na), norb, (nel, nel)).reshape(-1)
    E0_check = float(psi_full @ sigma) + d["ECORE"]
    T["sigma"] = time.perf_counter() - t
    in_bag = np.zeros(na * na, bool); in_bag[bag_idx] = True
    print(f"bag {len(bag_idx)} dets, E0 {E0:.10f}, <psi|H|psi> via PySCF {E0_check:.10f} (diff {E0 - E0_check:.1e})", flush=True)

    # psi_0 in the CSF format of per_csf_thetas, interleaved convention
    D_bag = pyci_to_interleaved_phase(bag_onv)
    psi_ref = [list(bag_onv), [int("".join(str(int(x)) for x in o), 2) for o in bag_onv], D_bag * psi_pyci]
    residual_calls = {"n": 0, "in_bag": 0}


    def residual_coupling(ket):
        onv = np.asarray(ket[0]); k = onvecs_to_index(onv)
        residual_calls["n"] += 1
        if in_bag[k].any():
            residual_calls["in_bag"] += 1
        r = sigma[k] * (1.0 if os.environ.get("NEGATIVE_CONTROL_NO_PHASE") == "1" else pyci_to_interleaved_phase(onv))
        return float(np.dot(np.asarray(ket[2], dtype=float), r))


    orig_helm = utilcsf.Helm_between_CSFs
    diag_memo = {}


    def helm_patched(Enuc, obt, tbt, bra, ket, lrdm=False):
        if bra is ket:
            key = tuple(int(x) for x in ket[1])
            if key not in diag_memo:
                diag_memo[key] = orig_helm(Enuc, obt, tbt, bra, ket)
            return diag_memo[key]
        if bra is psi_ref:
            return residual_coupling(ket) + (d["ECORE"] * 0.0)
        return orig_helm(Enuc, obt, tbt, bra, ket, lrdm) if lrdm else orig_helm(Enuc, obt, tbt, bra, ket)


    class _UProxy:
        def __getattr__(self, name):
            return helm_patched if name == "Helm_between_CSFs" else getattr(utilcsf, name)


    per_csf_thetas._u = _UProxy()
    if os.environ.get("THETA_COEF_THRSH"):
        per_csf_thetas.THETA_COEF_THRSH = float(os.environ["THETA_COEF_THRSH"])
    if "--validate-hf" not in flags:
        per_csf_thetas._seed_donor_table_with_psi_ref = lambda *a, **k: 0
    memo_path = pairsel_pkl.replace(".pkl", "_diag_memo.pkl")
    if os.path.isfile(memo_path):
        diag_memo.update(pickle.load(open(memo_path, "rb")))

    # --- step 3: angles -------------------------------------------------------------------------------------------------
    t = time.perf_counter()
    fd = P  # integrals for the diagonal CSF energies (same as part A)
    import main as M
    _, Enuc, obt, tbt, _, _, _ = M.load_molecular_data(fcidump, orbene_source="sidecar")
    pool_lookup = {tuple(p): a for p, a in zip(P["sorted_ia"], P["sorted_ampld"])}
    ref_info = {"ref_sen": 0, "ref_ncsf": 1, "ref_ndets": len(bag_idx), "E_ref": E0}
    thetas, summary, rows = per_csf_thetas.compute_per_csf_thetas(
        list_CSF=list_CSF, list_list_ia=list_list_ia, psi_ref=psi_ref, ref_info=ref_info, Enuc=Enuc, obt=obt, tbt=tbt,
        n_spatialmo=norb, nelec=nelec, actmo_start=0, actmo_end=norb - 1, pool_lookup=pool_lookup, nparal=1, want_rows=True,
        verbose=False)
    T["thetas"] = time.perf_counter() - t
    pickle.dump(diag_memo, open(memo_path, "wb"), protocol=pickle.HIGHEST_PROTOCOL)
    print(f"thetas {T['thetas']:.0f} s, residual calls {residual_calls}, summary {summary}", flush=True)

    res = {"geometry": os.path.basename(fcidump), "shots_total": shots_total, "seed": seed, "tol": tol,
           "bag_dets": int(len(bag_idx)), "E0": E0, "E0_pyscf_check_diff": E0 - E0_check, "summary_psi0": summary,
           "summary_hf": HF["summary"], "timings": T}
    flat_new = np.array([t_ for lst in thetas for t_ in lst]); flat_hf = np.array([t_ for lst in HF["thetas"] for t_ in lst])
    if "--validate-hf" in flags:
        diff = np.abs(flat_new - flat_hf)
        tiers_new = [r[8] if isinstance(r, (list, tuple)) else r["tier"] for r in rows]
        res["validate_hf"] = dict(max_abs_dtheta=float(diff.max()), n_rows=int(len(diff)), n_dtheta_gt_1e_10=int((diff > 1e-10).sum()),
                                  n_dtheta_gt_1e_3=int((diff > 1e-3).sum()), summary_equal=summary == HF["summary"])
        print(json.dumps(res["validate_hf"]), flush=True)
        json.dump(res, open(out_json, "w"), indent=1, default=str); return

    # seniority-0 states keep the HF angles (the seed state is not rebuilt)
    if os.environ.get("CAP_QUARTER_PI") == "1":   # the pi/4 cap on every rebuilt angle
        thetas = [[float(np.sign(t) * min(abs(t), np.pi / 4)) for t in row] for row in thetas]
    thetas = [HF["thetas"][k] if seniority_of_state[k] == 0 else thetas[k] for k in range(len(thetas))]
    pickle.dump(dict(thetas=thetas, rows=rows, summary=summary, E0=E0, bag_idx=bag_idx),
                open(out_json.replace(".json", "_thetas.pkl"), "wb"), protocol=pickle.HIGHEST_PROTOCOL)

    # --- step 4: rebuild the UCSFs and compare ---------------------------------------------------------------------------
    t = time.perf_counter()
    _, __, _, list_list_U = make_Uvec_full(list_list_ia, thetas, False, P["list_list_genmat"], P["start_end"],
                                           [[a] for a in P["sym_CSF_vec"]], P["pair_ex_space"], debug=False)
    new_ucsfs = [u for item in list_list_U for u in item]
    T["make_Uvec_full"] = time.perf_counter() - t
    assert len(new_ucsfs) == len(offsets) - 1
    same_support = all(np.array_equal(onvecs_to_index(np.asarray(u[0])), idx_c[offsets[k]:offsets[k + 1]])
                       for k, u in enumerate(new_ucsfs))
    coeffs_n = np.concatenate([np.asarray(u[2], dtype=float) for u in new_ucsfs])
    res["same_support_as_cache"] = bool(same_support)

    z = np.load(fci_npz); w = z["civec"].reshape(-1) ** 2; E_fci = json.loads(str(z["meta"]))["energy"]
    st = pd.read_csv(ucsf_states_csv)
    admitted = st["first_active_round"].notna().to_numpy(); shots = st["shots_total"].fillna(0).to_numpy().astype(np.int64)


    def per_state_p(coeffs):
        p = np.empty_like(coeffs)
        for k in range(len(offsets) - 1):
            s = slice(offsets[k], offsets[k + 1]); c2 = coeffs[s] ** 2; p[s] = c2 / c2.sum()
        return p


    def metrics(coeffs, label, n_draws=2):
        p = per_state_p(coeffs)
        out = {}
        adm_mask = np.zeros(len(coeffs), bool); expected = 0.0; unreachable = 0.0
        for k in np.flatnonzero(admitted):
            s = slice(offsets[k], offsets[k + 1]); wd = w[idx_c[s]]
            unreachable += float(wd[p[s] == 0].sum())
            expected += float((wd * (1.0 - np.power(1.0 - p[s], shots[k]))).sum())
        out["fci_weight_unreachable_in_admitted_states"] = unreachable
        out["fci_weight_expected_captured_before_spin_completion"] = expected
        errs, dims = [], []
        for draw in range(n_draws):
            g = np.random.default_rng(1000 + draw)
            picked = []
            for k in np.flatnonzero(admitted):
                s = slice(offsets[k], offsets[k + 1])
                cnt = g.multinomial(shots[k], p[s]); picked.append(idx_c[s][cnt > 0])
            S = np.unique(np.concatenate(picked))
            comp = set()
            for t_ in S:
                aa, bb = int(strs[t_ // na]), int(strs[t_ % na]); dbl, opn = aa & bb, aa ^ bb
                o = [i for i in range(norb) if (opn >> i) & 1]
                for up in itertools.combinations(o, len(o) // 2):
                    m = sum(1 << i for i in up); comp.add(int(addr[dbl | m] * na + addr[dbl | (opn & ~m)]))
            S = np.fromiter(comp, dtype=np.int64)
            wf = pyci.fullci_wfn(ham.nbasis, nel, nel)
            for i_ in S:
                wf.add_det(np.array([[int(strs[i_ // na])], [int(strs[i_ % na])]], dtype=np.uint64))
            e_, _ = pyci.sparse_op(ham, wf).solve(n=1, tol=1e-9)
            errs.append(1e3 * (float(e_[0]) - E_fci)); dims.append(int(len(S)))
            out.setdefault("fci_weight_in_set", []).append(float(w[S].sum()))
        out["err_mHa_unrotated"] = errs; out["ndets"] = dims
        print(label, json.dumps(out), flush=True)
        return out


    t = time.perf_counter()
    res["hf_reference_angles"] = metrics(coeffs_c, "hf")
    res["psi0_reference_angles"] = metrics(coeffs_n, "psi0")
    T["metrics"] = time.perf_counter() - t
    json.dump(res, open(out_json, "w"), indent=1, default=str)


if __name__ == "__main__":
    main()
