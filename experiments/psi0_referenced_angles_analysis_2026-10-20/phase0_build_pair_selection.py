"""Phase 0, part A (one geometry): the reference-independent half of main.UCSFs_from_pair_amplitudes (pair pool, pair
selection, subspace offsets), pickled; then the HF-reference half (en-csf thetas, make_Uvec_full), checked bit for bit
against the cached UCSF entry the 14o studies used. Runs main.py's own functions from the clean worktree.

usage: phase0_build_pair_selection.py <code_dir> <fcidump> <cache_dir> <csf_key> <ucsf_key> <out.pkl> <nparal>
"""


def main():
    import sys, os, time, pickle, json
    code_dir, fcidump, cache_dir, csf_key, ucsf_key, out_pkl, nparal = sys.argv[1:8]
    screen = sys.argv[8] if len(sys.argv) > 8 else "1e-12"
    nparal = int(nparal)
    sys.path.insert(0, code_dir)
    os.chdir(code_dir)
    import numpy as np
    import main as M
    import per_csf_thetas
    from utilcsf import prepare_grouped_ia_pair_amplitudes, group_mp2_amplitudes, make_Uvec_full
    from csf_ucsf_cache import load_entries
    from csf_span_screen import screen_csfs

    T = {}
    t = time.perf_counter()
    fcidump_data, Enuc, obt, tbt, orbene, nelec, obt_spatial = M.load_molecular_data(fcidump, orbene_source="sidecar")
    n_spatialmo = obt_spatial.shape[0]
    lo, hi = 0, n_spatialmo - 1
    list_CSF, list_SOMO_DMO = load_entries(cache_dir, csf_key)
    if screen != "none":
        list_CSF, list_SOMO_DMO, _ = screen_csfs(list_CSF, list_SOMO_DMO, fcidump, nelec, float(screen), os.path.join(cache_dir, csf_key))
    T["load_and_screen"] = time.perf_counter() - t
    print(f"{len(list_CSF)} screened CSFs", flush=True)

    t = time.perf_counter()
    list_act_orb = list(range(lo, hi + 1))
    sorted_ampld, sorted_ia, sorted_ecorr = prepare_grouped_ia_pair_amplitudes("en-csf", lo, hi, Enuc, obt, tbt, orbene,
                                                                              None, 0.0, list_act_orb)
    _, group_iapair, _ = group_mp2_amplitudes(sorted_ampld, sorted_ia, sorted_ecorr, l_no_groupping=True)
    pair_ex_space, list_list_ia, list_list_genmat, sym_CSF_vec = M.select_ia_pairs_for_CSF_E0_with_sym_CSF(
        list_CSF, list_SOMO_DMO, group_iapair, Enuc, obt, tbt, True, lo, hi, False, list_sym_sign=[], Ethrsh=0.0,
        list_mo_exclud=[], nparal=nparal, debug=False)
    start_end, s = [], 0
    for grp in pair_ex_space:
        start_end.append([s, s + len(grp)]); s += len(grp)
    T["pair_selection"] = time.perf_counter() - t
    print(f"pair selection {T['pair_selection']:.0f} s", flush=True)
    with open(out_pkl, "wb") as f:
        pickle.dump(dict(list_CSF=list_CSF, list_SOMO_DMO=list_SOMO_DMO, pair_ex_space=pair_ex_space,
                         list_list_ia=list_list_ia, list_list_genmat=list_list_genmat, sym_CSF_vec=sym_CSF_vec,
                         start_end=start_end, sorted_ia=sorted_ia, sorted_ampld=sorted_ampld, Enuc=Enuc,
                         n_spatialmo=n_spatialmo, nelec=nelec), f, protocol=pickle.HIGHEST_PROTOCOL)

    t = time.perf_counter()
    psi_ref, psi_ref_info = per_csf_thetas.build_seniority_reference_state(
        n_spatialmo=n_spatialmo, nelec=nelec, actmo_start=lo, actmo_end=hi, seniority=0, Enuc=Enuc, obt=obt, tbt=tbt,
        nparal=nparal)
    pool_lookup = {tuple(p): a for p, a in zip(sorted_ia, sorted_ampld)}
    thetas, summary, rows = per_csf_thetas.compute_per_csf_thetas(
        list_CSF=list_CSF, list_list_ia=list_list_ia, psi_ref=psi_ref, ref_info=psi_ref_info, Enuc=Enuc, obt=obt, tbt=tbt,
        n_spatialmo=n_spatialmo, nelec=nelec, actmo_start=lo, actmo_end=hi, pool_lookup=pool_lookup, nparal=nparal,
        want_rows=True)
    T["thetas_hf_reference"] = time.perf_counter() - t
    print(f"thetas {T['thetas_hf_reference']:.0f} s {summary}", flush=True)

    t = time.perf_counter()
    _, __, _, list_list_U = make_Uvec_full(list_list_ia, thetas, False, list_list_genmat, start_end,
                                           [[a] for a in sym_CSF_vec], pair_ex_space, debug=False)
    ucsfs = [u for item in list_list_U for u in item]
    T["make_Uvec_full"] = time.perf_counter() - t
    print(f"make_Uvec_full {T['make_Uvec_full']:.0f} s", flush=True)

    cached, _ = load_entries(cache_dir, ucsf_key)
    same = len(cached) == len(ucsfs) and all(
        np.array_equal(np.asarray(a[0]), np.asarray(b[0])) and np.array_equal(np.asarray(a[2]), np.asarray(b[2]))
        for a, b in zip(cached, ucsfs))
    print("bit-identical to the cached UCSFs:", same, flush=True)
    with open(out_pkl.replace(".pkl", "_hf.pkl"), "wb") as f:
        pickle.dump(dict(thetas=thetas, summary=summary, rows=rows, psi_ref_info=psi_ref_info, timings=T,
                         bit_identical=same), f, protocol=pickle.HIGHEST_PROTOCOL)
    json.dump(dict(timings=T, bit_identical=bool(same), summary=summary), open(out_pkl.replace(".pkl", "_hf.json"), "w"),
              indent=1, default=str)


if __name__ == "__main__":
    main()
