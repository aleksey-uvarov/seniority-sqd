# Tractability audit: UCSF state construction (steps a-g) — notes

Agent: audit_state_construction. Started 2026-11-16. Read-only audit of CHEAP
(/Users/rodrigo/Desktop/my_repos/seniority-sqd-cheap-pair-excitation-orders, head 76f8c1a5).

Labels used: CODE = read in code (checkout + path:line); DOC = a document says so;
RAW = read from a stored record; DERIVED = my own derivation with stated assumptions.

Symbols: n orbitals, N electrons, L labels proposed, D subspace dimension, S shots,
s seniority of a label (number of singly occupied orbitals), M determinants of a label,
P pair excitations of a label.

## Status log
- [start] notes file created; files to read: csf_ucsf_cache.py (355 lines), utilcsf.py (4557),
  select_ia_pairs_parallel.py (547), main.py (2569), ucsf_pair_excitation_orders.py (360),
  per_csf_thetas.py (1266), psi0_referenced_angles.py (405), en_csf_angle_options.py (209).


## (a) Warm-up before round 1 — orchestration (CODE, CHEAP main.py)

Sequence in main.py (not --no_pairs, not --avo, pair_amplitude_source = en-csf):
1. main.py:1823-1829 `CSFs(...)` -> utilcsf.generate_CASCI_space: builds ONE CSF per (SOMO, DMO) occupation pattern
   (l_single_spin_coupling=True) for EVERY pattern of the requested seniorities in the window [lowest_mo_csf, highest_mo_csf].
   => enumerates every label x every closed-shell arrangement of the envelope ("K pool CSFs"). Cached: CSF cache (csf_cache_key).
2. main.py:1836-1846 optional CSF-span screen `screen_csfs` (--csf_span_weight_threshold): diagonalises H in the span of ALL K CSFs
   (csf_span_screen.py) and keeps those with weight > threshold. Needs all K CSFs first.
3. main.py:1851 `_round_schedule` counts CSFs per seniority (again all K).
4. main.py:1977 `en_csf_reference_state` -> psi_ref (HF determinant with --theta_ref_hf, else ground state of one seniority sector,
   per_csf_thetas.build_seniority_reference_state).
5. main.py:1983 `UCSFs_from_pair_amplitudes(filtered_CSFs, ...)` for ALL K (or screened) CSFs at once:
   - compute_pair_selection (main.py:230-300): the pair pool (prepare_grouped_ia_pair_amplitudes), then
     * default order global_energy_lowering (R0): select_ia_pairs_for_CSF_E0_with_sym_CSF_parallel (select_ia_pairs_parallel.py:456):
       Step 1 builds Hmat_CSF = K x K CSF Hamiltonian with Python Slater-Condon elements (utilcsf.construct_Hmat_CSFs[_paral_triu]),
       lowest eigenpair; Step 3 per CSF (pool.map over K) and per pair group (loop over the whole pair pool, select_ia_pairs_parallel.py:380):
       prepare_UCSF_for_one_CSF(CSF,[ia],[0.0]) to get the pair-excited CSF, allocate a DENSE (K+1)x(K+1) matrix, copy Hmat_CSF into it
       (select_ia_pairs_parallel.py:400-401), K Python Helm_between_CSFs calls (:407-411), then lowest_eigenpair (ARPACK eigsh above
       dimension 64, :413). => K * P bordered eigenproblems each O(K^2) memory copy + K Python matrix elements + Lanczos.
     * any other order: pairs_with_pair_excited_csfs (select_ia_pairs_parallel.py:195; per CSF loop over the whole pair pool calling
       prepare_UCSF_for_one_CSF once per (CSF, pair)), then ucsf_pair_excitation_orders.ordered_pairs, then
       pair_excitation_spaces_in_order (one prepare_UCSF_for_one_CSF per CSF with its ordered pairs -> ex space + generator matrices).
   - per_csf_thetas.compute_per_csf_thetas (angles, see (e)).
   - utilcsf.make_Uvec_full (Q1 emulation: matrix exponentials, see (f)).
6. main.py:2013 cache_save_entries of the full UCSF list under ucsf_cache_key (+ pair_selection.pkl for en-csf).
7. main.py:2072 `ucsf_diagonal_energies(ucsfs, ...)` when a --sector_admission_scorer is set: <U|H|U> for EVERY UCSF (all K), cached in
   the UCSF cache entry. This is a DIAGNOSTIC-type quantity by the contract if it uses UCSF amplitudes (it does: it takes the ucsfs list
   = determinants + coefficients). [to check in csf_span_screen.py]
8. main.py:2062-2068: tagged_states = EVERY ucsf; requires shots >= number of UCSFs (main.py:2059).

Comment in code confirming where the time goes (CODE main.py:234-236): compute_pair_selection "is the expensive half
(the 14o warm-ups spend nearly all their time here)".

### Cache key (CODE csf_ucsf_cache.py)
- CSF key (csf_ucsf_cache.py:59-97): cache_version (2), kind, molecule_fingerprint (sha256 of FCIDUMP bytes), nelec, n_spatialmo,
  lowest/highest_mo_csf, seniority_spec, l_pair_ex=False, l_single_spin_coupling=True.
- UCSF key (csf_ucsf_cache.py:100-193) = CSF fields + orbene_source, mo_energy_fingerprint, lowest/highest_mo_ucsf, mp2_ampld_thrsh,
  avo, pair_amplitude_source, theta_ref_seniority; en-csf only: supplement_en_by_mp2, en_csf_angle_cap ("EN_CSF_ANGLE_CAP" constant),
  en_csf_angle_cap_magnitude (only when not pi/4); csf_span_weight_threshold (only when set); ucsf_pair_excitation_order (only when
  not the default) and its seed.
- The key "encodes inputs, not the angle code (ledger O-8)" (csf_ucsf_cache.py:155-158): a change of the angle formula with the same
  inputs does NOT bust the cache; the constant EN_CSF_ANGLE_CAP string is the manual bust for the cap-all change.
- nparal deliberately excluded (:121-122).
- The entry is ONE directory per (system, window, seniority set, order, cap, screen): the whole list of K UCSFs. There is no per-label
  cache entry: an on-demand build of one label has no cache slot today.

## (b) The CSF of a label (CODE, CHEAP utilcsf.py)

- generate_CASCI_space (utilcsf.py:3061-3251), called with l_pair_ex=False, l_single_spin_coupling=True (main.py:1823-1829):
  * loops `for N_SOMO in list_seniority` (:3141) and `for SOMO_comb in list(combinations(list_actmo, N_SOMO))` (:3163-3165):
    EVERY label of every requested seniority is materialised: K = sum_s C(n, s) labels. CORRECTION to my first note above: with
    l_pair_ex=False only the FIRST doubly-occupied assignment is used per label (`list_DMO_comb = [next(combinations(list_left_orb,Ndmo))]`,
    :3202; `if not l_pair_ex: break`, :3241), i.e. the pairs sit in the lowest-index non-open orbitals. So K = number of labels
    (one "pool CSF" per label), not labels x closed-shell arrangements.
  * spin function: geneological_SD_CSF(N_alpha, N_beta) (:3254-3393) builds ALL genealogical CSFs of s open shells: it enumerates all
    C(s, s/2) alpha/beta patterns (`combinations(list_SOMO, N_alpha)`, :3270), all Catalan-many T-vectors, and for each CSF loops over
    all C(s, s/2) patterns with a Python product of Clebsch-Gordan factors (SD_CSF_CoupCoef, :3341-3351) AND builds OpenFermion
    FermionOperators (:3360-3371) even when l_get_op is False. Only prototype [0] is kept (:3150-3151). Cost of the prototype:
    O(Catalan(s/2) * C(s,s/2) * s) time although one CSF (C(s,s/2) * s) would do. It is called ONCE PER SENIORITY (not per label, :3149).
  * the kept prototype is list_tvec[0] = the first combination = alpha coupling on the first s/2 open shells then beta: T path rises to
    S = s/4... (T_k = k/2 for k <= s/2, then falls to 0): the "highest intermediate spin" path. For that path |P_k| <= T_k holds for
    every pattern with P_s = 0, so the CSF has ALL C(s, s/2) determinants of the label's reference closed-shell arrangement
    (DERIVED from :3341-3349; number 2, 6, 20, 70, 252 for s = 2, 4, 6, 8, 10).
  * per label: a Python loop copies each of the C(s,s/2) occupation vectors (deepcopy, :3173, :3222) and computes get_on_idx.
- Cost in s: memory and time O(C(s, s/2) * n) per label = exponential in s only (C(s,s/2) ~ 2^s / sqrt(pi s/2)). This is the
  "exponential only in seniority" cost the contract says must be named and bounded.
- Phi_b choice = (label b, lowest-index closed-shell arrangement, first genealogical spin coupling). No energy criterion: the reference
  closed-shell arrangement is the lowest ORBITAL INDEX one, which is the aufbau one only in an energy-ordered frame.

## (c) Pair excitations G_k of a label and their count P (CODE)

- Pair pool: main.py:248-253 prepare_grouped_ia_pair_amplitudes(...) then group_mp2_amplitudes(l_no_groupping=True): a global list of
  (i, a) orbital pairs, i < a, over the window (O(n^2) pairs). [details of the amplitude source: see utilcsf.py:1138; for en-csf the
  pool amplitude is only a fallback tier]
- Per label, a pair (i,a) is applicable iff neither orbital is open and occ(i)+occ(a) = 2 in the reference CSF
  (make_pair_ex_space_fast, utilcsf.py:657-668); selection without energy loop = pairs_with_pair_excited_csfs
  (select_ia_pairs_parallel.py:195-214): keeps every pool pair with a non-empty excitation space. With Ethrsh = 0.0 and
  l_include_ia_in_CAS (main.py:264) R0 keeps the same set (select_ia_pairs_parallel.py:420).
  => P = n_d * n_v with n_d = (N - s)/2 doubly occupied and n_v = n - s - n_d empty orbitals of Phi_b in the window. P <= (n/2)^2.
  Polynomial. (N2 10o10e: s=0: 25; s=2: 16; s=4: 9; s=6: 4; s=8: 1; s=10: 0.)
- The generator: make_iapair_genmat_fast (utilcsf.py:287-387): G_k is a real antisymmetric matrix in the basis of the label's
  "pair-excitation space" (the reference CSF and every k-fold simultaneous pair excitation of it, make_pair_ex_space_fast
  utilcsf.py:628-880) with entries +1 / -1 between every two basis CSFs that differ by moving the closed pair i -> a
  (:329-336). I.e. G_ia = T_ia - T_ia^dagger with T_ia = a_a,alpha^+ a_a,beta^+ a_i,beta a_i,alpha restricted to the label
  (the debug check at :851-857 uses get_pair_excite(dmo,vmo) - get_pair_excite(vmo,dmo)). Sign rule: "vmo->dmo direction flips the
  CSF's sign" (:836-837).
- THE PAIR-EXCITATION SPACE IS ENUMERATED EXPLICITLY (utilcsf.py:703-776): for nex = 1..min(n_d, n_v), all combinations of nex
  occupied x nex virtual orbitals (and an O(len^2) Python duplicate-removal loop, :728-768, quadratic in the number of products).
  Its dimension is M_csf = C(n_d + n_v, n_d) = C(n - s, (N - s)/2): every closed-shell arrangement of the label = "every determinant
  of a label" up to the spin factor: M = M_csf * C(s, s/2) determinants. This is Q1 emulation when it is done to build the state;
  it is ALSO done inside the selection step: prepare_UCSF_for_one_CSF(CSF, [ia_pair], [0.0]) is called once per (label, pool pair)
  (select_ia_pairs_parallel.py:166 and :391-392) only to get the single pair-excited CSF Phi_b^ia — that call is cheap (one pair
  -> 2-dimensional space) but it does run scipy.linalg.expm + two determinants (make_and_apply_U_matrix) on a 2x2 for each of the
  K * (pool size) calls.

## (f) Q1 emulation: how |Phi_b(theta)> is built (CODE, CHEAP utilcsf.py)

Basis: NOT determinants but the label's "pair-excitation space" = reference CSF + every closed-shell rearrangement
(utilcsf.make_pair_ex_space_fast :628-880). Dimension M_csf = C(n - s, (N - s)/2); each basis CSF carries the same C(s, s/2)
open-shell determinants, so M = M_csf * C(s, s/2) determinants. The exponentials act on M_csf x M_csf matrices.

Per label the chain is prepare_UCSF_generic (utilcsf.py:2415-2457):
  1. make_pair_ex_space_fast: enumerates all M_csf rearrangements; deep-copies C(s,s/2) occupation vectors for each (:794-841);
     duplicate-removal loop `list_tmp.index(item)` + scan of earlier items (:728-768) is quadratic in the products per hole set.
  2. make_Hmat_diagonal_space(..., l_makeHmat=False) (utilcsf.py:1987-2117): connectivity map; double Python loop over
     (states of level l-1) x (states of level l) with compare_mp2_ex_pairs (:2042-2071): O(sum_l n_{l-1} n_l) = O(M_csf^2)-ish
     Python calls. (N2 14o s=0: levels 1,45,360,840,630,126 -> ~9.3e5 calls. DERIVED.)
  3. make_iapair_genmat_fast (:287-387): P sparse M_csf x M_csf antisymmetric matrices written element by element into csr_matrix.
  4. make_and_apply_U_matrix (utilcsf.py:463-578): for each of the P pairs: genmat.toarray() (dense M_csf^2), scipy.linalg.expm
     (:496, O(M_csf^3)), scipy.linalg.det of the factor (:523, O(M_csf^3)), expmat = factor @ expmat (:535, O(M_csf^3)),
     scipy.linalg.det(expmat) AGAIN (:536, O(M_csf^3), result unused). Then an orthogonality check expmat @ expmat.T (:555).
     => time O(P * M_csf^3), memory O(M_csf^2) dense per label. CONFIRMS "O(P M^3)" with M = M_csf (closed-shell arrangements of the
     label), not determinant count. The full unitary is built and only its action on one vector is used (U e_0): O(P * nnz) would do,
     because each exp(theta G_ia) is a direct sum of 2x2 Givens rotations on pairs of basis CSFs (cos/sin; G^3 = -G), which the
     commented-out analytic branch (:499-520) already notes.
  5. In the warm-up this chain runs per label MORE THAN ONCE:
     - selection: prepare_UCSF_for_one_CSF(CSF, [ia], [0.0]) once per (label, pool pair) -> 2-dim problem each
       (select_ia_pairs_parallel.py:166 or :391);
     - per_csf_thetas.csf_pair_excitation (per_csf_thetas.py:377) again once per (label, selected pair) for the angles;
     - pair_excitation_spaces_in_order / final build in _process_one_csf (select_ia_pairs_parallel.py:177, :444-445): the full chain
       1-4 with ALL pairs at theta = 0: i.e. P matrix exponentials of ZERO matrices (expm(0*G) = identity) and 2P determinants on the
       full M_csf space, only to obtain list_pair_ex_space and list_genmat;
     - utilcsf.make_Uvec_full (:3439-3532) -> make_and_apply_U_matrix again with the real angles (:3490).
     So the O(P M_csf^3) dense work is done TWICE per label (once with zero angles, once with the angles).
  6. make_Uvec_full ALSO allocates, for the whole call, per label two vectors of length ndim_full = sum over the call's labels of
     M_csf (:3472, :3501, :3506), and at the end two DENSE matrices Umat_total, Vmat_total of shape (ndim_full, number of labels)
     (:3517-3530) which main.py discards (`_, __, list_list_refCSF, list_list_Uext_mp2_CSF = make_Uvec_full(...)`, main.py:404).
     Memory O(ndim_full * K) doubles, written column by column. DERIVED sizes: N2 (10e,14o), seniorities 0-6, unscreened:
     K = 1+91+1001+3003 = 4096 labels, ndim_full = 2002+45045+120120+84084 = 251,251 -> 8.2 GiB per dense matrix, two of them
     (plus the same again in per-label vectors, which are mostly untouched zero pages). With seniority 0-10: K = 8100,
     ndim_full = 270,270 -> 17.5 GiB per matrix. This is a memory cost that is quadratic in the pool (labels x total rearrangements)
     and is NOT needed by any consumer in main.py or psi0_referenced_angles.py (both take only element [3]).
     [To check against measured peak memory of 14o warm-ups.]
  7. Output per label: make_UCSF_state / LC_CSFs -> [occupation vectors, decimals, coefficients] over all M determinants
     (the amplitudes). Sampling (Q2) then draws from |coeff|^2 (main.sample_from_csf).

### What is cached (CODE)
- UCSF cache entry (csf_ucsf_cache.save_entries :222-289): dets.npy (float64, total_dets x 2n), coeffs.npy, manifest.json with offsets
  and the Python-int decimals; for en-csf also pair_selection.pkl (pair_ex_space, list_list_genmat, list_list_ia, sym vectors,
  list_CSF, start_end, pool amplitudes; psi0_referenced_angles.write_pair_selection :85) and ucsf_diagonal_energies.npy
  (csf_span_screen.ucsf_diagonal_energies :56-71). Key: see (a). One entry holds ALL K states.
- Rebuild cache (psi0_referenced_angles.py:239-270): psi0_referenced_ucsfs/<fingerprint>.pkl keyed by sha256 of {ucsf_cache_key, uids,
  E0 repr, supplement flag, THETA_COEF_THRSH, REBUILD_CACHE_VERSION=3, donor flag, angle_cap, reorder flag} + bag occupations bytes +
  psi0 bytes; holds angles + <U|H|U> + orders (not the states: "storing them took 13 GB for the two 14o studies (bug ledger O-30)",
  :131-134).

## (d) Pair-order rules (CODE, CHEAP ucsf_pair_excitation_orders.py + select_ia_pairs_parallel.py)

K = number of pool CSFs handed to the build (= labels of the envelope, or of the screened list). P_b pairs of label b; Ptot = sum_b P_b.
d_s = C(s, s/2) determinants of a CSF. All rules keep the same pairs and only order them (ucsf_pair_excitation_orders.py:3-5).

| rule (flag value) | pool it needs | matrix elements | cost (derived from the code) | label-local? |
|---|---|---|---|---|
| R0 `global_energy_lowering` (DEFAULT, :41) | every pool CSF (K) | H_P = K x K CSF Hamiltonian, Python Slater-Condon (select_ia_pairs_parallel.py:475-478); per (b, ia): <Phi_c|H|Phi_b^ia> for all c (:407-411) | time ~ K^2/2 + Ptot*K Python Helm_between_CSFs (each d_s*d_s' SD elements) + Ptot eigensolves of dense (K+1)^2 (ARPACK eigsh, :413; dense copy of H_P per pair :400-401); memory O(K^2) per worker | NO |
| R0-exact-fast `global_energy_lowering_from_secular_equation` | every pool CSF | H_P and couplings h via PyCI C^T H C in row blocks (state_couplings :112-155); np.linalg.eigh of DENSE H_P (:314) | O(K^3) time, O(K^2) memory for eigh + dense X; secular roots: Ptot x K x 80 bisection steps (:174-190), g2 blocks of 4000 x K doubles; PyCI operator over (row-block dets) x (all pool dets) | NO |
| R3b `two_state_lowering_vs_pool_ground_state` | every pool CSF | H_P (sparse) lowest eigenpair (:321) + h @ ground state (:324) | Lanczos on K x K sparse + PyCI couplings as above | NO |
| `diagonal_energy_gap` | none | <Phi_b^ia|H|Phi_b^ia>, <Phi_b|H|Phi_b> (:329-331) | (P_b + 1) CSF diagonal energies; PyCI op over P_b*d_s dets | YES |
| `two_state_lowering_vs_own_csf` (2026-11-16) | none | the two diagonals + (ia|ia) from the FCIDUMP (pair_transfer_couplings :208-220, :333-337) | as diagonal_energy_gap + one integral per pair | YES |
| `fermi_level_distance` | none | none (orbital indices; :236-243) | O(P_b) | YES; refused unless orbital energies ascend over the window (main.py:268-273) |
| `uniform_random` | none | none; rng seeded by [seed, label bitmask] (:228-233) | O(P_b) | YES |
| R3b-psi0 `two_state_lowering_vs_angle_reference` | none ("needs no pool solve", :25) but needs psi_ref (round 1) or the round's psi_0 (rebuilds) | <x|H|psi>, <x|H|x>, <x|psi> (:339-347; rebuild path psi0_referenced_angles._orders_against_psi0 :306-332 reuses the angle rows) | PyCI op (P_b*d_s dets) x (support of psi); poly in D | label + the reference state (not label-local in the strict sense; no pool) |

Notes:
- Even the label-local rules are implemented as ONE batched call over all labels (ordered_pairs flattens list_list_extra_CSF, :298-302);
  nothing in the maths needs the batch.
- In two_state_lowering_vs_own_csf the coupling is taken as (ia|ia) "up to a sign" and only its square enters (:208-213, :337): the order
  does not need the CSF's spin function, only the two diagonal energies (which do: d_s^2 terms in Python or a PyCI op over d_s dets).
- Tie rule for all: order_by_improvement, 1e-10 Ha band, ties by pair index (select_ia_pairs_parallel.py:95, :123-134).
- The docstring states "the rotations do not commute, so the order defines the state" (ucsf_pair_excitation_orders.py:3-4) and the cache
  key carries the order because "the order the (non-commuting) pair rotations are applied in defines the UCSF" (csf_ucsf_cache.py:171).

## (e) EN-CSF angles (CODE, CHEAP per_csf_thetas.py, psi0_referenced_angles.py, en_csf_angle_options.py)

Formula (per_csf_thetas.py:22-25): E_r = <psi_ref|H|psi_ref>; c1 = <psi_ref|H|Phi_b>/(E_r - <Phi_b|H|Phi_b>);
c2 = <psi_ref|H|Phi_b^ia>/(E_r - <Phi_b^ia|H|Phi_b^ia>); theta = arctan(c2/c1). Own row of psi_ref: theta = c2 (then capped).
Objects needed per label: the CSF Phi_b and its P single-pair-excited CSFs Phi_b^ia (d_s determinants each), CSF-CSF / reference-CSF
Hamiltonian elements. NO UCSF amplitudes. (_eval_one_csf :640-694.)
- Fixed reference (default `fixed_reference`, en_csf_angle_options.py:32): psi_ref = HF determinant (--theta_ref_hf) or one seniority
  sector's lowest CSF, or at Omega_max the ground state over all genealogical spin couplings (build_seniority_reference_state :388-502:
  Catalan(s/2) CSFs x d_s determinants, Hmat by Python: exponential in Omega_max only). <psi_ref|H|X> by Python Helm_between_CSFs
  (:623) = n_ref_dets x d_s Slater-Condon calls; diagonal energies d_s^2 calls each (utilcsf.Helm_between_LCSDs :1909-1923).
  Seniority screen: zero without evaluation when |s - s_ref| > 4 (:655-660).
- psi_0 reference (`previous_round_psi0`): <psi_0|H|X> = sum_d c^X_d r(d), r(d) = <d|H|psi_0> from ONE PyCI operator between the bag
  (D determinants) and the needed determinants (psi0_referenced_angles.py:11-16, :48-59, :362-363); needs the subspace vector psi_0 and
  the bag: sizes the run created. A determinant in the bag gets r = 0.
- Tiers (per_csf_thetas.py:56-89): direct (both c1, c2 nonzero), donor (|c1|-weighted mean of the direct angles for the same (i,a) over
  "donor" CSFs), pool (MP2, off by default), discarded (theta = 0).
- DONOR TABLE = the non-local part. Default donor source `connected_seniority_sectors`: build_donor_theta_table (:828-894) calls
  generate_CASCI_space for EVERY label of the donor seniorities (ref_sen +/-2, +/-4; donor_csf_items :789-819) and evaluates c1, c2
  for every applicable pool pair of each. For the HF reference (ref_sen 0): seniority 2 and 4 -> C(n,2) + C(n,4) labels, polynomial
  (O(n^4) labels x O(n^2) pairs), a one-off table that does not depend on which labels were proposed. For psi_0 the donor seniorities
  are the union over every seniority psi_0 holds (donor_seniorities_for :822-825), i.e. in practice EVERY seniority of the envelope:
  enumerates every label (violates "no step may enumerate every label" unless the donor source is switched). The alternatives
  `round_candidates` / `round_admitted_candidates` (en_csf_angle_options.py:44-54) take donors from the direct rows of the labels
  rebuilt in the same call (compute_per_csf_thetas(donors_from_these_csfs=True), per_csf_thetas.py:1100-1101, :1136-1137): polynomial
  in L, but a label's donor-tier angles then depend on which other labels are in the batch.
- Cap: every returned angle, every tier, after the donor mean: |theta| <= cap (per_csf_thetas.py:1198-1202); cap = THETA_CAP = pi/4
  (:180) unless angle_cap is given; magnitudes quarter_pi / fifth_pi / sixth_pi / third_pi (en_csf_angle_options.py:83-89),
  default quarter_pi (:89). A probabilistic cap is NOT implemented in this file (only the four fixed magnitudes).
- Cost per label (fixed HF reference): (P_b + 1) diagonal energies at d_s^2 Python Slater-Condon calls each + (P_b + 1) reference
  couplings at d_s calls (only when s <= 4): time O(P_b * d_s^2 * n^k) with d_s^2 ~ 4^s/(pi s/2): exponential in s ONLY
  (s = 10: 252^2 = 63,504 SD pairs per diagonal energy). Memory O(d_s * n). Plus csf_pair_excitation -> prepare_UCSF_for_one_CSF per
  pair (a 2 x 2 expm + 2 dets each, :377).

## Measured costs (RAW = read from stored logs; DOC = from a document)

LOGS = /Users/rodrigo/Desktop/my_repos/seniority-sqd/experiments/cheap_pair_excitation_orders_2026-11-15/logs

### R0 warm-up, 10 orbitals, 512 labels, 1 worker, idle machine, empty cache, pi/4 (RAW, LOGS/r0_warmup_timing_2026-11-16/*.log, the
"[TIMING]" lines in the embedded stderr, and `time -l`)
| system | psi_ref build (s) | UCSF generation (s) | main.py total (s) | wall, `real` (s) | peak RSS (bytes) |
|---|---|---|---|---|---|
| N2 10o 1.10 A | 0.008 | 574.601 | 574.932 | 577.99 | 498,008,064 |
| N2 10o 1.50 A | 0.006 | 575.608 | 575.943 | 578.98 | 498,302,976 |
| N2 10o 2.50 A | 0.009 | 580.977 | 581.318 | 584.34 | 498,253,824 |
| Fe2S2 10o | 48.440 | 618.430 | 667.160 | 670.16 | 494,239,744 |
Matches DOC (cheap-pair report Sec. 6 correction: "575 / 576 / 581 s ... and 667 s"; ledger O-32 "575-581 s and 667 s"). SPOT-CHECK OK.
Tier split in the same logs ([THETA] line): N2 1.10: direct=32 donor=3091 discarded=397 capped=57 (of 3,520 angles);
N2 2.50: direct=58 donor=3256 discarded=206 capped=70; Fe2S2: direct=885 donor=2635 discarded=0 capped=1408.
=> at N2 10o 88-92 % of the angles are DONOR-tier (borrowed from the seniority 2/4 donor table), 1-2 % direct.

### New rules, 10 orbitals, 1 worker, pi/5 (RAW, LOGS/warmups/<pool>__fifth_pi__<order>__<geometry>.log)
| pool, order | UCSF generation (s) | total (s) | peak RSS (bytes) | capped angles |
|---|---|---|---|---|
| N2 10o 2.50, two_state_lowering_vs_own_csf | 22.081 | 22.185 | 1,283,964,928 | 178 of 3,520 |
| N2 10o 2.50, global_energy_lowering_from_secular_equation | 24.934 | 25.043 | 1,613,103,104 | 178 |
| N2 10o 2.50, diagonal_energy_gap | 25.423 | 25.538 | 1,320,337,408 | 178 |
| N2 10o 2.50, uniform_random seed 1 | 22.806 | 22.915 | 498,253,824 | 178 |
| Fe2S2 10o, two_state_lowering_vs_own_csf | 48.985 (+ psi_ref 47.794) | 96.824 | 1,278,443,520 | 3,044 of 3,520 |
| Fe2S2 10o, global_energy_lowering_from_secular_equation | 64.212 (+ psi_ref 62.087) | 126.350 | 1,690,796,032 | 3,044 |
READING: with no pair ordering to speak of (uniform_random) the 512-label build still takes ~23 s (N2) = the pair-excitation
spaces + angles + dense exponentials: ~45 ms per label on average. R0's extra cost is 575 - 23 = ~552 s (96 % of the R0 warm-up).
FINDING for S2 (RAW, same logs): at Fe2S2 10o the pi/5 cap clips 3,044 of 3,520 angles (86 %), against 1,408 (40 %) at pi/4;
at N2 10o 2.50 A 178 (5 %) against 70 (2 %). At Fe2S2 with pi/5 the EN-CSF formula sets only ~14 % of the angle magnitudes.

### 14 orbitals (N2 (10e,14o), window 0-13), new rules (RAW, LOGS/warmups/n2_14o_*.log)
| pool, cap, order, geometry | workers | UCSF generation (s) | wall real (s) | peak RSS (bytes) | angles: direct / donor / discarded / capped |
|---|---|---|---|---|---|
| unscreened (8,100 labels, 75,029 pairs), pi/4, secular, 2.50 A | 2 | 3,244.478 | 3,249.20 | 8,247,590,912 | 131 / 68,512 / 6,386 / 493 |
| unscreened, pi/4, secular, 1.10 A | 2 | 2,141.786 | 2,145.47 | 7,682,424,832 | 81 / 68,562 / 6,386 / 11 |
| screened, pi/4, secular, 2.50 A | 3 | 1,685.197 | 1,689.40 | 3,354,525,696 | 75 / 16,240 / 1,346 / 127 |
| screened, pi/5, secular, 1.10 A | 2 | 863.466 | 866.60 | 3,407,822,848 | 81 / 15,276 / 1,108 / 16 |
| screened, pi/4, fermi_level_distance, 2.50 A | 3 | 824.312 | 827.18 | 4,058,005,504 | 75 / 16,240 / 1,346 / 127 |
| screened, pi/4, uniform_random seed 1, 2.50 A | 3 | 889.120 | 892.44 | 4,189,208,576 | same |
| screened, pi/4, diagonal_energy_gap, 1.10 A | 3 | 834.383 | 837.64 | 3,133,800,448 | 81 / 15,276 / 1,108 / 11 |
Matches DOC (report Sec. 5: "740 s ... inside a 3,244 s warm-up, peak 8.2 GB resident"; Sec. 6 "805-838" for Fermi / diagonal gap;
"1,310-1,690" for secular / R3b). SPOT-CHECK OK (3,244.478 s; 8,247,590,912 bytes = 8.25 GB = 7.68 GiB).
READING: with a pair order that costs nothing (uniform_random, fermi) the SCREENED 14o build still takes 824-889 s for ~1,750 labels
(~0.5 s per label, 3 workers) and the unscreened one ~2,500 s (3,244 - 740) for 8,100 labels: this remainder is steps (b), (c), (e),
(f), i.e. Python enumeration of pair-excitation spaces, Python CSF matrix elements for the angles, dense exponentials.
The check of pair count: P_b = n_d * n_v summed over 14o labels gives 45 + 91*32 + 1001*21 + 3003*12 + 3003*5 + 0 = 75,029 (DERIVED),
equal to the logged 75,029 pairs (DOC/RAW "8,100 CSFs, 75,029 pairs").
