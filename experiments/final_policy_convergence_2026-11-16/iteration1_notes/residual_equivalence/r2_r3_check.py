"""R2/R3: recompute D_res and exact PT (no amplitude access) per label from the exported bag and psi_0 of round r by ONE pass
over the bag-connected determinants (own enumeration + PyCI matrix elements), no label list used, and compare with what the
run recorded for round r+1. Read-only on the run folder. Usage: r2_r3_check.py <Results dir> <rounds tag e.g. rounds5> [nelec]"""
import sys
sys.dont_write_bytecode = True
import glob, csv, time, os
import numpy as np
from scipy import sparse
import pyci

COEFF_CUTOFF = 1e-13; DIV_GUARD = 1e-13; THRESH = 1e-6
res_dir, tag = sys.argv[1], sys.argv[2]
t00 = time.time()

def one(pat):
    f = [x for x in glob.glob(os.path.join(res_dir, pat)) if tag + "_" in os.path.basename(x)]
    assert len(f) == 1, (pat, len(f))
    return f[0]

z = np.load(one("round_psi0_*.npz"), allow_pickle=False)
n = int(z["norb"]); fcidump = str(z["fcidump"])
alpha = z["alpha_strings"].astype(np.int64); beta = z["beta_strings"].astype(np.int64)
bag_sizes = z["bag_size"]; energies = z["energy"]; rounds = z["round"]
na = bin(int(alpha[0])).count("1"); nb_ = bin(int(beta[0])).count("1")
print("run:", res_dir.split("/experiments/")[-1][:60], "...", tag, "| norb", n, "n_alpha", na, "n_beta", nb_, "| bag sizes", bag_sizes.tolist())
ham = pyci.hamiltonian(fcidump)
h1 = np.asarray(ham.one_mo); g = np.asarray(ham.two_mo); ecore = float(ham.ecore)
J = np.einsum("pqpq->pq", g); K = np.einsum("pqqp->pq", g)

# full M_S = 0 space as (alpha string index, beta string index)
strs = np.array([s for s in range(1 << n) if bin(s).count("1") == na], dtype=np.int64)
assert na == nb_
ns = len(strs); sidx = {int(s): i for i, s in enumerate(strs)}
pc = np.array([[bin(int(s ^ t)).count("1") for t in strs] for s in strs], dtype=np.int8)
S1 = (pc == 2).astype(np.int64); S2 = (pc == 4).astype(np.int64)
print("strings per spin", ns, "| excitations of one determinant: singles", int(2 * S1[0].sum()), "doubles", int(2 * S2[0].sum() + S1[0].sum() ** 2),
      "total X =", int(2 * S1[0].sum() + 2 * S2[0].sum() + S1[0].sum() ** 2))
occ_bits = ((strs[:, None] >> np.arange(n)) & 1).astype(np.float64)        # (ns, n)
# diagonal energies of the whole space, own Slater-Condon formula
NA = occ_bits[:, None, :]; NB = occ_bits[None, :, :]
NT = NA + NB
hdiag = ecore + NT @ np.diag(h1) + 0.5 * np.einsum("abp,pq,abq->ab", NT, J, NT) \
        - 0.5 * (np.einsum("ap,pq,aq->a", occ_bits, K, occ_bits)[:, None] + np.einsum("bp,pq,bq->b", occ_bits, K, occ_bits)[None, :])
label_mask_full = strs[:, None] ^ strs[None, :]                              # open-shell pattern of every determinant
occ_lists = [np.nonzero(occ_bits[i])[0] for i in range(ns)]

# records
uid_mask = {}; uid_ndets = {}
with open(one("ucsf_states_*.csv")) as fh:
    for row in csv.DictReader(fh):
        orbs = [int(x) for x in row["open_shell_orbitals"].split("-")] if row["open_shell_orbitals"] else []
        uid_mask[row["uid"]] = sum(1 << p for p in orbs); uid_ndets[row["uid"]] = int(row["ndets"])
assert len(set(uid_mask.values())) == len(uid_mask), "two uids share a label"
hist = {}
with open(one("round_history_*.csv")) as fh:
    for row in csv.DictReader(fh):
        hist.setdefault(int(row["round"]), {})[row["uid"]] = row
diag = {}
with open(one("scorer_diagnostics_*.csv")) as fh:
    for row in csv.DictReader(fh):
        diag.setdefault(int(row["round"]), {})[row["uid"]] = row
print("labels stored by the run:", len(uid_mask), "| seniorities", sorted(set(bin(m).count("1") for m in uid_mask.values())))

worst = dict(dres_abs=0.0, dres_rel=0.0, pt_abs=0.0, pt_rel=0.0)
for k in range(len(rounds) - 1):
    r = int(rounds[k]); nbag = int(bag_sizes[k]); E0 = float(energies[k])
    c = np.asarray(z[f"coefficients_round{r}"], dtype=float)
    ia = np.array([sidx[int(s)] for s in alpha[:nbag]]); ib = np.array([sidx[int(s)] for s in beta[:nbag]])
    inbag = np.zeros((ns, ns), dtype=bool); inbag[ia, ib] = True
    assert inbag.sum() == nbag
    # --- own enumeration of bag-connected determinants (singles and doubles of every bag determinant) ---
    def connected(B):
        B = B.astype(np.int64)
        return (S1 @ B + B @ S1 + S2 @ B + B @ S2 + S1 @ B @ S1) > 0
    conn_all = connected(inbag)
    big = np.zeros((ns, ns), dtype=bool); big[ia[np.abs(c) >= COEFF_CUTOFF], ib[np.abs(c) >= COEFF_CUTOFF]] = True
    conn_cut = connected(big)
    # --- PyCI: rows = bag, columns = bag then the whole complement (so "vanishes elsewhere" is tested, not assumed) ---
    t0 = time.time()
    wfn = pyci.fullci_wfn(n, na, nb_)
    for a_, b_ in zip(ia, ib):
        wfn.add_occs(np.array([occ_lists[a_], occ_lists[b_]], dtype=pyci.c_long))
    out_a, out_b = np.nonzero(~inbag)
    for a_, b_ in zip(out_a, out_b):
        wfn.add_occs(np.array([occ_lists[a_], occ_lists[b_]], dtype=pyci.c_long))
    assert len(wfn) == ns * ns
    op = pyci.sparse_op(ham, wfn, nrow=nbag, ncol=len(wfn), symmetric=False)
    Hrows = sparse.csr_matrix((op.data(), op.indices(), op.indptr()), shape=op.shape)
    r_all = Hrows.T @ c
    Hbb_c = r_all[:nbag]
    e_expect = float(c @ Hbb_c); shift = 0.0
    if abs(e_expect + ecore - E0) < abs(e_expect - E0):
        shift = ecore
    res_in = Hbb_c + shift * c - E0 * c
    d_py = Hrows.diagonal()[:nbag] + shift
    r_out = r_all[nbag:]
    conn_out_all = conn_all[out_a, out_b]; conn_out_cut = conn_cut[out_a, out_b]
    lab_out = label_mask_full[out_a, out_b]; hd_out = hdiag[out_a, out_b]
    print(f"\n=== psi_0 of round {r}: bag {nbag} dets, E0 {E0:.10f} Ha | <psi0|H|psi0> - E0 = {e_expect + shift - E0:.2e} Ha, |(H-E0)psi0| inside bag = {np.linalg.norm(res_in):.2e} Ha,"
          f" max |own h_dd - PyCI h_dd| on bag = {np.abs(hdiag[ia, ib] - d_py).max():.2e} Ha | pyci {time.time() - t0:.1f} s")
    print(f"  bag coefficients below {COEFF_CUTOFF:g}: {int((np.abs(c) < COEFF_CUTOFF).sum())} of {nbag}")
    print(f"  determinants outside the bag: {len(r_out)}; bag-connected (own enumeration): {int(conn_out_all.sum())} (with the coefficient cutoff on sources: {int(conn_out_cut.sum())});"
          f" with r != 0 exactly: {int((r_out != 0).sum())}; |r| > 1e-10 Ha: {int((np.abs(r_out) > 1e-10).sum())}")
    print(f"  max |r| on determinants NOT bag-connected: {np.abs(r_out[~conn_out_all]).max() if (~conn_out_all).any() else 0.0:.3e} Ha;"
          f" max |r| on connected-but-only-through-sub-cutoff sources: {np.abs(r_out[conn_out_all & ~conn_out_cut]).max() if (conn_out_all & ~conn_out_cut).any() else 0.0:.3e} Ha")
    # --- group by open-shell pattern: ONE pass over the bag-connected determinants outside the bag ---
    sel = conn_out_all
    labs, inv = np.unique(lab_out[sel], return_inverse=True)
    dres = dict(zip(labs.tolist(), np.bincount(inv, weights=r_out[sel] ** 2).tolist()))
    den = hd_out[sel] - E0
    ok = den >= DIV_GUARD
    pt = dict(zip(labs.tolist(), np.bincount(inv, weights=np.where(ok, r_out[sel] ** 2 / np.where(ok, den, 1.0), 0.0), minlength=len(labs)).tolist()))
    # per label bookkeeping on the whole complement (needs the label's size: only to check the run's candidate counts)
    labs_o, inv_o = np.unique(lab_out, return_inverse=True)
    n_out = dict(zip(labs_o.tolist(), np.bincount(inv_o).tolist()))
    n_guard = dict(zip(labs_o.tolist(), np.bincount(inv_o, weights=(hd_out - E0 < DIV_GUARD).astype(float)).astype(int).tolist()))
    n_guard_conn_nonzero = dict(zip(labs_o.tolist(), np.bincount(inv_o, weights=((hd_out - E0 < DIV_GUARD) & (r_out != 0)).astype(float)).astype(int).tolist()))
    bag_labels = set(np.unique(label_mask_full[ia, ib]).tolist())
    print(f"  labels touched by the bag-connected determinants outside the bag: {len(labs)}; labels with a determinant in the bag: {len(bag_labels)};"
          f" touched labels with no determinant in the bag: {len(set(labs.tolist()) - bag_labels)}; touched labels the run does not store: {len(set(labs.tolist()) - set(uid_mask.values()))}")

    # --- admission records of round r+1 ---
    h = hist.get(r + 1, {})
    rec = {u: float(row["admission_support_residual_norm"]) for u, row in h.items() if row["admission_support_residual_norm"] not in ("", "None")}
    active_prev = {u for u, row in hist[r].items() if row["active"] == "1"}
    active_now = {u for u, row in h.items() if row["active"] == "1"}
    newly_run = active_now - active_prev
    absd = []; reld = []; nonzero = 0; matched = 0
    for u, v in rec.items():
        mine = dres.get(uid_mask[u], 0.0)
        absd.append(abs(mine - v))
        if v != 0.0:
            nonzero += 1; reld.append(abs(mine - v) / abs(v))
            matched += int(abs(mine - v) <= 1e-9 * abs(v) + 1e-18)
    not_admitted_prev = [u for u in uid_mask if u not in active_prev]
    mine_pass = {u for u in not_admitted_prev if dres.get(uid_mask[u], 0.0) > THRESH}
    run_pass = {u for u, v in rec.items() if v > THRESH}
    unscored = [u for u in not_admitted_prev if u not in rec]
    max_unscored = max([dres.get(uid_mask[u], 0.0) for u in unscored], default=0.0)
    extra_unstored = sorted([(bin(l).count("1"), v) for l, v in dres.items() if l not in set(uid_mask.values()) and v > THRESH])
    reld_big = [abs(dres.get(uid_mask[u], 0.0) - v) / v for u, v in rec.items() if v > 1e-12]
    print(f"  ADMISSION (records of round {r + 1}): scored candidates recorded {len(rec)}, recorded nonzero {nonzero}, matched to 1e-9 relative {matched};"
          f" max |diff| {max(absd, default=0):.3e} Ha^2; max relative diff over nonzero records {max(reld, default=0):.3e}; over records > 1e-12 Ha^2 {max(reld_big, default=0):.3e}")
    print(f"    run admitted (first active in round {r + 1}): {len(newly_run)}; recorded score > {THRESH:g}: {len(run_pass)}; my labels > {THRESH:g} among not-yet-admitted stored labels: {len(mine_pass)};"
          f" missed by one pass: {len(run_pass - mine_pass)}; extra from one pass: {len(mine_pass - run_pass)}; run-admitted but not in my set: {len(newly_run - mine_pass)}")
    print(f"    not-yet-admitted stored labels without a recorded score (dropped by the prefilter): {len(unscored)}, largest recomputed D_res among them {max_unscored:.3e} Ha^2;"
          f" labels above threshold the run does not store (cap/window): {len(extra_unstored)} {extra_unstored[:6]}")
    if rec:
        near = sorted(abs(v - THRESH) / THRESH for v in rec.values())[:1]
        print(f"    closest recorded score to the threshold: relative distance {near[0]:.3e}")
        worst["dres_abs"] = max(worst["dres_abs"], max(absd)); worst["dres_rel"] = max(worst["dres_rel"], max(reld_big, default=0))
    # --- exact PT records of round r+1 ---
    dg = diag.get(r + 1, {})
    if dg:
        absd = []; reld = []; cand_ok = 0; guard_ok = 0; cand_rec = 0; cand_mine = 0; g_rec = 0; guard_nz = 0
        worst_row = None
        for u, row in dg.items():
            l = uid_mask[u]; v = float(row["score"]); mine = pt.get(l, 0.0)
            absd.append(abs(mine - v)); 
            if v > 0: 
                reld.append(abs(mine - v) / v)
                if worst_row is None or reld[-1] > worst_row[0]:
                    worst_row = (reld[-1], u, v, mine)
            cand_ok += int(int(row["candidates"]) == n_out.get(l, 0)); cand_rec += int(row["candidates"]); cand_mine += n_out.get(l, 0)
            guard_ok += int(int(row["skipped_by_guard"]) == n_guard.get(l, 0)); g_rec += int(row["skipped_by_guard"]); guard_nz += n_guard_conn_nonzero.get(l, 0)
        n_conn_scored = int(sum(np.count_nonzero(lab_out[sel] == uid_mask[u]) for u in dg))
        print(f"  EXACT PT, no amplitude access (records of round {r + 1}): states scored {len(dg)}; candidate count == listed size - determinants in bag for {cand_ok} of {len(dg)} states"
              f" (recorded total {cand_rec} determinants, mine {cand_mine}); bag-connected determinants outside the bag carrying those labels: {n_conn_scored}")
        print(f"    skipped_by_guard equal for {guard_ok} of {len(dg)} states (recorded total {g_rec}; of mine, {guard_nz} have r != 0);"
              f" max |score diff| {max(absd):.3e} Ha; max relative diff {max(reld, default=0):.3e}; worst row {worst_row}")
        print(f"    sum of scores: recorded {sum(float(x['score']) for x in dg.values()):.12e} Ha, one pass {sum(pt.get(uid_mask[u], 0.0) for u in dg):.12e} Ha")
        worst["pt_abs"] = max(worst["pt_abs"], max(absd)); worst["pt_rel"] = max(worst["pt_rel"], max(reld, default=0))
    del op, Hrows, wfn
print("\nWORST over rounds:", {k: f"{v:.3e}" for k, v in worst.items()}, "| total s", round(time.time() - t00, 1))
