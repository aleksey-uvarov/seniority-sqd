"""R2/R3 batch: same recomputation as r2_r3_check.py for many exported runs, one compact line per (run, round).
Usage: r2_r3_batch.py <file with npz paths, one per line> [max seconds]"""
import sys
sys.dont_write_bytecode = True
import csv, time, os, re
import numpy as np
from scipy import sparse
import pyci

COEFF_CUTOFF = 1e-13; DIV_GUARD = 1e-13
paths = [l.strip() for l in open(sys.argv[1]) if l.strip()]
max_s = float(sys.argv[2]) if len(sys.argv) > 2 else 100.0
t00 = time.time()
_space = {}

def space(fcidump, n, na):
    key = (fcidump, n, na)
    if key in _space:
        return _space[key]
    ham = pyci.hamiltonian(fcidump)
    h1 = np.asarray(ham.one_mo); g = np.asarray(ham.two_mo); ecore = float(ham.ecore)
    J = np.einsum("pqpq->pq", g); K = np.einsum("pqqp->pq", g)
    strs = np.array([s for s in range(1 << n) if bin(s).count("1") == na], dtype=np.int64)
    sidx = {int(s): i for i, s in enumerate(strs)}
    pc = np.array([[bin(int(s ^ t)).count("1") for t in strs] for s in strs], dtype=np.int8)
    S1 = (pc == 2).astype(np.int64); S2 = (pc == 4).astype(np.int64)
    ob = ((strs[:, None] >> np.arange(n)) & 1).astype(np.float64)
    NT = ob[:, None, :] + ob[None, :, :]
    hdiag = ecore + NT @ np.diag(h1) + 0.5 * np.einsum("abp,pq,abq->ab", NT, J, NT) \
        - 0.5 * (np.einsum("ap,pq,aq->a", ob, K, ob)[:, None] + np.einsum("bp,pq,bq->b", ob, K, ob)[None, :])
    lab = strs[:, None] ^ strs[None, :]
    occ_lists = [np.nonzero(ob[i])[0] for i in range(len(strs))]
    _space[key] = (ham, ecore, strs, sidx, S1, S2, hdiag, lab, occ_lists)
    return _space[key]

agg = dict(runs=0, rounds=0, adm_records=0, adm_nonzero=0, adm_matched=0, adm_max_abs=0.0, adm_max_rel=0.0, run_admitted=0, missed=0, extra=0,
           unstored_above=0, prefilter_dropped=0, prefilter_dropped_max=0.0, pt_states=0, pt_cand_equal=0, pt_guard_equal=0, pt_guard_rec=0, pt_max_abs=0.0, pt_max_rel=0.0,
           sub_cutoff_coeffs=0, max_r_off_connected=0.0, min_rel_dist_to_threshold=np.inf, pt_cutoff_effect=0.0, guard_nonzero_r=0, admitted_without_bag_det=0)
for path in paths:
    if time.time() - t00 > max_s:
        print("TIME LIMIT, stopped before", path[-120:]); break
    base = os.path.basename(path); d = os.path.dirname(path)
    sib = lambda pre: os.path.join(d, base.replace("round_psi0_", pre).replace(".npz", ".csv"))
    if not os.path.exists(sib("round_history_")) or not os.path.exists(sib("ucsf_states_")):
        print("MISSING siblings for", path[-100:]); continue
    z = np.load(path, allow_pickle=False)
    n = int(z["norb"]); fcidump = str(z["fcidump"])
    alpha = z["alpha_strings"].astype(np.int64); beta = z["beta_strings"].astype(np.int64)
    na = bin(int(alpha[0])).count("1")
    ham, ecore, strs, sidx, S1, S2, hdiag, lab, occ_lists = space(fcidump, n, na)
    ns = len(strs)
    m = re.search(r"admit(Dres|D2state)([0-9.e+-]+?)(?:_|\.npz)", base)
    gate, thresh = (m.group(1), float(m.group(2))) if m else (None, None)
    noamp = "noqsenseamp" in base; is_en = "scoreren_" in base
    uid_mask = {}
    for row in csv.DictReader(open(sib("ucsf_states_"))):
        orbs = [int(x) for x in row["open_shell_orbitals"].split("-")] if row["open_shell_orbitals"] else []
        uid_mask[row["uid"]] = sum(1 << p for p in orbs)
    stored = set(uid_mask.values())
    hist = {}
    for row in csv.DictReader(open(sib("round_history_"))):
        hist.setdefault(int(row["round"]), {})[row["uid"]] = row
    diag = {}
    if os.path.exists(sib("scorer_diagnostics_")):
        for row in csv.DictReader(open(sib("scorer_diagnostics_"))):
            diag.setdefault(int(row["round"]), {})[row["uid"]] = row
    tagshort = re.sub(r".*experiments/", "", d)
    tagshort = tagshort.split("/")[0][:38] + "|" + "/".join(d.split("/")[-5:-1])[-34:] + "|" + (re.search(r"shots(\d+)", base).group(1)) + "|" + re.search(r"rounds(\d+)", base).group(0) + "|" + ("noamp" if noamp else "amp") \
        + f"|gate {gate} {thresh}|labels {len(uid_mask)}"
    agg["runs"] += 1
    rounds = z["round"]; bag_sizes = z["bag_size"]; energies = z["energy"]
    for k in range(len(rounds)):
        r = int(rounds[k])
        if r + 1 not in hist:
            continue
        nbag = int(bag_sizes[k]); E0 = float(energies[k]); c = np.asarray(z[f"coefficients_round{r}"], dtype=float)
        ia = np.array([sidx[int(s)] for s in alpha[:nbag]]); ib = np.array([sidx[int(s)] for s in beta[:nbag]])
        inbag = np.zeros((ns, ns), dtype=bool); inbag[ia, ib] = True
        B = inbag.astype(np.int64)
        conn = (S1 @ B + B @ S1 + S2 @ B + B @ S2 + S1 @ B @ S1) > 0
        wfn = pyci.fullci_wfn(n, na, na)
        for a_, b_ in zip(ia, ib):
            wfn.add_occs(np.array([occ_lists[a_], occ_lists[b_]], dtype=pyci.c_long))
        out_a, out_b = np.nonzero(~inbag)
        for a_, b_ in zip(out_a, out_b):
            wfn.add_occs(np.array([occ_lists[a_], occ_lists[b_]], dtype=pyci.c_long))
        op = pyci.sparse_op(ham, wfn, nrow=nbag, ncol=len(wfn), symmetric=False)
        Hrows = sparse.csr_matrix((op.data(), op.indices(), op.indptr()), shape=op.shape)
        r_all = Hrows.T @ c
        e_exp = float(c @ r_all[:nbag])
        shift = ecore if abs(e_exp + ecore - E0) < abs(e_exp - E0) else 0.0
        e_err = e_exp + shift - E0
        r_out = r_all[nbag:]
        c_cut = np.where(np.abs(c) >= COEFF_CUTOFF, c, 0.0)
        r_out_cut = (Hrows.T @ c_cut)[nbag:]
        conn_out = conn[out_a, out_b]; lab_out = lab[out_a, out_b]; hd_out = hdiag[out_a, out_b]
        agg["max_r_off_connected"] = max(agg["max_r_off_connected"], float(np.abs(r_out[~conn_out]).max()) if (~conn_out).any() else 0.0)
        agg["sub_cutoff_coeffs"] += int((np.abs(c) < COEFF_CUTOFF).sum())
        sel = conn_out
        labs, inv = np.unique(lab_out[sel], return_inverse=True)
        dres = dict(zip(labs.tolist(), np.bincount(inv, weights=r_out[sel] ** 2).tolist()))
        den = hd_out[sel] - E0; ok = den >= DIV_GUARD
        pt = dict(zip(labs.tolist(), np.bincount(inv, weights=np.where(ok, r_out[sel] ** 2 / np.where(ok, den, 1.0), 0.0), minlength=len(labs)).tolist()))
        pt_cut = dict(zip(labs.tolist(), np.bincount(inv, weights=np.where(ok, r_out_cut[sel] ** 2 / np.where(ok, den, 1.0), 0.0), minlength=len(labs)).tolist()))
        labs_o, inv_o = np.unique(lab_out, return_inverse=True)
        n_out = dict(zip(labs_o.tolist(), np.bincount(inv_o).tolist()))
        gmask = hd_out - E0 < DIV_GUARD
        n_guard = dict(zip(labs_o.tolist(), np.bincount(inv_o, weights=gmask.astype(float)).astype(int).tolist()))
        n_guard_nz = dict(zip(labs_o.tolist(), np.bincount(inv_o, weights=(gmask & (np.abs(r_out) > 1e-12)).astype(float)).astype(int).tolist()))
        bag_labels = set(np.unique(lab[ia, ib]).tolist())
        h = hist[r + 1]
        rec = {u: float(row["admission_support_residual_norm"]) for u, row in h.items() if row["admission_support_residual_norm"] not in ("", "None")}
        active_prev = {u for u, row in hist[r].items() if row["active"] == "1"}
        active_now = {u for u, row in h.items() if row["active"] == "1"}
        newly = active_now - active_prev
        line = f"{tagshort}|psi0 r{r} bag {nbag}|E err {e_err:.0e}"
        agg["rounds"] += 1
        agg["admitted_without_bag_det"] += len([u for u in active_prev if uid_mask[u] not in bag_labels])
        if rec:
            absd = [abs(dres.get(uid_mask[u], 0.0) - v) for u, v in rec.items()]
            reld = [abs(dres.get(uid_mask[u], 0.0) - v) / v for u, v in rec.items() if v > 1e-14]
            nonzero = sum(1 for v in rec.values() if v != 0.0)
            matched = sum(1 for u, v in rec.items() if v != 0.0 and abs(dres.get(uid_mask[u], 0.0) - v) <= 1e-9 * abs(v) + 1e-20)
            not_adm = [u for u in uid_mask if u not in active_prev]
            unscored = [u for u in not_adm if u not in rec]
            mu = max([dres.get(uid_mask[u], 0.0) for u in unscored], default=0.0)
            line += f"|ADM rec {len(rec)} nz {nonzero} match {matched} maxabs {max(absd):.1e} maxrel {max(reld, default=0):.1e}|prefilter-dropped {len(unscored)} maxDres {mu:.1e}"
            agg["adm_records"] += len(rec); agg["adm_nonzero"] += nonzero; agg["adm_matched"] += matched
            agg["adm_max_abs"] = max(agg["adm_max_abs"], max(absd)); agg["adm_max_rel"] = max(agg["adm_max_rel"], max(reld, default=0))
            agg["prefilter_dropped"] += len(unscored); agg["prefilter_dropped_max"] = max(agg["prefilter_dropped_max"], mu)
            if gate == "Dres":
                mine_pass = {u for u in not_adm if dres.get(uid_mask[u], 0.0) > thresh}
                run_pass = {u for u, v in rec.items() if v > thresh}
                unst = sorted([(bin(l).count("1"), v) for l, v in dres.items() if l not in stored and v > thresh])
                line += f"|admitted run {len(newly)} rec>thr {len(run_pass)} mine {len(mine_pass)} missed {len(newly - mine_pass)} extra {len(mine_pass - newly)} unstored>thr {len(unst)}"
                agg["run_admitted"] += len(newly); agg["missed"] += len(newly - mine_pass); agg["extra"] += len(mine_pass - newly); agg["unstored_above"] += len(unst)
                agg["min_rel_dist_to_threshold"] = min(agg["min_rel_dist_to_threshold"], min(abs(v - thresh) / thresh for v in rec.values()))
        dg = diag.get(r + 1, {})
        if dg and is_en and noamp:
            absd = []; reld = []; ce = ge = grec = gnz = 0; cuteff = 0.0
            for u, row in dg.items():
                l = uid_mask[u]; v = float(row["score"]); mine = pt.get(l, 0.0)
                absd.append(abs(mine - v)); cuteff = max(cuteff, abs(pt_cut.get(l, 0.0) - mine))
                if v > 1e-16:
                    reld.append(abs(mine - v) / v)
                ce += int(int(row["candidates"]) == n_out.get(l, 0)); ge += int(int(row["skipped_by_guard"]) == n_guard.get(l, 0)); grec += int(row["skipped_by_guard"]); gnz += n_guard_nz.get(l, 0)
            wu = max(dg, key=lambda u: abs(pt.get(uid_mask[u], 0.0) - float(dg[u]["score"])))
            wsel = sel & (lab_out == uid_mask[wu]) & (np.abs(r_out) > 1e-12)
            wden = hd_out[wsel] - E0
            wpos = wden[wden >= DIV_GUARD]
            line += f"|PT states {len(dg)} cand= {ce} guard= {ge} guardrec {grec} (r!=0: {gnz}) maxabs {max(absd):.1e} maxrel {max(reld, default=0):.1e}"
            line += f"|worst row score {float(dg[wu]['score']):.6e} mine {pt.get(uid_mask[wu], 0.0):.6e} min positive denominator in that label {wpos.min() if wpos.size else float('nan'):.2e} Ha; min |den| over all scored candidates with r!=0: {np.abs((hd_out - E0)[sel & (np.abs(r_out) > 1e-12)]).min():.2e} Ha"
            # shot allocation of round r+1 from the scores (floor + largest remainder, as _distribute_weighted)
            def distribute(w, budget):
                raw = w * budget; alloc = np.floor(raw).astype(int); short = budget - alloc.sum()
                if short > 0:
                    for i in np.argsort(raw - alloc)[::-1][:int(short)]:
                        alloc[i] += 1
                return alloc
            us = list(dg.keys())
            rec_s = np.array([float(dg[u]["score"]) for u in us]); my_s = np.array([pt.get(uid_mask[u], 0.0) for u in us])
            shots_rec = np.array([int(h[u]["shots_adapt"]) for u in us]); bud = int(shots_rec.sum())
            if bud > 0 and rec_s.sum() > 0 and my_s.sum() > 0:
                a_rec = distribute(rec_s / rec_s.sum(), bud); a_mine = distribute(my_s / my_s.sum(), bud)
                agg["alloc_rounds"] = agg.get("alloc_rounds", 0) + 1; agg["alloc_states"] = agg.get("alloc_states", 0) + len(us)
                agg["alloc_shots"] = agg.get("alloc_shots", 0) + bud
                agg["alloc_reimpl_vs_recorded_states_differ"] = agg.get("alloc_reimpl_vs_recorded_states_differ", 0) + int((a_rec != shots_rec).sum())
                agg["alloc_onepass_vs_recorded_states_differ"] = agg.get("alloc_onepass_vs_recorded_states_differ", 0) + int((a_mine != shots_rec).sum())
                agg["alloc_onepass_shots_moved"] = agg.get("alloc_onepass_shots_moved", 0) + int(np.abs(a_mine - shots_rec).sum() // 2)
                line += f"|ALLOC budget {bud} reimpl-diff {int((a_rec != shots_rec).sum())} onepass-diff {int((a_mine != shots_rec).sum())}"
            agg["pt_states"] += len(dg); agg["pt_cand_equal"] += ce; agg["pt_guard_equal"] += ge; agg["pt_guard_rec"] += grec; agg["guard_nonzero_r"] += gnz
            agg["pt_max_abs"] = max(agg["pt_max_abs"], max(absd)); agg["pt_max_rel"] = max(agg["pt_max_rel"], max(reld, default=0)); agg["pt_cutoff_effect"] = max(agg["pt_cutoff_effect"], cuteff)
        print(line)
        del op, Hrows, wfn
print("AGG", {k: (f"{v:.3e}" if isinstance(v, float) else v) for k, v in agg.items()}, "| s", round(time.time() - t00, 1))
