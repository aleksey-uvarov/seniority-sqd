> **Status (2026-09-30): superseded scratch note** (a pasted chat transcript). Its round-off diagnosis was wrong: the cause was
> the determinant phase convention. Outcome: `docs/investigations/2026-09-15_adaptive_scorer_gauge_and_approximate_scorers.md`.

Log, per skipped candidate: the actual value of en_denom (not just whether it tripped the guard) and whether d was skipped by en_denom_floor vs. contributed a real term. If late-round en_denom values cluster tightly near zero (genuinely near-degenerate diagonal energies, both positive and negative), that confirms the "physical near-degeneracy" story. If instead you see a lot of candidates with en_denom comfortably above 1e-12 but still contributing near-zero-magnitude junk terms (i.e., the sum is technically nonzero but so small it's indistinguishable from zero in practice), that would mean the round-off floor in the numerator is also doing damage independent of the denominator guard.


wait but how do we fix this?

Thought for 1m 4s
Two different fixes, because they're two different diseases — one is a well-defined code change, the other is a design decision that still needs to be made.

loo: replace _sigma_d's brute-force loop with matvec
The fix is already validated — Test 1a's method 2 is the fix, you just need to wire it into production instead of a standalone script.

What has to change:

Expose op (the pyci sparse Hamiltonian operator) out of the diagonalizer. Right now make_pyci_diagonalizer's diagonalize() builds op internally and only returns (E0, vec) — op never leaves the function. You need it to survive past the call. Cleanest way: mirror the existing try/except TypeError shim already used for the tol kwarg at the round-loop call site (line 344–350) — add an optional return_op=True path so old call sites (en's scorer setup, main.py, orbital_rotation_utils.py) keep getting a 2-tuple unchanged, while the round loop opts in to the 3-tuple.
Cache it once per round, right next to _E0/_vec. Same spot where diag_cache['_E0']/diag_cache['_vec'] get set (~line 351), add diag_cache['_op'] = op, and propagate it into GlobalContext alongside ground_state_energy/ground_state_vector (e.g. ctx.hamiltonian_op).
Compute the full residual vector once per round, not once per determinant. This is the actual fix, and it's a bigger structural improvement than it looks:
python
   Hpsi = ctx.hamiltonian_op.matvec(gs_coeffs) + args.Enuc * gs_coeffs
one sparse matvec over the whole bag. Then for any d in the bag, sigma_d = Hpsi[bag_dec_to_idx[d]] — an O(1) array lookup. This replaces the entire nested Python loop in _sigma_d (currently O(bag_size) Helm_between_SDs calls, called separately for every newly-revealed d for every state every round). Compute Hpsi once in the round loop (same place _E0/_vec get computed) and stash it in ctx too — every state's loo scorer call just indexes into the same precomputed array. That's both the numerical fix (residual now tracks tol down to 1e-14, per Test 1a) and a significant speedup, since you go from O(states × new_dets_per_state × bag_size) work per round to one O(nnz(H)) matvec per round.

h_dd (the diagonal element used in the deflation subtraction) isn't implicated by Test 1 — it's a single Helm_between_SDs call, not a summation — so leave _cached_hdiag alone unless a similar residual check flags it later.
Validation, cheaply: you already built the comparison harness for Test 1a. Point it at the new matvec-based _sigma_d instead of the brute-force one and confirm the residual now scales with tol the way the matvec column already did (1e-10 at tol=1e-8, down to ~1e-15 at tol=1e-14) rather than plateauing at 6.6e-4. Then re-run the actual production grid (frac_zero, distinct scores, and — the number that actually matters — geometric-mean |dE| vs FCI, EN_CSF condition) to see whether loo now beats uniform, which is the real test of whether this was the whole story or one of several problems.

block: no code-level fix exists yet — this is a design decision
Test 1b's finding was that at realistic batch sizes (n=1–10 newly-revealed determinants), the true energy contribution of removing that batch is itself at or below float64 noise — not hidden below solver tolerance, genuinely too small to resolve at double precision no matter how tight tol goes. That means there's no equivalent of "read the residual more cleverly" available — the signal you're trying to measure doesn't reliably exist at that batch size, full stop. So this isn't a bug to patch, it's "the current design asks for a per-round, per-state, small-batch signal that mostly doesn't exist at that granularity."

Options, roughly in order of how much they change the algorithm:

Widen the removed batch before scoring. Instead of leave-out-diagonalizing just this round's freshly-revealed N_alpha^{(r-1)}, accumulate a state's newly-revealed determinants over the last several rounds and block-score the union. Table 1b shows this should work — n=10 is ~1.5e-12 (barely above the ~1e-13 floor), but 5%-of-pool (n=327) resolves cleanly to 1.86e-7. The n=30/50/100 sweep already on your list is exactly what tells you the minimum batch size that clears the floor with real margin (say 10–100x), which then tells you how many rounds you need to accumulate before a state is even eligible to be block-scored.
Decouple scoring cadence from allocation cadence. Reallocate shots every round as now, but only re-run the block leave-out (and update that state's G_hat) every W rounds, once enough new determinants have piled up. This is a real design change, not a parameter tweak — it interacts with the SW-UCB sliding window (window=1 in production right now) and with how "freshness" of a score is defined, so it needs its own pass rather than a one-line fix.
Don't fix block at all, ship the loo fix, and treat block as parked if loo alone is enough to clear uniform. Given en's ~2x advantage over uniform is the actual target and loo's failure looks like the cleaner, more mechanistically-understood bug, it may be worth checking whether a fixed loo gets you most of the way there before investing in block's redesign at all.
I'd sequence it as: land the loo matvec fix (cheap, well-understood, already validated) → re-run the production grid → decide whether block's redesign is still worth doing based on how close loo alone gets you to en's numbers.