# Good-UCB scorer (`en_bandit_goodturing_ucb`): approximate scoring that does not go stale (opened 2026-10-06)

Status 2026-12-13: still not started; a future plan. The loop that decides its own rounds and shots refuses every scorer that scores a
never-sampled state 0 (`adaptive_round_policies.SCORERS_BLIND_TO_NEVER_SAMPLED_STATES`, bug ledger R-55), and exact PT without
amplitude access allocates its shots (owner, 2026-11-23), so this design would have to be restated for that loop before it starts.

Status: **planned, not implemented, nothing run.** It starts after the round-1 refactoring (`plan_2026-10-06_unify_first_round_share.md`)
has landed (implemented 2026-10-07). Deferred by the owner (2026-10-07) to a separate session. The design and analysis below are declared before any implementation or data; changes after this point are recorded as revisions
with their date and reason.

## 1. The question

Can an approximate (amplitude-free) scorer beat uniform sampling? The approximate scorers we have (MLE, block and Good-Turing deflated PT)
lose to uniform sampling or tie with it (`docs/31_RESULTS__NEGATIVE_RESULTS.md` A1, A2, A8). One cause is measured: they go **stale**.
- **A state with no draws scores exactly 0** at β = 0. So does a sampled state that found nothing new in its window, for MLE and block (bug ledger O-6). A state scored 0 gets no shots and therefore never produces the data that would change its score: zero is absorbing.
- **The two patches tried so far are blunt:**
  - `--exploration`, a uniform slice of every round, is untargeted, never fades, and is now retired (plan revision 7).
  - `--beta`, the SW-UCB bonus, adds a dimensionless term (about 1e-2) to scores in Ha (about 1e-6), so it swamps the signal and allocation becomes inverse-count spreading (A6).
- **Under gradual sector growth** the zero makes every sector opened after round 1 unreachable. The refactoring therefore refuses the existing approximate scorers under growth.

## 2. The method

**Source:** this is the *optimal discovery* problem. Several sources (here, states) each draw from their own distribution, and the goal is to find as many new items (determinants) as possible. Good-UCB solves it: S. Bubeck, D. Ernst and A. Garivier, "Optimal discovery with probabilistic expert advice", arXiv:1110.5447 (2011); the text below was checked against that preprint on 2026-10-06.
- **Index of source i at time t:** R̂_i + c·sqrt(log t / n_i). Here R̂_i = U_i / n_i is the Good–Turing estimate of its missing mass (the probability that its next draw is new), and n_i is the number of draws from i.
- **U_i counts singletons:** items drawn exactly once by source i and exactly once over all sources. The global condition matters only when sources share items; ours do not (next bullet).
- **The algorithm** samples every source once first, then always picks the largest index.
- **The paper's simulations use c = 1/2,** "a rather conservative choice": every confidence bound contained the true missing mass. A smaller c is suggested when the remaining missing mass is small.
- **Our states have disjoint supports**, the paper's assumption (i). A pair rotation moves doubly occupied pairs and leaves the singly occupied orbitals alone. The sampled CSFs have one CSF per open-shell pattern (`l_pair_ex=False`, `l_single_spin_coupling=True`), so each state's determinants all carry its own open-shell pattern, and spin completion stays inside it.
  - Checked on every UCSF cache on 2026-10-06: N2 10o (466 states, 56,952 determinants) and Fe2S2 (512 states, 63,504, the whole 10e10o space) each have 0 determinants in more than one state.
  - The states therefore partition the determinant space, and a determinant can only ever be discovered by its own state.
- **The paper proves** Good-UCB macroscopically optimal (it reaches the clairvoyant policy's discovery curve) under assumptions (i) disjoint supports, (ii) finite supports of equal size and (iii) uniform draws. (i) holds here; (ii) and (iii) do not. Its experiments suggest the behaviour survives without them.
- **Our states are coupled,** through the shared ground state rather than through shared determinants: every state's determinants enter one diagonalization, so a determinant's value depends on what the other states have found. The paper's items have fixed values.

**Our existing Good-Turing scorer is already half of this.** Its round score is (1/n_i)·Σ over singletons of q_d, with q_d = c_d²(h_dd − E0)/(1 − c_d²) the deflated leave-one-out energy. That equals (U_i/n_i) × (mean q_d over the singletons): a missing mass times an energy per new determinant. The bonus is missing. Counting singletons per state is already the paper's U, because supports are disjoint.

**The new scorer.** Each round, for every active state i:

    score_i = min(1, U_i/n_i + c * sqrt(ln T / n_i)) * e_i

- **n_i:** cumulative draws from state i (`snap.samples_drawn`). With n_i = 0 the bound is 1: all of the state's mass is unseen.
- **U_i:** determinants drawn exactly once by state i (`snap.draw_counts`), as in the existing Good-Turing scorer. With disjoint supports this equals the paper's global count, and no global bookkeeping is needed.
  - Determinants added only by spin completion count as discovered.
- **T:** cumulative draws over all states before this round. This is the same T the SW-UCB core already receives.
- **e_i:** the mean q_d over state i's singletons. If state i has none (never sampled, or exhausted), the pooled mean of q_d over all states' singletons is used instead (empirical Bayes: a state without evidence is assumed average, neither zero nor infinite). If no state has a singleton, every score is equal and the round is uniform over the active states.
- **c = 0.5,** the paper's value, fixed now and not tuned.
- **No window and no β:** the missing mass is a property of the cumulative draws, so the sliding window does not apply.

**Allocation:** proportional to the scores over each round's batch, as for the other scorers. The paper picks the argmax one draw at a time; batching is our deviation and is reported as such.

**Properties:**
- The bonus lives on a probability in [0, 1], so A6's scale mismatch cannot occur.
- A never-sampled state is funded at the level of an average state with all its mass unseen.
- An exhausted state keeps a bonus that shrinks as sqrt(ln T / n_i), so it is revisited less and less often.
- Nothing interacts with `first_round_uniform_frac`.
- It is deterministic, so seed-paired designs still work.

**Implementation:**
- A new method, `en_bandit_goodturing_ucb`, in `utils_sample_reallocation_optimized.py`, reusing the Good-Turing q_d code. The existing scorers are unchanged, so every past result stays reproducible.
- Registered in `main.py`, the driver and `sqdlab/registry.py` (label "Good-UCB deflated PT").
- Allowed under `--gradual_sector_growth`.

**Unit tests:**
- n_i = 0 gives the bound 1 and the pooled e_i.
- Disjoint supports: an assertion in the scorer's first call that no determinant belongs to two states, so a future change to CSF generation that breaks the partition fails loudly.
- The index equals the formula on a hand-built snapshot.
- With growth on H4, an opened sector is funded in the round it opens.
- Determinism under per-state seeding.

## 3. Experiment (declared 2026-10-06, before implementation)

**Setting:** the main-text candidate.
- R = 9, `first_round_uniform_frac = "1/3"` (formerly e = 0.25 in round 1), W not applicable.
- EN-CSF angles, full seniority set, completion between rounds off, final analytical rotation, per-state seeding, the same seeds as the important re-runs (`seed_salt` n2 / fe2s2).

**Arms** (only the new scorer is run; the references exist):

| arm | source |
|---|---|
| Good-UCB, c = 0.5 (new) | new study `studies/{n2,fe2s2}_goodturing_ucb.toml` |
| Good-Turing (existing scorer) | `exploration_first_round` study, e = 0.25, R = 9 block |
| exact PT without amplitude access | same block |
| uniform sampling | important re-runs, main experiment |

**Systems and budgets:**
- N2 1.10 and 2.50 A (HF frame) and Fe2S2 (CASSCF frame).
- 1e4, 1e5 and 1e6 shots.
- Replicates 1-3 first, which gives 6 N2 units and 3 Fe2S2 units, the owner's default for exploratory compute.

**Primary contrast:** Good-UCB against uniform sampling, per study.
- Unit = (system, replicate); unit log difference = mean over budgets of log err(Good-UCB) − log err(uniform).
- Fold = exp of the mean; Wilcoxon signed-rank; BH over the two studies.

**Secondary (descriptive):**
- Good-UCB against the existing Good-Turing scorer and against exact PT, per budget.
- The share of states never funded after round 1 (round files).
- The number of determinants found per shot.

**Decision rule:**
- **With replicates 1-3:** report descriptively. Fe2S2 cannot reach significance with 3 units (smallest p 0.25).
- **Extension, once:** if Good-UCB is better than uniform in a study (fold < 1), run fresh replicates for that study: 4-10 for Fe2S2 (7 units) and 4-8 for N2 (2 geometries × 5 = 10 units).
  - The N2 uniform reference exists only for replicates 1-5, so uniform sampling also runs for replicates 6-8 (cheap).
  - The confirmatory test uses only the fresh replicates, because replicates 1-3 selected the extension. This avoids the reuse problem of the exploration-share confirmation. The smallest attainable p is 0.016 with 7 units and 0.002 with 10.
  - Success in a study: fold < 1 with q < 0.05 on the fresh replicates. The all-replicate numbers are reported alongside.
- **If Good-UCB is not better than uniform in either study:** record it in `31_RESULTS__NEGATIVE_RESULTS.md` (A-series) with its scope.

**Secondary arm under growth** (after the primary result, with the owner's go):
- N2 10o, `--gradual_sector_growth` from {0}, step 2, against exact PT under the same growth.
  (Revision 2026-10-07: "two expansions" dropped. The plan's revision 8 retired `--sector_expansions`; growth now runs until every built
  sector is active, so from {0} with step 2 it reaches Ω = 6 in round 4 and needs R ≥ 4.)
- It shows whether opened sectors get funded. Descriptive only.

**Not decided here:**
- A second c (the paper suggests a smaller c when the missing mass is small). If c = 0.5 looks too conservative, a c = 0.1 arm is declared in a dated revision before it runs.

## 4. Cost

From the important re-runs' Good-Turing run times (the cost per run should be about the same):
- N2: about 60-95 s per run, so 2 geometries × 3 budgets × 3 replicates is about 30 min of CPU.
- Fe2S2: about 260-350 s per run, so 3 budgets × 3 replicates is about 45 min of CPU.
- The replicates 1-3 stage is about 1.3 CPU-h; the extension adds about 3-4 CPU-h (plus a few minutes of N2 uniform runs).

## 5. Revisions

- **2026-10-06, before any implementation (owner):** the first draft counted singletons over all states, on the wrong assumption that states share determinants. They do not: the supports are disjoint, as checked on every UCSF cache. Singletons are counted per state (unchanged from the existing scorer), the global bookkeeping is dropped, and a partition assertion is added.
