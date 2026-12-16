# The order of pair excitations in a UCSF

**Status (2026-11-17):** open. One page for the whole question. It replaces the 2026-11-15 report and folds in the 2026-10-26
study (both kept in git, Appendix B). Owner decisions so far: R0-exact-fast becomes the default order (later session; bug ledger
O-32); every further test uses the $\pi/5$ cap; orders are judged one-sided; R3b and R3b-$\psi_0$ are dropped (Appendix D).
At $10^6$-$10^7$ shots the orders are equivalent in accuracy (§6, paired). **Experiments wrapped up 2026-11-17; the owner's top
two orders are Fermi distance and the two-dimensional subspace order** (Summary, §10). The three-dimensional subspace order,
tried 2026-11-17, fails $\mathrm{Fe_2S_2}$ (§8). Nothing is running.

## Summary

- **What the order is.** A UCSF applies one pair rotation per pair excitation $i \to a$. The rotations do not commute, so the
  order changes the amplitudes, never the determinant list. It matters only for $|c|^2$ draws, and most under the $\pi/4$ cap
  (§1).
- **R0, the original order**, ranks pairs by how much each lowers the ground energy of the whole CSF pool (§2). It costs one
  pool-sized eigenproblem per pair: 10 min per $\mathrm{N_2}$ (10e,10o) pool, 3-6 h per screened $\mathrm{N_2}$ (10e,14o) pool on
  5 cores.
- **R0-exact-fast** computes the same number exactly in seconds, from one diagonalization and a scalar equation per pair (§3). It
  reproduces R0 except where two pairs tie to $10^{-10}$ Ha, and gives identical energies in all 170 (10e,10o) runs. To become
  the default.
- **13 alternatives were proposed, 11 scored offline, 10 end to end** (§4).
- **Judged one-sided** (owner): an order fails only if it is worse than R0, by more than 5 % in some budget's median (§5).
- **Who won (§6).** $\pi/4$: R0-exact-fast reproduces R0; the lowest errors come from other orders (diagonal gap on
  $\mathrm{Fe_2S_2}$, ×0.53; random orders on stretched $\mathrm{N_2}$ (10e,14o)). $\pi/5$: the order hardly matters
  ($\mathrm{Fe_2S_2}$: every order 0.203-0.206 mHa). Uncapped: untested. Paired at $10^6$-$10^7$, every cheap order is within a
  few per cent of the reference (×0.985-1.038); random matches on average, but single random orders reach ×1.23.
- **Scaling (§7).** Every order is polynomial in the pool size $K$, but $K$ grows like $2^{n-1}$; and the UCSF state itself is
  exponential in $n$ whatever the order. What separates orders is whether they need the whole pool (global) or only the label
  (local). The two energy-based local orders have a closed form in $n \times n$ integrals: $O(n^2 \log n)$ per label (§8).
- **On demand, with UCSFs on hardware (§8),** only local orders qualify. The diagonal gap fails at stretched $\mathrm{N_2}$
  (10e,10o) under $\pi/4$ (×1.8). A new local order, the two-dimensional subspace eigenvalue, adds the coupling $(ia|ia)$; at
  $\pi/5$ it is within seed noise at (10e,10o) and passes at $\mathrm{N_2}$ (10e,14o), where the gap misses by one cell at ×1.052,
  at the edge of R0-exact-fast's own seed noise (medians up to ×1.050).
- **Owner's top two (2026-11-17): Fermi distance and the two-dimensional subspace order** (§10). Both are local.
  - Paired at $10^6$-$10^7$, $\pi/5$ ($\mathrm{N_2}$ (10e,10o) / $\mathrm{Fe_2S_2}$ (10e,10o) / $\mathrm{N_2}$ (10e,14o)):
    Fermi ×1.003 / ×0.985 / ×0.985, 2D subspace ×1.028 / ×0.988 / ×1.005.
  - One-sided at $\pi/5$: both pass $\mathrm{N_2}$ (10e,14o). The 2D order passes $\mathrm{Fe_2S_2}$. Fermi, an orbital-index
    order there, misses one cell (×1.100 at $10^5$, beyond R0's own noise). At $\mathrm{N_2}$ (10e,10o) both have cells above
    1.05, all within R0's own noise (R0 against itself: up to ×1.108).
  - Cost: Fermi needs only the label and an energy-ordered frame (milliseconds). The 2D order needs $h_{qq}$, $J_{pq}$, $K_{pq}$:
    $O(n^2 \log n)$ per label in closed form, seconds as implemented today.
  - Tried and not pursued: the three-dimensional subspace order (2026-11-17), which fails $\mathrm{Fe_2S_2}$ (§8).

## 1. When does the order matter?

A UCSF for open-shell label $b$ (the set of singly occupied orbitals) is

$$
|U_b\rangle = e^{\theta_{P_b} G_{P_b}} \cdots e^{\theta_2 G_2}\, e^{\theta_1 G_1}\, |\Phi_b\rangle ,
$$

where $\Phi_b$ is one CSF on $b$, $G_k$ moves the doubly occupied pair $i_k$ to the empty orbital $a_k$, and $\theta_k$ are the
EN-CSF angles. Every pair is kept; the order only decides which pair is $k = 1$ (applied first, on $\Phi_b$) through $k = P_b$
(applied last).
- **Same determinants in every order** (checked in every pool): each UCSF lists its label's complete $M_S = 0$ determinant set.
- **Different amplitudes.** Rotations that share an orbital do not commute. With large angles the order decides where a label's
  weight goes; one sector-local order (R1) moved a heavy closed-shell determinant from probability 0.054 to $3.5 \times 10^{-5}$
  (§6).
- **$|c|^2$ draws only.** Admission by $D_\mathrm{res}$ and exact PT without amplitude access read only the determinant lists.
  With flat draws within each state (equal probability for every listed determinant) nothing reads an amplitude, so the order is
  irrelevant and a label built on demand is just its determinant list.
- **The $\pi/4$ cap** makes some configurations cancel exactly (bug ledger O-36), and which ones cancel depends on the order. This
  is why orders differ more at $\pi/4$ than at $\pi/5$.

## 2. How was the order computed originally? (R0)

The pool has one CSF per label, with projector and pool Hamiltonian

$$
P = \sum_c |\Phi_c\rangle\langle\Phi_c| , \qquad P \hat H P = \sum_m E_m\, |\chi_m\rangle\langle\chi_m| ,
$$

and ground state $E_0$, $\chi_0$. For label $b$ and pair $i \to a$, the pair-excited CSF $x = \Phi_b^{ia}$ has the same label but
lies outside the pool ($Px = 0$); $\varepsilon = \langle x|\hat H|x\rangle$ 
R0 adds $x$ to the pool and measures the drop of the lowest eigenvalue:

$$
\Delta_b(ia) = \lambda_\mathrm{min}(P_x \hat H P_x) - \lambda_\mathrm{min}(P \hat H P) \le 0 , \qquad P_x = P + |x\rangle\langle x| .
$$

Pairs are applied largest lowering first ($k = 1$ is the most negative $\Delta_b$); lowerings within $10^{-10}$ Ha count as ties,
ordered by pair index. Equivalently (Löwdin partitioning), $\lambda = E_0 + \Delta_b(ia)$ is the lowest root of the secular
equation

$$
\lambda - \varepsilon = \sum_m \frac{|\langle\chi_m|\hat H|x\rangle|^2}{\lambda - E_m} ,
$$

which involves every eigenpair of the pool: the order of one label depends on all $K$ labels.

## 3. Why is R0-exact-fast so much faster than R0?

They compute the same $\Delta_b(ia)$.
- **R0, per pair:** copy $P\hat HP$ into a new dense $(K+1) \times (K+1)$ matrix, fill its new row with $K$ matrix elements
  computed one by one in Python (Slater-Condon between CSFs), and find its lowest eigenvalue iteratively. $\mathrm{N_2}$ (10e,10o):
  3,520 pairs × (512 elements + one eigensolve of size 513). Unscreened $\mathrm{N_2}$ (10e,14o): 75,029 pairs × (8,100
  elements + size 8,101), estimated at days.
- **R0-exact-fast:** every one of those matrices shares the block $P\hat HP$. Diagonalize it once; in its eigenbasis each bordered
  matrix is an arrowhead (diagonal $E_m$ plus one row $g_m = \langle\chi_m|\hat H|x\rangle$), whose lowest eigenvalue is exactly
  the lowest root of the secular equation above, found by bisection. All matrix elements come from one compiled sparse PyCI
  operator ($C^\mathsf{T} H_\mathrm{det}\, C$).
- **Exact, not approximate:** the orders agree except at near-ties inside R0's own $10^{-10}$ Ha band, which R0's iterative
  solver decides ($\mathrm{Fe_2S_2}$ 2 of 512 labels, screened (10e,14o) 2-5 per geometry). Cost: $O(K^3 + K^2 \bar P)$ instead
  of $O(K^3 \bar P)$ ($\bar P$ = pairs per label).

| pool | R0, whole warm-up | R0-exact-fast, pair ordering |
|---|---|---|
| $\mathrm{N_2}$ (10e,10o), 512 labels | 575-581 s (1 core) | 2-3 s |
| $\mathrm{Fe_2S_2}$ (10e,10o), 512 labels | 667 s (1 core) | 2-3 s |
| $\mathrm{N_2}$ (10e,14o) screened, 1,492-1,753 labels | 11,697 / 15,315 / 20,267 s (5 cores each; 1.10 / 1.50 / 2.50 Å) | 35-51 s |
| $\mathrm{N_2}$ (10e,14o) unscreened, 8,100 labels | days (estimate) | 740 s (of it `eigh` 58 s) |

## 4. How many alternatives were proposed, scored offline, and scored end to end?

Three rounds: 2026-10-26 (before the $\pi/4$ cap applied to every angle; one replicate in most cells), 2026-11-15 ($\pi/4$ and
$\pi/5$, 5 replicates at (10e,10o), 3 at (10e,14o)), 2026-11-16 ($\pi/5$). "Local" = needs only the label itself.

| order | idea | local? | offline | end to end |
|---|---|---|---|---|
| R1 | the pair pool's amplitude order, same for every label | yes | 10-26 | 10-26 |
| R2 | the label's own EN-CSF angles, largest first | yes | 10-26 | 10-26 |
| R3a | two-state lowering of $x$ against $\psi_\mathrm{ref}$ | yes | 10-26 | no (failed offline) |
| R3b | two-state lowering of $x$ against the pool ground state $\chi_0$ (R0's $m = 0$ term); dropped 11-16 (Appendix D) | no | 10-26, 11-15 | 11-15 |
| R0-exact-fast | R0's lowering from the secular equation | no | 11-15 | 11-15 |
| diagonal energy gap | ascending $g_{ia} = \varepsilon - \langle\Phi_b \vert \hat H \vert \Phi_b\rangle$ (no coupling; §8) | yes | 11-15, 11-16 | 11-15, 11-16 |
| Fermi distance | ascending $(i_F - i) + (a - a_F)$ in orbital index; energy-ordered frames only ($\mathrm{Fe_2S_2}$ by index, owner's test 11-16) | yes | 11-15 | 11-15, 11-16 |
| random, 5 seeds | the null | yes | 11-15 | 11-15 |
| R3b-$\psi_0$ | two-state lowering against $\psi_\mathrm{ref}$ (round 1) or the round's $\psi_0$; dropped 11-16 (Appendix D) | yes | 11-15 | 11-15 (owner added) |
| two-dimensional subspace eigenvalue | lowest eigenvalue of $\hat H$ in $\mathrm{span}\{\Phi_b, x\}$: the gap plus the coupling $\langle\Phi_b \vert \hat H \vert x\rangle = \pm(ia \vert ia)$ (§8) | yes | 11-16 | 11-16 |
| three-dimensional subspace eigenvalue | lowering $x$ adds to $\lambda_\mathrm{min}$ of $\hat H$ on $\mathrm{span}\{\psi, \Phi_b\}$, $\psi = \psi_\mathrm{ref}$ (round 1) or $\psi_0$ (rebuilds); ties by the 2D-subspace order (§8) | yes, apart from $\psi_0$ | 11-17 (round 1) | 11-17, (10e,10o) |
| orbital-energy gap $\epsilon_a - \epsilon_i$ | needs canonical orbitals | yes | dropped (owner) | — |
| pCCD pair amplitudes | rank $i \to a$ by $\lvert t_i^a \rvert$ of one pCCD solve | yes | proposed 11-16, not built | — |

13 proposed, 11 scored offline, 10 end to end. The owner added Fermi, the diagonal gap and R3b-$\psi_0$ end to end although they
failed offline.

The diagonal gap is ordering by the pair-excited CSF's own energy: $\langle\Phi_b|\hat H|\Phi_b\rangle$ is the same for every pair
of label $b$, and pairs are ordered only within a label, so ascending $\varepsilon - \langle\Phi_b|\hat H|\Phi_b\rangle$ is
ascending $\varepsilon = \langle\Phi_b^{ia}|\hat H|\Phi_b^{ia}\rangle$. The lowest-energy $\Phi_b^{ia}$ is applied first
(innermost, on $\Phi_b$). It ranks by the two-state lowering only if every pair had the same coupling (§8).

## 5. How is an order judged? ("what is a miss")

Per cell (system, geometry, cap, shot budget): the paired ratio $\mathrm{err}_\mathrm{order} / \mathrm{err}_\mathrm{R0}$ per
replicate (same seed), after the orbital rotation, against FCI; then the median over replicates.
- **Declared rule (11-15), two-sided:** every cell's median in $[0.95, 1.05]$, no systematic sign, admitted-label Jaccard
  $\ge 0.9$. It counted being better than R0 as a miss.
- **Owner, 2026-11-16, one-sided:** a cell fails only if its median exceeds 1.05; a system fails if any cell fails or every
  replicate of every cell is above R0. Cells below 0.95 are reported as better.
- **Noise floor.** R0 against itself at the next replicate's seed is worse than 1.05 in 4 / 3 of 12 $\mathrm{N_2}$ (10e,10o) cells
  ($\pi/4$ / $\pi/5$); single ratios span 0.63-1.71. Seeds are not common random numbers once an order reorders a state's
  determinants, so on $\mathrm{N_2}$ (10e,10o) ±5 % partly measures noise. A cell where every replicate is worse is the stronger
  signal.

## 6. Who won under each cap?

"Reproduces R0" = passes the one-sided rule; "lowest error" = below R0 in every replicate.

**$\pi/4$** (11-15; (10e,10o) 5 replicates, (10e,14o) 3):
- Reproduce R0: R0-exact-fast (identical energies at (10e,10o); ratios 0.991-1.001 at (10e,14o)).
- Lowest error: **$\mathrm{Fe_2S_2}$, the diagonal gap**: 0.239 against 0.448 mHa at 1e7, below R0 in 5/5 replicates at every
  budget, 11 % more determinants. **$\mathrm{N_2}$ (10e,14o) 2.50 Å, random orders**: all five seeds ×0.91-0.98 at 1e6-1e7, 6-8 %
  more determinants. $\mathrm{N_2}$ (10e,14o) 1.10 Å, Fermi ×0.92 at 1e7, but ×1.08-1.10 at 2.50 Å. $\mathrm{N_2}$ (10e,10o):
  nothing beyond noise.
- Fail: the diagonal gap on $\mathrm{N_2}$ (10e,10o) 2.50 Å at 1e4 (×1.76-2.06 in 5/5 replicates, 3.0 against 1.6 mHa, 13-28 %
  fewer determinants); random seeds (up to ×3.0 on $\mathrm{Fe_2S_2}$).
- Under $\pi/4$, R0's order is therefore not the best order; the cause is not separated from the exact cancellations of O-36.

**$\pi/5$** (11-15 and 11-16):
- $\mathrm{Fe_2S_2}$: every order and seed 0.203-0.206 mHa at 1e7; R0-exact-fast, the diagonal gap and the 2D-subspace order pass
  (the last two give identical energies here). Fermi distance by orbital index (owner's test, 11-16; the CASSCF frame is not
  energy-ordered, so this is an index order, not an energy order) fails one cell: 1e5, ×1.100, every replicate above (0.246
  against 0.223 mHa; R0 against itself reaches at most ×1.086); the other budgets ×0.96-1.00, and 0.203 mHa at 1e7 like R0.
- $\mathrm{N_2}$ (10e,10o): R0-exact-fast passes. The other deterministic orders have 2-5 cells above 1.05 but at most ×1.12, the
  range of R0's own noise, except the diagonal gap at 2.50 Å, 1e6-1e7: worse in 5/5 replicates (×1.02-1.24). Random seeds reach
  ×1.49.
- $\mathrm{N_2}$ (10e,14o), 3 replicates, against R0-exact-fast: the 2D-subspace order passes (medians ×0.89-1.03); the diagonal gap
  fails on one cell, 1.50 Å at 1e6, ×1.052 (medians ×0.90-1.05). R0-exact-fast against itself at the next replicate's seed gives
  medians ×0.96-1.05 (0/9 cells above 1.05; single ratios 0.88-1.13), so neither order is distinguishable from the reference.
  Errors at 1e7 (R0-exact-fast / gap / 2D subspace): 0.48 / 0.46 / 0.48 mHa at 1.10 Å, 0.93 / 0.94 / 0.95 at 1.50 Å, 3.32 / 3.26 /
  3.27 at 2.50 Å. Fermi distance (2026-11-17, owner's pick) passes: 0/9 cells worse, 3/9 better (medians ×0.94-1.04; 1.10 Å
  at 1e7 below in 3/3 replicates); errors at 1e7 0.45 / 0.93 / 3.31 mHa.
- Three-dimensional subspace order (2026-11-17, §8): $\mathrm{N_2}$ (10e,10o) 2/12 cells worse (×1.061, ×1.071), none worse in
  every replicate (R0 itself: 3/12, up to ×1.108); $\mathrm{Fe_2S_2}$ fails: ×1.092 at 1e4 and ×1.110 at 1e5, and every
  replicate above R0 at 1e4, 1e5 and 1e6 (R0 itself: at most ×1.086, in 1/5 cells); at 1e7 0.203 mHa like every order.

**At the two highest budgets, paired (owner's question, 2026-11-17).** Error / reference error at 1e6 and 1e7, geometric mean over
cells (geometry × budget), with a 95 % t interval. Replicate $r$ of every order uses the same sampling seed, so ratios are paired
by replicate; log ratios are averaged over the two budgets and geometries weigh equally; random's 5 order seeds are a second
random factor crossed with its replicates (Satterthwaite df). $\mathrm{Fe_2S_2}$ has one geometry, so its intervals rest on 5
replicates (3 for random). Reference: R0 at (10e,10o) and (10e,14o) $\pi/4$, R0-exact-fast at (10e,14o) $\pi/5$.

| pool, cap | order | error / reference error | 95 % interval | runs below the reference |
|---|---|---|---|---|
| $\mathrm{N_2}$ (10e,10o), $\pi/5$ | Fermi distance | 1.003 | 0.974-1.033 | 15/30 |
| | 2D subspace | 1.028 | 0.997-1.059 | 10/30 |
| | 3D subspace | 1.015 | 0.989-1.043 | 12/30 |
| | diagonal gap | 1.035 | 1.012-1.059 | 10/30 |
| | random (5 seeds) | 1.038 | 0.991-1.087 | 36/90 |
| $\mathrm{Fe_2S_2}$ (10e,10o), $\pi/5$ | Fermi distance (by index) | 0.985 | 0.975-0.995 | 10/10 |
| | diagonal gap = 2D subspace | 0.988 | 0.981-0.996 | 7/10 |
| | 3D subspace | 1.016 | 1.002-1.031 | 2/10 |
| | random (5 seeds) | 1.000 | 0.982-1.019 | 10/30 |
| $\mathrm{N_2}$ (10e,14o) screened, $\pi/5$ | diagonal gap | 0.991 | 0.964-1.019 | 11/18 |
| | 2D subspace | 1.005 | 0.981-1.029 | 8/18 |
| | Fermi distance | 0.985 | 0.963-1.007 | 11/18 |
| $\mathrm{N_2}$ (10e,14o) screened, $\pi/4$ | Fermi distance | 1.006 | 0.975-1.037 | 8/18 |
| | random (5 seeds) | 1.000 | 0.968-1.033 | 50/90 |

- Every cheap order is within a few per cent of the reference; no order wins consistently (per cell, the lowest mean goes to
  Fermi, R0, the gap or random; arithmetic and geometric means pick the same winner in all 28 cells). The owner reads the orders
  as equivalent in accuracy and chooses among them on cost and on the scientific story (2026-11-17).
- Random matches the reference on average, but a single random order does not: at $\mathrm{N_2}$ (10e,10o) 1.50 Å, seeds 2 and 3
  are ×1.18 and ×1.23 against R0 in all 3 replicates; at $\pi/5$, 5 of 20 seed × geometry pairs are above ×1.05. At $\pi/4$ on
  $\mathrm{Fe_2S_2}$, 3 of 5 seeds are ×1.51-1.73.
- R0-exact-fast against R0, where both ran (98 runs at 1e6-1e7): within 0.9 %.
- Script: `tabulate_cheap_pair_excitation_orders_high_budget_paired_ratios.py` (prints; writes nothing).

**Uncapped (angles up to $\pi/2$):** not tested. The 10-26 round capped only $\psi_\mathrm{ref}$'s own angle (other angles were raw
first-order ratios, unbounded); there R1 and R2 failed ($\mathrm{H_2}$ in all 7 pools; energy misses at 1.50 and 2.50 Å), R3a
failed offline, and $\mathrm{Fe_2S_2}$ energies could not tell orders apart (57 of 63 runs ended on the same 2,732 determinants).

## 7. Error against wall time, and how the orders scale

**Error against pair-ordering time** (figures, Appendix B; owner, 2026-11-16): the largest shot budget ($10^7$) only, one marker
per replicate, no medians; on the x axis the order's own ordering step, recorded once per pool, so the machine's load (which
moves sampling and post-processing) drops out. R0 records no ordering time; it is placed at its whole UCSF generation, an upper
bound. Measured ordering times:

| pool | R0 (upper bound) | R0-exact-fast | diagonal gap | 2D subspace | Fermi, random |
|---|---|---|---|---|---|
| (10e,10o), $\mathrm{N_2}$ and $\mathrm{Fe_2S_2}$ | 575-618 s | 2.2-3.0 s | 1.8-2.3 s | 1.75-1.81 s | 2-5 ms |
| $\mathrm{N_2}$ (10e,14o) screened | 11,332-19,859 s | 33-51 s | 29-38 s | 32-43 s | 6-18 ms |

The diagonal gap and the 2D subspace are timed as implemented today (each CSF's determinant expansion through PyCI), which costs
as much as R0-exact-fast; their closed form (§8) needs only $n \times n$ integrals. In most panels one order's replicates spread
as widely as different orders' replicates, so the figures separate R0 from the rest by time, not the orders by error. Exceptions
under $\pi/4$: the diagonal gap on $\mathrm{Fe_2S_2}$ (every replicate near 0.24 against R0's 0.45 mHa) and Fermi at
$\mathrm{N_2}$ (10e,14o) 2.50 Å (above R0). The diagonal gap's $\mathrm{N_2}$ (10e,10o) failure under $\pi/4$ is at $10^4$ shots
and does not show at $10^7$. Whole wall time per result (warm-up + sampling + post-processing; the earlier figures, behind a
flag): R0 takes ×7-13 the other orders' time at $\mathrm{N_2}$ (10e,10o), ×4-5 at $\mathrm{Fe_2S_2}$ (10e,10o), ×5-12 at
$\mathrm{N_2}$ (10e,14o).

**Scaling.** The pool has $K = \sum_s \binom{n}{s}$ labels ($s \equiv N \bmod 2$, within the electron limits): 512 at (10e,10o),
8,100 at $\mathrm{N_2}$ (10e,14o), 30,827 at (22e,16o), 524,288 at (20e,20o); about $2^{n-1}$ at half filling with no seniority
cap, polynomial with one.

| order | needs | time | global? |
|---|---|---|---|
| R0 | a $(K+1)$ eigenproblem per pair | $O(K^3 \bar P)$ | yes |
| R0-exact-fast | the full spectrum of $P\hat HP$ (dense) | $O(K^3 + K^2 \bar P)$, memory $O(K^2)$ | yes |
| diagonal gap, 2D subspace | the label and the integrals $h_{qq}$, $J_{pq}$, $K_{pq}$ | $O(n^2 \log n)$ per label built, with the closed form of §8 (the code today expands each CSF in its $d_s$ determinants instead) | no |
| Fermi, random | the label | $O(P_s \log P_s)$ per label built | no |

Two exponentials remain that no order removes: building every label ($K$), and the UCSF itself, whose support is
$\binom{n-s}{(N-s)/2}\binom{s}{s/2}$ determinants (seniority 0: 2,002 at $\mathrm{N_2}$ (10e,14o), $1.8 \times 10^5$ at
(20e,20o)). Building UCSFs classically (today a dense `expm` per pair) is already the larger part of the (10e,14o) warm-up (~800 s,
90 % of it the seniority-0 label). With a cheap order the bottleneck is the state, not the order.

## 8. Building labels on demand, with UCSFs on hardware: which orders work?

If labels are proposed, admitted and only then built, and each UCSF is a circuit ($P_s$ pair rotations), the order must come
from polynomial classical work on the label alone. R0 and R0-exact-fast need every label of the pool, so they do not qualify. Of
the local orders:
- **Diagonal gap:** never worse than R0 on $\mathrm{Fe_2S_2}$, within seed noise at $\mathrm{N_2}$ (10e,14o) under $\pi/5$ at every
  geometry, but worse at stretched $\mathrm{N_2}$ (10e,10o) (above). It ranks pairs by diagonal energy alone; near-degenerate
  $\pi \to \pi^*$ pair moves matter through their coupling.
- **Fermi distance:** needs an energy-ordered frame (not $\mathrm{Fe_2S_2}$, not rotated frames) and fails stretched. Run on
  $\mathrm{Fe_2S_2}$ by orbital index anyway (§6): one cell worse, at $10^5$ shots.
  **Random:** a lottery.
- **Two-dimensional subspace eigenvalue (2D-subspace order; new, 2026-11-16):** ranks pairs by the lowest eigenvalue of $\hat H$
  on the plane $\mathrm{span}\{\Phi_b, \Phi_b^{ia}\}$. Cost: one integral, $(ia|ia)$, per pair on top of the gap.

### The 2D-subspace order as a $2 \times 2$ eigenvalue problem

**One score, two reference spaces.** R0 and the 2D-subspace order answer the same question. Add the pair-excited CSF
$x = \Phi_b^{ia}$ to a reference space $\mathcal R$, and measure how far the lowest eigenvalue of $\hat H$ falls:

$$
\delta^{\mathcal R}_b(ia) = \lambda_\mathrm{min}\big(P_{\mathcal R} \hat H P_{\mathcal R}\big) - \lambda_\mathrm{min}\big(P_{\mathcal R + x} \hat H P_{\mathcal R + x}\big) \ \ge 0 ,
$$

with eigenvalues taken on the range of each projector. The drop is never negative: enlarging a subspace cannot raise its lowest
eigenvalue.

| order | $\mathcal R$ | $\dim(\mathcal R + x)$ | local? |
|---|---|---|---|
| R0, R0-exact-fast | the pool, $\mathrm{span}\{\Phi_c\}$ | $K + 1$ | no |
| 2D subspace | $\mathrm{span}\{\Phi_b\}$ | 2 | yes |

R0's $\Delta_b(ia)$ of §2 is $-\delta^{\mathrm{pool}}_b(ia)$. The 2D-subspace order is R0 run on a pool that holds only label
$b$. The diagonal gap is the 2D-subspace order with every coupling set equal (below).

**The plane.** Label $b$ has doubly occupied orbitals $D$, singly occupied orbitals $S$ (the label itself) and empty orbitals. A
pair move takes $i \in D$ to an empty orbital $a$ and gives $x = \Phi_b^{ia}$. $\Phi_b$ and $x$ have different occupations, so
they are orthonormal, and together they span a plane. The pair's own generator
$G = a^\dagger_{a\alpha} a^\dagger_{a\beta} a_{i\beta} a_{i\alpha} - \text{h.c.}$ sends $\Phi_b \to \pm x$ and $x \to \mp \Phi_b$.
So $G^2 = -1$ on the plane, and

$$
e^{\theta G}\, \Phi_b = \cos\theta\, \Phi_b \pm \sin\theta\, x .
$$

A pair rotation applied directly to $\Phi_b$ is a rotation within its own plane.

**$\hat H$ on the plane.** $P_2 = |\Phi_b\rangle\langle\Phi_b| + |x\rangle\langle x|$ is an orthogonal projector, so
$P_2 \hat H P_2$ is Hermitian (real symmetric for real orbitals). In the basis $\{\Phi_b, x\}$ its matrix is

$$
M = \begin{pmatrix} E_b & V_{ia} \\ V_{ia} & E_b + g_{ia} \end{pmatrix} , \qquad
E_b = \langle\Phi_b|\hat H|\Phi_b\rangle , \quad
g_{ia} = \langle x|\hat H|x\rangle - E_b , \quad
V_{ia} = \langle\Phi_b|\hat H|x\rangle .
$$

Writing the second diagonal entry as $E_b + g_{ia}$ is a definition. $E_b$ is the same for every pair of label $b$, and the
eigenvectors of $M$ do not depend on it, so only $g_{ia}$ and $V_{ia}$ can rank pairs.

**The entries** (Slater–Condon), with the window integrals $h_{pq}$, $J_{pq} = (pp|qq)$, $K_{pq} = (pq|pq)$ (chemists'
notation):
- **Coupling.** $x$ differs from $\Phi_b$ in two spin orbitals ($i\alpha\, i\beta \to a\alpha\, a\beta$). One-body terms therefore
  vanish, and of the two-body terms only $\langle a\alpha\, a\beta | i\alpha\, i\beta\rangle = (ai|ai)$ survives; its exchange
  partner vanishes by spin. For real orbitals $V_{ia} = \pm(ia|ia) = \pm K_{ia}$. The open-shell electrons are spectators and fix
  only the sign.
- **Gap.** Define a Fock-like diagonal for the label's occupation,

  $$
  F_q = h_{qq} + \sum_{p \in D} \left( 2J_{qp} - K_{qp} \right) + \frac{1}{2} \sum_{s \in S} \left( 2J_{qs} - K_{qs} \right) .
  $$

  $\Phi_b$ and $x$ have the same occupation everywhere except at $i$ ($2 \to 0$) and $a$ ($0 \to 2$). In the difference every term
  involving neither $i$ nor $a$ cancels, leaving

  $$
  g_{ia} = 2\left( F_a - F_i \right) + J_{ii} + J_{aa} - 4J_{ia} + 2K_{ia} .
  $$

  The open shells' spin coupling drops out. A closed pair interacts with each open shell through $2J - K$ whatever the coupling,
  and the open-shell terms among themselves are identical in $\Phi_b$ and $x$. With no open shells and canonical RHF orbitals,
  $F_q = \epsilon_q$ and $g_{ia} = 2(\epsilon_a - \epsilon_i) + J_{ii} + J_{aa} - 4J_{ia} + 2K_{ia}$, the textbook energy of the
  doubly excited determinant $|i^2 \to a^2\rangle$ relative to RHF.

**The lowest eigenvalue.** A real symmetric $2 \times 2$ matrix $\begin{pmatrix} a & b \\ b & d \end{pmatrix}$ has eigenvalues
$\lambda_\pm = \tfrac{a+d}{2} \pm \sqrt{\left(\tfrac{a-d}{2}\right)^2 + b^2}$. For $M$:

$$
\lambda_\mathrm{min} = E_b + \frac{g_{ia}}{2} - \sqrt{\frac{g_{ia}^2}{4} + K_{ia}^2} , \qquad
\delta_{ia} \equiv E_b - \lambda_\mathrm{min} = \frac{1}{2}\left( \sqrt{g_{ia}^2 + 4K_{ia}^2} - g_{ia} \right) \ \ge 0 .
$$

Only $K_{ia}^2$ enters, so the sign of $V_{ia}$ never matters. Limits:
- $K_{ia} = 0$: $\delta_{ia} = \max(0, -g_{ia})$. For $g_{ia} \ge 0$ it is 0, because $\Phi_b$ is already the lower eigenvector;
  for $g_{ia} < 0$ it is $-g_{ia}$, because $x$ itself lies below $\Phi_b$.
- $g_{ia} = 0$: $\delta_{ia} = K_{ia}$, because $\Phi_b$ and $x$ mix equally.
- $g_{ia} \gg K_{ia}$: $\delta_{ia} \approx K_{ia}^2 / g_{ia}$, the Epstein–Nesbet second-order lowering of $\Phi_b$ by $x$.

**The two orders.**
- **2D-subspace order:** descending $\delta_{ia}$, equivalently ascending $\lambda_\mathrm{min}$. $k = 1$ is the largest lowering.
- **Diagonal gap:** ascending $g_{ia}$. $k = 1$ is the lowest-energy $\Phi_b^{ia}$.
- At fixed $K_{ia} \neq 0$, $\partial\delta / \partial g = \tfrac12 \big( g / \sqrt{g^2 + 4K^2} - 1 \big) < 0$ for every $g$. So
  when all couplings are equal and nonzero, the 2D-subspace order is the diagonal gap.
- Both orders break ties within $10^{-10}$ Ha by pair index.
- Both orders keep every pair and change only the sequence. The applied angles $\theta_k$ are still the EN-CSF angles.
  $\delta_{ia}$ uses the best mixing within the plane, not $\theta_k$.

**What the score leaves out.** Every pair is scored against the bare $\Phi_b$. In the UCSF only $k = 1$ acts on $\Phi_b$. Later
rotations act on an already-rotated state, and pairs that share an orbital no longer rotate in a fixed plane: that is the
non-commutation of §1. Pairs that share no orbital commute, so their relative order is irrelevant. The couplings to the rest of
the pool, which R0 includes, are absent.

**Checked.** On the H6 test pool, all 84 pairs at seniority 0, 2 and 4 reproduce the code's determinant-based $g_{ia}$ to
$2 \times 10^{-15}$ Ha (2026-11-16; scratch check, not yet a repo test). The coupling identity $|V_{ia}| = K_{ia}$ is a repo
test (Appendix B).

**Cost.** Only $h_{qq}$, $J_{pq}$ and $K_{pq}$ are needed ($n \times n$ each, read once from the FCIDUMP's $n^4$ integrals); no
many-body Hamiltonian matrix is built, dense or sparse. Per label, $F_q$ for every $q$ costs $O(n^2)$, each of the
$P_s \le n^2/4$ pairs costs $O(1)$, and the sort costs $O(P_s \log P_s)$: $O(n^2 \log n)$ per label built. The code today
evaluates both diagonals through each CSF's determinant expansion ($d_s = \binom{s}{s/2}$ determinants, 252 at $s = 10$), which
grows exponentially with the label's seniority. That is harmless under today's caps, but it is not this polynomial form.

### Results at $\pi/5$

One-sided against R0 at (10e,10o), against R0-exact-fast at (10e,14o), where no R0 exists at $\pi/5$:

| system | diagonal gap | 2D-subspace order |
|---|---|---|
| $\mathrm{N_2}$ (10e,10o), 5 replicates | 2/12 cells worse; 2.50 Å 1e6-1e7 worse in 5/5 replicates (×1.02-1.24) | 5/12 cells worse, at most ×1.09, none worse in every replicate (R0 itself: 3/12, ×1.11); 2.50 Å 1e6-1e7 worse in 4/5 |
| $\mathrm{Fe_2S_2}$ (10e,10o), 5 replicates | pass | pass |
| offline, smallest UCSF overlap with R0 ($\mathrm{N_2}$ 1.10 / 1.50 / 2.50 Å; $\mathrm{Fe_2S_2}$) | 0.952 / 0.816 / 0.614; 0.306 | 0.975 / 0.839 / 0.719; 0.306 |
| $\mathrm{N_2}$ (10e,14o), 3 replicates | 1/9 cells worse (1.50 Å 1e6, ×1.052); medians 1.10 Å ×0.92-0.98, 1.50 Å ×1.01-1.05, 2.50 Å ×0.90-1.00 | pass: 0/9 cells worse; medians 1.10 Å ×0.99-1.03, 1.50 Å ×1.01-1.03, 2.50 Å ×0.89-0.99 |
| $\mathrm{N_2}$ (10e,14o), R0-exact-fast against itself | medians ×0.96-1.05, 0/9 cells above 1.05 | (same) |

The coupling helps at stretched $\mathrm{N_2}$ (10e,10o) (offline overlap 0.719 against 0.614; 4/5 instead of 5/5 replicates
worse end to end) and changes nothing on $\mathrm{Fe_2S_2}$. At $\mathrm{N_2}$ (10e,14o) the stretched cells did not separate
them: both orders are within R0-exact-fast's own seed noise at 2.50 Å, and the one cell the gap fails sits at the edge of that
noise.

### The three-dimensional subspace order (2026-11-17)

**Definition** (owner, §10 item 7). $\mathcal R = \mathrm{span}\{\psi, \Phi_b\}$, with $\psi = \psi_\mathrm{ref}$ for the round-1
states and the round's $\psi_0$ for the states the $\psi_0$-referenced angles rebuild. Pairs are applied in descending
$\delta^{\mathcal R}_b(ia) = \lambda_\mathrm{min}(\mathcal R) - \lambda_\mathrm{min}(\mathcal R + x)$, equivalently ascending
$\lambda_\mathrm{min}$ of $\hat H$ on $\mathrm{span}\{\psi, \Phi_b, x\}$. Code: `three_state_lowering_vs_own_csf_and_angle_reference`
(`three_state_lowerings`). $\psi$ is Gram–Schmidt orthogonalized against $\Phi_b$ and $x$. If $\psi \propto \Phi_b$, the order
is the 2D-subspace order; if $\psi$ lies in $\mathrm{span}\{\Phi_b, x\}$, the lowering is 0. All couplings come from the
determinant Hamiltonian between one set of vectors: unlike the $2 \times 2$ forms, the sign of
$\langle\psi|\hat H|\Phi_b\rangle\langle\Phi_b|\hat H|x\rangle\langle x|\hat H|\psi\rangle$ moves the eigenvalue (by up to 0.11 Ha on
the H6 test, when only $V_{ia}$ is flipped). On H6 the signed $V_{ia}$ is $+(ia|ia)$ for every pair.

**Ties.** Where $\psi$ reaches neither $\Phi_b$ nor any $x$ and lies below them, $\lambda_\mathrm{min} = E_\psi$ for every pair,
so every pair of that label ties. In round 1, $\psi_\mathrm{ref}$ is the pool's $\Phi_0$ for $\mathrm{N_2}$ (seniority-0
reference) and the seniority-10 ground state for $\mathrm{Fe_2S_2}$. Then 423-437 of 466 $\mathrm{N_2}$ (10e,10o) labels with
$\ge 2$ pairs tie (every seniority-6 label, most seniority-4 labels), and 365 of 466 for $\mathrm{Fe_2S_2}$ (every seniority
$\le 4$ label). These labels hold little FCI weight: 0.0008 / 0.0046 / 0.0140 at 1.10 / 1.50 / 2.50 Å, 0.0004 for
$\mathrm{Fe_2S_2}$. Ties are broken by the 2D-subspace lowering, then by pair index (owner, 2026-11-17; offered: pair index
$(i, a)$, 2D-subspace, Fermi). So a label $\psi$ does not reach takes exactly the 2D-subspace order. R3b-$\psi_0$ has the same
property (decoupled $x$ gets lowering 0) but breaks those ties by pair index.

**Checked** (`test_suite/test_ucsf_pair_excitation_order.py`, H6):
- The keys match a dense generalized eigenproblem on the span, with Python Slater–Condon elements, to $10^{-12}$ Ha. Three
  cases: $\psi = \Phi_0$, a $\psi$ overlapping several $\Phi_b$ and $x$, and a $\psi$ inside $\mathrm{span}\{\Phi_b, x\}$.
- Tied labels take the 2D-subspace order.
- In the $\psi_0$ rebuild, every input (the angle rows' energies, $\langle\psi_0|\hat H|\Phi_b\rangle$,
  $\langle\psi_0|\hat H|x\rangle$, and the stored signed $V_{ia}$) equals the element between explicit vectors, and the stored
  rebuild orders equal the brute-force ones.

**Cost.** Pair ordering takes 3.5 s per (10e,10o) $\mathrm{N_2}$ pool, against 1.8 s for the 2D-subspace order: the signed
$V_{ia}$ is read from one PyCI operator over the pool. Its closed form needs only the sign of $V_{ia}$ (§8, the coupling) plus
$\langle\psi|\hat H|\Phi_b\rangle$ and $\langle\psi|\hat H|x\rangle$, which the EN-CSF angles already compute.

**Offline, round-1 states against R0** ($\pi/5$; smallest / median UCSF overlap, labels below 0.99; 2D-subspace order in brackets):

| pool | three-dimensional subspace | (two-dimensional subspace) |
|---|---|---|
| $\mathrm{N_2}$ 1.10 Å | 0.9949 / 1.000000, 0 | (0.9750 / 1.000000, 1) |
| $\mathrm{N_2}$ 1.50 Å | 0.8394 / 0.999999, 66 | (0.8394 / 0.999999, 69) |
| $\mathrm{N_2}$ 2.50 Å | 0.7192 / 0.999856, 104 | (0.7192 / 0.999849, 106) |
| $\mathrm{Fe_2S_2}$ | 0.3061 / 0.8045, 362 | (0.3061 / 0.8140, 417) |

The worst labels are the same: they are tied labels, which take the 2D-subspace order. The rebuilt states, where $\psi_0$
reaches more labels, are compared end to end only.

**End to end** ((10e,10o), $\pi/5$, 5 replicates, one-sided against R0; §6):
- $\mathrm{N_2}$: within R0's own noise. 2/12 cells above 1.05 (1.10 Å 1e4 ×1.061, 2.50 Å 1e7 ×1.071), none worse in every
  replicate; the 2D-subspace order had 5/12. Paired at 1e6-1e7: ×1.015 (0.989-1.043), 2D subspace ×1.028.
- $\mathrm{Fe_2S_2}$: fails. ×1.092 at 1e4 and ×1.110 at 1e5; every replicate above R0 at 1e4, 1e5 and 1e6; 1e7 ×1.001.
  Paired at 1e6-1e7: ×1.016 (1.002-1.031), where the 2D-subspace order is ×0.988 (0.981-0.996).
- Errors at 1e7 (R0 / 3D / 2D): 0.046 / 0.047 / 0.048 mHa at 1.10 Å, 0.119 / 0.124 / 0.120 at 1.50 Å, 0.242 / 0.249 / 0.247 at
  2.50 Å; $\mathrm{Fe_2S_2}$ 0.203 for all three.
- Reading (hypothesis, not tested): the 3D order differs from the 2D-subspace order only on labels $\psi$ reaches, so its
  $\mathrm{Fe_2S_2}$ loss comes from ranking pairs by their coupling to $\psi_\mathrm{ref}$ / $\psi_0$. R3b-$\psi_0$, which
  ranks by that coupling alone, failed $\mathrm{Fe_2S_2}$ at $\pi/5$ the same way (×1.00-1.11, Appendix D).

## 9. The CSF-span screen at $\mathrm{N_2}$ (10e,14o)

The screen keeps 1,492-1,753 of 8,100 labels; without it R0 would take days. With R0-exact-fast and no screen ($\pi/4$, 3
replicates), unscreened / screened error medians are 0.907-1.023 (6 of 9 cells at or below 1), with 1-5 % more determinants and
17-26 admitted labels the screen drops. By the declared rule the screen can go. Caveat: the unscreened runs rebuilt angles for
admitted candidates only, a second change.

## 10. Decisions and open items

Status 2026-12-13: `fermi_level_distance` is main.py's default order since `eab826b9d` (2026-11-19). Of the open items below: 1 not
decided, though admission runs use no screen and the fixed-sector arms of the 14-orbital studies keep the 1e-12 screen; 2 done,
sector states are built at admission with the Fermi order (`afa5079b`, 2026-11-18); 3 open, an extension
(`docs/unsolved/extensions_and_future_plans/README.md`); 4 open, every study passes π/5 and the code default stays π/4 (O-36); 5 not
done.

Decided (owner, 2026-11-16): R0-exact-fast becomes the default order, in a later session (bug ledger O-32 lists what to handle,
the cache key first); the $\pi/5$ cap for every further test; the one-sided rule; R3b and R3b-$\psi_0$ dropped from the figures
and this page's main text (Appendix D).

Decided (owner, 2026-11-17): the experiments of this page are wrapped up. The owner's top two orders are Fermi distance and the
two-dimensional subspace order (Summary). Whether one of them replaces R0-exact-fast as the planned default (O-32) is not
decided. Not pursued: the three-dimensional subspace order (fails $\mathrm{Fe_2S_2}$, §8) and the random null at (10e,14o)
$\pi/5$.

Open:
1. Whether the screen goes at $\mathrm{N_2}$ (10e,14o), and with which angle donors (§9).
2. If on-demand building with $|c|^2$ draws is the target: the candidates are the owner's top two. Still to do: compute the
   2D-subspace order from the closed form of §8 instead of the CSFs' determinant expansions (Fermi needs no integrals), then
   build UCSFs on admission and replace the dense seniority-0 assembly.
3. The pCCD order (§4), if a stretched cell has to be closed.
4. The cap itself (O-36): $\pi/5$ is used for tests; whether it becomes the default is open.
5. An inventory row for these studies (`2026-10-21_experiment_inventory.md`).
6. Done 2026-11-17: Fermi distance at $\mathrm{N_2}$ (10e,14o) $\pi/5$ passes (§6); the random null there is not run.
7. Done 2026-11-17: the three-dimensional subspace order (§8), within R0's noise on $\mathrm{N_2}$ (10e,10o), fails
   $\mathrm{Fe_2S_2}$ (10e,10o); not run at (10e,14o); not pursued. Prior work: a three-state formula for the angles was set
   aside (negative results B6, `docs/three_state_theta_alternative.tex`) because it needs an eigenvector-selection rule; an order
   needs only the lowest eigenvalue. The 2×2 form of §8 is the intruder-safe EN score of negative results A13
   (`docs/adaptive_scorer_gauge_and_floors.md` §4).

## Appendix A. Names and notation

- **Label / sector:** a set of singly occupied orbitals; one CSF $\Phi_b$ and one UCSF per label. **Pool:** every label the run
  may use ($K$ of them); at $\mathrm{N_2}$ (10e,14o) optionally cut by the CSF-span screen ($10^{-12}$).
- **$n$, $N$:** orbitals and electrons in the window; $s$: a label's seniority; $p_s = (N - s)/2$ pairs; $P_s = p_s(n - s - p_s)$
  pair moves ($\bar P$ its average); $d_s = \binom{s}{s/2}$ determinants per CSF. $K$ without subscripts is the pool size;
  $J_{pq}$ and $K_{pq}$ are Coulomb and exchange integrals.
- **Caps:** every EN-CSF angle is capped at $\pi/4$ or $\pi/5$ in magnitude (`--en_csf_angle_cap_magnitude`).
- **R0** = `global_energy_lowering` (today's default); **R0-exact-fast** = `global_energy_lowering_from_secular_equation`; **R3b**
  = `two_state_lowering_vs_pool_ground_state`; **R3b-$\psi_0$** = `two_state_lowering_vs_angle_reference`; **diagonal gap** =
  `diagonal_energy_gap`; **two-dimensional subspace eigenvalue** (2D-subspace order; earlier "own-CSF order") =
  `two_state_lowering_vs_own_csf`; **three-dimensional subspace eigenvalue** (3D-subspace order) =
  `three_state_lowering_vs_own_csf_and_angle_reference`; **Fermi** = `fermi_level_distance`; **random** =
  `uniform_random` (with `--ucsf_pair_excitation_order_seed`); R1 = `pair_pool_amplitude`, R2 = `sector_angle_magnitude` (branch
  `candidate-proposals` only).

## Appendix B. Where everything is

**Branches** (not pushed): `cheap-pair-excitation-orders` (rounds 2-3, from `01c68f49`; `c23b6ab1` the 2D-subspace order),
merged into `main` on 2026-11-17 (`e89e9d06`). Round 1 was on `candidate-proposals` (commits `df21872f`, `52455181`,
`64c7c5ad`), deleted on 2026-11-17 at the owner's request; its code is kept as patch files in the main folder,
`experiments/candidate_proposals/code_of_the_deleted_branch/` (not in git).

**Superseded pages (in git):** round 1 report `docs/solved/2026-10-26_ucsf_pair_order_rules_for_on_demand_sectors.md`; the
2026-11-15 report, full text at
`git show c23b6ab1:docs/unsolved/2026-11-15_cheap_pair_excitation_orders.md` (per-cell tables, offline tables, the 14o random
null).

**Plans:** `docs/handoff_2026-11-15_cheap_pair_excitation_orders.md` (round 2);
`docs/handoff_2026-11-17_pair_orders_14o_and_three_dimensional_subspace.md` (next session, §10 items 6-7); the pair-order sections of
`docs/handoff_2026-10-26_proposals_bottleneck_lucj_krylov.md` (§4) and `docs/handoff_2026-10-26_adaptive_sector_generation_22e16o.md`
(§4, §6). Pre-registration (rounds 2-3, with amendments §8-§9): data folder `DECLARED_DESIGN.md`. Bug ledger: O-32 (R0's cost and
the default-switch TODO), O-36 ($\pi/4$ cancellations), R-1 (the order was random before `970c2eaa`).

**Code:** `ucsf_pair_excitation_orders.py` (every order but R0; the gap and 2D-subspace diagonals via `state_couplings`, the coupling
via `pair_transfer_couplings`), `select_ia_pairs_parallel.py` (R0), `main.py --ucsf_pair_excitation_order` /
`--ucsf_pair_excitation_order_seed`, cache key in `csf_ucsf_cache.py`; tests `test_suite/test_ucsf_pair_excitation_order.py`
(the coupling identity: `test_own_csf_coupling_is_the_pair_transfer_exchange_integral`; the 3D order: `test_three_state_*`),
`test_suite/test_ucsf_pair_order.py`. The 3D order's $\psi_0$ rebuild: `Psi0ReferencedUcsfBuilder(
reorder_pairs_by_three_state_lowering_against_psi0=True)`; its signed $V_{ia}$ are kept in `pair_selection.pkl`
(`pair_order_record["own_csf_couplings_by_pair"]`). Bug ledger O-39: sqdlab's state rebuild ignores the pair order.

**Scripts** (`experiments/`): `run_cheap_pair_excitation_orders.py` (warm-ups and runs, resumable),
`compare_cheap_pair_excitation_orders_offline.py`, `compare_two_state_lowering_vs_angle_reference_on_exported_rounds.py`,
`analyze_cheap_pair_excitation_orders_end_to_end.py`, `tabulate_cheap_pair_excitation_orders_{all_orders,14o_against_screened_r0,10o_r3b_against_r0,fifth_pi_one_sided,high_budget_paired_ratios}.py`,
`plot_cheap_pair_excitation_orders_error_against_wall_time.py`.

**Data** (main folder `experiments/`): round 1 `ucsf_pair_order_rules_2026-10-26/` (`analysis/RESULTS.md`, `table_*.md`, cost
table); rounds 2-3 `cheap_pair_excitation_orders_2026-11-15/`: `offline/`, `offline_two_state_lowering_vs_angle_reference/`,
`offline_two_state_lowering_vs_own_csf_2026-11-16/`, `offline_three_state_lowering_vs_own_csf_and_angle_reference_2026-11-17/`
(round-1 states; `compare_cheap_pair_excitation_orders_offline.py --out`), `end_to_end/`, `end_to_end_analysis/` (CSVs; `table_all_orders.md`,
`table_14o.md`, `table_10o_r3b_vs_r0.md`, `table_fifth_pi_one_sided.md`;
`figures/*_error_against_pair_ordering_time_at_largest_budget_by_pair_order.{png,pdf}`, and with `--all-budgets`
`figures/*_error_against_wall_time_by_pair_order.{png,pdf}`),
`logs/` (`jobs.jsonl`, runner logs, `warmups/`, `r0_warmup_timing_2026-11-16/`), `ucsf_cache_*` (APFS clones of the stored caches).
R0's (10e,14o) build logs: `n2_no_seniority_cap_reruns_2026-10-31/logs/warmup_*.log`, tied to the cache keys by its `chain.log`.

## Appendix C. Provenance and caveats

- Settings of rounds 2-3: the headline arm ($\psi_0$-referenced EN-CSF angles, donors from the round's candidates,
  $D_\mathrm{res} > 10^{-6}$ admission, exact PT without amplitude access, spin targeting, per-state seeding, enrichment, rotation
  in post-processing), $R = 3$. Round 1: older angle conventions, $D_\mathrm{res} > 10^{-4}$, one replicate in most cells.
- Seeds: replicates 1-3 reuse the stored records' seeds; 4-5 come from sqdlab's `seed_for(salt, system, replicate)`, checked
  against every stored seed. R0 reruns reproduce the stored records bit for bit (102 cells).
- R0's warm-up times: (10e,10o) re-timed 2026-11-16 into an empty scratch cache ($\mathrm{N_2}$ caches equal the stored ones bit
  for bit, $\mathrm{Fe_2S_2}$ to the last bit); (10e,14o) from the 2026-10-31 builds, three geometries at once under memory
  pressure. Earlier pages quoted smaller numbers measured on smaller pools (313-319 s at 466 labels; 6,599-9,442 s at seniority
  $\le 8$).
- Wall times were measured on a shared, often loaded laptop: upper bounds. The $\mathrm{Fe_2S_2}$ Fermi-by-index arm ran while
  the laptop slept (lid closed, 2026-11-16 17:46-20:52): its job wall times (sampling ~9,000 s) include the sleep; main.py's own
  timers give ~330 s per sampling job, its pair ordering 2 ms. Energies are unaffected.
- The Fermi-by-index arm needs `--fermi_level_distance_in_any_frame` (main.py; off by default, not in the cache key), which only
  lifts the energy-ordered-frame check (data folder `DECLARED_DESIGN.md` §10).
- $\mathrm{N_2}$ (10e,14o) $\pi/5$ (2026-11-16): one job at a time overnight (memory), then 2 and 3 at once after two runner
  restarts; jobs adopted across a restart have no line in `jobs.jsonl`, and the two diagonal-gap 2.50 Å sampling logs
  (replicates 2-3) have no runner exit line; their outputs record every budget as a success, and all 63 jobs finished with exit 0
  or complete outputs.
- R0-exact-fast's seed noise at $\mathrm{N_2}$ (10e,14o) is computed by the $\pi/5$ table script from the reference errors, with
  the analysis script's convention for R0 at (10e,10o) (error of replicate $a$ / replicate $b$ over the cyclic pairs 1/2, 2/3,
  3/1).
- The closed form of §8 was checked by a scratch script against `state_couplings` on the H6 fixture of
  `test_suite/test_ucsf_pair_excitation_order.py`; it is not in the repo.
- 2026-11-17 runs (data folder `DECLARED_DESIGN.md` §11, declared before results). Fermi at $\mathrm{N_2}$ (10e,14o) $\pi/5$:
  21 jobs, 00:23-09:11, one at a time under the runner's memory guard (8.8 h of job time), energy-ordered HF frame (no
  override flag). 3D order at (10e,10o) $\pi/5$: warm-ups 00:50-00:53, 40 sampling and post-processing jobs 10:36-11:21.
  All exit 0. The tie counts of §8 (3D order) come from a scratch script on the 2D order's cache entries (CSFs and pairs
  only), with FCI weights from PySCF FCI on the window FCIDUMPs; the warm-ups reproduce the tied-label counts (437, 435).

## Appendix D. R3b and R3b-$\psi_0$ (dropped 2026-11-16)

**R3b** ranks pairs by the two-state lowering of $x = \Phi_b^{ia}$ against the pool ground state $\chi_0$: R0's secular equation kept
to its $m = 0$ term. It needs the lowest eigenvector of $P\hat HP$, so like R0 and R0-exact-fast it needs every label of the pool
(about $O(K \cdot \mathrm{poly}(n))$ with a sparse eigensolver, against R0-exact-fast's dense $O(K^3 + K^2 \bar P)$). Dropped
(owner, 2026-11-16) because it is global and only approximates R0-exact-fast, which gives R0's exact ranking at a cost the
classical pipeline already pays. Its runs stay on disk and in the analysis tables. Results while it was scored:
- 10-26 round (offline): UCSF overlap with R0 $\ge 0.9964$ except one $\mathrm{Fe_2S_2}$ near-tie.
- $\pi/4$ (11-15): reproduces R0; its (10e,10o) misses of the two-sided rule are all below R0; identical on $\mathrm{Fe_2S_2}$; at
  $\mathrm{N_2}$ (10e,14o) medians ×0.999-1.007 against the stored R0 (9 cells).
- $\pi/5$ (11-15): passes $\mathrm{N_2}$ (10e,10o) (0/12 cells worse, medians ×0.94-1.02) and $\mathrm{Fe_2S_2}$ (identical to
  R0); not run at $\mathrm{N_2}$ (10e,14o).

**R3b-$\psi_0$** ranks pairs by the two-state lowering of each pair-excited CSF against the state the angles are referenced to:
$\psi_\mathrm{ref}$ for the round-1 states, the round's $\psi_0$ for the states the $\psi_0$-referenced angles rebuild (with $x$
orthogonalized against that state when they overlap). It is local apart from $\psi_0$, which the run has anyway: one coupling
$\langle x|\hat H|\psi_0\rangle$ per pair, growing with $\psi_0$'s determinant count. Dropped (owner, 2026-11-16) together with R3b.
Its runs stay on disk and in the analysis tables. Results while it was scored:
- Offline (11-15): failed; the owner added it end to end anyway.
- $\pi/4$ (11-15): fails on $\mathrm{Fe_2S_2}$ (×1.11-1.59).
- $\pi/5$ (11-15): fails on $\mathrm{N_2}$ (10e,10o) (2/12 cells worse, medians ×0.93-1.10) and $\mathrm{Fe_2S_2}$ (2/5 cells
  worse, medians ×1.00-1.11); not run at $\mathrm{N_2}$ (10e,14o).

In the reference-space form of §8, R3b is $\delta^{\mathcal R}_b$ with $\mathcal R = \mathrm{span}\{\chi_0\}$, and R3b-$\psi_0$ is
$\delta^{\mathcal R}_b$ with $\mathcal R = \mathrm{span}\{\psi_\mathrm{ref}\}$ (round 1) or $\mathrm{span}\{\psi_0\}$ ($x$ orthogonalized
against that state when they overlap).
