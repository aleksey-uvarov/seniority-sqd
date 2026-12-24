# UCJ-SQD on Fe2S2 (10e,10o): is the code right, does the ansatz have support, and what is a fair UCJ baseline?

Date: 2026-10-02 (overnight run). Follows [2026-10-01_ucj_ansatz_preparation_input_vs_hf](../solved/2026-10-01_ucj_ansatz_preparation_input_vs_hf.md).
Status: **findings complete; decisions open** (section 9). Update 2026-10-06: code changes 1 and 2 of section 9 are made (split-spin
Davidson cap with a convergence check in `standard_sqd.py` and `main.py`; ffsim alpha/beta order in `standard_sqd.py`, including
`revert_and_interleave`); bug ledger R-38, R-39. The affected split-spin rows were not re-solved. Nothing in `standard_sqd.py`, `sqdlab/`, `studies/` or the existing sweep data was changed.
Scripts, CSVs and states: `experiments/ucj_support_investigation_2026-10-02/` (untracked; investigation scripts belong on the archive branch).

## Summary

1. **The UCJ-SQD code does what it claims.** Every check in section 2 passes. An independent re-implementation reproduces the production energies and dimensions. The T2
   convention is checked to first order, and the `hf` rotation C is the right one (C.T is not).
2. **Two real code defects, neither of which explains the strange Fe2S2 numbers.**
   (a) The split-spin eigensolver (pyscf `SelectedCI`, default `max_cycle = 100`) stops early in the RHF basis without saying so. The RHF-basis (`reopt`) split-spin UCJ energies
   are **3.7 to 9.4 mHa too high** at 1e5 to 1e7 shots. CASSCF-frame energies are unaffected (bias 0.0). `main.py` (QSENSE `--split_spins`) has the same pattern.
   (b) `standard_sqd.py` swaps alpha and beta when it splits ffsim's bitstrings. This is harmless for (5,5) and a spin-free Hamiltonian, and wrong for any open-shell use.
3. **Open question 1 is closed: the historical `UCJ_SQD` data is explained.** It was produced with the FCIDUMP that sat at `hamiltonians/Fe2S2/fe2s2_10e10o_FCIDUMP` in March
   (git `76611a59`). That dump is in the canonical RHF basis (Aufbau energy -116.15493 Ha). The file was overwritten with the localized CASSCF dump on 2026-08-05 (`d5ed8c60`). The "missing" T1
   file is in git at the same commit. 36 of 36 historical rows reproduce to 1e-13 Ha.
4. **Support: in principle yes, in practice no.** A UCJ circuit has full support on the 63,504-determinant space; one random layer puts p > 1e-14 on every determinant. The
   CCSD-seeded state has full support too in the CASSCF basis. Mathematical support is not the issue. What decides SQD is the *effective* support, p > 1/shots, and that sitsKv
   where the ground state is not:
   * **Overlap with the ground state.** The CCSD-seeded UCJ states have overlap **|<Psi_FCI|UCJ>|^2 = 4e-8 to 1.4e-7**. The RHF determinant itself has **6e-9**.
   * **Where the ground state is.** 91% of the FCI weight is on covalent seniority-10 determinants with 5 electrons on each Fe, and 30% is on the two Néel determinants alone.
   * **Where the UCJ state is.** It gives the covalent sector 0.4 to 0.7% of its probability and the Néel pair p ~ 1e-14.
   * **In the RHF basis.** The FCI weight sits at excitation ranks 4 to 6, while the UCJ stays at ranks 0 to 2.
5. **The good `hf` CASSCF-frame numbers are coverage by exhaustion, not ansatz quality.** In the localized basis the rotated closed-shell state is spread out (participation
   ratio about 3,000). With 10 orbitals the split-spin product of at most 252 x 252 strings saturates the space. Every sampler, uniform noise included, reaches FCI at
   1e4 shots in split-spin mode. At equal dimension, the CCSD-seeded UCJ is **worse than uniform random sampling** beyond a few thousand determinants: 49 against 12 mHa at
   40,000 determinants, non-split.
   It systematically avoids the Néel and covalent determinants.
6. **The `input` recipe on the CASSCF dump is not a reference at all.** Its Aufbau determinant puts all 10 electrons on Fe1 (orbitals 0 to 4). Its energy is -105.32 Ha,
   11.2 Ha above FCI, and the frozen Fock has an *inverted* gap: occupied +1.7 to +1.9 Ha, virtual -1.7 to -2.0 Ha. CCSD then has denominators near +7 Ha and gives T2 ~ 0.
   Its correlation energy is +4.6 mHa. Nothing is wrong with the code; the recipe is meaningless for a localized-orbital dump.
7. **A chemically sensible single-reference start exists: broken-symmetry UHF.** In the active space it is 4.9 mHa above FCI, against 362 mHa for RHF. UCCSD on top of it
   *converges*, to 0.86 mHa above FCI. The spin-unbalanced UCJ built from it (`ffsim.UCJOpSpinUnbalanced`) has overlap 0.18 to 0.49 with the ground state, against 1e-7.
   It gives **2.0 to 2.8 mHa SQD errors at 10^3 to 10^4 determinants**, where the RHF-based UCJ gives 50 to 200 mHa.
8. **Other suspects, and what optimization shows.**
   * **CCSD convergence.** Level-shifted RHF-CCSD converges, with |T2| 1.075 against 1.069 and energy within 1.2e-5 Ha. Its SQD numbers are the same within seed noise.
   * **MP2 amplitudes.** No better.
   * **`reps`.** It moves errors by 10 to 20% and changes no conclusion. `reps = 3` keeps 3 of 50 double-factorization terms (69% error in T2), and <H> of that state is
     68 mHa *above* RHF.
   * **Optimizing the parameters, one layer.** A variationally optimized spin-balanced reps=1 UCJ from the RHF reference reaches only E = -116.296 (overlap 2e-3).
   * **Optimizing the parameters, two layers.** The reps=2 version does reach the antiferromagnetic manifold: after 40 iterations it is at E = -116.430 with overlap 0.13 (0.150 at 60),
     still descending, and gives 22 mHa at 3,200 determinants. So the CCSD *parameters* are the problem, not the closed-shell ansatz as such; see section 7.

## 1. Setup

One Hamiltonian, two orbital bases. Everything below is scored against the converged FCI singlet, -116.5171803 Ha. That value is identical in both bases, found with 6 roots;
an earlier single-root Davidson on the reopt dump stopped at -116.5153 without converging. The ground state is the bottom of a Heisenberg ladder.

| state | E (Ha) | E - E_singlet (mHa) | <S^2> |
|---|---|---|---|
| S = 0 | -116.5171803 | 0 | 0 |
| S = 1 | -116.5161985 | 0.98 | 2 |
| S = 2 | -116.5141708 | 3.01 | 6 |
| S = 3 | -116.5109880 | 6.19 | 12 |

The singlet-triplet gap (0.98 mHa) is below chemical accuracy (1.6 mHa).

| basis | file | Aufbau determinant | relation |
|---|---|---|---|
| localized CASSCF (`cas`) | `hamiltonians/Fe2S2/FFP/fe2s2_10e10o_casscf_FCIDUMP_20260805` (sha `a8cf4205...`) | -105.32256 Ha (all 10 e on Fe1) | orbitals 0-4 on Fe1, 5-9 on Fe2 |
| canonical RHF (`rhf`) | rotate `cas` by C from the `hf` bundle | -116.15492 Ha (RHF) | `reopt` dump (`9e248736...`) equals it up to orbital signs (6e-7) |
| March 2026 dump | `git show 76611a59:hamiltonians/Fe2S2/fe2s2_10e10o_FCIDUMP` | -116.15493 Ha | equals `rhf` up to orbital signs (2e-5); RHF on it returns the identity |

The two other dumps at `hamiltonians/Fe2S2/` (`..._FCIDUMP_20260711` and `..._FCIDUMP_20260827`) are the localized basis as well. All of them have the same FCI.

**Where the RHF-basis dumps come from.** Every Fe2S2 dump starts from `hamiltonians/Fe2S2/FFP/fe2s210o10e_for_qsense.py`. That script writes the active space in the
CASSCF orbitals: localized Fe 3d, orbitals 0-4 on one iron and 5-9 on the other. The RHF-basis files are that same Hamiltonian, rewritten by
`make_fcidump_and_ccsd.py --fcidump_file <dump>`. That mode was added in `76611a59` and still behaves this way unless `--freeze_orbitals` is given. It does three things:

1. `fcidump.to_scf(dump).kernel()` runs an RHF inside the 10 active orbitals.
2. It runs CCSD on that RHF.
3. It calls `fcidump.from_mcscf(CASCI(scf, ...))`, which writes the integrals in the CASCI's `mo_coeff`, that is, the RHF canonical orbitals. These are delocalized
   combinations of the Fe 3d orbitals, ordered by orbital energy.

The output is h1 and eri transformed by the 10x10 CASSCF-to-RHF rotation C. Its Aufbau determinant is the RHF determinant. It looks like a generator FCIDUMP but is
not in the same orbitals. Files made this way: the March `hamiltonians/Fe2S2/fe2s2_10e10o_FCIDUMP` (with its T1/T2), and `CASSF_ROHF_orbenes/..._reopt_FCIDUMP`
("reopt" = the `mf.kernel()` re-optimization).

How the FCI ground state looks in each basis:

| | localized (`cas`) | RHF (`rhf`) |
|---|---|---|
| largest determinant weight | 0.151 (Néel: alpha on one Fe, beta on the other) | 0.019 |
| participation ratio 1/sum c^4 | 21 | 266 |
| determinants with c^2 > 1e-6 | 4,590 | 3,596 |
| weight on seniority-10, 5 e per Fe | 0.907 | n/a |
| weight on the two Néel determinants | 0.301 | n/a |
| weight by excitation rank vs RHF | n/a | rank 4: 0.51, rank 5: 0.31, rank 6: 0.16, ranks 0-2: 0.0005 |

## 2. Code audit

Recipes as implemented: `sqdlab/prepare_ucj.py` builds the CCSD amplitudes. `standard_sqd.py` builds the state with
`UCJOpSpinBalanced.from_t_amplitudes(t2, n_reps, t1)` on `hartree_fock_state`, rotates it by C, samples with `rng.choice(p = |psi|^2)` and diagonalizes. The non-split path
uses pyci; the split path uses pyscf `selected_ci.kernel_fixed_space`.

| check | how | result |
|---|---|---|
| production energies reproduce | independent sampler and diagonalizer (pyscf `contract_2e` + Lanczos), same seeds as the CSVs, 1e4 shots, all 3 recipes x reps 1-3 x split on/off | 18/18 rows: same dimension, energy within 2e-7 Ha (eigensolver tolerance) |
| historical rows reproduce | March FCIDUMP + March T1/T2 through the current `standard_sqd.py` | 36/36 rows (replicates 1, 3, 5; 1e3 and 1e5 shots; all reps/split) within 1e-13 Ha |
| `hf` rotation direction | <H_cas> of the rotated state against <H_rhf> of the unrotated one | equal to 1e-10 (reps 1 and 3); C.T gives -115.64 (wrong) |
| T2 index convention | dE/d(eps) at eps = 0 for UCJ(eps T2, all terms) against 2 sum t_ijab (2(ia\|jb) - (ib\|ja)) | -0.281546 vs -0.281546; with a<->b swapped, -0.224992 |
| ffsim and pyscf vector layout | FCI vector energy through the ffsim operator | -116.5171803 (layout consistent) |
| alpha/beta order of ffsim `STRING` | `slater_determinant(4, ([0,1],[3]))` -> `'10000011'` | **beta is the left half.** `standard_sqd.py` takes `x[:norb]` as alpha, so alpha and beta are swapped (defect b) |
| does the swap matter here? | max \|P(a,b) - P(b,a)\| for the spin-balanced singlet | 5e-18. The Hamiltonian is spin-free, so the swapped subspace is the spin-flip image of the right one and has the same spectrum. Harmless for (5,5); wrong for N_alpha != N_beta |
| split-spin eigensolver convergence | full 63,504-dimensional product space through `kernel_fixed_space` | cas: 0.000 mHa. **rhf: +0.82 mHa, <S^2> = 1.6 with the default `max_cycle = 100`**; 0.003 mHa with 500 cycles (defect a) |

**Defect a in production** (`E5_davidson_bias.csv`). The production subspaces are rebuilt from the CSV seeds (reps = 3, split spins) and solved with 100 and with 2000 cycles.
The 100-cycle energy equals the production energy to within 3e-8 Ha in every row.

| recipe | replicate | 1e4 | 1e5 | 1e6 | 1e7 shots |
|---|---|---|---|---|---|
| CASSCF `hf`: bias (mHa) | 1, 2 | 0.0, 0.0 | 0.0, 0.0 | 0.0, 0.0 | 0.0, 0.0 |
| reopt `input`: bias (mHa) | 1 | 0.003 | 4.37 | 4.63 | 6.91 |
| reopt `input`: bias (mHa) | 2 | 0.0 | 3.67 | 6.19 | 9.44 |

Neither solver warns. The bias is about 5% of the reopt errors (140 to 180 mHa), so it changes no conclusion here. It is a correctness bug that can hit any split-spin run
in a basis where the solver converges slowly. Not checked here: the historical `UCJ_SQD` split rows (RHF basis, same code path, so very likely affected), N2 UCJ in HF
orbitals, and QSENSE with `--split_spins` (`main.py:2053`, same defaults). The Fe2S2 QSENSE study runs `split_spins = false`.

**Reps truncation.** `from_t_amplitudes(n_reps = k)` keeps the first k of the 2 x nocc x nvir = 50 double-factorization terms, ordered by the outer eigenvalue; each outer
eigenvector gives two "quadrature" terms. So `reps = 1` is half of the leading term.

| amplitudes | k = 1 | 2 | 3 | 4 | 6 | 10 | 50 |
|---|---|---|---|---|---|---|---|
| `hf` bundle: relative error of reconstructed T2 | 0.85 | 0.79 | 0.69 | 0.66 | 0.50 | 0.31 | 0 |
| <H> of the UCJ state (Ha); RHF = -116.1549 | -116.1748 | -116.0760 | -116.0870 | | | | -116.2014 |

## 3. Open question 1: the historical data

* `hamiltonians/Fe2S2/fe2s2_10e10o_FCIDUMP` was committed at `76611a59` (2026-03-19), together with `fe2s2_10e10o_t1.txt` and `fe2s2_10e10o_t2.npy`. That dump is the
  active-space Hamiltonian in canonical RHF orbitals: Aufbau energy -116.154926 Ha, RHF returns the identity, diagonal Fock -0.36 ... +0.38 Ha.
* `d5ed8c60` (2026-08-05, "Date-stamp Fe2S2 FFP generated artifacts, move prior outputs up a level") overwrote that path with the localized CASSCF dump: 6,164 changed lines,
  Aufbau energy -105.32 Ha. The T2 file was not touched; the T1 file was deleted from the tip earlier, at `60defde6`.
* Running the March FCIDUMP and T1/T2 through today's `standard_sqd.py` with the CSV seeds reproduces every checked historical row to 1e-13 Ha
  (`reproduce_historical.py`).
* The historical T2 (norm 0.91) and today's RHF bundles (norm 1.07) are both unconverged RHF-CCSD amplitudes from different iteration budgets. Hence historical and
  `reopt`-`input` agree within a few mHa (geometric means 222 -> 150 against 227 -> 146 mHa) but not exactly.

So the historical data is the RHF-basis recipe, the same physics as `reopt` + `input`. Its PROVENANCE note (archive tag) should say the dump was in the RHF basis from the
start, and that the file at that path was replaced on 2026-08-05.

## 4. Support of the UCJ state, in principle

The UCJ state is U|Phi> with U a product of orbital rotations and diagonal-Coulomb phases exp(i sum J_pq n_p n_q).

* **An orbital rotation spreads a determinant everywhere.** Acting on a determinant, it gives amplitudes equal to products of 5x5 minors of the rotation matrix (alpha) and of
  the beta matrix. For a generic rotation every minor is nonzero, so one rotation already gives full support on the N_alpha = N_beta = 5 sector.
* **The phases change nothing about support.** Diagonal-Coulomb gates only multiply amplitudes by phases in their own basis.
* **What the circuit conserves.** It conserves N_alpha and N_beta. With `from_t_amplitudes`, J_aa = J_ab, so the Jastrow is spin-free and the state is an exact singlet.
  Neither constraint makes any S_z = 0 determinant structurally zero.
* **Where support can fail.** Only for rotations that are block-diagonal (symmetry; ORBSYM is all 1 here) or near the identity. In those cases amplitudes decay like
  (angle)^(excitation rank).

Numerically (`E1_support.csv`), counting determinants above each probability threshold out of 63,504:

| state | basis | p > 1e-14 | p > 1e-8 | p > 1e-6 | p > 1e-4 | p_max | participation |
|---|---|---|---|---|---|---|---|
| random UCJ, reps = 1 | cas | 63,504 | 63,455 | 58,256 | 666 | 0.0005 | 22,787 |
| CCSD UCJ (`hf`), reps = 1 | cas | 63,472 | 47,871 | 21,122 | 2,335 | 0.0020 | 2,516 |
| CCSD UCJ (`hf`), reps = 3 | cas | 63,497 | 50,429 | 23,516 | 2,811 | 0.0018 | 3,070 |
| CCSD UCJ (`hf`), all 50 terms | cas | 63,504 | 56,268 | 24,733 | 2,058 | 0.0029 | 2,343 |
| RHF determinant (no circuit) | cas | 62,630 | 38,334 | 15,532 | 1,804 | 0.0041 | 1,126 |
| CCSD UCJ (`hf`), reps = 1 | rhf | 27,602 | 1,840 | 424 | 62 | 0.76 | 1.7 |
| CCSD UCJ (`hf`), reps = 3 | rhf | 37,476 | 2,964 | 667 | 99 | 0.51 | 3.5 |
| CCSD UCJ (`hf`), all 50 terms | rhf | 63,444 | 16,499 | 3,045 | 270 | 0.33 | 7.7 |
| `reopt` + `input`, reps = 3 | rhf | 36,953 | 2,966 | 677 | 97 | 0.51 | 3.5 |
| historical (March T1/T2), reps = 3 | rhf | 32,458 | 2,742 | 653 | 102 | 0.55 | 2.9 |
| `input` on CASSCF dump, reps = 1 | cas | 3,213 | 99 | 39 | 3 | 0.999 | 1.0 |
| `input` on CASSCF dump, reps = 3 | cas | 4,291 | 145 | 39 | 3 | 0.999 | 1.0 |
| exact FCI ground state | cas | 62,640 | 18,020 | 4,590 | 388 | 0.15 | 21 |
| exact FCI ground state | rhf | 62,211 | 14,780 | 3,596 | 951 | 0.019 | 266 |

The `input`-on-CASSCF state is the Aufbau determinant (p = 0.999): its T2 has norm 0.0015, so the rotations are near the identity. Support is not the question. The question is
whether the effective support, p > ~1/shots, covers the ground state.

## 5. Support in practice: where the ground state is, and where the UCJ state puts its shots

Overlap with the ground state and expected FCI weight captured, W(N) = sum_x |c_x|^2 [1 - (1 - p_x)^N] (exact, no sampling noise, non-split):

| state | basis | <H> (Ha) | \|<FCI\|psi>\|^2 | W(1e4) | W(1e5) | W(1e6) | W(1e7) |
|---|---|---|---|---|---|---|---|
| RHF determinant | cas | -116.1549 | 6.0e-9 | 0.021 | 0.078 | 0.153 | 0.251 |
| CCSD UCJ `hf` reps = 1 | cas | -116.1748 | 7.1e-8 | 0.055 | 0.158 | 0.265 | 0.382 |
| CCSD UCJ `hf` reps = 3 | cas | -116.0870 | 1.4e-7 | 0.088 | 0.179 | 0.299 | 0.433 |
| CCSD UCJ `hf` reps = 3 | rhf | -116.0870 | 1.4e-7 | 0.000 | 0.000 | 0.001 | 0.011 |
| historical reps = 3 | rhf | -116.1909 | 1.0e-7 | 0.000 | 0.000 | 0.000 | 0.001 |
| CCSD UCJ all 50 terms | cas | -116.2014 | 5.3e-5 | 0.171 | 0.463 | 0.841 | 0.949 |
| random UCJ reps = 1 | cas | -115.4724 | 5.4e-5 | 0.130 | 0.650 | 0.954 | 0.998 |
| exact FCI \|c\|^2 (ideal sampler) | cas | -116.5172 | 1 | 0.960 | 0.989 | 0.998 | 1.000 |
| exact FCI \|c\|^2 (ideal sampler) | rhf | -116.5172 | 1 | 0.954 | 0.994 | 0.999 | 1.000 |

A random-parameter circuit captures more of the ground state than the CCSD-seeded one from 1e5 shots on. The circuit adds little over the bare rotated RHF determinant.

**FCI weight binned by the probability the sampler gives each determinant** (`E1b_weight_by_pbin.csv`). Columns are probability bins; entries are FCI weight.

| sampler | basis | < 1e-14 | 1e-14 .. 1e-10 | 1e-10 .. 1e-8 | 1e-8 .. 1e-7 | 1e-7 .. 1e-6 | 1e-6 .. 1e-4 | > 1e-4 |
|---|---|---|---|---|---|---|---|---|
| UCJ reps = 1 | rhf | 0.293 | 0.606 | 0.101 | 0.000 | 0.000 | 0.000 | 0.000 |
| UCJ reps = 3 | rhf | 0.103 | 0.725 | 0.127 | 0.045 | 0.000 | 0.000 | 0.000 |
| UCJ reps = 1 | cas | 0.313 | 0.105 | 0.160 | 0.060 | 0.142 | 0.201 | 0.019 |
| UCJ reps = 3 | cas | 0.301 | 0.080 | 0.090 | 0.151 | 0.115 | 0.174 | 0.089 |
| RHF determinant | cas | 0.408 | 0.110 | 0.147 | 0.134 | 0.076 | 0.125 | 0.000 |

In the RHF basis, 99.99% of the FCI weight sits on determinants the UCJ state gives p < 1e-7, so they are out of reach even at 1e7 shots. In the localized basis about 30%
of the weight, essentially the Néel pair, sits below 1e-14.

**Why the closed-shell states miss it.** Probability by excitation rank relative to the RHF determinant, in the RHF basis:

| rank | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|---|
| FCI weight | 0.0000 | 0.0000 | 0.0005 | 0.018 | 0.511 | 0.308 | 0.163 |
| UCJ reps = 1 | 0.764 | 0.088 | 0.135 | 0.008 | 0.006 | 0.000 | 0.000 |
| UCJ reps = 3 | 0.510 | 0.058 | 0.355 | 0.021 | 0.057 | 0.000 | 0.000 |

Localized basis, probability by seniority:

| seniority | 0 | 2 | 4 | 6 | 8 | 10 |
|---|---|---|---|---|---|---|
| FCI | 0.000 | 0.000 | 0.000 | 0.014 | 0.079 | **0.907** |
| UCJ reps = 1 | 0.013 | 0.173 | 0.413 | 0.321 | 0.076 | 0.004 |
| UCJ reps = 3 | 0.010 | 0.155 | 0.406 | 0.336 | 0.086 | 0.007 |
| RHF determinant | 0.030 | 0.233 | 0.427 | 0.265 | 0.044 | 0.002 |

Localized basis, probability by number of electrons on Fe1 (orbitals 0-4); N(Fe1) = 2, 3, 7, 8 carry under 0.025 everywhere:

| N(Fe1) | 4 | 5 | 6 |
|---|---|---|---|
| FCI | 0.038 | **0.924** | 0.038 |
| UCJ reps = 1 | 0.190 | 0.613 | 0.190 |
| UCJ reps = 3 | 0.170 | 0.616 | 0.171 |
| RHF determinant | 0.252 | 0.497 | 0.248 |

The ground state is two high-spin d5 ions coupled antiferromagnetically: every d orbital singly occupied, 5 electrons per iron. A closed-shell determinant must doubly occupy
five orbitals, so it is almost orthogonal to that (6e-9). One to three CCSD-seeded UCJ layers do not rotate it into the covalent manifold; even all 50 terms reach only
5e-5 overlap. The Néel pair gets
p = 5e-16 (reps 1), 1.6e-14 (reps 3) and 2.6e-19 (the RHF determinant).

**The Néel determinants decide the localized-basis SQD energy.** A controlled test on uniform samples of 1e4 shots, non-split, about 9,250 determinants:

| subspace | error (mHa) |
|---|---|
| seed 1 (contains one Néel determinant) | 33.7 |
| seed 1 with the Néel pair removed | 169.6 |
| seed 3 (contains neither) | 181.3 |
| seed 3 with the Néel pair added | 31.6 |

The answer is checked against three Lanczos roots from two start vectors. At this size, two determinants are worth about 150 mHa. A sampler that gives them p ~ 1e-14
in non-split mode pays that price until its subspace is large enough to compensate. The CCSD-seeded UCJ is still at 46 to 48 mHa with 40,000 determinants, where
uniform is at 12 mHa.

## 6. SQD error against shots and dimension

`E2_error_vs_dim.csv` (split-spin solves with `max_cycle = 2000`) and `E2b_error_vs_dim_alt.csv`. Three seeds per cell. Entries are mean error ± SD in mHa
(mean dimension). "dets" means the sampled determinants only; "split" means the product of the unique alpha and beta strings, as in production.

**Localized (CASSCF) basis: the QSENSE frame.**

| sampler | mode | 1e3 | 1e4 | 1e5 | 1e6 | 1e7 shots |
|---|---|---|---|---|---|---|
| RHF determinant (rotated) | dets | 289 ± 14 (727) | 234 ± 2 (3,229) | 167 ± 3 (8,985) | 116 ± 1 (18,594) | 72 ± 3 (29,939) |
| CCSD UCJ reps = 1 | dets | 249 ± 30 (853) | 179 ± 10 (4,411) | 137 ± 4 (12,364) | 92 ± 4 (24,762) | 46 ± 4 (38,394) |
| CCSD UCJ reps = 3 | dets | 215 ± 5 (883) | 149 ± 1 (4,836) | 130 ± 2 (13,444) | 83 ± 6 (26,743) | 48 ± 1 (40,653) |
| MP2 UCJ reps = 3 | dets | 278 ± 10 (707) | 217 ± 4 (3,029) | 164 ± 13 (8,382) | 104 ± 4 (17,122) | 66 ± 2 (27,800) |
| uniform | dets | 230 ± 25 (992) | 83 ± 85 (9,248) | 9.3 ± 2.8 (50,401) | 0 (full) | 0 (full) |
| random UCJ reps = 1 | dets | 225 ± 17 (977) | 84 ± 87 (8,284) | 19 ± 3 (35,985) | 2.8 ± 0.6 (58,523) | 0.3 ± 0.2 (62,986) |
| **BS-UHF determinant** | dets | 10.1 ± 0.3 (18) | 5.9 ± 0.1 (44) | 4.1 ± 0.2 (111) | 3.2 ± 0.0 (263) | 2.8 ± 0.0 (531) |
| **BS-UCCSD UCJ reps = 1** | dets | 6.6 ± 0.7 (41) | 4.0 ± 0.1 (120) | 3.0 ± 0.0 (399) | 2.6 ± 0.0 (1,003) | 2.5 ± 0.0 (2,304) |
| **BS-UCCSD UCJ reps = 3** | dets | 7.1 ± 0.7 (56) | 3.5 ± 0.1 (208) | 2.8 ± 0.0 (659) | 2.5 ± 0.0 (1,735) | 2.4 ± 0.0 (4,142) |
| **BS-UCCSD UCJ all terms** | dets | 10.4 ± 0.6 (122) | 3.9 ± 0.2 (426) | 2.3 ± 0.0 (1,284) | 1.3 ± 0.0 (3,652) | 0.8 ± 0.0 (8,983) |
| exact FCI \|c\|^2 | dets | 16.0 ± 1.3 (288) | 5.1 ± 0.2 (765) | 2.5 ± 0.0 (2,525) | 0.8 ± 0.0 (6,139) | 0.2 ± 0.0 (12,372) |
| CCSD UCJ reps = 1 | split | 132 ± 11 (16,088) | 67 ± 7 (35,759) | 17 ± 3 (54,059) | 3.5 ± 0.6 (61,092) | 1.6 ± 0.3 (62,500) |
| CCSD UCJ reps = 3 | split | 125 ± 2 (17,743) | 57 ± 8 (40,187) | 12 ± 2 (57,119) | 2.6 ± 0.4 (62,001) | 0.5 ± 0.7 (63,252) |
| uniform | split | 1.3 ± 0.5 (61,586) | 0 (full) | 0 | 0 | 0 |
| random UCJ reps = 1 | split | 2.5 ± 0.5 (57,675) | 0 (full) | 0 | 0 | 0 |
| **BS-UHF determinant** | split | 8.2 ± 0.3 (93) | 3.3 ± 0.1 (380) | 2.7 ± 0.0 (1,121) | 2.4 ± 0.1 (2,737) | 2.1 ± 0.0 (6,622) |
| **BS-UCCSD UCJ reps = 1** | split | 4.8 ± 0.6 (269) | 2.8 ± 0.0 (1,097) | 2.4 ± 0.0 (4,443) | 2.0 ± 0.0 (12,555) | 2.0 ± 0.0 (26,229) |
| **BS-UCCSD UCJ reps = 3** | split | 4.5 ± 0.5 (346) | 2.6 ± 0.0 (1,417) | 2.2 ± 0.1 (5,781) | 2.0 ± 0.0 (15,712) | 1.4 ± 0.0 (30,097) |
| **BS-UCCSD UCJ all terms** | split | 2.3 ± 0.3 (7,282) | 1.0 ± 0.0 (39,211) | 0.3 ± 0.3 (62,751) | 0 (full) | 0 (full) |
| exact FCI \|c\|^2 | split | 1.8 ± 0.2 (46,268) | 0 (full) | 0 | 0 | 0 |

The large SDs at 1e4 shots (uniform, random UCJ) are the bimodality from section 5: whether a Néel determinant was drawn.

**RHF basis: the `reopt` / historical frame.**

| sampler | mode | 1e3 | 1e4 | 1e5 | 1e6 | 1e7 shots |
|---|---|---|---|---|---|---|
| CCSD UCJ reps = 1 | dets | 257 ± 1 (31) | 251 ± 2 (99) | 246 ± 0 (260) | 239 ± 2 (570) | 232 ± 5 (1,160) |
| CCSD UCJ reps = 3 | dets | 254 ± 2 (57) | 244 ± 3 (147) | 237 ± 1 (396) | 228 ± 0 (894) | 212 ± 6 (1,893) |
| CCSD UCJ reps = 1 | split | 253 ± 2 (160) | 244 ± 3 (880) | 220 ± 2 (3,476) | 185 ± 0 (7,571) | 168 ± 2 (14,398) |
| CCSD UCJ reps = 3 | split | 247 ± 2 (432) | 228 ± 1 (1,534) | 189 ± 3 (5,450) | 175 ± 2 (11,775) | 132 ± 18 (22,648) |
| uniform | dets | 384 ± 31 (992) | 265 ± 5 (9,248) | 97 ± 5 (50,401) | 0 (full) | 0 (full) |
| exact FCI \|c\|^2 | dets | 96 ± 6 (451) | 14.3 ± 0.3 (1,279) | 3.3 ± 0.2 (2,486) | 0.8 ± 0.0 (4,623) | 0.2 ± 0.0 (9,299) |

These are the production `reopt` numbers without the Davidson bias. Production at 1e7 shots, split, reps = 3: 146 mHa at 22,586 determinants.

**Equal dimension** (`equal_dim.py`: log-log interpolation of the seed means; blank = outside the sampled range). Error in mHa.

| sampler | basis | mode | 1,000 | 3,000 | 10,000 | 20,000 | 40,000 dets |
|---|---|---|---|---|---|---|---|
| CCSD UCJ reps = 3 | cas | dets | 209 | 165 | 135 | 100 | 49 |
| RHF determinant | cas | dets | 276 | 236 | 158 | 108 | |
| uniform | cas | dets | 229 | 138 | 75 | 31 | 12 |
| random UCJ reps = 1 | cas | dets | 222 | 134 | 70 | 35 | 13 |
| exact FCI \|c\|^2 | cas | dets | 4.4 | 2.0 | 0.3 | | |
| BS-UCCSD UCJ reps = 3 | cas | dets | 2.7 | 2.4 | | | |
| BS-UCCSD UCJ all terms | cas | dets | 2.6 | 1.4 | | | |
| CCSD UCJ reps = 3 | cas | split | | | | 111 | 57 |
| BS-UCCSD UCJ reps = 3 | cas | split | 3.0 | 2.4 | 2.1 | 1.8 | |
| BS-UCCSD UCJ all terms | cas | split | | | 1.9 | 1.4 | 0.95 |
| CCSD UCJ reps = 3 | rhf | split | 234 | 206 | 178 | 140 | |
| uniform | rhf | dets | 384 | 320 | 253 | 168 | 112 |
| exact FCI \|c\|^2 | rhf | dets | 22 | 2.1 | | | |

**Oracle subspaces** (top-d determinants, or top-k strings by FCI marginal; error in mHa):

| d (dets) | 10 | 100 | 300 | 1,000 | 3,000 | 10,000 | 30,000 |
|---|---|---|---|---|---|---|---|
| localized | 35.9 | 22.1 | 7.2 | 3.4 | 1.5 | 0.21 | 0.00 |
| RHF | 480 | 172 | 35 | 16 | 1.3 | 0.08 | 0.00 |

| k^2 (product of top-k strings) | 25 | 100 | 400 | 1,600 | 6,400 | 14,400 | 40,000 |
|---|---|---|---|---|---|---|---|
| localized | 20.2 | 13.3 | 6.7 | 3.2 | 2.4 | 2.0 | 1.6 |
| RHF | 650 | 382 | 163 | 107 | 9.8 | 8.1 | 2.4 |

For context, from the stored Fe2S2 report (`results/fe2s2/important_reruns`): QSENSE exact PT without amplitude access, R = 3, *after* its analytical rotation, gives
0.50 mHa at 23,000 determinants (1e4 shots). HCI gives 1.68 mHa at 1,339 and 0.93 mHa at 6,922. QSENSE is reported rotated; the UCJ rows here are unrotated.

What this shows:

* **The basis is not what separates the two UCJ curves.** Ideal sampling and the oracle need about 3,000 determinants for chemical accuracy in either basis. The
  localized basis is far more compact only at very small sizes (10 determinants: 36 against 480 mHa). What differs is the sampler: in the RHF basis the
  closed-shell-seeded state concentrates on ranks 0 to 2 and never reaches ranks 4 to 6.
* **The CCSD-seeded UCJ is a bad sampler in both bases.** In the localized basis it is level with uniform at 1,000 determinants (209 against 229 mHa), then falls far behind:
  135 against 75 at 10,000, 49 against 12 at 40,000. In split mode it "converges" only because 10 orbitals give 252 strings per spin, and at 1e5 or more shots most of
  them appear: 57,000 to 63,000 of 63,504 determinants. That is FCI by exhaustion.
* **Uniform noise reaches FCI at 1e4 shots in split mode.** For this active space, split-spin SQD at 1e4 or more shots cannot distinguish samplers. Comparisons must be
  made at equal dimension, and preferably below about 20,000 determinants.

## 7. Better references (open question 4)

`alt_refs.py`, `E3_alt_refs.csv`. Everything is solved in the active space with the CASSCF-basis integrals.

| reference / circuit | E (Ha) | E - FCI (mHa) | converged | notes |
|---|---|---|---|---|
| RHF | -116.154925 | 362 | yes | closed shell |
| RHF-CCSD (300 cycles, production) | -116.295212 | 222 | **no** | \|T2\| = 1.069 |
| RHF-CCSD (2000 cycles, DIIS 20, level shift 0.3) | -116.295224 | 222 | **yes** | \|T2\| = 1.075; energy 1.2e-5 Ha from the unconverged one; SQD results the same within seed noise |
| RHF-MP2 | -116.222868 | 294 | | |
| BS-UHF (Néel guess: alpha on Fe1, beta on Fe2) | -116.512319 | 4.86 | yes, stable | <S^2> = 4.88 (ideal broken symmetry: 5) |
| BS-UCCSD | -116.516319 | 0.86 | **yes** | \|T2ab\| = 0.65 |

| sampling state (localized basis) | <H> (Ha) | \|<FCI\|psi>\|^2 | p_max | W(1e4) | W(1e6) | W(1e7) |
|---|---|---|---|---|---|---|
| Néel determinant | -116.4812 | 0.151 | 1 | 0.151 | 0.151 | 0.151 |
| BS-UHF determinant | -116.5123 | 0.168 | 0.94 | 0.176 | 0.229 | 0.260 |
| BS-UCCSD UCJ (spin-unbalanced) reps = 1 | -116.5048 | 0.177 | 0.89 | 0.197 | 0.274 | 0.311 |
| BS-UCCSD UCJ reps = 2 | -116.5125 | 0.182 | 0.88 | 0.207 | 0.290 | 0.322 |
| BS-UCCSD UCJ reps = 3 | -116.5072 | 0.185 | 0.88 | 0.215 | 0.304 | 0.336 |
| BS-UCCSD UCJ all 50 terms | -116.5144 | 0.487 | 0.61 | 0.631 | 0.964 | 0.985 |
| MP2 UCJ (RHF) reps = 3 | -116.2451 | 9e-9 | 0.004 | 0.030 | 0.180 | 0.304 |
| converged RHF-CCSD UCJ reps = 1 | -116.1739 | 7e-8 | 0.002 | 0.055 | 0.264 | 0.384 |

**Optimized UCJ** (`optimize_ucj.py`, ffsim linear method from the CCSD/UCCSD parameters, at most 40 iterations):

| case | ansatz | start | params | <H> before -> after (Ha) | E - FCI after (mHa) | \|<FCI\|psi>\|^2 before -> after | stop |
|---|---|---|---|---|---|---|---|
| A | spin-balanced, RHF reference, reps = 1 | RHF-CCSD | 310 | -116.1748 -> -116.2957 | 221.6 | 7e-8 -> 1.8e-3 | 40-iteration limit, still creeping (~1e-5 Ha per iteration) |
| B | spin-balanced, RHF reference, reps = 2 | RHF-CCSD | 520 | -116.0760 -> -116.4300 | 87.2 | 1e-7 -> 0.130 | 40-iteration limit, still descending (~1.5 mHa per iteration); continuation in section 7a |
| C | spin-unbalanced, BS-UHF reference, reps = 1 | BS-UCCSD | 610 | -116.5048 -> -116.5145 | 2.7 | 0.177 -> 0.179 | converged (ftol) in 5 iterations |

SQD with the optimized states, in the localized basis (`E2b_error_vs_dim_opt.csv`; mean ± SD in mHa, mean dimension):

| state | mode | 1e3 | 1e4 | 1e5 | 1e6 | 1e7 shots |
|---|---|---|---|---|---|---|
| optimized A | dets | 246 ± 8 (751) | 181 ± 11 (3,546) | 116 ± 10 (10,618) | 65 ± 1 (22,391) | 28 ± 3 (36,388) |
| optimized A | split | 118 ± 3 (20,114) | 32 ± 2 (42,165) | 5.5 ± 0.7 (55,859) | 2.0 ± 0.6 (62,250) | 1.0 ± 0.6 (63,001) |
| optimized B (40 it.) | dets | 72 ± 4 (661) | 22 ± 2 (3,199) | 11 ± 0 (9,981) | 7.4 ± 0.0 (21,667) | 6.5 ± 0.0 (35,442) |
| optimized B (40 it.) | split | 28 ± 6 (36,811) | 7.9 ± 0.3 (45,574) | 4.5 ± 0.1 (57,358) | 1.5 ± 0.3 (62,500) | 1.0 ± 0.6 (63,001) |
| optimized C | dets | 7.5 ± 0.7 (34) | 4.0 ± 0.1 (110) | 3.1 ± 0.0 (328) | 2.7 ± 0.0 (747) | 2.5 ± 0.0 (1,701) |
| optimized C | split | 5.3 ± 0.7 (174) | 3.1 ± 0.1 (506) | 2.4 ± 0.1 (1,735) | 2.1 ± 0.1 (4,403) | 1.7 ± 0.0 (11,156) |

What the optimization shows:

* **One optimized closed-shell layer is not enough.** Minimizing <H> for one spin-balanced layer on the RHF reference recovers 121 mHa of energy, but the state stays
  222 mHa above FCI with overlap 2e-3. At equal dimension it still samples worse than uniform noise: 28 mHa at 36,000 determinants, against 12 mHa for uniform at 40,000.
* **Two optimized closed-shell layers are a different story.** They reach overlap 0.13 after 40 iterations, still improving. Non-split SQD then gives 22 mHa at 3,200 and
  11 mHa at 10,000 determinants. At those sizes uniform gives 138 and 75 mHa, and the CCSD-seeded reps = 1 and 3 states give 194/165 and 145/135 mHa (equal-dimension
  table). So the spin-balanced UCJ on a closed-shell reference *can* express much of the antiferromagnetic state with two layers. RHF-CCSD amplitudes are a poor starting
  point for it. This is an energy-optimized (VQE-style) circuit, not the unoptimized CCSD recipe of the hardware papers.
* **Optimizing the broken-symmetry ansatz improves the energy but not the overlap.** The energy goes to 2.7 mHa above FCI, while the overlap stays at 0.18. The
  energy minimum of a one-sided broken-symmetry state is still one-sided; the singlet needs both Néel halves. For SQD this matters little, since the diagonalization
  recombines them. Optimized C gives 1.7 to 2.5 mHa at 10^3 to 10^4 determinants, about the same as the unoptimized BS-UCCSD circuit.

Points worth noting:

* **Broken-symmetry UHF is the natural single reference for an AF-coupled dimer.** In localized orbitals it is close to a Néel determinant, and its overlap with the
  singlet ground state is 0.17; the ideal value for two S = 5/2 sites is 1/6. Its spin contamination is a feature here: SQD diagonalizes in the sampled space, so spin is
  restored by the diagonalization as long as the spin-flip partners are sampled.
* **The spin-balanced UCJ cannot use it.** It applies the same orbital rotations to both spins on a closed-shell reference. `ffsim.UCJOpSpinUnbalanced.from_t_amplitudes`
  takes the UCCSD tuples directly. The state is rotated to the localized basis with separate alpha and beta matrices: `apply_orbital_rotation(vec, (Ca, Cb))`.
* **Most of the gain comes from the reference.** Low-reps spin-unbalanced UCJ improves on the bare BS-UHF determinant only by tenths of a mHa and plateaus near 2 mHa.
  The full 50-term circuit reaches 0.8 to 1 mHa. Truncating to a few terms hurts here as it does for RHF: <H> at reps = 1 is above the BS-UHF energy.
* **Symmetrizing the split strings barely helps.** Using the union of alpha and beta strings for both spins (`split_sym`) changes little for the BS states: 2.0 mHa at
  36,000 determinants (reps = 1, 1e6 shots), against 2.0 mHa at 12,600 without it.

### 7a. Continuation of B (reps = 2, up to 200 more iterations)

Restarted from the 40-iteration parameters and stopped by me after 20 more iterations, 60 in total. At 02:07 another sweep
(`experiments/parameter_sweep_naive_grid_search.py`, not started by this investigation) began using most cores. Iterations had slowed to about 70 s, and the trend was
already clear. The parameters are in `E4_opt_Bcont_x.npy`; restart with `optimize_ucj.py B 200 E4_opt_Bcont_x.npy Bcont2`.

| iteration | <H> (Ha) | E - FCI (mHa) | \|<FCI\|psi>\|^2 |
|---|---|---|---|
| 0 (CCSD) | -116.0760 | 441 | 1.0e-7 |
| 40 | -116.4300 | 87 | 0.130 |
| 60 | -116.4404 | 77 | 0.150 |

At 60 iterations (non-split SQD, localized basis, 3 seeds): 61 ± 2 mHa (626 dets), 20.2 ± 0.6 (2,852), 10.0 ± 0.1 (8,881), 7.5 ± 0.0 (19,656) at 1e3 to 1e6 shots.
That is barely better than at 40 iterations. The expected FCI weight captured stays at 0.31 to 0.39 from 1e4 to 1e7 shots, so a large part of the ground state is still out
of reach. Improvement had slowed to about 0.5 mHa per iteration. A converged reps = 2 optimum is probably tens of mHa above FCI, but that was not established.

## 8. Answers to the open questions of 2026-10-01

0. **(New) Is the code correct, and does the ansatz have full support?** The code is correct, apart from defects a and b in section 2. The ansatz has full support in
   principle and numerically. The failure is physical: a closed-shell reference with a few CCSD-seeded Jastrow layers is orthogonal (1e-7) to an antiferromagnetic
   ground state. It puts p ~ 1e-14 on the Néel and covalent determinants that carry 30% and 91% of the ground state. The parameters are at fault as much as the
   reference: energy-optimizing two spin-balanced layers raises the overlap to 0.13 (section 7).
1. **What did the historical data do?** It used the RHF-basis FCIDUMP that sat at that path until 2026-08-05, with its own unconverged RHF-CCSD T1/T2. Reproduced 36/36
   (section 3).
2. **Is a UCJ baseline that covers 98% of the space comparable at equal dimension?** No. The `hf` CASSCF-frame curve is FCI by exhaustion. At equal dimension it is worse than
   uniform random determinants beyond a few thousand determinants (section 6). Any split-spin comparison at 1e4 or more shots on this active space is uninformative.
3. **Unconverged amplitudes; reps.** Convergence does not matter: the level-shifted converged CCSD gives the same SQD errors within seed noise. `reps` 1 to 3 change
   the errors by 3 to 35 mHa (10 to 20%; reps = 3 is usually lowest) and no qualitative conclusion. Best-reps selection is therefore a 10 to 20% optimistic choice, and
   the figure caption should say so.
4. **A better single-reference start?** Broken-symmetry UHF + UCCSD into a spin-unbalanced UCJ, measured in the localized basis. Overlap 0.18 to 0.49; 2 to 3 mHa at
   10^3 to 10^4 determinants; it converges where RHF-CCSD does not. Natural orbitals or CASCI amplitudes were not tried; nothing here suggests they are needed.
5. **Which recipe is the manuscript baseline?** Your call; options are below.

## 9. Decisions for you

**Baseline choice.** The four candidate UCJ baselines say different things:

| option | what it represents | Fe2S2 behaviour | caveat |
|---|---|---|---|
| A. RHF-CCSD UCJ in the RHF basis (`reopt` + `input` = historical) | RHF-CCSD UCJ, the full UCJ (Robledo-Moreno et al. used its local variant, LUCJ), measured in the basis it was built in | 130-170 mHa at 10^4 dims; a strawman for this system | split-spin numbers need the Davidson fix (-4 to -9 mHa) |
| B. RHF-CCSD UCJ rotated to the localized basis (`hf`) | same circuit, measured in the QSENSE frame | "converges" only by covering the whole space; worse than uniform at equal dimension | split-spin curves are meaningless at 1e4 shots or more |
| C. BS-UCCSD spin-unbalanced UCJ in the localized basis | the best single-reference circuit start for an AF dimer | 2-3 mHa at 10^3-10^4 dims; plateaus near 2 mHa at reps 1-3 | needs a new preparation path (UHF + UCCSD + `UCJOpSpinUnbalanced`) |
| D. energy-optimized spin-balanced UCJ, reps = 2 | what the standard ansatz can do once optimized (VQE-style) | 22 mHa at 3,200, 6.5 mHa at 35,000 dims (40 iterations, not converged) | classical optimization cost; not the unoptimized hardware recipe |

The current `input` + CASSCF curve (3.6 to 0.7 Ha) should not be shown as a UCJ result. It samples the Aufbau determinant of a 10-electron-on-one-iron configuration.

**Code changes I did not make** (each is small; say which you want):
1. Set `myci.max_cycle` (for example 1000) in the split-spin paths of `standard_sqd.py` and `main.py`, and fail if the solver did not converge. Re-run or re-solve the
   affected split-spin rows: Fe2S2 `reopt` UCJ, and any RHF-basis split-spin data.
2. Fix the alpha/beta order in `standard_sqd.py`: ffsim `STRING` is beta then alpha. Also fix `revert_and_interleave` in `--sample_only`.
3. `prepare_ucj.py`: refuse `input` when the frozen reference has an inverted occupied-virtual gap or a positive CCSD correlation energy. This is the case for every
   localized-orbital dump.
4. If option C is chosen: a `bs-uhf` CCSD reference (Néel guess from `af_blocks`) that saves (Ca, Cb) and UCCSD tuples, plus `UCJOpSpinUnbalanced` in `standard_sqd.py`.

## 10. Reproduction

All scripts run from the repository root with `.venv/bin/python`. They read only the files listed.

| file | sha256 (first 16) |
|---|---|
| `hamiltonians/Fe2S2/FFP/fe2s2_10e10o_casscf_FCIDUMP_20260805` | `a8cf420580483907` |
| `hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_20260827_reopt_FCIDUMP` | `9e248736152966a9` |
| `results/ucj_ccsd/a8cf...86b_hf_v1.npz` | `994a42bf1e964f5d` |
| `results/ucj_ccsd/a8cf...86b_input_v1.npz` | `35423cf6aa9c6368` |
| `results/ucj_ccsd/9e24...86c_input_v1.npz` | `e211462bbf439780` |
| March FCIDUMP / T1 / T2 | `git show 76611a59:hamiltonians/Fe2S2/fe2s2_10e10o_{FCIDUMP,t1.txt,t2.npy}` (copies in the folder) |

| script | produces | runtime (15-core laptop) |
|---|---|---|
| `check_code.py` | section 2 checks | 1 min |
| `reproduce_historical.py` | section 3 (36 rows) | 3 min |
| `check_davidson.py` | `E5_davidson_bias.csv` | 5 min |
| `support.py`, `weight_structure.py` | `E1_support.csv`, `E1b_weight_by_pbin.csv`, section 5 tables | 2 min |
| `error_vs_dim.py 6` | `E2_error_vs_dim.csv` (`..._maxcycle100.csv` is the first run, with the solver defect) | 25 min |
| `alt_refs.py` | `E3_*` (BS-UHF, UCCSD, MP2, level-shifted CCSD, states) | 1 min |
| `error_vs_dim_alt.py alt 6` / `opt 6` | `E2b_error_vs_dim_{alt,opt}.csv` | 25 min / 10 min |
| `optimize_ucj.py {A,B,C} 40` (restart: `optimize_ucj.py B N <x.npy> <tag>`) | `E4_opt_*`, `E4_Bcont_sqd_dets.csv` | 0.5-2 h each |
| `equal_dim.py`, `tables.py` | the equal-dimension and shot tables | seconds |

Package versions: ffsim 0.0.83, pyscf from `uv.lock`.
