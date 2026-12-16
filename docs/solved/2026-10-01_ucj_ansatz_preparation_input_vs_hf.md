# UCJ-SQD ansatz preparation: `input` against `hf` reference (Fe2S2)

Status: **investigated 2026-10-02; the baseline choice is still open.** See [2026-10-02_ucj_support_and_preparation_report](../unsolved/2026-10-02_ucj_support_and_preparation_report.md).
Questions 0 to 4 are answered there, and question 5 is set up as a decision. The UCJ baseline of the Fe2S2 report remains a placeholder until it is chosen.

## Question

The UCJ-SQD state is built from CCSD amplitudes T1/T2 (`ffsim.UCJOpSpinBalanced.from_t_amplitudes`) and applied to a single reference determinant. The Hamiltonian is
never changed; the open choice is which determinant, in which orbital basis, CCSD expands around, and whether the state is rotated back to the Hamiltonian's basis.
The Fe2S2 result depends on it by orders of magnitude, and one of the recipes (the historical one) is not understood.

## The recipes

| name | CCSD reference | state sampled in | code |
|---|---|---|---|
| `input` | the FCIDUMP's own orbitals as given (`mo_coeff = I`), first 5 occupied in file order, no SCF | the input basis | `make_fcidump_and_ccsd.freeze_reference_from_fcidump`, `sqdlab/prepare_ucj.py` |
| `hf` | RHF SCF on the FCIDUMP integrals (`mf.kernel()`), CCSD in the RHF basis | the input basis, after rotating the state with `C[input, reference]` | `sqdlab/prepare_ucj.py`, `standard_sqd.py` |
| historical `UCJ_SQD` (5 replicates) | T1/T2 files from `make_fcidump_and_ccsd.py --fcidump_file` (commit `76611a59`, `mf.kernel()`); the T1 file is not in the repository | unclear, see open question 1 | `experiments/FeS2/UCJ_SQD/`, `experiments/FeS2/UCJ_SQD_CASSF_ROHF_orbenes/PROVENANCE.md` (archive tag) |

Fe2S2 (10e,10o) has two forms of one Hamiltonian: the CASSCF-basis dump (`hamiltonians/Fe2S2/FFP/fe2s2_10e10o_casscf_FCIDUMP_20260805`) and its RHF-re-optimized form
(`hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_20260827_reopt_FCIDUMP`, frame `reopt`). Energy of the Aufbau determinant: -105.32256 Ha (CASSCF basis),
-116.15492 Ha (RHF basis, the RHF reference). FCI is -116.5172 Ha for both.

## Results (geometric-mean absolute error in Ha and mean sampled dimension; reps = 3, split spins on; 1e4 -> 1e7 shots)

| run | replicates | error | dimension |
|---|---|---|---|
| CASSCF dump, `input` | 5 | 3.65 -> 0.68 | 42 -> 952 |
| CASSCF dump, `hf` | 3 | 0.063 -> 0.0013 | 39,000 -> 63,000 (full space: 63,504) |
| RHF dump (`reopt`), `input` | 5 | 0.227 -> 0.146 | 1,850 -> 22,600 |
| historical `UCJ_SQD` | 5 | 0.222 -> 0.150 | 1,530 -> 19,700 |

Checks made: the CCSD in the `hf` bundle did not converge (300 cycles); `input` on the CASSCF dump "converges" to T2 norm 0.0015 (the circuit does nothing). T2 norm of the
historical file 0.91, of the `hf` bundle 1.07. The `hf` rotation is right: the RHF determinant rotated into the CASSCF basis has E = -116.154924707683 Ha under the input
Hamiltonian, equal to the bundle's reference energy to 1e-12 (the transposed matrix gives -115.633). N2 1.10 control with the new code: error 0.0325 / 0.0256 Ha at 1e4 / 1e6 shots
(1 replicate) against 0.0309 / 0.0261 (historical, 5 replicates). Applying the `hf` amplitudes without rotating (1 replicate, reps 1, split off) gives 0.90 / 0.41 Ha at 1e4 / 1e6
shots, which is not the historical 0.23 / 0.22: that explanation of the historical data is rejected.

## Open questions

0. (Added 2026-10-02) Is the code that generates the UCJ samples correct, given that the results make little sense? In principle, does the UCJ ansatz have support over the
   full Hilbert space? If it does not, SQD sampling from it cannot cover the space. This is both a code-review question and a scientific one: which determinants a
   CCSD-seeded UCJ state can reach, and whether those are the ones the ground state needs.
1. What did the historical data do? Its numbers match the consistent RHF-basis run, but its FCIDUMP equals the CASSCF dump to 1e-6 (Aufbau determinant at -105.32 Ha), and its
   PROVENANCE note says the dump was rewritten in the re-optimized basis.
2. Sampling in the RHF basis gives subspaces of 1e3 to 2e4 determinants; rotating the same kind of state into the CASSCF basis spreads it over almost the whole Hilbert space
   (15,500 determinants carry p > 1e-6 for the rotated RHF determinant alone). Is a UCJ baseline that covers 98% of the space comparable at equal dimension?
3. Effect of the unconverged CCSD amplitudes (all Fe2S2 `hf` and RHF-basis runs); effect of `reps`, which the best-reps selection currently hides.
4. A better single-reference start for a strongly correlated antiferromagnetic system: ROHF or UHF amplitudes, natural orbitals, CASCI-derived amplitudes.
5. Which recipe is the UCJ baseline of the manuscript.

## Where

- Declared in `studies/fe2s2_important_reruns.toml` (two UCJ experiments, both `input`, 5 replicates; the report draws both curves). The `hf` run (3 replicates) is on disk and no longer declared.
- Data: `experiments/Fe2S2_sweep_important_reruns/fe2s2_{CASSCF,reopt}_ucj_ccsdreference-input_*` and `..._ccsdreference-hf_*`; bundles `results/ucj_ccsd/*_{input,hf}_v1.npz` (not tracked).
- Method description: `docs/ucj_original_basis.md` (archive tag `investigations-2026-09-30`).
