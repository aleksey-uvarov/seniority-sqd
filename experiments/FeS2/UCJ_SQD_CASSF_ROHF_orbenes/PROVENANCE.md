# Provenance: UCJ_SQD_CASSF_ROHF_orbenes sweep

This directory holds a `parameter_sweep_standard_sqd.py` sweep for the Fe2S2
`CASSF_ROHF_orbenes` Hamiltonian, run as a sibling to the existing
`experiments/FeS2/UCJ_SQD` baseline (which used the plain-CASSCF
`hamiltonians/Fe2S2/fe2s2_10e10o_FCIDUMP`). Written 2026-09-03 because the
T1/T2 provenance for the *original* UCJ_SQD baseline had been lost -- this
file exists so that doesn't happen again.

## 1. Where the *original* UCJ_SQD baseline's T1/T2 came from

Dug out of git history (this was not previously documented anywhere):
commit `76611a5` ("Included the option to run only the CCSD calculation from
an already existing FCIDUMP file...") added `--fcidump_file` to
`make_fcidump_and_ccsd.py` and, in the same commit, added
`hamiltonians/Fe2S2/fe2s2_10e10o_FCIDUMP`, `fe2s2_10e10o_t1.txt`, and
`fe2s2_10e10o_t2.npy`. The command was (reconstructed from the diff --
`--freeze_orbitals` did not exist yet at that commit):

```
python make_fcidump_and_ccsd.py \
  --fcidump_file hamiltonians/Fe2S2/fe2s2_10e10o \
  --outname hamiltonians/Fe2S2/fe2s2_10e10o
```

(The original CASSCF-only dump used as `--fcidump_file` input is the
extensionless `hamiltonians/Fe2S2/fe2s2_10e10o` file, itself produced by
`hamiltonians/Fe2S2/10e_10o_active_space.py`.) Because `--freeze_orbitals`
didn't exist, this ran `pyscf.tools.fcidump.to_scf(...)` followed by
`mf.kernel()`, which **re-optimizes** the mean-field within the 10-orbital
active space -- i.e. it re-diagonalizes the Fock built from the CASSCF
integrals and converges to a new canonical-HF-like orbital basis *within
the same active space*, discarding the original CASSCF orbital rotation.
`save_results()` then wrote a **new** FCIDUMP (`fe2s2_10e10o_FCIDUMP`) in
that re-optimized basis, alongside T1/T2 computed in that same basis --
so the baseline's FCIDUMP is NOT the raw CASSCF dump; it's a re-optimized
derivative of it, self-consistent with its own T1/T2.

## 2. T1/T2/FCIDUMP for this sweep (CASSF_ROHF_orbenes)

Source Hamiltonian: `hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_FCIDUMP_20260827`
(has no T1/T2 of its own -- only a CASSCF orbital-coefficient dump and a
ROHF-derived orbital-energy sidecar, `fe2s2_10e10o_casscf_mo_energy_rohf5_20260827.npy`,
which is consumed by the *other* pipeline (`main.py`'s MP2/EN pair-amplitude
path via `--orbene-source sidecar`), not by `standard_sqd.py` -- `standard_sqd.py`
never reads orbital energies at all, so it played no role in this sweep).

### 2a. Tried `--freeze_orbitals` first -- rejected

`--freeze_orbitals` keeps the FCIDUMP's own orbital basis fixed (aufbau
occupation, no re-optimization) instead of re-converging HF. In principle
this is the "more correct" choice for orbitals deliberately rotated away
from canonical HF (that's what the flag was built for). In practice, for
*this* FCIDUMP it's broken: this active space is 10 electrons in 10
*wholly active* CASSCF orbitals (no frozen core inside it), so naive aufbau
occupation is not a remotely reasonable single-determinant reference:

```
python make_fcidump_and_ccsd.py \
  --fcidump_file hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_FCIDUMP_20260827 \
  --freeze_orbitals \
  --outname hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_20260827
```
&rarr; reference energy -105.32256208 Ha, CCSD correlation energy
**+0.00464554 Ha (positive -- nonphysical)**.

Empirical SQD check (shots=100000, reps=2, seed=42, against the
`CASSF_ROHF_orbenes` FCIDUMP): only 26 unique determinants sampled,
E = -109.61 Ha.

### 2b. Used: re-optimization (matches how the baseline was made)

```
python make_fcidump_and_ccsd.py \
  --fcidump_file hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_FCIDUMP_20260827 \
  --outname hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_20260827_reopt
```
&rarr; re-optimized reference energy -116.15492484 Ha, CCSD energy
-116.29522456 Ha, E_corr = -0.14029972 Ha (sane, negative). CCSD does
**not fully converge** in 300 cycles -- verified this is genuine static
correlation (Fe2S2 is a well-known multireference system), not an
iteration-budget problem: re-running with max_cycle=1000 changes E_corr by
<1e-5 Ha. The *original* baseline hit the same non-convergence when
reproduced with this same method (verified directly: re-running the
original `fe2s2_10e10o_FCIDUMP` through the identical re-optimization
command also fails to converge, E_corr = -0.14028310 Ha) -- so this isn't a
new problem introduced here, it's inherent to the system and was already
baked into the existing baseline's T1/T2.

This writes a **new**, re-optimized-basis FCIDUMP
(`fe2s2_10e10o_casscf_20260827_reopt_FCIDUMP`) alongside matching T1/T2 --
exactly mirroring how the original baseline's FCIDUMP was produced (see
Section 1). Empirical SQD check (same shots=100000, reps=2, seed=42) against
this self-consistent (FCIDUMP, T1, T2) triple: 385 unique determinants,
E = -116.27 Ha -- decisively better than the frozen-orbitals candidate, and
also better than testing these same re-optimized T1/T2 against the
*original* (basis-mismatched) `CASSF_ROHF_orbenes` FCIDUMP directly
(E = -116.06 Ha), confirming basis-consistency between T1/T2 and the
FCIDUMP being diagonalized does matter once the reference itself is sane.

**Files actually used as sweep input:**
- `hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_20260827_reopt_FCIDUMP`
- `hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_20260827_reopt_t1.txt`
- `hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_20260827_reopt_t2.npy`

(`fe2s2_10e10o_casscf_20260827_reopt_FCIDUMP_mo_energy.npy` was also written
as a side effect but is unused by this pipeline.)

## 3. Sweep command

```
python experiments/parameter_sweep_standard_sqd.py \
  hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_20260827_reopt_FCIDUMP \
  hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_20260827_reopt_t1.txt \
  hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_20260827_reopt_t2.npy \
  --output_dir experiments/FeS2/UCJ_SQD_CASSF_ROHF_orbenes \
  --shots 10000,100000,1000000,10000000 \
  --reps 1,2,3 \
  --rotate-orbitals true,false \
  --rotation-gradient-method analytical \
  --rotation-max-macro 20 \
  --n-jobs 6
```

`--split-spins` was left at the script default (`true,false`), matching the
existing `UCJ_SQD` baseline's sweep structure. `rotate_orbitals=true` +
`split_spins=true` combinations are automatically skipped by the sweep
script (unsupported by `standard_sqd.py`). `--replicates` was left at the
default of 1 (single run per config, no `replicate_N/` subdirectories) --
unlike the baseline's 5 replicates -- since a replicate count wasn't
specified for this run; rerun with `--replicates 5` to match the baseline's
structure if more statistical repeats are wanted.

Run via `uv run` (this repo's environment is managed with `uv`, see
`uv.lock` / `.python-version`).

## 4. Known limitations

### 4a. T1/T2 and FCIDUMP must share the same orbital basis

The T1/T2 amplitudes parameterize the UCJ circuit, which generates a sampling
distribution over Slater determinants. Those determinants are then used to build
a subspace of the Hamiltonian (the FCIDUMP) for exact diagonalization. If the
T1/T2 are defined in one orbital basis and the FCIDUMP in another, the sampled
determinants will be biased toward configurations that are important in the
*wrong* basis — the circuit is sampling in one frame while the Hamiltonian lives
in another.

This sweep avoids the problem by using the self-consistent triple produced by
re-optimization: `make_fcidump_and_ccsd.py` re-converges HF within the active
space, runs CCSD in that HF basis, and writes a *new* FCIDUMP in the same
re-optimized basis alongside matching T1/T2. But the original scientific
question was about the CASSCF orbital basis
(`fe2s2_10e10o_casscf_FCIDUMP_20260827`), not the re-optimized HF basis. The
re-optimized FCIDUMP is a rotated derivative of the CASSCF one — the eigenvalues
of the full Hamiltonian are identical (it's a unitary rotation within the active
space), but the orbital basis is different, so any property that depends on
which orbitals are which (e.g. orbital-resolved occupancies, comparison with
CASSCF natural orbitals) is affected.

If you want T1/T2 in the *original* CASSCF basis, `--freeze_orbitals` is the
right idea in principle, but it fails for this system (see Section 2a). A
possible alternative: compute CISD in the CASSCF basis (ffsim's
`UCJOpSpinBalanced.from_cisd_vec` can initialize UCJ from a CISD vector
directly), or optimize the UCJ parameters variationally (see Section 4b).

### 4b. Ansatz optimization (future work)

This sweep uses CCSD-derived UCJ parameters with no further optimization, which
matches what Robledo-Moreno et al. (Sci. Adv. 11, eadu9991, 2025) did for their
quantum hardware experiments on [2Fe-2S] and [4Fe-4S]. However, the paper also
develops a formalism for optimizing the circuit parameters to minimize the SQD
energy directly (SM Sec. 2), and demonstrates it in classical noiseless
simulations using COBYLA (SM Sec. 3.0.2). They flag closing this
quantum-classical optimization loop as future work.

For this system, ansatz optimization is likely more important than usual: CCSD
does not converge for Fe2S2 10e10o (genuine multireference character), so the
T1/T2 amplitudes used to initialize the UCJ are from a non-converged CCSD run
and may be poor. Optimizing the UCJ parameters post-initialization —
e.g. `scipy.optimize.minimize(sqd_energy, op.to_parameters(), method='COBYLA')`
where each function evaluation runs a full SQD cycle — could significantly
improve sampling quality. ffsim supports this via
`UCJOpSpinBalanced.to_parameters()` / `from_parameters()`.

Additionally, `from_t_amplitudes` accepts `interaction_pairs` to restrict which
diagonal Coulomb matrix entries are nonzero (making it a local UCJ / LUCJ, as in
the paper) and `optimize=True` to refine the double factorization itself.
