# UCJ in the original input basis

## Why reoptimization happened

Commit `76611a59` added the FCIDUMP-input branch to
`make_fcidump_and_ccsd.py`. Its intent was to generate Fe2S2 CCSD amplitudes,
but it called `mf.kernel()` and then unconditionally wrote integrals through
`save_results()`. The resulting FCIDUMP was in the new HF basis. This was a
preparation side effect, not a requirement of UCJ or SQD.

The later Fe2S2 preparation tried the original CASSCF orbital ordering with a
fixed Aufbau determinant first. The recorded reference energy was -105.32256208
Ha and the reported CCSD correlation energy +0.00464554 Ha; the sampled SQD
space was poor (26 determinants at 100,000 shots). Internal HF optimization
gave a reference of -116.15492484 Ha and a much better initialization. That
explains why the reoptimized input was retained. A positive CCSD correlation
energy alone does not prove an implementation error: CCSD is not variational.
These observations are historical measurements, not new computations here.
See [the original preparation record](../experiments/FeS2/UCJ_SQD_CASSF_ROHF_orbenes/PROVENANCE.md).

## What the production recipes now do

There is one declared input FCIDUMP per system: naive HF for each N2 geometry,
original FFP CASSCF for Fe2S2. Every method samples and solves in that input
basis. The requested final orbital optimization still produces derived output
integrals; those are results, not alternative initial Hamiltonians.

For N2, `ccsd_reference = "input"` retains the supplied orbitals and their
Aufbau reference, with no SCF optimization. For Fe2S2, `ccsd_reference = "hf"`
builds its closed-shell RHF (MS2=0) reference internally, prepares CCSD, and retains the coefficient
matrix `C[input orbital, reference orbital]`. After building the CCSD-initialized
UCJ state, `standard_sqd.py` applies `ffsim.apply_orbital_rotation(state, C, ...)`
before measuring determinants. This expresses the entire state (including its
HF reference) in the input basis. Rotating T1/T2 alone or just pointing them at
another FCIDUMP would not do this correctly.

The preparation writes a single NPZ bundle containing T1/T2, C, and reference
energy/convergence metadata. It does not write a FCIDUMP or consume any
correlated 1-RDM or ROHF orbital-energy sidecar. The bundle is keyed by input-file SHA256 and reference choice;
concurrent replicas reuse it under a file lock. The sampling process verifies
the hash before loading it. Existing legacy T1/T2 runs retain their old path.

The existing sweep command prepares this bundle automatically. To prepare it
separately without launching sampling:

```sh
.venv/bin/python -m sqdlab.prepare_ucj \
  hamiltonians/Fe2S2/FFP/fe2s2_10e10o_casscf_FCIDUMP_20260805 \
  --reference hf
```

Both recipes set `allow_nonconverged_ccsd = false`. Historical Fe2S2 and
stretched N2 CCSD calculations failed to converge; a new failure saves the
bundle and stops before sampling. The user can inspect its metadata and
explicitly accept an unconverged initialization with this TOML knob, if desired.
It is always marked unconverged; acceptance does not turn it into a converged
CCSD result. `-f` regenerates UCJ samples and solves, while reusing this unchanged
initialization (as it previously reused fixed T1/T2 files).

Validation uses actual H4/STO-3G molecular integral tensors and a UCJ state:
its expectation value in the reference basis agrees with the translated state's
expectation in the input basis to 1e-11 Ha. Transposing C fails this check, and
the determinant probabilities change as expected. Separate tests reject wrong
Hamiltonian hashes and unaccepted unconverged bundles. No production CCSD or
UCJ calculations were launched during this change.
