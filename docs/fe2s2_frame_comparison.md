# Fe₂S₂ integral comparison, 2026-09-27

The FFP and August 27 CASSCF dumps agree to numerical rerun precision. The UCJ
`reopt` dump is an orbital rotation of the August 27 dump: it represents the same
active-space Hamiltonian, but its integral arrays use a different orbital basis.
All three contain 10 orbitals, 10 electrons, and MS2 = 0.

Files, relative to the repository root:

- **FFP:** `hamiltonians/Fe2S2/FFP/fe2s2_10e10o_casscf_FCIDUMP_20260805`
- **CASSCF rerun:** `hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_FCIDUMP_20260827`
- **UCJ reopt:** `hamiltonians/Fe2S2/CASSF_ROHF_orbenes/fe2s2_10e10o_casscf_20260827_reopt_FCIDUMP`

Direct comparisons in the stored orbital ordering (Ha):

| Comparison | max abs Δh₁ | max abs Δh₂ | ΔEcore |
|---|---:|---:|---:|
| CASSCF rerun − FFP | 2.318998e-7 | 1.134597e-7 | 5.449545e-7 |
| UCJ reopt − FFP | 0.58500174 | 0.36461279 | 5.449545e-7 |

An orthogonal matrix U was recovered from the one-electron eigenvectors of the
CASSCF rerun and UCJ dumps. Their one-electron eigenvalues agree within 5.8e-15 Ha;
the minimum eigenvalue gap is 0.0178 Ha. Searching the 512 distinct relative sign
choices fixes the eigenvector signs using the full two-electron tensor.

- max abs(UᵀU − I): **1.776e-15**
- max abs(Uᵀh₁U − h₁,reopt): **6.661e-15 Ha**
- max abs(h₂ transformed on all four indices − h₂,reopt): **1.0883e-13 Ha**
- Ecore difference between these two dumps: **0 Ha**

This checks both integral tensors, beyond merely comparing ground-state energies.
For context, existing singlet FCI caches give:

| Dump | FCI energy (Ha) | SHA256 prefix |
|---|---:|---|
| FFP | -116.51718030417177 | a8cf420580483907 |
| CASSCF rerun | -116.51718030420881 | 32b7ca8665479885 |
| UCJ reopt | -116.51718030420871 | 9e248736152966a9 |

These were read from `results/fe2s2/previous_data/cache/fci/*_5_5_S0.npz`; each cache's full
SHA256 was verified against its current input file. No new FCI calculation was run.

The production rerun TOML now uses **only the FFP FCIDUMP for all methods**.
UCJ preparation solves an internal HF reference and CCSD, saves its orbital
coefficient matrix, and translates the UCJ state back into the input CASSCF
basis **before sampling**. It never writes or uses another input FCIDUMP.
The old reoptimized amplitudes cannot simply be attached to the FFP dump
unchanged. MP2 must not use the original FFP orbital-energy sidecar: that
would introduce access to the correlated reference 1-RDM. UCJ itself never
reads orbital-energy sidecars. Its historical preparation is documented in
[the existing provenance note](../experiments/FeS2/UCJ_SQD_CASSF_ROHF_orbenes/PROVENANCE.md).

To reproduce the rotation check from the repository root using `.venv/bin/python`:

```python
from itertools import product
import numpy as np
from pyscf import ao2mo
from pyscf.tools import fcidump

root = "hamiltonians/Fe2S2/CASSF_ROHF_orbenes/"
a = fcidump.read(root + "fe2s2_10e10o_casscf_FCIDUMP_20260827")
b = fcidump.read(root + "fe2s2_10e10o_casscf_20260827_reopt_FCIDUMP")
ea, va = np.linalg.eigh(a["H1"])
eb, vb = np.linalg.eigh(b["H1"])
ga, gb = [ao2mo.restore(1, d["H2"], d["NORB"]) for d in (a, b)]
def rotate(g, u):
    return np.einsum("ijkl,ia,jb,kc,ld->abcd", g, u, u, u, u, optimize=True)
ga_eig, gb_eig = rotate(ga, va), rotate(gb, vb)
best = (np.inf, None)
for tail in product((-1, 1), repeat=9):
    s = np.array((1, *tail))
    signs = np.einsum("i,j,k,l->ijkl", s, s, s, s)
    residual = np.max(abs(ga_eig * signs - gb_eig))
    if residual < best[0]:
        best = (residual, s)
u = (va * best[1]) @ vb.T
print("eigenvalues", np.max(abs(ea - eb)))
print("orthogonality", np.max(abs(u.T @ u - np.eye(10))))
print("h1", np.max(abs(u.T @ a["H1"] @ u - b["H1"])))
print("h2", np.max(abs(rotate(ga, u) - gb)))
print("ecore", a["ECORE"] - b["ECORE"])
```
