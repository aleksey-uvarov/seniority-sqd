# MP2 orbital-energy policy

The original Fe₂S₂ FFP orbital-energy file contains CASSCF generalized-Fock
orbital energies. Its generator uses the correlated CASSCF 1-RDM, so these
energies are excluded from new MP2 runs. Retaining the FFP **integrals** does not
justify using those **energies**.

**Fe₂S₂ MP2 generation is deferred pending an approved denominator source.**
Its proposed recipe is preserved as commented TOML, excluded from executable
sweeps and the new angle-prescription comparison. No replacement denominator
prescription is silently selected. N₂ retains its matching mean-field HF
sidecars in the naive-HF basis.

The historical ROHF(S=5) denominator experiment was tried but not followed up
and is **deprioritized given time constraints**. Its data remains available and
labelled as such. No new ROHF energy source, CLI option, or implementation is
added. Historical ROHF and original FFP results may be reproduced for the record;
they do not imply approval for new production sweeps.

Known `casscf_mo_energy` sidecars without the historical `rohf` qualifier are
rejected, including symlinks pointing to those files. This is a guard against the
repository's known correlated inputs, not certification of arbitrary renamed
external files. Fe₂S₂ MP2 planning also rejects automatic source selection.
Explicit `sidecar` mode fails on invalid shape/nonfinite values rather than
silently substituting H1 eigenvalues.

The existing `diag_h1` option is a legacy approximation: it uses H1 eigenvalues
without rotating the integrals. Their sorted eigenvalue indices need not match
the original orbital indices used by pair excitations, so this is not simply
taking diagonal entries and does not constitute canonical MP2. It has not
been selected as a replacement in the rerun TOML. EN-CSF/uniform recipes can
still carry this option because their amplitudes do not use orbital energies
(with MP2 fallback disabled).

The pair-denominator near-degeneracy clip remains 10⁻⁵ Ha. `mp2_thrsh` controls
amplitude pruning and is a separate setting.
