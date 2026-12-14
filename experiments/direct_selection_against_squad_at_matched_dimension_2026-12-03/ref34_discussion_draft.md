# Draft: discussion of Ref. 34 (Vaquero-Sabater et al., arXiv:2605.23697)

Source read: arXiv v1 PDF, Secs. 2-6 (abstract, Figs. 2-4, Conclusions). The paper has no comparison with perturbative
selected CI and no analysis of how the recovered determinants couple to the reference through H. The draft does not
attribute either to it.

Draft paragraph (replaces the sentence on [34] in the conclusions):

> Vaquero-Sabater et al. [34] studied QSCI with LUCJ states for N2 (10e, 26o) and found that noiseless sampling
> yields compact, biased configuration spaces. A model of bit-flip noise followed by configuration recovery
> enlarges the space and lowers the energy. Recovery alone, starting from uniformly random bit strings plus the
> Hartree–Fock determinant, reaches energies close to HCI after two iterations. At a fixed 2,000 collected
> determinants it nearly matches the hardware results. They conclude that the energy tracks the effective size of
> the generated space more than the ansatz. In that setting, part of the determinant discovery is done by a classical
> procedure. Our comparison asks the complementary question for SQuAD: whether the quantum samples add anything
> beyond the classical scores SQuAD already computes. SQuAD's admission (Eq. 9) and allocation (Eq. 12) scores need
> the residual component $\langle d|\hat H|\psi_{\mathrm{ref}}\rangle$ on every connected determinant. Ranking those
> determinants individually by their Epstein–Nesbet energy, as in CIPSI, costs only a sort. [AUTHOR: state the
> outcome of the matched-dimension comparison once it has been run on all replicates and on the (14o,10e) N2
> model; replicate 1 at 10 orbitals favours direct selection.] Like Ref. [34], this places the burden of proof on showing
> that the sampled states supply determinants that a classical selection from the same reference would miss.

Notes for the authors:
- The current sentence "SQD's exploration capacity is largely due to noise and configuration recovery" generalizes
  beyond what [34] tested (one molecule, LUCJ only, a model noise channel, no hardware runs of their own). Suggest
  "for LUCJ-based QSCI of N2".
- The current sentence "noise on its own clearly cannot deliver efficient exploration without an underlying state"
  conflicts with [34]'s Sec. 4.4: random strings plus HF plus recovery work there. [AUTHOR: either drop it or
  restrict it to noise without recovery.]
