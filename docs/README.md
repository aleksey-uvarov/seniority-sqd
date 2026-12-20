# Documentation

Which file answers what. Read only what the task needs.

| Question | File |
|---|---|
| How is the code organised, which module does what, which options combine? | [20_CODE__ARCHITECTURE.md](20_CODE__ARCHITECTURE.md) |
| Is this a known defect or limitation? What is open? | [21_CODE__BUG_LEDGER.md](21_CODE__BUG_LEDGER.md) |
| Was this idea already tried, and why did it fail? | [31_RESULTS__NEGATIVE_RESULTS.md](31_RESULTS__NEGATIVE_RESULTS.md) |
| What investigations were made, what did each find, where is its data? | [investigations/README.md](investigations/README.md) |
| What is still open for the project, ranked? | [unsolved/README.md](unsolved/README.md) (parked plans: [unsolved/extensions_and_future_plans/](unsolved/extensions_and_future_plans/README.md)) |
| Why is a closed question closed, with its evidence? | [solved/README.md](solved/README.md) |
| A fact cited by code: the phase-convention bug, MP2 orbital energies, which Fe2S2 dump is which basis, per-state seeding | [reference/](reference/) |
| How to install and run | [../README.md](../README.md) |
| Rules for agents | [../AGENTS.md](../AGENTS.md) |

Numbers: the numbered files are checked against `main` at the date on their first lines; old pass counts of the test suite are not kept (run it).
Public results (figures, tables, CSVs) are in `../results/`. Raw run output, sampled determinants and caches are never in Git; an investigation entry says whether
its data is local only.

Rules for this folder:
- A page is **solved** only when nothing is pending. The reason and the evidence go in `solved/README.md`; anything left over goes to its own place (ledger, `unsolved/`).
- Handoffs, session journals and task prompts are not tracked (`.gitignore`: `docs/**/handoff_*.md`). Their useful content becomes one entry in `investigations/README.md`.
- An investigation gets a page only if it holds a result, a declared plan or an evidence table that code, tests or studies cite. Otherwise one entry in `investigations/README.md` is enough.
- Removed pages stay in Git history. Cite them as `git show 437cf4b8d:<path>` (2026-12-16 cleanup) or the tag `investigations-2026-09-30`.
- Style: plain words, short sentences, coined terms defined in quantum-chemistry language, verdicts with their cause, no invented open questions.
