# Documentation

Start with these current references:

| Document | Purpose |
| --- | --- |
| [Code architecture](20_CODE__ARCHITECTURE.md) | Run pipeline, entry points, module responsibilities and conventions |
| [Bug ledger](21_CODE__BUG_LEDGER.md) | Known defects, limitations and verified fixes |
| [Negative results](31_RESULTS__NEGATIVE_RESULTS.md) | Failed, inconclusive and abandoned approaches worth remembering |
| [Open questions](unsolved/README.md) | Unresolved research questions and pending decisions |
| [Solved investigations](solved/README.md) | Findings, evidence and implemented plans |
| [Current manuscript](newest_manuscrip.tex) | Current manuscript source; numerical corrections remain in the review notes |

Keep technical rationale, reproducibility instructions, scientific findings and
reference fixtures in Git. Age alone does not make a result disposable.

Superseded manuscript drafts, completed implementation journals, old task prompts
and session handoffs stay out of the current tracked tree. The 2026-12-15 cleanup
removed eight such documents from tracking while retaining their local copies;
their earlier versions also remain in Git history. Paths quoted in historical
reports may therefore refer to local-only documents. The style-only PT-angle
review was retired; its consolidated review and scientific reviews remain tracked.

Generated experiment CSV tables, plots and diagnostic readouts stay local. Tracked
notebooks retain their code, explanatory Markdown and saved outputs.
The cleanup's path/hash manifest and recovery copies are under the
ignored `output/repository_cleanup_2026-12-15/` directory. Hamiltonians and test
reference inputs remain tracked.
