# Studies made before 2026-12-21

The results directories of these studies were written before the sweep driver recorded a code fingerprint, and before its
resume key stopped mapping old rows onto current settings (ledger O-73). The current driver refuses to resume them. To rerun or
extend one, use commit `7dde400c6` (main on origin, 2026-12-21), the last pushed commit whose driver still has those mappings:

```bash
git worktree add ../seniority-sqd-at-7dde400c6 7dde400c6
```
