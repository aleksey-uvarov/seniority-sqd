"""Collect [TIMING] stage times, wall time and dimensions from main.py driver JSONL records (read-only)."""
import json
import os
import re
import sys
from pathlib import Path

import pandas as pd

ROOT = Path("/Users/rodrigo/Desktop/my_repos/seniority-sqd/experiments")
OUT = Path(sys.argv[1])
EXPERIMENTS = sys.argv[2:] or [
    "N2_sweep_end_to_end_2026-10-22", "N2_14o_sweep_end_to_end_2026-10-21",
    "N2_14o_sweep_end_to_end_psi0_export_reruns_2026-10-24", "Fe2S2_sweep_end_to_end_2026-10-21",
    "N2_14o_sweep_window0-13_growth", "Fe2S2_sweep_important_reruns", "N2_14o_sweep_sector_admission",
    "N2_14o_sweep_psi0_angles_spin_targeted", "N2_14o_sweep_psi0_referenced_angles", "Fe2S2_sweep_sector_admission",
    "N2_sweep_sector_admission", "N2_14o_sweep_window2-13_growth", "N2_14o_sweep_sector_growth",
]
TIMING = re.compile(r"^\[TIMING\] (?P<stage>.+?): (?P<s>[0-9.eE+-]+)s\s*$", re.M)
ROUND_E0 = re.compile(r"E0 = ")

rows = []
for exp in EXPERIMENTS:
    base = ROOT / exp
    if not base.is_dir():
        continue
    for path in base.rglob("param_sweep_results*.jsonl"):
        tag = re.search(r"_(\d{10})\.jsonl$", path.name)
        rel = path.relative_to(base).as_posix()
        parts = rel.split("/")
        with path.open() as fh:
            for line in fh:
                if not line.strip():
                    continue
                try:
                    rec = json.loads(line)
                except json.JSONDecodeError:
                    continue
                cfg = rec.get("config") or {}
                if rec.get("status") != "success":
                    continue
                stderr = rec.get("stderr") or ""
                t = {m["stage"]: float(m["s"]) for m in TIMING.finditer(stderr)}
                kind = "sample" if cfg.get("sample_only") else ("pp" if cfg.get("read_only") else "full")
                rot = rec.get("rotation_info") or {}
                row = dict(
                    exp=exp, arm=parts[0], rel=rel, run_tag=tag.group(1) if tag else None, kind=kind,
                    fcidump=Path(cfg.get("input_molecule") or "").name,
                    shots=cfg.get("shots"), seed=cfg.get("seed"),
                    rounds=cfg.get("adaptive_n_rounds"), scorer=cfg.get("adaptive_sampling_scorer"),
                    admit=cfg.get("sector_admission_scorer"), admit_thr=cfg.get("sector_admission_threshold"),
                    growth=cfg.get("gradual_sector_growth"), spin=cfg.get("enforce_spin_symmetry"),
                    enrich_rounds=cfg.get("enrich_between_rounds"), angle_ref=cfg.get("en_csf_angle_reference"),
                    split=cfg.get("split_spins"), rotate=cfg.get("rotate_orbitals"), nparal=cfg.get("nparal"),
                    adaptive=cfg.get("adaptive_sampling"), lo=cfg.get("lowest_mo_ucsf"), hi=cfg.get("highest_mo_ucsf"),
                    noamp=cfg.get("no_explicit_access_to_qsense_amplitudes"),
                    exec_time=rec.get("execution_time"),
                    dim_pre_enrich=rec.get("Total SDs (pre-enrichment)"),
                    dim_final=rec.get("Total SDs (pre-split-spins)"),
                    dim_split=rec.get("Total SDs (post-split-spins)"),
                    rot_n_macro=rot.get("n_macro"),
                    n_round_diag=len(ROUND_E0.findall(stderr)),
                    **{f"t:{k}": v for k, v in t.items()},
                )
                rows.append(row)

df = pd.DataFrame(rows)
for c in ("dim_pre_enrich", "dim_final", "dim_split"):
    df[c] = pd.to_numeric(df[c], errors="coerce")
df.to_csv(OUT, index=False)
print(len(df), "records")
print(df.groupby(["exp", "kind"]).size())
print([c for c in df.columns if c.startswith("t:")])
