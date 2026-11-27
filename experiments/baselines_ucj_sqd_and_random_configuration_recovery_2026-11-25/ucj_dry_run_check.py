"""Dry run of the UCJ-SQD generator studies (TASK.md step 4): every planned sweep-driver call against the stored call of its system.

Each planned call must equal a stored call of its system token by token except the values of --shots, --seed and --output_dir (the
replicate is in the output path); its seed must be sqdlab's seed_for(salt, system, replicate), and for replicates 1-5 the stored
seed of that replicate. Nothing is run or written except this script's stdout.

    PYTHONPATH=. .venv/bin/python experiments/baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25/ucj_dry_run_check.py
"""
import json
import sys
from pathlib import Path

from sqdlab.config import load_study
from sqdlab.sweep import plan, seed_for

REPO = Path(__file__).resolve().parents[2]
STUDIES = {
    "n2": ("studies/n2_10o_ucj_sqd_baseline_more_seeds_and_fewer_shots.toml",
           "experiments/N2_sweep_important_reruns/n2_1.10+1.50+2.50_HF_ucj_tol1e-08_splitspins_pprot-none/sweep_manifest.jsonl"),
    "fe2s2": ("studies/fe2s2_10o_ucj_sqd_baseline_more_seeds_and_fewer_shots.toml",
              "experiments/Fe2S2_sweep_end_to_end_2026-10-21/fe2s2_10o_end_to_end_fe2s2_reopt_ucj_ccsdreference-input_allownonconvergedccsd"
              "_tol1e-08_pprot-none/sweep_manifest.jsonl"),
}
MASKED = ("--shots", "--seed", "--output_dir")


def masked(argv):
    out = list(argv)
    for flag in MASKED:
        out[out.index(flag) + 1] = "<masked>"
    return out


failures = 0
for salt, (study_path, manifest) in STUDIES.items():
    stored = {}
    for line in (REPO / manifest).read_text().splitlines():
        rec = json.loads(line)
        if rec.get("exit_code") == 0:
            stored[(rec["group"], rec["replicate"])] = rec
    study = load_study(REPO / study_path)
    for exp in study.experiments.values():
        calls = plan(study, exp)
        print(f"\n{exp.name}: {len(calls)} calls, sweep root {exp.path}")
        for call in calls:
            ref = next(r for (g, _), r in sorted(stored.items()) if g == call.group)
            same = masked(call.argv) == masked(ref["argv"])
            seed_ok = call.seed == seed_for(salt, call.group, call.replicate) and str(call.seed) == call.argv[call.argv.index("--seed") + 1]
            stored_seed = stored.get((call.group, call.replicate), {}).get("seed")
            seed_ok &= stored_seed is None or stored_seed == call.seed
            shots = call.argv[call.argv.index("--shots") + 1]
            print(f"  {call.group} replicate {call.replicate}: seed {call.seed} (stored {stored_seed}), shots {shots}: "
                  f"{'tokens equal the stored call but --shots/--seed/--output_dir' if same else 'TOKENS DIFFER'}; "
                  f"seed {'ok' if seed_ok else 'WRONG'}")
            if not same:
                print("    planned:", masked(call.argv))
                print("    stored: ", masked(ref["argv"]))
            failures += (not same) + (not seed_ok)
            out = Path(call.argv[call.argv.index("--output_dir") + 1])
            assert str(out).startswith(str(REPO / "experiments/baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25/")), out
print(f"\n{failures} failure(s)")
sys.exit(1 if failures else 0)
