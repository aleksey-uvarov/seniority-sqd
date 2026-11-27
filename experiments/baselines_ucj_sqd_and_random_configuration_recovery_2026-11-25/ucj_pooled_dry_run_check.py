"""Dry run of the pooled UCJ-SQD generator studies (NOTES.md section 7): every planned call against its unpooled call.

(a) Its unpooled call: the same study with `pool_alpha_and_beta_strings = true` removed (a temporary copy, never written into studies/);
    the two must be equal token by token except `--pool-alpha-and-beta-strings true` and their own --output_dir.
(b) The unpooled calls that produced the table's UCJ rows (stored replicates 1-5 at 1e4-1e7; this folder's 1e2/1e3 and replicates 6-7):
    the same seed, and the same tokens except --reps (they ran 1,2,3), --shots (they split the levels over two calls), --split-spins
    (the [2Fe-2S] ones ran false,true), the flag and --output_dir.
Nothing is run.

    PYTHONPATH=. .venv/bin/python experiments/baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25/ucj_pooled_dry_run_check.py
"""
import json
import sys
import tempfile
from pathlib import Path

from sqdlab.config import load_study
from sqdlab.sweep import plan, seed_for

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
STUDIES = {"n2": REPO / "studies/n2_10o_ucj_sqd_baseline_pooled_alpha_and_beta_strings.toml",
           "fe2s2": REPO / "studies/fe2s2_10o_ucj_sqd_baseline_pooled_alpha_and_beta_strings.toml"}
UNPOOLED_MANIFESTS = {
    "n2": [REPO / "experiments/N2_sweep_important_reruns/n2_1.10+1.50+2.50_HF_ucj_tol1e-08_splitspins_pprot-none/sweep_manifest.jsonl",
           *sorted((HERE / "ucj_sqd_sweep_root_n2").glob("*/sweep_manifest.jsonl"))],
    "fe2s2": [REPO / "experiments/Fe2S2_sweep_end_to_end_2026-10-21/fe2s2_10o_end_to_end_fe2s2_reopt_ucj_ccsdreference-input_"
                     "allownonconvergedccsd_tol1e-08_pprot-none/sweep_manifest.jsonl",
              *sorted((HERE / "ucj_sqd_sweep_root_fe2s2").glob("*/sweep_manifest.jsonl"))]}
FLAG = "--pool-alpha-and-beta-strings"


def without(argv, flags):
    """argv without the named flags and their values."""
    out, skip = [], False
    for token in argv:
        if skip:
            skip = False
            continue
        if token in flags:
            skip = True
            continue
        out.append(token)
    return out


failures = 0
for salt, path in STUDIES.items():
    study = load_study(path)
    text = path.read_text()
    assert text.count("pool_alpha_and_beta_strings = true\n") == 1
    with tempfile.TemporaryDirectory() as scratch:
        twin_path = Path(scratch) / path.name.replace("pooled", "unpooled_twin")
        twin_path.write_text(text.replace("pool_alpha_and_beta_strings = true\n", ""))
        twin = load_study(twin_path)
    (exp,), (twin_exp,) = study.experiments.values(), twin.experiments.values()
    pooled_calls, twin_calls = plan(study, exp), plan(twin, twin_exp)
    print(f"{exp.name}: {len(pooled_calls)} calls (the twin without the knob: {twin_exp.name})")
    recorded = {}
    for manifest in UNPOOLED_MANIFESTS[salt]:
        for line in manifest.read_text().splitlines():
            rec = json.loads(line)
            if rec.get("stage") == "ucj" and rec.get("exit_code") in (0, 1):
                recorded.setdefault((rec["group"], rec["replicate"]), []).append(rec["argv"])
    for call, twin_call in zip(pooled_calls, twin_calls):
        assert (call.group, call.replicate) == (twin_call.group, twin_call.replicate)
        a = without(call.argv, {FLAG, "--output_dir"})
        ok_twin = a == without(twin_call.argv, {"--output_dir"}) and call.argv[call.argv.index(FLAG) + 1] == "true"
        ok_seed = call.seed == twin_call.seed == seed_for(salt, call.group, call.replicate)
        partners = recorded.get((call.group, call.replicate), [])
        loose = {FLAG, "--output_dir", "--reps", "--shots", "--split-spins"}
        ok_recorded = bool(partners) and all(without(p, loose) == without(call.argv, loose) and
                                             p[p.index("--seed") + 1] == str(call.seed) for p in partners)
        shots = sorted(int(s) for p in partners for s in p[p.index("--shots") + 1].split(","))
        print(f"  {call.group} replicate {call.replicate}, seed {call.seed}: twin {'equal but the flag and paths' if ok_twin else 'DIFFERS'}; "
              f"{len(partners)} recorded unpooled call(s), shots {shots}: {'same seed and tokens' if ok_recorded else 'DIFFER'}")
        failures += (not ok_twin) + (not ok_seed) + (not ok_recorded)
print(f"\n{failures} failure(s)")
sys.exit(1 if failures else 0)
