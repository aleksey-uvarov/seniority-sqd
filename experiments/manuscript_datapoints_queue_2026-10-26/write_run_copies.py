"""Run copy for run_manuscript_datapoints_chain.sh (owner, 2026-10-26: manuscript datapoints).

N2 (10e,10o), studies/n2_10o_end_to_end.toml as it now declares it: 1e4 shots and replicates 2 and 3 for the headline (D_res > 1e-6,
psi_0 angles, exact PT), the spin-targeted uniform baseline and every state from round 1 (exact PT), R = 3 only, with the
subspace-state export on. Replicate 1's cells at 1e5-1e7 exist; the sweep resumes per configuration, so only the missing cells run.
A run copy is the study with the export on and, per experiment, the shots, rounds and concurrency of one chain step.

python experiments/manuscript_datapoints_queue_2026-10-26/write_run_copies.py
"""
import re
import sys
from datetime import datetime
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
N2_10O = "studies/n2_10o_end_to_end.toml"
HEADLINE = "spin_admission_support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates"
UNIFORM = "uniform_baseline_spin_targeted_final_solve"
EVERY_STATE = "spin_all_states_from_round1"


def run_copy(study, name, why, steps):
    """steps: {experiment suffix: dict(shots=[...], rounds=[...] or None, max_concurrent=n)}"""
    text = (REPO / study).read_text()
    text, n = re.subn(r"(?m)^\[study\]\n", "[study]\nexport_subspace_ground_states = true     # run copy\n", text)
    assert n == 1
    blocks = text.split("[[experiment]]")
    for suffix, step in steps.items():
        [i] = [i for i, b in enumerate(blocks) if f'suffix = "{suffix}"' in b]
        block, n = re.subn(r"(?m)^shots = \[[0-9, ]+\].*$", f"shots = [{', '.join(map(str, step['shots']))}]     # run copy", blocks[i])
        assert n == 1, suffix
        block, n = re.subn(r"(?m)^max_concurrent = [0-9]+.*$", f"max_concurrent = {step['max_concurrent']}     # run copy", block)
        assert n == 1, suffix
        if step.get("rounds"):
            block, n = re.subn(r"(?m)^rounds = \[[0-9, ]+\].*$", f"rounds = [{', '.join(map(str, step['rounds']))}]     # run copy", block)
            assert n == 1, suffix
        blocks[i] = block
    head = (f"# RUN COPY of {study}, written by {Path(__file__).name} at {datetime.now():%Y-%m-%d %H:%M}: {why}. Same experiments, names and\n"
            "# seeds; not a study of its own: the report reads studies/.\n")
    (HERE / name).write_text(head + "[[experiment]]".join(blocks))


E4, E5, E6, E7 = 10_000, 100_000, 1_000_000, 10_000_000
run_copy(N2_10O, "n2_10o_replicates_and_1e4.toml",
         "export on; 1e4-1e7 at R = 3 for the headline (exact PT), the spin-targeted uniform baseline and every state from round 1",
         {HEADLINE: dict(shots=[E4, E5, E6, E7], rounds=[3], max_concurrent=2),
          UNIFORM: dict(shots=[E4, E5, E6, E7], max_concurrent=2),
          EVERY_STATE: dict(shots=[E4, E5, E6, E7], rounds=[3], max_concurrent=3)})
print("run copy written to", HERE, file=sys.stderr)
