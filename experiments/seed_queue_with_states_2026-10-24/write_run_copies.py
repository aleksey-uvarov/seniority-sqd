"""Run copies for run_seed_queue_with_states_chain.sh (pending experiments entry 2, owner 2026-10-23/24).

A run copy is the study as it stands with the subspace-ground-state export on (study-level export_subspace_ground_states) and, in the
experiments it runs, the shots, systems and concurrency of one chain step; the rerun copy also moves the sweep root, so the rerun of
replicate 1 cannot resume (skip) the existing cells. Same experiments, names and seeds otherwise; the report reads studies/.

python experiments/seed_queue_with_states_2026-10-24/write_run_copies.py
"""
import re
import sys
from datetime import datetime
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
N2 = "studies/n2_14o_window0-13_end_to_end.toml"
FE2S2 = "studies/fe2s2_10o_end_to_end.toml"
PSI0 = "spin_admission_support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates"
FIXED = "spin_admission_support_residual_norm_1e-6_angleref_fixed_reference"
BASELINE = "uniform_baseline_spin_targeted_final_solve"
RERUN_ROOT = "experiments/N2_14o_sweep_end_to_end_psi0_export_reruns_2026-10-24"


def run_copy(study, name, why, steps, sweep_root=None):
    """steps: {experiment suffix: dict(shots=[...], systems=[...] or None, max_concurrent=n)}"""
    text = (REPO / study).read_text()
    text, n = re.subn(r"(?m)^\[study\]\n", "[study]\nexport_subspace_ground_states = true     # run copy\n", text)
    assert n == 1
    if sweep_root:
        text, n = re.subn(r'(?m)^sweep_root = "[^"]+"', f'sweep_root = "{sweep_root}"', text)
        assert n == 1
    blocks = text.split("[[experiment]]")
    for suffix, step in steps.items():
        [i] = [i for i, b in enumerate(blocks) if f'suffix = "{suffix}"' in b]
        block, n = re.subn(r"(?m)^shots = \[[0-9, ]+\]$", f"shots = [{', '.join(map(str, step['shots']))}]     # run copy", blocks[i])
        assert n == 1, suffix
        block, n = re.subn(r"(?m)^max_concurrent = [0-9]+.*$", f"max_concurrent = {step['max_concurrent']}     # run copy", block)
        assert n == 1, suffix
        if step.get("systems"):
            block, n = re.subn(r'(?m)^systems = \["1.10", "1.50", "2.50"\]$',
                               f"systems = [{', '.join(repr(s).replace(chr(39), chr(34)) for s in step['systems'])}]     # run copy", block)
            assert n == 1, suffix
        blocks[i] = block
    head = (f"# RUN COPY of {study}, written by {Path(__file__).name} at {datetime.now():%Y-%m-%d %H:%M}: {why}. Same experiments, names and\n"
            "# seeds; not a study of its own: the report reads studies/.\n")
    (HERE / name).write_text(head + "[[experiment]]".join(blocks))


E5, E6, E7, E8 = 100_000, 1_000_000, 10_000_000, 100_000_000
run_copy(FE2S2, "fe2s2_seeds_2_3.toml", "export on; both D_res > 1e-6 arms and the spin-targeted baseline, 2 main.py",
         {FIXED: dict(shots=[E5, E6, E7], max_concurrent=2), PSI0: dict(shots=[E5, E6, E7], max_concurrent=2),
          BASELINE: dict(shots=[E5, E6, E7], max_concurrent=2)})
run_copy(N2, "n2_psi0_seeds_2_3_1e5_1e6.toml", "export on; psi_0 D_res > 1e-6 arm, shots [1e5, 1e6], 4 main.py",
         {PSI0: dict(shots=[E5, E6], max_concurrent=4)})
run_copy(N2, "n2_psi0_seeds_2_3_1e8.toml", "export on; psi_0 D_res > 1e-6 arm, shots [1e8], 1.10 and 1.50 A, 2 main.py",
         {PSI0: dict(shots=[E8], systems=["1.10", "1.50"], max_concurrent=2)})
run_copy(N2, "n2_baseline_seeds_2_3_1e8.toml", "export on; spin-targeted uniform baseline, shots [1e8], 1 main.py",
         {BASELINE: dict(shots=[E8], max_concurrent=1)})
run_copy(N2, "n2_baseline_seeds_2_3_1e5_1e7.toml", "export on; spin-targeted uniform baseline, shots [1e5, 1e6, 1e7], 2 main.py",
         {BASELINE: dict(shots=[E5, E6, E7], max_concurrent=2)})
run_copy(N2, "n2_psi0_seed_1_1e7_rerun.toml", f"export on; psi_0 D_res > 1e-6 arm, shots [1e7], 2 main.py, sweep root {RERUN_ROOT} "
         "(replicate 1 rerun for its states; must reproduce the record in the study's own sweep root)",
         {PSI0: dict(shots=[E7], max_concurrent=2)}, sweep_root=RERUN_ROOT)
print("run copies written to", HERE, file=sys.stderr)
