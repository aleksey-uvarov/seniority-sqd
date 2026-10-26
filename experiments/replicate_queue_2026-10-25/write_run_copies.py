"""Run copies for run_replicate_queue_chain.sh (owner, 2026-10-25: groups A, C and E of the replicate proposal).

A: the N2 (10e,14o) headline (psi_0 angles, D_res > 1e-6, exact PT) rerun with the subspace-state export where its saved states have no
replicate: seeds 2 and 3 at 1e7 (3 stretches, R = 3 and 5) and seeds 1-3 at 1e8 for 2.50 A, in the rerun root (the record cells exist;
the reruns must reproduce them, and the report uses their states through [diagnostics] subspace_state_roots).
C + E: Fe2S2 (10e,10o) as studies/fe2s2_10o_end_to_end.toml now declares it (2026-10-25: replicates 1-3 of every spin-targeted arm, and
1e4 shots), with the export on; the sweep resumes, so only the missing cells run.
A run copy is the study with the export on and, where given, the shots, systems, concurrency and sweep root of one chain step.

python experiments/replicate_queue_2026-10-25/write_run_copies.py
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
RERUN_ROOT = "experiments/N2_14o_sweep_end_to_end_psi0_export_reruns_2026-10-24"


def run_copy(study, name, why, steps=None, sweep_root=None):
    """steps: {experiment suffix: dict(shots=[...], systems=[...] or None, max_concurrent=n)}"""
    text = (REPO / study).read_text()
    text, n = re.subn(r"(?m)^\[study\]\n", "[study]\nexport_subspace_ground_states = true     # run copy\n", text)
    assert n == 1
    if sweep_root:
        text, n = re.subn(r'(?m)^sweep_root = "[^"]+"', f'sweep_root = "{sweep_root}"', text)
        assert n == 1
    blocks = text.split("[[experiment]]")
    for suffix, step in (steps or {}).items():
        [i] = [i for i, b in enumerate(blocks) if f'suffix = "{suffix}"' in b]
        block, n = re.subn(r"(?m)^shots = \[[0-9, ]+\].*$", f"shots = [{', '.join(map(str, step['shots']))}]     # run copy", blocks[i])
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


E7, E8 = 10_000_000, 100_000_000
run_copy(N2, "n2_psi0_1e7_rerun.toml", f"export on; psi_0 D_res > 1e-6 arm, shots [1e7], 3 main.py, sweep root {RERUN_ROOT} (seeds 2 and 3 "
         "rerun for their states; must reproduce the record)", {PSI0: dict(shots=[E7], max_concurrent=3)}, sweep_root=RERUN_ROOT)
run_copy(N2, "n2_psi0_2_50_1e8_rerun.toml", f"export on; psi_0 D_res > 1e-6 arm, shots [1e8], 2.50 A, 2 main.py, sweep root {RERUN_ROOT} "
         "(seeds 1-3 rerun for their states; must reproduce the record)", {PSI0: dict(shots=[E8], systems=["2.50"], max_concurrent=2)},
         sweep_root=RERUN_ROOT)
run_copy(FE2S2, "fe2s2_replicates_and_1e4.toml", "export on; every spin-targeted arm as the study declares it (replicates 1-3, 1e4-1e7), 2 main.py")
print("run copies written to", HERE, file=sys.stderr)
