"""A second version of a study's report without the box at the top of each figure: its lines (the conditions held fixed, the replicate
counts) go to the figure's .tex caption instead (owner, 2026-10-26). The study file is not changed: it is loaded and its
`fixed_conditions_in_caption` (sqdlab.config, off by default) is turned on in memory, so the provenance still names the study file.
The report goes next to the main one, `<output_dir>_fixed_conditions_in_caption`, and starts from a copy of the main report's cache
(reference energies, HCI, subspace states), so nothing is recomputed. Run it after the main report.

python experiments/manuscript_datapoints_queue_2026-10-26/report_fixed_conditions_in_caption.py studies/<study>.toml
"""
import shutil
import sys
from dataclasses import replace
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from sqdlab import report      # noqa: E402
from sqdlab.config import load_study      # noqa: E402

study = load_study(sys.argv[1])
main = REPO / study.output_dir
output = main.with_name(main.name + "_fixed_conditions_in_caption")
if (main / "cache").is_dir():
    shutil.copytree(main / "cache", output / "cache", dirs_exist_ok=True)
report.run(replace(study, fixed_conditions_in_caption=True), output_dir=output, compile_tex=True)
print(f"report without figure boxes: {output.relative_to(REPO)}", file=sys.stderr)
