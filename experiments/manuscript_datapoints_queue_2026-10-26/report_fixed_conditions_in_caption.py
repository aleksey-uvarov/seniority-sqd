"""A second version of a study's report without the box at the top of each figure: its lines (the conditions held fixed, the replicate
counts) go to the figure's .tex caption instead (owner, 2026-10-26). The study file is not changed: it is loaded and its
`fixed_conditions_in_caption` (sqdlab.config, off by default) is turned on in memory, so the provenance still names the study file.
The report goes next to the main one, `<output_dir>_fixed_conditions_in_caption`, and starts from a copy of the main report's cache
(reference energies, HCI, subspace states), so nothing is recomputed. Run it after the main report.

python experiments/manuscript_datapoints_queue_2026-10-26/report_fixed_conditions_in_caption.py studies/<study>.toml [--only figures_and_tables]

`--only figures_and_tables` (2026-11-24): the main report's csv files, raw tables, README, notes and manifest are copied in (not its cache:
nothing is computed), and only the figures and tables are drawn from them (sqdlab.report.redraw): the setting changes figures only, so the
csv files are the main report's. Without it, the whole report runs again.

`--families <family,...>` (2026-12-10, with --only figures_and_tables): only those figure families are drawn again, in place, from the csv
files already in the caption folder (sqdlab.report.redraw_families); nothing is copied or removed.
"""
import argparse
import shutil
import sys
from dataclasses import replace
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from sqdlab import report      # noqa: E402
from sqdlab.config import load_study      # noqa: E402

parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
parser.add_argument("study")
parser.add_argument("--only", choices=["figures_and_tables"])
parser.add_argument("--families", type=lambda text: tuple(text.split(",")), default=())
args = parser.parse_args()
if args.families and args.only != "figures_and_tables":
    parser.error("--families is for --only figures_and_tables")
study = load_study(args.study)
main = REPO / study.output_dir
output = main.with_name(main.name + "_fixed_conditions_in_caption")
if (main / "cache").is_dir() and args.only is None:        # figures_and_tables computes nothing: no cache to copy
    shutil.copytree(main / "cache", output / "cache", dirs_exist_ok=True)
if args.only == "figures_and_tables" and not args.families:
    for name in report.GENERATED:
        shutil.rmtree(output / name, ignore_errors=True)
    for name in ("csv", "raw"):
        shutil.copytree(main / name, output / name)        # their times kept: redraw compares them with the run records
    for path in main.iterdir():
        if path.is_file() and path.name != ".report.lock":
            shutil.copy2(path, output / path.name)
report.run(replace(study, fixed_conditions_in_caption=True), output_dir=output, compile_tex=True, only=args.only, families=args.families)
print(f"report without figure boxes: {output.relative_to(REPO)}", file=sys.stderr)
