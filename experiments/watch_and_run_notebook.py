#!/usr/bin/env python3
"""
Polls .monitor_status written by monitor_and_trigger_step3.sh.
When status == DONE_OK, re-runs the analysis cells in
partition_sampling_more_real_numerics.ipynb via nbconvert.
"""
import time, subprocess, sys
from pathlib import Path

STATUS_FILE = Path(
    "/workspace/experiments/claivoyance_and_its_approximations/"
    "adaptive_sampling_more_targeted_exps/.monitor_status"
)
NOTEBOOK = Path("/workspace/notebooks/partition_sampling_more_real_numerics.ipynb")
LOG = Path("/workspace/experiments/notebook_rerun.log")

print("Watching for monitor completion…")
while True:
    if STATUS_FILE.exists():
        status = STATUS_FILE.read_text().strip()
        print(f"Monitor status: {status}")
        if status == "DONE_OK":
            print("✅ Monitor finished OK. Triggering notebook re-run…")
            result = subprocess.run(
                [
                    sys.executable, "-m", "nbconvert",
                    "--to", "notebook",
                    "--inplace",
                    "--execute",
                    "--ExecutePreprocessor.timeout=3600",
                    str(NOTEBOOK),
                ],
                capture_output=True, text=True,
            )
            LOG.write_text(result.stdout + result.stderr)
            if result.returncode == 0:
                print("✅ Notebook executed successfully!")
            else:
                print("❌ Notebook execution failed – see notebook_rerun.log")
                print(result.stderr[-2000:])
            break
        elif "ERROR" in status:
            print("❌ Monitor reported errors – not running notebook.")
            break
        else:
            print(f"  Unknown status '{status}' – keep waiting…")
    else:
        pass   # still waiting
    time.sleep(120)   # poll every 2 minutes

print("watch_and_run_notebook.py done.")
