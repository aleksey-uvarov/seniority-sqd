import argparse
import subprocess
from tqdm import tqdm
from pathlib import Path
import time
import pandas as pd

def run_single_experiment(inputargs, shots, split_spins, reps):
    """Run a single experiment with given configuration."""
    # Use absolute path to workspace
    workspace_dir = Path("/workspace")

    # Convert relative molecule path to absolute
    molecule_path = Path(inputargs.fcidump).absolute()

    cmd = ["python", str(workspace_dir / "standard_sqd.py"),
           inputargs.fcidump,
           inputargs.ccsd_t1,
           inputargs.ccsd_t2,
           "--shots", str(shots),
           "--reps", str(reps)]

    if split_spins:
        cmd.append("--split_spins")

    start_time = time.time()

    # try:
        # Run from the workspace directory where main.py is located
    result = subprocess.run(
        cmd,
        capture_output=True,
        text=True,
        cwd=workspace_dir  # Set working directory
    )
    return {
            'E': float(result.stdout.splitlines()[-1]) if result.returncode == 0 else None,
            'SDs final': int(result.stdout.splitlines()[-2]),
            'SDs pre split': int(result.stdout.splitlines()[-3]) if split_spins else None,
            'status': 'success' if result.returncode == 0 else 'failed',
            'returncode': result.returncode,
            # 'calculated_ground_state_energy': float(result.stdout.splitlines()[-1]) if result.returncode == 0 else None,
            'execution_time': time.time() - start_time,
            # "num CSFs": int(result.stdout.split("Total # of CSF states:")[-1].splitlines()[0].strip()) if result.returncode == 0 else None,
            # 'stdout': result.stdout,
            # "full info SDs": result.stdout[(result.stdout.find("===== unique SDs ======") + len("===== unique SDs ======")): result.stdout.find("="*20)].strip(),
            # "Total SDs (pre-split-spins)":  result.stdout[(result.stdout.find("===== unique SDs ======") + len("===== unique SDs ======")): result.stdout.find("="*20)].strip().split("Total")[-1].strip() if result.returncode == 0 else None,
            # "unique single-spin SDs": "N/A" if not config.get('split_spins') else result.stdout[(result.stdout.find("unique single-spin SDs") + len("unique single-spin SDs")): result.stdout.find("Total", result.stdout.find("unique single-spin SDs"))].strip(),
            # "Total SDs (post-split-spins)":  "N/A" if not config.get('split_spins') else result.stdout[(result.stdout.find("Total", result.stdout.find("unique single-spin SDs")) + len("Total")): result.stdout.find("*"*20, result.stdout.find("unique single-spin SDs"))].strip(),
            'stderr': result.stderr

        }
    # except Exception as e:
        # rais
        # return {
        #     # 'config': config,
        #     'status': 'error',
        #     'error': str(e),
        #     'execution_time': time.time() - start_time
        # }




if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("fcidump", help="Path to the FCIDUMP file")
    parser.add_argument("ccsd_t1", help="Path to the CCSD T1 file")
    parser.add_argument("ccsd_t2", help="Path to the CCSD T2 file")
    parser.add_argument("output")
    args = parser.parse_args()

    param_ranges = {
        'shots': [1000, 10_000, 100_000, 1_000_000, 10_000_000],
        'split_spins': [True, False],
        'reps': [1, 2, 3]
    }

    dfs = []

    for shots in tqdm(param_ranges["shots"]):
        for reps in param_ranges["reps"]:
            for split_spins in param_ranges["split_spins"]:
                w = run_single_experiment(args,
                                          shots, split_spins, reps)
                # print(w)
                dfs.append(pd.DataFrame({"shots": shots, "reps": reps,
                        "split_spins": split_spins, "E": w["E"],
                           "SDs pre split": w["SDs pre split"],
                           "SDs final": w["SDs final"]}, index=[0]))

    # print(dfs)
    df_final = pd.concat(dfs, ignore_index=True)
    # print(df_final)
    df_final.to_csv(args.output, mode="a")