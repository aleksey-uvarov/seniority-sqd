"""
multi_system.py — Independent loaders for FCI, QSENSE, and UCJ.

Each loader returns  Dict[str, pd.DataFrame]  keyed by geometry label.
No orchestrator — compose them however you like in the notebook.

Notebook usage
--------------
>>> fci_dfs     = load_fci_systems(HAMILTONIAN_DIR, occs=(5, 5))
>>> qsense_dfs  = load_qsense_systems(QSENSE_DIRS)
>>> ucj_dfs     = load_ucj_systems(UCJ_DIRS)
>>>
>>> for label in fci_dfs:
...     superimpose_probability_distributions(
...         qsense_dfs[label], ucj_dfs[label], fci_dfs[label])
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
import pyci

from utils_comparing_prob_dist import (
    extract_molecule_info,
    format_fci_as_dataframe,
)


# ====================================================================
# Helpers
# ====================================================================

def _label_from_fcidump(path: Path) -> str:
    """Derive a geometry label from an FCIDUMP filename.

    e.g.  n2_1_10_sto3g_5o5e_FCIDUMP  →  "1.10"
    Falls back to the full stem if parsing fails.
    """
    _, stretch_str, _, _ = extract_molecule_info(str(path))
    return stretch_str if stretch_str != "unknown" else path.stem


# ====================================================================
# FCI loader
# ====================================================================

def load_fci_systems(
    hamiltonian_dir: Path,
    occs: Tuple[int, int] = (5, 5),
    fcidump_glob: str = "*FCIDUMP",
    n_eigvals: int = 1,
) -> Dict[str, pd.DataFrame]:
    """Solve FCI for every FCIDUMP in *hamiltonian_dir*.

    Returns  {label: fci_df}  sorted by label.
    Each DataFrame has columns [spin-up, spin-down, probability,
    both spins, cumulative_probability].
    """
    results: Dict[str, pd.DataFrame] = {}

    for path in sorted(Path(hamiltonian_dir).glob(fcidump_glob)):
        label = _label_from_fcidump(path)
        print(f"[FCI] {label}: {path.name}")

        ham = pyci.hamiltonian(path.absolute().as_posix())
        wfn = pyci.fullci_wfn(ham.nbasis, *occs)
        wfn.add_all_dets()

        op = pyci.sparse_op(ham, wfn)
        eigvals, eigvecs = op.solve(n=n_eigvals, tol=1e-10)
        print(f"       E_gs = {eigvals[-1]:.8f} Ha, {len(wfn)} dets")

        df = format_fci_as_dataframe(wfn, eigvecs, geometry_idx=0)
        df = df.sort_values("probability", ascending=False).reset_index(drop=True)
        df["cumulative_probability"] = df["probability"].cumsum()
        results[label] = df

    print(f"[FCI] Loaded {len(results)} system(s): {list(results.keys())}")
    return results


# ====================================================================
# QSENSE loader
# ====================================================================

def load_qsense_systems(
    qsense_dirs: Dict[str, Path],
) -> Dict[str, pd.DataFrame]:
    """Load QSENSE outputs for every geometry in *qsense_dirs*.

    Parameters
    ----------
    qsense_dirs
        {label: folder} where each folder contains
        state_*_sds.txt and state_*_pdf.txt files.

    Returns  {label: qsense_df}.
    """
    results: Dict[str, pd.DataFrame] = {}

    for label, folder in sorted(qsense_dirs.items()):
        folder = Path(folder)
        if not folder.is_dir():
            print(f"[QSENSE] {label}: directory not found, skipping — {folder}")
            continue

        state_files = sorted(
            f for f in folder.iterdir()
            if "state" in f.name and "sds" in f.name
        )
        n_states = len(state_files)
        print(f"[QSENSE] {label}: {n_states} states in {folder}")

        rows: List[dict] = []
        for sf in state_files:
            state_id = int(sf.stem.replace("state_", "").replace("_sds", ""))
            pdf_file = folder / f"state_{state_id}_pdf.txt"

            sds = pd.read_csv(sf, sep=r"\s+", header=None,
                              names=["spin-up", "spin-down"])
            probs = np.loadtxt(pdf_file)

            for idx, row in sds.iterrows():
                rows.append({
                    "spin-up":     row["spin-up"],
                    "spin-down":   row["spin-down"],
                    "probability": probs[idx] / n_states,
                    "state_id":    state_id,
                })

        df = pd.DataFrame(rows)
        df["both spins"] = df["spin-up"] + df["spin-down"]

        dupes = df.duplicated(subset=["spin-up", "spin-down"], keep=False).sum()
        if dupes:
            print(f"         Warning: {dupes} duplicate determinants")

        print(f"         {len(df)} dets, sum(P) = {df['probability'].sum():.6f}")
        results[label] = df

    print(f"[QSENSE] Loaded {len(results)} system(s): {list(results.keys())}")
    return results


# ====================================================================
# UCJ loader
# ====================================================================

def load_ucj_systems(
    ucj_dirs: Dict[str, Path],
) -> Dict[str, pd.DataFrame]:
    """Load UCJ outputs for every geometry in *ucj_dirs*.

    Parameters
    ----------
    ucj_dirs
        {label: folder} where each folder contains
        *_sds.txt and UCJ_pdf.txt files.

    Returns  {label: ucj_df}.
    """
    results: Dict[str, pd.DataFrame] = {}

    for label, folder in sorted(ucj_dirs.items()):
        folder = Path(folder)
        if not folder.is_dir():
            print(f"[UCJ] {label}: directory not found, skipping — {folder}")
            continue

        state_files = sorted(f for f in folder.iterdir() if "sds" in f.name)
        n_states = len(state_files)
        print(f"[UCJ] {label}: {n_states} state file(s) in {folder}")

        # match any _pdf.txt file, but warn if there are multiple or none
        pdf_files = list(folder.glob("*_pdf.txt"))
        if len(pdf_files) == 0:
            print(f"         Warning: no PDF file found in {folder}, skipping")
            continue
        elif len(pdf_files) > 1:
            print(f"         Warning: multiple PDF files found in {folder}, "
                  f"using {pdf_files[0].name} and ignoring the rest")
        pdf_file = pdf_files[0]
        probs = np.loadtxt(pdf_file)

        rows: List[dict] = []
        for sf in state_files:
            sds = pd.read_csv(sf, sep=r"\s+", header=None,
                              names=["spin-up", "spin-down"])
            for idx, row in sds.iterrows():
                rows.append({
                    "spin-up":     row["spin-up"],
                    "spin-down":   row["spin-down"],
                    "probability": probs[idx] / n_states,
                })

        df = pd.DataFrame(rows)
        df["both spins"] = df["spin-up"] + df["spin-down"]

        dupes = df.duplicated(subset=["spin-up", "spin-down"], keep=False).sum()
        if dupes:
            print(f"         Warning: {dupes} duplicate determinants")

        print(f"         {len(df)} dets, sum(P) = {df['probability'].sum():.6f}")
        results[label] = df

    print(f"[UCJ] Loaded {len(results)} system(s): {list(results.keys())}")
    return results