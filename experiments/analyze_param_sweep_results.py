import re
import ast, os, json, sys
from typing import Optional, List, Tuple
import pandas as pd
import scienceplots  # noqa: F401 – registers styles
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy import stats
import numpy as np
import matplotlib.ticker as ticker
from itertools import combinations
import pyci
from pathlib import Path

# ── Publication-quality style setup ──────────────────────────────────────────
plt.style.use(["science", "no-latex"])
plt.rcParams.update({
    # Typography
    "font.family":          "serif",
    "font.size":            10,
    "axes.titlesize":       12,
    "axes.labelsize":       12,
    "xtick.labelsize":      10,
    "ytick.labelsize":      10,
    "legend.fontsize":      8.5,
    "figure.titlesize":     14,
    # Lines & markers
    "lines.linewidth":      1.2,
    "lines.markersize":     5,
    # Axes
    "axes.linewidth":       0.6,
    "axes.grid":            False,
    "axes.spines.top":      False,
    "axes.spines.right":    False,
    # Ticks
    "xtick.direction":      "in",
    "ytick.direction":      "in",
    "xtick.major.width":    0.6,
    "ytick.major.width":    0.6,
    "xtick.minor.visible":  True,
    "ytick.minor.visible":  True,
    "xtick.top":            False,
    "ytick.right":          False,
    "xtick.minor.top":      False,
    "ytick.minor.right":    False,
    # Save
    "savefig.dpi":          300,
    "savefig.bbox":         "tight",
    "savefig.pad_inches":   0.05,
    "figure.dpi":           150,
})

# ── Wong (2011) colorblind-safe palette ──────────────────────────────────────
CB_BLUE   = "#0072B2"
CB_ORANGE = "#E69F00"
CB_GREEN  = "#009E73"
CB_VERMIL = "#D55E00"
CB_PURPLE = "#CC79A7"
CB_SKY    = "#56B4E9"
CB_YELLOW = "#F0E442"

# Ordered list for automatic series colouring
_CB_CYCLE = [CB_BLUE, CB_ORANGE, CB_GREEN, CB_VERMIL, CB_PURPLE, CB_SKY]

# Linestyle encoding for boolean variables (e.g. AVO, split_spins)
AVO_LINESTYLES = {True: '-', False: '--', None: '-'}
SPLIT_SPINS_LINESTYLES = {True: '-', False: '--', None: '-'}

# Seniority-specific semantic assignments
SENIORITY_COLORS = {
    0: CB_BLUE, 2: CB_ORANGE, 4: CB_GREEN,
    6: CB_VERMIL, 8: CB_PURPLE, 10: CB_SKY,
}
SENIORITY_MARKERS = {
    0: "o", 2: "s", 4: "D",
    6: "^", 8: "v", 10: "P",
}

def find_result_csv_files(base_dir: Path):
    csv_files = []
    for item in base_dir.rglob("*.csv"):
        if "merged" not in item.name and "sampleonly" not in item.name:
            csv_files.append(item)
    return sorted(csv_files)

# ── Panel label helper ───────────────────────────────────────────────────────
def _panel_label(ax, label, x=-0.12, y=1.06):
    """Add a bold (a), (b), … label to a panel."""
    ax.text(x, y, f"({label})", transform=ax.transAxes,
            fontsize=13, fontweight="bold", va="top", ha="left")

"""
Analysis and visualization tools for parameter sweep results.

This module provides functions to read, process, and visualize experimental results from
parameter sweep experiments. It includes support for analyzing the effects of various 
parameters including:
- split_spins: Whether to split alpha/beta spins
- enrich_samples: Whether to complete CSFs in post-processing
- avo: AVO optimization parameter
- max_seniority: Maximum seniority level
- active space configuration

AVO Parameter Handling:
When segregate_by_avo=True is passed to plotting functions, the AVO parameter values are
differentiated using colors and markers rather than creating separate figures (which would
result in >8 subplots). This approach maintains readability while allowing comparison of
AVO effects.

Color schemes are automatically selected via get_color_palettes():
- Single boolean variable: Red for True, Blue for False
- Two boolean variables: Purple/Pink, Red, Green, Blue for the 4 combinations
- Markers: Circle ('o') for True, Square ('s') for False (single variable)
- Markers: Diamond ('D'), Circle ('o'), Triangle ('^'), Square ('s') for 4 combinations
"""


def read_jsonl_into_df(jsonl_file_path):
    """Reads a JSON Lines file into a pandas DataFrame."""
    try:
        with open(jsonl_file_path, 'r') as f:
            lines = f.readlines()
    except FileNotFoundError:
        print(f"Error: File '{jsonl_file_path}' not found", file=sys.stderr)
        return pd.DataFrame()
    
    data = []
    for line in lines:
        try:
            obj = json.loads(line)
            data.append(obj)
        except json.JSONDecodeError as e:
            print(f"Error parsing file '{jsonl_file_path}': at line {e}", file=sys.stderr)
            print(f"Failed line: {line[:200]}...", file=sys.stderr)
    
    if not data:
        print(f"Error: No valid JSON objects found in '{jsonl_file_path}'", file=sys.stderr)
        return pd.DataFrame()
    
    records = []
    for entry in data:
        record = {}
        # Flatten config dictionary
        for key, value in entry['config'].items():
            record[key] = value

        # Add other relevant fields
        record['status'] = entry['status']
        record['returncode'] = entry['returncode']
        record['calculated_ground_state_energy'] = entry.get('calculated_ground_state_energy', None)
        record['execution_time'] = entry.get('execution_time', None)
        record["num CSFs"] = entry.get("num CSFs", None)
        
        # Add new fields from grid search script
        record["full info SDs"] = entry.get("full info SDs", None)
        record["Total SDs (pre-split-spins)"] = entry.get("Total SDs (pre-split-spins)", None)
        record["unique single-spin SDs"] = entry.get("unique single-spin SDs", None)
        record["Total SDs (post-split-spins)"] = entry.get("Total SDs (post-split-spins)", None)
        
        # Parse stdout for additional info
        stdout = entry.get('stdout', '')
        stderr = entry.get('stderr', '')
        record['stdout'] = stdout
        record['stderr'] = stderr
        records.append(record)    

    df = pd.DataFrame(records)
    for col in ["Total SDs (pre-split-spins)", "Total SDs (post-split-spins)", "full info SDs", "unique single-spin SDs", "num CSFs"]:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors='coerce')

    return df


def load_and_solve_fci(fci_dunp_path, occs):
    """Load FCIDUMP and solve FCI problem using PyCI."""
    print(f"Loading FCIDUMP from: {fci_dunp_path}")
    
    # Use PyCI to solve FCI
    hamiltonian = pyci.hamiltonian(fci_dunp_path)
    wfn_fci = pyci.fullci_wfn(hamiltonian.nbasis, *occs)
    wfn_fci.add_all_dets()
    
    op = pyci.sparse_op(hamiltonian, wfn_fci)
    eigvals, eigvecs = op.solve(n=1, tol=1e-15)
    
    fci_energy = eigvals[0]
    
    print(f"FCI Energy: {fci_energy}")
    
    return fci_energy, eigvecs


def find_result_jsonl_files(base_dir: Path):
    """Find all JSONL result files recursively."""
    jsonl_files = []
    for item in base_dir.rglob("*.jsonl"):
        if "merged" not in item.name and "sampleonly" not in item.name:
            jsonl_files.append(item)
    return sorted(jsonl_files)


def read_standard_sqd_jsonl(jsonl_file_path):
    """
    Reads a standard SQD JSON Lines file into a pandas DataFrame.
    
    Standard SQD results have a different structure than our method:
    - 'config' contains: reps, shots, molecule_name, input_molecule, read_only, read_from, split_spins, enrich_samples
    - Top level contains: status, calculated_ground_state_energy, execution_time
    - Top level contains: total_sds_pre, unique_single_spin, total_sds_post, sen_0, sen_2, sen_4, sen_6
    
    Parameters
    ----------
    jsonl_file_path : str
        Path to the JSONL file
        
    Returns
    -------
    pd.DataFrame
        DataFrame with flattened structure
    """
    try:
        with open(jsonl_file_path, 'r') as f:
            lines = f.readlines()
    except FileNotFoundError:
        print(f"Error: File '{jsonl_file_path}' not found", file=sys.stderr)
        return pd.DataFrame()
    
    data = []
    for line in lines:
        try:
            obj = json.loads(line)
            data.append(obj)
        except json.JSONDecodeError as e:
            print(f"Error parsing JSON line: {e}", file=sys.stderr)
            print(f"Failed line: {line[:200]}...", file=sys.stderr)
    
    if not data:
        print(f"Error: No valid JSON objects found in '{jsonl_file_path}'", file=sys.stderr)
        return pd.DataFrame()
    
    records = []
    for entry in data:
        record = {}
        
        # Flatten config dictionary
        if 'config' in entry:
            for key, value in entry['config'].items():
                record[key] = value
        
        # Add top-level fields
        record['status'] = entry.get('status', None)
        record['E'] = entry.get('calculated_ground_state_energy', None)
        record['execution_time'] = entry.get('execution_time', None)
        
        # Handle SDs final - use post-split if available, otherwise pre-split
        # Check split_spins to determine which to use
        if record.get('split_spins', False):
            record['SDs final'] = entry.get('total_sds_post', None)
        else:
            record['SDs final'] = entry.get('total_sds_pre', None)
        
        records.append(record)
    
    df = pd.DataFrame(records)
    return df




def get_color_palettes(num_boolean_vars=1):
    """
    Get color palettes based on the number of boolean variables being plotted.

    Uses the Wong (2011) colorblind-safe palette exclusively.

    Returns
    -------
    tuple or dict
        If num_boolean_vars == 1: (color_true, color_false)
        If num_boolean_vars == 2: dict with keys for each combination
    """
    if num_boolean_vars == 1:
        return (CB_VERMIL, CB_BLUE)  # True=vermilion, False=blue
    else:
        return {
            'true_true':   CB_PURPLE,
            'true_false':  CB_VERMIL,
            'false_true':  CB_GREEN,
            'false_false': CB_BLUE,
        }


def create_color_mapping(categories, palette=None):
    """
    Create a color mapping from categories to colors.

    Parameters
    ----------
    categories : list
        Category values to map.
    palette : list, dict, or None
        - If list: use those colors in order.
        - If dict: direct mapping.
        - If None: use the default Wong CB cycle.

    Returns
    -------
    dict
    """
    if palette is None:
        palette = _CB_CYCLE
    if isinstance(palette, dict):
        return palette
    if callable(palette) and hasattr(palette, '__call__') and not isinstance(palette, list):
        # Legacy cmap-like callable – sample evenly
        try:
            colors = [palette(i / max(len(categories) - 1, 1)) for i in range(len(categories))]
            return dict(zip(categories, colors))
        except Exception:
            pass
    # List / tuple of hex colours
    if isinstance(palette, (list, tuple)):
        return {cat: palette[i % len(palette)] for i, cat in enumerate(categories)}
    # Fallback
    return {cat: _CB_CYCLE[i % len(_CB_CYCLE)] for i, cat in enumerate(categories)}


def get_color_and_marker_for_avo(avo_value, base_color=None,
                                 marker_true='o', marker_false='s',
                                 marker_alpha=0.85):
    """
    Get color and marker based on a boolean value (e.g. AVO).

    Returns
    -------
    tuple
        (color, marker, alpha)
    """
    if avo_value is None:
        return (base_color or CB_BLUE), 'o', marker_alpha
    elif avo_value:
        return (base_color or CB_ORANGE), marker_true, marker_alpha
    else:
        return (base_color or CB_BLUE), marker_false, marker_alpha


def get_marker_for_two_booleans(bool1, bool2):
    """
    Get marker style for a combination of two boolean variables.
    
    Maps the 2x2 combinations to distinct marker styles:
    - bool1=True, bool2=True: Diamond ('D')
    - bool1=True, bool2=False: Circle ('o')
    - bool1=False, bool2=True: Triangle ('^')
    - bool1=False, bool2=False: Square ('s')
    
    Parameters
    ----------
    bool1 : bool
        First boolean variable (e.g., avo)
    bool2 : bool
        Second boolean variable (e.g., split_spins)
    
    Returns
    -------
    str
        Marker style code
    """
    if bool1 and bool2:
        return 'D'  # Diamond
    elif bool1 and not bool2:
        return 'o'  # Circle
    elif not bool1 and bool2:
        return '^'  # Triangle
    else:  # not bool1 and not bool2
        return 's'  # Square



def calculate_y_limits(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, chemical_accuracy, log_scale_in_y, include_avo=False):
    """
    Calculate consistent y-axis limits across all data for plotting.
    
    Parameters
    ----------
    dfs_just_no_pairs_false_only_numerical_cols : pd.DataFrame
        DataFrame containing the numerical experimental results
    reference_energy : float
        Reference energy value (e.g., CASCI energy)
    chemical_accuracy : float
        Chemical accuracy threshold (typically 1 mH = 0.0016 Ha)
    log_scale_in_y : bool
        Whether the y-axis will use log scale
    include_avo : bool, optional
        Whether to include 'avo' in grouping variables (default: False)
    
    Returns
    -------
    list
        [y_min, y_max] limits for the y-axis
    """
    all_y_values = []
    
    if not log_scale_in_y:
        # For linear scale, just get all energy values
        all_y_values.extend(dfs_just_no_pairs_false_only_numerical_cols['calculated_ground_state_energy'].values)
        y_min, y_max = min(all_y_values), max(all_y_values) 
        y_margin = (y_max - y_min) * 0.1
        y_limits = [y_min - y_margin, y_max + y_margin]
    else:
        # For log scale, get all absolute energy errors
        all_y_values = abs(dfs_just_no_pairs_false_only_numerical_cols['calculated_ground_state_energy'] - reference_energy).values
        all_y_values = [v for v in all_y_values if v > 0]  # Filter out zeros for log scale
        
        if len(all_y_values) == 0:
            # Fallback if no valid values
            y_limits = [chemical_accuracy * 0.1, chemical_accuracy * 10]
        else:
            y_min, y_max = min(all_y_values), max(all_y_values)
            # Use multiplicative margin for log scale
            y_limits = [y_min * 0.5, y_max * 2.0]
    
    return y_limits


def _add_clairvoyant_mode_column(df):
    """Add a 'clairvoyant_mode' label column derived from clairvoyant + clairvoyant_cutoff.

    Labels:
        'oblivious'                     – clairvoyant == False
        'clairvoyant (cutoff=<X>)'      – clairvoyant == True, finite cutoff
        'clairvoyant'                   – clairvoyant == True, no cutoff recorded
    """
    import pandas as _pd

    def _label(row):
        if not row.get("clairvoyant", False):
            return "oblivious"
        cutoff = row.get("clairvoyant_cutoff", None)
        if cutoff is None or (isinstance(cutoff, float) and _pd.isna(cutoff)):
            return "clairvoyant"
        return f"clairvoyant (cutoff={float(cutoff):.0e})"

    out = df.copy()
    out["clairvoyant_mode"] = out.apply(_label, axis=1)
    return out


def plot_energy_vs_shots_and_seniority(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, chemical_accuracy, 
                                       log_scale_in_x=True, log_scale_in_y=False, segregate_by_enrich_samples=True, 
                                       segregate_by_seniority=True,
                                       segregate_by_avo=False, marker_alpha=1.0,
                                       segregate_by_clairvoyant=False,
                                       save_dir=None, molecule_label=""):
    """
    Plot ground state energy vs shots, optionally segregated by max_seniority.
    
    Creates subplots for each max_seniority value (if segregate_by_seniority=True), 
    optionally also segregating by enrich_samples.
    When segregate_by_avo is True, uses different colors/markers for AVO values instead of 
    creating separate figures (to avoid >8 subplots).
    
    Parameters
    ----------
    dfs_just_no_pairs_false_only_numerical_cols : pd.DataFrame
        DataFrame containing numerical experimental results
    reference_energy : float
        Reference energy value (e.g., CASCI energy)
    chemical_accuracy : float
        Chemical accuracy threshold (typically 1 mH = 0.0016 Ha)
    log_scale_in_x : bool, optional
        Use logarithmic scale for x-axis (default: True)
    log_scale_in_y : bool, optional
        Use logarithmic scale for y-axis (default: False)
    segregate_by_enrich_samples : bool, optional
        Create separate columns for enrich_samples values (default: True)
    segregate_by_seniority : bool, optional
        Create separate subplots for each max_seniority value (default: True)
    segregate_by_avo : bool, optional
        Use different colors/markers for each avo value (default: False)
    """
    
    # ── Clairvoyant mode: one figure, 2 subplots (one per split_spins) ─────────────────────
    if segregate_by_clairvoyant:
        df_clv = _add_clairvoyant_mode_column(dfs_just_no_pairs_false_only_numerical_cols)
        all_combos = sorted(set(
            (int(r[0]), int(r[1]), r[2])
            for r in df_clv[["lowest_mo_csf", "highest_mo_csf", "clairvoyant_mode"]].values
        ))
        color_map_clairvoyant = {combo: _CB_CYCLE[i % len(_CB_CYCLE)] for i, combo in enumerate(all_combos)}

        split_spin_values = sorted(df_clv["split_spins"].unique())
        enrich_values     = sorted(df_clv["enrich_samples"].unique())
        ncols = len(split_spin_values)
        nrows = len(enrich_values)
        fig, axes = plt.subplots(
            nrows, ncols,
            figsize=(3.5 * ncols, 3.0 * nrows),
            sharey=True, squeeze=False,
        )
        all_active_spaces_clv = list(df_clv.groupby(["lowest_mo_csf", "highest_mo_csf"]).groups.keys())
        _panel_idx = 0
        for row_idx, enrich in enumerate(enrich_values):
            for col_idx, ssv in enumerate(split_spin_values):
                ax = axes[row_idx, col_idx]
                _panel_label(ax, chr(ord('a') + _panel_idx)); _panel_idx += 1
                df_sub = df_clv[(df_clv["split_spins"] == ssv) & (df_clv["enrich_samples"] == enrich)]
                _plot_shots_subplot(
                    ax, df_sub, all_active_spaces_clv,
                    segregate_by_avo=False,
                    color_map_avo_true=None, color_map_avo_false=None, color_map_avo_default=None,
                    log_scale_in_y=log_scale_in_y, reference_energy=reference_energy,
                    chemical_accuracy=chemical_accuracy, log_scale_in_x=log_scale_in_x,
                    dfs_just_no_pairs_false_only_numerical_cols=df_clv,
                    marker_alpha=marker_alpha,
                    segregate_by_clairvoyant=True, color_map_clairvoyant=color_map_clairvoyant,
                )
        # Shared legend taken from the last subplot
        last_ax = axes.flat[-1] if hasattr(axes, 'flat') else axes if isinstance(axes, plt.Axes) else axes[-1]
        handles, labels = last_ax.get_legend_handles_labels()
        fig.legend(
            handles, labels,
            loc="center left", bbox_to_anchor=(1.0, 0.5),
            framealpha=0.9, fontsize=8, ncol=1,
        )
        plt.tight_layout(rect=[0, 0, 1, 0.97])
        if save_dir:
            fig.savefig(Path(save_dir) / f"plot_energy_vs_shots_and_seniority_{molecule_label}_clairvoyant.pdf", bbox_inches='tight')
        plt.show()
        return
    # ─────────────────────────────────────────────────────────────────────────────────────────

    # First, collect all unique active spaces for consistent color mapping
    all_active_spaces = list(dfs_just_no_pairs_false_only_numerical_cols.groupby(
        ["lowest_mo_csf", "highest_mo_csf"]).groups.keys())
    
    # Each AS gets a distinct colour from _CB_CYCLE;
    # AVO is encoded via linestyle (solid/dashed) + marker (o/s)
    color_map_as = create_color_mapping(all_active_spaces, _CB_CYCLE)
    if segregate_by_avo and "avo" in dfs_just_no_pairs_false_only_numerical_cols.columns:
        color_map_avo_true = color_map_as
        color_map_avo_false = color_map_as
        color_map_avo_default = None
    else:
        color_map_avo_default = color_map_as
        color_map_avo_true = None
        color_map_avo_false = None
    
    # Create one figure per split_spins value
    for split_spins_value, df_split in dfs_just_no_pairs_false_only_numerical_cols.groupby("split_spins"):
        # Determine subplot layout based on segregation settings
        if segregate_by_seniority and 'max_seniority' in df_split.columns:
            # Original behavior: segregate by seniority
            if segregate_by_enrich_samples:
                fig, axes = plt.subplots(4, 2, figsize=(7.0, 12.0), sharey=True)
            else:
                fig, axes = plt.subplots(2, 2, figsize=(7.0, 6.4))
            group_keys = ["max_seniority", "enrich_samples"] if segregate_by_enrich_samples else ["max_seniority"]
            flag_1 = 0 
            flag_2 = 0
            _panel_idx = 0
            
            for df_name, df in df_split.groupby(group_keys):
                max_seniority = df_name[0] if segregate_by_enrich_samples else df_name[0]
                enrich_samples = df_name[1] if segregate_by_enrich_samples else None
            
                ax = axes[max_seniority // 2, int(enrich_samples)] if segregate_by_enrich_samples else axes[flag_2, flag_1]
                flag_1 = (flag_1 + 1) % 2
                flag_2 = (flag_2 + 1) % 2 if flag_1 == 0 else flag_2
                _panel_label(ax, chr(ord('a') + _panel_idx)); _panel_idx += 1
                if segregate_by_enrich_samples:
                    ax.set_title(f'Max sen.: {max_seniority}, CSF PP: {enrich_samples}', fontsize=10)
                else:
                    ax.set_title(f'Max seniority: {max_seniority}', fontsize=10)

                _plot_shots_subplot(ax, df, all_active_spaces, segregate_by_avo, 
                                  color_map_avo_true, color_map_avo_false, color_map_avo_default,
                                  log_scale_in_y, reference_energy, chemical_accuracy, log_scale_in_x,
                                  dfs_just_no_pairs_false_only_numerical_cols)
        else:
            # New behavior: don't segregate by seniority (like plot_energy_vs_shots)
            fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.2)) if segregate_by_enrich_samples else plt.subplots(1, 1, figsize=(3.5, 3.0))
            
            if segregate_by_enrich_samples:
                for idx, enrich_value in enumerate([True, False]):
                    ax = axes[idx]
                    _panel_label(ax, chr(ord('a') + idx))
                    ax.set_title(f'CSF PP: {enrich_value}', fontsize=10)
                    df = df_split[df_split["enrich_samples"] == enrich_value]
                    
                    _plot_shots_subplot(ax, df, all_active_spaces, segregate_by_avo, 
                                      color_map_avo_true, color_map_avo_false, color_map_avo_default,
                                      log_scale_in_y, reference_energy, chemical_accuracy, log_scale_in_x,
                                      dfs_just_no_pairs_false_only_numerical_cols, marker_alpha=marker_alpha)
            else:
                ax = axes if isinstance(axes, plt.Axes) else axes[0]
                _panel_label(ax, 'a')
                
                _plot_shots_subplot(ax, df_split, all_active_spaces, segregate_by_avo, 
                                  color_map_avo_true, color_map_avo_false, color_map_avo_default,
                                  log_scale_in_y, reference_energy, chemical_accuracy, log_scale_in_x,
                                  dfs_just_no_pairs_false_only_numerical_cols, marker_alpha=marker_alpha)

        # Place legend outside the plot area
        first_ax = axes.flat[0] if hasattr(axes, 'flat') else axes if isinstance(axes, plt.Axes) else axes[0]
        handles, labels = first_ax.get_legend_handles_labels()
        # Remove any per-subplot legends
        for _ax in (axes.flat if hasattr(axes, 'flat') else [axes] if isinstance(axes, plt.Axes) else axes):
            leg = _ax.get_legend()
            if leg is not None:
                leg.remove()
        fig.legend(handles, labels, loc='lower center',
                   bbox_to_anchor=(0.5, -0.02),
                   ncol=min(len(labels), 4), fontsize=8, frameon=False,
                   handlelength=2.0, columnspacing=1.5)
        plt.tight_layout(rect=[0, 0.08, 1, 1])
        if save_dir:
            fig.savefig(Path(save_dir) / f"plot_energy_vs_shots_and_seniority_{molecule_label}_ss_{split_spins_value}.pdf", bbox_inches='tight')
        plt.show()


def _plot_shots_subplot(ax, df, all_active_spaces, segregate_by_avo,
                       color_map_avo_true, color_map_avo_false, color_map_avo_default,
                       log_scale_in_y, reference_energy, chemical_accuracy, log_scale_in_x,
                       dfs_just_no_pairs_false_only_numerical_cols, marker_alpha=0.85,
                       segregate_by_clairvoyant=False, color_map_clairvoyant=None):
    """Helper function to plot a single subplot for energy vs shots."""

    # ── Clairvoyant mode: group by (active_space, mode) only ──
    if segregate_by_clairvoyant and "clairvoyant_mode" in df.columns and color_map_clairvoyant is not None:
        sorted_groups = sorted(
            df.groupby(["lowest_mo_csf", "highest_mo_csf", "clairvoyant_mode"]),
            key=lambda x: (x[0][2], x[0][0], x[0][1]),
        )
        for (lo, hi, cmode), df_mode in sorted_groups:
            color = color_map_clairvoyant.get((lo, hi, cmode), "gray")
            agg = (
                df_mode.groupby("shots")["calculated_ground_state_energy"]
                .agg(mean="mean", std="std")
                .sort_index()
            )
            y_data = (
                agg["mean"] if not log_scale_in_y
                else (agg["mean"] - reference_energy).abs()
            )
            label = f"{cmode} [{lo},{hi}]"
            ax.errorbar(
                agg.index, y_data, yerr=agg["std"],
                linestyle="-", marker="o",
                markersize=5, capsize=3, alpha=marker_alpha, linewidth=1.2,
                label=label, color=color,
            )
        if log_scale_in_x:
            ax.set_xscale("log")
        if log_scale_in_y:
            ax.set_yscale("log")
        if not log_scale_in_y:
            ax.axhline(y=reference_energy, color="k", linestyle="--", linewidth=0.9,
                       zorder=1)
        else:
            ax.axhline(y=chemical_accuracy, color="grey", linestyle="--", linewidth=0.6,
                       zorder=1)
        y_limits = calculate_y_limits(
            dfs_just_no_pairs_false_only_numerical_cols,
            reference_energy, chemical_accuracy, log_scale_in_y,
        )
        ax.set_ylim(y_limits)
        ax.set_xlabel("Shots")
        ax.set_ylabel(
            "Energy (Ha)" if not log_scale_in_y
            else "Absolute energy error (Ha)",
        )
        return
    # ─────────────────────────────────────────────────────────────────────────────────────────

    # Determine grouping based on whether we're segregating by avo
    if segregate_by_avo and "avo" in df.columns:
        group_keys_inner = ["lowest_mo_csf", "highest_mo_csf", "avo"]
    else:
        group_keys_inner = ["lowest_mo_csf", "highest_mo_csf"]

    # Sort groups so AVO=True appears first in legend
    grouped = df.groupby(group_keys_inner)
    if segregate_by_avo and "avo" in df.columns:
        sorted_groups = sorted(grouped, key=lambda x: (not x[0][2], x[0][0], x[0][1]))
    else:
        sorted_groups = sorted(grouped, key=lambda x: (x[0][0], x[0][1]))

    # Plot each active space (and avo if segregating) with different colors
    for group_values, df_active in sorted_groups:
        if segregate_by_avo and "avo" in df.columns:
            active_space = (group_values[0], group_values[1])
            avo_value = group_values[2]
        else:
            active_space = group_values
            avo_value = None
        
        aggregated_df = df_active.groupby("shots").agg({
            "calculated_ground_state_energy": ["mean", "std"],
            "Total SDs (post-split-spins)": "mean",
            "Total SDs (pre-split-spins)": "mean",
        })
        
        # Build label and get color/marker/linestyle
        if segregate_by_avo and avo_value is not None:
            if avo_value:
                base_color = color_map_avo_true[active_space]
            else:
                base_color = color_map_avo_false[active_space]
            label = f'AS [{active_space[0]},{active_space[1]}], AVO={avo_value}'
            color, marker, alpha = get_color_and_marker_for_avo(avo_value, base_color, marker_alpha=marker_alpha)
            ls = AVO_LINESTYLES[avo_value]
        else:
            base_color = color_map_avo_default[active_space]
            label = f'AS [{active_space[0]},{active_space[1]}]'
            color, marker, alpha = base_color, 'o', marker_alpha
            ls = '-'
        
        y_vals = (aggregated_df['calculated_ground_state_energy']['mean'] if not log_scale_in_y
                  else abs(aggregated_df['calculated_ground_state_energy']['mean'] - reference_energy))
        ax.errorbar(aggregated_df.index, y_vals,
                yerr=aggregated_df['calculated_ground_state_energy']['std'], 
                linestyle=ls, marker=marker, markersize=5, capsize=3, 
                alpha=alpha, linewidth=1.2,
                label=label, color=color)
    
    if log_scale_in_x:
        ax.set_xscale('log')
    if log_scale_in_y:
        ax.set_yscale('log')

    # Reference lines (style-guide compliant)
    if not log_scale_in_y:
        ax.axhline(y=reference_energy, color='k', linestyle='--', linewidth=0.9, zorder=1)
    else:
        ax.axhline(y=chemical_accuracy, color='grey', linestyle='--', linewidth=0.6, zorder=1)
    
    # Set consistent y-limits across all plots
    y_limits = calculate_y_limits(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, chemical_accuracy, log_scale_in_y, include_avo=segregate_by_avo)
    ax.set_ylim(y_limits)
    
    ax.set_xlabel('Shots')
    ax.set_ylabel('Energy (Ha)' if not log_scale_in_y else 'Absolute energy error (Ha)')


def _plot_sds_subplot_clairvoyant(ax, df, split_spins_value, color_map_clairvoyant,
                                  log_scale_in_y, reference_energy, chemical_accuracy,
                                  log_scale_in_x, dfs_ref, marker_alpha=0.7):
    """Helper: energy-error vs SDs subplot when segregate_by_clairvoyant=True.

    Receives a df already filtered to a single (split_spins, enrich_samples) slice.
    Colours lines by (active_space, clairvoyant_mode).
    """
    sd_col = "Total SDs (post-split-spins)" if split_spins_value else "Total SDs (pre-split-spins)"

    sorted_groups = sorted(
        df.groupby(["lowest_mo_csf", "highest_mo_csf", "clairvoyant_mode"]),
        key=lambda x: (x[0][2], x[0][0], x[0][1]),
    )
    for (lo, hi, cmode), df_mode in sorted_groups:
        color = color_map_clairvoyant.get((lo, hi, cmode), "gray")
        df_e = df_mode.dropna(subset=[sd_col])
        if df_e.empty:
            continue
        agg = (
            df_e.groupby(sd_col)["calculated_ground_state_energy"]
            .agg(mean="mean", std="std")
            .sort_index()
        )
        y_data = (
            agg["mean"] if not log_scale_in_y
            else (agg["mean"] - reference_energy).abs()
        )
        label = f"{cmode} [{lo},{hi}]"
        ax.errorbar(
            agg.index, y_data, yerr=agg["std"],
            linestyle="-", marker="o",
            markersize=5, capsize=3, alpha=marker_alpha, linewidth=1.2,
            label=label, color=color,
        )
    if log_scale_in_x:
        ax.set_xscale("log")
    if log_scale_in_y:
        ax.set_yscale("log")
    if not log_scale_in_y:
        ax.axhline(y=reference_energy, color="k", linestyle="--", linewidth=0.9,
                   zorder=1)
    else:
        ax.axhline(y=chemical_accuracy, color="grey", linestyle="--", linewidth=0.6,
                   zorder=1)
    y_limits = calculate_y_limits(dfs_ref, reference_energy, chemical_accuracy, log_scale_in_y)
    ax.set_ylim(y_limits)
    ax.set_xlabel("Final problem dimension")
    ax.set_ylabel(
        "Energy (Ha)" if not log_scale_in_y
        else "Absolute energy error (Ha)",
    )


def plot_energy_vs_num_sds(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, chemical_accuracy, 
                           log_scale_in_x=True, log_scale_in_y=False, group_by_shots=False, 
                           segregate_by_avo=False, segregate_by_csf_pp=False, segregate_by_active_space=False,
                           segregate_by_max_seniority=False, marker_alpha=0.7, marker_size=10,
                           segregate_by_clairvoyant=False,
                           total_dimension=None,
                           save_dir=None, molecule_label=""):
    """
    Plot ground state energy vs number of unique sampled SDs.
    
    Creates subplots for each split_spins value with columns for enrich_samples values.
    When segregate_by_avo or segregate_by_csf_pp is True, uses different colors/markers
    for those values instead of creating separate figures.
    
    Parameters
    ----------
    dfs_just_no_pairs_false_only_numerical_cols : pd.DataFrame
        DataFrame containing numerical experimental results
    reference_energy : float
        Reference energy value (e.g., CASCI energy)
    chemical_accuracy : float
        Chemical accuracy threshold (typically 1 mH = 0.0016 Ha)
    log_scale_in_x : bool, optional
        Use logarithmic scale for x-axis (default: True)
    log_scale_in_y : bool, optional
        Use logarithmic scale for y-axis (default: False)
    group_by_shots : bool, optional
        Group by shots before aggregating SDs (default: False)
    segregate_by_avo : bool, optional
        Use different colors/markers for each avo value (default: False)
    segregate_by_csf_pp : bool, optional
        Use different colors/markers for each CSF post-processing (enrich_samples) value (default: False)
    segregate_by_active_space : bool, optional
        Create separate plots for each active space (default: False)
    segregate_by_max_seniority : bool, optional
        Use different colors/markers for each max_seniority value (default: False)
    marker_alpha : float, optional
        Transparency of markers (0.0 to 1.0, default: 0.7)
    marker_size : float, optional
        Size of markers (default: 10)
    """
    
    # ── Clairvoyant mode: one figure, 2 subplots (one per split_spins) ─────────────────────
    if segregate_by_clairvoyant:
        df_clv = _add_clairvoyant_mode_column(dfs_just_no_pairs_false_only_numerical_cols)
        all_combos = sorted(set(
            (int(r[0]), int(r[1]), r[2])
            for r in df_clv[["lowest_mo_csf", "highest_mo_csf", "clairvoyant_mode"]].values
        ))
        color_map_clairvoyant = {combo: _CB_CYCLE[i % len(_CB_CYCLE)] for i, combo in enumerate(all_combos)}

        split_spin_values = sorted(df_clv["split_spins"].unique())
        enrich_values     = sorted(df_clv["enrich_samples"].unique())
        ncols = len(split_spin_values)
        nrows = len(enrich_values)
        fig, axes = plt.subplots(
            nrows, ncols,
            figsize=(3.5 * ncols, 3.0 * nrows),
            sharey=True, squeeze=False,
        )
        _panel_idx = 0
        for row_idx, enrich in enumerate(enrich_values):
            for col_idx, ssv in enumerate(split_spin_values):
                ax = axes[row_idx, col_idx]
                _panel_label(ax, chr(ord('a') + _panel_idx)); _panel_idx += 1
                df_sub = df_clv[(df_clv["split_spins"] == ssv) & (df_clv["enrich_samples"] == enrich)]
                _plot_sds_subplot_clairvoyant(
                    ax, df_sub, ssv, color_map_clairvoyant,
                    log_scale_in_y=log_scale_in_y, reference_energy=reference_energy,
                    chemical_accuracy=chemical_accuracy, log_scale_in_x=log_scale_in_x,
                    dfs_ref=df_clv, marker_alpha=marker_alpha,
                )
        # Shared legend taken from the last subplot
        last_ax = axes.flat[-1] if hasattr(axes, 'flat') else axes if isinstance(axes, plt.Axes) else axes[-1]
        handles, labels = last_ax.get_legend_handles_labels()
        fig.legend(
            handles, labels,
            loc="center left", bbox_to_anchor=(1.0, 0.5),
            framealpha=0.9, fontsize=8, ncol=1,
        )
        plt.tight_layout(rect=[0, 0, 1, 0.97])
        if save_dir:
            fig.savefig(Path(save_dir) / f"plot_energy_vs_num_sds_{molecule_label}_clairvoyant.pdf", bbox_inches='tight')
        plt.show()
        return
    # ─────────────────────────────────────────────────────────────────────────────────────────

    # Warning if too many segregate_by parameters are active
    num_segregate_params = sum([segregate_by_avo, segregate_by_csf_pp, segregate_by_active_space, segregate_by_max_seniority])
    if num_segregate_params > 2:
        import warnings
        warnings.warn(
            f"Too many segregate_by parameters are active ({num_segregate_params}). "
            "This may result in overcrowded plots with many overlapping lines. "
            "Consider using at most 2 segregate_by parameters for clarity.",
            UserWarning
        )
    
    # First, collect all unique active spaces for consistent color mapping
    all_active_spaces = list(dfs_just_no_pairs_false_only_numerical_cols.groupby(
        ["lowest_mo_csf", "highest_mo_csf"]).groups.keys())
    
    # Collect all unique max_seniority values for color mapping
    all_max_seniority_values = []
    if segregate_by_max_seniority and "max_seniority" in dfs_just_no_pairs_false_only_numerical_cols.columns:
        all_max_seniority_values = sorted(dfs_just_no_pairs_false_only_numerical_cols["max_seniority"].dropna().unique())
    
    # Determine number of boolean variables for color palette selection
    num_boolean_vars = (1 if segregate_by_avo and "avo" in dfs_just_no_pairs_false_only_numerical_cols.columns else 0) + \
                       (1 if segregate_by_csf_pp and "enrich_samples" in dfs_just_no_pairs_false_only_numerical_cols.columns else 0)
    
    # Add max_seniority as a categorical variable (not boolean)
    has_max_seniority = segregate_by_max_seniority and "max_seniority" in dfs_just_no_pairs_false_only_numerical_cols.columns and len(all_max_seniority_values) > 0
    
    # Create color maps — each AS gets a distinct colour from _CB_CYCLE;
    # boolean variables (AVO, CSF PP) are encoded via linestyle + marker.
    color_map_as = create_color_mapping(all_active_spaces, _CB_CYCLE)
    if num_boolean_vars == 2:
        color_map_avo_true_csf_true = color_map_as
        color_map_avo_true_csf_false = color_map_as
        color_map_avo_false_csf_true = color_map_as
        color_map_avo_false_csf_false = color_map_as
        color_map_avo_default = None
        color_map_avo_true = None
        color_map_avo_false = None
    elif num_boolean_vars == 1:
        color_map_avo_true = color_map_as
        color_map_avo_false = color_map_as
        color_map_avo_default = None
        color_map_avo_true_csf_true = None
        color_map_avo_true_csf_false = None
        color_map_avo_false_csf_true = None
        color_map_avo_false_csf_false = None
    else:
        color_map_avo_default = color_map_as
        color_map_avo_true = None
        color_map_avo_false = None
        color_map_avo_true_csf_true = None
        color_map_avo_true_csf_false = None
        color_map_avo_false_csf_true = None
        color_map_avo_false_csf_false = None

    # Create color map for max_seniority using semantic Wong assignments
    if has_max_seniority:
        color_map_max_seniority = {val: SENIORITY_COLORS.get(val, _CB_CYCLE[i % len(_CB_CYCLE)])
                                   for i, val in enumerate(all_max_seniority_values)}
        marker_map_max_seniority = {val: SENIORITY_MARKERS.get(val, 'o')
                                    for val in all_max_seniority_values}
    else:
        color_map_max_seniority = None
        marker_map_max_seniority = None

    # Calculate global y-limits across all data
    y_limits = calculate_y_limits(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, chemical_accuracy, log_scale_in_y, include_avo=segregate_by_avo)
    
    # Create one figure per split_spins value (not segregating by active space at figure level)
    for split_spins_value, df_split in dfs_just_no_pairs_false_only_numerical_cols.groupby("split_spins"):
        # Determine subplot layout based on segregate_by_csf_pp
        if segregate_by_csf_pp:
            fig, ax = plt.subplots(1, 1, figsize=(3.5, 3.0))
            axes_list = [ax]
            enrich_values = [None]
        else:
            fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.2))
            axes_list = axes
            enrich_values = [True, False]
        
    
        # Create subplot for each enrich_samples value (or single plot for all)
        for idx, enrich_value in enumerate(enrich_values):
            ax = axes_list[idx] if len(axes_list) > 1 else axes_list[0]
            _panel_label(ax, chr(ord('a') + idx))
            if enrich_value is None:
                ax.set_title('All CSF PP values', fontsize=10)
            else:
                ax.set_title(f'CSF PP: {enrich_value}', fontsize=10)
            
            if enrich_value is None:
                # Process all enrich_samples together
                df_enrich = df_split
            else:
                # Filter by specific enrich_samples value
                df_enrich = df_split[df_split["enrich_samples"] == enrich_value]
            
            # Determine grouping based on segregation settings
            if segregate_by_active_space:
                # Plot each active space separately with its own color
                group_keys = ["lowest_mo_csf", "highest_mo_csf"]
                if segregate_by_avo and "avo" in df_enrich.columns:
                    group_keys.append("avo")
                if segregate_by_csf_pp:
                    group_keys.append("enrich_samples")
                if has_max_seniority:
                    group_keys.append("max_seniority")
            else:
                # Aggregate all active spaces together
                group_keys = []
                if segregate_by_avo and "avo" in df_enrich.columns:
                    group_keys.append("avo")
                if segregate_by_csf_pp:
                    group_keys.append("enrich_samples")
                if has_max_seniority:
                    group_keys.append("max_seniority")
            
            # Handle the case where we aggregate all active spaces
            if not segregate_by_active_space and len(group_keys) == 0:
                # No segregation at all - single aggregate line
                grouped = [(tuple(), df_enrich)]
            else:
                # Group by the specified keys
                grouped = list(df_enrich.groupby(group_keys))
            
            # Sort groups based on segregation settings
            if num_boolean_vars == 2 and len(group_keys) >= 2:
                # Sort by both boolean variables (descending)
                if segregate_by_active_space:
                    sorted_groups = sorted(grouped, key=lambda x: (not x[0][-2] if len(x[0]) > 2 else True, 
                                                                   not x[0][-1] if len(x[0]) > 3 else True,
                                                                   x[0][0], x[0][1]))
                else:
                    sorted_groups = sorted(grouped, key=lambda x: (not x[0][0], not x[0][1]))
            elif num_boolean_vars == 1 and len(group_keys) >= 1:
                if segregate_by_active_space:
                    sorted_groups = sorted(grouped, key=lambda x: (not x[0][2] if len(x[0]) > 2 else True, x[0][0], x[0][1]))
                else:
                    sorted_groups = sorted(grouped, key=lambda x: not x[0][0])
            else:
                if segregate_by_active_space:
                    sorted_groups = sorted(grouped, key=lambda x: (x[0][0], x[0][1]) if len(x[0]) >= 2 else x[0])
                else:
                    sorted_groups = grouped
            
            # Plot each group with appropriate colors
            for group_values, df_active in sorted_groups:
                # Extract values based on group_keys structure
                if segregate_by_active_space and "lowest_mo_csf" in group_keys:
                    active_space = (group_values[0], group_values[1])
                    idx_offset = 2
                else:
                    active_space = None  # Will use special handling for aggregated case
                    idx_offset = 0
                
                # Extract avo and csf_pp values based on what's in group_keys
                avo_value = None
                csf_pp_value = None
                max_seniority_value = None
                if "avo" in group_keys:
                    avo_value = group_values[idx_offset]
                    idx_offset += 1
                if "enrich_samples" in group_keys:
                    csf_pp_value = group_values[idx_offset]
                    idx_offset += 1
                if "max_seniority" in group_keys:
                    max_seniority_value = group_values[idx_offset]
                    idx_offset += 1
                
                if group_by_shots:
                    # Group by shots first, then aggregate SDs
                    aggregated_df = df_active.groupby("shots").agg({
                        "calculated_ground_state_energy": ["mean", "std"],
                        "Total SDs (post-split-spins)": ["mean", "std"],
                        "Total SDs (pre-split-spins)": ["mean", "std"],
                    })
                    x_data = aggregated_df['Total SDs (post-split-spins)']['mean'] if split_spins_value else aggregated_df['Total SDs (pre-split-spins)']['mean']
                    x_err = aggregated_df['Total SDs (post-split-spins)']['std'] if split_spins_value else aggregated_df['Total SDs (pre-split-spins)']['std']
                else:
                    # Group by number of SDs directly
                    sd_col = "Total SDs (post-split-spins)" if split_spins_value else "Total SDs (pre-split-spins)"
                    aggregated_df = df_active.groupby(sd_col).agg({
                        "calculated_ground_state_energy": ["mean", "std"],
                    })
                    x_data = aggregated_df.index
                    x_err = None
                
                # Build label and get color/marker
                label_parts = []
                
                # Add active space to label if segregating by it
                if segregate_by_active_space and active_space is not None:
                    label_parts.append(f'AS [{active_space[0]}, {active_space[1]}]')
                elif not segregate_by_active_space and active_space is None:
                    label_parts.append('All Active Spaces')
                
                # Select appropriate color map and marker based on segregation
                ls = '-'  # default linestyle
                if segregate_by_active_space:
                    # Use colors from palette mapped to active spaces
                    if num_boolean_vars == 2:
                        # Both AVO and CSF post-processing
                        if avo_value and csf_pp_value:
                            base_color = color_map_avo_true_csf_true[active_space]
                            marker = get_marker_for_two_booleans(True, True)
                        elif avo_value and not csf_pp_value:
                            base_color = color_map_avo_true_csf_false[active_space]
                            marker = get_marker_for_two_booleans(True, False)
                        elif not avo_value and csf_pp_value:
                            base_color = color_map_avo_false_csf_true[active_space]
                            marker = get_marker_for_two_booleans(False, True)
                        else:
                            base_color = color_map_avo_false_csf_false[active_space]
                            marker = get_marker_for_two_booleans(False, False)
                        if avo_value is not None:
                            label_parts.append(f'AVO: {avo_value}')
                            ls = AVO_LINESTYLES[avo_value]
                        if csf_pp_value is not None:
                            label_parts.append(f'CSF PP: {csf_pp_value}')
                        color, alpha = base_color, 0.7
                    elif num_boolean_vars == 1:
                        # Single boolean variable
                        bool_value = avo_value if avo_value is not None else csf_pp_value
                        if bool_value:
                            base_color = color_map_avo_true[active_space]
                        else:
                            base_color = color_map_avo_false[active_space]
                        label_name = 'AVO' if avo_value is not None else 'CSF PP'
                        label_parts.append(f'{label_name}: {bool_value}')
                        color, marker, alpha = get_color_and_marker_for_avo(bool_value, base_color, marker_alpha=marker_alpha)
                        ls = AVO_LINESTYLES[bool_value]
                    else:
                        # No boolean segregation - just by active space
                        base_color = color_map_avo_default[active_space]
                        color, marker, alpha = base_color, 'o', marker_alpha
                else:
                    # Not segregating by active space - use single color based on boolean vars
                    if num_boolean_vars == 2:
                        palettes = get_color_palettes(num_boolean_vars=2)
                        if avo_value and csf_pp_value:
                            base_color = palettes['true_true']
                            marker = get_marker_for_two_booleans(True, True)
                        elif avo_value and not csf_pp_value:
                            base_color = palettes['true_false']
                            marker = get_marker_for_two_booleans(True, False)
                        elif not avo_value and csf_pp_value:
                            base_color = palettes['false_true']
                            marker = get_marker_for_two_booleans(False, True)
                        else:
                            base_color = palettes['false_false']
                            marker = get_marker_for_two_booleans(False, False)
                        if avo_value is not None:
                            label_parts.append(f'AVO: {avo_value}')
                            ls = AVO_LINESTYLES[avo_value]
                        if csf_pp_value is not None:
                            label_parts.append(f'CSF PP: {csf_pp_value}')
                        color, alpha = base_color, marker_alpha
                    elif num_boolean_vars == 1:
                        bool_value = avo_value if avo_value is not None else csf_pp_value
                        palette_true, palette_false = get_color_palettes(num_boolean_vars=1)
                        base_color = palette_true if bool_value else palette_false
                        label_name = 'AVO' if avo_value is not None else 'CSF PP'
                        label_parts.append(f'{label_name}: {bool_value}')
                        marker = 'o' if bool_value else 's'
                        ls = AVO_LINESTYLES[bool_value]
                        color, alpha = base_color, marker_alpha
                    else:
                        base_color = CB_BLUE
                        color, marker, alpha = base_color, 'o', marker_alpha
                
                # Override color and marker if segregating by max_seniority
                if has_max_seniority and max_seniority_value is not None:
                    color = color_map_max_seniority[max_seniority_value]
                    marker = marker_map_max_seniority[max_seniority_value]
                    label_parts.append(f'Sen. {max_seniority_value}')
                
                label = ', '.join(label_parts)
                
                # Dotted line with transparency
                y_data = aggregated_df['calculated_ground_state_energy']['mean'] if not log_scale_in_y else abs(aggregated_df['calculated_ground_state_energy']['mean'] - reference_energy)
                y_err = aggregated_df['calculated_ground_state_energy']['std']
                
                if x_err is not None:
                    ax.errorbar(x_data, y_data, 
                               yerr=y_err, xerr=x_err,
                               linestyle=ls, marker=marker, markersize=5, capsize=3, 
                               alpha=alpha, linewidth=1.2,
                               label=label, color=color)
                else:
                    ax.errorbar(x_data, y_data, 
                               yerr=y_err,
                               linestyle=ls, marker=marker, markersize=5, capsize=3, 
                               alpha=alpha, linewidth=1.2,
                               label=label, color=color)
        
            # Set scales
            if log_scale_in_x:
                ax.set_xscale('log')
            if log_scale_in_y:
                ax.set_yscale('log')
            
            # Reference lines (style-guide compliant)
            if not log_scale_in_y:
                ax.axhline(y=reference_energy, color='k', linestyle='--', linewidth=0.9, zorder=1)
            else:
                ax.axhline(y=chemical_accuracy, color='grey', linestyle='--', linewidth=0.6, zorder=1)
            
            # Set consistent y-limits across all plots
            ax.set_ylim(y_limits)
            
            # Total Hilbert space dimension reference line
            if total_dimension is not None:
                ax.axvline(x=total_dimension, color='black', linestyle=':', linewidth=1.0,
                           label='Full space dim.')

            # Formatting
            ax.set_xlabel('Final problem dimension')
            ax.set_ylabel('Energy (Ha)' if not log_scale_in_y else 'Absolute energy error (Ha)')
        
        # Place legend outside the plot area
        first_ax = axes_list[0]
        handles, labels = first_ax.get_legend_handles_labels()
        fig.legend(handles, labels, loc='lower center',
                   bbox_to_anchor=(0.5, -0.02),
                   ncol=min(len(labels), 4), fontsize=8, frameon=False,
                   handlelength=2.0, columnspacing=1.5)
        plt.tight_layout(rect=[0, 0.08, 1, 1])
        if save_dir:
            fig.savefig(Path(save_dir) / f"plot_energy_vs_num_sds_{molecule_label}_ss_{split_spins_value}.pdf", bbox_inches='tight')
        plt.show()

def plot_energy_error_vs_num_sds_and_seniority_both_split_spins(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, 
                                                          chemical_accuracy, log_scale_in_x=True, log_scale_in_y=False, 
                                                          segregate_by_enrich_samples=True, group_by_shots=False, 
                                                          segregate_by_avo=False, subtitle=None,
                                                          segregate_by_seniority=True,
                                                          seniorities_to_show=None,
                                                          total_dimension=None,
                                                          save_dir=None, molecule_label=""):
    """
    Plot ground state energy vs number of unique SDs, showing both split_spins values together.
    
    Segregates by max_seniority and optionally by enrich_samples.
    Uses different color schemes for each combination of split_spins and AVO values.
    Color palettes are automatically selected based on the number of boolean variables being segregated.
    
    Parameters
    ----------
    dfs_just_no_pairs_false_only_numerical_cols : pd.DataFrame
        DataFrame containing numerical experimental results
    reference_energy : float
        Reference energy value (e.g., CASCI energy)
    chemical_accuracy : float
        Chemical accuracy threshold (typically 1 mH = 0.0016 Ha)
    log_scale_in_x : bool, optional
        Use logarithmic scale for x-axis (default: True)
    log_scale_in_y : bool, optional
        Use logarithmic scale for y-axis (default: False)
    segregate_by_enrich_samples : bool, optional
        Create separate columns for enrich_samples values (default: True)
    group_by_shots : bool, optional
        Group by shots before aggregating SDs (default: False)
    segregate_by_avo : bool, optional
        Use different color palettes for each avo value (default: False)
    subtitle : str, optional
        Subtitle text to display below the main title (default: None)
    seniorities_to_show : list of int, optional
        Which max_seniority values to include. Each value gets its own subplot
        (side-by-side for 1–3 values). If None, all seniority values in the
        data are shown (default: None).
    """
    
    # First, collect all unique active spaces for consistent color mapping
    all_active_spaces = list(dfs_just_no_pairs_false_only_numerical_cols.groupby(
        ["lowest_mo_csf", "highest_mo_csf"]).groups.keys())
    
    # Each AS gets a distinct colour from _CB_CYCLE;
    # AVO is encoded via linestyle (solid/dashed), split_spins via marker (o/s)
    color_map_as = create_color_mapping(all_active_spaces, _CB_CYCLE)
    color_map_split_true = color_map_as
    color_map_split_false = color_map_as
    if segregate_by_avo and "avo" in dfs_just_no_pairs_false_only_numerical_cols.columns:
        color_map_avo_true_split_true = color_map_as
        color_map_avo_true_split_false = color_map_as
        color_map_avo_false_split_true = color_map_as
        color_map_avo_false_split_false = color_map_as
    
    # Calculate global y-limits across all data
    y_limits = calculate_y_limits(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, chemical_accuracy, log_scale_in_y, include_avo=segregate_by_avo)
    
    # ── Filter to requested seniority values if provided ──────────────────────────────────
    if seniorities_to_show is not None and "max_seniority" in dfs_just_no_pairs_false_only_numerical_cols.columns:
        dfs_just_no_pairs_false_only_numerical_cols = dfs_just_no_pairs_false_only_numerical_cols[
            dfs_just_no_pairs_false_only_numerical_cols["max_seniority"].isin(seniorities_to_show)
        ].copy()
        # Recalculate y-limits for the filtered data
        y_limits = calculate_y_limits(dfs_just_no_pairs_false_only_numerical_cols, reference_energy,
                                      chemical_accuracy, log_scale_in_y, include_avo=segregate_by_avo)

    # Collect all handles and labels for a unified legend
    all_handles = []
    all_labels = []

    # ── No-seniority mode: single-row figure ─────────────────────────────────────────────
    if not segregate_by_seniority:
        if segregate_by_enrich_samples:
            fig, _axes = plt.subplots(1, 2, figsize=(7.0, 3.2), sharey=True)
            enrich_iter = [(0, False), (1, True)]
        else:
            fig, _ax_single = plt.subplots(1, 1, figsize=(3.5, 3.0))
            _axes = [_ax_single]
            enrich_iter = [(0, None)]
        for _ax_idx, _enrich_val in enrich_iter:
            ax = _axes[_ax_idx]
            _panel_label(ax, chr(ord('a') + _ax_idx))
            if _enrich_val is not None:
                ax.set_title(f'CSF PP: {_enrich_val}', fontsize=10)
            _df_sub = (
                dfs_just_no_pairs_false_only_numerical_cols[
                    dfs_just_no_pairs_false_only_numerical_cols["enrich_samples"] == _enrich_val
                ] if _enrich_val is not None
                else dfs_just_no_pairs_false_only_numerical_cols
            )
            # Determine groupby keys based on segregate_by_avo
            _groupby_keys = ["split_spins", "lowest_mo_csf", "highest_mo_csf"]
            if segregate_by_avo and "avo" in _df_sub.columns:
                _groupby_keys.append("avo")
            _sorted_groups = sorted(
                _df_sub.groupby(_groupby_keys),
                key=lambda x: (x[0][0], x[0][1], x[0][2]),
            )
            for _gk, _df_act in _sorted_groups:
                if segregate_by_avo and "avo" in _df_sub.columns:
                    _ssv, _lo, _hi, _avo_val = _gk
                else:
                    _ssv, _lo, _hi = _gk
                    _avo_val = None
                _sd_col = "Total SDs (post-split-spins)" if _ssv else "Total SDs (pre-split-spins)"
                if group_by_shots:
                    _agg = _df_act.groupby("shots").agg({
                        "calculated_ground_state_energy": ["mean", "std"],
                        _sd_col: ["mean", "std"],
                    })
                    _x = _agg[_sd_col]["mean"]
                    _xerr = _agg[_sd_col]["std"]
                else:
                    _agg = _df_act.groupby(_sd_col).agg({
                        "calculated_ground_state_energy": ["mean", "std"],
                    })
                    _x = _agg.index
                    _xerr = None
                _y = (_agg["calculated_ground_state_energy"]["mean"] if not log_scale_in_y
                      else abs(_agg["calculated_ground_state_energy"]["mean"] - reference_energy))
                _yerr = _agg["calculated_ground_state_energy"]["std"]
                # Select color/linestyle based on segregation mode
                if segregate_by_avo and _avo_val is not None:
                    _col = color_map_avo_true_split_true[(_lo, _hi)]
                    _mk = 'o' if _ssv else 's'
                    _ls = AVO_LINESTYLES[_avo_val]
                    _lbl = f"AS [{_lo},{_hi}], SS={_ssv}, AVO={_avo_val}"
                else:
                    _col = color_map_split_true[(_lo, _hi)]
                    _mk = 'o' if _ssv else 's'
                    _ls = SPLIT_SPINS_LINESTYLES[_ssv]
                    _lbl = f"AS [{_lo},{_hi}], SS={_ssv}"
                if _xerr is not None:
                    _line = ax.errorbar(_x, _y, yerr=_yerr, xerr=_xerr, linestyle=_ls, marker=_mk, markersize=5,
                                        capsize=3, alpha=0.85, linewidth=1.2, label=_lbl, color=_col)
                else:
                    _line = ax.errorbar(_x, _y, yerr=_yerr, linestyle=_ls, marker=_mk, markersize=5,
                                        capsize=3, alpha=0.85, linewidth=1.2, label=_lbl, color=_col)
                if _lbl not in all_labels:
                    all_handles.append(_line); all_labels.append(_lbl)
            if log_scale_in_x:
                ax.set_xscale('log')
            if log_scale_in_y:
                ax.set_yscale('log')
            if not log_scale_in_y:
                _rl = ax.axhline(y=reference_energy, color='k', linestyle='--', linewidth=0.9,
                                 zorder=2)
                if 'FCI GS' not in all_labels:
                    all_handles.append(_rl); all_labels.append('FCI GS')
            else:
                _rl = ax.axhline(y=chemical_accuracy, color='grey', linestyle='--', linewidth=0.6,
                                 zorder=2)
                if 'Chem. accuracy' not in all_labels:
                    all_handles.append(_rl); all_labels.append('Chem. accuracy')
            ax.set_ylim(y_limits)
            if total_dimension is not None:
                _vl = ax.axvline(x=total_dimension, color='black', linestyle=':', linewidth=1.0,
                                 label='Full space dim.')
                if 'Full space dim.' not in all_labels:
                    all_handles.append(_vl); all_labels.append('Full space dim.')
            ax.set_xlabel('Final problem dimension')
            ax.set_ylabel(
                'Energy (Ha)' if not log_scale_in_y
                else 'Absolute energy error (Ha)')
        plt.tight_layout()
        fig.legend(all_handles, all_labels, loc='lower center', bbox_to_anchor=(0.5, -0.08),
                   ncol=min(len(all_handles), 4), fontsize=8, frameon=False,
                   handlelength=2.0, columnspacing=1.5)
        if save_dir:
            fig.savefig(Path(save_dir) / f"plot_energy_error_vs_num_sds_and_seniority_both_split_spins_{molecule_label}.pdf", bbox_inches='tight')
            fig.savefig(Path(save_dir) / f"plot_energy_error_vs_num_sds_and_seniority_both_split_spins_{molecule_label}.png", bbox_inches='tight')
        plt.show()
        return
    # ──────────────────────────────────────────────────────────────────────────────────────

    # Create figure based on segregation option
    if segregate_by_enrich_samples:
        # Determine which seniority values are actually present
        _sen_vals = sorted(dfs_just_no_pairs_false_only_numerical_cols["max_seniority"].dropna().unique().astype(int))
        _nrows = len(_sen_vals)
        fig, axes = plt.subplots(_nrows, 2, figsize=(7.0, 3.0 * _nrows), sharey=True, squeeze=False)
        _sen_to_row = {s: i for i, s in enumerate(_sen_vals)}
        
        group_keys = ["max_seniority", "enrich_samples"]
        _panel_idx_es = 0
        for (max_seniority, enrich_samples), df_group in dfs_just_no_pairs_false_only_numerical_cols.groupby(group_keys):
            ax = axes[_sen_to_row[int(max_seniority)], int(enrich_samples)]
            _panel_label(ax, chr(ord('a') + _panel_idx_es)); _panel_idx_es += 1
            ax.set_title(f'Max sen.: {max_seniority}, CSF PP: {enrich_samples}', fontsize=10)
            
            # Determine inner grouping based on whether we're segregating by avo
            if segregate_by_avo and "avo" in df_group.columns:
                inner_group_keys = ["split_spins", "lowest_mo_csf", "highest_mo_csf", "avo"]
            else:
                inner_group_keys = ["split_spins", "lowest_mo_csf", "highest_mo_csf"]
            
            # Sort groups so AVO=True appears first in legend
            grouped = df_group.groupby(inner_group_keys)
            if segregate_by_avo and "avo" in df_group.columns:
                # Sort by: AVO desc (True first), then split_spins, then active space
                sorted_groups = sorted(grouped, key=lambda x: (not x[0][3], x[0][0], x[0][1], x[0][2]))
            else:
                sorted_groups = sorted(grouped, key=lambda x: (x[0][0], x[0][1], x[0][2]))
            
            # Plot each combination of split_spins, active_space, and optionally avo
            for group_values, df_active in sorted_groups:
                if segregate_by_avo and "avo" in df_group.columns:
                    split_spins_value, lowest_mo_csf, highest_mo_csf, avo_value = group_values
                else:
                    split_spins_value, lowest_mo_csf, highest_mo_csf = group_values
                    avo_value = None
                
                if group_by_shots:
                    # Group by shots first, then aggregate SDs
                    aggregated_df = df_active.groupby("shots").agg({
                        "calculated_ground_state_energy": ["mean", "std"],
                        "Total SDs (post-split-spins)": ["mean", "std"],
                        "Total SDs (pre-split-spins)": ["mean", "std"],
                    })
                    x_data = aggregated_df['Total SDs (post-split-spins)']['mean'] if split_spins_value else aggregated_df['Total SDs (pre-split-spins)']['mean']
                    x_err = aggregated_df['Total SDs (post-split-spins)']['std'] if split_spins_value else aggregated_df['Total SDs (pre-split-spins)']['std']
                else:
                    # Group by number of SDs directly
                    sd_col = "Total SDs (post-split-spins)" if split_spins_value else "Total SDs (pre-split-spins)"
                    aggregated_df = df_active.groupby(sd_col).agg({
                        "calculated_ground_state_energy": ["mean", "std"],
                    })
                    x_data = aggregated_df.index
                    x_err = None
                
                # Determine color/linestyle based on both split_spins and AVO values
                if segregate_by_avo and avo_value is not None:
                    base_color = color_map_avo_true_split_true[(lowest_mo_csf, highest_mo_csf)]
                    
                    label = f'Active Space MOs [{lowest_mo_csf}, {highest_mo_csf}], Split Spins: {split_spins_value}, AVO: {avo_value}'
                    marker = 'o' if split_spins_value else 's'
                    ls = AVO_LINESTYLES[avo_value]
                    alpha = 1.0
                else:
                    # Use color mapping (split_spins distinguished by linestyle + marker)
                    base_color = color_map_split_true[(lowest_mo_csf, highest_mo_csf)]
                    label = f'Active Space MOs [{lowest_mo_csf}, {highest_mo_csf}], Split Spins: {split_spins_value}'
                    marker = 'o' if split_spins_value else 's'
                    ls = SPLIT_SPINS_LINESTYLES[split_spins_value]
                    alpha = 0.7
                
                # Calculate y data based on log scale option
                y_data = aggregated_df['calculated_ground_state_energy']['mean'] if not log_scale_in_y else abs(aggregated_df['calculated_ground_state_energy']['mean'] - reference_energy)
                y_err = aggregated_df['calculated_ground_state_energy']['std']
                
                # Plot with or without x error bars
                if x_err is not None:
                    line = ax.errorbar(x_data, y_data, 
                               yerr=y_err, xerr=x_err,
                               linestyle=ls, marker=marker, markersize=5, capsize=3, 
                               alpha=alpha, linewidth=1.2,
                               label=label, color=base_color)
                else:
                    line = ax.errorbar(x_data, y_data, 
                               yerr=y_err,
                               linestyle=ls, marker=marker, markersize=5, capsize=3, 
                               alpha=alpha, linewidth=1.2,
                               label=label, color=base_color)
                
                # Collect handles and labels for unified legend (only once per unique label)
                if label not in all_labels:
                    all_handles.append(line)
                    all_labels.append(label)
            
            # Set scales
            ax.set_xscale('log') if log_scale_in_x else ax.set_xscale('linear')
            ax.set_yscale('log') if log_scale_in_y else ax.set_yscale('linear')
            
            # Plot reference energy line
            if not log_scale_in_y:
                ref_line = ax.axhline(y=reference_energy, color='k', linestyle='--',
                           linewidth=0.9, zorder=1)
                if 'FCI GS' not in all_labels:
                    all_handles.append(ref_line)
                    all_labels.append('FCI GS')
            else:
                ref_line = ax.axhline(y=chemical_accuracy, color='grey', linestyle='--',
                           linewidth=0.6, zorder=1)
                if 'Chem. accuracy' not in all_labels:
                    all_handles.append(ref_line)
                    all_labels.append('Chem. accuracy')
            
            # Set consistent y-limits across all plots
            ax.set_ylim(y_limits)
            
            # Total Hilbert space dimension reference line
            if total_dimension is not None:
                _vl = ax.axvline(x=total_dimension, color='black', linestyle=':', linewidth=1.0,
                                 label='Full space dim.')
                if 'Full space dim.' not in all_labels:
                    all_handles.append(_vl); all_labels.append('Full space dim.')

            # Formatting
            ax.set_xlabel('Final problem dimension')
            ax.set_ylabel('Energy (Ha)' if not log_scale_in_y else 'Absolute energy error (Ha)')
        
        plt.subplots_adjust(hspace=0.35)
        plt.tight_layout(rect=[0, 0.08, 1, 1])
    
    else:
        # Side-by-side subplots: one per max_seniority value present in the data
        _sen_vals = sorted(dfs_just_no_pairs_false_only_numerical_cols["max_seniority"].dropna().unique().astype(int))
        _n_sen = len(_sen_vals)
        # Use a 2×2 grid when there are exactly 4 seniorities, otherwise a single row
        if _n_sen == 4:
            _grid_nrows, _grid_ncols = 2, 2
            fig, axes = plt.subplots(_grid_nrows, _grid_ncols, figsize=(7.0, 6.4), sharey=True, squeeze=False)
        else:
            _grid_nrows, _grid_ncols = 1, _n_sen
            fig, axes = plt.subplots(_grid_nrows, _grid_ncols, figsize=(3.5 * _n_sen, 3.2), sharey=True, squeeze=False)
        _sen_to_pos = {s: (i // _grid_ncols, i % _grid_ncols) for i, s in enumerate(_sen_vals)}

        group_keys = ["max_seniority"]
        _panel_idx_2x2 = 0
        for max_seniority, df_group in dfs_just_no_pairs_false_only_numerical_cols.groupby("max_seniority"):
            _row, _col = _sen_to_pos[int(max_seniority)]
            ax = axes[_row, _col]
            _panel_label(ax, chr(ord('a') + _panel_idx_2x2)); _panel_idx_2x2 += 1
            ax.set_title(f'Max seniority: {max_seniority}', fontsize=10)
            
            # Determine inner grouping based on whether we're segregating by avo
            if segregate_by_avo and "avo" in df_group.columns:
                inner_group_keys = ["split_spins", "lowest_mo_csf", "highest_mo_csf", "avo"]
            else:
                inner_group_keys = ["split_spins", "lowest_mo_csf", "highest_mo_csf"]
            
            # Sort groups so AVO=True appears first in legend
            grouped = df_group.groupby(inner_group_keys)
            if segregate_by_avo and "avo" in df_group.columns:
                # Sort by: AVO desc (True first), then split_spins, then active space
                sorted_groups = sorted(grouped, key=lambda x: (not x[0][3], x[0][0], x[0][1], x[0][2]))
            else:
                sorted_groups = sorted(grouped, key=lambda x: (x[0][0], x[0][1], x[0][2]))
            
            # Plot each combination of split_spins, active_space, and optionally avo
            for group_values, df_active in sorted_groups:
                if segregate_by_avo and "avo" in df_group.columns:
                    split_spins_value, lowest_mo_csf, highest_mo_csf, avo_value = group_values
                else:
                    split_spins_value, lowest_mo_csf, highest_mo_csf = group_values
                    avo_value = None
                
                if group_by_shots:
                    # Group by shots first, then aggregate SDs
                    aggregated_df = df_active.groupby("shots").agg({
                        "calculated_ground_state_energy": ["mean", "std"],
                        "Total SDs (post-split-spins)": ["mean", "std"],
                        "Total SDs (pre-split-spins)": ["mean", "std"],
                    })
                    x_data = aggregated_df['Total SDs (post-split-spins)']['mean'] if split_spins_value else aggregated_df['Total SDs (pre-split-spins)']['mean']
                    x_err = aggregated_df['Total SDs (post-split-spins)']['std'] if split_spins_value else aggregated_df['Total SDs (pre-split-spins)']['std']
                else:
                    # Group by number of SDs directly
                    sd_col = "Total SDs (post-split-spins)" if split_spins_value else "Total SDs (pre-split-spins)"
                    aggregated_df = df_active.groupby(sd_col).agg({
                        "calculated_ground_state_energy": ["mean", "std"],
                    })
                    x_data = aggregated_df.index
                    x_err = None
                
                # Determine color/linestyle based on both split_spins and AVO values
                if segregate_by_avo and avo_value is not None:
                    base_color = color_map_avo_true_split_true[(lowest_mo_csf, highest_mo_csf)]
                    
                    label = f'AS [{lowest_mo_csf},{highest_mo_csf}], SS={split_spins_value}, AVO={avo_value}'
                    marker = 'o' if split_spins_value else 's'
                    ls = AVO_LINESTYLES[avo_value]
                    alpha = 1.0
                else:
                    # Use color mapping (split_spins distinguished by linestyle + marker)
                    base_color = color_map_split_true[(lowest_mo_csf, highest_mo_csf)]
                    label = f'AS [{lowest_mo_csf},{highest_mo_csf}], SS={split_spins_value}'
                    marker = 'o' if split_spins_value else 's'
                    ls = SPLIT_SPINS_LINESTYLES[split_spins_value]
                    alpha = 0.7
                
                # Calculate y data based on log scale option
                y_data = aggregated_df['calculated_ground_state_energy']['mean'] if not log_scale_in_y else abs(aggregated_df['calculated_ground_state_energy']['mean'] - reference_energy)
                y_err = aggregated_df['calculated_ground_state_energy']['std']
                
                # Plot with or without x error bars
                if x_err is not None:
                    line = ax.errorbar(x_data, y_data, 
                               yerr=y_err, xerr=x_err,
                               linestyle=ls, marker=marker, markersize=5, capsize=3, 
                               alpha=alpha, linewidth=1.2,
                               label=label, color=base_color)
                else:
                    line = ax.errorbar(x_data, y_data, 
                               yerr=y_err,
                               linestyle=ls, marker=marker, markersize=5, capsize=3, 
                               alpha=alpha, linewidth=1.2,
                               label=label, color=base_color)
                
                # Collect handles and labels for unified legend (only once per unique label)
                if label not in all_labels:
                    all_handles.append(line)
                    all_labels.append(label)
            
            # Set scales
            ax.set_xscale('log') if log_scale_in_x else ax.set_xscale('linear')
            ax.set_yscale('log') if log_scale_in_y else ax.set_yscale('linear')
            
            # Plot reference energy line
            if not log_scale_in_y:
                ref_line = ax.axhline(y=reference_energy, color='k', linestyle='--',
                           linewidth=0.9, zorder=1)
                if 'FCI GS' not in all_labels:
                    all_handles.append(ref_line)
                    all_labels.append('FCI GS')
            else:
                # For log scale, just show chemical accuracy threshold
                ref_line = ax.axhline(y=chemical_accuracy, color='grey', linestyle='--',
                           linewidth=0.6, zorder=1)
                if 'Chem. accuracy' not in all_labels:
                    all_handles.append(ref_line)
                    all_labels.append('Chem. accuracy')
            
            # Set consistent y-limits across all plots
            ax.set_ylim(y_limits)
            
            # Total Hilbert space dimension reference line
            if total_dimension is not None:
                _vl = ax.axvline(x=total_dimension, color='black', linestyle=':', linewidth=1.0,
                                 label='Full space dim.')
                if 'Full space dim.' not in all_labels:
                    all_handles.append(_vl); all_labels.append('Full space dim.')

            # Formatting
            ax.set_xlabel('Final problem dimension')
            ax.set_ylabel('Energy (Ha)' if not log_scale_in_y else 'Absolute energy error (Ha)')
        
        plt.subplots_adjust(hspace=0.3)
        plt.tight_layout(rect=[0, 0.08, 1, 1])
    
    # Create unified legend outside the subplot area
    fig.legend(all_handles, all_labels, loc='lower center', bbox_to_anchor=(0.5, -0.08),
               ncol=min(len(all_handles), 4), fontsize=8, frameon=False,
               handlelength=2.0, columnspacing=1.5)
    
    if save_dir:
        fig.savefig(Path(save_dir) / f"plot_energy_error_vs_num_sds_and_seniority_both_split_spins_{molecule_label}.png", bbox_inches='tight')
    plt.show()


def plot_num_sds_vs_shots_both_split_spins(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, 
                                           chemical_accuracy, log_scale_in_x=True, log_scale_in_y=True, 
                                           segregate_by_enrich_samples=True, segregate_by_avo=False,
                                           save_dir=None, molecule_label=""):
    """
    Plot problem size (number of SDs) vs shots, showing both split_spins values together.
    
    Segregates by max_seniority and optionally by enrich_samples.
    Uses different color schemes for each combination of split_spins and AVO values.
    Color palettes are automatically selected based on the number of boolean variables being segregated.
    
    Parameters
    ----------
    dfs_just_no_pairs_false_only_numerical_cols : pd.DataFrame
        DataFrame containing numerical experimental results
    reference_energy : float
        Reference energy value (e.g., CASCI energy) - not used in this plot
    chemical_accuracy : float
        Chemical accuracy threshold (typically 1 mH = 0.0016 Ha) - not used in this plot
    log_scale_in_x : bool, optional
        Use logarithmic scale for x-axis (default: True)
    log_scale_in_y : bool, optional
        Use logarithmic scale for y-axis (default: True)
    segregate_by_enrich_samples : bool, optional
        Create separate columns for enrich_samples values (default: True)
    segregate_by_avo : bool, optional
        Use different color palettes for each avo value (default: False)
    """
    
    # First, collect all unique active spaces for consistent color mapping
    all_active_spaces = list(dfs_just_no_pairs_false_only_numerical_cols.groupby(
        ["lowest_mo_csf", "highest_mo_csf"]).groups.keys())
    
    # Each AS gets a distinct colour from _CB_CYCLE;
    # AVO is encoded via linestyle (solid/dashed), split_spins via marker (o/s)
    color_map_as = create_color_mapping(all_active_spaces, _CB_CYCLE)
    color_map_split_true = color_map_as
    color_map_split_false = color_map_as
    if segregate_by_avo and "avo" in dfs_just_no_pairs_false_only_numerical_cols.columns:
        color_map_avo_true_split_true = color_map_as
        color_map_avo_true_split_false = color_map_as
        color_map_avo_false_split_true = color_map_as
        color_map_avo_false_split_false = color_map_as
    
    # Collect all handles and labels for a unified legend
    all_handles = []
    all_labels = []

    # Create figure based on segregation option
    if segregate_by_enrich_samples:
        # 4 rows (max_seniority: 0, 2, 4, 6) x 2 cols (enrich_samples: True, False)
        fig, axes = plt.subplots(4, 2, figsize=(7.0, 12.0))
        
        group_keys = ["max_seniority", "enrich_samples"]
        _panel_idx_es = 0
        for (max_seniority, enrich_samples), df_group in dfs_just_no_pairs_false_only_numerical_cols.groupby(group_keys):
            ax = axes[max_seniority // 2, int(enrich_samples)]
            _panel_label(ax, chr(ord('a') + _panel_idx_es)); _panel_idx_es += 1
            ax.set_title(f'Max sen.: {max_seniority}, CSF PP: {enrich_samples}', fontsize=10)
            
            # Determine inner grouping based on whether we're segregating by avo
            if segregate_by_avo and "avo" in df_group.columns:
                inner_group_keys = ["split_spins", "lowest_mo_csf", "highest_mo_csf", "avo"]
            else:
                inner_group_keys = ["split_spins", "lowest_mo_csf", "highest_mo_csf"]
            
            # Sort groups so AVO=True appears first in legend
            grouped = df_group.groupby(inner_group_keys)
            if segregate_by_avo and "avo" in df_group.columns:
                # Sort by: AVO desc (True first), then split_spins, then active space
                sorted_groups = sorted(grouped, key=lambda x: (not x[0][3], x[0][0], x[0][1], x[0][2]))
            else:
                sorted_groups = sorted(grouped, key=lambda x: (x[0][0], x[0][1], x[0][2]))
            
            # Plot each combination of split_spins, active_space, and optionally avo
            for group_values, df_active in sorted_groups:
                if segregate_by_avo and "avo" in df_group.columns:
                    split_spins_value, lowest_mo_csf, highest_mo_csf, avo_value = group_values
                else:
                    split_spins_value, lowest_mo_csf, highest_mo_csf = group_values
                    avo_value = None
                
                # Group by shots, then get mean and std of SD counts
                aggregated_df = df_active.groupby("shots").agg({
                    "Total SDs (post-split-spins)": ["mean", "std"],
                    "Total SDs (pre-split-spins)": ["mean", "std"],
                })
                
                x_data = aggregated_df.index  # shots
                y_data = aggregated_df['Total SDs (post-split-spins)']['mean'] if split_spins_value else aggregated_df['Total SDs (pre-split-spins)']['mean']
                y_err = aggregated_df['Total SDs (post-split-spins)']['std'] if split_spins_value else aggregated_df['Total SDs (pre-split-spins)']['std']
                
                # Determine color/linestyle based on both split_spins and AVO values
                if segregate_by_avo and avo_value is not None:
                    color = color_map_avo_true_split_true[(lowest_mo_csf, highest_mo_csf)]
                    label = f'AS [{lowest_mo_csf},{highest_mo_csf}], SS={split_spins_value}, AVO={avo_value}'
                    marker = 'o' if split_spins_value else 's'
                    ls = AVO_LINESTYLES[avo_value]
                else:
                    color = color_map_split_true[(lowest_mo_csf, highest_mo_csf)]
                    label = f'AS [{lowest_mo_csf},{highest_mo_csf}], SS={split_spins_value}'
                    marker = 'o' if split_spins_value else 's'
                    ls = SPLIT_SPINS_LINESTYLES[split_spins_value]
                
                # Plot with error bars
                line = ax.errorbar(x_data, y_data, 
                           yerr=y_err,
                           linestyle=ls, marker=marker, markersize=5, capsize=3, 
                           alpha=1.0, linewidth=1.2,
                           label=label, color=color)
                
                # Collect handles and labels for unified legend (only once per unique label)
                if label not in all_labels:
                    all_handles.append(line)
                    all_labels.append(label)
            
            # Set scales
            ax.set_xscale('log') if log_scale_in_x else ax.set_xscale('linear')
            ax.set_yscale('log') if log_scale_in_y else ax.set_yscale('linear')
            
            # Formatting
            ax.set_xlabel('Shots')
            ax.set_ylabel('Final problem dimension (total SDs)')
        
        plt.tight_layout(rect=[0, 0.08, 1, 1])
        # Unified legend outside the subplot area
        fig.legend(all_handles, all_labels, loc='lower center', bbox_to_anchor=(0.5, -0.02),
                   ncol=min(len(all_handles), 4), fontsize=8, frameon=False,
                   handlelength=2.0, columnspacing=1.5)
        if save_dir:
            fig.savefig(Path(save_dir) / f"plot_num_sds_vs_shots_both_split_spins_{molecule_label}.pdf", bbox_inches='tight')
        plt.show()
    
    else:
        # 2 rows x 2 cols (max_seniority)
        fig, axes = plt.subplots(2, 2, figsize=(7.0, 6.4))
        
        group_keys = ["max_seniority"]
        flag_1 = 0 
        flag_2 = 0
        _panel_idx_ne = 0
        for max_seniority, df_group in dfs_just_no_pairs_false_only_numerical_cols.groupby(group_keys):
            ax = axes[flag_2, flag_1]
            flag_1 = (flag_1 + 1) % 2
            flag_2 = (flag_2 + 1) % 2 if flag_1 == 0 else flag_2
            _panel_label(ax, chr(ord('a') + _panel_idx_ne)); _panel_idx_ne += 1
            ax.set_title(f'Max seniority: {max_seniority}', fontsize=10)
            
            # Determine inner grouping based on whether we're segregating by avo
            if segregate_by_avo and "avo" in df_group.columns:
                inner_group_keys = ["split_spins", "lowest_mo_csf", "highest_mo_csf", "avo"]
            else:
                inner_group_keys = ["split_spins", "lowest_mo_csf", "highest_mo_csf"]
            
            # Sort groups so AVO=True appears first in legend
            grouped = df_group.groupby(inner_group_keys)
            if segregate_by_avo and "avo" in df_group.columns:
                # Sort by: AVO desc (True first), then split_spins, then active space
                sorted_groups = sorted(grouped, key=lambda x: (not x[0][3], x[0][0], x[0][1], x[0][2]))
            else:
                sorted_groups = sorted(grouped, key=lambda x: (x[0][0], x[0][1], x[0][2]))
            
            # Plot each combination of split_spins, active_space, and optionally avo
            for group_values, df_active in sorted_groups:
                if segregate_by_avo and "avo" in df_group.columns:
                    split_spins_value, lowest_mo_csf, highest_mo_csf, avo_value = group_values
                else:
                    split_spins_value, lowest_mo_csf, highest_mo_csf = group_values
                    avo_value = None
                
                # Group by shots, then get mean and std of SD counts
                aggregated_df = df_active.groupby("shots").agg({
                    "Total SDs (post-split-spins)": ["mean", "std"],
                    "Total SDs (pre-split-spins)": ["mean", "std"],
                })
                
                x_data = aggregated_df.index  # shots
                y_data = aggregated_df['Total SDs (post-split-spins)']['mean'] if split_spins_value else aggregated_df['Total SDs (pre-split-spins)']['mean']
                y_err = aggregated_df['Total SDs (post-split-spins)']['std'] if split_spins_value else aggregated_df['Total SDs (pre-split-spins)']['std']
                
                # Determine color/linestyle based on both split_spins and AVO values
                if segregate_by_avo and avo_value is not None:
                    color = color_map_avo_true_split_true[(lowest_mo_csf, highest_mo_csf)]
                    label = f'AS [{lowest_mo_csf},{highest_mo_csf}], SS={split_spins_value}, AVO={avo_value}'
                    marker = 'o' if split_spins_value else 's'
                    ls = AVO_LINESTYLES[avo_value]
                else:
                    color = color_map_split_true[(lowest_mo_csf, highest_mo_csf)]
                    label = f'AS [{lowest_mo_csf},{highest_mo_csf}], SS={split_spins_value}'
                    marker = 'o' if split_spins_value else 's'
                    ls = SPLIT_SPINS_LINESTYLES[split_spins_value]
                
                # Plot with error bars
                line = ax.errorbar(x_data, y_data, 
                           yerr=y_err,
                           linestyle=ls, marker=marker, markersize=5, capsize=3, 
                           alpha=1.0, linewidth=1.2,
                           label=label, color=color)
                
                # Collect handles and labels for unified legend (only once per unique label)
                if label not in all_labels:
                    all_handles.append(line)
                    all_labels.append(label)
            
            # Set scales
            ax.set_xscale('log') if log_scale_in_x else ax.set_xscale('linear')
            ax.set_yscale('log') if log_scale_in_y else ax.set_yscale('linear')
            
            # Formatting
            ax.set_xlabel('Shots')
            ax.set_ylabel('Final problem dimension (total SDs)')
        
        plt.tight_layout(rect=[0, 0.08, 1, 1])
        # Unified legend outside the subplot area
        fig.legend(all_handles, all_labels, loc='lower center', bbox_to_anchor=(0.5, -0.02),
                   ncol=min(len(all_handles), 4), fontsize=8, frameon=False,
                   handlelength=2.0, columnspacing=1.5)
        if save_dir:
            fig.savefig(Path(save_dir) / f"plot_num_sds_vs_shots_both_split_spins_{molecule_label}.pdf", bbox_inches='tight')
        plt.show()


def plot_avo_effect_by_active_space(
    dfs_just_no_pairs_false_only_numerical_cols,
    reference_energy,
    chemical_accuracy,
    log_scale_in_x=True,
    log_scale_in_y=True,
    group_by_shots=True,
    enrich_samples_filter=None,
    total_dimension=None,
    save_dir=None,
    molecule_label="",
):
    """
    Two-column figure isolating the effect of AVO:

      - Column (a): absolute energy error vs shots
      - Column (b): absolute energy error vs problem dimension (# SDs)

    Rows correspond to active spaces (lowest_mo_csf, highest_mo_csf).
    One figure is produced per split_spins value present in the data.

    Encoding
    --------
    - AVO=True  → solid line,  circle marker
    - AVO=False → dashed line, square marker
    - max_seniority → color (semantic Wong palette: SENIORITY_COLORS)

    Parameters
    ----------
    dfs_just_no_pairs_false_only_numerical_cols : pd.DataFrame
        Cleaned numerical results DataFrame (no_pairs=False rows only).
    reference_energy : float
        FCI/reference ground-state energy (Ha).
    chemical_accuracy : float
        Target accuracy threshold (Ha), e.g. 0.0016 Ha.
    log_scale_in_x : bool
        Logarithmic x-axis (default True).
    log_scale_in_y : bool
        Logarithmic y-axis showing |error| (default True).
    group_by_shots : bool
        If True, aggregate SDs by grouping on shots first so that each
        (shots, avo, seniority) combination yields a single (x, y) point
        with error bars.  If False, group directly by the SD count.
    enrich_samples_filter : bool or None
        If None, all enrich_samples values are included (averaged together).
        If True/False, only rows with that enrich_samples value are used.
    save_dir : str or Path, optional
        Directory in which to save PDF figures.
    molecule_label : str
        Suffix appended to saved file names.
    """
    df = dfs_just_no_pairs_false_only_numerical_cols.copy()

    # Optional filter on enrich_samples
    if enrich_samples_filter is not None:
        df = df[df["enrich_samples"] == enrich_samples_filter]

    # Active spaces and seniority values present in the data
    active_spaces = sorted(df.groupby(["lowest_mo_csf", "highest_mo_csf"]).groups.keys())
    has_seniority = "max_seniority" in df.columns
    seniorities = (
        sorted(df["max_seniority"].dropna().unique().astype(int))
        if has_seniority else [None]
    )

    y_limits = calculate_y_limits(df, reference_energy, chemical_accuracy, log_scale_in_y)

    for split_spins_value, df_ss in df.groupby("split_spins"):
        sd_col = (
            "Total SDs (post-split-spins)"
            if split_spins_value
            else "Total SDs (pre-split-spins)"
        )

        n_as = len(active_spaces)
        fig, axes = plt.subplots(
            n_as, 2,
            figsize=(7.0, 3.0 * n_as),
            sharey=True,
            squeeze=False,
        )

        panel_idx = 0
        for row_idx, (lo, hi) in enumerate(active_spaces):
            df_as = df_ss[
                (df_ss["lowest_mo_csf"] == lo) & (df_ss["highest_mo_csf"] == hi)
            ]

            ax_shots = axes[row_idx, 0]
            ax_dims  = axes[row_idx, 1]
            _panel_label(ax_shots, chr(ord('a') + panel_idx)); panel_idx += 1
            _panel_label(ax_dims,  chr(ord('a') + panel_idx)); panel_idx += 1

            ax_shots.set_title(f"AS [{lo},{hi}] — error vs shots",     fontsize=10)
            ax_dims.set_title( f"AS [{lo},{hi}] — error vs dimension",  fontsize=10)

            # Grouping keys
            group_keys = ["avo", "max_seniority"] if has_seniority else ["avo"]

            for gk, df_grp in df_as.groupby(group_keys):
                if has_seniority:
                    avo_val, sen = gk
                else:
                    avo_val = gk
                    sen = None

                color  = SENIORITY_COLORS.get(sen, CB_BLUE)   if sen is not None else CB_BLUE
                marker = SENIORITY_MARKERS.get(sen, "o")       if sen is not None else "o"
                ls     = AVO_LINESTYLES[avo_val]
                alpha  = 0.85

                label_parts = [f"AVO={'On' if avo_val else 'Off'}"]
                if sen is not None:
                    label_parts.append(f"Sen.={int(sen)}")
                label = ", ".join(label_parts)

                # ── panel (a): energy error vs shots ──────────────────────
                agg_shots = (
                    df_grp.groupby("shots")
                    .agg(mean_E=("calculated_ground_state_energy", "mean"),
                         std_E=("calculated_ground_state_energy",  "std"),
                         n=("calculated_ground_state_energy", "count"))
                    .sort_index()
                )
                y_shots = (
                    agg_shots["mean_E"] if not log_scale_in_y
                    else (agg_shots["mean_E"] - reference_energy).abs()
                )
                ax_shots.errorbar(
                    agg_shots.index, y_shots,
                    yerr=agg_shots["std_E"],
                    linestyle=ls, marker=marker, markersize=5, capsize=3,
                    alpha=alpha, linewidth=1.2, color=color, label=label,
                )
                for x_val, y_val, n_val in zip(agg_shots.index, y_shots, agg_shots["n"]):
                    ax_shots.annotate(
                        f"n={n_val}",
                        xy=(x_val, y_val), xycoords="data",
                        xytext=(0, 5), textcoords="offset points",
                        ha="center", va="bottom", fontsize=5, color=color, alpha=0.8,
                    )

                # ── panel (b): energy error vs # SDs ──────────────────────
                if group_by_shots:
                    agg_d = (
                        df_grp.groupby("shots")
                        .agg(mean_E=("calculated_ground_state_energy", "mean"),
                             std_E=("calculated_ground_state_energy",  "std"),
                             mean_SD=(sd_col, "mean"),
                             std_SD=(sd_col,  "std"),
                             n=("calculated_ground_state_energy", "count"))
                        .sort_index()
                        .dropna(subset=["mean_SD"])
                    )
                    x_d    = agg_d["mean_SD"]
                    xerr_d = agg_d["std_SD"]
                    y_d    = (
                        agg_d["mean_E"] if not log_scale_in_y
                        else (agg_d["mean_E"] - reference_energy).abs()
                    )
                    ax_dims.errorbar(
                        x_d, y_d,
                        yerr=agg_d["std_E"], xerr=xerr_d,
                        linestyle=ls, marker=marker, markersize=5, capsize=3,
                        alpha=alpha, linewidth=1.2, color=color, label=label,
                    )
                    for x_val, y_val, n_val in zip(x_d, y_d, agg_d["n"]):
                        ax_dims.annotate(
                            f"n={n_val}",
                            xy=(x_val, y_val), xycoords="data",
                            xytext=(0, 5), textcoords="offset points",
                            ha="center", va="bottom", fontsize=5, color=color, alpha=0.8,
                        )
                else:
                    df_dim = df_grp.dropna(subset=[sd_col])
                    agg_d  = (
                        df_dim.groupby(sd_col)
                        .agg(mean_E=("calculated_ground_state_energy", "mean"),
                             std_E=("calculated_ground_state_energy",  "std"),
                             n=("calculated_ground_state_energy", "count"))
                        .sort_index()
                    )
                    y_d = (
                        agg_d["mean_E"] if not log_scale_in_y
                        else (agg_d["mean_E"] - reference_energy).abs()
                    )
                    ax_dims.errorbar(
                        agg_d.index, y_d,
                        yerr=agg_d["std_E"],
                        linestyle=ls, marker=marker, markersize=5, capsize=3,
                        alpha=alpha, linewidth=1.2, color=color, label=label,
                    )
                    for x_val, y_val, n_val in zip(agg_d.index, y_d, agg_d["n"]):
                        ax_dims.annotate(
                            f"n={n_val}",
                            xy=(x_val, y_val), xycoords="data",
                            xytext=(0, 5), textcoords="offset points",
                            ha="center", va="bottom", fontsize=5, color=color, alpha=0.8,
                        )

            # ── Axis formatting ───────────────────────────────────────────
            for ax in [ax_shots, ax_dims]:
                if log_scale_in_x:
                    ax.set_xscale("log")
                if log_scale_in_y:
                    ax.set_yscale("log")
                    ax.axhline(chemical_accuracy, color="grey", linestyle="--",
                               linewidth=0.6, zorder=1)
                else:
                    ax.axhline(reference_energy, color="k", linestyle="--",
                               linewidth=0.9, zorder=1)
                ax.set_ylim(y_limits)

            ax_shots.set_xlabel("Shots")
            ax_dims.set_xlabel("Problem dimension (# SDs)")
            if total_dimension is not None:
                ax_dims.axvline(x=total_dimension, color='black', linestyle=':', linewidth=1.0)
            ax_shots.set_ylabel(
                "Energy (Ha)" if not log_scale_in_y else "Absolute energy error (Ha)"
            )

        # ── Unified legend ────────────────────────────────────────────────
        # Remove per-panel auto-legends
        for ax_row in axes:
            for ax in ax_row:
                leg = ax.get_legend()
                if leg is not None:
                    leg.remove()

        # AVO encoding (linestyle)
        avo_handles = [
            Line2D([0], [0], color="grey", linestyle="-",  linewidth=1.2,
                   label="AVO = On"),
            Line2D([0], [0], color="grey", linestyle="--", linewidth=1.2,
                   label="AVO = Off"),
        ]
        # Seniority encoding (color + marker)
        sen_handles = []
        if has_seniority:
            for s in seniorities:
                c = SENIORITY_COLORS.get(s, CB_BLUE)
                m = SENIORITY_MARKERS.get(s, "o")
                sen_handles.append(
                    Line2D([0], [0], color=c, marker=m, markersize=5,
                           linestyle="None", label=f"Seniority {int(s)}")
                )
        # Reference line
        ref_label = "Chem. accuracy" if log_scale_in_y else "FCI GS"
        ref_color = "grey" if log_scale_in_y else "k"
        ref_ls    = "--"
        ref_lw    = 0.6 if log_scale_in_y else 0.9
        ref_handle = Line2D([0], [0], color=ref_color, linestyle=ref_ls,
                            linewidth=ref_lw, label=ref_label)

        # Total dimension reference line handle
        dim_handles = []
        if total_dimension is not None:
            dim_handles = [Line2D([0], [0], color='black', linestyle=':', linewidth=1.0,
                                  label='Full space dim.')]

        all_legend_handles = avo_handles + sen_handles + [ref_handle] + dim_handles
        all_legend_labels  = [h.get_label() for h in all_legend_handles]

        fig.legend(
            all_legend_handles, all_legend_labels,
            loc="lower center", bbox_to_anchor=(0.5, -0.02),
            ncol=min(len(all_legend_handles), 5), fontsize=8, frameon=False,
            handlelength=2.0, columnspacing=1.5,
        )

        ss_str = "split" if split_spins_value else "no-split"
        fig.suptitle(
            f"AVO effect by active space  (split_spins={split_spins_value})",
            fontsize=12, fontweight="bold",
        )
        plt.tight_layout(rect=[0, 0.06, 1, 0.96])

        if save_dir:
            fname = (
                f"avo_effect_by_active_space_{molecule_label}"
                f"_ss_{split_spins_value}.pdf"
            )
            fig.savefig(Path(save_dir) / fname, bbox_inches="tight")
        plt.show()


def plot_energy_vs_distance(
    df: pd.DataFrame,
    exact_energy_col: str = 'fci_ground_state_energy',
    calc_energy_col: str = 'ground_state_energy',
    distance_col: str = 'stretch_distance',
    param_cols: Optional[List[str]] = None,
    figsize: Tuple[int, int] = (7.0, 4.0),
    title: Optional[str] = None,
    show_legend: bool = True,
    legend_outside: bool = True,
    alpha: float = 0.85,
    marker_size: int = 35,
    save_path: Optional[str] = None,
    dpi: int = 300,
    connect_markers: bool = False,
    plot_exact: bool = True,
    relevant_independent_variables: Optional[list] = None
) -> plt.Figure:
    """
    Plot ground state energy vs stretch distance with exact and calculated energies.
    Legend is sorted so that split_spins=False entries are contiguous, followed by split_spins=True.
    """
    
    # Default parameter columns for grouping
    if param_cols is None:
        param_cols = ['max_seniority', 'lowest_mo_csf', 'highest_mo_csf']
    
    # Verify required columns exist
    required_cols = [distance_col, calc_energy_col]
    missing_cols = [col for col in required_cols if col not in df.columns]
    if missing_cols:
        raise ValueError(f"Missing required columns: {missing_cols}")
    
    # Check which parameter columns exist in the dataframe
    available_param_cols = [col for col in param_cols if col in df.columns]
    if not available_param_cols:
        print(f"Warning: None of the specified parameter columns {param_cols} found in dataframe.")
        print(f"Available columns: {df.columns.tolist()}")
        available_param_cols = ['default_group']
        df = df.copy()
        df['default_group'] = 'All Data'
    
    # Create figure and axis
    fig, ax = plt.subplots(figsize=figsize)
    
    # Plot exact FCI energy (solid green line) if requested and available
    if plot_exact and exact_energy_col in df.columns:
        # Get unique distance-energy pairs for exact energy
        exact_data = df[[distance_col, exact_energy_col]].drop_duplicates().sort_values(distance_col)
        ax.plot(
            exact_data[distance_col],
            exact_data[exact_energy_col],
            color='k',
            linewidth=1.2,
            linestyle='-',
            marker='o',
            markersize=5,
            markeredgewidth=0.3,
            markeredgecolor='k',
            label='Exact (FCI)',
            zorder=100
        )
    elif plot_exact:
        print(f"Warning: Exact energy column '{exact_energy_col}' not found in dataframe.")
    
    # Create parameter combination labels for grouping
    def create_param_label(row):
        """Create a label for parameter combination"""
        parts = []
        for col in available_param_cols:
            value = row.get(col, 'N/A')
            # Format the label based on column type
            if col == 'max_seniority':
                parts.append(f"MS={value}")
            elif col in ['lowest_mo_csf', 'highest_mo_csf']:
                parts.append(f"{col.replace('_mo_csf', '').upper()}={value}")
            elif col == 'split_spins':
                parts.append(f"SS={value}")
            elif col == 'enrich_samples':
                parts.append(f"ES={value}")
            elif col == 'avo':
                parts.append(f"AVO={value}")
            else:
                parts.append(f"{col}={value}")
        return ", ".join(parts)
    
    df = df.copy()
    df['param_label'] = df.apply(create_param_label, axis=1)
    
    # Create a sorting key that groups by split_spins and sorts by max_seniority within groups
    def sort_key(label):
        """Sort labels so split_spins=False comes first, then split_spins=True.
        Within each group, sort by max_seniority."""
        priority = 2  # Default for labels without split_spins
        if "SS=False" in label or "SS=false" in label:
            priority = 0
        elif "SS=True" in label or "SS=true" in label:
            priority = 1
        
        # Extract max_seniority for secondary sorting within each split_spins group
        ms_value = 999  # default high value
        if "MS=" in label:
            try:
                ms_str = label.split("MS=")[1].split(",")[0].strip()
                ms_value = int(ms_str)
            except:
                pass
        
        return (priority, ms_value, label)
    
    # Sort parameter labels
    sorted_labels = sorted(df['param_label'].unique(), key=sort_key)
    
    # Get unique parameter combinations
    param_groups = df.groupby('param_label')
    n_groups = len(param_groups)
    
    # Generate color palette
    colors = [_CB_CYCLE[i % len(_CB_CYCLE)] for i in range(n_groups)]
    
    # Create mapping of labels to colors and shapes (in sorted order)
    label_to_color = {label: colors[i] for i, label in enumerate(sorted_labels)}
    
    # Define marker shapes to cycle through
    marker_shapes = ['o', 's', '^', 'v', 'D', 'p', '*', 'h', '<', '>', 'P', 'X', 'd', '8']
    label_to_marker = {label: marker_shapes[i % len(marker_shapes)] for i, label in enumerate(sorted_labels)}
    
    # Plot calculated energies for each parameter combination IN SORTED ORDER
    for param_label in sorted_labels:
        if param_label not in param_groups.groups:
            continue
            
        group_df = param_groups.get_group(param_label)
        
        # Group by distance and calculate mean and std
        stats = group_df.groupby(distance_col)[calc_energy_col].agg(['mean', 'std', 'count']).reset_index()
        stats['std'] = stats['std'].fillna(0)  # Replace NaN std with 0 for single points
        
        # Get color and marker for this label
        color = label_to_color[param_label]
        marker = label_to_marker[param_label]
        
        # Plot with error bars
        ax.errorbar(
            stats[distance_col],
            stats['mean'],
            yerr=stats['std'],
            fmt='none',  # No connecting line
            color=color,
            ecolor=color,
            elinewidth=1.2,
            capsize=3,
            capthick=1.2,
            alpha=alpha,
            zorder=50
        )

        # Connect markers with dotted line if requested
        if connect_markers:
            ax.plot(
                stats[distance_col],
                stats['mean'],
                color=color,
                linestyle=':',
                linewidth=1.2,
                alpha=alpha,
                zorder=55  # slightly above error bars but below markers
            )
        
        # Plot markers separately for better control (no edges)
        ax.scatter(
            stats[distance_col],
            stats['mean'],
            color=color,
            marker=marker,
            s=marker_size,
            alpha=alpha,
            edgecolors='k',
            linewidths=0.3,
            label=param_label,
            zorder=60
        )
    
    # Customize plot
    ax.set_xlabel('Stretch distance (Å)')
    ax.set_ylabel('Energy (Ha)')
    
    if title is None:
        title = 'N₂ Ground State Energy vs Bond Stretch Distance'
    ax.set_title(title)
    
    # Configure legend
    if show_legend:
        if legend_outside:
            # Place legend outside plot area
            ax.legend(
                loc='best',
                fontsize=8,
                frameon=True,
                framealpha=0.85,
                edgecolor='none',
                handlelength=1.5,
                borderpad=0.4,
                labelspacing=0.3,
                markerscale=0.8
            )
        else:
            # Place legend inside plot area
            ax.legend(
                loc='best',
                fontsize=8,
                frameon=True,
                framealpha=0.85,
                edgecolor='none',
                handlelength=1.5,
                borderpad=0.4,
                labelspacing=0.3,
                markerscale=0.8
            )
    
    # Tight layout
    plt.tight_layout()
    
    # Save if path provided
    if save_path:
        from pathlib import Path as _P
        _sp = _P(save_path)
        fig.savefig(_sp.with_suffix('.pdf'), dpi=300, bbox_inches='tight')
        fig.savefig(_sp.with_suffix('.png'), dpi=300, bbox_inches='tight')
        print(f"Figure saved to: {save_path}")
    
    return fig



def plot_energy_vs_distance_QSENSE_vs_UCJ(
    df_qsense: pd.DataFrame,
    df_ucj: pd.DataFrame,
    param_cols_df_qsense: Optional[List[str]],
    param_cols_df_ucj: Optional[List[str]] ,
    figsize: Tuple[int, int],
    title: Optional[str],
    show_legend: bool,
    legend_outside: bool,
    alpha: float,
    marker_size: int,
    save_path: Optional[str],
    dpi: int,
    connect_markers: bool,
    relevant_independent_variables_qsense: list,
    relevant_independent_variables_ucj: list,
    exact_energy_col: str = 'fci_reference_energy',
    calc_energy_col: str = 'ground_state_energy',
    distance_col: str = 'stretch_distance'
) -> plt.Figure:
    """
    Compare QSENSE and UCJ results on the same plot.
    
    Visual encoding:
    - QSENSE: Filled markers, Solid lines (if connected)
    - UCJ: Open markers (hollow), Dashed lines (if connected)
    - Colors: Distinct colors for each parameter combination within each method.
      If split_spins is present, tries to keep families of colors but expands palette.
    """
    
    # Default parameter columns
    if param_cols_df_qsense is None:
        param_cols_df_qsense = ['max_seniority', 'lowest_mo_csf', 'highest_mo_csf', 'split_spins', 'avo']
    if param_cols_df_ucj is None:
        param_cols_df_ucj = ['reps', 'split_spins']
    
    # Verify required columns
    for df_name, df, cols in [('QSENSE', df_qsense, [distance_col, calc_energy_col]),
                               ('UCJ', df_ucj, [distance_col, calc_energy_col])]:
        missing = [c for c in cols if c not in df.columns]
        if missing:
            raise ValueError(f"Missing columns in {df_name}: {missing}")
    
    fig, ax = plt.subplots(figsize=figsize)
    
    # Plot exact FCI energy from QSENSE
    if exact_energy_col in df_qsense.columns:
        exact_data = df_qsense[[distance_col, exact_energy_col]].drop_duplicates().sort_values(distance_col)
        ax.plot(exact_data[distance_col], exact_data[exact_energy_col],
                color='k', linewidth=1.2, linestyle='-', marker='o', markersize=4,
                markeredgewidth=0.3, markeredgecolor='k',
                label='Exact (FCI)', zorder=100)
    
    def create_param_label(row, param_cols):
        """Create compact parameter label."""
        abbrev = {'max_seniority': 'MS', 'lowest_mo_csf': 'LOW', 'highest_mo_csf': 'HIGH',
                  'split_spins': 'SS', 'avo': 'AVO', 'reps': 'R', 'enrich_samples': 'ES'}
        parts = []
        for col in param_cols:
            val = row.get(col, 'N/A')
            # Format booleans nicely
            if isinstance(val, (bool, np.bool_)):
                val = str(val)
            parts.append(f"{abbrev.get(col, col)}={val}")
        return ", ".join(parts)
    

    def plot_dataset(df, param_cols, source_name, marker_style='filled'):
        avail_params = [c for c in param_cols if c in df.columns]
        if not avail_params:
            avail_params = ['default']
            df = df.copy()
            df['default'] = 'All'
        df = df.copy()
        df['param_label'] = df.apply(lambda r: create_param_label(r, avail_params), axis=1)
        unique_labels = sorted(df['param_label'].unique())
        n_labels = len(unique_labels)
        color_map = {label: _CB_CYCLE[i % len(_CB_CYCLE)] for i, label in enumerate(unique_labels)}
        markers = ['o', 's', 'D', '^', 'v', 'p', 'H', '*', 'X', '<', '>']
        marker_map = {label: markers[i % len(markers)] for i, label in enumerate(unique_labels)}
        param_groups = df.groupby('param_label')
        for label in unique_labels:
            if label not in param_groups.groups:
                continue
            group_df = param_groups.get_group(label)
            stats = group_df.groupby(distance_col)[calc_energy_col].agg(['mean', 'std']).reset_index()
            stats['std'].fillna(0, inplace=True)
            stats = stats.sort_values(distance_col)
            color = color_map[label]
            marker = marker_map[label]
            display_label = f"{source_name}: {label}"
            ax.errorbar(stats[distance_col], stats['mean'], yerr=stats['std'],
                       fmt='none', color=color, elinewidth=1.0, capsize=3,
                       alpha=alpha, zorder=50)
            if connect_markers:
                ls = '-' if marker_style == 'filled' else '--'
                ax.plot(stats[distance_col], stats['mean'], color=color,
                        linestyle=ls, linewidth=1.2, alpha=alpha * 0.8, zorder=55)
            if marker_style == 'filled':
                ax.scatter(stats[distance_col], stats['mean'], color=color, marker=marker,
                           s=marker_size, edgecolors='k', linewidths=0.3, alpha=alpha,
                           label=display_label, zorder=60)
            else:
                ax.scatter(stats[distance_col], stats['mean'], facecolors='white',
                           edgecolors=color, marker=marker, s=marker_size, linewidths=1.0,
                           alpha=alpha, label=display_label, zorder=60)
        return avail_params, color_map

    # Plotting
    plot_dataset(df_qsense, param_cols_df_qsense, 'QSENSE', 'filled')
    plot_dataset(df_ucj, param_cols_df_ucj, 'UCJ', 'open')

    # Styling
    ax.set_xlabel('Stretch distance (Å)')
    ax.set_ylabel('Energy (Ha)')
    ax.set_title(title or 'N₂ ground state energy: QSENSE vs UCJ')

    # Legend
    if show_legend:
        ax.legend(
            loc='best', fontsize=8, frameon=True, framealpha=0.85,
            edgecolor='none', handlelength=1.5, borderpad=0.4,
            labelspacing=0.3, markerscale=0.8,
        )

    plt.tight_layout()
    if save_path:
        from pathlib import Path as _P
        _sp = _P(save_path)
        fig.savefig(_sp.with_suffix('.pdf'), dpi=300, bbox_inches='tight')
        fig.savefig(_sp.with_suffix('.png'), dpi=300, bbox_inches='tight')
        print(f"Saved: {save_path}")
    plt.close(fig)
    return fig




def plot_method_comparison_generic(
    csf_no_avo, 
    csf_yes_avo=None, 
    ucj=None, 
    reference_energy=None, 
    title='Comparison: Our Method vs UCJ',
    segregate_us_by=None,
    HCI=None,
    y_axis="both",
    hci_eps=None,
):
    """
    Create a comparison plot of CSF-based methods vs UCJ (formerly SQD) and optionally HCI.
    y_axis: 'shots', 'dim', or 'both' (default: 'both')
    Only one legend box is shown, outside the plotting area.
    Uses Wong (2011) colorblind-safe palette constants.
    HCI: optional dataframe with columns ['stretch_distance', 'num_sds', 'energy']
    If reference_energy is None, plots are made without the chemical accuracy line or error bars to reference.
    When csf_yes_avo is None, CSF series are split by adaptive_sampling_scorer and coloured
    with two separate palettes (green and orange).
    """
    chemical_accuracy = 0.0016  # 1 kcal/mol in Hartree

    # Handle optional dataframes
    if ucj is not None:
        if 'SDs_final' in ucj.columns and 'SDs final' not in ucj.columns:
            ucj = ucj.rename(columns={'SDs_final': 'SDs final'})
        ucj_numeric_cols = ['E', 'SDs final', 'shots', 'reps']
        for col in ucj_numeric_cols:
            if col in ucj.columns:
                ucj[col] = pd.to_numeric(ucj[col], errors='coerce')

    if segregate_us_by is None:
        segregate_us_by = []

    # Determine which axes to plot
    plot_dim = y_axis in ["dim", "both"]
    plot_shots = y_axis in ["shots", "both"]
    nrows = (1 if plot_dim else 0) + (1 if plot_shots else 0)
    if nrows == 0:
        raise ValueError("y_axis must be one of 'shots', 'dim', or 'both'")

    fig, axes = plt.subplots(nrows, 2, figsize=(7.0, 3.2 * nrows))
    if nrows == 1:
        axes = np.expand_dims(axes, axis=0)
    fig.suptitle(title, y=0.995)

    # Color palettes — single Wong colours for each method family
    csf_palette = CB_GREEN
    csf_avo_palette = CB_VERMIL
    ucj_palette = CB_BLUE
    hci_palette = CB_PURPLE
    hci_marker = 'D'

    # Ordered palette pool for per-scorer colouring (when AVO is inactive)
    CSF_SCORER_PALETTES = [CB_GREEN, CB_ORANGE, CB_PURPLE, CB_SKY]

    # When AVO is not active and the dataframe carries multiple adaptive_sampling_scorer
    # values, each scorer gets its own palette from CSF_SCORER_PALETTES.
    avo_is_active = csf_yes_avo is not None
    use_dual_csf_palettes = (
        not avo_is_active
        and csf_no_avo is not None
        and not csf_no_avo.empty
        and 'adaptive_sampling_scorer' in csf_no_avo.columns
        and csf_no_avo['adaptive_sampling_scorer'].nunique() > 1
    )

    # For legend deduplication
    legend_entries = {}

    def _group_key_to_color_key(group_keys):
        # If group_keys is a tuple of length 1, flatten it
        if isinstance(group_keys, tuple) and len(group_keys) == 1:
            return group_keys[0]
        return group_keys

    for idx, split_spins in enumerate([True, False]):
        ax_dim = axes[0, idx] if plot_dim else None
        ax_shots = axes[1, idx] if plot_shots and nrows == 2 else (axes[0, idx] if plot_shots and nrows == 1 and not plot_dim else None)

        if ax_dim:
            ax_dim.set_title(f"Split spins = {split_spins}")
            ax_dim.set_xlabel("Final problem size (total SDs)")
            ax_dim.set_ylabel("Abs. energy error (Ha)" if reference_energy is not None else "Energy (Ha)")
        if ax_shots:
            ax_shots.set_title(f"Split spins = {split_spins}")
            ax_shots.set_xlabel("Shots")
            ax_shots.set_ylabel("Abs. energy error (Ha)" if reference_energy is not None else "Energy (Ha)")

        sd_col = 'Total SDs (post-split-spins)' if split_spins else 'Total SDs (pre-split-spins)'

        def plot_csf_variant(df, label_prefix, marker, palette, dashed=False, seg_override=None):
            _seg = seg_override if seg_override is not None else segregate_us_by
            if df is None or df.empty:
                return []
            df_subset = df[df['split_spins'] == split_spins]
            if df_subset.empty:
                return []
            if _seg:
                groups = df_subset.groupby(_seg)
                color_keys = [ _group_key_to_color_key(k) for k in groups.groups.keys() ]
                color_map = create_color_mapping(color_keys, palette)
            else:
                groups = [('All', df_subset)]
                color_map = {"All": palette}
            plotted_averaged_cols = set()
            for i, (group_keys, group_df) in enumerate(groups):
                if _seg:
                    if len(_seg) == 1:
                        group_label = f"{_seg[0]}={group_keys if not isinstance(group_keys, tuple) else group_keys[0]}"
                    else:
                        group_label = ", ".join([f"{k}={v}" for k, v in zip(_seg, group_keys)])
                    full_label = f"{label_prefix} ({group_label})"
                else:
                    full_label = label_prefix
                varying_cols = [c for c in group_df.columns if group_df[c].nunique() > 1 and c not in ['shots', 'calculated_ground_state_energy', 'stderr', 'stdout', 'execution_time', 'returncode', 'status', 'energy_error', 'abs_energy_error', 'within_chemical_accuracy', sd_col, 'full info SDs', 'unique single-spin SDs']]
                if varying_cols:
                    plotted_averaged_cols.update(varying_cols)
                us_grouped = group_df.groupby("shots").agg({
                    sd_col: 'mean',
                    'calculated_ground_state_energy': ['mean', 'std']
                }).reset_index()
                shots = us_grouped['shots']
                sd_vals = us_grouped[sd_col]
                energy_mean = us_grouped[('calculated_ground_state_energy', 'mean')]
                energy_std = us_grouped[('calculated_ground_state_energy', 'std')]
                color_key = _group_key_to_color_key(group_keys)
                c = color_map[color_key] if segregate_us_by else color_map["All"]
                line_style = '--' if dashed else '-'
                for ax, x, xlab in zip([ax_dim, ax_shots], [sd_vals, shots], ["dim", "shots"]):
                    if ax is not None:
                        if reference_energy is not None:
                            handle = ax.errorbar(
                                x, abs(energy_mean - reference_energy), yerr=energy_std,
                                fmt=marker + line_style, markersize=3, linewidth=1.2, capsize=3,
                                label=full_label, color=c, alpha=0.85
                            )
                        else:
                            handle = ax.errorbar(
                                x, energy_mean, yerr=energy_std,
                                fmt=marker + line_style, markersize=3, linewidth=1.2, capsize=3,
                                label=full_label, color=c, alpha=0.85
                            )
                        legend_entries[full_label] = handle
            return list(plotted_averaged_cols)

        # Plot CSF (no-AVO): use per-scorer palettes when multiple scorers are present
        if use_dual_csf_palettes:
            scorer_values = sorted(csf_no_avo['adaptive_sampling_scorer'].dropna().unique())
            for scorer_val, palette in zip(scorer_values, CSF_SCORER_PALETTES):
                scorer_df = csf_no_avo[csf_no_avo['adaptive_sampling_scorer'] == scorer_val]
                # Exclude 'adaptive_sampling_scorer' (already split per scorer) and any
                # columns that are all-NaN or non-varying for this scorer's data,
                # so that uniform (non-adaptive) rows are not silently dropped by groupby.
                effective_seg = [
                    c for c in segregate_us_by
                    if c != 'adaptive_sampling_scorer'
                    and c in scorer_df.columns
                    and scorer_df[c].notna().any()
                    and scorer_df[c].nunique() > 1
                ]
                plot_csf_variant(scorer_df, f'CSF [{scorer_val}]', 'o', palette, seg_override=effective_seg)
        else:
            plot_csf_variant(csf_no_avo, 'CSF', 'o', csf_palette)

        plot_csf_variant(csf_yes_avo, 'CSF+AVO', '^', csf_avo_palette)

        if ucj is not None:
            ucj_sub = ucj[ucj['split_spins'] == split_spins]
            if not ucj_sub.empty:
                ucj_grouped = ucj_sub.groupby(['shots', "reps"]).agg({
                    'E': ['mean', 'std'],
                    'SDs final': 'mean'
                }).reset_index()
                color_keys_ucj = list(ucj_grouped['reps'].unique())
                color_map_ucj = create_color_mapping(color_keys_ucj, ucj_palette)
                for reps in ucj_grouped['reps'].unique():
                    rep_subset = ucj_grouped[ucj_grouped['reps'] == reps]
                    shots = rep_subset['shots']
                    if isinstance(rep_subset.columns, pd.MultiIndex):
                        sd_vals = rep_subset[('SDs final', 'mean')]
                        energy_mean = rep_subset[('E', 'mean')]
                        energy_std = rep_subset[('E', 'std')]
                    else:
                        sd_vals = rep_subset['SDs final']['mean']
                        energy_mean = rep_subset['E']['mean']
                        energy_std = rep_subset['E']['std']
                    c_ucj = color_map_ucj[reps]
                    for ax, x, xlab in zip([ax_dim, ax_shots], [sd_vals, shots], ["dim", "shots"]):
                        if ax is not None:
                            if reference_energy is not None:
                                handle = ax.errorbar(
                                    x, abs(energy_mean - reference_energy), yerr=energy_std,
                                    fmt='s--', markersize=3, linewidth=1.2, capsize=3,  
                                    label=f'UCJ (reps={reps})', alpha=0.85, color=c_ucj
                                )
                            else:
                                handle = ax.errorbar(
                                    x, energy_mean, yerr=energy_std,
                                    fmt='s--', markersize=3, linewidth=1.2, capsize=3,  
                                    label=f'UCJ (reps={reps})', alpha=0.85, color=c_ucj
                                )
                            legend_entries[f'UCJ (reps={reps})'] = handle

        # Only plot HCI if y_axis includes 'dim'
        if HCI is not None and plot_dim:
            # HCI should have columns: ['stretch_distance', 'num_sds', 'energy']
            hci_df = HCI[HCI['split_spins'] == split_spins] if 'split_spins' in HCI.columns else HCI
            if not hci_df.empty:
                color_keys_hci = list(hci_df['stretch_distance'].unique())
                color_map_hci = create_color_mapping(color_keys_hci, hci_palette)
                for stretch in hci_df['stretch_distance'].unique():
                    hci_stretch = hci_df[hci_df['stretch_distance'] == stretch]
                    c_hci = color_map_hci[stretch]
                    hci_lbl = f'HCI ({stretch}A, ε={hci_eps:.0e})' if hci_eps is not None else f'HCI ({stretch}A)'
                    if ax_dim is not None:
                        if reference_energy is not None:
                            handle = ax_dim.plot(
                                hci_stretch['num_sds'], abs(hci_stretch['energy'] - reference_energy),
                                marker=hci_marker, linestyle=':', markersize=3, linewidth=1.2, alpha=0.85, color=c_hci,
                                label=hci_lbl
                            )
                        else:
                            handle = ax_dim.plot(
                                hci_stretch['num_sds'], hci_stretch['energy'],
                                marker=hci_marker, linestyle=':', markersize=3, linewidth=1.2, alpha=0.85, color=c_hci,
                                label=hci_lbl
                            )
                        legend_entries[hci_lbl] = handle[0]

        for ax in [ax for ax in [ax_dim, ax_shots] if ax is not None]:
            if reference_energy is not None:
                ax.axhline(y=chemical_accuracy, color='grey', linestyle='--', linewidth=0.6, label='Chem. accuracy', zorder=1)
            ax.set_xscale('log')

    # Only one legend, outside the plot, no duplicates
    handles, labels = [], []
    for label, handle in legend_entries.items():
        if label not in labels:
            handles.append(handle)
            labels.append(label)
    if handles:
        fig.legend(handles, labels, loc='lower center', bbox_to_anchor=(0.5, -0.06),
                   ncol=min(len(handles), 5), fontsize=8, frameon=False,
                   handlelength=2.0, columnspacing=1.5)

    plt.tight_layout()
    return fig, axes



def extract_stretch_from_filename(filename):
    """Extract stretch distance as float from filename like 'n2_1_24_ccpvdz_10o10e_FCIDUMP'"""
    match = re.search(r'n2_(\d+)_(\d+)_', filename)
    if match:
        return float(f"{match.group(1)}.{match.group(2)}")
    return None

def generate_hci_dataframe(
    hamiltonian_dir,
    occs=(5, 5),
    eps=5e-4
) -> pd.DataFrame:
    """
    Generate a DataFrame containing HCI energy trajectories for all FCIDUMP files in a directory.

    Parameters
    ----------
    hamiltonian_dir : Path or str
        Directory containing FCIDUMP files for different geometries.
    occs : tuple
        (alpha, beta) occupation numbers. Default is (5, 5) for N2 10e.
    eps : float
        HCI epsilon threshold for determinant selection.
    verbose : bool
        If True, print progress and summary.

    Returns
    -------
    pd.DataFrame
        DataFrame with columns: ['stretch_distance', 'num_sds', 'energy']
        Each row is one HCI iteration for one geometry.
    """
    import pyci
    from pathlib import Path
    import re
    import numpy as np
    import pandas as pd

    hamiltonian_dir = Path(hamiltonian_dir)
    fcidump_files = sorted(hamiltonian_dir.glob("*_FCIDUMP"))
    all_rows = []
    for i, path in enumerate(fcidump_files):
        # Extract stretch distance from filename
        stretch = extract_stretch_from_filename(path.name)
        ham = pyci.hamiltonian(str(path))
        wfn_hci = pyci.fullci_wfn(ham.nbasis, *occs)
        wfn_hci.add_hartreefock_det()
        dets_added = 1
        op = pyci.sparse_op(ham, wfn_hci)
        e_vals, e_vecs = op.solve(n=1, tol=1.0e-9)
        sizes = [1]
        hci_energies = [e_vals[0]]
        # Run HCI iterations
        niter = 0
        while dets_added:
            dets_added = pyci.add_hci(ham, wfn_hci, e_vecs[0], eps=eps) 
            op.update(ham, wfn_hci)
            e_vals, e_vecs = op.solve(n=1, tol=1.0e-9)
            niter += 1
            sizes.append(len(wfn_hci))
            hci_energies.append(e_vals[0])
        for num_sds, energy in zip(sizes, hci_energies):
            all_rows.append({
                'stretch_distance': stretch,
                'num_sds': num_sds,
                'energy': energy
            })
    df_hci = pd.DataFrame(all_rows)
    return df_hci


def generate_hci_convergence_dataframe(
    hamiltonian_dir,
    occs=(5, 5),
    eps_list=(1e-2, 1e-3, 1e-4, 1e-5),
) -> pd.DataFrame:
    """
    Run HCI to convergence at each threshold in eps_list and return only the
    converged (final-iteration) subspace dimension and energy for each —
    i.e. one point per eps, not the full per-iteration trajectory.

    Assumes hamiltonian_dir contains a single FCIDUMP file (single geometry);
    use generate_hci_dataframe directly for multi-geometry directories.

    Parameters
    ----------
    hamiltonian_dir : Path or str
        Directory containing exactly one FCIDUMP file.
    occs : tuple
        (alpha, beta) occupation numbers.
    eps_list : sequence of float
        HCI epsilon thresholds to sweep.

    Returns
    -------
    pd.DataFrame
        Columns: ['eps', 'num_sds', 'energy'], one row per eps, sorted by
        descending eps (ascending num_sds) so consecutive rows trace out a
        dimension-vs-eps convergence curve.
    """
    rows = []
    for eps in eps_list:
        traj = generate_hci_dataframe(hamiltonian_dir, occs=occs, eps=eps)
        n_geometries = traj["stretch_distance"].nunique(dropna=False)
        assert n_geometries == 1, (
            f"generate_hci_convergence_dataframe expects a single-geometry "
            f"hamiltonian_dir, found {n_geometries} in {hamiltonian_dir}"
        )
        converged = traj.loc[traj["num_sds"].idxmax()]
        rows.append({
            "eps": eps,
            "num_sds": converged["num_sds"],
            "energy": converged["energy"],
        })
    return pd.DataFrame(rows).sort_values("eps", ascending=False).reset_index(drop=True)

