import re
import ast, os, json, sys
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from scipy import stats
import numpy as np
import matplotlib.ticker as ticker
from itertools import combinations
from colour_palettes import (
    red_cmap, blue_cmap, green_cmap, orange_cmap, 
    purple_pink_cmap, greenish_yellow_cmap,
    create_color_mapping as cp_create_color_mapping
)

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
    return df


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
    
    Parameters
    ----------
    num_boolean_vars : int, optional
        Number of boolean variables being plotted (default: 1)
        - 1: Returns red and blue palettes for single boolean variable
        - 2: Returns blue, red, green, and purple_pink for 2x2 boolean combinations
    
    Returns
    -------
    dict or tuple
        If num_boolean_vars == 1: (palette_true, palette_false)
        If num_boolean_vars == 2: dict with keys for each combination:
            - 'true_true': palette for both True
            - 'true_false': palette for first True, second False
            - 'false_true': palette for first False, second True
            - 'false_false': palette for both False
    """
    if num_boolean_vars == 1:
        # For single boolean variable: red (True) and blue (False)
        return (red_cmap, blue_cmap)
    else:
        # For two boolean variables: 4 distinct palettes
        # Mapping: first_boolean=avo, second_boolean=split_spins
        return {
            'true_true': purple_pink_cmap,    # avo=True, split_spins=True
            'true_false': red_cmap,           # avo=True, split_spins=False
            'false_true': green_cmap,         # avo=False, split_spins=True
            'false_false': blue_cmap          # avo=False, split_spins=False
        }


def create_color_mapping(categories, palette):
    """
    Create a color mapping from categories to colors using a palette.
    
    Parameters
    ----------
    categories : list
        List of category values to map to colors
    palette : colormap, dict, or callable
        - If colormap: colors are sampled from the colormap
        - If dict: direct mapping from categories to colors
        - If callable: function that takes categories and returns color mapping dict
    
    Returns
    -------
    dict
        Mapping from categories to color values
    """
    if callable(palette) and not hasattr(palette, 'N'):
        # It's a function, call it with categories
        return palette(categories)
    elif isinstance(palette, dict):
        # It's already a dictionary mapping
        return palette
    else:
        # It's a colormap
        colors = palette(np.linspace(0, 1, len(categories)))
        return {cat: color for cat, color in zip(categories, colors)}


def get_color_and_marker_for_avo(avo_value, base_color, marker_true='o', marker_false='s', marker_alpha=1.0):
    """
    Get color and marker based on boolean value (e.g., AVO).
    
    Parameters
    ----------
    avo_value : bool or None
        The boolean parameter value
    base_color : color
        The base color (not modified)
    marker_true : str, optional
        Marker style for True value (default: 'o')
    marker_false : str, optional
        Marker style for False value (default: 's')
    marker_alpha : float, optional
        Transparency level for the marker (default: 1.0)
    Returns
    -------
    tuple
        (color, marker, alpha) - color, marker style, and transparency
    """
    if avo_value is None:
        return base_color, 'o', marker_alpha
    elif avo_value:
        # True: use base color with circle marker
        return base_color, marker_true, marker_alpha
    else:
        # False: use base color with square marker
        return base_color, marker_false, marker_alpha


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

def plot_energy_vs_shots_and_seniority(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, chemical_accuracy, 
                                       log_scale_in_x=True, log_scale_in_y=False, segregate_by_enrich_samples=True, 
                                       segregate_by_seniority=True,
                                       segregate_by_avo=False, marker_alpha=1.0):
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
    
    # First, collect all unique active spaces for consistent color mapping
    all_active_spaces = list(dfs_just_no_pairs_false_only_numerical_cols.groupby(
        ["lowest_mo_csf", "highest_mo_csf"]).groups.keys())
    
    # Create color maps based on whether we're segregating by AVO
    if segregate_by_avo and "avo" in dfs_just_no_pairs_false_only_numerical_cols.columns:
        # Get palettes for single boolean variable (AVO only)
        palette_true, palette_false = get_color_palettes(num_boolean_vars=1)
        color_map_avo_true = create_color_mapping(all_active_spaces, palette_true)
        color_map_avo_false = create_color_mapping(all_active_spaces, palette_false)
        color_map_avo_default = None  # Not used in this case
    else:
        # Use custom blue palette when not segregating by AVO (single consistent color scheme)
        from colour_palettes import blue_cmap
        color_map_avo_default = create_color_mapping(all_active_spaces, blue_cmap)
        color_map_avo_true = None
        color_map_avo_false = None
    
    # Create one figure per split_spins value
    for split_spins_value, df_split in dfs_just_no_pairs_false_only_numerical_cols.groupby("split_spins"):
        # Determine subplot layout based on segregation settings
        if segregate_by_seniority and 'max_seniority' in df_split.columns:
            # Original behavior: segregate by seniority
            if segregate_by_enrich_samples:
                fig, axes = plt.subplots(4, 2, figsize=(22, 29))
            else:
                fig, axes = plt.subplots(2, 2, figsize=(15, 12))
            title = f'Energy vs Shots (Split Spins: {split_spins_value})'
            fig.suptitle(title, fontsize=18, fontweight='bold', y=0.98)
            
            group_keys = ["max_seniority", "enrich_samples"] if segregate_by_enrich_samples else ["max_seniority"]
            flag_1 = 0 
            flag_2 = 0
            
            for df_name, df in df_split.groupby(group_keys):
                max_seniority = df_name[0] if segregate_by_enrich_samples else df_name[0]
                enrich_samples = df_name[1] if segregate_by_enrich_samples else None
            
                ax = axes[max_seniority // 2, int(enrich_samples)] if segregate_by_enrich_samples else axes[flag_2, flag_1]
                flag_1 = (flag_1 + 1) % 2
                flag_2 = (flag_2 + 1) % 2 if flag_1 == 0 else flag_2

                _plot_shots_subplot(ax, df, all_active_spaces, segregate_by_avo, 
                                  color_map_avo_true, color_map_avo_false, color_map_avo_default,
                                  log_scale_in_y, reference_energy, chemical_accuracy, log_scale_in_x,
                                  dfs_just_no_pairs_false_only_numerical_cols)
                
                # Formatting specific to seniority segregation
                if segregate_by_enrich_samples:
                    ax.set_title(f'Max Seniority: {max_seniority}, Complete CSFs in post-processing: {enrich_samples}', fontsize=16, fontweight='bold')
                else:
                    ax.set_title(f'Max Seniority: {max_seniority}', fontsize=16, fontweight='bold')
                ax.legend(loc='best', framealpha=0.9)
                ax.grid(True, alpha=0.3, linestyle='--')
        else:
            # New behavior: don't segregate by seniority (like plot_energy_vs_shots)
            fig, axes = plt.subplots(1, 2, figsize=(20, 7)) if segregate_by_enrich_samples else plt.subplots(1, 1, figsize=(10, 7))
            title = f'Energy vs Shots (Split Spins: {split_spins_value})'
            fig.suptitle(title, fontsize=18, fontweight='bold')
            
            if segregate_by_enrich_samples:
                for idx, enrich_value in enumerate([True, False]):
                    ax = axes[idx]
                    df = df_split[df_split["enrich_samples"] == enrich_value]
                    
                    _plot_shots_subplot(ax, df, all_active_spaces, segregate_by_avo, 
                                      color_map_avo_true, color_map_avo_false, color_map_avo_default,
                                      log_scale_in_y, reference_energy, chemical_accuracy, log_scale_in_x,
                                      dfs_just_no_pairs_false_only_numerical_cols, marker_alpha=marker_alpha)
                    
                    ax.set_title(f'Complete CSFs in post-processing: {enrich_value}', fontsize=16, fontweight='bold')
                    ax.legend(loc='best', framealpha=0.9)
                    ax.grid(True, alpha=0.3, linestyle='--')
            else:
                ax = axes if isinstance(axes, plt.Axes) else axes[0]
                
                _plot_shots_subplot(ax, df_split, all_active_spaces, segregate_by_avo, 
                                  color_map_avo_true, color_map_avo_false, color_map_avo_default,
                                  log_scale_in_y, reference_energy, chemical_accuracy, log_scale_in_x,
                                  dfs_just_no_pairs_false_only_numerical_cols, marker_alpha=marker_alpha)
                
                ax.legend(loc='best', framealpha=0.9)
                ax.grid(True, alpha=0.3, linestyle='--')

        plt.tight_layout(rect=[0, 0, 1, 0.96]) 
        plt.show()


def _plot_shots_subplot(ax, df, all_active_spaces, segregate_by_avo, 
                       color_map_avo_true, color_map_avo_false, color_map_avo_default,
                       log_scale_in_y, reference_energy, chemical_accuracy, log_scale_in_x,
                       dfs_just_no_pairs_false_only_numerical_cols, marker_alpha=1.0):
    """Helper function to plot a single subplot for energy vs shots."""
    # Determine grouping based on whether we're segregating by avo
    if segregate_by_avo and "avo" in df.columns:
        group_keys_inner = ["lowest_mo_csf", "highest_mo_csf", "avo"]
    else:
        group_keys_inner = ["lowest_mo_csf", "highest_mo_csf"]

    # Sort groups so AVO=True appears first in legend
    grouped = df.groupby(group_keys_inner)
    if segregate_by_avo and "avo" in df.columns:
        sorted_groups = sorted(grouped, key=lambda x: (not x[0][2], x[0][0], x[0][1]))  # Sort by AVO desc, then active space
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
            "energy_error": ["mean", "std"],
            "Total SDs (post-split-spins)": "mean",
            "Total SDs (pre-split-spins)": "mean",
        })
        
        # Build label and get color/marker
        # Select the appropriate color map based on AVO value
        if segregate_by_avo and avo_value is not None:
            if avo_value:
                base_color = color_map_avo_true[active_space]
            else:
                base_color = color_map_avo_false[active_space]
            label = f'Active Space MOs [{active_space[0]}, {active_space[1]}], AVO: {avo_value}'
            color, marker, alpha = get_color_and_marker_for_avo(avo_value, base_color, marker_alpha=marker_alpha)
        else:
            base_color = color_map_avo_default[active_space]
            label = f'Active Space MOs [{active_space[0]}, {active_space[1]}]'
            color, marker, alpha = base_color, 'o', marker_alpha
        
        # Dotted line with transparency
        ax.errorbar(aggregated_df.index, 
                aggregated_df['calculated_ground_state_energy']['mean'] if not log_scale_in_y else abs(aggregated_df['calculated_ground_state_energy']['mean'] - reference_energy), 
                yerr=aggregated_df['calculated_ground_state_energy']['std'], 
                fmt=':', marker=marker, markersize=10, capsize=5, 
                alpha=alpha, linewidth=1.5,
                label=label, color=color)
    
    ax.set_xscale('log') if log_scale_in_x else ax.set_xscale('linear')
    ax.set_yscale('log') if log_scale_in_y else ax.set_yscale('linear')

    # Plot reference energy line
    if not log_scale_in_y:
        ax.axhline(y=reference_energy, color='red', linestyle='--', linewidth=2, label='Exact Energy', zorder=1)
        # Get the x-axis limits after plotting to extend fill_between across entire plot
        xlim = ax.get_xlim()
        ax.fill_between([xlim[0], xlim[1]], 
                    [reference_energy] * 2, 
                    [reference_energy + chemical_accuracy] * 2, 
                    color='green', alpha=0.2, label='Chemical Accuracy', zorder=0)
        ax.set_xlim(xlim)
    else:
        ax.axhline(y=chemical_accuracy, color='red', linestyle='--', linewidth=2, label='Chemical Accuracy', zorder=1)
    
    # Set consistent y-limits across all plots
    y_limits = calculate_y_limits(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, chemical_accuracy, log_scale_in_y, include_avo=segregate_by_avo)
    ax.set_ylim(y_limits)
    
    # Formatting
    ax.set_xlabel('Shots', fontsize=15, fontweight='bold')
    ax.set_ylabel('Calculated Ground State Energy (Hartree)' if not log_scale_in_y else 'Absolute Energy Error (Hartree)', fontsize=15, fontweight='bold')


def plot_energy_vs_num_sds(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, chemical_accuracy, 
                           log_scale_in_x=True, log_scale_in_y=False, group_by_shots=False, 
                           segregate_by_avo=False, segregate_by_csf_pp=False, segregate_by_active_space=False,
                           segregate_by_max_seniority=False, marker_alpha=0.7, marker_size=10):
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
    
    # Create color maps based on number of boolean variables
    if num_boolean_vars == 2:
        # Get palettes for 2 boolean variables (AVO and CSF post-processing)
        palettes = get_color_palettes(num_boolean_vars=2)
        color_map_avo_true_csf_true = create_color_mapping(all_active_spaces, palettes['true_true'])
        color_map_avo_true_csf_false = create_color_mapping(all_active_spaces, palettes['true_false'])
        color_map_avo_false_csf_true = create_color_mapping(all_active_spaces, palettes['false_true'])
        color_map_avo_false_csf_false = create_color_mapping(all_active_spaces, palettes['false_false'])
        color_map_avo_default = None
        color_map_avo_true = None
        color_map_avo_false = None
    elif num_boolean_vars == 1:
        # Get palettes for single boolean variable
        palette_true, palette_false = get_color_palettes(num_boolean_vars=1)
        color_map_avo_true = create_color_mapping(all_active_spaces, palette_true)
        color_map_avo_false = create_color_mapping(all_active_spaces, palette_false)
        color_map_avo_default = None
        color_map_avo_true_csf_true = None
        color_map_avo_true_csf_false = None
        color_map_avo_false_csf_true = None
        color_map_avo_false_csf_false = None
    else:
        # Use custom blue palette when not segregating (single consistent color scheme)
        from colour_palettes import blue_cmap
        color_map_avo_default = create_color_mapping(all_active_spaces, blue_cmap)
        color_map_avo_true = None
        color_map_avo_false = None
        color_map_avo_true_csf_true = None
        color_map_avo_true_csf_false = None
        color_map_avo_false_csf_true = None
        color_map_avo_false_csf_false = None

    # Create color map for max_seniority if segregating by it
    if has_max_seniority:
        import matplotlib.cm as cm
        import matplotlib.colors as mcolors
        # Use a colormap for max_seniority values
        cmap = cm.get_cmap('viridis', len(all_max_seniority_values))
        color_map_max_seniority = {val: mcolors.to_hex(cmap(i)) for i, val in enumerate(all_max_seniority_values)}
        # Also create distinct markers for max_seniority
        marker_styles = ['o', 's', '^', 'D', 'v', '<', '>', 'p', '*', 'h']
        marker_map_max_seniority = {val: marker_styles[i % len(marker_styles)] for i, val in enumerate(all_max_seniority_values)}
    else:
        color_map_max_seniority = None
        marker_map_max_seniority = None

    # Calculate global y-limits across all data
    y_limits = calculate_y_limits(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, chemical_accuracy, log_scale_in_y, include_avo=segregate_by_avo)
    
    # Create one figure per split_spins value (not segregating by active space at figure level)
    for split_spins_value, df_split in dfs_just_no_pairs_false_only_numerical_cols.groupby("split_spins"):
        # Determine subplot layout based on segregate_by_csf_pp
        if segregate_by_csf_pp:
            # When segregating by CSF PP, use single subplot and different colors for enrich_samples
            fig, ax = plt.subplots(1, 1, figsize=(10, 7))
            axes_list = [ax]
            enrich_values = [None]  # Process all data together
        else:
            # When not segregating by CSF PP, create separate subplots for each enrich_samples
            fig, axes = plt.subplots(1, 2, figsize=(20, 7))
            axes_list = axes
            enrich_values = [True, False]
        
        title = f'Energy vs Num Unique SDs Sampled (Split Spins: {split_spins_value})'
        fig.suptitle(title, fontsize=18, fontweight='bold')
    
        # Create subplot for each enrich_samples value (or single plot for all)
        for idx, enrich_value in enumerate(enrich_values):
            ax = axes_list[idx] if len(axes_list) > 1 else axes_list[0]
            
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
                        "energy_error": ["mean", "std"],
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
                        "energy_error": ["mean", "std"]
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
                    else:
                        # No boolean segregation - just by active space
                        base_color = color_map_avo_default[active_space]
                        color, marker, alpha = base_color, 'o', marker_alpha
                else:
                    # Not segregating by active space - use single color based on boolean vars
                    if num_boolean_vars == 2:
                        # Both AVO and CSF post-processing - pick first color from appropriate palette
                        if avo_value and csf_pp_value:
                            palettes = get_color_palettes(num_boolean_vars=2)
                            base_color = palettes['true_true'](0.5)
                            marker = get_marker_for_two_booleans(True, True)
                        elif avo_value and not csf_pp_value:
                            palettes = get_color_palettes(num_boolean_vars=2)
                            base_color = palettes['true_false'](0.5)
                            marker = get_marker_for_two_booleans(True, False)
                        elif not avo_value and csf_pp_value:
                            palettes = get_color_palettes(num_boolean_vars=2)
                            base_color = palettes['false_true'](0.5)
                            marker = get_marker_for_two_booleans(False, True)
                        else:
                            palettes = get_color_palettes(num_boolean_vars=2)
                            base_color = palettes['false_false'](0.5)
                            marker = get_marker_for_two_booleans(False, False)
                        if avo_value is not None:
                            label_parts.append(f'AVO: {avo_value}')
                        if csf_pp_value is not None:
                            label_parts.append(f'CSF PP: {csf_pp_value}')
                        color, alpha = base_color, marker_alpha
                    elif num_boolean_vars == 1:
                        # Single boolean variable
                        bool_value = avo_value if avo_value is not None else csf_pp_value
                        palette_true, palette_false = get_color_palettes(num_boolean_vars=1)
                        base_color = palette_true(0.5) if bool_value else palette_false(0.5)
                        label_name = 'AVO' if avo_value is not None else 'CSF PP'
                        label_parts.append(f'{label_name}: {bool_value}')
                        marker = 'o' if bool_value else 's'
                        color, alpha = base_color, marker_alpha
                    else:
                        # No segregation - use single blue color
                        from colour_palettes import blue_cmap
                        base_color = blue_cmap(0.5)
                        color, marker, alpha = base_color, 'o', marker_alpha
                
                # Override color and marker if segregating by max_seniority
                if has_max_seniority and max_seniority_value is not None:
                    color = color_map_max_seniority[max_seniority_value]
                    marker = marker_map_max_seniority[max_seniority_value]
                    label_parts.append(f'Max Seniority: {max_seniority_value}')
                
                label = ', '.join(label_parts)
                
                # Dotted line with transparency
                y_data = aggregated_df['calculated_ground_state_energy']['mean'] if not log_scale_in_y else abs(aggregated_df['calculated_ground_state_energy']['mean'] - reference_energy)
                y_err = aggregated_df['calculated_ground_state_energy']['std']
                
                if x_err is not None:
                    ax.errorbar(x_data, y_data, 
                               yerr=y_err, xerr=x_err,
                               fmt=':', marker=marker, markersize=marker_size, capsize=5, 
                               alpha=alpha, linewidth=1.5,
                               label=label, color=color)
                else:
                    ax.errorbar(x_data, y_data, 
                               yerr=y_err,
                               fmt=':', marker=marker, markersize=marker_size, capsize=5, 
                               alpha=alpha, linewidth=1.5,
                               label=label, color=color)
        
            # Set scales
            ax.set_xscale('log') if log_scale_in_x else ax.set_xscale('linear')
            ax.set_yscale('log') if log_scale_in_y else ax.set_yscale('linear')
            
            # Plot reference energy line
            if not log_scale_in_y:
                ax.axhline(y=reference_energy, color='red', linestyle='--', 
                           linewidth=2, label='Exact Energy', zorder=1)
                
                # Get the x-axis limits after plotting to extend fill_between across entire plot
                xlim = ax.get_xlim()
                ax.fill_between([xlim[0], xlim[1]], 
                               [reference_energy] * 2, 
                               [reference_energy + chemical_accuracy] * 2, 
                               color='green', alpha=0.2, label='Chemical Accuracy', zorder=0)
                ax.set_xlim(xlim)
            else:
                ax.axhline(y=chemical_accuracy, color='red', linestyle='--', 
                           linewidth=2, label='Chemical Accuracy', zorder=1)
            
            # Set consistent y-limits across all plots
            ax.set_ylim(y_limits)
            
            # Formatting
            ax.set_xlabel('Final Problem Dimension', fontsize=15, fontweight='bold')
            ax.set_ylabel('Calculated Ground State Energy (Hartree)' if not log_scale_in_y else 'Absolute Energy Error (Hartree)', fontsize=15, fontweight='bold')
            # Title reflects whether we're segregating by CSF PP or not
            if enrich_value is None:
                ax.set_title('All CSF Post-processing Values', fontsize=16, fontweight='bold')
            else:
                ax.set_title(f'Complete CSFs in post-processing: {enrich_value}', fontsize=16, fontweight='bold')
            ax.legend(loc='best', framealpha=0.9)
            ax.grid(True, alpha=0.3, linestyle='--')
        
        plt.tight_layout()
        plt.show()

def plot_energy_error_vs_num_sds_and_seniority_both_split_spins(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, 
                                                          chemical_accuracy, log_scale_in_x=True, log_scale_in_y=False, 
                                                          segregate_by_enrich_samples=True, group_by_shots=False, 
                                                          segregate_by_avo=False, subtitle=None):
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
    """
    
    # First, collect all unique active spaces for consistent color mapping
    all_active_spaces = list(dfs_just_no_pairs_false_only_numerical_cols.groupby(
        ["lowest_mo_csf", "highest_mo_csf"]).groups.keys())
    
    # Create color maps based on whether we're segregating by both AVO and split_spins
    if segregate_by_avo and "avo" in dfs_just_no_pairs_false_only_numerical_cols.columns:
        # Get palettes for 2 boolean variables (AVO and split_spins)
        palettes = get_color_palettes(num_boolean_vars=2)
        color_map_avo_true_split_true = create_color_mapping(all_active_spaces, palettes['true_true'])
        color_map_avo_true_split_false = create_color_mapping(all_active_spaces, palettes['true_false'])
        color_map_avo_false_split_true = create_color_mapping(all_active_spaces, palettes['false_true'])
        color_map_avo_false_split_false = create_color_mapping(all_active_spaces, palettes['false_false'])
    else:
        # Fallback: use only split_spins distinction when not segregating by AVO
        palette_true, palette_false = get_color_palettes(num_boolean_vars=1)
        color_map_split_true = create_color_mapping(all_active_spaces, palette_true)
        color_map_split_false = create_color_mapping(all_active_spaces, palette_false)
    
    # Calculate global y-limits across all data
    y_limits = calculate_y_limits(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, chemical_accuracy, log_scale_in_y, include_avo=segregate_by_avo)
    
    # Collect all handles and labels for a unified legend
    all_handles = []
    all_labels = []
    
    # Create figure based on segregation option
    if segregate_by_enrich_samples:
        # 4 rows (max_seniority: 0, 2, 4, 6) x 2 cols (enrich_samples: True, False)
        fig, axes = plt.subplots(4, 2, figsize=(24, 32))
        title = 'Energy vs Num Unique SDs Sampled (Both Split Spins Values)'
        if subtitle:
            title += f'\n{subtitle}'
        fig.suptitle(title, fontsize=22, fontweight='bold', y=0.995)
        
        group_keys = ["max_seniority", "enrich_samples"]
        for (max_seniority, enrich_samples), df_group in dfs_just_no_pairs_false_only_numerical_cols.groupby(group_keys):
            ax = axes[max_seniority // 2, int(enrich_samples)]
            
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
                        "energy_error": ["mean", "std"],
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
                        "energy_error": ["mean", "std"]
                    })
                    x_data = aggregated_df.index
                    x_err = None
                
                # Determine color based on both split_spins and AVO values
                if segregate_by_avo and avo_value is not None:
                    # Use 4-way color mapping
                    if avo_value and split_spins_value:
                        base_color = color_map_avo_true_split_true[(lowest_mo_csf, highest_mo_csf)]
                    elif avo_value and not split_spins_value:
                        base_color = color_map_avo_true_split_false[(lowest_mo_csf, highest_mo_csf)]
                    elif not avo_value and split_spins_value:
                        base_color = color_map_avo_false_split_true[(lowest_mo_csf, highest_mo_csf)]
                    else:  # not avo_value and not split_spins_value
                        base_color = color_map_avo_false_split_false[(lowest_mo_csf, highest_mo_csf)]
                    
                    label = f'Active Space MOs [{lowest_mo_csf}, {highest_mo_csf}], Split Spins: {split_spins_value}, AVO: {avo_value}'
                    marker = get_marker_for_two_booleans(avo_value, split_spins_value)
                    alpha = 1.0
                else:
                    # Use 2-way color mapping (split_spins only)
                    base_color = color_map_split_true[(lowest_mo_csf, highest_mo_csf)] if split_spins_value else color_map_split_false[(lowest_mo_csf, highest_mo_csf)]
                    label = f'Active Space MOs [{lowest_mo_csf}, {highest_mo_csf}], Split Spins: {split_spins_value}'
                    marker = 'o' if split_spins_value else 's'
                    alpha = 0.7
                
                # Calculate y data based on log scale option
                y_data = aggregated_df['calculated_ground_state_energy']['mean'] if not log_scale_in_y else abs(aggregated_df['calculated_ground_state_energy']['mean'] - reference_energy)
                y_err = aggregated_df['calculated_ground_state_energy']['std']
                
                # Plot with or without x error bars
                if x_err is not None:
                    line = ax.errorbar(x_data, y_data, 
                               yerr=y_err, xerr=x_err,
                               fmt=':', marker=marker, markersize=10, capsize=5, 
                               alpha=alpha, linewidth=1.5,
                               label=label, color=base_color)
                else:
                    line = ax.errorbar(x_data, y_data, 
                               yerr=y_err,
                               fmt=':', marker=marker, markersize=10, capsize=5, 
                               alpha=alpha, linewidth=1.5,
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
                ref_line = ax.axhline(y=reference_energy, color='red', linestyle='--', 
                           linewidth=2, label='Exact FCI Energy', zorder=2)
                
                # Get the x-axis limits after plotting to extend fill_between across entire plot
                xlim = ax.get_xlim()
                chem_acc_zone = ax.fill_between([xlim[0], xlim[1]], [reference_energy + chemical_accuracy] , 
                               color='green', alpha=0.2, label='Chemical Accuracy Zone', zorder=1)
                ax.set_xlim(xlim)
                
                # Add reference line and chemical accuracy zone to legend (only once)
                if 'Exact FCI Energy' not in all_labels:
                    all_handles.append(ref_line)
                    all_labels.append('Exact FCI Energy')
                if 'Chemical Accuracy Zone' not in all_labels:
                    all_handles.append(chem_acc_zone)
                    all_labels.append('Chemical Accuracy Zone')
            else:
                # For log scale, plot reference at y=0 (log of |error|=1e-16 or similar baseline)
                # and green zone for chemical accuracy threshold
                ref_line = ax.axhline(y=reference_energy, color='red', linestyle='--', 
                           linewidth=2, label='Exact FCI Energy', zorder=2)
                
                xlim = ax.get_xlim()
                chem_acc_zone = ax.fill_between([xlim[0], xlim[1]], 
                               [1e-16] * 2, 
                               [chemical_accuracy], 
                               color='green', alpha=0.2, label='Chemical Accuracy Zone', zorder=1)
                ax.set_xlim(xlim)
                
                # Add reference line and chemical accuracy zone to legend (only once)
                if 'Exact FCI Energy' not in all_labels:
                    all_handles.append(ref_line)
                    all_labels.append('Exact FCI Energy')
                if 'Chemical Accuracy Zone' not in all_labels:
                    all_handles.append(chem_acc_zone)
                    all_labels.append('Chemical Accuracy Zone')
            
            # Set consistent y-limits across all plots
            ax.set_ylim(y_limits)
            
            # Formatting
            ax.set_xlabel('Final Problem Dimension', fontsize=15, fontweight='bold')
            ax.set_ylabel('Calculated Ground State Energy (Hartree)' if not log_scale_in_y else 'Absolute Energy Error (Hartree)', fontsize=15, fontweight='bold')
            ax.set_title(f'Max Seniority: {max_seniority}, Complete CSFs in post-processing: {enrich_samples}', fontsize=16, fontweight='bold')
            ax.grid(True, alpha=0.3, linestyle='--')
        
        plt.subplots_adjust(hspace=0.35)
        plt.tight_layout(rect=[0, 0, 0.85, 0.995])
    
    else:
        # 2 rows x 2 cols (max_seniority rows) - without segregating by enrich_samples in structure
        fig, axes = plt.subplots(2, 2, figsize=(24, 14))
        title = 'Energy vs Num Unique SDs Sampled (Both Split Spins Values)'
        if subtitle:
            title += f'\n{subtitle}'
        fig.suptitle(title, fontsize=22, fontweight='bold', y=0.995)
        
        group_keys = ["max_seniority"]
        flag_1 = 0 
        flag_2 = 0
        for max_seniority, df_group in dfs_just_no_pairs_false_only_numerical_cols.groupby(group_keys):
            ax = axes[flag_2, flag_1]
            flag_1 = (flag_1 + 1) % 2
            flag_2 = (flag_2 + 1) % 2 if flag_1 == 0 else flag_2
            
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
                        "energy_error": ["mean", "std"],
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
                        "energy_error": ["mean", "std"]
                    })
                    x_data = aggregated_df.index
                    x_err = None
                
                # Determine color based on both split_spins and AVO values
                if segregate_by_avo and avo_value is not None:
                    # Use 4-way color mapping
                    if avo_value and split_spins_value:
                        base_color = color_map_avo_true_split_true[(lowest_mo_csf, highest_mo_csf)]
                    elif avo_value and not split_spins_value:
                        base_color = color_map_avo_true_split_false[(lowest_mo_csf, highest_mo_csf)]
                    elif not avo_value and split_spins_value:
                        base_color = color_map_avo_false_split_true[(lowest_mo_csf, highest_mo_csf)]
                    else:  # not avo_value and not split_spins_value
                        base_color = color_map_avo_false_split_false[(lowest_mo_csf, highest_mo_csf)]
                    
                    label = f'Active Space MOs [{lowest_mo_csf}, {highest_mo_csf}], Split Spins: {split_spins_value}, AVO: {avo_value}'
                    marker = 'o'
                    alpha = 1.0
                else:
                    # Use 2-way color mapping (split_spins only)
                    base_color = color_map_split_true[(lowest_mo_csf, highest_mo_csf)] if split_spins_value else color_map_split_false[(lowest_mo_csf, highest_mo_csf)]
                    label = f'Active Space MOs [{lowest_mo_csf}, {highest_mo_csf}], Split Spins: {split_spins_value}'
                    marker = 'o' if split_spins_value else 's'
                    alpha = 0.7
                
                # Calculate y data based on log scale option
                # Calculate y data based on log scale option
                y_data = aggregated_df['calculated_ground_state_energy']['mean'] if not log_scale_in_y else abs(aggregated_df['calculated_ground_state_energy']['mean'] - reference_energy)
                y_err = aggregated_df['calculated_ground_state_energy']['std']
                
                # Plot with or without x error bars
                if x_err is not None:
                    line = ax.errorbar(x_data, y_data, 
                               yerr=y_err, xerr=x_err,
                               fmt=':', marker=marker, markersize=10, capsize=5, 
                               alpha=alpha, linewidth=1.5,
                               label=label, color=base_color)
                else:
                    line = ax.errorbar(x_data, y_data, 
                               yerr=y_err,
                               fmt=':', marker=marker, markersize=10, capsize=5, 
                               alpha=alpha, linewidth=1.5,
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
                ref_line = ax.axhline(y=reference_energy, color='red', linestyle='--', 
                           linewidth=2, label='Exact FCI Energy', zorder=2)
                
                # Get the x-axis limits after plotting to extend fill_between across entire plot
                xlim = ax.get_xlim()
                chem_acc_zone = ax.fill_between([xlim[0], xlim[1]], 
                               [reference_energy - chemical_accuracy] * 2, 
                               [reference_energy + chemical_accuracy] * 2, 
                               color='green', alpha=0.2, label='Chemical Accuracy Zone', zorder=1)
                ax.set_xlim(xlim)
                
                # Add reference line and chemical accuracy zone to legend (only once)
                if 'Exact FCI Energy' not in all_labels:
                    all_handles.append(ref_line)
                    all_labels.append('Exact FCI Energy')
                if 'Chemical Accuracy Zone' not in all_labels:
                    all_handles.append(chem_acc_zone)
                    all_labels.append('Chemical Accuracy Zone')
            else:
                # For log scale, just show chemical accuracy threshold
                ref_line = ax.axhline(y=chemical_accuracy, color='red', linestyle='--', 
                           linewidth=2, label='Chemical Accuracy Threshold', zorder=2)
                
                # Add reference line to legend (only once)
                if 'Chemical Accuracy Threshold' not in all_labels:
                    all_handles.append(ref_line)
                    all_labels.append('Chemical Accuracy Threshold')
            
            # Set consistent y-limits across all plots
            ax.set_ylim(y_limits)
            
            # Formatting
            ax.set_xlabel('Final Problem Dimension', fontsize=15, fontweight='bold')
            ax.set_ylabel('Calculated Ground State Energy (Hartree)' if not log_scale_in_y else 'Absolute Energy Error (Hartree)', fontsize=15, fontweight='bold')
            ax.set_title(f'Max Seniority: {max_seniority}', fontsize=16, fontweight='bold')
            ax.grid(True, alpha=0.3, linestyle='--')
        
        plt.subplots_adjust(hspace=0.3)
        plt.tight_layout(rect=[0, 0, 0.85, 0.995])
    
    # Create unified legend outside the subplot area on the middle right (independent of layout mode)
    fig.legend(all_handles, all_labels, loc='center right', bbox_to_anchor=(1.05, 0.5), 
               framealpha=0.9, fontsize=15 if segregate_by_enrich_samples else 11, ncol=1)
    
    plt.show()


def plot_num_sds_vs_shots_both_split_spins(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, 
                                           chemical_accuracy, log_scale_in_x=True, log_scale_in_y=True, 
                                           segregate_by_enrich_samples=True, segregate_by_avo=False):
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
    
    # Create color maps based on whether we're segregating by both AVO and split_spins
    if segregate_by_avo and "avo" in dfs_just_no_pairs_false_only_numerical_cols.columns:
        # Get palettes for 2 boolean variables (AVO and split_spins)
        palettes = get_color_palettes(num_boolean_vars=2)
        color_map_avo_true_split_true = create_color_mapping(all_active_spaces, palettes['true_true'])
        color_map_avo_true_split_false = create_color_mapping(all_active_spaces, palettes['true_false'])
        color_map_avo_false_split_true = create_color_mapping(all_active_spaces, palettes['false_true'])
        color_map_avo_false_split_false = create_color_mapping(all_active_spaces, palettes['false_false'])
    else:
        # Fallback: use only split_spins distinction when not segregating by AVO
        palette_true, palette_false = get_color_palettes(num_boolean_vars=1)
        color_map_split_true = create_color_mapping(all_active_spaces, palette_true)
        color_map_split_false = create_color_mapping(all_active_spaces, palette_false)
    
    # Create figure based on segregation option
    if segregate_by_enrich_samples:
        # 4 rows (max_seniority: 0, 2, 4, 6) x 2 cols (enrich_samples: True, False)
        fig, axes = plt.subplots(4, 2, figsize=(22, 29))
        title = 'Problem Size vs Shots (Both Split Spins Values)'
        fig.suptitle(title, fontsize=18, fontweight='bold', y=0.995)
        
        group_keys = ["max_seniority", "enrich_samples"]
        for (max_seniority, enrich_samples), df_group in dfs_just_no_pairs_false_only_numerical_cols.groupby(group_keys):
            ax = axes[max_seniority // 2, int(enrich_samples)]
            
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
                
                # Determine color based on both split_spins and AVO values
                if segregate_by_avo and avo_value is not None:
                    # Use 4-way color mapping
                    if avo_value and split_spins_value:
                        color = color_map_avo_true_split_true[(lowest_mo_csf, highest_mo_csf)]
                    elif avo_value and not split_spins_value:
                        color = color_map_avo_true_split_false[(lowest_mo_csf, highest_mo_csf)]
                    elif not avo_value and split_spins_value:
                        color = color_map_avo_false_split_true[(lowest_mo_csf, highest_mo_csf)]
                    else:  # not avo_value and not split_spins_value
                        color = color_map_avo_false_split_false[(lowest_mo_csf, highest_mo_csf)]
                    
                    label = f'Active Space MOs [{lowest_mo_csf}, {highest_mo_csf}], Split Spins: {split_spins_value}, AVO: {avo_value}'
                    marker = 'o'
                else:
                    # Use 2-way color mapping (split_spins only)
                    color = color_map_split_true[(lowest_mo_csf, highest_mo_csf)] if split_spins_value else color_map_split_false[(lowest_mo_csf, highest_mo_csf)]
                    label = f'Active Space MOs [{lowest_mo_csf}, {highest_mo_csf}], Split Spins: {split_spins_value}'
                    marker = 'o' if split_spins_value else 's'
                
                # Plot with error bars
                ax.errorbar(x_data, y_data, 
                           yerr=y_err,
                           fmt=':', marker=marker, markersize=10, capsize=5, 
                           alpha=1.0, linewidth=1.5,
                           label=label, color=color)
            
            # Set scales
            ax.set_xscale('log') if log_scale_in_x else ax.set_xscale('linear')
            ax.set_yscale('log') if log_scale_in_y else ax.set_yscale('linear')
            
            # Formatting
            ax.set_xlabel('Shots', fontsize=15, fontweight='bold')
            ax.set_ylabel('Final Problem Dimension (Total SDs)', fontsize=15, fontweight='bold')
            ax.set_title(f'Max Seniority: {max_seniority}, Complete CSFs in post-processing: {enrich_samples}', fontsize=16, fontweight='bold')
            ax.legend(loc='best', framealpha=0.9, fontsize=11)
            ax.grid(True, alpha=0.3, linestyle='--')
        
        plt.tight_layout(rect=[0, 0, 1, 0.995])
        plt.show()
    
    else:
        # 2 rows x 2 cols (max_seniority)
        fig, axes = plt.subplots(2, 2, figsize=(20, 14))
        title = 'Problem Size vs Shots (Both Split Spins Values)'
        fig.suptitle(title, fontsize=18, fontweight='bold', y=0.995)
        
        group_keys = ["max_seniority"]
        flag_1 = 0 
        flag_2 = 0
        for max_seniority, df_group in dfs_just_no_pairs_false_only_numerical_cols.groupby(group_keys):
            ax = axes[flag_2, flag_1]
            flag_1 = (flag_1 + 1) % 2
            flag_2 = (flag_2 + 1) % 2 if flag_1 == 0 else flag_2
            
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
                
                # Determine color based on both split_spins and AVO values
                if segregate_by_avo and avo_value is not None:
                    # Use 4-way color mapping
                    if avo_value and split_spins_value:
                        color = color_map_avo_true_split_true[(lowest_mo_csf, highest_mo_csf)]
                    elif avo_value and not split_spins_value:
                        color = color_map_avo_true_split_false[(lowest_mo_csf, highest_mo_csf)]
                    elif not avo_value and split_spins_value:
                        color = color_map_avo_false_split_true[(lowest_mo_csf, highest_mo_csf)]
                    else:  # not avo_value and not split_spins_value
                        color = color_map_avo_false_split_false[(lowest_mo_csf, highest_mo_csf)]
                    
                    label = f'Active Space MOs [{lowest_mo_csf}, {highest_mo_csf}], Split Spins: {split_spins_value}, AVO: {avo_value}'
                    marker = 'o'
                else:
                    # Use 2-way color mapping (split_spins only)
                    color = color_map_split_true[(lowest_mo_csf, highest_mo_csf)] if split_spins_value else color_map_split_false[(lowest_mo_csf, highest_mo_csf)]
                    label = f'Active Space MOs [{lowest_mo_csf}, {highest_mo_csf}], Split Spins: {split_spins_value}'
                    marker = 'o' if split_spins_value else 's'
                
                # Plot with error bars
                ax.errorbar(x_data, y_data, 
                           yerr=y_err,
                           fmt=':', marker=marker, markersize=10, capsize=5, 
                           alpha=1.0, linewidth=1.5,
                           label=label, color=color)
            
            # Set scales
            ax.set_xscale('log') if log_scale_in_x else ax.set_xscale('linear')
            ax.set_yscale('log') if log_scale_in_y else ax.set_yscale('linear')
            
            # Formatting
            ax.set_xlabel('Shots', fontsize=15, fontweight='bold')
            ax.set_ylabel('Final Problem Dimension (Total SDs)', fontsize=15, fontweight='bold')
            ax.set_title(f'Max Seniority: {max_seniority}', fontsize=16, fontweight='bold')
            ax.legend(loc='best', framealpha=0.9)
            ax.grid(True, alpha=0.3, linestyle='--')
        
        plt.tight_layout(rect=[0, 0, 1, 0.995])
        plt.show()


import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from typing import Optional, List, Dict, Tuple
from matplotlib.lines import Line2D


def plot_energy_vs_distance(
    df: pd.DataFrame,
    exact_energy_col: str = 'fci_ground_state_energy',
    calc_energy_col: str = 'ground_state_energy',
    distance_col: str = 'stretch_distance',
    param_cols: Optional[List[str]] = None,
    figsize: Tuple[int, int] = (14, 8),
    title: Optional[str] = None,
    show_legend: bool = True,
    legend_outside: bool = True,
    alpha: float = 0.8,
    marker_size: int = 120,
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
            color='darkgreen',
            linewidth=3.5,
            linestyle='-',
            marker='o',
            markersize=10,
            markeredgewidth=1,
            markeredgecolor='black',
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
    colors = sns.color_palette("bright", n_groups)
    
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
            elinewidth=2,
            capsize=6,
            capthick=2,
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
                linewidth=2,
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
            edgecolors='none',  # No edge color
            linewidths=0,       # No edge width
            label=param_label,
            zorder=60
        )
    
    # Customize plot
    ax.set_xlabel('Stretch Distance (Å)', fontsize=18, fontweight='bold')
    ax.set_ylabel('Ground State Energy (Hartree)', fontsize=18, fontweight='bold')
    
    if title is None:
        title = 'N₂ Ground State Energy vs Bond Stretch Distance'
    ax.set_title(title, fontsize=20, fontweight='bold', pad=20)
    
    # Increase tick label sizes
    ax.tick_params(axis='both', which='major', labelsize=14)
    
    # Add grid
    ax.grid(True, alpha=0.3, linestyle='--', linewidth=0.5)
    ax.set_axisbelow(True)
    
    # Configure legend
    if show_legend:
        if legend_outside:
            # Place legend outside plot area
            ax.legend(
                loc='upper left',
                bbox_to_anchor=(1.02, 1.0),
                fontsize=12,
                framealpha=0.9,
                edgecolor='black',
                markerscale=0.8
            )
        else:
            # Place legend inside plot area
            ax.legend(
                loc='best',
                fontsize=14,
                framealpha=0.9,
                edgecolor='black',
                markerscale=0.8
            )
    
    # Add info box
    info_lines = []
    if plot_exact and exact_energy_col in df.columns:
        info_lines.append("━ Solid line: Exact FCI energy")
    elif not plot_exact:
        info_lines.append("No exact FCI reference energy plotted.")
    else:
        info_lines.append("Exact FCI reference energy not available.")
    info_lines.append("Markers: Calculated energies")
    info_lines.append(f"   (color & shape coded by parameters)")
    info_lines.append(f"   Error bars = std dev")
    info_lines.append(f"\nTotal configurations: {n_groups}")

    # Only show relevant independent variables if provided
    if relevant_independent_variables:
        info_lines.append("\nRelevant Parameters:")
        for col in relevant_independent_variables:
            if col in df.columns:
                unique_vals = sorted(df[col].dropna().unique())
                if len(unique_vals) == 1:
                    info_lines.append(f"  {col}: {unique_vals[0]}")
                else:
                    if len(unique_vals) <= 5:
                        vals_str = ", ".join(str(v) for v in unique_vals)
                    else:
                        vals_str = f"{len(unique_vals)} values ({min(unique_vals)}...{max(unique_vals)})"
                    info_lines.append(f"  {col}: {vals_str}")

    # Get unique distances
    unique_distances = sorted(df[distance_col].unique())
    if len(unique_distances) <= 8:
        dist_str = ", ".join([f'{d:.2f}' for d in unique_distances])
        info_lines.append(f"\nDistances: {dist_str}")
    else:
        info_lines.append(f"\nDistances: {len(unique_distances)} points")
        info_lines.append(f"Range: {min(unique_distances):.2f} - {max(unique_distances):.2f} Å")

    info_text = "\n".join(info_lines)
    textbox_props = dict(
        boxstyle='round',
        facecolor='wheat',
        alpha=0.85,
        edgecolor='black',
        linewidth=1.5
    )

    # Position info box
    if legend_outside:
        # Place info box outside plot area (aligned to bottom)
        text_x = 1.02
        text_y = 0.0
        text_va = 'bottom'
    else:
        # Place info box inside plot area
        text_x = 0.62
        text_y = 0.98
        text_va = 'top'

    ax.text(
        text_x, text_y,
        info_text,
        transform=ax.transAxes,
        fontsize=10,
        verticalalignment=text_va,
        bbox=textbox_props,
        family='monospace'
    )
    
    # Tight layout
    plt.tight_layout()
    
    # Save if path provided
    if save_path:
        fig.savefig(save_path, dpi=dpi, bbox_inches='tight')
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
                color='black', linewidth=2.5, linestyle='-', label='Exact (FCI)', zorder=100)
    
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
        palette = sns.color_palette("husl", n_labels) if source_name == 'QSENSE' else sns.color_palette("Set1", n_labels)
        color_map = {label: palette[i] for i, label in enumerate(unique_labels)}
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
                       fmt='none', color=color, elinewidth=1.5, capsize=4,
                       alpha=alpha, zorder=50)
            if connect_markers:
                ls = '-' if marker_style == 'filled' else '--'
                ax.plot(stats[distance_col], stats['mean'], color=color,
                        linestyle=ls, linewidth=2, alpha=alpha * 0.8, zorder=55)
            if marker_style == 'filled':
                ax.scatter(stats[distance_col], stats['mean'], color=color, marker=marker,
                           s=marker_size, edgecolors='black', linewidths=0.5, alpha=alpha,
                           label=display_label, zorder=60)
            else:
                ax.scatter(stats[distance_col], stats['mean'], facecolors='white',
                           edgecolors=color, marker=marker, s=marker_size, linewidths=2.5,
                           alpha=alpha, label=display_label, zorder=60)
        return avail_params, color_map

    def build_info_box(df_qsense, df_ucj, param_cols_df_qsense, param_cols_df_ucj,
                      relevant_independent_variables_qsense, relevant_independent_variables_ucj,
                      distance_col, legend_outside):
        info_text = []
        info_text.append("QSENSE Parameters:")
        segregated_qsense = [c for c in param_cols_df_qsense if c in relevant_independent_variables_qsense]
        aggregated_qsense = [c for c in relevant_independent_variables_qsense if c not in param_cols_df_qsense]
        if segregated_qsense:
            info_text.append(f"  Segregated by: {', '.join(segregated_qsense)}")
        if aggregated_qsense:
            info_text.append(f"  Aggregated over: {', '.join(aggregated_qsense)}")
        for col in relevant_independent_variables_qsense:
            if col in df_qsense.columns:
                unique_vals = sorted(df_qsense[col].dropna().unique())
                if len(unique_vals) == 1:
                    info_text.append(f"    {col}: {unique_vals[0]}")
                else:
                    vals_str = ", ".join(str(v) for v in unique_vals) if len(unique_vals) <= 5 else f"{len(unique_vals)} values ({min(unique_vals)}...{max(unique_vals)})"
                    info_text.append(f"    {col}: {vals_str}")
        info_text.append("")
        info_text.append("UCJ Parameters:")
        segregated_ucj = [c for c in param_cols_df_ucj if c in relevant_independent_variables_ucj]
        aggregated_ucj = [c for c in relevant_independent_variables_ucj if c not in param_cols_df_ucj]
        if segregated_ucj:
            info_text.append(f"  Segregated by: {', '.join(segregated_ucj)}")
        if aggregated_ucj:
            info_text.append(f"  Aggregated over: {', '.join(aggregated_ucj)}")
        for col in relevant_independent_variables_ucj:
            if col in df_ucj.columns:
                unique_vals = sorted(df_ucj[col].dropna().unique())
                if len(unique_vals) == 1:
                    info_text.append(f"    {col}: {unique_vals[0]}")
                else:
                    vals_str = ", ".join(str(v) for v in unique_vals) if len(unique_vals) <= 5 else f"{len(unique_vals)} values ({min(unique_vals)}...{max(unique_vals)})"
                    info_text.append(f"    {col}: {vals_str}")
        info_text.append("")
        all_dist = sorted(set(df_qsense[distance_col].unique()) | set(df_ucj[distance_col].unique()))
        info_text.append(f"Distance Range: {min(all_dist):.2f} - {max(all_dist):.2f} Å ({len(all_dist)} pts)")
        textbox_props = dict(boxstyle='round,pad=0.5', facecolor='wheat', alpha=0.85, edgecolor='black', linewidth=1.5)
        if legend_outside:
            text_x, text_y, va = 1.02, 0.0, 'bottom'
        else:
            text_x, text_y, va = 0.02, 0.98, 'top'
        return text_x, text_y, va, textbox_props, "\n".join(info_text)

    # Plotting
    plot_dataset(df_qsense, param_cols_df_qsense, 'QSENSE', 'filled')
    plot_dataset(df_ucj, param_cols_df_ucj, 'UCJ', 'open')

    # Styling
    ax.set_xlabel('Stretch Distance (Å)', fontsize=16, fontweight='bold')
    ax.set_ylabel('Ground State Energy (Hartree)', fontsize=16, fontweight='bold')
    ax.set_title(title or 'N₂ Ground State Energy: QSENSE vs UCJ', fontsize=18, fontweight='bold', pad=20)
    ax.tick_params(axis='both', which='major', labelsize=12)
    ax.grid(True, alpha=0.3, linestyle='--', linewidth=0.5)

    # Legend
    if show_legend:
        legend_args = dict(loc='upper left', bbox_to_anchor=(1.02, 1.0), fontsize=10, framealpha=0.95, edgecolor='black', markerscale=0.8, title="Method: Parameters") if legend_outside else dict(loc='best', fontsize=10, ncol=1, framealpha=0.9)
        ax.legend(**legend_args)

    # Info box
    text_x, text_y, va, textbox_props, info_text = build_info_box(
        df_qsense, df_ucj, param_cols_df_qsense, param_cols_df_ucj,
        relevant_independent_variables_qsense, relevant_independent_variables_ucj,
        distance_col, legend_outside)
    ax.text(text_x, text_y, info_text, transform=ax.transAxes,
            fontsize=9, verticalalignment=va, bbox=textbox_props, family='monospace')

    plt.tight_layout()
    if save_path:
        fig.savefig(save_path, dpi=dpi, bbox_inches='tight')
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
    y_axis="both"
):
    """
    Create a comparison plot of CSF-based methods vs UCJ (formerly SQD) and optionally HCI.
    y_axis: 'shots', 'dim', or 'both' (default: 'both')
    Only one legend box is shown, outside the plotting area.
    Uses color palettes from colour_palettes.py.
    HCI: optional dataframe with columns ['stretch_distance', 'num_sds', 'energy']
    If reference_energy is None, plots are made without the chemical accuracy line or error bars to reference.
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

    fig, axes = plt.subplots(nrows, 2, figsize=(20, 7 * nrows))
    if nrows == 1:
        axes = np.expand_dims(axes, axis=0)
    fig.suptitle(title, fontsize=18, fontweight='bold', y=0.995)

    # Color palettes
    csf_palette = green_palette = green_cmap
    csf_avo_palette = red_palette = red_cmap
    ucj_palette = blue_palette = blue_cmap
    hci_palette = purple_pink_cmap
    hci_marker = 'D'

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
            ax_dim.set_title(f"Split Spins = {split_spins}", fontsize=16, fontweight='bold')
            ax_dim.set_xlabel("Final Problem Size (Total SDs)", fontsize=14, fontweight='bold')
            ax_dim.set_ylabel("Absolute Energy Error (Hartree)" if reference_energy is not None else "Energy (Hartree)", fontsize=14, fontweight='bold')
        if ax_shots:
            ax_shots.set_title(f"Split Spins = {split_spins}", fontsize=16, fontweight='bold')
            ax_shots.set_xlabel("Shots", fontsize=14, fontweight='bold')
            ax_shots.set_ylabel("Absolute Energy Error (Hartree)" if reference_energy is not None else "Energy (Hartree)", fontsize=14, fontweight='bold')

        sd_col = 'Total SDs (post-split-spins)' if split_spins else 'Total SDs (pre-split-spins)'

        def plot_csf_variant(df, label_prefix, marker, palette, dashed=False):
            if df is None or df.empty:
                return []
            df_subset = df[df['split_spins'] == split_spins]
            if df_subset.empty:
                return []
            if segregate_us_by:
                groups = df_subset.groupby(segregate_us_by)
                color_keys = [ _group_key_to_color_key(k) for k in groups.groups.keys() ]
                color_map = create_color_mapping(color_keys, palette)
            else:
                groups = [('All', df_subset)]
                color_map = {"All": palette(0.5)}
            plotted_averaged_cols = set()
            for i, (group_keys, group_df) in enumerate(groups):
                if segregate_us_by:
                    if len(segregate_us_by) == 1:
                        group_label = f"{segregate_us_by[0]}={group_keys if not isinstance(group_keys, tuple) else group_keys[0]}"
                    else:
                        group_label = ", ".join([f"{k}={v}" for k, v in zip(segregate_us_by, group_keys)])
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
                                fmt=marker + line_style, markersize=8, linewidth=2.5, capsize=5,
                                label=full_label, color=c, alpha=0.8
                            )
                        else:
                            handle = ax.errorbar(
                                x, energy_mean, yerr=energy_std,
                                fmt=marker + line_style, markersize=8, linewidth=2.5, capsize=5,
                                label=full_label, color=c, alpha=0.8
                            )
                        legend_entries[full_label] = handle
            return list(plotted_averaged_cols)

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
                                    fmt='s--', markersize=8, linewidth=2.5, capsize=5,  
                                    label=f'UCJ (reps={reps})', alpha=0.8, color=c_ucj
                                )
                            else:
                                handle = ax.errorbar(
                                    x, energy_mean, yerr=energy_std,
                                    fmt='s--', markersize=8, linewidth=2.5, capsize=5,  
                                    label=f'UCJ (reps={reps})', alpha=0.8, color=c_ucj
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
                    if ax_dim is not None:
                        if reference_energy is not None:
                            handle = ax_dim.plot(
                                hci_stretch['num_sds'], abs(hci_stretch['energy'] - reference_energy),
                                marker=hci_marker, linestyle=':', markersize=8, linewidth=2.5, alpha=0.8, color=c_hci,
                                label=f'HCI ({stretch}A)'
                            )
                        else:
                            handle = ax_dim.plot(
                                hci_stretch['num_sds'], hci_stretch['energy'],
                                marker=hci_marker, linestyle=':', markersize=8, linewidth=2.5, alpha=0.8, color=c_hci,
                                label=f'HCI ({stretch}A)'
                            )
                        legend_entries[f'HCI ({stretch}A)'] = handle[0]

        for ax in [ax for ax in [ax_dim, ax_shots] if ax is not None]:
            if reference_energy is not None:
                ax.axhline(y=chemical_accuracy, color='red', linestyle='--', linewidth=2, label='Chemical Accuracy', zorder=1)
            ax.set_xscale('log')
            # Removed log scale for y-axis
            ax.grid(True, alpha=0.3, linestyle='--')

    # Only one legend, outside the plot, no duplicates
    handles, labels = [], []
    for label, handle in legend_entries.items():
        if label not in labels:
            handles.append(handle)
            labels.append(label)
    if handles:
        fig.legend(handles, labels, loc='center left', bbox_to_anchor=(1.01, 0.5), framealpha=0.9, fontsize=12)

    plt.tight_layout(rect=[0, 0, 0.85, 1])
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
    eps=5e-4,
    verbose=True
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
        if verbose:
            print(f"Processing {path.name} (stretch={stretch} A)")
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
    if verbose:
        print(f"Generated HCI dataframe with {len(df_hci)} rows for {len(fcidump_files)} geometries.")
    return df_hci

