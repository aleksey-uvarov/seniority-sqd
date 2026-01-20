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
            print(f"Error parsing JSON line: {e}", file=sys.stderr)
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


def get_color_and_marker_for_avo(avo_value, base_color, marker_true='o', marker_false='s'):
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
    
    Returns
    -------
    tuple
        (color, marker, alpha) - color, marker style, and transparency
    """
    if avo_value is None:
        return base_color, 'o', 1.0
    elif avo_value:
        # True: use base color with circle marker
        return base_color, marker_true, 1.0
    else:
        # False: use base color with square marker
        return base_color, marker_false, 1.0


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
                                       segregate_by_avo=False):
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
                                      dfs_just_no_pairs_false_only_numerical_cols)
                    
                    ax.set_title(f'Complete CSFs in post-processing: {enrich_value}', fontsize=16, fontweight='bold')
                    ax.legend(loc='best', framealpha=0.9)
                    ax.grid(True, alpha=0.3, linestyle='--')
            else:
                ax = axes if isinstance(axes, plt.Axes) else axes[0]
                
                _plot_shots_subplot(ax, df_split, all_active_spaces, segregate_by_avo, 
                                  color_map_avo_true, color_map_avo_false, color_map_avo_default,
                                  log_scale_in_y, reference_energy, chemical_accuracy, log_scale_in_x,
                                  dfs_just_no_pairs_false_only_numerical_cols)
                
                ax.legend(loc='best', framealpha=0.9)
                ax.grid(True, alpha=0.3, linestyle='--')

        plt.tight_layout(rect=[0, 0, 1, 0.96]) 
        plt.show()


def _plot_shots_subplot(ax, df, all_active_spaces, segregate_by_avo, 
                       color_map_avo_true, color_map_avo_false, color_map_avo_default,
                       log_scale_in_y, reference_energy, chemical_accuracy, log_scale_in_x,
                       dfs_just_no_pairs_false_only_numerical_cols):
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
            color, marker, alpha = get_color_and_marker_for_avo(avo_value, base_color)
        else:
            base_color = color_map_avo_default[active_space]
            label = f'Active Space MOs [{active_space[0]}, {active_space[1]}]'
            color, marker, alpha = base_color, 'o', 0.7
        
        # Dotted line with transparency
        ax.errorbar(aggregated_df.index, 
                aggregated_df['calculated_ground_state_energy']['mean'] if not log_scale_in_y else abs(aggregated_df['calculated_ground_state_energy']['mean'] - reference_energy), 
                yerr=aggregated_df['calculated_ground_state_energy']['std'], 
                fmt=':', marker=marker, markersize=6, capsize=5, 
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
                           segregate_by_avo=False, segregate_by_csf_pp=False, segregate_by_active_space=False):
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
    """
    
    # First, collect all unique active spaces for consistent color mapping
    all_active_spaces = list(dfs_just_no_pairs_false_only_numerical_cols.groupby(
        ["lowest_mo_csf", "highest_mo_csf"]).groups.keys())
    
    # Determine number of boolean variables for color palette selection
    num_boolean_vars = (1 if segregate_by_avo and "avo" in dfs_just_no_pairs_false_only_numerical_cols.columns else 0) + \
                       (1 if segregate_by_csf_pp and "enrich_samples" in dfs_just_no_pairs_false_only_numerical_cols.columns else 0)
    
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
            else:
                # Aggregate all active spaces together
                group_keys = []
                if segregate_by_avo and "avo" in df_enrich.columns:
                    group_keys.append("avo")
                if segregate_by_csf_pp:
                    group_keys.append("enrich_samples")
            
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
                if "avo" in group_keys:
                    avo_value = group_values[idx_offset]
                    idx_offset += 1
                if "enrich_samples" in group_keys:
                    csf_pp_value = group_values[idx_offset]
                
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
                        color, marker, alpha = get_color_and_marker_for_avo(bool_value, base_color)
                    else:
                        # No boolean segregation - just by active space
                        base_color = color_map_avo_default[active_space]
                        color, marker, alpha = base_color, 'o', 0.7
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
                        color, alpha = base_color, 0.7
                    elif num_boolean_vars == 1:
                        # Single boolean variable
                        bool_value = avo_value if avo_value is not None else csf_pp_value
                        palette_true, palette_false = get_color_palettes(num_boolean_vars=1)
                        base_color = palette_true(0.5) if bool_value else palette_false(0.5)
                        label_name = 'AVO' if avo_value is not None else 'CSF PP'
                        label_parts.append(f'{label_name}: {bool_value}')
                        marker = 'o' if bool_value else 's'
                        color, alpha = base_color, 0.7
                    else:
                        # No segregation - use single blue color
                        from colour_palettes import blue_cmap
                        base_color = blue_cmap(0.5)
                        color, marker, alpha = base_color, 'o', 0.7
                
                label = ', '.join(label_parts)
                
                # Dotted line with transparency
                y_data = aggregated_df['calculated_ground_state_energy']['mean'] if not log_scale_in_y else abs(aggregated_df['calculated_ground_state_energy']['mean'] - reference_energy)
                y_err = aggregated_df['calculated_ground_state_energy']['std']
                
                if x_err is not None:
                    ax.errorbar(x_data, y_data, 
                               yerr=y_err, xerr=x_err,
                               fmt=':', marker=marker, markersize=6, capsize=5, 
                               alpha=alpha, linewidth=1.5,
                               label=label, color=color)
                else:
                    ax.errorbar(x_data, y_data, 
                               yerr=y_err,
                               fmt=':', marker=marker, markersize=6, capsize=5, 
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

def plot_energy_vs_num_sds_and_seniority_both_split_spins(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, 
                                                          chemical_accuracy, log_scale_in_x=True, log_scale_in_y=False, 
                                                          segregate_by_enrich_samples=True, group_by_shots=False, 
                                                          segregate_by_avo=False):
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
                               fmt=':', marker=marker, markersize=6, capsize=5, 
                               alpha=alpha, linewidth=1.5,
                               label=label, color=base_color)
                else:
                    line = ax.errorbar(x_data, y_data, 
                               yerr=y_err,
                               fmt=':', marker=marker, markersize=6, capsize=5, 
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
            ax.set_title(f'Max Seniority: {max_seniority}, Complete CSFs in post-processing: {enrich_samples}', fontsize=16, fontweight='bold')
            ax.grid(True, alpha=0.3, linestyle='--')
        
        # Create unified legend outside the subplot area on the middle right
        fig.legend(all_handles, all_labels, loc='center right', bbox_to_anchor=(1.4, 0.5), 
                   framealpha=0.9, fontsize=15, ncol=1)
        
        plt.tight_layout(rect=[0, 0, 0.85, 0.995])
        plt.show()
    
    else:
        # 2 rows x 2 cols (max_seniority rows) - without segregating by enrich_samples in structure
        fig, axes = plt.subplots(2, 2, figsize=(24, 14))
        title = 'Energy vs Num Unique SDs Sampled (Both Split Spins Values)'
        fig.suptitle(title, fontsize=16, fontweight='bold', y=0.995)
        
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
                               fmt=':', marker=marker, markersize=6, capsize=5, 
                               alpha=alpha, linewidth=1.5,
                               label=label, color=base_color)
                else:
                    line = ax.errorbar(x_data, y_data, 
                               yerr=y_err,
                               fmt=':', marker=marker, markersize=6, capsize=5, 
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
            ax.set_title(f'Max Seniority: {max_seniority}', fontsize=16, fontweight='bold')
            ax.grid(True, alpha=0.3, linestyle='--')
        
        # Create unified legend outside the subplot area on the middle right
        fig.legend(all_handles, all_labels, loc='center right', bbox_to_anchor=(1.0, 0.5), 
                   framealpha=0.9, fontsize=11, ncol=1)
        
        plt.tight_layout(rect=[0, 0, 0.85, 0.995])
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
                           fmt=':', marker=marker, markersize=6, capsize=5, 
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
                           fmt=':', marker=marker, markersize=6, capsize=5, 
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
