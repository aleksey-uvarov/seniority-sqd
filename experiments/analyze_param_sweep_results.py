import ast, os, json, sys
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from scipy import stats
import numpy as np
import matplotlib.ticker as ticker
from itertools import combinations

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

Color schemes for AVO (customizable via get_avo_color_schemes):
- AVO=True: Circle markers ('o'), darker colors, higher alpha
- AVO=False: Triangle/square markers, lighter colors, lower alpha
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


def get_default_color_palettes():
    """
    Get default color palettes for binary parameters.
    
    Returns
    -------
    dict
        Dictionary mapping parameter names to (true_palette, false_palette) tuples
    """
    return {
        'avo': (plt.cm.Blues, plt.cm.Oranges),
        'split_spins': (plt.cm.winter, plt.cm.Wistia),
        'enrich_samples': (plt.cm.Greens, plt.cm.Purples)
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


def get_avo_color_schemes():
    """
    Get complementary color schemes for AVO True and False values.
    
    Returns two colormaps that can be used for distinguishing AVO parameter values.
    These can be easily customized by changing the colormap names.
    
    Returns
    -------
    tuple
        (colormap_for_avo_true, colormap_for_avo_false)
    """
    # Using complementary color schemes - can be easily changed
    colormap_avo_true = plt.cm.Blues  # Cool colors for AVO=True
    colormap_avo_false = plt.cm.Oranges  # Warm colors for AVO=False
    return colormap_avo_true, colormap_avo_false


def get_color_and_marker_for_avo(avo_value, base_color, marker_true='o', marker_false='s'):
    """
    Get modified color and marker based on AVO value.
    
    Parameters
    ----------
    avo_value : bool or None
        The AVO parameter value
    base_color : color
        The base color to modify
    marker_true : str, optional
        Marker style for AVO=True (default: 'o')
    marker_false : str, optional
        Marker style for AVO=False (default: 's')
    
    Returns
    -------
    tuple
        (color, marker, alpha) - modified color, marker style, and transparency
    """
    if avo_value is None:
        return base_color, 'o', 1.0
    elif avo_value:
        # AVO=True: use base color with circle marker
        return base_color, marker_true, 1.0
    else:
        # AVO=False: use lighter version of base color with square marker
        # Convert to RGBA and lighten
        rgba = plt.matplotlib.colors.to_rgba(base_color)
        lighter_rgba = tuple(min(1.0, c + 0.3) for c in rgba[:3]) + (rgba[3],)
        return lighter_rgba, marker_false, 1.0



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

def plot_energy_vs_shots(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, chemical_accuracy, 
                         log_scale_in_x=True, log_scale_in_y=False, segregate_by_avo=False,
                         avo_true_palette=None, avo_false_palette=None):
    """
    Plot ground state energy vs number of shots for different parameter configurations.
    
    Creates separate subplots for each split_spins value, with columns for enrich_samples values.
    When segregate_by_avo is True, uses different colors/markers for AVO values instead of 
    creating separate figures.
    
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
    segregate_by_avo : bool, optional
        Use different colors/markers for each avo value (default: False)
    avo_true_palette : colormap, dict, or callable, optional
        Color palette for AVO=True (default: Blues)
    avo_false_palette : colormap, dict, or callable, optional
        Color palette for AVO=False (default: Oranges)
    """
    
    # First, collect all unique active spaces for consistent color mapping
    all_active_spaces = list(dfs_just_no_pairs_false_only_numerical_cols.groupby(
        ["lowest_mo_csf", "highest_mo_csf"]).groups.keys())
    
    # Create color maps based on whether we're segregating by AVO
    if segregate_by_avo and "avo" in dfs_just_no_pairs_false_only_numerical_cols.columns:
        # Set defaults for AVO palettes
        if avo_true_palette is None:
            avo_true_palette = plt.cm.Blues
        if avo_false_palette is None:
            avo_false_palette = plt.cm.Oranges
        
        color_map_avo_true = create_color_mapping(all_active_spaces, avo_true_palette)
        color_map_avo_false = create_color_mapping(all_active_spaces, avo_false_palette)
        color_map_avo_default = None  # Not used in this case
    else:
        # Use default palette when not segregating by AVO
        default_palette = avo_true_palette if avo_true_palette is not None else plt.cm.tab10
        color_map_avo_default = create_color_mapping(all_active_spaces, default_palette)
        color_map_avo_true = None
        color_map_avo_false = None

    # Calculate global y-limits across all data
    y_limits = calculate_y_limits(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, chemical_accuracy, log_scale_in_y, include_avo=segregate_by_avo)
    
    # Create one figure per split_spins value
    for split_spins_value, df_split in dfs_just_no_pairs_false_only_numerical_cols.groupby("split_spins"):
        fig, axes = plt.subplots(1, 2, figsize=(20, 7))
        title = f'Energy vs Shots (Split Spins: {split_spins_value})'
        fig.suptitle(title, fontsize=16, fontweight='bold')
        
        # Create subplot for each enrich_samples value
        for idx, enrich_value in enumerate([True, False]):
            ax = axes[idx]
            df_enrich = df_split[df_split["enrich_samples"] == enrich_value]
            
            # Determine grouping based on whether we're segregating by avo
            if segregate_by_avo and "avo" in df_enrich.columns:
                group_keys = ["lowest_mo_csf", "highest_mo_csf", "avo"]
            else:
                group_keys = ["lowest_mo_csf", "highest_mo_csf"]
            
            # Sort groups so AVO=True appears first in legend
            grouped = df_enrich.groupby(group_keys)
            if segregate_by_avo and "avo" in df_enrich.columns:
                sorted_groups = sorted(grouped, key=lambda x: (not x[0][2], x[0][0], x[0][1]))  # Sort by AVO desc, then active space
            else:
                sorted_groups = sorted(grouped, key=lambda x: (x[0][0], x[0][1]))
            
            # Plot each active space (and avo if segregating) with different colors
            for group_values, df_active in sorted_groups:
                if segregate_by_avo and "avo" in df_enrich.columns:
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
            ax.set_ylim(y_limits)
            
            # Formatting
            ax.set_xlabel('Shots', fontsize=13, fontweight='bold')
            ax.set_ylabel('Calculated Ground State Energy (Hartree)' if not log_scale_in_y else 'Absolute Energy Error (Hartree)', fontsize=13, fontweight='bold')

            ax.set_title(f'Complete CSFs in post-processing: {enrich_value}', fontsize=14, fontweight='bold')
            ax.legend(loc='best', framealpha=0.9)
            ax.grid(True, alpha=0.3, linestyle='--')
        
        plt.tight_layout()
        plt.show()

def plot_energy_vs_shots_and_seniority(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, chemical_accuracy, 
                                       log_scale_in_x=True, log_scale_in_y=False, segregate_by_enrich_samples=True, 
                                       segregate_by_avo=False,
                                       avo_true_palette=None, avo_false_palette=None):
    """
    Plot ground state energy vs shots, segregated by max_seniority.
    
    Creates subplots for each max_seniority value, optionally also segregating by enrich_samples.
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
    segregate_by_avo : bool, optional
        Use different colors/markers for each avo value (default: False)
    avo_true_palette : colormap, dict, or callable, optional
        Color palette for AVO=True (default: Blues)
    avo_false_palette : colormap, dict, or callable, optional
        Color palette for AVO=False (default: Oranges)
    """
    
    # First, collect all unique active spaces for consistent color mapping
    all_active_spaces = list(dfs_just_no_pairs_false_only_numerical_cols.groupby(
        ["lowest_mo_csf", "highest_mo_csf"]).groups.keys())
    
    # Create color maps based on whether we're segregating by AVO
    if segregate_by_avo and "avo" in dfs_just_no_pairs_false_only_numerical_cols.columns:
        # Set defaults for AVO palettes
        if avo_true_palette is None:
            avo_true_palette = plt.cm.Blues
        if avo_false_palette is None:
            avo_false_palette = plt.cm.Oranges
        
        color_map_avo_true = create_color_mapping(all_active_spaces, avo_true_palette)
        color_map_avo_false = create_color_mapping(all_active_spaces, avo_false_palette)
        color_map_avo_default = None  # Not used in this case
    else:
        # Use default palette when not segregating by AVO
        default_palette = avo_true_palette if avo_true_palette is not None else plt.cm.tab10
        color_map_avo_default = create_color_mapping(all_active_spaces, default_palette)
        color_map_avo_true = None
        color_map_avo_false = None
    
    # Create one figure per split_spins value
    for split_spins_value, df_split in dfs_just_no_pairs_false_only_numerical_cols.groupby("split_spins"):
        fig, axes = plt.subplots(4, 2, figsize=(22, 29)) if segregate_by_enrich_samples else plt.subplots(2, 2, figsize=(15, 12))
        title = f'Energy vs Shots (Split Spins: {split_spins_value})'
        fig.suptitle(title, fontsize=16, fontweight='bold', y=0.98) 

        group_keys = ["max_seniority", "enrich_samples"] if segregate_by_enrich_samples else ["max_seniority"]
        flag_1 = 0 
        flag_2 = 0
        for df_name, df in df_split.groupby(group_keys):
            max_seniority = df_name[0] if segregate_by_enrich_samples else df_name[0]
            enrich_samples = df_name[1] if segregate_by_enrich_samples else None
        
            ax = axes[max_seniority // 2, int(enrich_samples)] if segregate_by_enrich_samples else axes[flag_2, flag_1]
            flag_1 = (flag_1 + 1) % 2
            flag_2 = (flag_2 + 1) % 2 if flag_1 == 0 else flag_2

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
                print("Plotting reference energy line for log scale y-axis")
                ax.axhline(y=chemical_accuracy, color='red', linestyle='--', linewidth=2, label='Chemical Accuracy', zorder=1)
            # Set consistent y-limits across all plots
            y_limits = calculate_y_limits(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, chemical_accuracy, log_scale_in_y, include_avo=segregate_by_avo)
            ax.set_ylim(y_limits)
            # Formatting
            ax.set_xlabel('Shots', fontsize=13, fontweight='bold')
            ax.set_ylabel('Calculated Ground State Energy (Hartree)' if not log_scale_in_y else 'Absolute Energy Error (Hartree)', fontsize=13, fontweight='bold')
            if segregate_by_enrich_samples:
                ax.set_title(f'Max Seniority: {max_seniority}, Complete CSFs in post-processing: {enrich_samples}', fontsize=14, fontweight='bold')
            else:
                ax.set_title(f'Max Seniority: {max_seniority}', fontsize=14, fontweight='bold')
            ax.legend(loc='best', framealpha=0.9)

            ax.grid(True, alpha=0.3, linestyle='--')


        plt.tight_layout(rect=[0, 0, 1, 0.96]) 
        plt.show()


def plot_energy_vs_num_sds(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, chemical_accuracy, 
                           log_scale_in_x=True, log_scale_in_y=False, group_by_shots=False, 
                           segregate_by_avo=False,
                           avo_true_palette=None, avo_false_palette=None):
    """
    Plot ground state energy vs number of unique sampled SDs.
    
    Creates subplots for each split_spins value with columns for enrich_samples values.
    When segregate_by_avo is True, uses different colors/markers for AVO values instead of 
    creating separate figures.
    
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
    avo_true_palette : colormap, dict, or callable, optional
        Color palette for AVO=True (default: Blues)
    avo_false_palette : colormap, dict, or callable, optional
        Color palette for AVO=False (default: Oranges)
    """
    
    # First, collect all unique active spaces for consistent color mapping
    all_active_spaces = list(dfs_just_no_pairs_false_only_numerical_cols.groupby(
        ["lowest_mo_csf", "highest_mo_csf"]).groups.keys())
    
    # Create color maps based on whether we're segregating by AVO
    if segregate_by_avo and "avo" in dfs_just_no_pairs_false_only_numerical_cols.columns:
        # Set defaults for AVO palettes
        if avo_true_palette is None:
            avo_true_palette = plt.cm.Blues
        if avo_false_palette is None:
            avo_false_palette = plt.cm.Oranges
        
        color_map_avo_true = create_color_mapping(all_active_spaces, avo_true_palette)
        color_map_avo_false = create_color_mapping(all_active_spaces, avo_false_palette)
        color_map_avo_default = None  # Not used in this case
    else:
        # Use default palette when not segregating by AVO
        default_palette = avo_true_palette if avo_true_palette is not None else plt.cm.tab10
        color_map_avo_default = create_color_mapping(all_active_spaces, default_palette)
        color_map_avo_true = None
        color_map_avo_false = None

    # Calculate global y-limits across all data
    y_limits = calculate_y_limits(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, chemical_accuracy, log_scale_in_y, include_avo=segregate_by_avo)
    
    for split_spins_value, df_split in dfs_just_no_pairs_false_only_numerical_cols.groupby("split_spins"):
        fig, axes = plt.subplots(1, 2, figsize=(20, 7))
        title = f'Energy vs Num Unique SDs Sampled (Split Spins: {split_spins_value})'
        fig.suptitle(title, fontsize=16, fontweight='bold')
        
        # Create subplot for each enrich_samples value
        for idx, enrich_value in enumerate([True, False]):
            ax = axes[idx]
            df_enrich = df_split[df_split["enrich_samples"] == enrich_value]
            
            # Determine grouping based on whether we're segregating by avo
            if segregate_by_avo and "avo" in df_enrich.columns:
                group_keys = ["lowest_mo_csf", "highest_mo_csf", "avo"]
            else:
                group_keys = ["lowest_mo_csf", "highest_mo_csf"]
            
            # Sort groups so AVO=True appears first in legend
            grouped = df_enrich.groupby(group_keys)
            if segregate_by_avo and "avo" in df_enrich.columns:
                sorted_groups = sorted(grouped, key=lambda x: (not x[0][2], x[0][0], x[0][1]))  # Sort by AVO desc, then active space
            else:
                sorted_groups = sorted(grouped, key=lambda x: (x[0][0], x[0][1]))
            
            # Plot each active space (and avo if segregating) with different colors
            for group_values, df_active in sorted_groups:
                if segregate_by_avo and "avo" in df_enrich.columns:
                    active_space = (group_values[0], group_values[1])
                    avo_value = group_values[2]
                else:
                    active_space = group_values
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
            ax.set_xlabel('Final Problem Dimension', fontsize=13, fontweight='bold')
            ax.set_ylabel('Calculated Ground State Energy (Hartree)' if not log_scale_in_y else 'Absolute Energy Error (Hartree)', fontsize=13, fontweight='bold')
            ax.set_title(f'Complete CSFs in post-processing: {enrich_value}', fontsize=14, fontweight='bold')
            ax.legend(loc='best', framealpha=0.9)
            ax.grid(True, alpha=0.3, linestyle='--')
        
        plt.tight_layout()
        plt.show()

def plot_energy_vs_num_sds_and_seniority_both_split_spins(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, 
                                                          chemical_accuracy, log_scale_in_x=True, log_scale_in_y=False, 
                                                          segregate_by_enrich_samples=True, group_by_shots=False, 
                                                          segregate_by_avo=False,
                                                          avo_true_split_true_palette=None, 
                                                          avo_true_split_false_palette=None,
                                                          avo_false_split_true_palette=None, 
                                                          avo_false_split_false_palette=None):
    """
    Plot ground state energy vs number of unique SDs, showing both split_spins values together.
    
    Segregates by max_seniority and optionally by enrich_samples.
    Uses different color schemes for each combination of split_spins and AVO values.
    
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
    avo_true_split_true_palette : colormap, dict, or callable, optional
        Color palette for AVO=True, split_spins=True (default: winter)
    avo_true_split_false_palette : colormap, dict, or callable, optional
        Color palette for AVO=True, split_spins=False (default: Wistia)
    avo_false_split_true_palette : colormap, dict, or callable, optional
        Color palette for AVO=False, split_spins=True (default: Greens)
    avo_false_split_false_palette : colormap, dict, or callable, optional
        Color palette for AVO=False, split_spins=False (default: Oranges)
    """
    
    # First, collect all unique active spaces for consistent color mapping
    all_active_spaces = list(dfs_just_no_pairs_false_only_numerical_cols.groupby(
        ["lowest_mo_csf", "highest_mo_csf"]).groups.keys())
    
    # Create 4 different color maps for the 2x2 combinations
    if segregate_by_avo and "avo" in dfs_just_no_pairs_false_only_numerical_cols.columns:
        # Set defaults for all 4 palette combinations
        if avo_true_split_true_palette is None:
            avo_true_split_true_palette = plt.cm.winter
        if avo_true_split_false_palette is None:
            avo_true_split_false_palette = plt.cm.Wistia
        if avo_false_split_true_palette is None:
            avo_false_split_true_palette = plt.cm.Greens
        if avo_false_split_false_palette is None:
            avo_false_split_false_palette = plt.cm.Oranges
        
        color_map_avo_true_split_true = create_color_mapping(all_active_spaces, avo_true_split_true_palette)
        color_map_avo_true_split_false = create_color_mapping(all_active_spaces, avo_true_split_false_palette)
        color_map_avo_false_split_true = create_color_mapping(all_active_spaces, avo_false_split_true_palette)
        color_map_avo_false_split_false = create_color_mapping(all_active_spaces, avo_false_split_false_palette)
    else:
        # Fallback: use only split_spins distinction when not segregating by AVO
        if avo_false_split_true_palette is None:
            avo_false_split_true_palette = plt.cm.winter
        if avo_false_split_false_palette is None:
            avo_false_split_false_palette = plt.cm.Wistia
        
        color_map_split_true = create_color_mapping(all_active_spaces, avo_false_split_true_palette)
        color_map_split_false = create_color_mapping(all_active_spaces, avo_false_split_false_palette)
    
    # Calculate global y-limits across all data
    y_limits = calculate_y_limits(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, chemical_accuracy, log_scale_in_y, include_avo=segregate_by_avo)
    
    # Create figure based on segregation option
    if segregate_by_enrich_samples:
        # 4 rows (max_seniority: 0, 2, 4, 6) x 2 cols (enrich_samples: True, False)
        fig, axes = plt.subplots(4, 2, figsize=(22, 29))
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
                    marker = 'o'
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
                    ax.errorbar(x_data, y_data, 
                               yerr=y_err, xerr=x_err,
                               fmt=':', marker=marker, markersize=6, capsize=5, 
                               alpha=alpha, linewidth=1.5,
                               label=label, color=base_color)
                else:
                    ax.errorbar(x_data, y_data, 
                               yerr=y_err,
                               fmt=':', marker=marker, markersize=6, capsize=5, 
                               alpha=alpha, linewidth=1.5,
                               label=label, color=base_color)
            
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
            ax.set_xlabel('Final Problem Dimension', fontsize=13, fontweight='bold')
            ax.set_ylabel('Calculated Ground State Energy (Hartree)' if not log_scale_in_y else 'Absolute Energy Error (Hartree)', fontsize=13, fontweight='bold')
            ax.set_title(f'Max Seniority: {max_seniority}, Complete CSFs in post-processing: {enrich_samples}', fontsize=14, fontweight='bold')
            ax.legend(loc='best', framealpha=0.9, fontsize=9)
            ax.grid(True, alpha=0.3, linestyle='--')
        
        plt.tight_layout(rect=[0, 0, 1, 0.995])
        plt.show()
    
    else:
        # 2 rows x 2 cols (max_seniority rows) - without segregating by enrich_samples in structure
        fig, axes = plt.subplots(2, 2, figsize=(20, 14))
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
                    ax.errorbar(x_data, y_data, 
                               yerr=y_err, xerr=x_err,
                               fmt=':', marker=marker, markersize=6, capsize=5, 
                               alpha=alpha, linewidth=1.5,
                               label=label, color=base_color)
                else:
                    ax.errorbar(x_data, y_data, 
                               yerr=y_err,
                               fmt=':', marker=marker, markersize=6, capsize=5, 
                               alpha=alpha, linewidth=1.5,
                               label=label, color=base_color)
            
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
            ax.set_xlabel('Final Problem Dimension', fontsize=13, fontweight='bold')
            ax.set_ylabel('Calculated Ground State Energy (Hartree)' if not log_scale_in_y else 'Absolute Energy Error (Hartree)', fontsize=13, fontweight='bold')
            ax.set_title(f'Max Seniority: {max_seniority}', fontsize=14, fontweight='bold')
            ax.legend(loc='best', framealpha=0.9)
            ax.grid(True, alpha=0.3, linestyle='--')
        
        plt.tight_layout(rect=[0, 0, 1, 0.995])
        plt.show()


def plot_num_sds_vs_shots_both_split_spins(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, 
                                           chemical_accuracy, log_scale_in_x=True, log_scale_in_y=True, 
                                           segregate_by_enrich_samples=True, segregate_by_avo=False,
                                           avo_true_split_true_palette=None, 
                                           avo_true_split_false_palette=None,
                                           avo_false_split_true_palette=None, 
                                           avo_false_split_false_palette=None):
    """
    Plot problem size (number of SDs) vs shots, showing both split_spins values together.
    
    Segregates by max_seniority and optionally by enrich_samples.
    Uses different color schemes for each combination of split_spins and AVO values.
    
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
    avo_true_split_true_palette : colormap, dict, or callable, optional
        Color palette for AVO=True, split_spins=True (default: winter)
    avo_true_split_false_palette : colormap, dict, or callable, optional
        Color palette for AVO=True, split_spins=False (default: Wistia)
    avo_false_split_true_palette : colormap, dict, or callable, optional
        Color palette for AVO=False, split_spins=True (default: Greens)
    avo_false_split_false_palette : colormap, dict, or callable, optional
        Color palette for AVO=False, split_spins=False (default: Oranges)
    """
    
    # First, collect all unique active spaces for consistent color mapping
    all_active_spaces = list(dfs_just_no_pairs_false_only_numerical_cols.groupby(
        ["lowest_mo_csf", "highest_mo_csf"]).groups.keys())
    
    # Create 4 different color maps for the 2x2 combinations
    if segregate_by_avo and "avo" in dfs_just_no_pairs_false_only_numerical_cols.columns:
        # Set defaults for all 4 palette combinations
        if avo_true_split_true_palette is None:
            avo_true_split_true_palette = plt.cm.winter
        if avo_true_split_false_palette is None:
            avo_true_split_false_palette = plt.cm.Wistia
        if avo_false_split_true_palette is None:
            avo_false_split_true_palette = plt.cm.Greens
        if avo_false_split_false_palette is None:
            avo_false_split_false_palette = plt.cm.Oranges
        
        color_map_avo_true_split_true = create_color_mapping(all_active_spaces, avo_true_split_true_palette)
        color_map_avo_true_split_false = create_color_mapping(all_active_spaces, avo_true_split_false_palette)
        color_map_avo_false_split_true = create_color_mapping(all_active_spaces, avo_false_split_true_palette)
        color_map_avo_false_split_false = create_color_mapping(all_active_spaces, avo_false_split_false_palette)
    else:
        # Fallback: use only split_spins distinction when not segregating by AVO
        if avo_false_split_true_palette is None:
            avo_false_split_true_palette = plt.cm.winter
        if avo_false_split_false_palette is None:
            avo_false_split_false_palette = plt.cm.Wistia
        
        color_map_split_true = create_color_mapping(all_active_spaces, avo_false_split_true_palette)
        color_map_split_false = create_color_mapping(all_active_spaces, avo_false_split_false_palette)
    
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
            ax.set_xlabel('Shots', fontsize=13, fontweight='bold')
            ax.set_ylabel('Final Problem Dimension (Total SDs)', fontsize=13, fontweight='bold')
            ax.set_title(f'Max Seniority: {max_seniority}, Complete CSFs in post-processing: {enrich_samples}', fontsize=14, fontweight='bold')
            ax.legend(loc='best', framealpha=0.9, fontsize=9)
            ax.grid(True, alpha=0.3, linestyle='--')
        
        plt.tight_layout(rect=[0, 0, 1, 0.995])
        plt.show()
    
    else:
        # 2 rows x 2 cols (max_seniority)
        fig, axes = plt.subplots(2, 2, figsize=(20, 14))
        title = 'Problem Size vs Shots (Both Split Spins Values)'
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
            ax.set_xlabel('Shots', fontsize=13, fontweight='bold')
            ax.set_ylabel('Final Problem Dimension (Total SDs)', fontsize=13, fontweight='bold')
            ax.set_title(f'Max Seniority: {max_seniority}', fontsize=14, fontweight='bold')
            ax.legend(loc='best', framealpha=0.9)
            ax.grid(True, alpha=0.3, linestyle='--')
        
        plt.tight_layout(rect=[0, 0, 1, 0.995])
        plt.show()
