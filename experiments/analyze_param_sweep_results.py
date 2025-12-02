import ast, os, json, sys
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from scipy import stats
import numpy as np
import matplotlib.ticker as ticker
from itertools import combinations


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



def calculate_y_limits(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, chemical_accuracy, log_scale_in_y):
    all_y_values = []
    if  not log_scale_in_y:
        for _, df_group in dfs_just_no_pairs_false_only_numerical_cols.groupby(
            ["split_spins", "enrich_samples", "lowest_mo_csf", "highest_mo_csf"]):
            aggregated = df_group.groupby("shots").agg({
                "calculated_ground_state_energy": ["mean", "std"]
            })
            all_y_values.extend(aggregated['calculated_ground_state_energy']['mean'] + 
                            aggregated['calculated_ground_state_energy']['std'])
            all_y_values.extend(aggregated['calculated_ground_state_energy']['mean'] - 
                            aggregated['calculated_ground_state_energy']['std'])
        y_min, y_max = min(all_y_values), max(all_y_values) 
        y_margin = (y_max - y_min) * 0.1
        y_limits = [y_min - y_margin, y_max + y_margin]
    else:
        for _, df_group in dfs_just_no_pairs_false_only_numerical_cols.groupby(
            ["split_spins", "enrich_samples", "lowest_mo_csf", "highest_mo_csf"]):
            aggregated = df_group.groupby("shots").agg({
                "calculated_ground_state_energy": ["mean", "std"]
            })
            all_y_values.extend(
                abs(
                    (aggregated['calculated_ground_state_energy']['mean'] + aggregated['calculated_ground_state_energy']['std'])
                      - reference_energy)
                )
            all_y_values.extend(
                abs(
                    (aggregated['calculated_ground_state_energy']['mean'] - aggregated['calculated_ground_state_energy']['std'])
                      - reference_energy)
                )
        assert all(v > 0 for v in all_y_values), "All y-values must be positive for log scale"
        y_min, y_max = min(all_y_values), max(all_y_values) 
        epsilon = abs(y_max - y_min) * 0.1 / y_max
        y_limits = [min(y_min * (1 - epsilon), chemical_accuracy * 0.9), y_max * (1 + epsilon)]
    return y_limits

def plot_energy_vs_shots(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, chemical_accuracy, log_scale_in_x=True, log_scale_in_y=False):
    
    # First, collect all unique active spaces for consistent color mapping
    all_active_spaces = list(dfs_just_no_pairs_false_only_numerical_cols.groupby(
        ["lowest_mo_csf", "highest_mo_csf"]).groups.keys())
    colors = plt.cm.tab10(np.linspace(0, 1, len(all_active_spaces)))
    color_map = {space: color for space, color in zip(all_active_spaces, colors)}

    # Calculate global y-limits across all data
    y_limits = calculate_y_limits(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, chemical_accuracy, log_scale_in_y)
    
    # Create one figure per split_spins value
    for split_spins_value, df_split in dfs_just_no_pairs_false_only_numerical_cols.groupby("split_spins"):
        fig, axes = plt.subplots(1, 2, figsize=(20, 7))
        fig.suptitle(f'Energy vs Shots (Split Spins: {split_spins_value})', fontsize=16, fontweight='bold')
        
        # Create subplot for each enrich_samples value
        for idx, enrich_value in enumerate([True, False]):
            ax = axes[idx]
            df_enrich = df_split[df_split["enrich_samples"] == enrich_value]
            
            # Plot each active space with different colors
            for active_space, df_active in df_enrich.groupby(["lowest_mo_csf", "highest_mo_csf"]):
                aggregated_df = df_active.groupby("shots").agg({
                    "calculated_ground_state_energy": ["mean", "std"],
                    "energy_error": ["mean", "std"],
                    "Total SDs (post-split-spins)": "mean",
                    "Total SDs (pre-split-spins)": "mean",
                })
                
                label = f'Active Space MOs [{active_space[0]}, {active_space[1]}]'
                color = color_map[active_space]
                
                # Dotted line with transparency
                ax.errorbar(aggregated_df.index, 
                        aggregated_df['calculated_ground_state_energy']['mean'] if not log_scale_in_y else abs(aggregated_df['calculated_ground_state_energy']['mean'] - reference_energy), 
                        yerr=aggregated_df['calculated_ground_state_energy']['std'], 
                        fmt=':', marker='o', markersize=6, capsize=5, 
                        alpha=0.7, linewidth=1.5,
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

def plot_energy_vs_shots_and_seniority(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, chemical_accuracy, log_scale_in_x=True, log_scale_in_y=False, segregate_by_enrich_samples=True):
    
    # First, collect all unique active spaces for consistent color mapping
    all_active_spaces = list(dfs_just_no_pairs_false_only_numerical_cols.groupby(
        ["lowest_mo_csf", "highest_mo_csf"]).groups.keys())
    colors = plt.cm.tab10(np.linspace(0, 1, len(all_active_spaces)))
    color_map = {space: color for space, color in zip(all_active_spaces, colors)}
    
    # Create one figure per split_spins value
    for split_spins_value, df_split in dfs_just_no_pairs_false_only_numerical_cols.groupby("split_spins"):
        fig, axes = plt.subplots(4, 2, figsize=(22, 29)) if segregate_by_enrich_samples else plt.subplots(2, 2, figsize=(15, 12))
        fig.suptitle(f'Energy vs Shots (Split Spins: {split_spins_value})', fontsize=16, fontweight='bold', y=0.98) 

        group_keys = ["max_seniority", "enrich_samples"] if segregate_by_enrich_samples else ["max_seniority"]
        flag_1 = 0 
        flag_2 = 0
        for df_name, df in df_split.groupby(group_keys):
            max_seniority = df_name[0] if segregate_by_enrich_samples else df_name[0]
            enrich_samples = df_name[1] if segregate_by_enrich_samples else None
        
            ax = axes[max_seniority // 2, int(enrich_samples)] if segregate_by_enrich_samples else axes[flag_2, flag_1]
            flag_1 = (flag_1 + 1) % 2
            flag_2 = (flag_2 + 1) % 2 if flag_1 == 0 else flag_2

            # Plot each active space with different colors
            for active_space, df_active in df.groupby(["lowest_mo_csf", "highest_mo_csf"]):
                aggregated_df = df_active.groupby("shots").agg({
                    "calculated_ground_state_energy": ["mean", "std"],
                    "energy_error": ["mean", "std"],
                    "Total SDs (post-split-spins)": "mean",
                    "Total SDs (pre-split-spins)": "mean",
                })
                
                label = f'Active Space MOs [{active_space[0]}, {active_space[1]}]'
                color = color_map[active_space]
                
                # Dotted line with transparency
                ax.errorbar(aggregated_df.index, 
                        aggregated_df['calculated_ground_state_energy']['mean'] if not log_scale_in_y else abs(aggregated_df['calculated_ground_state_energy']['mean'] - reference_energy), 
                        yerr=aggregated_df['calculated_ground_state_energy']['std'], 
                        fmt=':', marker='o', markersize=6, capsize=5, 
                        alpha=0.7, linewidth=1.5,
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
            y_limits = calculate_y_limits(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, chemical_accuracy, log_scale_in_y)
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


def plot_energy_vs_num_sds(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, chemical_accuracy, log_scale_in_x=True, log_scale_in_y=False, group_by_shots=False):
    
    # First, collect all unique active spaces for consistent color mapping
    all_active_spaces = list(dfs_just_no_pairs_false_only_numerical_cols.groupby(
        ["lowest_mo_csf", "highest_mo_csf"]).groups.keys())
    colors = plt.cm.tab10(np.linspace(0, 1, len(all_active_spaces)))
    color_map = {space: color for space, color in zip(all_active_spaces, colors)}

    # Calculate global y-limits across all data
    y_limits = calculate_y_limits(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, chemical_accuracy, log_scale_in_y)
    
    for split_spins_value, df_split in dfs_just_no_pairs_false_only_numerical_cols.groupby("split_spins"):
        fig, axes = plt.subplots(1, 2, figsize=(20, 7))
        fig.suptitle(f'Energy vs Num Unique SDs Sampled (Split Spins: {split_spins_value})', fontsize=16, fontweight='bold')
        
        # Create subplot for each enrich_samples value
        for idx, enrich_value in enumerate([True, False]):
            ax = axes[idx]
            df_enrich = df_split[df_split["enrich_samples"] == enrich_value]
            
            # Plot each active space with different colors
            for active_space, df_active in df_enrich.groupby(["lowest_mo_csf", "highest_mo_csf"]):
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
                
                label = f'Active Space MOs [{active_space[0]}, {active_space[1]}]'
                color = color_map[active_space]
                
                # Dotted line with transparency
                y_data = aggregated_df['calculated_ground_state_energy']['mean'] if not log_scale_in_y else abs(aggregated_df['calculated_ground_state_energy']['mean'] - reference_energy)
                y_err = aggregated_df['calculated_ground_state_energy']['std']
                
                if x_err is not None:
                    ax.errorbar(x_data, y_data, 
                               yerr=y_err, xerr=x_err,
                               fmt=':', marker='o', markersize=6, capsize=5, 
                               alpha=0.7, linewidth=1.5,
                               label=label, color=color)
                else:
                    ax.errorbar(x_data, y_data, 
                               yerr=y_err,
                               fmt=':', marker='o', markersize=6, capsize=5, 
                               alpha=0.7, linewidth=1.5,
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

def plot_energy_vs_num_sds_and_seniority_both_split_spins(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, chemical_accuracy, log_scale_in_x=True, log_scale_in_y=False, segregate_by_enrich_samples=True, group_by_shots=False):
    
    # First, collect all unique active spaces for consistent color mapping
    all_active_spaces = list(dfs_just_no_pairs_false_only_numerical_cols.groupby(
        ["lowest_mo_csf", "highest_mo_csf"]).groups.keys())
    
    # Two different color maps for split_spins True and False
    colors_1 = plt.cm.winter(np.linspace(0, 1, len(all_active_spaces)))
    color_map_split_true = {space: color for space, color in zip(all_active_spaces, colors_1)}
    
    colors_2 = plt.cm.Wistia(np.linspace(0, 1, len(all_active_spaces)))
    color_map_split_false = {space: color for space, color in zip(all_active_spaces, colors_2)}
    
    # Calculate global y-limits across all data
    y_limits = calculate_y_limits(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, chemical_accuracy, log_scale_in_y)
    
    # Create figure based on segregation option
    if segregate_by_enrich_samples:
        # 4 rows (max_seniority: 0, 2, 4, 6) x 2 cols (enrich_samples: True, False)
        fig, axes = plt.subplots(4, 2, figsize=(22, 29))
        fig.suptitle('Energy vs Num Unique SDs Sampled (Both Split Spins Values)', fontsize=18, fontweight='bold', y=0.995)
        
        group_keys = ["max_seniority", "enrich_samples"]
        for (max_seniority, enrich_samples), df_group in dfs_just_no_pairs_false_only_numerical_cols.groupby(group_keys):
            ax = axes[max_seniority // 2, int(enrich_samples)]
            
            # Plot each combination of split_spins and active_space
            for (split_spins_value, lowest_mo_csf, highest_mo_csf), df_active in df_group.groupby(["split_spins", "lowest_mo_csf", "highest_mo_csf"]):
                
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
                
                label = f'Active Space MOs [{lowest_mo_csf}, {highest_mo_csf}], Split Spins: {split_spins_value}'
                color = color_map_split_true[(lowest_mo_csf, highest_mo_csf)] if split_spins_value else color_map_split_false[(lowest_mo_csf, highest_mo_csf)]
                marker = 'o' if split_spins_value else 's'
                
                # Calculate y data based on log scale option
                y_data = aggregated_df['calculated_ground_state_energy']['mean'] if not log_scale_in_y else abs(aggregated_df['calculated_ground_state_energy']['mean'] - reference_energy)
                y_err = aggregated_df['calculated_ground_state_energy']['std']
                
                # Plot with or without x error bars
                if x_err is not None:
                    ax.errorbar(x_data, y_data, 
                               yerr=y_err, xerr=x_err,
                               fmt=':', marker=marker, markersize=6, capsize=5, 
                               alpha=0.7, linewidth=1.5,
                               label=label, color=color)
                else:
                    ax.errorbar(x_data, y_data, 
                               yerr=y_err,
                               fmt=':', marker=marker, markersize=6, capsize=5, 
                               alpha=0.7, linewidth=1.5,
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
            ax.set_title(f'Max Seniority: {max_seniority}, Complete CSFs in post-processing: {enrich_samples}', fontsize=14, fontweight='bold')
            ax.legend(loc='best', framealpha=0.9, fontsize=9)
            ax.grid(True, alpha=0.3, linestyle='--')
        
        plt.tight_layout(rect=[0, 0, 1, 0.995])
        plt.show()
    
    else:
        # 2 rows x 2 cols (max_seniority rows, enrich_samples cols) - without segregating by enrich_samples in structure
        fig, axes = plt.subplots(2, 2, figsize=(20, 14))
        fig.suptitle('Energy vs Num Unique SDs Sampled (Both Split Spins Values)', fontsize=16, fontweight='bold', y=0.995)
        
        group_keys = ["max_seniority"]
        flag_1 = 0 
        flag_2 = 0
        for max_seniority, df_group in dfs_just_no_pairs_false_only_numerical_cols.groupby(group_keys):
            ax = axes[flag_2, flag_1]
            flag_1 = (flag_1 + 1) % 2
            flag_2 = (flag_2 + 1) % 2 if flag_1 == 0 else flag_2
            
            # Plot each combination of split_spins and active_space
            for (split_spins_value, lowest_mo_csf, highest_mo_csf), df_active in df_group.groupby(["split_spins", "lowest_mo_csf", "highest_mo_csf"]):
                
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
                
                label = f'Active Space MOs [{lowest_mo_csf}, {highest_mo_csf}], Split Spins: {split_spins_value}'
                color = color_map_split_true[(lowest_mo_csf, highest_mo_csf)] if split_spins_value else color_map_split_false[(lowest_mo_csf, highest_mo_csf)]
                marker = 'o' if split_spins_value else 's'
                
                # Calculate y data based on log scale option
                y_data = aggregated_df['calculated_ground_state_energy']['mean'] if not log_scale_in_y else abs(aggregated_df['calculated_ground_state_energy']['mean'] - reference_energy)
                y_err = aggregated_df['calculated_ground_state_energy']['std']
                
                # Plot with or without x error bars
                if x_err is not None:
                    ax.errorbar(x_data, y_data, 
                               yerr=y_err, xerr=x_err,
                               fmt=':', marker=marker, markersize=6, capsize=5, 
                               alpha=0.7, linewidth=1.5,
                               label=label, color=color)
                else:
                    ax.errorbar(x_data, y_data, 
                               yerr=y_err,
                               fmt=':', marker=marker, markersize=6, capsize=5, 
                               alpha=0.7, linewidth=1.5,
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
            ax.set_title(f'Max Seniority: {max_seniority}', fontsize=14, fontweight='bold')
            ax.legend(loc='best', framealpha=0.9)
            ax.grid(True, alpha=0.3, linestyle='--')
        
        plt.tight_layout(rect=[0, 0, 1, 0.995])
        plt.show()


def plot_num_sds_vs_shots_both_split_spins(dfs_just_no_pairs_false_only_numerical_cols, reference_energy, chemical_accuracy, log_scale_in_x=True, log_scale_in_y=True, segregate_by_enrich_samples=True):
    
    # First, collect all unique active spaces for consistent color mapping
    all_active_spaces = list(dfs_just_no_pairs_false_only_numerical_cols.groupby(
        ["lowest_mo_csf", "highest_mo_csf"]).groups.keys())
    
    # Two different color maps for split_spins True and False
    colors_1 = plt.cm.winter(np.linspace(0, 1, len(all_active_spaces)))
    color_map_split_true = {space: color for space, color in zip(all_active_spaces, colors_1)}
    
    colors_2 = plt.cm.Wistia(np.linspace(0, 1, len(all_active_spaces)))
    color_map_split_false = {space: color for space, color in zip(all_active_spaces, colors_2)}
    
    # Create figure based on segregation option
    if segregate_by_enrich_samples:
        # 4 rows (max_seniority: 0, 2, 4, 6) x 2 cols (enrich_samples: True, False)
        fig, axes = plt.subplots(4, 2, figsize=(22, 29))
        fig.suptitle('Problem Size vs Shots (Both Split Spins Values)', fontsize=18, fontweight='bold', y=0.995)
        
        group_keys = ["max_seniority", "enrich_samples"]
        for (max_seniority, enrich_samples), df_group in dfs_just_no_pairs_false_only_numerical_cols.groupby(group_keys):
            ax = axes[max_seniority // 2, int(enrich_samples)]
            
            # Plot each combination of split_spins and active_space
            for (split_spins_value, lowest_mo_csf, highest_mo_csf), df_active in df_group.groupby(["split_spins", "lowest_mo_csf", "highest_mo_csf"]):
                
                # Group by shots, then get mean and std of SD counts
                aggregated_df = df_active.groupby("shots").agg({
                    "Total SDs (post-split-spins)": ["mean", "std"],
                    "Total SDs (pre-split-spins)": ["mean", "std"],
                })
                
                x_data = aggregated_df.index  # shots
                y_data = aggregated_df['Total SDs (post-split-spins)']['mean'] if split_spins_value else aggregated_df['Total SDs (pre-split-spins)']['mean']
                y_err = aggregated_df['Total SDs (post-split-spins)']['std'] if split_spins_value else aggregated_df['Total SDs (pre-split-spins)']['std']
                
                label = f'Active Space MOs [{lowest_mo_csf}, {highest_mo_csf}], Split Spins: {split_spins_value}'
                color = color_map_split_true[(lowest_mo_csf, highest_mo_csf)] if split_spins_value else color_map_split_false[(lowest_mo_csf, highest_mo_csf)]
                marker = 'o' if split_spins_value else 's'
                
                # Plot with error bars
                ax.errorbar(x_data, y_data, 
                           yerr=y_err,
                           fmt=':', marker=marker, markersize=6, capsize=5, 
                           alpha=0.7, linewidth=1.5,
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
        fig.suptitle('Problem Size vs Shots (Both Split Spins Values)', fontsize=16, fontweight='bold', y=0.995)
        
        group_keys = ["max_seniority"]
        flag_1 = 0 
        flag_2 = 0
        for max_seniority, df_group in dfs_just_no_pairs_false_only_numerical_cols.groupby(group_keys):
            ax = axes[flag_2, flag_1]
            flag_1 = (flag_1 + 1) % 2
            flag_2 = (flag_2 + 1) % 2 if flag_1 == 0 else flag_2
            
            # Plot each combination of split_spins and active_space
            for (split_spins_value, lowest_mo_csf, highest_mo_csf), df_active in df_group.groupby(["split_spins", "lowest_mo_csf", "highest_mo_csf"]):
                
                # Group by shots, then get mean and std of SD counts
                aggregated_df = df_active.groupby("shots").agg({
                    "Total SDs (post-split-spins)": ["mean", "std"],
                    "Total SDs (pre-split-spins)": ["mean", "std"],
                })
                
                x_data = aggregated_df.index  # shots
                y_data = aggregated_df['Total SDs (post-split-spins)']['mean'] if split_spins_value else aggregated_df['Total SDs (pre-split-spins)']['mean']
                y_err = aggregated_df['Total SDs (post-split-spins)']['std'] if split_spins_value else aggregated_df['Total SDs (pre-split-spins)']['std']
                
                label = f'Active Space MOs [{lowest_mo_csf}, {highest_mo_csf}], Split Spins: {split_spins_value}'
                color = color_map_split_true[(lowest_mo_csf, highest_mo_csf)] if split_spins_value else color_map_split_false[(lowest_mo_csf, highest_mo_csf)]
                marker = 'o' if split_spins_value else 's'
                
                # Plot with error bars
                ax.errorbar(x_data, y_data, 
                           yerr=y_err,
                           fmt=':', marker=marker, markersize=6, capsize=5, 
                           alpha=0.7, linewidth=1.5,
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