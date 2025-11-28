import ast, os, json, sys
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from scipy import stats
import numpy as np
import matplotlib.ticker as ticker
from itertools import combinations


def read_into_df(json_file_path: str) -> pd.DataFrame:
    """Reads a file with multiple concatenated JSON objects into a pandas DataFrame."""
    try:
        with open(json_file_path, 'r') as f:
            file_content = f.read()
    except FileNotFoundError:
        print(f"Error: File '{json_file_path}' not found", file=sys.stderr)
        return pd.DataFrame()

    # Parse multiple JSON objects by tracking braces
    data = []
    temp_string = ""
    open_brace_count = 0
    close_brace_count = 0
    in_string = False
    escape_next = False
    
    for char in file_content:
        # Handle string literals (to ignore braces inside strings)
        if escape_next:
            escape_next = False
            if open_brace_count > 0:
                temp_string += char
            continue
            
        if char == '\\':
            escape_next = True
            if open_brace_count > 0:
                temp_string += char
            continue
            
        if char == '"':
            in_string = not in_string
            if open_brace_count > 0:
                temp_string += char
            continue
        
        # Only count braces outside of strings
        if not in_string:
            if char == '{':
                open_brace_count += 1
                temp_string += char
            elif char == '}':
                temp_string += char
                close_brace_count += 1
                
                # When we've closed all braces, we have a complete JSON object
                if close_brace_count == 2 and temp_string.strip():
                    try:
                        obj = json.loads(temp_string)
                        print(f"Parsed JSON object!")  # Debug print
                        data.append(obj)
                    except json.JSONDecodeError as e:
                        print(f"Error parsing JSON object: {e}", file=sys.stderr)
                        print(f"Failed content: {temp_string[:200]}...", file=sys.stderr)
                    temp_string = ""
                    open_brace_count = 0
                    close_brace_count = 0
            else:
                if open_brace_count > 0:
                    temp_string += char
        else:
            # Inside a string, just add the character
            if open_brace_count > 0:
                temp_string += char
    
    if not data:
        print(f"Error: No valid JSON objects found in '{json_file_path}'", file=sys.stderr)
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
        
        # Parse stdout for additional info
        stdout = entry.get('stdout', '')
        
        # Extract number of CSF states
        csf_marker = "Total # of CSF states: "
        if csf_marker in stdout:
            csf_start = stdout.find(csf_marker) + len(csf_marker)
            csf_end = stdout.find("\n", csf_start)
            num_csfs = stdout[csf_start:csf_end].strip()
            record['num_csfs'] = int(num_csfs) if num_csfs.isdigit() else None
        else:
            record['num_csfs'] = None
            
        records.append(record)
    
    df = pd.DataFrame(records)
    return df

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


if __name__ == "__main__":
    df = read_jsonl_into_df("/workspace/parameter_sweep_results_final_no_avo_merged.jsonl")
    df.to_csv("/workspace/parameter_sweep_results_final_no_avo_merged.csv", index=False)
    print("Parameter sweep results have been written to '/workspace/parameter_sweep_results_final_no_avo_merged.csv'.")
    sns.set_theme(style="whitegrid", context="notebook")
    sns.set_palette(["#0cc43d", "#377eb8", "#e41a1c", "#984ea3"])
    plt.rcParams['figure.dpi'] = 150

    # show in one plot with many subplots. No facetgrid

    fig, axes = plt.subplots(nrows=2, ncols=2, figsize=(12, 10))
    reference_energy = -109.03495 # Example reference energy for N2 molecule
    # First pass: determine y-limits for each row
    max_energy = max(df['calculated_ground_state_energy'].max(), reference_energy)
    min_energy = min(df['calculated_ground_state_energy'].min(), reference_energy)
    dynamic_margin = 0.05 * (max_energy - min_energy)
    max_energy += dynamic_margin
    min_energy -= dynamic_margin


    # Second pass: plot with consistent row y-limits
    print("Generating subplots for parameter sweep results...")
    handles_for_legend = None
    labels_for_legend = None
    first_plot = True

    for (no_pairs, split_spins), group_df in df.groupby(["no_pairs", "split_spins"]):
        i = int(no_pairs)
        j = int(split_spins)
        ax = axes[i, j]
        
        # For the first plot, keep legend to extract handles/labels
        # For other plots, turn off legend
        show_legend = first_plot
        
        sns.scatterplot(
            data=group_df,
            x="shots",
            y="calculated_ground_state_energy",
            ax=ax,
            hue="enrich_samples",
            style="max_seniority",
            marker="o",
            legend=show_legend
        )
        
        ax.set_xscale('log')
        ax.set_title(f"no_pairs={no_pairs}, split_spins={split_spins}")
        ax.set_xlabel("Number of Shots")
        ax.set_ylabel("Calculated Ground State Energy")
        ax.grid(True)
        
        # Apply same y-limits for this row
        ax.set_ylim(min_energy, max_energy)
        
        # Add reference energy line (avoid duplicate legend entry)
        ax.axhline(y=reference_energy, color='r', linestyle='--')
        
        # Format y-axis labels
        ax.yaxis.set_major_formatter(ticker.FormatStrFormatter('%.5f'))
        
        # Collect handles and labels from the first subplot for the shared legend
        if first_plot:
            handles_for_legend, labels_for_legend = ax.get_legend_handles_labels()
            # Remove the temporary legend from the subplot
            ax.get_legend().remove()
            # Add reference energy line to legend
            handles_for_legend.append(plt.Line2D([], [], color='r', linestyle='--'))
            labels_for_legend.append("Reference Energy")
            first_plot = False

    # Add a single shared legend outside the subplots
    fig.legend(handles_for_legend, labels_for_legend, 
            title="Legend", 
            loc="center right", 
            bbox_to_anchor=(1.15, 0.5))

    # Save individual subplots as separate files
    for (no_pairs, split_spins), group_df in df.groupby(["no_pairs", "split_spins"]):
        fig_single, ax_single = plt.subplots(figsize=(11, 6))
        sns.scatterplot(
            data=group_df,
            x="shots",
            y="calculated_ground_state_energy",
            ax=ax_single,
            hue="enrich_samples",
            style="max_seniority",
            marker="o"
        )
        ax_single.set_xscale('log')
        ax_single.axhline(y=reference_energy, color='r', linestyle='--')
        ax_single.set_ylim(min_energy, max_energy)
        ax_single.set_title(f"no_pairs={no_pairs}, split_spins={split_spins}")
        # Move legend outside the plot area (to the right)
        handles, labels = ax_single.get_legend_handles_labels()
        if "Reference Energy" not in labels:
            handles.append(plt.Line2D([], [], color='r', linestyle='--'))
            labels.append("Reference Energy")
        legend = ax_single.legend(
            handles, labels,
            title="Legend",
            loc="center left",
            bbox_to_anchor=(1.02, 0.5),  # outside on right side
            borderaxespad=0
        )

        fig_single.tight_layout()

        fig_single.savefig(
            f"subplot_no_pairs{no_pairs}_split_spins{split_spins}.png",
            dpi=300,
            bbox_extra_artists=(legend,),
            bbox_inches='tight'
        )
        plt.close(fig_single)

    plt.tight_layout()
    fig.savefig("parameter_sweep_subplots.png", dpi=300, bbox_inches='tight')
    print("Subplots saved to 'parameter_sweep_subplots.png'.")
    plt.show()


    # ============================================================================
    # BETTER VISUALIZATION FOR ENRICH_SAMPLES EFFECT
    # ============================================================================

    print("\nGenerating enhanced visualizations for enrich_samples effect...")

    # 1. Side-by-side comparison plots for enrich_samples
    fig_enrich, axes_enrich = plt.subplots(nrows=2, ncols=2, figsize=(14, 10))

    for (no_pairs, split_spins), group_df in df.groupby(["no_pairs", "split_spins"]):
        i = int(no_pairs)
        j = int(split_spins)
        ax = axes_enrich[i, j]
        
        # Use different colors for enrich_samples True/False
        sns.lineplot(
            data=group_df,
            x="shots",
            y="calculated_ground_state_energy",
            hue="enrich_samples",
            style="max_seniority",
            markers=True,
            dashes=False,
            ax=ax,
            palette={True: "#0cc43d", False: "#e41a1c"},
            errorbar=None
        )
        
        ax.set_xscale('log')
        ax.set_title(f"no_pairs={no_pairs}, split_spins={split_spins}")
        ax.set_xlabel("Number of Shots")
        ax.set_ylabel("Energy")
        ax.axhline(y=reference_energy, color='gray', linestyle='--', alpha=0.7, label='Reference')
        ax.set_ylim(min_energy, max_energy)
        ax.yaxis.set_major_formatter(ticker.FormatStrFormatter('%.5f'))
        ax.grid(True, alpha=0.3)
        ax.legend(title="Legend", fontsize=8)

    plt.suptitle("Effect of enrich_samples on Energy (Line Plot)", fontsize=14, y=1.00)
    plt.tight_layout()
    fig_enrich.savefig("enrich_samples_comparison_lines.png", dpi=300, bbox_inches='tight')
    print("Line plot saved to 'enrich_samples_comparison_lines.png'.")
    plt.show()


    # 2. Direct difference plot: Energy(enrich=True) - Energy(enrich=False)
    print("\nGenerating difference plots (enrich_samples=True vs False)...")

    fig_diff, axes_diff = plt.subplots(nrows=2, ncols=2, figsize=(14, 10))

    for (no_pairs, split_spins), group_df in df.groupby(["no_pairs", "split_spins"]):
        i = int(no_pairs)
        j = int(split_spins)
        ax = axes_diff[i, j]
        
        # Calculate difference for each configuration
        for max_sen in group_df['max_seniority'].unique():
            subset = group_df[group_df['max_seniority'] == max_sen]
            
            # Pivot to get enrich_samples as columns
            pivot = subset.pivot_table(
                index='shots',
                columns='enrich_samples',
                values='calculated_ground_state_energy',
                aggfunc='mean'
            )
            
            if True in pivot.columns and False in pivot.columns:
                energy_diff = pivot[True] - pivot[False]
                ax.plot(pivot.index, energy_diff, marker='o', label=f"seniority={max_sen}")
        
        ax.set_xscale('log')
        ax.axhline(y=0, color='black', linestyle='-', linewidth=1, alpha=0.5)
        ax.set_title(f"no_pairs={no_pairs}, split_spins={split_spins}")
        ax.set_xlabel("Number of Shots")
        ax.set_ylabel("ΔE (enrich=True - enrich=False)")
        ax.grid(True, alpha=0.3)
        ax.legend(title="Max Seniority", fontsize=8)
        
        # Add shading to show improvement region
        ax.axhspan(ax.get_ylim()[0], 0, alpha=0.1, color='green', label='Improvement')
        ax.axhspan(0, ax.get_ylim()[1], alpha=0.1, color='red', label='Degradation')

    plt.suptitle("Energy Difference: enrich_samples=True vs False (negative = improvement)", fontsize=14, y=1.00)
    plt.tight_layout()
    fig_diff.savefig("enrich_samples_energy_difference.png", dpi=300, bbox_inches='tight')
    print("Difference plot saved to 'enrich_samples_energy_difference.png'.")
    plt.show()


    # 3. Statistical summary table
    print("\nGenerating statistical summary for enrich_samples effect...")

    summary_data = []
    for (no_pairs, split_spins), group_df in df.groupby(["no_pairs", "split_spins"]):
        for max_sen in group_df['max_seniority'].unique():
            subset = group_df[group_df['max_seniority'] == max_sen]
            
            enrich_true = subset[subset['enrich_samples'] == True]['calculated_ground_state_energy']
            enrich_false = subset[subset['enrich_samples'] == False]['calculated_ground_state_energy']
            
            if len(enrich_true) > 0 and len(enrich_false) > 0:
                summary_data.append({
                    'no_pairs': no_pairs,
                    'split_spins': split_spins,
                    'max_seniority': max_sen,
                    'mean_energy_enrich_true': enrich_true.mean(),
                    'mean_energy_enrich_false': enrich_false.mean(),
                    'mean_diff': enrich_true.mean() - enrich_false.mean(),
                    'best_energy_enrich_true': enrich_true.min(),
                    'best_energy_enrich_false': enrich_false.min(),
                    'best_diff': enrich_true.min() - enrich_false.min(),
                    'n_configs_enrich_true': len(enrich_true),
                    'n_configs_enrich_false': len(enrich_false)
                })

    summary_df = pd.DataFrame(summary_data)
    summary_df.to_csv("enrich_samples_summary.csv", index=False)
    print("\nSummary statistics saved to 'enrich_samples_summary.csv'")
    print("\nSummary of enrich_samples effect:")
    print(summary_df.to_string(index=False))

    print("\n" + "="*80)
    print("VISUALIZATION COMPLETE")
    print("="*80)
    print("\nGenerated files:")
    print("  1. parameter_sweep_subplots.png - Main grid with all conditions")
    print("  2. enrich_samples_comparison_lines.png - Line plots showing enrich effect")
    print("  3. enrich_samples_energy_difference.png - Direct comparison of energy differences")
    print("  4. enrich_samples_summary.csv - Statistical summary table")
    print("  5. Individual subplot PNG files for each condition")
    print("="*80)

