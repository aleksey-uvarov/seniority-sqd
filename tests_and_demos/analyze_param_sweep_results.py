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

df = read_jsonl_into_df("C:\\Users\\rodcs\\Desktop\\my-repos\\seniority-sqd\\parameter_sweep_results.jsonl")
df.to_csv("C:\\Users\\rodcs\\Desktop\\my-repos\\seniority-sqd\\tests_and_demos\\param_sweep_resultss.csv", index=False)
print("Parameter sweep results have been written to 'C:\\Users\\rodcs\\Desktop\\my-repos\\seniority-sqd\\tests_and_demos\\param_sweep_results.csv'.")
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
for (no_pairs, split_spins), group_df in df.groupby(["no_pairs", "split_spins"]):
    i = int(no_pairs)
    j = int(split_spins)
    ax = axes[i, j]
    
    sns.scatterplot(
        data=group_df,
        x="shots",
        y="calculated_ground_state_energy",
        ax=ax,
        hue="enrich_samples",
        style="max_seniority",
        marker="o"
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
    
    # Adjust legend (place outside plot to avoid overlap)
    handles, labels = ax.get_legend_handles_labels()
    if "Reference Energy" not in labels:
        handles.append(plt.Line2D([], [], color='r', linestyle='--'))
        labels.append("Reference Energy")
    ax.legend(handles, labels, title="Legend", loc="best")

    # --- Optional: Save each subplot individually ---
    # Uncomment the line below if you want to save automatically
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
plt.show()
