import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'experiments'))
from parameter_sweep_naive_grid_search import run_single_experiment, generate_parameter_grid, read_molecule_info
import random
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
from datetime import datetime
import time
from typing import Dict, Callable, Any

def save_benchmark_to_csv(results, filename='benchmark_results.csv'):
    """
    Save benchmark results to CSV with all metrics
    """
    data = []
    
    # Get baseline time for speedup calculation
    baseline_time = results.get('sequential', results[list(results.keys())[0]])
    
    for method, exec_time in results.items():
        # Extract worker count
        if 'workers_' in method:
            n_workers = int(method.split('_')[-1]) if method.split('_')[-1].isdigit() else 12
        elif 'jobs_' in method:
            workers_str = method.split('_')[-1]
            n_workers = 12 if workers_str == '-1' else int(workers_str)
        else:
            n_workers = 1
        
        speedup = baseline_time / exec_time
        efficiency = (speedup / n_workers * 100) if n_workers > 0 else 0
        
        # Categorize method type
        if 'process' in method.lower() or 'mp_pool' in method:
            method_type = 'Process'
        elif 'thread' in method.lower():
            method_type = 'Thread'
        elif 'joblib' in method:
            if 'loky' in method:
                method_type = 'Joblib-Loky'
            elif 'multiprocessing' in method:
                method_type = 'Joblib-Multiprocessing'
            else:
                method_type = 'Joblib-Threading'
        else:
            method_type = 'Sequential'
        
        data.append({
            'Method': method,
            'Method_Type': method_type,
            'Workers': n_workers,
            'Time_Seconds': exec_time,
            'Time_Minutes': exec_time / 60,
            'Speedup': speedup,
            'Efficiency_Percent': efficiency,
            'Throughput_Tasks_Per_Sec': 1 / exec_time if exec_time > 0 else 0
        })
    
    df = pd.DataFrame(data)
    df = df.sort_values('Time_Seconds')
    
    # Save to CSV
    df.to_csv(filename, index=False)
    print(f"\n✓ Results saved to {filename}")
    
    return df

def visualize_benchmark_results(df, save_prefix='benchmark'):
    """
    Create comprehensive visualizations of benchmark results
    """
    sns.set_style("whitegrid")
    fig = plt.figure(figsize=(20, 12))
    
    # 1. Execution Time Comparison (Top 15)
    ax1 = plt.subplot(2, 3, 1)
    top_15 = df.nsmallest(15, 'Time_Seconds')
    colors = sns.color_palette("RdYlGn_r", len(top_15))
    bars = ax1.barh(range(len(top_15)), top_15['Time_Seconds'], color=colors)
    ax1.set_yticks(range(len(top_15)))
    ax1.set_yticklabels(top_15['Method'], fontsize=9)
    ax1.set_xlabel('Time (seconds)', fontsize=11)
    ax1.set_title('Execution Time - Top 15 Methods', fontsize=12, fontweight='bold')
    ax1.invert_yaxis()
    
    # Add time labels on bars
    for i, (idx, row) in enumerate(top_15.iterrows()):
        ax1.text(row['Time_Seconds'] + 2, i, f"{row['Time_Seconds']:.1f}s", 
                va='center', fontsize=8)
    
    # 2. Speedup vs Workers
    ax2 = plt.subplot(2, 3, 2)
    for method_type in df['Method_Type'].unique():
        subset = df[df['Method_Type'] == method_type].sort_values('Workers')
        ax2.plot(subset['Workers'], subset['Speedup'], 
                marker='o', label=method_type, linewidth=2, markersize=8)
    
    # Add ideal speedup line
    max_workers = df['Workers'].max()
    ax2.plot([1, max_workers], [1, max_workers], 
            'k--', alpha=0.3, label='Ideal (linear)', linewidth=1)
    
    ax2.set_xlabel('Number of Workers', fontsize=11)
    ax2.set_ylabel('Speedup', fontsize=11)
    ax2.set_title('Speedup vs Number of Workers', fontsize=12, fontweight='bold')
    ax2.legend(fontsize=9)
    ax2.grid(True, alpha=0.3)
    ax2.set_xlim(0, max_workers + 1)
    
    # 3. Efficiency Heatmap
    ax3 = plt.subplot(2, 3, 3)
    
    # Pivot data for heatmap
    pivot_data = df.pivot_table(
        values='Efficiency_Percent', 
        index='Method_Type', 
        columns='Workers', 
        aggfunc='max'
    )
    
    sns.heatmap(pivot_data, annot=True, fmt='.1f', cmap='RdYlGn', 
                center=50, vmin=0, vmax=100, ax=ax3, cbar_kws={'label': 'Efficiency %'})
    ax3.set_title('Efficiency Heatmap (% of ideal)', fontsize=12, fontweight='bold')
    ax3.set_xlabel('Number of Workers', fontsize=11)
    ax3.set_ylabel('Method Type', fontsize=11)
    
    # 4. Speedup Comparison (Top 10)
    ax4 = plt.subplot(2, 3, 4)
    top_10_speedup = df.nlargest(10, 'Speedup')
    colors_speedup = sns.color_palette("viridis", len(top_10_speedup))
    bars = ax4.bar(range(len(top_10_speedup)), top_10_speedup['Speedup'], color=colors_speedup)
    ax4.set_xticks(range(len(top_10_speedup)))
    ax4.set_xticklabels(top_10_speedup['Method'], rotation=45, ha='right', fontsize=8)
    ax4.set_ylabel('Speedup', fontsize=11)
    ax4.set_title('Top 10 Methods by Speedup', fontsize=12, fontweight='bold')
    ax4.axhline(y=1, color='r', linestyle='--', alpha=0.5, label='Baseline')
    ax4.legend()
    
    # Add speedup labels on bars
    for i, (idx, row) in enumerate(top_10_speedup.iterrows()):
        ax4.text(i, row['Speedup'] + 0.1, f"{row['Speedup']:.2f}x", 
                ha='center', fontsize=8, fontweight='bold')
    
    # 5. Efficiency Distribution
    ax5 = plt.subplot(2, 3, 5)
    for method_type in df['Method_Type'].unique():
        subset = df[df['Method_Type'] == method_type]
        ax5.scatter(subset['Workers'], subset['Efficiency_Percent'], 
                   label=method_type, s=100, alpha=0.6)
    
    ax5.axhline(y=100, color='g', linestyle='--', alpha=0.5, label='100% Efficient')
    ax5.axhline(y=75, color='orange', linestyle='--', alpha=0.3, label='75% Efficient')
    ax5.axhline(y=50, color='r', linestyle='--', alpha=0.3, label='50% Efficient')
    ax5.set_xlabel('Number of Workers', fontsize=11)
    ax5.set_ylabel('Efficiency (%)', fontsize=11)
    ax5.set_title('Parallel Efficiency', fontsize=12, fontweight='bold')
    ax5.legend(fontsize=8, loc='upper right')
    ax5.grid(True, alpha=0.3)
    ax5.set_ylim(0, min(120, df['Efficiency_Percent'].max() + 10))
    
    # 6. Method Type Summary
    ax6 = plt.subplot(2, 3, 6)
    method_summary = df.groupby('Method_Type').agg({
        'Time_Seconds': 'min',
        'Speedup': 'max',
        'Efficiency_Percent': 'max'
    }).reset_index()
    
    x = np.arange(len(method_summary))
    width = 0.25
    
    bars1 = ax6.bar(x - width, method_summary['Speedup'], width, 
                    label='Max Speedup', color='skyblue')
    bars2 = ax6.bar(x, method_summary['Efficiency_Percent']/20, width, 
                    label='Max Efficiency/20', color='lightcoral')
    
    ax6.set_xlabel('Method Type', fontsize=11)
    ax6.set_ylabel('Value', fontsize=11)
    ax6.set_title('Best Performance by Method Type', fontsize=12, fontweight='bold')
    ax6.set_xticks(x)
    ax6.set_xticklabels(method_summary['Method_Type'], rotation=45, ha='right')
    ax6.legend()
    ax6.grid(True, alpha=0.3, axis='y')
    
    plt.tight_layout()
    
    # Save figure
    timestamp = datetime.now().strftime('%Y%m%d_%H%M%S')
    filename = f'{save_prefix}_visualization_{timestamp}.png'
    plt.savefig(filename, dpi=300, bbox_inches='tight')
    print(f"✓ Visualization saved to {filename}")
    
    plt.show()
    
    return fig


def analyze_your_results(df):
    """
    Specific analysis for your benchmark results
    """
    print("\n" + "="*80)
    print("DETAILED ANALYSIS OF YOUR RESULTS")
    print("="*80)
    
    best = df.iloc[0]
    worst = df.iloc[-1]
    
    print(f"\n🏆 WINNER: {best['Method']}")
    print(f"   Time: {best['Time_Seconds']:.1f}s ({best['Time_Minutes']:.1f} min)")
    print(f"   Speedup: {best['Speedup']:.2f}x")
    print(f"   Efficiency: {best['Efficiency_Percent']:.1f}%")
    print(f"   Workers: {best['Workers']}")

    print(f"\n📊 KEY INSIGHTS:")
    
    # 1. Best method type
    best_by_type = df.groupby('Method_Type')['Speedup'].max().sort_values(ascending=False)
    print(f"\n1. Best Method Types (by max speedup):")
    for method_type, speedup in best_by_type.head(3).items():
        print(f"   - {method_type}: {speedup:.2f}x")
    
    # 2. Worker count analysis
    print(f"\n2. Optimal Worker Count:")
    for method_type in ['Joblib-Loky', 'Process', 'Thread']:
        subset = df[df['Method_Type'] == method_type]
        if len(subset) > 0:
            best_workers = subset.loc[subset['Speedup'].idxmax()]
            print(f"   - {method_type}: {best_workers['Workers']} workers "
                  f"({best_workers['Speedup']:.2f}x speedup)")
    
    # 3. Efficiency analysis
    print(f"\n3. Efficiency Analysis:")
    high_eff = df[df['Efficiency_Percent'] > 70]
    print(f"   - {len(high_eff)} methods achieved >70% efficiency")
    if len(high_eff) > 0:
        print(f"   - Best efficient method: {high_eff.iloc[0]['Method']} "
              f"({high_eff.iloc[0]['Efficiency_Percent']:.1f}%)")
    
    # 4. Surprises - methods slower than sequential
    slower = df[df['Speedup'] < 1.0]
    if len(slower) > 0:
        print(f"\n4. ⚠️  Warning: {len(slower)} methods were SLOWER than sequential:")
        for _, row in slower.iterrows():
            print(f"   - {row['Method']}: {row['Speedup']:.2f}x (overhead too high)")



def benchmark_and_visualize(configs: Dict[str, Any], run_func: Callable[[Dict[str, Any]], Any], n_sample=40):
    """
    Run comprehensive benchmark, save to CSV, and create visualizations
    """
    from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
    from joblib import Parallel, delayed
    import multiprocessing as mp
    
    sample_configs = random.sample(configs, min(n_sample, len(configs)))
    print(f"Benchmarking with {len(sample_configs)} random configs...\n")
    
    results = {}
    
    # Define worker counts to test (consistent across all methods)
    worker_counts = [1, 2, 4, 8, mp.cpu_count()]
    print(f"Testing with worker counts: {worker_counts}\n")
    
    # 1. Sequential baseline
    print("Testing Sequential...")
    start = time.time()
    for cfg in sample_configs:
        run_func(cfg)
    results['sequential'] = time.time() - start
    print(f"✓ {results['sequential']:.1f}s\n")
    
    # 2. ThreadPoolExecutor
    print("Testing ThreadPoolExecutor...")
    for n_workers in worker_counts:
        start = time.time()
        with ThreadPoolExecutor(max_workers=n_workers) as executor:
            list(executor.map(run_func, sample_configs))
        results[f'thread_workers_{n_workers}'] = time.time() - start
        print(f"  {n_workers} workers: {results[f'thread_workers_{n_workers}']:.1f}s")
    print()
    
    # 3. ProcessPoolExecutor
    print("Testing ProcessPoolExecutor...")
    for n_workers in worker_counts:
        start = time.time()
        with ProcessPoolExecutor(max_workers=n_workers) as executor:
            list(executor.map(run_func, sample_configs))
        results[f'process_workers_{n_workers}'] = time.time() - start
        print(f"  {n_workers} workers: {results[f'process_workers_{n_workers}']:.1f}s")
    print()
    
    # 4. joblib with loky
    print("Testing joblib (loky backend)...")
    for n_workers in worker_counts:
        start = time.time()
        Parallel(n_jobs=n_workers, backend='loky')(
            delayed(run_func)(cfg) for cfg in sample_configs
        )
        results[f'joblib_loky_jobs_{n_workers}'] = time.time() - start
        print(f"  {n_workers} workers: {results[f'joblib_loky_jobs_{n_workers}']:.1f}s")
    print()
    
    # 5. multiprocessing.Pool
    print("Testing multiprocessing.Pool...")
    for n_workers in worker_counts:
        start = time.time()
        with mp.Pool(processes=n_workers) as pool:
            pool.map(run_func, sample_configs)
        results[f'mp_pool_workers_{n_workers}'] = time.time() - start
        print(f"  {n_workers} workers: {results[f'mp_pool_workers_{n_workers}']:.1f}s")
    
    print("\n" + "="*80)
    print("BENCHMARK COMPLETE!")
    print("="*80)
    
    # Save to CSV and visualize
    df = save_benchmark_to_csv(results, 'benchmark_results.csv')
    analyze_your_results(df)
    visualize_benchmark_results(df, save_prefix='benchmark')
    
    return df


if __name__ == "__main__":
    n_orbitals, n_electrons = read_molecule_info("hamiltonians/n2_1.2_ccpvdz_10o10e_FCIDUMP")
    print(f"Number of orbitals: {n_orbitals}, Number of electrons: {n_electrons}")

    param_ranges = {
            'lowest_mo_csf': range(2, n_electrons//2, 2),
            'highest_mo_csf': range(n_electrons//2, n_orbitals - 2, 2),
            'lowest_mo_ucsf': [0],
            'highest_mo_ucsf': [n_orbitals - 1],
            'max_seniority': [0, 2, 4, 6],
            'shots': [1000, 10_000_000],
            'no_pairs': [False, True],
            'split_spins': [False, True],
            'enrich_samples': [False, True],
            'avo': [False],
        }
    
    parallelism = ("ThreadPoolExecutor", 8)

    configs = generate_parameter_grid("hamiltonians/n2_1.2_ccpvdz_10o10e_FCIDUMP", param_ranges)
    # Then run benchmark
    benchmark_and_visualize(configs, run_single_experiment, n_sample=30)
    
