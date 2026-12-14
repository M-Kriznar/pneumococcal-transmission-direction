#!/usr/bin/env python3
"""
CORRECTED VERSION: Summarize directional results from simulated phylogenetic runs.
WITH NEW WEIGHTED DIRECTIONAL GRAPHS
FIXED BINOMIAL TEST - uses logarithms to avoid overflow
"""
import os
import re
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import math

# --------------------------
# Configuration
# --------------------------
BASE_DIR = "/data"
OUTPUT_DIR = os.path.join(BASE_DIR, "Result_Stats")
PLOT_DIR = os.path.join(OUTPUT_DIR, "plots_trans_multitrans_corrected")
os.makedirs(PLOT_DIR, exist_ok=True)
OUTPUT_CSV = os.path.join(OUTPUT_DIR, "summary_trans_multitrans_counts_CORRECTED.csv")

pattern = re.compile(r"T(\d+)_RL(\d+)_COV(\d+)", re.IGNORECASE)
sns.set(style="whitegrid", context="talk")

# --------------------------
# FIXED binomial test implementation using logarithms
# --------------------------
def log_binomial_probability(k, n, p=0.5):
    """Calculate log binomial probability to avoid overflow"""
    if k < 0 or k > n:
        return -float('inf')
    
    # Use logarithms to avoid large numbers
    log_comb = math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)
    log_prob = log_comb + k * math.log(p) + (n - k) * math.log(1 - p)
    return log_prob

def manual_binomtest(k, n, p=0.5, alternative='two-sided'):
    """Manual binomial test implementation using log probabilities"""
    if n == 0:
        return 1.0
    
    log_p_value = -float('inf')  # Start with log(0)
    
    for i in range(0, n + 1):
        log_prob = log_binomial_probability(i, n, p)
        
        if alternative == 'two-sided':
            expected = n * p
            if abs(i - expected) >= abs(k - expected):
                # Add probabilities in log space
                if log_p_value == -float('inf'):
                    log_p_value = log_prob
                else:
                    # log(a + b) = log(a) + log(1 + exp(log(b) - log(a)))
                    if log_prob > log_p_value:
                        log_p_value = log_prob + math.log(1 + math.exp(log_p_value - log_prob))
                    else:
                        log_p_value = log_p_value + math.log(1 + math.exp(log_prob - log_p_value))
    
    # Convert back from log space
    if log_p_value == -float('inf'):
        return 0.0
    else:
        p_value = math.exp(log_p_value)
        return min(1.0, p_value)

# --------------------------
# Corrected counting function
# --------------------------
def count_directional_trees(df):
    """
    Correctly count directional trees based on host order in each row.
    
    Biological truth: Transmission should be Source → Sink
    """
    correct_count = 0
    reversed_count = 0
    
    # Focus only on trans/multiTrans relationships
    trans_df = df[df["ancestry"].isin(["trans", "multiTrans"])].copy()
    
    for _, row in trans_df.iterrows():
        host1, host2 = row["host.1"], row["host.2"]
        tree_count = row["ancestry.tree.count"]
        
        if host1 == "source" and host2 == "sink":
            # Biologically CORRECT direction: Source → Sink
            correct_count += tree_count
        elif host1 == "sink" and host2 == "source":
            # Biologically REVERSED direction: Sink → Source  
            reversed_count += tree_count
        else:
            print(f"⚠️ Unexpected host pair: {host1}→{host2}")
    
    return correct_count, reversed_count

# --------------------------
# NEW: Weighted counting for directional graphs
# --------------------------
def calculate_weighted_direction(df, weight_trans=4.0, weight_multitrans=1.0):
    """Calculate weighted directional counts for the special graphs"""
    weighted_correct = 0
    weighted_reversed = 0
    
    for _, row in df.iterrows():
        ancestry_type = row["ancestry"]
        host1, host2 = row["host.1"], row["host.2"]
        tree_count = row["ancestry.tree.count"]
        
        if ancestry_type == "trans":
            weight = weight_trans
        elif ancestry_type == "multiTrans":
            weight = weight_multitrans
        else:
            continue  # Skip other ancestry types
        
        weighted_count = tree_count * weight
        
        if host1 == "source" and host2 == "sink":
            weighted_correct += weighted_count
        elif host1 == "sink" and host2 == "source":
            weighted_reversed += weighted_count
    
    return weighted_correct, weighted_reversed

# --------------------------
# Aggregate results (CORRECTED)
# --------------------------
records = []
print(f"\n🔍 Scanning for results under: {BASE_DIR}\n")

for root, _, files in os.walk(BASE_DIR):
    if "myoutput_hostRelationshipSummary.csv" not in files:
        continue
    match = pattern.search(root)
    if not match:
        continue
    T, RL, COV = map(int, match.groups())
    path = os.path.join(root, "myoutput_hostRelationshipSummary.csv")

    try:
        df = pd.read_csv(path)
    except Exception as e:
        print(f"❌ Could not read {path}: {e}")
        continue

    if "ancestry.tree.count" not in df.columns:
        print(f"⚠️ Missing 'ancestry.tree.count' in {path}, skipping.")
        continue

    total_trees = int(df["any.relationship.tree.count"].iloc[0])
    if total_trees == 0:
        continue

    # --- CORRECTED counting ---
    cnt_correct, cnt_reversed = count_directional_trees(df)

    records.append({
        "T": T,
        "RL": RL,
        "COV": COV,
        "correct_count": cnt_correct,      # source→sink
        "reversed_count": cnt_reversed,    # sink→source  
        "total_trees": total_trees,
        "folder": root
    })

    print(f"✅ T={T}, RL={RL}, COV={COV}: correct(source→sink)={cnt_correct}, reversed(sink→source)={cnt_reversed}")

# --------------------------
# Enhanced analysis
# --------------------------
if not records:
    print("❌ No data found! Check your BASE_DIR path.")
    exit(1)

summary = pd.DataFrame(records).sort_values(["T", "RL", "COV"])

# Basic fractions
summary["correct_fraction"] = summary["correct_count"] / summary["total_trees"]
summary["reversed_fraction"] = summary["reversed_count"] / summary["total_trees"]

# Enhanced metrics
summary["total_directional"] = summary["correct_count"] + summary["reversed_count"]
summary["precision"] = summary["correct_count"] / (summary["total_directional"] + 1e-10)
summary["net_correct"] = summary["correct_count"] - summary["reversed_count"]
summary["net_correct_fraction"] = summary["net_correct"] / summary["total_trees"]
summary["signal_to_noise"] = summary["correct_count"] / (summary["reversed_count"] + 1)

# Statistical significance using FIXED implementation
print("\n📊 Calculating statistical significance...")
p_values = []
effect_sizes = []

for _, row in summary.iterrows():
    if row['total_directional'] > 0:
        p_val = manual_binomtest(
            k=row['correct_count'],
            n=row['total_directional'],
            p=0.5,
            alternative='two-sided'
        )
        effect_size = (row['correct_count'] - row['reversed_count']) / row['total_directional']
    else:
        p_val = 1.0
        effect_size = 0
    
    p_values.append(p_val)
    effect_sizes.append(effect_size)

summary['p_value'] = p_values
summary['effect_size'] = effect_sizes
summary['significant_0.05'] = summary['p_value'] < 0.05
summary['significant_0.01'] = summary['p_value'] < 0.01

# Save corrected results
summary.to_csv(OUTPUT_CSV, index=False)
print(f"\n✅ CORRECTED summary saved to: {OUTPUT_CSV}")

# --------------------------
# Enhanced plotting (ORIGINAL)
# --------------------------
def plot_enhanced_results(summary, plot_dir):
    """Create comprehensive visualizations"""
    
    # 1. Precision by T with RL and COV as facets
    try:
        g = sns.FacetGrid(data=summary, col='RL', row='COV', aspect=1.2, height=3)
        g.map_dataframe(sns.pointplot, x='T', y='precision', order=sorted(summary['T'].unique()))
        g.add_legend()
        g.fig.suptitle('Precision by T (col=RL, row=COV)', y=1.02)
        for ax in g.axes.flat:
            ax.axhline(0.5, color='red', linestyle='--', alpha=0.5, label='Chance')
        plt.savefig(os.path.join(plot_dir, 'precision_facetted.png'), dpi=300, bbox_inches='tight')
        plt.close()
    except Exception as e:
        print(f"⚠️ Could not create faceted plot: {e}")
    
    # 2. Statistical significance visualization
    plt.figure(figsize=(10, 6))
    summary['log_pvalue'] = -np.log10(summary['p_value'] + 1e-10)
    
    scatter = plt.scatter(summary['T'], summary['precision'], 
                         c=summary['log_pvalue'], 
                         s=100 + (summary['total_directional'] / summary['total_directional'].max() * 200),
                         cmap='viridis', alpha=0.7)
    plt.colorbar(scatter, label='-log10(p-value)')
    plt.axhline(0.5, color='red', linestyle='--', label='Random chance')
    plt.xlabel('Time (T)')
    plt.ylabel('Precision')
    plt.title('Transmission Inference Performance\n(size = directional evidence, color = significance)')
    plt.legend()
    plt.savefig(os.path.join(plot_dir, 'significance_analysis.png'), dpi=300)
    plt.close()
    
    # 3. Net correct trees heatmap
    try:
        plt.figure(figsize=(12, 8))
        pivot_data = summary.pivot_table(values='net_correct_fraction', 
                                       index='T', columns=['RL', 'COV'])
        sns.heatmap(pivot_data, center=0, cmap='RdBu_r', annot=True, fmt='.3f')
        plt.title('Net Correct Fraction (Correct - Reversed) / Total Trees')
        plt.savefig(os.path.join(plot_dir, 'net_correct_heatmap.png'), dpi=300)
        plt.close()
    except Exception as e:
        print(f"⚠️ Could not create heatmap: {e}")

plot_enhanced_results(summary, PLOT_DIR)
print(f"\n📈 Enhanced plots saved in: {PLOT_DIR}")

# --------------------------
# NEW: Weighted directional graphs (Trans = 4× multiTrans)
# --------------------------
print("\n📊 Creating weighted directional graphs (Trans = 4× multiTrans)...")

# Collect weighted data from original files
weighted_data = []

for root, _, files in os.walk(BASE_DIR):
    if "myoutput_hostRelationshipSummary.csv" not in files:
        continue
    match = pattern.search(root)
    if not match:
        continue
    T, RL, COV = map(int, match.groups())
    path = os.path.join(root, "myoutput_hostRelationshipSummary.csv")

    try:
        df = pd.read_csv(path)
        weighted_correct, weighted_reversed = calculate_weighted_direction(df, weight_trans=4.0, weight_multitrans=1.0)
        
        weighted_data.append({
            "T": T,
            "RL": RL, 
            "COV": COV,
            "weighted_correct": weighted_correct,
            "weighted_reversed": weighted_reversed
        })
    except Exception as e:
        continue

weighted_df = pd.DataFrame(weighted_data)

if not weighted_df.empty:
    # 1. Graph by T (average over RL and COV)
    plt.figure(figsize=(10, 6))
    t_grouped = weighted_df.groupby('T').agg({
        'weighted_correct': 'mean',
        'weighted_reversed': 'mean'
    }).reset_index()
    
    plt.plot(t_grouped['T'], t_grouped['weighted_correct'], 
             marker='o', linewidth=2, label='Correct (source→sink)', color='green')
    plt.plot(t_grouped['T'], t_grouped['weighted_reversed'], 
             marker='s', linewidth=2, label='Reversed (sink→source)', color='red')
    
    plt.xlabel('Time (T)')
    plt.ylabel('Weighted Tree Count (Trans=4× multiTrans)')
    plt.title('Directional Transmission vs Time\n(Averaged over RL and COV, Trans weighted 4×)')
    plt.legend()
    plt.grid(True, alpha=0.3)
    plt.savefig(os.path.join(PLOT_DIR, 'weighted_direction_vs_T.png'), dpi=300, bbox_inches='tight')
    plt.close()
    
    # 2. Graph by Read Length (average over T and COV)
    plt.figure(figsize=(10, 6))
    rl_grouped = weighted_df.groupby('RL').agg({
        'weighted_correct': 'mean',
        'weighted_reversed': 'mean'
    }).reset_index()
    
    plt.plot(rl_grouped['RL'], rl_grouped['weighted_correct'], 
             marker='o', linewidth=2, label='Correct (source→sink)', color='green')
    plt.plot(rl_grouped['RL'], rl_grouped['weighted_reversed'], 
             marker='s', linewidth=2, label='Reversed (sink→source)', color='red')
    
    plt.xlabel('Read Length (RL)')
    plt.ylabel('Weighted Tree Count (Trans=4× multiTrans)')
    plt.title('Directional Transmission vs Read Length\n(Averaged over T and COV, Trans weighted 4×)')
    plt.legend()
    plt.grid(True, alpha=0.3)
    plt.savefig(os.path.join(PLOT_DIR, 'weighted_direction_vs_RL.png'), dpi=300, bbox_inches='tight')
    plt.close()
    
    # 3. Graph by Coverage (average over T and RL)
    plt.figure(figsize=(10, 6))
    cov_grouped = weighted_df.groupby('COV').agg({
        'weighted_correct': 'mean', 
        'weighted_reversed': 'mean'
    }).reset_index()
    
    plt.plot(cov_grouped['COV'], cov_grouped['weighted_correct'], 
             marker='o', linewidth=2, label='Correct (source→sink)', color='green')
    plt.plot(cov_grouped['COV'], cov_grouped['weighted_reversed'], 
             marker='s', linewidth=2, label='Reversed (sink→source)', color='red')
    
    plt.xlabel('Coverage (COV)')
    plt.ylabel('Weighted Tree Count (Trans=4× multiTrans)')
    plt.title('Directional Transmission vs Coverage\n(Averaged over T and RL, Trans weighted 4×)')
    plt.legend()
    plt.grid(True, alpha=0.3)
    plt.savefig(os.path.join(PLOT_DIR, 'weighted_direction_vs_COV.png'), dpi=300, bbox_inches='tight')
    plt.close()
    
    print("✅ Weighted directional graphs created!")
else:
    print("⚠️ No data for weighted graphs")

# --------------------------
# Summary statistics (ORIGINAL)
# --------------------------
print("\n" + "="*60)
print("SUMMARY STATISTICS - CORRECTED DIRECTIONAL ANALYSIS")
print("="*60)

# Overall performance
total_correct = summary['correct_count'].sum()
total_reversed = summary['reversed_count'].sum()
total_directional = total_correct + total_reversed
overall_precision = total_correct / total_directional if total_directional > 0 else 0

print(f"Overall precision: {overall_precision:.3f} ({total_correct}/{total_directional} directional trees)")
print(f"Net correct trees: {total_correct - total_reversed:,}")
print(f"Total trees analyzed: {summary['total_trees'].sum():,}")

# Best performing conditions
if len(summary) >= 5:
    best_conditions = summary.nlargest(5, 'precision')[['T', 'RL', 'COV', 'precision', 'total_directional', 'p_value']]
else:
    best_conditions = summary.nlargest(len(summary), 'precision')[['T', 'RL', 'COV', 'precision', 'total_directional', 'p_value']]

print(f"\nTop performing conditions by precision:")
print(best_conditions.to_string(index=False))

# Conditions with significant results
significant = summary[summary['significant_0.05']]
print(f"\nStatistically significant results (p < 0.05): {len(significant)}/{len(summary)} conditions")
if len(significant) > 0:
    print(f"Range of precision in significant results: {significant['precision'].min():.3f} - {significant['precision'].max():.3f}")
    print(f"Best significant precision: {significant['precision'].max():.3f}")

print(f"\n🎯 Analysis complete! Check {OUTPUT_CSV} for detailed results.")