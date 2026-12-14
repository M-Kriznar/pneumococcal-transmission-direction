#!/usr/bin/env python3

import os
import sys
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import pysam

sns.set(style="whitegrid")

def plot_bar(df, x, y, title, ylabel, output):
    plt.figure(figsize=(10, 6))
    sns.barplot(x=x, y=y, data=df, palette="viridis")
    plt.title(title)
    plt.xlabel("Sample")
    plt.ylabel(ylabel)
    plt.xticks(rotation=45, ha='right')
    plt.tight_layout()
    plt.savefig(output)
    plt.close()

def read_flagstat_data(mapping_file):
    df = pd.read_csv(mapping_file, sep='\t')
    df['Mapping_Rate'] = pd.to_numeric(df['Mapping_Rate'], errors='coerce')
    return df

def read_coverage_data(coverage_file):
    df = pd.read_csv(coverage_file, sep='\t')
    df = df[df['Average_Coverage'] != "Average"]
    df['Average_Coverage'] = pd.to_numeric(df['Average_Coverage'], errors='coerce')
    return df

def read_length_distribution(bam_dir, outdir):
    all_lengths = []
    for fname in os.listdir(bam_dir):
        if not fname.endswith(".bam"):
            continue
        sample = fname.replace(".bam", "")
        path = os.path.join(bam_dir, fname)
        bam = pysam.AlignmentFile(path, "rb")
        lengths = [read.query_length for read in bam if not read.is_unmapped and not read.is_secondary]
        for l in lengths:
            all_lengths.append((sample, l))
        bam.close()

    df = pd.DataFrame(all_lengths, columns=["Sample", "Read_Length"])
    plt.figure(figsize=(10, 6))
    sns.histplot(data=df, x="Read_Length", hue="Sample", element="step", bins=100, common_norm=False)
    plt.title("Read Length Distribution per Sample")
    plt.xlabel("Read Length (bp)")
    plt.ylabel("Count")
    plt.tight_layout()
    plt.savefig(os.path.join(outdir, "read_length_distribution.png"))
    plt.close()

def main(output_dir, bam_dir):
    coverage_file = os.path.join(output_dir, "average_coverage.tsv")
    mapping_file = os.path.join(output_dir, "mapping_rates.tsv")

    coverage_df = read_coverage_data(coverage_file)
    mapping_df = read_flagstat_data(mapping_file)

    plot_bar(coverage_df, "Sample", "Average_Coverage", "Average Coverage per Sample", "Coverage (×)",
             os.path.join(output_dir, "average_coverage_matplotlib.png"))

    plot_bar(mapping_df, "Sample", "Mapping_Rate", "Mapping Rate per Sample", "Mapping Rate (%)",
             os.path.join(output_dir, "mapping_rate_matplotlib.png"))

    read_length_distribution(bam_dir, output_dir)

if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Usage: ./plot_bam_stats.py <output_dir_from_script.sh> <bam_dir>")
        sys.exit(1)
    main(sys.argv[1], sys.argv[2])
