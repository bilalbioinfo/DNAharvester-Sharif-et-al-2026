#!/usr/bin/env python3

"""Plot read length distribution for all samples in a single plot.

Usage:
    python plot_read_length_all_samples.py --input /path/to/fastq/folder [--output read_length_all.txt]

Creates a single plot with read length distribution for each sample,
with different colored lines for each sample.
"""

import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import gzip
import sys
import os
import glob
import argparse
from collections import defaultdict

# Define colors for samples
sample_colors = plt.cm.tab10.colors  # Use matplotlib's tab10 colormap


def parse_args():
    parser = argparse.ArgumentParser(description="Plot read length distribution for all samples")
    parser.add_argument("--input", "-i", required=True, help="Path to folder containing FASTQ files")
    parser.add_argument("--output", "-o", default="read_length_all.txt", help="Output file for results (default: read_length_all.txt)")
    return parser.parse_args()


def process_fastq_file(fastq_file):
    """Process a single FASTQ file and return all read lengths."""
    lengths = []

    # Handle gzipped files
    if fastq_file.endswith(".gz"):
        open_func = gzip.open
        mode = "rt"
    else:
        open_func = open
        mode = "r"

    with open_func(fastq_file, mode) as f:
        line_num = 0
        for line in f:
            if line_num % 4 == 1:  # Sequence line
                lengths.append(len(line.strip()))
            line_num += 1

    return lengths


def get_sample_fastq_files(input_dir):
    """Group FASTQ files by sample ID."""
    # Find merged FASTQ files matching pattern: sim-*.merged.fastp.fastq.gz
    pattern = os.path.join(input_dir, "sim-*.merged.fastp.fastq.gz")
    all_fastq_files = glob.glob(pattern)

    if not all_fastq_files:
        print(f"Error: No FASTQ files matching 'sim-*.merged.fastp.fastq.gz' found in {input_dir}")
        sys.exit(1)

    # Group by sample ID (e.g., sim-1, sim-2, etc.)
    samples = defaultdict(list)
    for f in all_fastq_files:
        basename = os.path.basename(f)
        # Extract sample ID - e.g., "sim-1" from "sim-1_lib-1_L001.merged.fastp.fastq.gz"
        parts = basename.split("_")
        sample_id = parts[0]  # e.g., "sim-1"
        samples[sample_id].append(f)

    return samples


def calculate_length_distribution(lengths):
    """Calculate length distribution (counts per length)."""
    length_counts = defaultdict(int)
    for length in lengths:
        length_counts[length] += 1
    return dict(length_counts)


def generate_results(args):
    """Process all FASTQ files and generate results."""
    print(f"Processing FASTQ files from: {args.input}")

    samples = get_sample_fastq_files(args.input)
    print(f"Found {len(samples)} samples: {', '.join(sorted(samples.keys()))}")

    all_results = []

    for sample_id in sorted(samples.keys()):
        fastq_files = samples[sample_id]
        print(f"\nProcessing sample {sample_id} ({len(fastq_files)} FASTQ files)...")

        # Combine read lengths from all FASTQ files for this sample
        combined_lengths = []
        for fastq_file in fastq_files:
            print(f"  Reading {os.path.basename(fastq_file)}...")
            lengths = process_fastq_file(fastq_file)
            combined_lengths.extend(lengths)

        # Calculate distribution
        distribution = calculate_length_distribution(combined_lengths)

        # Store results
        for length, count in distribution.items():
            all_results.append({
                "sample": sample_id,
                "read_length": length,
                "count": count
            })

        # Print summary
        total_reads = len(combined_lengths)
        mean_len = np.mean(combined_lengths) if combined_lengths else 0
        print(f"  {sample_id}: {total_reads:,} reads, mean length: {mean_len:.1f} bp")

    # Create DataFrame and save
    df = pd.DataFrame(all_results)
    df = df.sort_values(["sample", "read_length"])
    df.to_csv(args.output, sep="\t", index=False)
    print(f"\nResults saved to: {args.output}")

    return df


def plot_results(df):
    """Create single read length distribution plot with all samples."""
    samples = sorted(df["sample"].unique())

    # Create figure (same size as other scripts)
    fig, ax = plt.subplots(figsize=(13, 6))

    # Get global X-axis limits
    x_min = 0
    x_max = df["read_length"].max()

    for idx, sample in enumerate(samples):
        sample_data = df[df["sample"] == sample].sort_values("read_length")
        color = sample_colors[idx % len(sample_colors)]
        ax.plot(sample_data["read_length"], sample_data["count"],
               label=sample, color=color, linewidth=1.5, alpha=0.8)

    ax.set_xlabel("Read length (bp)", fontsize=9)
    ax.set_ylabel("Read count", fontsize=9)
    ax.set_title("Read Length Distribution", fontsize=12, fontweight='bold')
    ax.set_xlim(x_min, x_max)
    ax.set_ylim(bottom=0)
    ax.set_xticks(np.arange(0, x_max + 1, 25))
    ax.ticklabel_format(style='scientific', axis='y', scilimits=(0, 0))

    # Add grid
    ax.grid(True, alpha=0.3, linestyle='--')

    # Add legend (outside plot like other scripts)
    from matplotlib.patches import Patch
    legend_elements = [Patch(facecolor=sample_colors[i % len(sample_colors)], edgecolor='none', label=s)
                       for i, s in enumerate(samples)]
    legend = ax.legend(handles=legend_elements, title="Sample",
                       bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=9)
    legend.get_title().set_fontweight('bold')

    plt.tight_layout()
    plt.savefig("read_length_all_samples.pdf", dpi=300, bbox_inches='tight')
    plt.savefig("read_length_all_samples.png", dpi=300, bbox_inches='tight')
    print("\nPlots saved to: read_length_all_samples.pdf and read_length_all_samples.png")


def print_summary(df):
    """Print summary statistics."""
    samples = sorted(df["sample"].unique())

    print("\n" + "="*70)
    print("SUMMARY STATISTICS")
    print("="*70)

    for sample in samples:
        sample_data = df[df["sample"] == sample]
        total_reads = sample_data["count"].sum()
        # Calculate weighted mean
        weighted_sum = (sample_data["read_length"] * sample_data["count"]).sum()
        mean_len = weighted_sum / total_reads if total_reads > 0 else 0
        min_len = sample_data["read_length"].min()
        max_len = sample_data["read_length"].max()
        print(f"  {sample:10s}: {int(total_reads):>10,} reads, "
              f"mean: {mean_len:>6.1f} bp, range: {int(min_len)}-{int(max_len)} bp")


def main():
    args = parse_args()
    df = generate_results(args)

    # Generate plot and print summary
    plot_results(df)
    print_summary(df)


if __name__ == "__main__":
    main()
