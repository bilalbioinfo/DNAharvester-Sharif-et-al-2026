#!/usr/bin/env python3

"""Plot comparison of BWA-aln, BWA-mem, BWA-aln-mem, and Bowtie2 results.

Usage:
    python plot_map_results_bowtie2.py --bwa-aln /path/to/bwa-aln/bams --bwa-mem /path/to/bwa-mem/bams --bwa-aln-mem /path/to/bwa-aln-mem/bams --bowtie2 /path/to/bowtie2/bams [--output map_results.txt]

Creates a grouped bar chart showing read counts by species for each sample,
comparing BWA-aln, BWA-mem, BWA-aln-mem, and Bowtie2 results.
"""

import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
import subprocess
import sys
import os
import glob
import argparse

# Define colors for each category
species_colors = {
    "Mammoth": "#8FBC8F",    # Soft green (DarkSeaGreen)
    "Human": "#F4A460",       # Soft orange (SandyBrown)
    "Yersinia": "#87CEEB",    # Soft blue (SkyBlue)
    "Bacterial_noise": "#F2E394"         # Soft yellow (Cream)
}

# Species mapping based on read name prefix (update as needed)
read_prefix_mapping = {
    "NC_087342.1": "Mammoth",
    "NC_000001.11": "Human",
    "Yersinia_pestis_GCF_900460465.1": "Yersinia"
}

species = ["Mammoth", "Human", "Yersinia", "Bacterial_noise"]
data_types = ["bwa-aln", "bwa-mem", "bwa-aln-mem", "bowtie2"]
data_type_labels = {
    "bwa-aln": "BWA-aln",
    "bwa-mem": "BWA-mem",
    "bwa-aln-mem": "BWA-aln-mem",
    "bowtie2": "Bowtie2"
}

def parse_args():
    parser = argparse.ArgumentParser(description="Plot mapping results comparison")
    parser.add_argument("--bwa-aln", required=True, help="Path to BAM files folder for BWA-aln")
    parser.add_argument("--bwa-mem", required=True, help="Path to BAM files folder for BWA-mem")
    parser.add_argument("--bwa-aln-mem", required=True, help="Path to BAM files folder for BWA-aln-mem")
    parser.add_argument("--bowtie2", required=True, help="Path to BAM files folder for Bowtie2")
    parser.add_argument("--output", "-o", default="map_results.txt", help="Output file for results (default: map_results.txt)")
    return parser.parse_args()


def count_reads_from_bams(bam_dir, data_type):
    """Count reads by species from BAM files in a directory."""
    bam_files = sorted(glob.glob(os.path.join(bam_dir, "*.bam")))
    bam_files = [f for f in bam_files if not f.endswith(".bai")]

    if not bam_files:
        print(f"Warning: No BAM files found in {bam_dir}")
        return pd.DataFrame()

    print(f"Processing {len(bam_files)} BAM files from {bam_dir}...")

    results = []
    for bam_file in bam_files:
        # Extract sample ID from filename
        sample_id = os.path.basename(bam_file).split(".")[0]
        print(f"  Processing {sample_id}...")

        # Run samtools view and extract read name prefixes (get first 2 colon-separated fields for kraken:taxid detection)
        cmd = f"samtools view {bam_file} | cut -f 1 | cut -d ':' -f 1-2"
        result = subprocess.run(cmd, shell=True, capture_output=True, text=True)

        # Count reads by species
        counts = {"Mammoth": 0, "Human": 0, "Yersinia": 0, "Bacterial_noise": 0}
        for line in result.stdout.strip().split("\n"):
            if line:
                # Get first part for species mapping
                prefix = line.split(":")[0]
                sp = read_prefix_mapping.get(prefix, None)
                if sp:
                    counts[sp] += 1
                else:
                    # Everything else is Bacterial_noise
                    counts["Bacterial_noise"] += 1

        results.append({
            "type": data_type,
            "sample": sample_id,
            "Mammoth": counts["Mammoth"],
            "Human": counts["Human"],
            "Yersinia": counts["Yersinia"],
            "Bacterial_noise": counts["Bacterial_noise"]
        })

    return pd.DataFrame(results)


def generate_results_file(args):
    """Generate map_results.txt from BAM files."""
    print("Generating results from input files...")

    # Get bwa-aln counts
    print(f"\nProcessing BWA-aln BAMs: {args.bwa_aln}")
    bwa_aln = count_reads_from_bams(args.bwa_aln, "bwa-aln")

    # Get bwa-mem counts
    print(f"\nProcessing BWA-mem BAMs: {args.bwa_mem}")
    bwa_mem = count_reads_from_bams(args.bwa_mem, "bwa-mem")

    # Get bwa-aln-mem counts
    print(f"\nProcessing BWA-aln-mem BAMs: {args.bwa_aln_mem}")
    bwa_aln_mem = count_reads_from_bams(args.bwa_aln_mem, "bwa-aln-mem")

    # Get bowtie2 counts
    print(f"\nProcessing Bowtie2 BAMs: {args.bowtie2}")
    bowtie2 = count_reads_from_bams(args.bowtie2, "bowtie2")

    # Combine all results
    df = pd.concat([bwa_aln, bwa_mem, bwa_aln_mem, bowtie2], ignore_index=True)

    # Sort by type and sample
    type_order = {"bwa-aln": 0, "bwa-mem": 1, "bwa-aln-mem": 2, "bowtie2": 3}
    df["type_order"] = df["type"].map(type_order)
    df = df.sort_values(["type_order", "sample"]).drop(columns=["type_order"])

    # Save to file
    df.to_csv(args.output, sep="\t", index=False)
    print(f"\nResults saved to: {args.output}")

    return df


def plot_results(df, output):
    """Create the comparison plot."""
    samples = sorted(df["sample"].unique())

    # Create figure with subplots - one per sample, separate Y-axis for each
    fig, axes = plt.subplots(1, len(samples), figsize=(22, 6), sharey=False)

    if len(samples) == 1:
        axes = [axes]

    for idx, sample in enumerate(samples):
        ax = axes[idx]
        sample_data = df[df["sample"] == sample]

        x = np.arange(len(data_types))
        width = 0.2

        # Plot bars for each species
        for i, sp in enumerate(species):
            values = []
            for data_type in data_types:
                type_data = sample_data[sample_data["type"] == data_type]
                if len(type_data) > 0:
                    values.append(type_data[sp].values[0])
                else:
                    values.append(0)
            bars = ax.bar(x + i * width, values, width,
                   label=sp if idx == 0 else "",
                   color=species_colors[sp])
            # Add value labels on top of bars
            ax.bar_label(bars, fmt='%.0f', fontsize=7, rotation=90, padding=2)

        ax.set_xlabel("")
        ax.set_ylabel("Read count")
        ax.set_title(sample, fontsize=12, fontweight='bold')
        ax.set_xticks(x + width * 1.5)
        ax.set_xticklabels([data_type_labels[dt] for dt in data_types], rotation=0, ha='center', fontsize=7)
        ax.ticklabel_format(style='scientific', axis='y', scilimits=(0, 0))
        # Adjust y-axis to make room for labels
        ax.set_ylim(top=ax.get_ylim()[1] * 1.05)

    # Create species color legend (top right)
    from matplotlib.patches import Patch
    legend_elements = [Patch(facecolor=species_colors[sp], edgecolor='none', label=sp) for sp in species]

    legend = fig.legend(handles=legend_elements, title="Category",
               bbox_to_anchor=(0.99, 1), loc="upper left", fontsize=10)
    legend.get_title().set_fontweight('bold')

    plt.suptitle("Read Counts: BWA-aln vs BWA-mem vs BWA-aln-mem vs Bowtie2",
                 fontsize=14, fontweight='bold', y=1.02)
    plt.tight_layout()
    out_path = output if output.endswith(".pdf") else output + ".pdf"
    plt.savefig(out_path, format="pdf", bbox_inches='tight')
    print(f"\nPlot saved to: {out_path}")


def print_summary(df):
    """Print summary statistics."""
    samples = sorted(df["sample"].unique())
    types = df["type"].unique()

    print("\n" + "="*70)
    print("SUMMARY STATISTICS")
    print("="*70)

    for data_type in types:
        type_data = df[df["type"] == data_type]
        print(f"\n{data_type.upper()}:")
        print("-" * 50)
        for _, row in type_data.iterrows():
            total = row["Mammoth"] + row["Human"] + row["Yersinia"] + row["Bacterial_noise"]
            print(f"  {row['sample']}: Mammoth={int(row['Mammoth']):,}, Human={int(row['Human']):,}, "
                  f"Yersinia={int(row['Yersinia']):,}, Bacterial_noise={int(row['Bacterial_noise']):,} (Total={int(total):,})")

    # Calculate difference between mapping types
    print("\n" + "="*70)
    print("MAPPING COMPARISON")
    print("="*70)

    bwa_aln_df = df[df["type"] == "bwa-aln"].set_index("sample")
    bwa_mem_df = df[df["type"] == "bwa-mem"].set_index("sample")
    bwa_aln_mem_df = df[df["type"] == "bwa-aln-mem"].set_index("sample")
    bowtie2_df = df[df["type"] == "bowtie2"].set_index("sample")

    print("\n{:<10} {:>12} {:>12} {:>12} {:>10}".format(
        "Sample", "BWA-aln", "BWA-mem", "BWA-aln-mem", "Bowtie2"))
    print("-" * 84)

    for sample in samples:
        aln_reads = bwa_aln_df.loc[sample, species].sum()
        mem_reads = bwa_mem_df.loc[sample, species].sum()
        aln_mem_reads = bwa_aln_mem_df.loc[sample, species].sum()
        bowtie2_reads = bowtie2_df.loc[sample, species].sum()

        print(f"{sample:<10} {int(aln_reads):>12,} {int(mem_reads):>12,} {int(aln_mem_reads):>12,} "
              f"{int(bowtie2_reads):>10,}")


def main():
    args = parse_args()
    df = generate_results_file(args)

    # Generate plot and print summary
    plot_results(df, args.output)
    print_summary(df)


if __name__ == "__main__":
    main()
