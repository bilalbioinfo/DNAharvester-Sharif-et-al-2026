#!/usr/bin/env python3
"""
Plot stacked bar chart of read counts by species from FASTQ files.

Usage:
    python plot_composition.py /path/to/samples_directory

Directory structure expected:
    samples_directory/
        sim-1/
            *_s1.fq.gz
        sim-2/
            *_s1.fq.gz
        ...

Read classification based on read name prefix:
    NC_087342.1 → Mammoth
    NC_000001.11 → Human
    Yersinia_pestis_GCF_900460465.1 → Yersinia
    Everything else → GTDB (bacteria)
"""

import os
import sys
import gzip
import glob
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

if len(sys.argv) < 2:
    print("Usage: python plot_composition.py /path/to/samples_directory")
    sys.exit(1)

input_dir = sys.argv[1]

# Define soft colors for each category
colors = {
    "Mammoth": "#8FBC8F",    # Soft green (DarkSeaGreen)
    "Human": "#F4A460",      # Soft orange (SandyBrown)
    "Yersinia": "#87CEEB",   # Soft blue (SkyBlue)
    "GTDB": "#F2E394"        # Soft yellow (Cream)
}

# Read name prefix to category mapping
prefix_to_category = {
    "NC_087342.1": "Mammoth",
    "NC_000001.11": "Human",
    "Yersinia_pestis_GCF_900460465.1": "Yersinia"
}

categories = ["Mammoth", "Human", "Yersinia", "GTDB"]

def count_reads_in_sample(sample_dir):
    """Count reads by category from all *_s1.fq.gz files in sample directory."""

    # Initialize counters
    counts = {
        "Mammoth": 0,
        "Human": 0,
        "Yersinia": 0,
        "GTDB": 0
    }

    # Find all R1 fastq files
    fastq_files = glob.glob(os.path.join(sample_dir, "*_s1.fq.gz"))

    if not fastq_files:
        print(f"  Warning: No *_s1.fq.gz files found in {sample_dir}")
        return counts

    # Process each fastq file
    for fq_file in fastq_files:
        print(f"  Processing: {os.path.basename(fq_file)}")

        with gzip.open(fq_file, 'rt') as f:
            for line in f:
                # Check if line is a read header (starts with @)
                if line.startswith('@'):
                    # Extract the read name prefix (before the first colon)
                    read_name = line[1:].split(':')[0]

                    # Classify the read
                    if read_name == "NC_087342.1":
                        counts["Mammoth"] += 1
                    elif read_name == "NC_000001.11":
                        counts["Human"] += 1
                    elif read_name == "Yersinia_pestis_GCF_900460465.1":
                        counts["Yersinia"] += 1
                    else:
                        counts["GTDB"] += 1

    return counts

# Find all sample directories
sample_dirs = sorted([d for d in os.listdir(input_dir)
                      if os.path.isdir(os.path.join(input_dir, d))])

if not sample_dirs:
    print(f"No sample directories found in {input_dir}")
    sys.exit(1)

print(f"Found {len(sample_dirs)} sample directories")

# Count reads for each sample
results = []
for sample_id in sample_dirs:
    sample_path = os.path.join(input_dir, sample_id)
    print(f"\nProcessing {sample_id}...")

    counts = count_reads_in_sample(sample_path)

    results.append({
        "sample_id": sample_id,
        "Mammoth": counts["Mammoth"],
        "Human": counts["Human"],
        "Yersinia": counts["Yersinia"],
        "GTDB": counts["GTDB"]
    })

# Create DataFrame
df = pd.DataFrame(results)
df = df.set_index("sample_id")

print("\n" + "="*60)
print("READ COUNTS BY CATEGORY")
print("="*60)
print(df)
print("\nTotals per sample:")
print(df.sum(axis=1))

# Save results to TSV
df.to_csv("composition_counts.tsv", sep="\t")
print("\nResults saved to: composition_counts.tsv")

# Plot grouped bar chart
fig, ax = plt.subplots(figsize=(10, 6))

x = np.arange(len(df))
width = 0.2

# Create grouped bars
for i, cat in enumerate(categories):
    bars = ax.bar(x + i * width, df[cat], width,
                  label=cat, color=colors[cat])
    # Add value labels on top of bars
    ax.bar_label(bars, fmt='%.0f', fontsize=8, rotation=90, padding=2)

ax.set_xlabel("Sample", fontsize=9)
ax.set_ylabel("Read count", fontsize=9)
ax.set_title("Read composition per sample", fontsize=12, fontweight='bold')
ax.set_xticks(x + width * 1.5)
ax.set_xticklabels(df.index, rotation=45, ha='right', fontsize=9)
ax.ticklabel_format(style='scientific', axis='y', scilimits=(0, 0))

# Adjust y-axis to make room for labels
ax.set_ylim(top=ax.get_ylim()[1] * 1.15)

# Create legend
from matplotlib.patches import Patch
legend_elements = [Patch(facecolor=colors[cat], edgecolor='none', label=cat) for cat in categories]
legend = ax.legend(handles=legend_elements, title="Category",
                   bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=9)
legend.get_title().set_fontweight('bold')

plt.tight_layout()
plt.savefig("composition_barplot.pdf", dpi=300, bbox_inches='tight')
print("Plot saved to: composition_barplot.pdf")