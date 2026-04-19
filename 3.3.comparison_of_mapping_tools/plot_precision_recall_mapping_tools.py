#!/usr/bin/env python3
"""Plot precision and recall for Mammoth (NC_087342.1) reads across four pipelines.

Precision: Of all reads that mapped to the target genome, what fraction are
           authentic NC_087342.1 reads?  TP / (TP + FP)

Recall:    Of all authentic NC_087342.1 reads in the sample, what fraction
           did the pipeline recover?  TP / (TP + FN)

Usage:
    python plot_precision_recall_bowtie2.py \
        --fastq /path/to/fastq/dir \
        --bwa-aln /path/to/bwa-aln/bams \
        --bwa-mem /path/to/bwa-mem/bams \
        --bwa-aln-mem /path/to/bwa-aln-mem/bams \
        --bowtie2 /path/to/bowtie2/bams \
        [--output precision_recall.pdf]
"""

import os
import sys
import gzip
import glob
import subprocess
import argparse

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

# ── Colors for the five pipeline methods ─────────────────────────────────────
method_colors = {
    "bwa-aln":     "#9B7FD4",   # Medium lavender
    "bwa-mem":     "#E8867F",   # Medium salmon
    "bwa-aln-mem": "#FFAE80",   # Medium peach
    "bowtie2":     "#7BB8BA",   # Medium teal
}
method_labels = {
    "bwa-aln":     "BWA-aln",
    "bwa-mem":     "BWA-mem",
    "bwa-aln-mem": "BWA-aln-mem",
    "bowtie2":     "Bowtie2",
}

TARGET_PREFIX = "NC_087342.1"

read_prefix_mapping = {
    "NC_087342.1":                        "Mammoth",
    "NC_000001.11":                       "Human",
    "Yersinia_pestis_GCF_900460465.1":    "Yersinia",
}


# ── CLI ───────────────────────────────────────────────────────────────────────
def parse_args():
    p = argparse.ArgumentParser(description="Plot precision & recall for Mammoth reads")
    p.add_argument("--fastq",            "-f", required=True,
                   help="Directory with merged fastp FASTQ files (ground truth)")
    p.add_argument("--bwa-aln",          required=True,
                   help="BAM directory – BWA-aln")
    p.add_argument("--bwa-mem",          required=True,
                   help="BAM directory – BWA-mem")
    p.add_argument("--bwa-aln-mem",      required=True,
                   help="BAM directory – BWA-aln-mem")
    p.add_argument("--bowtie2",          required=True,
                   help="BAM directory – Bowtie2")
    p.add_argument("--output",           "-o", default="precision_recall.pdf",
                   help="Output PDF file (default: precision_recall.pdf)")
    return p.parse_args()


# ── FASTQ ground truth ────────────────────────────────────────────────────────
def count_fastq_mammoth(fastq_dir):
    """Return {sample_id: mammoth_read_count} from merged fastp FASTQ files."""
    files = sorted(glob.glob(os.path.join(fastq_dir, "sim-*.merged.fastp.fastq.gz")))
    if not files:
        print(f"Error: no 'sim-*.merged.fastp.fastq.gz' files found in {fastq_dir}")
        sys.exit(1)

    from collections import defaultdict
    per_sample = defaultdict(int)

    for fq in files:
        sample_id = os.path.basename(fq).split("_")[0]
        print(f"  Counting FASTQ: {os.path.basename(fq)}")
        with gzip.open(fq, 'rt') as f:
            for line in f:
                if line.startswith('@'):
                    if line[1:].split(':')[0] == TARGET_PREFIX:
                        per_sample[sample_id] += 1
    return dict(per_sample)


# ── BAM counts ────────────────────────────────────────────────────────────────
def count_bam_mammoth(bam_dir, method_label):
    """Return {sample_id: (total_reads, mammoth_reads)} from BAM files."""
    bam_files = sorted(glob.glob(os.path.join(bam_dir, "*.bam")))
    bam_files = [f for f in bam_files if not f.endswith(".bai")]
    if not bam_files:
        print(f"Warning: no BAM files found in {bam_dir}")
        return {}

    from collections import defaultdict
    totals   = defaultdict(int)
    mammoths = defaultdict(int)

    for bam in bam_files:
        sample_id = os.path.basename(bam).split(".")[0]
        print(f"  [{method_label}] Processing {os.path.basename(bam)}")
        cmd = f"samtools view {bam} | cut -f 1 | cut -d ':' -f 1"
        result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
        for line in result.stdout.splitlines():
            if line:
                totals[sample_id] += 1
                if line == TARGET_PREFIX:
                    mammoths[sample_id] += 1

    return {sid: (totals[sid], mammoths[sid]) for sid in totals}


# ── Metrics ───────────────────────────────────────────────────────────────────
def compute_metrics(fastq_counts, bam_counts):
    """
    fastq_counts : {sample: mammoth_ground_truth}
    bam_counts   : {sample: (total_in_bam, mammoth_in_bam)}
    Returns DataFrame with columns: sample, precision, recall
    """
    rows = []
    for sample, gt in fastq_counts.items():
        if sample not in bam_counts:
            print(f"  Warning: {sample} not in BAM dir, skipping.")
            continue
        total, tp = bam_counts[sample]
        fp = total - tp
        fn = gt - tp
        precision = tp / (tp + fp) if (tp + fp) > 0 else float('nan')
        recall    = tp / (tp + fn) if (tp + fn) > 0 else float('nan')
        rows.append({"sample": sample, "precision": precision, "recall": recall,
                     "TP": tp, "FP": fp, "FN": fn, "gt_mammoth": gt})
    return pd.DataFrame(rows).sort_values("sample").reset_index(drop=True)


# ── Plot ──────────────────────────────────────────────────────────────────────
def plot_results(all_metrics, output_path):
    """
    all_metrics : {method_key: DataFrame(sample, precision, recall)}
    Two subplots side-by-side: left = Precision, right = Recall.
    X-axis = samples; one bar per method per sample.
    """
    methods   = list(all_metrics.keys())
    samples   = sorted(all_metrics[methods[0]]["sample"].unique())
    n_samples = len(samples)
    n_methods = len(methods)

    bar_width = 0.13
    x = np.arange(n_samples) * 0.7

    fig, axes = plt.subplots(1, 2, figsize=(max(12, 3 * n_samples), 6), sharey=True)
    panel_titles = ["Precision", "Recall Rate"]
    metric_keys  = ["precision", "recall"]

    for ax_idx, (ax, metric, title) in enumerate(zip(axes, metric_keys, panel_titles)):
        for m_idx, method in enumerate(methods):
            df     = all_metrics[method]
            values = [
                df.loc[df["sample"] == s, metric].values[0]
                if s in df["sample"].values else 0.0
                for s in samples
            ]
            offset = (m_idx - (n_methods - 1) / 2) * bar_width
            bars = ax.bar(x + offset, values, bar_width,
                          color=method_colors[method],
                          label=method_labels[method],
                          edgecolor="white", linewidth=0.5)
            ax.bar_label(bars, fmt="%.4f", fontsize=6.5, rotation=90, padding=3)

        ax.set_ylim(0, 1.18)
        ax.set_title(title, fontsize=13, fontweight="bold")
        ax.set_ylabel("Rate" if ax_idx == 0 else "")
        ax.set_xticks(x)
        ax.set_xticklabels(samples, fontsize=10)
        ax.set_xlabel("Sample")

    # Shared legend to the right
    legend_elements = [
        Patch(facecolor=method_colors[m], edgecolor="none", label=method_labels[m])
        for m in methods
    ]
    legend = fig.legend(handles=legend_elements, title="Pipeline",
                        bbox_to_anchor=(1.0, 0.88), loc="upper left", fontsize=9)
    legend.get_title().set_fontweight("bold")

    plt.suptitle(
        "Precision & Recall for Mammoth (NC_087342.1) reads",
        fontsize=14, fontweight="bold", y=1.02
    )
    plt.tight_layout()
    plt.savefig(output_path + ".pdf", format="pdf", bbox_inches="tight")
    print(f"Plot saved to: {output_path}")


# ── Summary save ─────────────────────────────────────────────────────────────
def save_summary(all_metrics, output_path):
    txt_path = os.path.splitext(output_path)[0] + ".txt"
    lines = []
    lines.append("=" * 65)
    lines.append("PRECISION & RECALL SUMMARY")
    lines.append("=" * 65)
    lines.append(f"{'Sample':<10} {'Method':<44} {'Precision':>10} {'Recall':>10}  {'TP':>8} {'FP':>8} {'FN':>8}")
    lines.append("-" * 65)
    for method, df in all_metrics.items():
        for _, row in df.iterrows():
            lines.append(
                f"{row['sample']:<10} {method_labels[method]:<44} "
                f"{row['precision']:>10.4f} {row['recall']:>10.4f}  "
                f"{int(row['TP']):>8,} {int(row['FP']):>8,} {int(row['FN']):>8,}"
            )
    lines.append("")
    with open(txt_path, "w") as f:
        f.write("\n".join(lines))
    print(f"Summary saved to: {txt_path}")


# ── Main ──────────────────────────────────────────────────────────────────────
def main():
    args = parse_args()

    print("── Ground truth from FASTQ ─────────────────────────────────────")
    fastq_counts = count_fastq_mammoth(args.fastq)
    print(f"  Samples: {sorted(fastq_counts.keys())}\n")

    method_dirs = {
        "bwa-aln":     args.bwa_aln,
        "bwa-mem":     args.bwa_mem,
        "bwa-aln-mem": args.bwa_aln_mem,
        "bowtie2":     args.bowtie2,
    }

    all_metrics = {}
    for method, bam_dir in method_dirs.items():
        print(f"── BAM counts: {method} ─────────────────────────────────────────")
        bam_counts = count_bam_mammoth(bam_dir, method)
        all_metrics[method] = compute_metrics(fastq_counts, bam_counts)
        print()

    save_summary(all_metrics, args.output)
    plot_results(all_metrics, args.output)


if __name__ == "__main__":
    main()
