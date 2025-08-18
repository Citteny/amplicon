import argparse
import os
import re
import pandas as pd


def merge_sample_stats(alignment_summary, fastq_counts):
    """Read one alignment summary and its fastq counts into a DataFrame."""
    aln_df = pd.read_csv(alignment_summary, sep="\t")

    counts = {}
    with open(fastq_counts) as f:
        for line in f:
            if ":" in line:
                key, val = line.strip().split(":", 1)
                key = key.strip().replace(" ", "_")
                val = re.sub(r"[^\d]", "", val)  # keep only digits
                counts[key] = int(val) if val else 0

    for key, val in counts.items():
        aln_df.insert(1, key, [val])
    return aln_df


def main():
    parser = argparse.ArgumentParser(description="Merge per-sample stats into final table.")
    parser.add_argument("--alignment-stats", nargs="+", required=True,
                        help="List of alignment summary TSVs")
    parser.add_argument("--fastq-counts", nargs="+", required=True,
                        help="List of fastq count files")
    parser.add_argument("--output", required=True,
                        help="Final stats TSV output path")
    args = parser.parse_args()

    if len(args.alignment_stats) != len(args.fastq_counts):
        raise ValueError("Number of alignment_stats and fastq_counts must match")

    dfs = [merge_sample_stats(aln, fq)
           for aln, fq in zip(args.alignment_stats, args.fastq_counts)]
    final_df = pd.concat(dfs, ignore_index=True)

    os.makedirs(os.path.dirname(args.output), exist_ok=True)
    final_df.to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
