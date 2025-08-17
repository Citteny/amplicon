import pandas as pd
import re
import argparse

def parse_flagstat(flagstat_file):
    """Parse samtools flagstat file."""
    total = mapped = properly_paired = duplicates = 0
    mapped_pct = properly_paired_pct = duplicate_pct = 0.0

    with open(flagstat_file) as f:
        for line in f:
            line = line.strip()
            if "in total" in line:
                total = int(line.split()[0])
            elif " mapped (" in line:
                mapped = int(line.split()[0])
                mapped_pct = float(re.search(r'\(([\d.]+)%.+\)', line).group(1))
            elif "properly paired" in line:
                properly_paired = int(line.split()[0])
                properly_paired_pct = float(re.search(r'\(([\d.]+)%.+\)', line).group(1))
            elif line.endswith("duplicates"):
                duplicates = int(line.split()[0])
                duplicate_pct = round(duplicates * 100 / total, 2) if total else 0

    unmapped = total - mapped
    unmapped_pct = round(100 - mapped_pct, 2)

    return {
        "Total_BAM_Reads": total,
        "Mapped_Reads": mapped,
        "Mapped_Percent": mapped_pct,
        "Unmapped_Reads": unmapped,
        "Unmapped_Percent": unmapped_pct,
        "Properly_Paired": properly_paired,
        "Properly_Paired_Percent": properly_paired_pct,
        "Duplicates": duplicates,
        "Duplicate_Percent": duplicate_pct
    }

def parse_stats(stats_file):
    """Parse samtools stats file using regex."""
    avg_quality = insert_mean = insert_std = error_rate = 0.0
    number_regex = re.compile(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?")  # matches floats including scientific notation

    with open(stats_file) as f:
        for line in f:
            line = line.strip()
            if "average quality:" in line:
                match = number_regex.search(line)
                if match:
                    avg_quality = float(match.group())
            elif "insert size average:" in line:
                match = number_regex.search(line)
                if match:
                    insert_mean = float(match.group())
            elif "insert size standard deviation:" in line:
                match = number_regex.search(line)
                if match:
                    insert_std = float(match.group())
            elif "error rate:" in line:
                match = number_regex.search(line)
                if match:
                    error_rate = float(match.group())

    return {
        "Average_Quality": avg_quality,
        "Insert_Size_Mean": insert_mean,
        "Insert_Size_StdDev": insert_std,
        "Error_Rate": error_rate
    }


def main():
    parser = argparse.ArgumentParser(description="Parse samtools flagstat and stats into a TSV summary")
    parser.add_argument("--sample", required=True, help="Sample name")
    parser.add_argument("--flagstat", required=True, help="Path to samtools flagstat output")
    parser.add_argument("--stats", required=True, help="Path to samtools stats output")
    parser.add_argument("--output", required=True, help="Path to output TSV file")
    args = parser.parse_args()

    flagstat_data = parse_flagstat(args.flagstat)
    stats_data = parse_stats(args.stats)

    # Merge all metrics
    summary = {"Sample": args.sample}
    summary.update(flagstat_data)
    summary.update(stats_data)

    # Convert to DataFrame and write TSV
    df = pd.DataFrame([summary])
    df.to_csv(args.output, sep="\t", index=False)

if __name__ == "__main__":
    main()
