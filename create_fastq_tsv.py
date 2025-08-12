#!/usr/bin/env python3
import os
import re
import argparse
from pathlib import Path
import pandas as pd

def parse_illumina_filename(filename):
    """
    Parse Illumina FASTQ filename to extract sample, lane (optional), and read information.
    """
    base_name = re.sub(r'\.(fastq|fq)(\.gz)?$', '', filename)
    pattern = r'^(.+?)(?:_(L\d+))?_(R[12])(?:_(\d+))?$'
    match = re.match(pattern, base_name)
    if match:
        return {
            'sample': match.group(1),
            'lane': match.group(2) if match.group(2) else 'L000',
            'read': match.group(3),
            'set': match.group(4) if match.group(4) else '001',
            'filename': filename
        }
    else:
        print(f"Warning: Could not parse filename: {filename}")
        return None

def collect_fastq_files(directory_path):
    """
    Collect FASTQ files into a list of parsed dictionaries.
    """
    extensions = ('.fastq', '.fq', '.fastq.gz', '.fq.gz')
    fastq_files = [f for f in Path(directory_path).rglob('*') if f.name.endswith(extensions)]
    results = []
    for path in fastq_files:
        parsed = parse_illumina_filename(path.name)
        if parsed:
            parsed['filepath'] = str(path)
            results.append(parsed)
    return results

def main():
    parser = argparse.ArgumentParser(description="Organize FASTQ files into sorted TSV format")
    parser.add_argument('directory', help='Directory containing FASTQ files')
    parser.add_argument('-o', '--output', help='Output TSV file (default: print to stdout)')
    parser.add_argument('--dry-run', action='store_true', help='Show what files would be processed without output')
    args = parser.parse_args()

    if not os.path.isdir(args.directory):
        print(f"Error: Directory '{args.directory}' does not exist")
        return 1

    parsed_data = collect_fastq_files(args.directory)
    if not parsed_data:
        print("No FASTQ files found")
        return 0

    # Create DataFrame and sort
    df = pd.DataFrame(parsed_data, columns=["sample", "lane", "read", "set", "filename", "filepath"])
    df.sort_values(by=["sample", "lane", "read", "set"], inplace=True)

    if args.dry_run:
        print(df)
    else:
        if args.output:
            df.to_csv(args.output, sep="\t", index=False)
            print(f"TSV output written to: {args.output}")
        else:
            print(df.to_csv(sep="\t", index=False), end="")

    return 0

if __name__ == "__main__":
    main()
