#!/usr/bin/env python3
"""
Script to organize FASTQ files by sample name, lane, and read based on Illumina naming convention.
Illumina naming format: [Sample]_[Barcode]_L[Lane]_R[Read]_[Set].fastq[.gz]
Example: Sample1_S1_L001_R1_001.fastq.gz
"""

import os
import re
import yaml
import argparse
from pathlib import Path

def parse_illumina_filename(filename):
    """
    Parse Illumina FASTQ filename to extract sample, lane, and read information.

    Handles formats like:
    [Sample]_[Barcode]_L[Lane]_R[Read]_[Set].fastq.gz
    [Sample]_[Barcode]_L[Lane]_R[Read].fq
    etc.

    Returns: dict with sample, barcode, lane, read, set, and full filename
    """
    # Remove .fastq/.fq and optional .gz in one step
    base_name = re.sub(r'\.(fastq|fq)(\.gz)?$', '', filename)

    # Unified pattern with optional _Set
    pattern = r'^(.+?)_([^_]+)_(L\d+)_(R[12])(?:_(\d+))?$'
    match = re.match(pattern, base_name)

    if match:
        sample_name = match.group(1)
        barcode = match.group(2)
        lane = match.group(3)
        read = match.group(4)
        set_num = match.group(5) if match.group(5) else '001'

        return {
            'sample': sample_name,
            'barcode': barcode,
            'lane': lane,
            'read': read,
            'set': set_num,
            'filename': filename
        }
    else:
        print(f"Warning: Could not parse filename: {filename}")
        return None


def organize_fastq_files(directory_path):
    """
    Organize FASTQ files from directory into a nested dictionary:
    samples -> lanes -> reads -> list of file dicts
    """
    extensions = ('.fastq', '.fq', '.fastq.gz', '.fq.gz')
    fastq_files = [f for f in Path(directory_path).rglob('*') if f.name.endswith(extensions)]

    if not fastq_files:
        print(f"No FASTQ files found in {directory_path}")
        return {}

    organized = {}

    for path in fastq_files:
        parsed = parse_illumina_filename(path.name)
        if not parsed:
            continue

        # Traverse and insert using setdefault
        sample_dict = organized.setdefault(parsed['sample'], {})
        lane_dict = sample_dict.setdefault(parsed['lane'], {})
        read_list = lane_dict.setdefault(parsed['read'], [])

        read_list.append({
            'filename': parsed['filename'],
            'filepath': str(path),
            'barcode': parsed['barcode'],
            'set': parsed['set']
        })

    return organized


def create_yaml_output(organized_data, output_file=None):
    """
    Create YAML output from organized data structure.
    """
    if not organized_data:
        print("No data to write to YAML")
        return
    
    yaml_data = {
        'samples': organized_data,
        'summary': {
            'total_samples': len(organized_data),
            'samples_list': list(organized_data.keys())
        }
    }
    
    # Custom YAML formatting for better readability
    yaml_output = yaml.dump(
        yaml_data,
        default_flow_style=False,
        sort_keys=True,
        indent=2,
        width=120
    )
    
    if output_file:
        with open(output_file, 'w') as f:
            f.write(yaml_output)
        print(f"YAML output written to: {output_file}")
    else:
        print("YAML Output:")
        print("-" * 50)
        print(yaml_output)

def main():
    parser = argparse.ArgumentParser(
        description="Organize FASTQ files by sample, lane, and read into YAML format"
    )
    parser.add_argument(
        'directory',
        help='Directory containing FASTQ files'
    )
    parser.add_argument(
        '-o', '--output',
        help='Output YAML file (default: print to stdout)',
        default=None
    )
    parser.add_argument(
        '--dry-run',
        action='store_true',
        help='Show what files would be processed without creating output'
    )
    
    args = parser.parse_args()
    
    # Check if directory exists
    if not os.path.isdir(args.directory):
        print(f"Error: Directory '{args.directory}' does not exist")
        return 1
    
    print(f"Processing FASTQ files in: {args.directory}")
    
    # Organize the files
    organized_data = organize_fastq_files(args.directory)
    
    if args.dry_run:
        print("\nDry run - Files that would be processed:")
        for sample, lanes in organized_data.items():
            print(f"Sample: {sample}")
            for lane, reads in lanes.items():
                print(f"  {lane}:")
                for read, files in reads.items():
                    print(f"    {read}: {[f['filename'] for f in files]}")
    else:
        # Create YAML output
        create_yaml_output(organized_data, args.output)
    
    return 0

if __name__ == "__main__":
    main()

   