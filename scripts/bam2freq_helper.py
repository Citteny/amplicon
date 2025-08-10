# bam2freq_helper.py

import subprocess
import re
from pathlib import Path
from snakemake import input, output, params, log


def parse_base_string(base_str):
    counts = [0] * 10
    i = 0
    while i < len(base_str):
        char = base_str[i]
        if char == "^":
            i += 2
        elif char in "+-":
            i += 1
            m = re.match(r"\d+", base_str[i:])
            if m:
                length = int(m.group())
                i += len(m.group()) + length
        else:
            symbol_map = {
                '.': 0, ',': 1,
                'A': 2, 'a': 3,
                'C': 4, 'c': 5,
                'T': 6, 't': 7,
                'G': 8, 'g': 9
            }
            if char in symbol_map:
                counts[symbol_map[char]] += 1
            i += 1
    return counts


def run_mpileup(bam, genome, targets, quality, output_path, include_all, disable_baq):
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    view_cmd = ["samtools", "view", "-hb"]
    if not include_all:
        view_cmd += ["-f", "3"]
    view_cmd.append(bam)

    mpileup_cmd = [
        "samtools", "mpileup", f"-Q{quality}",
        "-d10000000", "-f", genome, "-l", targets
    ]
    if include_all:
        mpileup_cmd.append("-A")
    if disable_baq:
        mpileup_cmd.append("-B")
    mpileup_cmd.append("-")  # read from stdin

    with subprocess.Popen(view_cmd, stdout=subprocess.PIPE) as view_proc, \
         subprocess.Popen(mpileup_cmd, stdin=view_proc.stdout, stdout=subprocess.PIPE, text=True) as mpileup_proc:

        view_proc.stdout.close()
        with output_path.open("w") as fout:
            header = "\t".join(["CHR","POS","DEPTH","REF","R+","R-","A+","A-","C+","C-","T+","T-","G+","G-"]) + "\n"
            fout.write(header)
            for line in mpileup_proc.stdout:
                if not line.startswith("chr"):
                    continue
                chrom, pos, ref, *_ = line.strip().split("\t")
                base_string = line.strip().split("\t")[4]
                counts = parse_base_string(base_string)
                total_depth = sum(counts)
                fout.write(f"{chrom}\t{pos}\t{total_depth}\t{ref}\t" + "\t".join(map(str, counts)) + "\n")


run_mpileup(
    bam=input.bam,
    genome=input.ref,
    targets=input.targets,
    quality=params.quality,
    output_path=output.freq,
    include_all=params.all_reads,
    disable_baq=params.disable_baq
)
