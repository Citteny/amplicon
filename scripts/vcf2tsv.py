import argparse
import pysam
import csv
import sys

def clean_info_value(val):
    """Convert bytes or strings to normal string and fix escaped characters like \x3b and \x3d"""
    if isinstance(val, bytes):
        val = val.decode("utf-8")
    if isinstance(val, str):
        val = val.encode("utf-8").decode("unicode_escape")
    elif isinstance(val, (list, tuple)):
        val = [clean_info_value(x) for x in val]
        val = ",".join(map(str, val))
    return val


def vcf_to_tsv(vcf_file, tsv_file):
    vcf = pysam.VariantFile(vcf_file)
    samples = list(vcf.header.samples)

    # Dynamically get all INFO field names
    info_names = list(vcf.header.info.keys())

    # Build header
    header = ["CHROM", "POS", "REF", "ALT", "QUAL", "FILTER"] + info_names
    for s in samples:
        header.extend([f"{s}_GT", f"{s}_DP", f"{s}_AD", f"{s}_FREQ"])

    with open(tsv_file, "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t")
        writer.writerow(header)

        for rec in vcf:
            # Standard VCF fields
            row = [
                rec.chrom,
                rec.pos,
                rec.ref,
                ",".join(rec.alts) if rec.alts else ".",
                rec.qual if rec.qual is not None else ".",
                ",".join(rec.filter.keys()) if rec.filter.keys() else "PASS"
            ]

            # INFO fields
            for info in info_names:
                val = rec.info.get(info, ".")
                val = clean_info_value(val)
                row.append(val)
            

            # Per-sample FORMAT fields
            for s in samples:
                sample = rec.samples[s]
                # GT
                gt = sample.get("GT")
                if gt is None or all(allele is None for allele in gt):
                    row.append("")
                else:
                    row.append("/".join(str(a) if a is not None else "." for a in gt))
                # DP
                dp = sample.get("DP")
                row.append(dp if dp is not None else "")
                # AD
                ad = sample.get("AD")
                if isinstance(ad, (list, tuple)):
                    ad = ",".join(str(a) for a in ad)
                row.append(ad if ad is not None else "")
                # FREQ
                freq = sample.get("FREQ")
                row.append(freq if freq is not None else "")


            writer.writerow(row)

def main():
    parser = argparse.ArgumentParser(description="Convert VCF or VCF.GZ to simplified TSV.")

    parser.add_argument("-i", "--input", required=True, help="Input VCF file (.vcf or .vcf.gz)")
    
    parser.add_argument("-o", "--output", required=True, help="Output TSV file")

    args = parser.parse_args()
    vcf_to_tsv(args.input, args.output)

if __name__ == "__main__":
    main()