"""
Whole Exome Sequencing (WES) Snakemake Pipeline
Based on the provided workflow diagram
"""

import os
import pandas as pd

# Configuration
configfile: "analysis_config.yaml"

# Sample information


def read_sample_info(samples_path):
    df = pd.read_csv(samples_path, sep="\t")
    #  nested dict {sample: {read: filepath}}
    samples = (
        df.set_index(["sample", "read"])["filepath"]
        .unstack()             # rows = sample, columns = read
        .to_dict(orient="index")  
    )
    config['samples'] = samples


def get_input_fastqs_per_sample(wildcards):
    return {'R1': config['samples'][wildcards.sample]['R1'],
            'R2': config['samples'][wildcards.sample]['R2']}


read_sample_info(config['input_fastq'])

SAMPLES = config['samples']
REFERENCE = config["reference_genome"]
TARGETS = config["targets_bed"]

workdir:
    config['output_dir'] 

# Rule all - defines final outputs
rule all:
    input:
        # Final statistics
        "results/stats/final_stats.txt",
        # Parsed alignment summaries
        expand("results/stats/{sample}_alignment_summary.tsv", sample=SAMPLES),
        # Annotations
        expand("results/annotations/{sample}_annotated.vcf", sample=SAMPLES),
        # Variant calls
        expand("results/variants/samples/{sample}_mutect2_tumor.vcf.gz", sample=SAMPLES),
        "results/variants/merged_varscan2.vcf.gz"




rule fastq_counts:
    """Count reads in FASTQ files"""
    input:
        unpack(get_input_fastqs_per_sample),
    output:
        counts="results/stats/{sample}_fastq_counts.txt"
    shell:
        """
        echo "Total Reads: $(zcat {input.R1} | wc -l | awk '{{print $1/4}}')" >> {output.counts}
        """

rule alignment_bwa2:
    """Align reads using BWA-MEM2"""
    input:
        unpack(get_input_fastqs_per_sample),
        ref=REFERENCE,
    output:
        bam="results/alignment/{sample}_unsorted.bam"
    threads: 8
    envmodules: config['envmodules']['bwa']
    shell:
        """
        bwa-mem2 mem -t {threads} -R "@RG\\tID:{wildcards.sample}\\tSM:{wildcards.sample}" \
        {input.ref} {input.R1} {input.R2} | \
        samtools view -Sb - > {output.bam}
        """

rule samtools_sort:
    """Sort and index BAM files"""
    input:
        bam=rules.alignment_bwa2.output.bam
    output:
        sorted_bam="results/alignment/{sample}_sorted.bam",
        bai="results/alignment/{sample}_sorted.bam.bai"
    threads: 4
    envmodules: config['envmodules']['samtools']
    shell:
        """
        samtools sort -@ {threads} -o {output.sorted_bam} {input.bam}
        samtools index {output.sorted_bam}
        """

rule get_on_target_reads:
    input: bam=rules.samtools_sort.output.sorted_bam ,
           targets = config['targets_bed']
    output:
        on_target_reads = "results/stats/{sample}_reads_on_target.tsv" 
    shell: 
        """
        echo -e "On Target" > {output.on_target_reads}
        bedtools intersect -abam {input.bam} -b {input.targets} -bed -c \
        | awk '{
            readname = $4;
            sub(/\/[12]$/, "", readname);   # strip /1 or /2 at the end
            sum[readname] += $13;
        }
        END {
            for (read in sum)
                if (sum[read] > 0) count++;
            print count;
        }' >> {output.on_target_reads}
        """

rule per_base_depth:
    input:
        bam = rules.samtools_sort.output.sorted_bam ,
        targets = config['targets_bed']
    output:
        per_base_depth = "3_stats/{sample}/{sample}_per_base_depth.txt",
    shell: """
            samtools depth -s -aa -b {input.targets} {input.bam} -o {output.per_base_depth};
            """



rule alignment_stats:
    """Generate alignment statistics"""
    input:
        bam=rules.samtools_sort.output.sorted_bam
    output:
        stats="results/stats/{sample}_alignment_stats.txt"
    envmodules: config['envmodules']['samtools']
    shell:
        """
        samtools flagstat {input.bam} > {output.stats}
        samtools stats {input.bam} >> {output.stats}
        """

rule parse_alignment_stats:
    """Parse alignment statistics into a clean table format"""
    input:
        stats=rules.alignment_stats.output.stats
    output:
        parsed="results/stats/{sample}_alignment_summary.tsv"
    shell:
        """
        # Create header
        echo -e "Sample\tTotal_BAM_Reads\tMapped_Reads\tMapped_Percent\tUnmapped_Reads\tUnmapped_Percent\tProperly_Paired\tProperly_Paired_Percent\tDuplicates\tDuplicate_Percent\tAverage_Quality\tInsert_Size_Mean\tInsert_Size_StdDev\tError_Rate" > {output.parsed}
        
        # Extract key metrics using awk and grep
        SAMPLE="{wildcards.sample}"
        
        # From flagstat section
        TOTAL=$(grep "in total" {input.stats} | awk '{{print $1}}')
        MAPPED=$(grep "mapped (" {input.stats} | awk '{{print $1}}')
        MAPPED_PCT=$(grep "mapped (" {input.stats} | sed 's/.*(\([0-9.]*\)%.*/\1/')
        UNMAPPED=$((TOTAL - MAPPED))
        UNMAPPED_PCT=$(echo "scale=2; 100 - $MAPPED_PCT" | bc)
        PROPERLY_PAIRED=$(grep "properly paired" {input.stats} | awk '{{print $1}}')
        PROPERLY_PAIRED_PCT=$(grep "properly paired" {input.stats} | sed 's/.*(\([0-9.]*\)%.*/\1/')
        DUPLICATES=$(grep "duplicates$" {input.stats} | awk '{{print $1}}')
        DUPLICATE_PCT=$(echo "scale=2; $DUPLICATES * 100 / $TOTAL" | bc)
        
        # From stats section  
        AVG_QUALITY=$(grep "^SN.*average quality:" {input.stats} | awk '{{print $3}}')
        INSERT_MEAN=$(grep "^SN.*insert size average:" {input.stats} | awk '{{print $3}}')
        INSERT_STD=$(grep "^SN.*insert size standard deviation:" {input.stats} | awk '{{print $3}}')
        ERROR_RATE=$(grep "^SN.*error rate:" {input.stats} | awk '{{print $3}}')
        
        # Write parsed data
        echo -e "$SAMPLE\t$TOTAL\t$MAPPED\t$MAPPED_PCT\t$UNMAPPED\t$UNMAPPED_PCT\t$PROPERLY_PAIRED\t$PROPERLY_PAIRED_PCT\t$DUPLICATES\t$DUPLICATE_PCT\t$AVG_QUALITY\t$INSERT_MEAN\t$INSERT_STD\t$ERROR_RATE" >> {output.parsed}
        """

rule read_groups:
    """Add read groups and prepare for variant calling"""
    input:
        bam=rules.samtools_sort.output.sorted_bam
    output:
        rg_bam="results/preprocessing/{sample}_rg.bam"
    shell:
        """
        picard AddOrReplaceReadGroups \
        I={input.bam} \
        O={output.rg_bam} \
        RGID={wildcards.sample} \
        RGLB=lib1 \
        RGPL=illumina \
        RGPU=unit1 \
        RGSM={wildcards.sample}
        samtools index {output.rg_bam}
        """

rule target_creator:
    """Create target intervals for realignment"""
    input:
        bam=rules.read_groups.output.rg_bam,
        ref=REFERENCE,
        targets=TARGETS
    output:
        intervals="results/preprocessing/{sample}_target_intervals.list"
    shell:
        """
        gatk RealignerTargetCreator \
        -R {input.ref} \
        -I {input.bam} \
        -L {input.targets} \
        -o {output.intervals}
        """

rule indel_realigner:
    """Realign around indels"""
    input:
        bam=rules.read_groups.output.rg_bam,
        ref=REFERENCE,
        intervals=rules.target_creator.output.intervals
    output:
        realigned_bam="results/preprocessing/{sample}_realigned.bam"
    shell:
        """
        gatk IndelRealigner \
        -R {input.ref} \
        -I {input.bam} \
        -targetIntervals {input.intervals} \
        -o {output.realigned_bam}
        samtools index {output.realigned_bam}
        """

rule realign_stats:
    """Generate post-realignment statistics"""
    input:
        bam=rules.indel_realigner.output.realigned_bam
    output:
        stats="results/stats/{sample}_realign_stats.txt"
    envmodules: config['envmodules']['samtools']
    shell:
        """
        samtools flagstat {input.bam} > {output.stats}
        """

# =============================================================================
# VARIANT CALLING  
# =============================================================================

rule mutect2:
    """Call somatic variants with MuTect2"""
    input:
        bam=rules.indel_realigner.output.realigned_bam,
        ref=REFERENCE,
        targets=TARGETS
    output:
        vcf="results/variants/samples/{sample}_mutect2_tumor.vcf.gz"
    shell:
        """
        gatk Mutect2 \
        -R {input.ref} \
        -I {input.bam} \
        -L {input.targets} \
        -O {output.vcf}
        """

rule varscan2:
    """Call variants with VarScan2"""
    input:
        bam=rules.indel_realigner.output.realigned_bam,
        ref=REFERENCE
    output:
        vcf="results/variants/samples/{sample}_varscan2.vcf"
    envmodules: config['envmodules']['samtools']
    shell:
        """
        samtools mpileup -f {input.ref}  -a \
                         --max-depth 99999999  --count-orphans \
                          --no-BAQ --excl-flags UNMAP,QCFAIL,SECONDARY  {input.bam} | \
        varscan mpileup2cns --variants --output-vcf 1 > {output.vcf}
        """

rule bam_to_freq:
    input:
        bam="mapped/{sample}.sorted.bam",
        ref="ref/genome.fa",
        targets="ref/targets.bed"
    output:
        freq="freqs/{sample}.freq.txt"
    params:
        quality=30,
        all_reads=False,
        disable_baq=False
    log:
        "logs/freq/{sample}.log"
    script:
        "scripts/bam2freq_helper.py"

rule merge_variants:
    input:
        expand("results/variants/samples/{sample}_varscan2.vcf",sample=SAMPLES) 
    output:
        "results/variants/merged_varscan2.vcf.gz",
    shell:
        """
        bcftools merge -i ADP:avg,WT:sum,HET:sum,HOM:sum,NC:sum -m none --threads {threads} {input} | bcftools filter -i "INFO/HET>0|INFO/HOM>0" -Oz > {output}
        """


rule annotations:
    """Annotate variants with functional information"""
    input:
        vcf=rules.merge_variants.output
    output:
        annotated="results/annotations/{sample}_annotated.vcf"
    shell:
        """
        # Annotate with ANNOVAR, VEP, or snpEff
        annovar.pl {input.vcf} humandb/ -buildver hg38 \
        -protocol refGene,cytoBand,exac03,gnomad_exome \
        -operation g,r,f,f -nastring . -vcfinput -out results/annotations/{wildcards.sample}
        mv results/annotations/{wildcards.sample}.hg38_multianno.vcf {output.annotated}
        """

rule final_stats:
    """Generate final pipeline statistics"""
    input:
        fastq_counts=expand("results/stats/{sample}_fastq_counts.txt", sample=SAMPLES),
        alignment_stats=expand("results/stats/{sample}_alignment_stats.txt", sample=SAMPLES),
        realign_stats=expand("results/stats/{sample}_realign_stats.txt", sample=SAMPLES),
        variants=expand("results/variants/samples/{sample}_varscan2.vcf", sample=SAMPLES)
    output:
        final_stats="results/stats/final_stats.txt"
    shell:
        """
        echo "WES Pipeline Final Statistics" > {output.final_stats}
        echo "=============================" >> {output.final_stats}
        echo "Samples processed: {SAMPLES}" >> {output.final_stats}
        echo "Timestamp: $(date)" >> {output.final_stats}
        
        # Aggregate statistics from all samples
        for sample in {SAMPLES}; do
            echo "Sample: $sample" >> {output.final_stats}
            cat results/stats/${{sample}}_fastq_counts.txt >> {output.final_stats}
            echo "" >> {output.final_stats}
        done
        """