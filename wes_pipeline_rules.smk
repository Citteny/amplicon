"""
Whole Exome Sequencing (WES) Snakemake Pipeline
LSF-executor version (snakemake-executor-plugin-lsf)
"""

import os
import pandas as pd

# Configuration
configfile: "analysis_config.yaml"

# -----------------------------
# Shared defaults for LSF
# -----------------------------
DEFAULT_LSF_QUEUE = "short"
DEFAULT_MEM_MB    = 4000
DEFAULT_TIME_MIN  = 60
DEFAULT_THREADS   = 1
DEFAULT_PROJECT = "default"


# Sample information
def read_sample_info(samples_path):
    df = pd.read_csv(samples_path, sep="\t")
    # nested dict {sample: {read: filepath}}
    samples = (
        df.set_index(["sample", "read"])["filepath"]
        .unstack()             # rows = sample, columns = read
        .to_dict(orient="index")
    )
    config['samples'] = samples


def get_input_fastqs_per_sample(wildcards):
    return {
        'R1': config['samples'][wildcards.sample]['R1'],
        'R2': config['samples'][wildcards.sample]['R2']
    }

read_sample_info(config['input_fastq'])

SAMPLES   = config['samples']
REFERENCE = config["reference_genome"]
TARGETS   = config["targets_bed"]

workdir:
    config['output_dir']

# --------------------------------
# Rule all - defines final outputs
# --------------------------------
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

# --------------------------------
# QC: FASTQ counts
# --------------------------------
rule fastq_counts:
    """Count reads in FASTQ files"""
    input:
        unpack(get_input_fastqs_per_sample),
    output:
        counts="results/stats/{sample}_fastq_counts.txt"
    threads: DEFAULT_THREADS
    resources:
        mem_mb=DEFAULT_MEM_MB,
        time_min=DEFAULT_TIME_MIN,
        lsf_queue=DEFAULT_LSF_QUEUE,
        lsf_project=DEFAULT_PROJECT
    shell:
        r"""
        echo "Total Reads: $(zcat {input.R1} | wc -l | awk '{{print $1/4}}')" >> {output.counts}
        """

# --------------------------------
# Alignment
# --------------------------------
rule alignment_bwa:
    """Align reads using BWA-MEM"""
    input:
        unpack(get_input_fastqs_per_sample),
        ref=REFERENCE,
    output:
        bam="results/alignment/{sample}_unsorted.bam"
    threads: 8
    resources:
        mem_mb=16000,
        time_min=480,
        lsf_queue="medium",
        lsf_project=DEFAULT_PROJECT
    envmodules: config['envmodules']['bwa']
    shell:
        r"""
        bwa mem -t {threads} -R "@RG\tID:{wildcards.sample}\tSM:{wildcards.sample}" \
        {input.ref} {input.R1} {input.R2} | \
        samtools view -Sb - > {output.bam}
        """

rule samtools_sort:
    """Sort and index BAM files"""
    input:
        bam=rules.alignment_bwa.output.bam
    output:
        sorted_bam="results/alignment/{sample}_sorted.bam",
        bai="results/alignment/{sample}_sorted.bam.bai"
    threads: 4
    resources:
        mem_mb=DEFAULT_MEM_MB,
        time_min=DEFAULT_TIME_MIN,
        lsf_queue=DEFAULT_LSF_QUEUE,
        lsf_project=DEFAULT_PROJECT
    envmodules: config['envmodules']['samtools']
    shell:
        r"""
        samtools sort -@ {threads} -o {output.sorted_bam} {input.bam}
        samtools index {output.sorted_bam}
        """

# --------------------------------
# Target coverage & depth
# --------------------------------
rule get_on_target_reads:
    input:
        bam=rules.samtools_sort.output.sorted_bam,
        targets=config['targets_bed']
    output:
        on_target_reads="results/stats/{sample}_reads_on_target.tsv"
    threads: DEFAULT_THREADS
    resources:
        mem_mb=DEFAULT_MEM_MB,
        time_min=DEFAULT_TIME_MIN,
        lsf_queue=DEFAULT_LSF_QUEUE,
        lsf_project=DEFAULT_PROJECT
    shell:
        r"""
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
        bam=rules.samtools_sort.output.sorted_bam,
        targets=config['targets_bed']
    output:
        per_base_depth="3_stats/{sample}/{sample}_per_base_depth.txt",
    threads: DEFAULT_THREADS
    resources:
        mem_mb=DEFAULT_MEM_MB,
        time_min=DEFAULT_TIME_MIN,
        lsf_queue=DEFAULT_LSF_QUEUE,
        lsf_project=DEFAULT_PROJECT
    shell:
        r"""
        samtools depth -s -aa -b {input.targets} {input.bam} -o {output.per_base_depth}
        """

# --------------------------------
# Alignment statistics
# --------------------------------
rule alignment_stats:
    """Generate alignment statistics"""
    input:
        bam=rules.samtools_sort.output.sorted_bam
    output:
        flagstat="results/stats/{sample}_samtools_flagstat.txt",
        stats="results/stats/{sample}_samtools_stats.txt"
    threads: DEFAULT_THREADS
    resources:
        mem_mb=DEFAULT_MEM_MB,
        time_min=DEFAULT_TIME_MIN,
        lsf_queue=DEFAULT_LSF_QUEUE,
        lsf_project=DEFAULT_PROJECT
    envmodules: config['envmodules']['samtools']
    shell:
        r"""
        samtools flagstat {input.bam} > {output.flagstat}
        samtools stats {input.bam} > {output.stats}
        """


rule parse_alignment_stats:
    """Parse alignment statistics into a clean table format"""
    input:
        flagstat=rules.alignment_stats.output.flagstat,
        stats=rules.alignment_stats.output.stats
    output:
        parsed="results/stats/{sample}_alignment_summary.tsv"
    threads: DEFAULT_THREADS
    resources:
        mem_mb=DEFAULT_MEM_MB,
        time_min=DEFAULT_TIME_MIN,
        lsf_queue=DEFAULT_LSF_QUEUE,
        lsf_project=DEFAULT_PROJECT
    shell:
        r"""
        # Create header
        echo -e "Sample\tTotal_BAM_Reads\tMapped_Reads\tMapped_Percent\tUnmapped_Reads\tUnmapped_Percent\tProperly_Paired\tProperly_Paired_Percent\tDuplicates\tDuplicate_Percent\tAverage_Quality\tInsert_Size_Mean\tInsert_Size_StdDev\tError_Rate" > {output.parsed}

        SAMPLE="{wildcards.sample}"

        # --- from flagstat ---
        TOTAL=$(grep "in total" {input.flagstat} | awk '{{print $1}}')
        MAPPED=$(grep " mapped (" {input.flagstat} | awk '{{print $1}}')
        MAPPED_PCT=$(grep " mapped (" {input.flagstat} | awk -F'[()%]' '{{print $2}}')
        UNMAPPED=$((TOTAL - MAPPED))
        UNMAPPED_PCT=$(echo "scale=2; 100 - $MAPPED_PCT" | bc)
        PROPERLY_PAIRED=$(grep "properly paired" {input.flagstat} | awk '{{print $1}}')
        PROPERLY_PAIRED_PCT=$(grep "properly paired" {input.flagstat} | awk -F'[()%]' '{{print $2}}')
        DUPLICATES=$(grep "duplicates" {input.flagstat} | awk '{{print $1}}')
        DUPLICATE_PCT=$(echo "scale=2; $DUPLICATES * 100 / $TOTAL" | bc)

        # --- from stats ---
        AVG_QUALITY=$(grep "^SN" {input.stats} | grep "average quality:" | awk '{{print $4}}')
        INSERT_MEAN=$(grep "^SN" {input.stats} | grep "insert size average:" | awk '{{print $4}}')
        INSERT_STD=$(grep "^SN" {input.stats} | grep "insert size standard deviation:" | awk '{{print $5}}')
        ERROR_RATE=$(grep "^SN" {input.stats} | grep "error rate:" | awk '{{print $4}}')

        # Write row
        echo -e "$SAMPLE\t$TOTAL\t$MAPPED\t$MAPPED_PCT\t$UNMAPPED\t$UNMAPPED_PCT\t$PROPERLY_PAIRED\t$PROPERLY_PAIRED_PCT\t$DUPLICATES\t$DUPLICATE_PCT\t$AVG_QUALITY\t$INSERT_MEAN\t$INSERT_STD\t$ERROR_RATE" >> {output.parsed}
        """


# --------------------------------
# Preprocessing
# --------------------------------
rule read_groups:
    """Add read groups and prepare for variant calling"""
    input:
        bam=rules.samtools_sort.output.sorted_bam
    output:
        rg_bam="results/preprocessing/{sample}_rg.bam"
    threads: DEFAULT_THREADS
    resources:
        mem_mb=DEFAULT_MEM_MB,
        time_min=DEFAULT_TIME_MIN,
        lsf_queue=DEFAULT_LSF_QUEUE,
        lsf_project=DEFAULT_PROJECT
    shell:
        r"""
        picard AddOrReplaceReadGroups \
        I={input.bam} \
        O={output.rg_bam} \
        RGID={wildcards.sample} \
        RGLB=lib1 \
        RGPL=illumina \
        RGPU=unit1 \
        RGSM={wildcards.sample} ;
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
    threads: DEFAULT_THREADS
    resources:
        mem_mb=DEFAULT_MEM_MB,
        time_min=DEFAULT_TIME_MIN,
        lsf_queue=DEFAULT_LSF_QUEUE,
        lsf_project=DEFAULT_PROJECT
    conda:
        "envs/gatk3.yml"
    shell:
        r"""
        gatk3 -T RealignerTargetCreator \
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
    threads: DEFAULT_THREADS
    resources:
        mem_mb=DEFAULT_MEM_MB,
        time_min=DEFAULT_TIME_MIN,
        lsf_queue=DEFAULT_LSF_QUEUE,
        lsf_project=DEFAULT_PROJECT
    conda:
        "envs/gatk3.yml"
    shell:
        r"""
        gatk3 -T IndelRealigner \
        -R {input.ref} \
        -I {input.bam} \
        -targetIntervals {input.intervals} \
        -o {output.realigned_bam} ;
        samtools index {output.realigned_bam}
        """

rule realign_stats:
    """Generate post-realignment statistics"""
    input:
        bam=rules.indel_realigner.output.realigned_bam
    output:
        stats="results/stats/{sample}_realign_stats.txt"
    threads: DEFAULT_THREADS
    resources:
        mem_mb=DEFAULT_MEM_MB,
        time_min=DEFAULT_TIME_MIN,
        lsf_queue=DEFAULT_LSF_QUEUE,
        lsf_project=DEFAULT_PROJECT
    envmodules: config['envmodules']['samtools']
    shell:
        r"""
        samtools flagstat {input.bam} > {output.stats}
        """

rule create_bed_for_varscan_per_sample:
    input:
        bam = rules.indel_realigner.output.realigned_bam
    output:
        bed = temp("results/preprocessing/{sample}_realigned_bam.targets.bed")
    threads: DEFAULT_THREADS
    resources:
        mem_mb=DEFAULT_MEM_MB,
        time_min=DEFAULT_TIME_MIN,
        lsf_queue=DEFAULT_LSF_QUEUE,
        lsf_project=DEFAULT_PROJECT
    shell: "bedtools bamtobed -i {input} | bedtools merge > {output}"

rule create_joint_bed_for_varscan:
    input: expand("results/preprocessing/{sample}_realigned_bam.targets.bed", sample = SAMPLES)
    output: "results/preprocessing/all_reads.bed"
    threads: DEFAULT_THREADS
    resources:
        mem_mb=DEFAULT_MEM_MB,
        time_min=DEFAULT_TIME_MIN,
        lsf_queue=DEFAULT_LSF_QUEUE,
        lsf_project=DEFAULT_PROJECT
    shell: "cat {input} | bedtools sort | bedtools merge > {output}"

# --------------------------------
# Variant calling
# --------------------------------
rule mutect2:
    """Call somatic variants with MuTect2"""
    input:
        bam=rules.samtools_sort.output.sorted_bam,
        ref=REFERENCE,
        targets=TARGETS
    output:
        vcf="results/variants/samples/{sample}_mutect2_tumor.vcf.gz"
    threads: 4
    resources:
        mem_mb=16000,
        time_min=360,
        lsf_queue="long",
        lsf_project=DEFAULT_PROJECT
    shell:
        r"""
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
        ref=REFERENCE,
        targets= rules.create_joint_bed_for_varscan.output
    output:
        vcf=temp("results/variants/samples/{sample}_varscan2.vcf.gz"),
        vcf_normalized="results/variants/samples/{sample}_varscan2_norm.vcf.gz",
        index=temp("results/variants/samples/{sample}_varscan2.vcf.gz.tbi"),
        index_normalized="results/variants/samples/{sample}_varscan2_norm.vcf.gz.tbi"
    threads: 6
    resources:
        mem_mb=8000,
        time_min=180,
        lsf_queue="medium",
        lsf_project=DEFAULT_PROJECT
    envmodules: config['envmodules']['samtools']
    shell:
        r"""
        samtools mpileup -f {input.ref} -l {input.targets} -a \
                         --max-depth 99999999  --count-orphans \
                         --no-BAQ --excl-flags UNMAP,QCFAIL,SECONDARY  {input.bam} | \
        varscan mpileup2cns  --min-var-freq 0.0000001   --p-value 1  --output-vcf 1 --strand-filter 0 \
                             --vcf-sample-list <(echo {wildcards.sample}) | bgzip -c --threads {threads} > {output.vcf};
        tabix {output.vcf};
        bcftools norm -c ws -f {input.ref} -Oz {output.vcf} > {output.vcf_normalized};
        tabix {output.vcf_normalized};
        """

# (Optional) frequency extraction helper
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
    threads: DEFAULT_THREADS
    resources:
        mem_mb=DEFAULT_MEM_MB,
        time_min=DEFAULT_TIME_MIN,
        lsf_queue=DEFAULT_LSF_QUEUE,
        lsf_project=DEFAULT_PROJECT
    script:
        "scripts/bam2freq_helper.py"

rule merge_variants:
    input:
        expand("results/variants/samples/{sample}_varscan2_norm.vcf.gz", sample=SAMPLES)
    output:
        "results/variants/merged_varscan2.vcf.gz",
    threads: 32
    resources:
        mem_mb=DEFAULT_MEM_MB,
        time_min=360,
        lsf_queue="long"
    shell:
        r"""
        bcftools merge -i ADP:avg,WT:sum,HET:sum,HOM:sum,NC:sum -m none --threads {threads} {input} \
        | bcftools filter -i "INFO/HET>0|INFO/HOM>0" -Oz > {output}
        """

# --------------------------------
# Annotation
# --------------------------------
rule annotations:
    """Annotate variants with functional information"""
    input:
        vcf=rules.merge_variants.output
    output:
        annotated="results/annotations/{sample}_annotated.vcf"
    threads: 4
    resources:
        mem_mb=12000,
        time_min=240,
        lsf_queue="medium"
    shell:
        r"""
        # Example using ANNOVAR; swap with VEP or snpEff if preferred
        annovar.pl {input.vcf} humandb/ -buildver hg38 \
        -protocol refGene,cytoBand,exac03,gnomad_exome \
        -operation g,r,f,f -nastring . -vcfinput -out results/annotations/{wildcards.sample}
        mv results/annotations/{wildcards.sample}.hg38_multianno.vcf {output.annotated}
        """

# --------------------------------
# Final report
# --------------------------------
rule final_stats:
    """Generate final pipeline statistics"""
    input:
        fastq_counts=expand("results/stats/{sample}_fastq_counts.txt", sample=SAMPLES),
        alignment_stats=expand("results/stats/{sample}_alignment_stats.txt", sample=SAMPLES),
        realign_stats=expand("results/stats/{sample}_realign_stats.txt", sample=SAMPLES),
        variants=expand("results/variants/samples/{sample}_varscan2.vcf", sample=SAMPLES)
    output:
        final_stats="results/stats/final_stats.txt"
    threads: DEFAULT_THREADS
    resources:
        mem_mb=DEFAULT_MEM_MB,
        time_min=DEFAULT_TIME_MIN,
        lsf_queue=DEFAULT_LSF_QUEUE
    shell:
        r"""
        echo "WES Pipeline Final Statistics" > {output.final_stats}
        echo "=============================" >> {output.final_stats}
        echo "Samples processed: {SAMPLES}" >> {output.final_stats}
        echo "Timestamp: $(date)" >> {output.final_stats}

        for sample in {SAMPLES}; do
            echo "Sample: $sample" >> {output.final_stats}
            cat results/stats/${{sample}}_fastq_counts.txt >> {output.final_stats}
            echo "" >> {output.final_stats}
        done
        """
