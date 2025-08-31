"""
Whole Exome Sequencing (WES) Snakemake Pipeline
LSF-executor version (snakemake-executor-plugin-lsf)
"""

import os
import pandas as pd
import snakemake.workflow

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
        #QC
        "results/qc/multiqc_report_R1.html",
        "results/qc/multiqc_report_R2.html",
        # Final statistics
        "results/stats/final_stats.tsv",
        # Parsed alignment summaries
        expand("results/stats/{sample}_alignment_summary.tsv", sample=SAMPLES),
        # Annotations
        "results/annotations/" + config['run_name'] + '_varscan2.' + config['annovar']['buildver'] + "_variants.tsv",
        "results/annotations/" + config['run_name'] + '_mutect2_tumor.' + config['annovar']['buildver'] + "_variants.tsv",
        # Variant calls
        "results/variants/merged_mutect2_tumor.vcf.gz",
        "results/variants/merged_varscan2.vcf.gz",

# --------------------------------
# QC: FASTQ 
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


rule fastqc:
    input:
        lambda wildcards: config['samples'][wildcards.sample][wildcards.read]
    output:
        multiext("results/qc/{read}/{sample}_{read}_001_fastqc",".html",".zip") 
    log:
        "logs/fastqc/{sample}_{read}.log"
    resources:
        mem_mb=DEFAULT_MEM_MB,
        time_min=DEFAULT_TIME_MIN,
        lsf_queue=DEFAULT_LSF_QUEUE,
        lsf_project=DEFAULT_PROJECT
    shell:
        "fastqc {input} --outdir results/qc/{wildcards.read}/ &> {log}"

rule multiqc:
    input:
        lambda wildcards: expand("results/qc/{read}/{sample}_{read}_001_fastqc.zip" ,sample=SAMPLES,read=[wildcards.read])
    output:
        "results/qc/multiqc_report_{read}.html"
    log:
        "logs/multiqc/{read}.log"
    conda:
        "envs/multiqc.yaml"
    resources:
        mem_mb=DEFAULT_MEM_MB,
        time_min=DEFAULT_TIME_MIN,
        lsf_queue=DEFAULT_LSF_QUEUE,
        lsf_project=DEFAULT_PROJECT
    shell:
        "multiqc results/qc/{wildcards.read}/ --interactive -n {output}"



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
    log:
        "logs/bwa/{sample}.log"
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
        per_base_depth="results/stats/{sample}_per_base_depth.txt",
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
    params:
        parse_alignment_script=os.path.join(workflow.basedir, "scripts/parse_alignment_stats.py")
    shell:
        r"""python {params.parse_alignment_script} \
            --sample {wildcards.sample} \
            --flagstat {input.flagstat} \
            --stats {input.stats} \
            --output {output.parsed}
        """

# --------------------------------
# Final report
# --------------------------------
rule final_stats:
    """Generate final pipeline statistics"""
    input:
        fastq_counts=expand("results/stats/{sample}_fastq_counts.txt", sample=SAMPLES),
        alignment_stats=expand("results/stats/{sample}_alignment_summary.tsv", sample=SAMPLES),
    output:
        final="results/stats/final_stats.tsv"
    threads: DEFAULT_THREADS
    resources:
        mem_mb=10000,
        time_min=DEFAULT_TIME_MIN,
        lsf_queue="medium",
        lsf_project=DEFAULT_PROJECT
    params:
        merge_stats_script=os.path.join(workflow.basedir, "scripts/merge_stats.py")
    shell:
        r"""
        python {params.merge_stats_script} \
            --alignment-stats {input.alignment_stats} \
            --fastq-counts {input.fastq_counts} \
            --output {output.final}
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
    log:
        "logs/GATK3/read_groups/{sample}.log"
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
    log:
        "logs/GATK3/target_creator/{sample}.log"
    threads: DEFAULT_THREADS
    resources:
        mem_mb=DEFAULT_MEM_MB,
        time_min=DEFAULT_TIME_MIN,
        lsf_queue=DEFAULT_LSF_QUEUE,
        lsf_project=DEFAULT_PROJECT
    conda:
        "envs/gatk3.yaml"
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
    log:
        "logs/GATK3/indel_realigner/{sample}.log"
    threads: DEFAULT_THREADS
    resources:
        mem_mb=DEFAULT_MEM_MB,
        time_min=DEFAULT_TIME_MIN,
        lsf_queue=DEFAULT_LSF_QUEUE,
        lsf_project=DEFAULT_PROJECT
    conda:
        "envs/gatk3.yaml"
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
        vcf=temp("results/variants/samples/{sample}_mutect2_tumor.vcf.gz")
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

        """

rule normalize_vcf:
    input:
        vcf="results/variants/samples/{sample}_{vc}.vcf.gz",
        ref=REFERENCE,
    output:
        vcf_normalized="results/variants/samples/{sample}_{vc}_norm.vcf.gz",
        index=temp("results/variants/samples/{sample}_{vc}.vcf.gz.tbi"),
        index_normalized="results/variants/samples/{sample}_{vc}_norm.vcf.gz.tbi"
    resources:
        mem_mb=DEFAULT_MEM_MB,
        time_min=DEFAULT_TIME_MIN,
        lsf_queue=DEFAULT_LSF_QUEUE,
        lsf_project=DEFAULT_PROJECT
    shell:
        r"""
        tabix {input.vcf};
        bcftools norm -c ws -f {input.ref} -Oz {input.vcf} > {output.vcf_normalized};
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
        lambda wildcards: expand("results/variants/samples/{sample}_{vc}_norm.vcf.gz", sample=SAMPLES, vc=[wildcards.vc])
    output:
        "results/variants/merged_{vc}.vcf.gz",
    threads: 32
    resources:
        mem_mb=DEFAULT_MEM_MB,
        time_min=360,
        lsf_queue="long",
        lsf_project=DEFAULT_PROJECT
    shell:
        r"""
        if [ "{wildcards.vc}" = "varscan2" ]; then
            bcftools merge -i ADP:avg,WT:sum,HET:sum,HOM:sum,NC:sum -m none --threads {threads} {input} \
            | bcftools filter -i "INFO/HET>0|INFO/HOM>0" -Oz > {output}
        else
            bcftools merge  --threads {threads} {input} \
            | bcftools filter -i 'FORMAT/AF>0.000000001 & FORMAT/DP>0' -Oz > {output}
        fi
        """

# --------------------------------
# Annotation
# --------------------------------
rule annotations:
    """Annotate variants with functional information"""
    input:
        vcf= "results/variants/merged_{vc}.vcf.gz",
    output:
        annotated_vcf="results/annotations/" + config['run_name'] + '_{vc}.' + config['annovar']['buildver'] + "_multianno.vcf",
        annotated_txt=temp("results/annotations/" + config['run_name'] + '_{vc}.' + config['annovar']['buildver'] + "_multianno.txt"),
        avinput=temp("results/annotations/" + config['run_name'] + '_{vc}.avinput'),
    threads: 4
    envmodules: config['envmodules']['annovar']
    params:
        output_dir="results/annotations/",
        output_prefix="results/annotations/" + config['run_name'] +"_{vc}",
        db_path=config['annovar']['db_path'],
        buildver=config['annovar']['buildver'],
        db_list=config['annovar']['db_list'],
        db_op=config['annovar']['db_operation'],
    resources:
        mem_mb=12000,
        time_min=240,
        lsf_queue="medium",
        lsf_project=DEFAULT_PROJECT
    shell:
        r"""
        mkdir -p {params.output_dir};
        table_annovar.pl --thread {threads} \
           {input.vcf} {params.db_path} -buildver {params.buildver} \
           -out {params.output_prefix} -remove \
           -protocol  {params.db_list} -operation {params.db_op} -nastring . -vcfinput
        """


rule vcf_to_table:
    """Convert the annotated varscan vcf file from annovar to tsv"""
    input: "results/annotations/" + config['run_name'] + '_{vc}.' + config['annovar']['buildver'] + "_multianno.vcf"
    output: "results/annotations/" + config['run_name'] + '_{vc}.' + config['annovar']['buildver'] + "_variants.tsv",
    resources:
        mem_mb=12000,
        time_min=240,
        lsf_queue="medium",
        lsf_project=DEFAULT_PROJECT
    params:
        vcf2tsv_script=os.path.join(workflow.basedir, "scripts/vcf2tsv.py")
    shell:
        """
        python {params.vcf2tsv_script} -i {input} -o {output}
        """