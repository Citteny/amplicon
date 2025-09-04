# Amplicon Snakemake Pipeline - Shlush Lab

In this section we will go over how to run the snakemake pipeline.

## Step 0: Prerequsites

what do you need?  
- [ ] a base enviormnet   
- [ ] directory with fastq file to run

### Install local conda (one time)
install conda on your local user (i do not recommend using the module version on wexac as it is extremly slow).

``` bash
wget https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3-Linux-x86_64.sh -b -p ~/miniforge3
```


#### Make your shell use your local install

Append to your ~/.bashrc:

``` bash
export PATH="$HOME/miniforge3/bin:$PATH"
```

Then reload:

``` bash 
source ~/.bashrc
```

Check:
``` bash
which conda
# should be /home/projcets/shlush/yourusername/miniforge3/bin/conda
```


#### Install base enviorment
Install the wes env:
``` bash
conda env create -f /home/projects/shlush/shared/snake_pipelines/amplicon/environment.yml
```
activate the env
``` bash
conda activate wes-pipeline
```

## Step 1: Create table with fastq paths

You need to create a table with the following columns (example data provided): 

| sample    | lane   | read   | set    | filename           | path                            |
| :---      | :---   |  :---: | :---   | :---               |    :----                        |
| Sample1   | L000   | R1     |        | Sample1.fastq.gz   | /path/to/file/Sample1.fastq.gz  | 
| Sample1   | L000   | R2     |        | Sample1.fastq.gz   | /path/to/file/Sample1.fastq.gz  | 
| Sample2   | L000   | R1     |        | Sample2.fastq.gz   | /path/to/file/Sample2.fastq.gz  | 
| Sample2   | L000   | R2     |        | Sample2.fastq.gz   | /path/to/file/Sample2.fastq.gz  | 



You can use the utility script in this directory to create this file using the command:

``` bash 
python /home/projects/shlush/shared/snake_pipelines/amplicon/create_fastq_tsv.py INPUT_DIRECTORY -o OUTPUT_FILE
```
To see which files it's going to process without creating the out file, add `--dry-run`

## Step 2: Update Config

copy the file `analysis_config.yaml` to you directory.
open the file and change the parameters of the following:

```yaml
output_dir: 
input_fastq: # path to setp 1 file
targets_bed: # bed file of targets for amplicons
run_name: # in the format of MachineRXX_your_commnet - i.e NovaseqR12_Adi / MiniseqR50_Alex_test
```
Example for amplicon on SRSF2 on human genome :
```yaml 
output_dir: "/home/projects/shlush/shared/runs_analysis/MiniseqR166/snake_analysis"
input_fastq: "samples.tsv"
reference_genome: "/home/projects/shlush/shared/Homo_sapiens.GRCh38.dna_sm.primary_assembly.genomeFile/hg38.fa"
targets_bed: "SRSF2.bed"
run_name: "Chen_MiniseqR166"
annovar:
  db_path: "/home/projects/shlush/noac/humandb/"
  buildver: "hg38"
  db_list: "refGene,clinvar_20250721,gnomad40_exome,gnomad40_genome,dbnsfp42a"
  db_operation: "g,f,f,f,f"
envmodules:
  fastqc: "FastQC/0.12.1-Java-11"
  bwa: "BWA/0.7.17-GCC-10.2.0"
  samtools: "SAMtools/1.18-GCC-12.3.0"
  gatk4: "GATK/4.3.0.0-GCCcore-11.3.0-Java-11"
  bedtools: "BEDTools/2.30.0-GCC-11.2.0"
  bcftools: "BCFtools/1.14-GCC-11.2.0"
  annovar: "annovar/2024Feb19"
```
Example for mouse genome:

```yaml
output_dir: "/home/projects/shlush/shared/snake_pipelines/amplicon/"
input_fastq: "samples.tsv"
reference_genome: "/home/projects/shlush/shared/Mus_musculus.GRCm38/Mus_musculus.GRCm38.all.fa"
targets_bed: "alex_mouse_targets.bed"
run_name: "Alex_mouse"
annovar:
  db_path: "/home/projects/shlush/noac/mousedb/"
  buildver: "mm10"
  db_list: "refGene,knownGene,kgXref"
  db_operation: "g,g,f"
envmodules:
  fastqc: "FastQC/0.12.1-Java-11"
  bwa: "BWA/0.7.17-GCC-10.2.0"
  samtools: "SAMtools/1.18-GCC-12.3.0"
  gatk4: "GATK/4.3.0.0-GCCcore-11.3.0-Java-11"
  bedtools: "BEDTools/2.30.0-GCC-11.2.0"
  bcftools: "BCFtools/1.14-GCC-11.2.0"
  annovar: "annovar/2024Feb19"
```

## Step 3: Running snakemake

`cd` to the directory of the output.

copy the `samples.tsv` and `analysis_config.yaml` to here.

wexac removed screen so we will use `tmux` to run in a termnial that will be alive all the time.

Open a new tmux (similar to screen) by running `tmux`

activate the envoirmnet from step 0

``` bash
conda activate wes-pipeline
```

cd to the directory where you have analysis_config.yaml (preferablly the outputdir).

run snakemake:

``` bash
snakemake --executor lsf --jobs 200  --use-conda --use-envmodules --conda-prefix $HOME/.conda/ -s /home/projects/shlush/shared/snake_pipelines/amplicon/wes_pipeline_rules.smk  --rerun-incomplete  --configfile analysis_config.yaml --latency-wait 60
```

You can detach from the "screen" using ctrl + B and then D.

to attach back run   

```tmux attach -t 0 ``` 

or the number you had i you have multiple tmux screens.

Try it!