#!/bin/bash
mkdir -p logs results

snakemake --use-conda  --use-envmodules --jobs 100 \
  --config-file analysis_config.yaml \ 
  --cluster-config cluster.yaml \
  --cluster 'bsub -J {rule} -q {cluster.queue} -n {cluster.cores} -M {cluster.memory} -W {cluster.time} -o {cluster.output} -e {cluster.error}'


# snakemake --cluster "bsub -q {cluster.queue} -W {cluster.time} -R 'rusage[mem={cluster.memory}] span[hosts=1]' -n {cluster.cores}" --jobs 50

# snakemake \
#   --use-conda \
#   --conda-prefix /shared/conda/snakemake \
#   --cluster "bsub -q {cluster.queue} -W {cluster.time} -M {cluster.memory}" \
#   --cluster-config cluster.yaml \
#   --jobs 50 \
#   --latency-wait 60