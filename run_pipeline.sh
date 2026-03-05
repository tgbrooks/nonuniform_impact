#!/usr/bin/env sh
set -e
source .venv/bin/activate
module load samtools/1.20
module load /project/itmatlab/sharedmodules/salmon-v1.9.0
module load /project/itmatlab/sharedmodules/STAR-v2.7.10b

bsub -e logs/snakemake.err \
    -o logs/snakemake.out \
    uv run snakemake --executor lsf \
    --default-resources mem_mb=4000 lsf_queue=normal \
    -j 100 -c 100 \
    --use-singularity --singularity-args "-B /project/itmatlab/index/ -B /project/itmatlab/for_tom/sra_transcripts/" \
    "$@"
