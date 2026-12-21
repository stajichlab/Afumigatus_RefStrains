#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 -c 2 --mem 16gb --time 1-00:00:00 -p stajichlab
#SBATCH --job-name=nxf_bfd_antismash
#SBATCH --output=logs/bfd_antismash.%j.log
# BFD functional run for the 16 Afum ref strains (antiSMASH only, pruned GFF3). Submit from this directory (BFD_run_antismash):
#   sbatch run_antismash.sh -preview     # plan only (do this first)
#   sbatch run_antismash.sh
set -euo pipefail
module load nextflow
export NXF_SINGULARITY_CACHEDIR=${NXF_SINGULARITY_CACHEDIR:-/bigdata/stajichlab/shared/singularity_cache}
export SINGULARITY_CACHEDIR=${SINGULARITY_CACHEDIR:-/bigdata/stajichlab/shared/singularity_cache}
export APPTAINER_CACHEDIR=${APPTAINER_CACHEDIR:-/bigdata/stajichlab/shared/singularity_cache}
mkdir -p logs/nextflow
WT=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD
NXF_OPTS="-Xms512m -Xmx12g" nextflow run $WT/nextflow/main.nf -c $WT/nextflow/nextflow.config -c $PWD/queue_highclock.config -profile BFD -params-file $PWD/params_antismash.yaml -resume "$@"
