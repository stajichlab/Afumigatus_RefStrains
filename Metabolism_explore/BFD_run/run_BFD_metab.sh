#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 -c 2 --mem 16gb --time 3-00:00:00 -p batch
#SBATCH --job-name=nxf_bfd_afum
#SBATCH --output=logs/bfd_afum.%j.log
# BFD functional run for the 16 Afum ref strains. Submit from this directory (BFD_run):
#   sbatch run_BFD_metab.sh -preview     # plan only (do this first)
#   sbatch run_BFD_metab.sh
set -euo pipefail
module load nextflow
export NXF_SINGULARITY_CACHEDIR=${NXF_SINGULARITY_CACHEDIR:-/bigdata/stajichlab/shared/singularity_cache}
export SINGULARITY_CACHEDIR=${SINGULARITY_CACHEDIR:-/bigdata/stajichlab/shared/singularity_cache}
export APPTAINER_CACHEDIR=${APPTAINER_CACHEDIR:-/bigdata/stajichlab/shared/singularity_cache}
mkdir -p logs/nextflow
WT=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD
NXF_OPTS="-Xms512m -Xmx12g" nextflow run $WT/nextflow/main.nf -c $WT/nextflow/nextflow.config -c $PWD/signalp_fix.config -c $PWD/queue_highclock.config -profile BFD -params-file $PWD/params_metab.yaml -resume "$@"
