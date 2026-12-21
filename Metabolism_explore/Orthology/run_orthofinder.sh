#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 -c 32 --mem 96gb --time 02:00:00 -p short
#SBATCH --job-name=orthofinder_afum
#SBATCH --output=logs/orthofinder.%j.log
# OrthoFinder on proteins (one transcript per gene): 16 A. fumigatus strains + Af293 reference.
# -og: stop after orthogroups (BLAST + MCL); orthoSynAssign needs only Orthogroups.tsv.
# Submit from Metabolism_explore/Orthology:  sbatch run_orthofinder.sh
set -euo pipefail
module load orthofinder/2.5.5
cd /bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/Orthology
# OrthoFinder needs a new results dir (-o); do not overwrite an old run.
OUT=results_of_$(date +%Y%m%d)
orthofinder -f input -o $OUT -t ${SLURM_CPUS_ON_NODE:-32} -a 8 -S diamond -og
