#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 -c 16 --mem 32gb --time 02:00:00 -p short
#SBATCH --job-name=osa_afum
#SBATCH --output=logs/osa.%j.log
# Refine OrthoFinder orthogroups into syntenic orthogroups (SOGs). Submit from Orthology/: sbatch run_orthosynassign.sh
set -euo pipefail
D=/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/Orthology
cd $D
OG=$(ls -d results_of_*/Results_*/Orthogroups/Orthogroups.tsv | tail -1)
echo "orthogroups: $OG"
$D/venv_osa/bin/orthosynassign --og_file $OG --bed $D/bed/*.bed -w 8 -r 0.5 -t ${SLURM_CPUS_ON_NODE:-16} -o $D/Refined_SOGs.tsv
