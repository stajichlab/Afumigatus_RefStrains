#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 -c 32 --mem 48gb --time 04:00:00 -p highclock
#SBATCH --job-name=selscreen
#SBATCH --output=logs/selection.%j.log
# Usage: sbatch run_selection.sh [limit]     (run from Analysis/selection)
set -euo pipefail
module load mafft
D=/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore
cd $D/Analysis/selection
/usr/bin/python3.12 $D/scripts/08_selection_screen.py $D/Orthology/Refined_SOGs.tsv ${1:-}
