#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 -c 16 --mem 32gb --time 02:00:00 -p highclock
#SBATCH --job-name=mkscreen
#SBATCH --output=logs/mk.%j.log
set -euo pipefail
module load mafft; module load diamond/2.1.24
D=/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore
cd $D/Analysis/selection
/usr/bin/python3.12 $D/scripts/19_mk_outgroup.py
