#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 -c 16 --mem 32gb --time 02:00:00 -p short
#SBATCH --job-name=absence_miniprot
#SBATCH --output=logs/absence.%j.log
# Map one protein per non-universal group to every strain genome (miniprot --gff). Submit from Analysis/absence.
set -euo pipefail
module load miniprot
D=/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore
cd $D/Analysis/absence
for g in $D/dna/*.genome.fa; do
  s=$(basename $g .genome.fa)
  [ -s map/$s.gff ] && continue
  miniprot -t16 --gff $g queries.faa > map/$s.gff.tmp 2> map/$s.err && mv map/$s.gff.tmp map/$s.gff
  echo "$s $(grep -c -P '\tmRNA\t' map/$s.gff) alignments"
done
