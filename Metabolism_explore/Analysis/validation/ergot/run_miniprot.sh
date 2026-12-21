#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 -c 4 --mem 8gb --time 00:20:00 -p short
#SBATCH --job-name=miniprot_ergot
#SBATCH --output=miniprot.%j.log
module load miniprot
D=/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore
cd $D/Analysis/validation/ergot
for s in eAF1560 A1163 47_10; do
  miniprot -t4 --gff $D/dna/$s.genome.fa query_47_10_first20.faa > map_$s.gff 2> map_$s.err
  echo "$s: $(grep -c -P '\tmRNA\t' map_$s.gff) mapped"
done
