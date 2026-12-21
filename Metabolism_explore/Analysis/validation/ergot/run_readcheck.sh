#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 -c 8 --mem 32gb --time 02:00:00 -p short
#SBATCH --job-name=ergot_reads
#SBATCH --output=logs/readcheck.%j.log
# Read-level check of the eAF1560 ergot-cluster deletion: map eAF1560 nanopore reads to (a) 47_10 genome, (b) eAF1560 genome. Submit from this directory.
set -euo pipefail
module load minimap2/2.30; module load samtools/1.22.1
D=/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains
R=$D/data/Nanopore/eAF1560_nanopore.fastq.gz
G=$D/Metabolism_explore/dna
O=$D/Metabolism_explore/Analysis/validation/ergot
for t in 47_10 eAF1560; do
  [ -s $O/depth_reads_eAF1560_on_$t.tsv.gz ] && continue
  minimap2 -t 7 -ax map-ont --secondary=no $G/$t.genome.fa $R | samtools sort -@ 4 -T ${SCRATCH:?}/s_$t -o $SCRATCH/$t.bam -
  samtools index $SCRATCH/$t.bam
  samtools depth -a -@ 4 $SCRATCH/$t.bam | gzip -c > $O/depth_reads_eAF1560_on_$t.tsv.gz
  samtools coverage $SCRATCH/$t.bam > $O/coverage_reads_eAF1560_on_$t.tsv
  # reads (primary alignments) overlapping the region of interest
  if [ $t = 47_10 ]; then samtools view -c -F 2308 $SCRATCH/$t.bam CM079222.1:5000-52000 > $O/n_reads_cluster_on_47_10.txt; fi
done
