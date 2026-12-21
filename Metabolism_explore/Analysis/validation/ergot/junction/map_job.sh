#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 -c 8 --mem 32gb --time 02:00:00 -p short
#SBATCH --job-name=ergot_jn
#SBATCH --output=/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/Analysis/validation/ergot/junction/logs/map_%x_%j.log
# usage: sbatch --export=ALL,T=47_10,REGION=CM079222.1:1-100000 map_job.sh   (or T=eAF1560,REGION=scaffold_2:4655000-4685192)
set -euo pipefail
module load minimap2/2.30; module load samtools/1.22.1
D=/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains
R=$D/data/Nanopore/eAF1560_nanopore.fastq.gz
G=$D/Metabolism_explore/dna/$T.genome.fa
O=$D/Metabolism_explore/Analysis/validation/ergot/junction
# -F 256: drop secondary only; keep primary + supplementary
minimap2 -t 7 -ax map-ont --secondary=no $G $R | samtools view -u -F 256 | samtools sort -@ 4 -T ${SCRATCH:?}/s_$T -o $SCRATCH/$T.bam -
samtools index $SCRATCH/$T.bam
samtools view -b $SCRATCH/$T.bam $REGION > $O/region_$T.bam
samtools index $O/region_$T.bam
samtools view $O/region_$T.bam | cut -f1 | sort -u > $O/names_region_$T.txt
# all alignments (genome wide) of the reads that touch the region
samtools view -b -N $O/names_region_$T.txt $SCRATCH/$T.bam > $O/readsets_$T.bam
samtools flagstat $SCRATCH/$T.bam > $O/flagstat_$T.txt
