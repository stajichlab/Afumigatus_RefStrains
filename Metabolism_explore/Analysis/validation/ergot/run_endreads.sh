#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 -c 8 --mem 32gb --time 01:30:00 -p highclock
#SBATCH --job-name=ergot_end
#SBATCH --output=logs/endreads.%j.log
set -euo pipefail
module load minimap2/2.30; module load samtools/1.22.1
D=/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains
G=$D/Metabolism_explore/dna/eAF1560.genome.fa; O=$D/Metabolism_explore/Analysis/validation/ergot
minimap2 -t 7 -ax map-ont --secondary=no $G $D/data/Nanopore/eAF1560_nanopore.fastq.gz | samtools sort -@ 4 -T $SCRATCH/s -o $SCRATCH/e.bam -
samtools index $SCRATCH/e.bam
L=$(awk '$1=="scaffold_2"{print $2}' ${G}.fai 2>/dev/null || samtools faidx $G && awk '$1=="scaffold_2"{print $2}' ${G}.fai)
echo scaffold_2 length $L
samtools view -h $SCRATCH/e.bam scaffold_2:$((L-5000))-$L | samtools view -F 2308 - > $O/end_reads.sam
wc -l $O/end_reads.sam
