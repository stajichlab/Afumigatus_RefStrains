#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 -c 4 --mem 8gb --time 01:00:00 -p short --array=1-6
#SBATCH --job-name=k06910_reads
#SBATCH --output=/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/Analysis/deepkoala/ko_flag_check/logs/k06910_reads.%A_%a.log
# Read support for the K06910 frameshift in the lineage 3 genomes.
# Tasks 1-5: Nanopore reads of W72310 eAF1023 eAF1090 eAF1436 eAF1560 on the K06910 gene +/- 1.5 kb of their own genome.
# Task 6: W72310 Illumina pairs (bwa mem). Region coordinates: K06910_miniprot_by_strain.tsv (1-based).
set -euo pipefail
module load minimap2/2.30 samtools/1.19.2 bwa/0.7.19
R=/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains
M=$R/Metabolism_explore
D=$M/Analysis/deepkoala/ko_flag_check
W=${SCRATCH:?}
STR=(W72310 eAF1023 eAF1090 eAF1436 eAF1560 W72310)
i=$((SLURM_ARRAY_TASK_ID-1)); s=${STR[$i]}
if [ "$SLURM_ARRAY_TASK_ID" = 6 ]; then tech=illumina; else tech=nanopore; fi
read c st en < <(awk -F'\t' -v s="$s" '$1==s{print $3,$4,$5}' $D/K06910_miniprot_by_strain.tsv)
a=$((st-1500)); [ $a -lt 1 ] && a=1; b=$((en+1500))
samtools faidx $M/dna/$s.genome.fa "$c:$a-$b" > $W/ref.fa
echo "$s $tech $c:$a-$b"
if [ $tech = nanopore ]; then
  minimap2 -t 4 -ax map-ont --secondary=no $W/ref.fa $R/data/Nanopore/${s}_nanopore.fastq.gz 2>/dev/null
else
  bwa index $W/ref.fa 2>/dev/null
  bwa mem -t 4 $W/ref.fa $R/data/Illumina/${s}_R1.fastq.gz $R/data/Illumina/${s}_R2.fastq.gz 2>/dev/null
fi | samtools view -b -F 0x904 - | samtools sort -@2 -o $D/reads/${s}.${tech}.region.bam -
samtools index $D/reads/${s}.${tech}.region.bam
cp $W/ref.fa $D/reads/${s}.region.fa
samtools flagstat $D/reads/${s}.${tech}.region.bam
