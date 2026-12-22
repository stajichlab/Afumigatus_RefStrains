#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 -c 8 --mem 16gb --time 01:00:00 -p short
#SBATCH --job-name=gainloss_multi
#SBATCH --output=/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/Analysis/gain_loss_multi/logs/gainloss_multi.%j.log
# diamond blastp of the non-core SOG query proteins (one per SOG; made by scripts/20_gain_loss_polarize.py)
# against 11 Aspergillus outgroup proteomes (BFD funannotate predictions). Table: outgroups.tsv
set -euo pipefail
THREADS=${THREADS:-8}
module load diamond/2.1.24
M=/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore
O=$M/Analysis/gain_loss_multi
B=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD/genome_annotation
W=${SCRATCH:?}
: > $W/outgroups.faa
tail -n +2 $O/outgroups.tsv | while IFS=$'\t' read code sp st dir asm tier; do
  f=$B/$dir/predict_results/$dir.proteins.fa.gz
  [ -s "$f" ] || { echo "missing $f" >&2; exit 1; }
  zcat "$f" | awk -v c="$code" '/^>/{sub(/^>/,">"c"|"); print; next} {print}' >> $W/outgroups.faa
  echo "$code $(zcat $f | grep -c '>') proteins"
done
diamond makedb --in $W/outgroups.faa -d $W/outgroups -p $THREADS --quiet
diamond blastp -q $M/Analysis/selection/outgroup/noncore_query.faa -d $W/outgroups -o $O/noncore_vs_outgroups.tsv \
  --outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore --max-target-seqs 500 --max-hsps 1 --evalue 1e-10 -p $THREADS --quiet
gzip -f $O/noncore_vs_outgroups.tsv
zcat $O/noncore_vs_outgroups.tsv.gz | wc -l
