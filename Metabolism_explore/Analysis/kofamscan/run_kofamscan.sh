#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 -c 8 --mem 16gb --time 04:00:00 -p highclock
#SBATCH --array=1-16
#SBATCH --job-name=kofam_afum
#SBATCH --output=logs/kofam.%A_%a.log
# KofamScan 1.3.0 on each strain proteome (one transcript per gene, Orthology/input). Submit from Analysis/kofamscan.
set -euo pipefail
module load kofamscan/1.3.0
D=/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore
S=$(ls $D/Orthology/input/*.fa | grep -v Af293 | sed -n ${SLURM_ARRAY_TASK_ID}p); N=$(basename $S .fa)
OUT=$D/Analysis/kofamscan; [ -s $OUT/$N.kofamscan.detail.tsv.gz ] && exit 0
W=${SCRATCH:?}/kofam_$N; rm -rf $W; mkdir -p $W
exec_annotation -p $KOFAM_DB/profiles -k $KOFAM_DB/ko_list --cpu 8 --tmp-dir $W/tmp -f detail-tsv -o $W/$N.detail.tsv $S
gzip -c $W/$N.detail.tsv > $OUT/$N.kofamscan.detail.tsv.gz
echo done $N $(grep -c '^\*' $W/$N.detail.tsv) significant hits
