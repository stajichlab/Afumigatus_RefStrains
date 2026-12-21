#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 -c 4 --mem 16gb --time 06:00:00 -p highclock
#SBATCH --array=1-16
#SBATCH --job-name=targetp_afum
#SBATCH --output=logs/targetp.%A_%a.log
# TargetP 2.0 (non-plant) on each strain proteome (one transcript per gene). Submit from Analysis/targetp.
set -euo pipefail
module load targetp/2.0
D=/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore
S=$(ls $D/Orthology/input/*.fa | grep -v Af293 | sed -n ${SLURM_ARRAY_TASK_ID}p); N=$(basename $S .fa)
OUT=$D/Analysis/targetp
[ -s $OUT/$N.targetp2.summary.gz ] && exit 0
W=${SCRATCH:?}/tp_$N; mkdir -p $W/tmp; cd $W
targetp -fasta $S -org non-pl -format short -prefix $N -batch 100 -tmp $W/tmp 2>&1 | tail -3
ls $W
gzip -c ${N}_summary.targetp2 > $OUT/$N.targetp2.summary.gz
echo done $N $(zcat $OUT/$N.targetp2.summary.gz | wc -l)
