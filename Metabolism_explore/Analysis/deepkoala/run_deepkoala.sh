#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 -c 4 --mem 24gb --time 01:00:00 -p short_gpu --gres=gpu:1 --constraint=gpu_latest
#SBATCH --job-name=deepkoala_afum
#SBATCH --output=/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/Analysis/deepkoala/logs/deepkoala.%j.log
# DeepKOALA v0.4-beta (model 202612) on the 16 A. fumigatus proteomes (all isoforms).
# Uses bin/deepkoala_batch.py from Fungi_BFD (copied here), same call as RUN_DEEPKOALA.
set -euo pipefail
module load apptainer
ROOT=/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore
OUT=$ROOT/Analysis/deepkoala
SIF=/bigdata/stajichlab/shared/singularity_cache/deepkoala-0.4-beta.sif
DB=/srv/projects/db/deepkoala
TMPD=${SCRATCH:?}
rm -f "$TMPD/genomes.tsv"
for f in "$ROOT"/pep/*.proteins.fa; do
  s=$(basename "$f" .proteins.fa)
  printf '%s\t%s\t%s\n' "$s" "$f" "$OUT/raw/$s.deepkoala_202612.tsv.gz" >> "$TMPD/genomes.tsv"
done
export APPTAINER_BIND="$ROOT,$OUT,$TMPD,$DB:/opt/deepkoala/resources:ro,$(readlink -f "$ROOT/pep" | cut -d/ -f1-2)"
apptainer exec --nv "$SIF" python "$OUT/deepkoala_batch.py" --manifest "$TMPD/genomes.tsv" \
  --release 202612 --device cuda --tmp "$TMPD" --stats "$OUT/deepkoala_stats.tsv"
cat "$OUT/deepkoala_stats.tsv"
