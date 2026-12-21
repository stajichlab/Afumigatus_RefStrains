#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 -c 8 --mem 32gb --time 03:00:00 -p highclock
#SBATCH --job-name=bigscape
#SBATCH --output=logs/bigscape.%j.log
# BiG-SCAPE 2.0 on antiSMASH region GenBank files of the 16 strains. Submit from Analysis/bgc after the as_regions array finishes.
set -euo pipefail
module load bigscape/2.0
D=/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/Analysis/bgc
rm -rf $D/bigscape_input; mkdir -p $D/bigscape_input
for d in $D/antismash_regions/*/; do s=$(basename $d); [ -e $d/DONE ] || continue; for g in $d*.gbk; do cp $g $D/bigscape_input/${s}__$(basename $g); done; done
ls $D/bigscape_input | wc -l
bigscape cluster -p $(ls $PFAM_DB/Pfam-A.hmm | head -1) -i $D/bigscape_input -o $D/bigscape -c 8 --input-mode flat --label afum16 --gcf-cutoffs 0.3,0.5 --include-singletons --classify category --no-trees
