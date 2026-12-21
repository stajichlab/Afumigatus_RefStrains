#!/usr/bin/bash -l
#SBATCH -N 1 -n 1 -c 8 --mem 16gb --time 01:00:00 -p short
#SBATCH --job-name=build_osa
#SBATCH --output=logs/build_osa.%j.log
set -euo pipefail
module load rust
D=/bigdata/stajichlab/shared/projects/Afumigatus_RefStrains/Metabolism_explore/Orthology
export CARGO_TARGET_DIR=$D/osa_target CARGO_NET_OFFLINE=true
cd /bigdata/stajichlab/jstajich/projects/orthoSynAssign
$D/venv_osa/bin/maturin build --release -o $D/wheels
$D/venv_osa/bin/pip install --no-index --find-links $D/wheels orthosynassign
$D/venv_osa/bin/orthosynassign --version
