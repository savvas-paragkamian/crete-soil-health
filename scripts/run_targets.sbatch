#!/usr/bin/env bash
# run_targets.sbatch
#
# Part 3 on the EMBL cluster: the targets pipeline (_targets.R), which makes
# all statistics, ecology and figures from the tables of the scripts. It
# restores the R packages of renv.lock, runs targets::tar_make(), which redoes
# only what is outdated, and prints what was built. It never goes online.
#
# Before the first run (README, "How to run"): the cuts of the spatial layers
# (results/objects/02*, results/tables/02*) are copied from the workstation.
# Submit from the repository root, after the scripts job:
#   sbatch --dependency=afterok:<scripts job id> scripts/run_targets.sbatch

#SBATCH -J isd_targets
#SBATCH -A korbel                    # group account; check with `sacctmgr show assoc user=$USER`
#SBATCH -t 2-00:00:00                # the differential abundance models are the long part
#SBATCH -N 1
#SBATCH -c 8                         # keep equal to differential_abundance: cores in config.yml
#SBATCH --mem=48G
#SBATCH -o results/logs/%x_%j.log    # Slurm's own log

set -euo pipefail

# The environment, as in the TREC job files. One BLAS thread during
# renv::restore(): with more, a node with many cores runs out of threads.
module load Miniforge3
source <(conda shell.bash hook)
conda activate trec-soil
export LANG=C.UTF-8 LC_ALL=C.UTF-8
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
Rscript -e 'renv::restore(prompt = FALSE)'

mkdir -p results/tables results/plots results/objects results/logs manuscript

# The pipeline, and what was built
Rscript -e 'targets::tar_make()' > results/logs/targets.log 2>&1
Rscript -e 'print(targets::tar_progress_summary())'

echo "done: results/tables/, results/plots/, manuscript/"
