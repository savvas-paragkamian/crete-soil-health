#!/usr/bin/env bash
# run_mock.sbatch
#
# The mock community check on the EMBL cluster, before the three jobs of the
# pipeline: six public runs of communities of known composition go through
# the primer removal (stage 11a) and PEMA 3 with the parameters of the study
# (stage 11b), and are scored against what is known of them (stage 11c).
# It reads nothing from the other stages and can be run at any time. Read
# results/tables/11c_mock_runs.tsv (column verdict) before submitting
# scripts/run_pema.sbatch.
#
# Before the first run (README, "How to run"): the mock reads and the Zymo
# genomes are downloaded (script 01g), the R packages restored
# (renv::restore()), and results/logs/ exists.
# Submit from the repository root, the clone on /scratch:
#   mkdir -p results/logs
#   sbatch scripts/run_mock.sbatch
#
# The job goes online, as the PEMA job does (containers, the crest4 database,
# NCBI). A job that stopped is submitted again: each PEMA run continues where
# it stopped.

#SBATCH -J isd_mock
#SBATCH -A korbel                    # group account; check with `sacctmgr show assoc user=$USER`
#SBATCH -t 0-08:00:00                # 400,000 read pairs in all; the four PEMA runs took 15 minutes on a workstation with 4 cores
#SBATCH -N 1
#SBATCH -c 8                         # stage 11b gives this number to PEMA as `threads`
#SBATCH --mem=32G
#SBATCH -o results/logs/%x_%j.log    # Slurm's own log

set -euo pipefail

# The environment, as in run_pema.sbatch: conda (R), Nextflow 25.04 or later,
# a UTF-8 locale, and one BLAS thread per R process. Apptainer is on the nodes.
module load Miniforge3
module load Nextflow                 # check the name and version with `module avail Nextflow`
source <(conda shell.bash hook)
conda activate trec-soil
export LANG=C.UTF-8 LC_ALL=C.UTF-8
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

mkdir -p results/tables results/plots results/objects results/logs

echo "11a trim mock primers"
bash scripts/11a_trim_mock_primers.sh > results/logs/11a_trim_mock_primers.log 2>&1

echo "11b run PEMA on the mock sets"
bash scripts/11b_run_pema_mock.sh > results/logs/11b_run_pema_mock.log 2>&1

echo "11c score the mock runs"
Rscript scripts/11c_score_mock.R > results/logs/11c_score_mock.log 2>&1

echo "done: results/tables/11c_mock_runs.tsv"
