#!/usr/bin/env bash
# run_pema.sbatch
#
# Part 1 on the EMBL cluster: from the raw reads to ASVs with their taxonomy.
# One job on one node runs the primer removal (stage 03) and PEMA 3 (stage 04,
# a Nextflow pipeline whose steps run in Apptainer containers).
#
# Before the first run (README, "How to run"): the raw reads are in
# data/raw/fastq/ and pass data/MANIFEST.sha256; results/logs/ exists.
# Submit from the repository root, the clone on /scratch:
#   mkdir -p results/logs
#   sbatch scripts/run_pema.sbatch
#
# The job goes online (containers, the crest4 database, NCBI). To make the
# NCBI step faster, export NCBI_API_KEY in the shell before sbatch; the key is
# passed on to the job and never written to a file in git.
# A job that stopped is submitted again: PEMA continues where it stopped.

#SBATCH -J isd_pema
#SBATCH -A korbel                    # group account; check with `sacctmgr show assoc user=$USER`
#SBATCH -t 3-00:00:00                # DADA2 on 140 samples took 19 hours on 40 cores in 2023
#SBATCH -N 1
#SBATCH -c 32                        # keep equal to `threads` in pema.yaml
#SBATCH --mem=128G
#SBATCH -o results/logs/%x_%j.log    # Slurm's own log

set -euo pipefail

# The environment: conda (R with the yaml package, for reading config.yml),
# Nextflow 25.04 or later, a UTF-8 locale. Apptainer is on the nodes.
module load Miniforge3
module load Nextflow                 # check the name and version with `module avail Nextflow`
source <(conda shell.bash hook)
conda activate trec-soil
export LANG=C.UTF-8 LC_ALL=C.UTF-8

mkdir -p results/tables results/plots results/objects results/logs

echo "03 trim primers"
bash scripts/03_trim_primers.sh > results/logs/03_trim_primers.log 2>&1

echo "04 run PEMA"
bash scripts/04_run_pema.sh > results/logs/04_run_pema.log 2>&1

echo "done: results/objects/04_pema/"
