#!/usr/bin/env bash
# run_scripts.sbatch
#
# Part 2 on the EMBL cluster: the stand-alone scripts that follow PEMA, in
# order, one log each: the taxon tables (05), FAPROTAX 2 (06), metaTraits (07),
# the co-occurrence network with FlashWeave in Julia (08a, 08b), the phylogeny
# of the ASVs (09) and the 16S copy numbers of the taxa from rrnDB (10).
#
# Before the first run (README, "How to run"): FAPROTAX, metaTraits and rrnDB
# are downloaded (scripts 01d, 01e, 01f), the R packages restored (renv::restore()) and
# the Julia packages installed (Pkg.instantiate()).
# Submit from the repository root, after the PEMA job:
#   sbatch --dependency=afterok:<pema job id> scripts/run_scripts.sbatch

#SBATCH -J isd_scripts
#SBATCH -A korbel                    # group account; check with `sacctmgr show assoc user=$USER`
#SBATCH -t 1-00:00:00
#SBATCH -N 1
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -o results/logs/%x_%j.log    # Slurm's own log

set -euo pipefail

# The environment, as in the TREC job files: conda, Julia for the network,
# a UTF-8 locale, and one BLAS thread per R process.
module load Miniforge3
module load Julia/1.8.0-linux-x86_64
source <(conda shell.bash hook)
conda activate trec-soil
export LANG=C.UTF-8 LC_ALL=C.UTF-8
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export JULIA_PROJECT="${PWD}/julia"
export JULIA_DEPOT_PATH="${HOME}/software/julia"   # where Pkg.instantiate() put the packages

mkdir -p results/tables results/plots results/objects results/logs

echo "05 build taxon tables"
Rscript scripts/05_build_taxon_tables.R > results/logs/05_build_taxon_tables.log 2>&1

echo "06 run FAPROTAX"
Rscript scripts/06_run_faprotax.R > results/logs/06_run_faprotax.log 2>&1

echo "07 join metaTraits"
Rscript scripts/07_join_metatraits.R > results/logs/07_join_metatraits.log 2>&1

echo "08a prepare network"
Rscript scripts/08a_prepare_network.R > results/logs/08a_prepare_network.log 2>&1

echo "08b infer network"
# one Julia worker per core beyond the first
julia -p $((SLURM_CPUS_PER_TASK - 1)) scripts/08b_infer_network.jl > results/logs/08b_infer_network.log 2>&1

echo "09 build phylogeny"
bash scripts/09_build_phylogeny.sh > results/logs/09_build_phylogeny.log 2>&1

echo "10 join rrnDB"
Rscript scripts/10_join_rrndb.R > results/logs/10_join_rrndb.log 2>&1

echo "done: stages 05 to 10"
