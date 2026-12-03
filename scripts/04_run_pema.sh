#!/usr/bin/env bash
# 04_run_pema.sh
#
# Purpose: from the trimmed read pairs to ASVs with their taxonomy, with
#          PEMA 3.0.0 (a Nextflow pipeline): fastp quality control, DADA2,
#          crest4 against SILVA 138 with PR2, and the NCBI Taxonomy lookup.
#          Every step runs in its own container, which Nextflow pulls.
# Inputs:  config.yml (pema block), pema.yaml (PEMA's parameters)
#          results/objects/03_trimmed_reads/
# Outputs: results/objects/04_pema/          PEMA's output tree, kept as it is
#          results/objects/04_pema_params.yaml  pema.yaml as PEMA read it (full crest4 path)
#          results/tables/04_pema_trace.tsv  time, cores and memory of every step
#          results/tables/04_pema_versions.tsv  PEMA commit, Nextflow, containers
#          results/logs/04_nextflow.log, results/logs/04_pema_report.html
#
# This script goes online: containers, the crest4 database (4 GB, once) and
# NCBI. Export NCBI_API_KEY before running to make the NCBI step faster.
# With -resume a run that stopped continues where it stopped.
#
# Run it from the repository root (scripts/run_pema.sbatch does):
#   bash scripts/04_run_pema.sh > results/logs/04_run_pema.log 2>&1
set -euo pipefail

# 1. Parameters from config.yml ----
config_value() {
  Rscript --vanilla -e "cat(yaml::read_yaml('config.yml')[['$1']][['$2']])"
}
pema_repository=$(config_value pema repository)
pema_version=$(config_value pema version)

# 2. Where Nextflow keeps what it downloads ----
# All of it under scratch/, which is on the cluster's /scratch and not in git.
mkdir -p scratch/container_images scratch/container_tmp data/reference/crest4
export NXF_APPTAINER_CACHEDIR="${PWD}/scratch/container_images"
export NXF_SINGULARITY_CACHEDIR="${PWD}/scratch/container_images"
export APPTAINER_CACHEDIR="${PWD}/scratch/container_images"
export APPTAINER_TMPDIR="${PWD}/scratch/container_tmp"

# Apptainer (or Singularity) on the cluster, podman on a workstation.
if command -v apptainer > /dev/null; then
  container_profile=apptainer
elif command -v singularity > /dev/null; then
  container_profile=singularity
else
  container_profile=podman
fi

# 3. The parameters file PEMA reads ----
# PEMA mounts the crest4 folder into a container, which needs the full path.
# pema.yaml gives it relative to the repository, so that no path of one
# machine is in git; the copy made here has the full path of this machine.
run_params=results/objects/04_pema_params.yaml
sed "s|^  mount_crest_dbs: |  mount_crest_dbs: ${PWD}/|" pema.yaml > "${run_params}"

# 4. Run PEMA ----
# --params-file (two dashes) is PEMA's own option; -params-file is Nextflow's.
nextflow -log results/logs/04_nextflow.log \
  run "${pema_repository}" -r "${pema_version}" \
  --params-file "${run_params}" \
  -profile "${container_profile}" \
  -work-dir scratch/nextflow_work \
  -with-trace results/tables/04_pema_trace.tsv \
  -with-report results/logs/04_pema_report.html \
  -resume

# 5. Record what ran ----
# The commit Nextflow checked out (its log names the clone's folder after it),
# the Nextflow version, and the container image of every step, from the trace.
pema_commit=$(grep -o 'clones/[0-9a-f]\{40\}' results/logs/04_nextflow.log | head -n 1 | cut -d/ -f2)
versions=results/tables/04_pema_versions.tsv
printf "item\tvalue\n" > "${versions}"
printf "pema_version\t%s\n" "${pema_version}" >> "${versions}"
printf "pema_commit\t%s\n" "${pema_commit}" >> "${versions}"
printf "nextflow\t%s\n" "$(nextflow -version | grep -o 'version [0-9.]*' | cut -d' ' -f2)" >> "${versions}"
printf "container_engine\t%s\n" "${container_profile}" >> "${versions}"
# column 6 of the trace is the container (nextflow.config, trace.fields)
tail -n +2 results/tables/04_pema_trace.tsv | cut -f6 | sort -u |
  while read -r image; do printf "container\t%s\n" "${image}" >> "${versions}"; done

echo "PEMA finished: results/objects/04_pema/"
