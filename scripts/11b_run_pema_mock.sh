#!/usr/bin/env bash
# 11b_run_pema_mock.sh
#
# Purpose: run PEMA 3.0.0 on the trimmed mock community reads, with the
#          parameters of the study (pema.yaml). Each mock set is its own PEMA
#          run: PEMA learns one DADA2 error model from all samples of a run,
#          and the sets come from different sequencing runs.
# Inputs:  config.yml (pema and mock blocks), pema.yaml
#          data/metadata/mock_runs.tsv   column 2 is the mock set
#          results/objects/11a_trimmed_<mock set>/
# Outputs: results/objects/11b_pema_<mock set>/               PEMA's output tree, kept as it is
#          results/objects/11b_pema_params_<mock set>.yaml    pema.yaml as PEMA read it
#          results/tables/11b_pema_trace_<mock set>.tsv       time, cores and memory of every step
#          results/logs/11b_nextflow_<mock set>.log, results/logs/11b_pema_report_<mock set>.html
#
# This script goes online, as stage 04 does: containers, the crest4 database
# (4 GB, once) and NCBI.
#
# Run it from the repository root (scripts/run_mock.sbatch does):
#   bash scripts/11b_run_pema_mock.sh > results/logs/11b_run_pema_mock.log 2>&1
set -euo pipefail

# 1. Parameters from config.yml ----
config_value() {
  Rscript --vanilla -e "cat(yaml::read_yaml('config.yml')[['$1']][['$2']])"
}
pema_repository=$(config_value pema repository)
pema_version=$(config_value pema version)
mock_runs=$(config_value mock runs)
cores="${SLURM_CPUS_PER_TASK:-4}"

# 2. Where Nextflow keeps what it downloads, as in stage 04 ----
mkdir -p scratch/container_images scratch/container_tmp data/reference/crest4
export NXF_APPTAINER_CACHEDIR="${PWD}/scratch/container_images"
export NXF_SINGULARITY_CACHEDIR="${PWD}/scratch/container_images"
export APPTAINER_CACHEDIR="${PWD}/scratch/container_images"
export APPTAINER_TMPDIR="${PWD}/scratch/container_tmp"

if command -v apptainer > /dev/null; then
  container_profile=apptainer
elif command -v singularity > /dev/null; then
  container_profile=singularity
else
  container_profile=podman
fi

# 3. One PEMA run per mock set ----
mock_sets=$(tail -n +2 "${mock_runs}" | cut -f2 | sort -u)
for mock_set in ${mock_sets}; do
  # The parameters are those of pema.yaml. Four lines change: where the reads
  # are, where the output goes, the number of cores (those of this job, not
  # the 32 of the full run), and the full path of the crest4 folder (as in
  # stage 04).
  run_params="results/objects/11b_pema_params_${mock_set}.yaml"
  sed -e "s|^raw_reads: .*|raw_reads: results/objects/11a_trimmed_${mock_set}|" \
      -e "s|^outdir: .*|outdir: results/objects/11b_pema_${mock_set}|" \
      -e "s|^threads: .*|threads: ${cores}|" \
      -e "s|^  mount_crest_dbs: |  mount_crest_dbs: ${PWD}/|" \
      pema.yaml > "${run_params}"

  # Nextflow's record of finished steps goes to a folder of this mock set,
  # not to .nextflow/ in the root. -resume continues the last run recorded
  # there: with one record for all, a mock run would become "the last run"
  # and the full PEMA run (stage 04) could no longer continue where it stopped.
  export NXF_CACHE_DIR="${PWD}/scratch/nextflow_cache_mock_${mock_set}"

  nextflow -log "results/logs/11b_nextflow_${mock_set}.log" \
    run "${pema_repository}" -r "${pema_version}" \
    --params-file "${run_params}" \
    -profile "${container_profile}" \
    -work-dir scratch/nextflow_work_mock \
    -with-trace "results/tables/11b_pema_trace_${mock_set}.tsv" \
    -with-report "results/logs/11b_pema_report_${mock_set}.html" \
    -resume
  echo "PEMA finished: results/objects/11b_pema_${mock_set}/"
done
