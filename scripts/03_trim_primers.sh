#!/usr/bin/env bash
# 03_trim_primers.sh
#
# Purpose: remove the 16S V3-V4 primers from the raw read pairs with cutadapt.
#          Each read starts with a spacer of 0 to 6 bases before its primer.
#          Cutting a fixed 20 bases, as the analysis before PEMA 3 did, leaves
#          the reads in seven frames, and DADA2 then splits one sequence into
#          many ASVs. cutadapt finds the primer wherever it starts and removes
#          it together with the spacer. Pairs without both primers are dropped.
# Inputs:  config.yml (reads and containers blocks)
#          data/raw/fastq/<run>_1.fastq.gz and <run>_2.fastq.gz
# Outputs: results/objects/03_trimmed_reads/<run>_1.fastq.gz and <run>_2.fastq.gz
#          results/objects/03_cutadapt_reports/<run>.json   what cutadapt removed
#
# Run it from the repository root (scripts/run_pema.sbatch does):
#   bash scripts/03_trim_primers.sh > results/logs/03_trim_primers.log 2>&1
set -euo pipefail

# 1. Parameters from config.yml ----
# R reads the YAML; --vanilla keeps renv's start-up messages out of the values.
config_value() {
  Rscript --vanilla -e "cat(yaml::read_yaml('config.yml')[['$1']][['$2']])"
}
forward_primer=$(config_value reads forward_primer)
reverse_primer=$(config_value reads reverse_primer)
max_error_rate=$(config_value reads max_error_rate)
min_overlap=$(config_value reads min_overlap)
cutadapt_image=$(config_value containers cutadapt)
cores="${SLURM_CPUS_PER_TASK:-4}"

# 2. cutadapt from its container ----
# The same image PEMA uses for ITS. Apptainer (or Singularity) on the cluster,
# podman on a workstation.
if command -v apptainer > /dev/null; then
  cutadapt="apptainer exec docker://${cutadapt_image} cutadapt"
elif command -v singularity > /dev/null; then
  cutadapt="singularity exec docker://${cutadapt_image} cutadapt"
else
  cutadapt="podman run --rm --security-opt label=disable --volume ${PWD}:${PWD} --workdir ${PWD} ${cutadapt_image} cutadapt"
fi

trimmed_dir=results/objects/03_trimmed_reads
report_dir=results/objects/03_cutadapt_reports
mkdir -p "${trimmed_dir}" "${report_dir}"

# 3. One run at a time ----
for forward_reads in data/raw/fastq/*_1.fastq.gz; do
  run=$(basename "${forward_reads}" _1.fastq.gz)
  reverse_reads="data/raw/fastq/${run}_2.fastq.gz"

  # A run that is already trimmed is skipped, so an interrupted job continues.
  if [[ -f "${trimmed_dir}/${run}_2.fastq.gz" ]]; then
    echo "${run}: already trimmed"
    continue
  fi

  # -g and -G: the primer may start anywhere near the start of read 1 and of
  # read 2; it is removed with all bases before it. Letters such as R and W in
  # the primers match the bases they stand for.
  # The files get their final names only when cutadapt has finished.
  ${cutadapt} \
    -g "${forward_primer}" -G "${reverse_primer}" \
    --error-rate "${max_error_rate}" --overlap "${min_overlap}" \
    --discard-untrimmed --cores "${cores}" \
    --json "${report_dir}/${run}.json" \
    -o "${trimmed_dir}/${run}_1.part.fastq.gz" -p "${trimmed_dir}/${run}_2.part.fastq.gz" \
    "${forward_reads}" "${reverse_reads}" > /dev/null
  mv "${trimmed_dir}/${run}_1.part.fastq.gz" "${trimmed_dir}/${run}_1.fastq.gz"
  mv "${trimmed_dir}/${run}_2.part.fastq.gz" "${trimmed_dir}/${run}_2.fastq.gz"
  echo "${run}: trimmed"
done

echo "runs trimmed: $(ls "${trimmed_dir}"/*_1.fastq.gz | wc -l)"
