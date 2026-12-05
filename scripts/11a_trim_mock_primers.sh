#!/usr/bin/env bash
# 11a_trim_mock_primers.sh
#
# Purpose: remove the primers from the read pairs of the mock community runs,
#          with the cutadapt settings of stage 03. The runs of Holm et al.
#          2019 carry the study's own primers behind a spacer of 0 to 6
#          bases, so they test stage 03 as it is. The other runs carry the
#          341F / 785R pair at the very start of the read.
#          Stages 11a to 11c are the mock community check: they read nothing
#          from stages 03 to 10 and are run before them.
# Inputs:  config.yml (reads, mock and containers blocks)
#          data/metadata/mock_runs.tsv   columns sample_id, mock_set, community, primers
#          data/raw/mock_fastq/<run>_1.fastq.gz and <run>_2.fastq.gz
# Outputs: results/objects/11a_trimmed_<mock set>/<run>_1.fastq.gz and <run>_2.fastq.gz
#          results/objects/11a_cutadapt_reports/<run>.json   what cutadapt removed
#
# Run it from the repository root (scripts/run_mock.sbatch does):
#   bash scripts/11a_trim_mock_primers.sh > results/logs/11a_trim_mock_primers.log 2>&1
set -euo pipefail

# 1. Parameters from config.yml ----
config_value() {
  Rscript --vanilla -e "cat(yaml::read_yaml('config.yml')[['$1']][['$2']])"
}
study_forward_primer=$(config_value reads forward_primer)
study_reverse_primer=$(config_value reads reverse_primer)
forward_primer_341f=$(config_value mock forward_primer_341f)
reverse_primer_785r=$(config_value mock reverse_primer_785r)
max_error_rate=$(config_value reads max_error_rate)
min_overlap=$(config_value reads min_overlap)
mock_runs=$(config_value mock runs)
fastq_dir=$(config_value mock fastq_dir)
cutadapt_image=$(config_value containers cutadapt)
cores="${SLURM_CPUS_PER_TASK:-4}"

# 2. cutadapt from its container, as in stage 03 ----
if command -v apptainer > /dev/null; then
  cutadapt="apptainer exec docker://${cutadapt_image} cutadapt"
elif command -v singularity > /dev/null; then
  cutadapt="singularity exec docker://${cutadapt_image} cutadapt"
else
  cutadapt="podman run --rm --security-opt label=disable --volume ${PWD}:${PWD} --workdir ${PWD} ${cutadapt_image} cutadapt"
fi

report_dir=results/objects/11a_cutadapt_reports
mkdir -p "${report_dir}"

# 3. One run at a time ----
# The first four columns of the runs table; the rest of a row is not needed.
tail -n +2 "${mock_runs}" |
while IFS=$'\t' read -r run mock_set community primers rest_of_row; do
  # Each mock set has its own folder: it is one PEMA run (stage 11b).
  trimmed_dir="results/objects/11a_trimmed_${mock_set}"
  mkdir -p "${trimmed_dir}"

  if [[ -f "${trimmed_dir}/${run}_2.fastq.gz" ]]; then
    echo "${run}: already trimmed"
    continue
  fi

  if [[ "${primers}" == "study" ]]; then
    forward_primer="${study_forward_primer}"
    reverse_primer="${study_reverse_primer}"
  else
    forward_primer="${forward_primer_341f}"
    reverse_primer="${reverse_primer_785r}"
  fi

  # The same command as in stage 03: the primer is found wherever it starts
  # and removed with the bases before it; pairs without both primers are
  # dropped. cutadapt reads nothing from the keyboard; "< /dev/null" keeps the
  # container from taking the remaining rows of the runs table.
  ${cutadapt} \
    -g "${forward_primer}" -G "${reverse_primer}" \
    --error-rate "${max_error_rate}" --overlap "${min_overlap}" \
    --discard-untrimmed --cores "${cores}" \
    --json "${report_dir}/${run}.json" \
    -o "${trimmed_dir}/${run}_1.part.fastq.gz" -p "${trimmed_dir}/${run}_2.part.fastq.gz" \
    "${fastq_dir}/${run}_1.fastq.gz" "${fastq_dir}/${run}_2.fastq.gz" > /dev/null < /dev/null
  mv "${trimmed_dir}/${run}_1.part.fastq.gz" "${trimmed_dir}/${run}_1.fastq.gz"
  mv "${trimmed_dir}/${run}_2.part.fastq.gz" "${trimmed_dir}/${run}_2.fastq.gz"
  echo "${run}: trimmed (${mock_set}, ${community}, primers ${primers})"
done

echo "runs trimmed: $(ls results/objects/11a_trimmed_*/*_1.fastq.gz | wc -l)"
