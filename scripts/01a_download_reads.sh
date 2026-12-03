#!/usr/bin/env bash
# 01a_download_reads.sh
#
# Purpose: download the raw read pairs of the Island Sampling Day Crete 2016
#          soil samples from ENA (project PRJEB21776): 140 runs, 280 fastq.gz
#          files, 14 GB, and check them against the manifest.
# Inputs:  data/metadata/filereport_read_run_PRJEB21776.tsv   ENA's file report;
#          its column fastq_ftp holds the two files of a run, separated by ";"
#          data/MANIFEST.sha256
# Outputs: data/raw/fastq/<run>_1.fastq.gz and <run>_2.fastq.gz
#
# This script goes online. A file that is already there is kept.
# On the workstation data/raw/fastq is a symlink to the reads downloaded in
# 2023; the script is for a new machine, such as the cluster.
#
# Run it by hand from the repository root:
#   bash scripts/01a_download_reads.sh > results/logs/01a_download_reads.log 2>&1
set -euo pipefail

mkdir -p data/raw/fastq

# 1. One file at a time ----
# Column 7 of the file report is fastq_ftp; ENA serves the same paths over https.
tail -n +2 data/metadata/filereport_read_run_PRJEB21776.tsv | cut -f7 | tr ';' '\n' |
while read -r fastq_address; do
  fastq_file="data/raw/fastq/$(basename "${fastq_address}")"
  if [[ -f "${fastq_file}" ]]; then
    continue
  fi
  # The file gets its name only when the download is complete.
  wget --quiet --output-document "${fastq_file}.part" "https://${fastq_address}"
  mv "${fastq_file}.part" "${fastq_file}"
  echo "downloaded: ${fastq_file}"
  sleep 1
done

# 2. Check against the manifest ----
# Every fastq file must have the checksum recorded on the workstation.
grep "data/raw/fastq/" data/MANIFEST.sha256 | sha256sum --check --quiet
echo "all $(ls data/raw/fastq/*.fastq.gz | wc -l) fastq files match data/MANIFEST.sha256"
