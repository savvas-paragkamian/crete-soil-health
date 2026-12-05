#!/usr/bin/env bash
# 01g_download_mock_reads.sh
#
# Purpose: download the data of the mock community check (stage 11): the read
#          pairs of six public runs of mock communities from ENA (12 fastq.gz
#          files, 86 MB), and the reference genomes of the ZymoBIOMICS
#          standard (50 MB), from which stage 11c cuts the expected sequences.
# Inputs:  config.yml (mock block)
#          data/metadata/filereport_read_run_mock.tsv   ENA's file report of
#          the six runs; its column fastq_ftp holds the two files of a run,
#          separated by ";"
#          data/MANIFEST.sha256
# Outputs: data/raw/mock_fastq/<run>_1.fastq.gz and <run>_2.fastq.gz
#          data/reference/zymo/ZymoBIOMICS.STD.refseq.v3/   as in the archive
#          data/reference/zymo/VERSION.txt                  archive, sha256, date, url
#
# This script goes online. A file that is already there is kept.
#
# Run it by hand from the repository root:
#   bash scripts/01g_download_mock_reads.sh > results/logs/01g_download_mock_reads.log 2>&1
set -euo pipefail

# 1. Parameters from config.yml ----
config_value() {
  Rscript --vanilla -e "cat(yaml::read_yaml('config.yml')[['$1']][['$2']])"
}
filereport=$(config_value mock filereport)
fastq_dir=$(config_value mock fastq_dir)
zymo_url=$(config_value mock zymo_url)
zymo_sha256=$(config_value mock zymo_sha256)
zymo_dir=$(config_value mock zymo_dir)
mkdir -p "${fastq_dir}" "${zymo_dir}"

# 2. The reads, one file at a time ----
# Column 10 of the file report is fastq_ftp; ENA serves the same paths over
# https. ENA's file server now and then closes a connection without sending
# anything (seen 2026-12-04), so curl tries again after a pause.
tail -n +2 "${filereport}" | cut -f10 | tr ';' '\n' |
while read -r fastq_address; do
  fastq_file="${fastq_dir}/$(basename "${fastq_address}")"
  if [[ -f "${fastq_file}" ]]; then
    continue
  fi
  # The file gets its name only when the download is complete.
  curl --silent --show-error --fail --retry 8 --retry-all-errors --retry-delay 10 \
    --output "${fastq_file}.part" "https://${fastq_address}"
  mv "${fastq_file}.part" "${fastq_file}"
  echo "downloaded: ${fastq_file}"
  sleep 1
done

# 3. Check the reads against the manifest ----
# The checksums in the manifest were recorded from files whose md5 matched
# the md5 column of ENA's file report.
grep "${fastq_dir}/" data/MANIFEST.sha256 | sha256sum --check --quiet
echo "all $(ls "${fastq_dir}"/*.fastq.gz | wc -l) mock fastq files match data/MANIFEST.sha256"

# 4. The ZymoBIOMICS reference genomes ----
if [[ -f "${zymo_dir}/VERSION.txt" ]]; then
  echo "already downloaded: ${zymo_dir}"
  exit 0
fi
archive="${zymo_dir}/$(basename "${zymo_url}")"
curl --silent --show-error --fail --retry 8 --retry-all-errors --retry-delay 10 \
  --output "${archive}.part" "${zymo_url}"
mv "${archive}.part" "${archive}"

# It must be the archive recorded in config.yml: Zymo replaced strains and
# genomes between versions, and the expected sequences depend on them.
echo "${zymo_sha256}  ${archive}" | sha256sum --check --quiet

# -n: a file that exists is never overwritten.
unzip -q -n "${archive}" -d "${zymo_dir}"
rm "${archive}"
{
  echo "archive: $(basename "${zymo_url}")"
  echo "sha256: ${zymo_sha256}"
  echo "downloaded: $(date +%Y-%m-%d)"
  echo "url: ${zymo_url}"
} > "${zymo_dir}/VERSION.txt"
echo "downloaded: ${zymo_dir}"
