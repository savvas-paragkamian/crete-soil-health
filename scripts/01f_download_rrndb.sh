#!/usr/bin/env bash
# 01f_download_rrndb.sh
#
# Purpose: download the pan-taxa statistics of rrnDB (the ribosomal RNA operon
#          copy number database, University of Michigan): for every taxon of
#          the NCBI Taxonomy, from species to domain, the mean number of 16S
#          rRNA gene copies in its sequenced genomes. scripts/10_join_rrndb.R
#          gives every taxon of the samples its copy number from this table.
# Inputs:  config.yml (rrndb block: url, file)
# Outputs: data/reference/rrndb/<file>.tsv   name as in the archive
#          data/reference/rrndb/VERSION.txt  archive, sha256, date, url
#
# This script goes online. A table that is already there is kept.
#
# Run it by hand from the repository root:
#   bash scripts/01f_download_rrndb.sh > results/logs/01f_download_rrndb.log 2>&1
set -euo pipefail

# 1. Parameters from config.yml ----
config_value() {
  Rscript --vanilla -e "cat(yaml::read_yaml('config.yml')[['$1']][['$2']])"
}
rrndb_dir=$(config_value rrndb dir)
rrndb_url=$(config_value rrndb url)
rrndb_file=$(config_value rrndb file)
archive="${rrndb_dir}/$(basename "${rrndb_url}")"

if [[ -f "${rrndb_dir}/${rrndb_file}" ]]; then
  echo "already downloaded: ${rrndb_dir}/${rrndb_file}"
  exit 0
fi
mkdir -p "${rrndb_dir}"

# 2. Download ----
# The rrnDB server sends its certificate without the certificate of the
# authority that issued it, so curl cannot check who it is talking to and
# refuses (seen 2026-12-02). When that happens, the issuer's certificate is
# fetched from the address written in the server's own certificate, checked
# against the authorities this machine trusts, and given to curl, which then
# checks the server as usual. Nothing is downloaded unchecked.
if ! curl --silent --fail --location --output "${archive}.part" "${rrndb_url}"; then
  server_name=$(echo "${rrndb_url}" | cut -d/ -f3)
  echo | openssl s_client -connect "${server_name}:443" -servername "${server_name}" 2> /dev/null |
    openssl x509 -outform PEM > "${rrndb_dir}/server_certificate.pem"
  issuer_address=$(openssl x509 -in "${rrndb_dir}/server_certificate.pem" -noout -text |
    grep -o 'CA Issuers - URI:[^ ]*' | cut -d: -f2-)
  curl --silent --fail --location --output "${rrndb_dir}/issuer_certificate.der" "${issuer_address}"
  openssl x509 -inform DER -in "${rrndb_dir}/issuer_certificate.der" -out "${rrndb_dir}/issuer_certificate.pem"
  openssl verify "${rrndb_dir}/issuer_certificate.pem"
  curl --silent --fail --location --cacert "${rrndb_dir}/issuer_certificate.pem" --output "${archive}.part" "${rrndb_url}"
  rm "${rrndb_dir}/server_certificate.pem" "${rrndb_dir}/issuer_certificate.der" "${rrndb_dir}/issuer_certificate.pem"
fi
mv "${archive}.part" "${archive}"

# 3. Unpack and record ----
archive_sha256=$(sha256sum "${archive}" | cut -d' ' -f1)
unzip -q -o "${archive}" -d "${rrndb_dir}"
rm "${archive}"
{
  echo "archive: $(basename "${rrndb_url}")"
  echo "sha256: ${archive_sha256}"
  echo "downloaded: $(date +%Y-%m-%d)"
  echo "url: ${rrndb_url}"
} > "${rrndb_dir}/VERSION.txt"
echo "downloaded: ${rrndb_dir}/${rrndb_file}"
echo "sha256 of the archive: ${archive_sha256}"
