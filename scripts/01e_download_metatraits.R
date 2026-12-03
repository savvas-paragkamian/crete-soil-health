# 01e_download_metatraits.R
#
# Purpose: download the metaTraits trait summaries (EMBL, Bork group): for
#          every genus and every family of the NCBI Taxonomy, the consensus
#          value of each trait over its genomes and strains. Two versions:
#          "all" (culture records and genome-based predictions) and
#          "no_predictions" (culture records only).
# Inputs:  config.yml (metatraits block: base_url, files)
# Outputs: data/reference/metatraits/<file>.tsv.gz   names as on the server
#          data/reference/metatraits/VERSION.txt     file, sha256, date
#
# This script goes online. A file that is already there is kept.
#
# Run it by hand from the repository root:
#   Rscript scripts/01e_download_metatraits.R > results/logs/01e_download_metatraits.log 2>&1

library(yaml)

# 1. Config ----
config <- yaml::read_yaml("config.yml")
metatraits <- config$metatraits
dir.create(metatraits$dir, showWarnings = FALSE, recursive = TRUE)

# 2. One file at a time ----
version_lines <- c()
for (file_name in unlist(metatraits$files)) {
  destination <- file.path(metatraits$dir, file_name)
  if (!file.exists(destination)) {
    # The file gets its name only when the download is complete.
    part_file <- paste0(destination, ".part")
    download.file(paste0(metatraits$base_url, "/", file_name), part_file, mode = "wb", quiet = TRUE)
    file.rename(part_file, destination)
    cat("downloaded:", file_name, "\n")
  }
  file_sha256 <- sub(" .*", "", system2("sha256sum", destination, stdout = TRUE))
  version_lines <- c(version_lines, paste(file_name, file_sha256, format(file.mtime(destination), "%Y-%m-%d"), sep = "\t"))
}

# 3. Record what is on disk ----
# The server gives no version number: the checksums and the dates identify the files.
writeLines(c("file\tsha256\tdownload_date", version_lines), file.path(metatraits$dir, "VERSION.txt"))
cat(version_lines, sep = "\n")
