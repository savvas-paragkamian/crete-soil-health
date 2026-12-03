# 01d_download_faprotax.R
#
# Purpose: download FAPROTAX 2 (Louca lab): the mapper script faprotax.R and
#          its reference data, one 6 MB zip archive. scripts/06_run_faprotax.R
#          runs it on the taxa of the samples. The database is CC BY 4.0.
# Inputs:  config.yml (faprotax block: url)
# Outputs: data/reference/faprotax/faprotax.R
#          data/reference/faprotax/FAPROTAX_ref_data/
#          data/reference/faprotax/VERSION.txt   archive name, sha256, date, url
#
# This script goes online. A folder that already holds faprotax.R is kept.
#
# Run it by hand from the repository root:
#   Rscript scripts/01d_download_faprotax.R > results/logs/01d_download_faprotax.log 2>&1

library(yaml)

# 1. Config ----
config <- yaml::read_yaml("config.yml")
faprotax_dir <- config$faprotax$dir
faprotax_url <- config$faprotax$url
mapper_script <- file.path(faprotax_dir, "faprotax.R")

if (file.exists(mapper_script)) {
  cat("already downloaded:", mapper_script, "\n")
  quit(save = "no")
}

# 2. Download and unpack ----
dir.create(faprotax_dir, showWarnings = FALSE, recursive = TRUE)
archive <- file.path(faprotax_dir, basename(faprotax_url))
download.file(faprotax_url, archive, mode = "wb", quiet = TRUE)
archive_sha256 <- system2("sha256sum", archive, stdout = TRUE)
archive_sha256 <- sub(" .*", "", archive_sha256)
utils::unzip(archive, exdir = faprotax_dir)

# The archive holds one folder with faprotax.R and FAPROTAX_ref_data/: both move up.
unpacked_script <- file.path(faprotax_dir, sub("\\.zip$", "", basename(faprotax_url)), "faprotax.R")
unpacked_folder <- dirname(unpacked_script)
file.rename(unpacked_script, mapper_script)
file.rename(file.path(unpacked_folder, "FAPROTAX_ref_data"), file.path(faprotax_dir, "FAPROTAX_ref_data"))
# __MACOSX is a leftover of the computer the archive was made on.
unlink(c(unpacked_folder, archive, file.path(faprotax_dir, "__MACOSX")), recursive = TRUE)

# 3. Record what was downloaded ----
writeLines(c(paste("archive:", basename(faprotax_url)),
             paste("sha256:", archive_sha256),
             paste("downloaded:", format(Sys.time(), "%Y-%m-%d")),
             paste("url:", faprotax_url)),
           file.path(faprotax_dir, "VERSION.txt"))
cat("downloaded:", mapper_script, "\n")
cat("sha256 of the archive:", archive_sha256, "\n")
