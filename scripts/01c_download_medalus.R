# 01c_download_medalus.R
#
# Purpose: download the MEDALUS-R desertification susceptibility maps of Europe
#          (Borrelli et al. 2026): three GeoTIFFs at 1 km, one per decade
#          (1996-2005, 2006-2015, 2016-2025), with the classes 1 to 8 =
#          N, P, F1, F2, F3, C1, C2, C3. Only the classes are published.
# Inputs:  config.yml (medalus block: Zenodo record, file names, md5)
# Outputs: data/external/medalus_r/<file>.tif   names as on Zenodo
#
# This script goes online and writes to the shared spatial folder. It never
# overwrites: a file that is already there is only checked.
#
# Run it by hand from the repository root:
#   Rscript scripts/01c_download_medalus.R > results/logs/01c_download_medalus.log 2>&1

library(yaml)

# 1. Config ----
config <- yaml::read_yaml("config.yml")
medalus <- config$medalus
dir.create(medalus$dir, showWarnings = FALSE)

# 2. One file at a time ----
for (file_entry in medalus$files) {
  destination <- file.path(medalus$dir, file_entry$name)

  if (!file.exists(destination)) {
    # Zenodo serves a file of a record at <record>/files/<name>/content.
    # The file gets its name only when the download is complete.
    url <- paste0(medalus$zenodo_api, "/files/", file_entry$name, "/content")
    part_file <- paste0(destination, ".part")
    download.file(url, part_file, mode = "wb", quiet = TRUE)
    file.rename(part_file, destination)
    cat("downloaded:", file_entry$name, "\n")
  }

  # The md5 Zenodo publishes for the file must match what is on disk.
  md5_on_disk <- unname(tools::md5sum(destination))
  if (md5_on_disk != file_entry$md5) {
    stop("md5 of ", destination, " is ", md5_on_disk, ", Zenodo gives ", file_entry$md5)
  }
  cat("md5 ok:", file_entry$name, "\n")
}
