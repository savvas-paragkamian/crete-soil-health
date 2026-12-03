# 06_run_faprotax.R
#
# Purpose: functional groups of the taxa with FAPROTAX 2 (Louca lab): the
#          lineage of every taxon is matched against a database of traits
#          measured in cultures, and the share of a function in a sample is
#          the summed share of the taxa assigned to it. FAPROTAX is an R
#          script of its own, run here as a separate process.
# Inputs:  config.yml (faprotax block)
#          data/reference/faprotax/faprotax.R and FAPROTAX_ref_data/   (scripts/01d)
#          results/tables/05_taxa.tsv, 05_taxa_counts.tsv, 05_read_tracking.tsv
# Outputs: results/objects/06_faprotax/            FAPROTAX's own files: the table it read,
#                                                  functions, taxa by function, report, log
#          results/tables/06_faprotax_functions.tsv   function, sample_id, share
#          results/tables/06_faprotax_taxa.tsv        taxon_id, function: the taxa of each function
#
# The shares are of all reads of a sample; a taxon can have several functions
# or none, so the functions of a sample do not sum to one.
#
# Run it from the repository root (scripts/run_scripts.sbatch does):
#   Rscript scripts/06_run_faprotax.R > results/logs/06_run_faprotax.log 2>&1

library(yaml)
library(readr)
library(dplyr)
library(tidyr)

# 1. Config and tables ----
config <- yaml::read_yaml("config.yml")
faprotax_dir <- config$faprotax$dir
out_dir <- "results/objects/06_faprotax"
dir.create(out_dir, showWarnings = FALSE)

taxa <- readr::read_tsv("results/tables/05_taxa.tsv", show_col_types = FALSE)
taxa_counts <- readr::read_tsv("results/tables/05_taxa_counts.tsv", show_col_types = FALSE)
read_tracking <- readr::read_tsv("results/tables/05_read_tracking.tsv", show_col_types = FALSE)
kept_samples <- read_tracking$sample_id[read_tracking$kept]

# 2. The table FAPROTAX reads ----
# One row per taxon: its id, its lineage with the ranks separated by ";", and
# its share of the reads in every kept sample.
counts <- as.matrix(taxa_counts[, kept_samples])
shares <- sweep(counts, 2, colSums(counts), "/")
faprotax_input <- dplyr::bind_cols(
  tibble::tibble(OTU = taxa_counts$taxon_id, taxonomy = taxa$lineage[match(taxa_counts$taxon_id, taxa$taxon_id)]),
  tibble::as_tibble(shares)
)
input_file <- file.path(out_dir, "taxa_table.tsv")
readr::write_tsv(faprotax_input, input_file)

# 3. Run FAPROTAX ----
# faprotax.R loads castor (1.8.8 or later) and optparse, and installs them from
# CRAN by itself when they are missing or old. That changes the library in the
# middle of a run, so the script stops here instead: they are in renv.lock.
if (!requireNamespace("optparse", quietly = TRUE) || !requireNamespace("castor", quietly = TRUE) ||
    utils::packageVersion("castor") < "1.8.8") {
  stop("FAPROTAX needs the packages optparse and castor 1.8.8 or later: run renv::restore()")
}
# -t names the lineage column, -o the function table, -e the taxa of each
# function, -r the report; the other options are those of config.yml.
functions_file <- file.path(out_dir, "functions.tsv")
taxa_functions_file <- file.path(out_dir, "taxa_functions.tsv")
log_file <- file.path(out_dir, "log.txt")
status <- system2("Rscript", c(file.path(faprotax_dir, "faprotax.R"),
                               "-d", file.path(faprotax_dir, "FAPROTAX_ref_data"),
                               "-i", input_file, "-t", "column:taxonomy",
                               "-o", functions_file, "-e", taxa_functions_file,
                               "-r", file.path(out_dir, "report.txt"),
                               unlist(config$faprotax$args), "--force"),
                  stdout = log_file, stderr = log_file)
if (status != 0) stop("FAPROTAX failed: see ", log_file)

# 4. The function table, long ----
functions_wide <- readr::read_tsv(functions_file, show_col_types = FALSE)
names(functions_wide)[1] <- "function"
functions_long <- tidyr::pivot_longer(functions_wide, -`function`, names_to = "sample_id", values_to = "share")
readr::write_tsv(functions_long, "results/tables/06_faprotax_functions.tsv")

# 5. The taxa of each function, long ----
# FAPROTAX writes one row per taxon and one column per function, with a
# value above zero where the taxon has the function.
taxa_functions <- readr::read_tsv(taxa_functions_file, show_col_types = FALSE)
names(taxa_functions)[1] <- "taxon_id"
function_columns <- intersect(names(taxa_functions), functions_wide$`function`)
taxa_functions_long <- taxa_functions[, c("taxon_id", function_columns)] |>
  tidyr::pivot_longer(-taxon_id, names_to = "function", values_to = "value") |>
  dplyr::filter(value > 0) |>
  dplyr::select(taxon_id, `function`)
readr::write_tsv(taxa_functions_long, "results/tables/06_faprotax_taxa.tsv")

cat("functions:", nrow(functions_wide), "\n")
cat("taxa with a function:", dplyr::n_distinct(taxa_functions_long$taxon_id), "of", nrow(taxa), "\n")
assigned_share <- colSums(shares[taxa_counts$taxon_id %in% taxa_functions_long$taxon_id, , drop = FALSE])
cat("share of a sample's reads in taxa with a function: median", round(stats::median(assigned_share), 3),
    " range", round(min(assigned_share), 3), "to", round(max(assigned_share), 3), "\n")
