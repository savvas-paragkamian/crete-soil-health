# 08a_prepare_network.R
#
# Purpose: the table the co-occurrence network is inferred from: the raw reads
#          of the taxa (lineages cut at genus) in the kept samples. A taxon is
#          a node when it occurs in more than a set share of the samples: an
#          association between two taxa cannot be estimated from a handful of
#          co-occurrences. In these soils most reads are classified to family
#          or above only, so the taxa that stop above genus are kept as nodes
#          at their own rank (config.yml, networks, keep_unresolved).
# Inputs:  config.yml (networks block)
#          results/tables/05_taxa.tsv, 05_taxa_counts.tsv, 05_read_tracking.tsv
# Outputs: results/tables/08a_network_abundance.tsv    sample_id, then reads per node
#          results/tables/08a_network_features.tsv     node id (taxon_id), names, rank, prevalence, mean share
#          results/tables/08a_flashweave_options.tsv   option, value: what scripts/08b gives FlashWeave
#
# Run it from the repository root (scripts/run_scripts.sbatch does):
#   Rscript scripts/08a_prepare_network.R > results/logs/08a_prepare_network.log 2>&1

library(yaml)
library(readr)
library(dplyr)

# 1. Config and tables ----
config <- yaml::read_yaml("config.yml")
networks <- config$networks

taxa <- readr::read_tsv("results/tables/05_taxa.tsv", show_col_types = FALSE)
taxa_counts <- readr::read_tsv("results/tables/05_taxa_counts.tsv", show_col_types = FALSE)
read_tracking <- readr::read_tsv("results/tables/05_read_tracking.tsv", show_col_types = FALSE)
kept_samples <- sort(read_tracking$sample_id[read_tracking$kept])

# 2. The nodes ----
counts <- t(as.matrix(taxa_counts[, kept_samples]))      # samples in rows
colnames(counts) <- taxa_counts$taxon_id
shares <- counts / rowSums(counts)

is_genus <- taxa$rank[match(colnames(counts), taxa$taxon_id)] == "genus"
prevalence <- colMeans(counts > 0)
is_node <- prevalence > networks$min_prevalence
if (!networks$keep_unresolved) is_node <- is_node & is_genus
node_counts <- counts[, is_node, drop = FALSE]

features <- taxa[match(colnames(node_counts), taxa$taxon_id), c("taxon_id", "taxon", "rank", "phylum", "class", "order", "family", "genus")]
features$n_samples <- colSums(node_counts > 0)
features$prevalence <- prevalence[is_node]
features$mean_share <- colMeans(shares[, is_node, drop = FALSE])

# 3. FlashWeave's options ----
# true and false are written as Julia reads them
option_values <- sapply(networks$flashweave, function(value) if (is.logical(value)) tolower(as.character(value)) else as.character(value))
flashweave_options <- data.frame(option = names(networks$flashweave), value = option_values)

# 4. Write ----
readr::write_tsv(tibble::as_tibble(node_counts, rownames = "sample_id"), "results/tables/08a_network_abundance.tsv")
readr::write_tsv(features, "results/tables/08a_network_features.tsv")
readr::write_tsv(flashweave_options, "results/tables/08a_flashweave_options.tsv")

cat("samples:", nrow(node_counts), "\n")
cat("taxa:", ncol(counts), " resolved to genus:", sum(is_genus), " nodes (taxa in more than",
    100 * networks$min_prevalence, "% of the samples):", sum(is_node), " of them genera:", sum(is_node & is_genus), "\n")
cat("share of the reads in the nodes:", round(sum(node_counts) / sum(counts), 3),
    " in taxa not resolved to genus:", round(sum(counts[, !is_genus]) / sum(counts), 3), "\n")
