# 05_build_taxon_tables.R
#
# Purpose: turn PEMA's output into the tables every later step reads: the ASV
#          counts, the taxonomy of every ASV with one column per rank, the
#          taxa (ASVs summed per lineage cut at genus) with their counts, the
#          reads each sample kept at every step, and the ASV sequences for the
#          phylogeny.
# Inputs:  config.yml (taxonomy, normalisation and phylogeny blocks)
#          results/objects/04_pema/ncbi_taxonomy/tax_assigned_with_ncbi.tsv
#          results/objects/04_pema/asvs_contingency_hash.tsv, asvs_representatives.fa
#          results/objects/04_pema/dada2/dada2_read_tracking.tsv
#          results/objects/04_pema/fastp/qc/<run>.json
#          results/objects/03_cutadapt_reports/<run>.json
# Outputs: results/tables/05_asv_counts.tsv      asv_id, then reads per sample
#          results/tables/05_asv_taxonomy.tsv    asv_id, taxon_id, sequence_hash, ranks, lineage, NCBI columns
#          results/tables/05_taxa.tsv            taxon_id, lineage, ranks, deepest rank, ASVs, NCBI ids
#          results/tables/05_taxa_counts.tsv     taxon_id, then reads per sample
#          results/tables/05_read_tracking.tsv   reads per sample after every step; column kept
#          results/objects/05_asvs_phylogeny.fasta   ASVs found in several kept samples
#
# Only Bacteria and Archaea are kept: chloroplasts, mitochondria and ASVs
# without a domain are counted in the read tracking and left out.
#
# Run it from the repository root (scripts/run_scripts.sbatch does):
#   Rscript scripts/05_build_taxon_tables.R > results/logs/05_build_taxon_tables.log 2>&1

library(yaml)
library(readr)
library(dplyr)
library(tidyr)
library(jsonlite)

# 1. Config and PEMA's table ----
config <- yaml::read_yaml("config.yml")
pema_dir <- config$pema$outdir

pema_table <- readr::read_tsv(file.path(pema_dir, "ncbi_taxonomy/tax_assigned_with_ncbi.tsv"),
                              show_col_types = FALSE, guess_max = 100000)
taxonomy_columns <- c("Taxonomy", "last_taxon", "ncbi_taxonomy", "ncbi_taxonomy_ids", "ncbi_taxid")
sample_ids <- setdiff(names(pema_table), c("ASV", taxonomy_columns))
cat("ASVs from PEMA:", nrow(pema_table), " samples:", length(sample_ids), "\n")

# 2. Ranks from the crest4 lineage ----
# A lineage reads "root; Main genome; Bacteria; Bacteria (superkingdom);
# Terrabacteria; Actinobacteriota; Thermoleophilia; Solirubrobacterales;
# Solirubrobacteraceae; Solirubrobacter". crest4 gives no rank names: in its
# SILVA database the rank is the position (config.yml, taxonomy block).
# The second position tells the genome: "Main genome", or an organelle.
lineage_parts <- strsplit(pema_table$Taxonomy, "; ", fixed = TRUE)
part_at <- function(position) sapply(lineage_parts, function(parts) parts[position])
asv_taxonomy <- tibble::tibble(
  asv_id = pema_table$ASV,
  genome = part_at(2),
  domain = part_at(config$taxonomy$rank_positions$domain),
  phylum = part_at(config$taxonomy$rank_positions$phylum),
  class = part_at(config$taxonomy$rank_positions$class),
  order = part_at(config$taxonomy$rank_positions$order),
  family = part_at(config$taxonomy$rank_positions$family),
  genus = part_at(config$taxonomy$rank_positions$genus),
  species = part_at(config$taxonomy$rank_positions$species),
  crest_lineage = pema_table$Taxonomy,
  ncbi_last_taxon = pema_table$last_taxon,
  ncbi_taxid = pema_table$ncbi_taxid,
  ncbi_lineage = pema_table$ncbi_taxonomy,
  ncbi_lineage_ids = as.character(pema_table$ncbi_taxonomy_ids)
)

# 3. Keep Bacteria and Archaea ----
is_kept <- asv_taxonomy$genome %in% "Main genome" & asv_taxonomy$domain %in% unlist(config$taxonomy$keep_domains)
asv_counts_all <- as.matrix(pema_table[, sample_ids])
rownames(asv_counts_all) <- pema_table$ASV
reads_all_asvs <- colSums(asv_counts_all)
cat("ASVs kept (Bacteria, Archaea):", sum(is_kept), " left out:", sum(!is_kept),
    " share of reads left out:", round(sum(asv_counts_all[!is_kept, ]) / sum(asv_counts_all), 4), "\n")
asv_taxonomy <- asv_taxonomy[is_kept, ]
asv_counts <- asv_counts_all[is_kept, , drop = FALSE]

# 4. Taxa: the lineage cut at genus ----
# ASVs with the same names from domain to genus are one taxon. An ASV that is
# assigned only down to a family stays a taxon at that family: its reads are
# kept, and its rank says how deep it goes.
rank_names <- c("domain", "phylum", "class", "order", "family", "genus")
ranks_table <- as.data.frame(asv_taxonomy[, rank_names])
asv_taxonomy$lineage <- apply(ranks_table, 1, function(names_of_asv) paste(names_of_asv[!is.na(names_of_asv)], collapse = ";"))
asv_taxonomy$rank <- apply(ranks_table, 1, function(names_of_asv) rank_names[max(which(!is.na(names_of_asv)))])

taxa <- asv_taxonomy |>
  dplyr::group_by(lineage, domain, phylum, class, order, family, genus, rank) |>
  dplyr::summarise(
    n_asvs = dplyr::n(),
    # every NCBI id on the lineages of the taxon's ASVs: the genus and family ids are among them
    ncbi_lineage_ids = paste(unique(unlist(strsplit(ncbi_lineage_ids[!is.na(ncbi_lineage_ids)], "[;,| ]+"))), collapse = ";"),
    .groups = "drop"
  )
taxa$reads <- as.numeric(rowsum(rowSums(asv_counts), asv_taxonomy$lineage)[taxa$lineage, 1])
taxa <- dplyr::arrange(taxa, dplyr::desc(reads))
taxa$taxon_id <- sprintf("t%05d", seq_len(nrow(taxa)))
# the name shown in figures: the deepest name of the lineage
taxa$taxon <- sub(".*;", "", taxa$lineage)
asv_taxonomy$taxon_id <- taxa$taxon_id[match(asv_taxonomy$lineage, taxa$lineage)]

taxa_counts <- rowsum(asv_counts, asv_taxonomy$taxon_id)[taxa$taxon_id, , drop = FALSE]
cat("taxa:", nrow(taxa), "\n")
print(table(taxa$rank)[rank_names])

# 5. Reads per sample after every step ----
# Raw pairs and pairs with both primers from cutadapt, pairs that passed
# fastp, then DADA2's own counts, then the reads in the ASVs kept here.
dada2_tracking <- readr::read_tsv(file.path(pema_dir, "dada2/dada2_read_tracking.tsv"), show_col_types = FALSE)
read_tracking <- tibble::tibble(sample_id = sample_ids, raw_pairs = NA_real_, with_primers = NA_real_, after_fastp = NA_real_)
for (i in seq_along(sample_ids)) {
  cutadapt_report <- jsonlite::read_json(file.path("results/objects/03_cutadapt_reports", paste0(sample_ids[i], ".json")))
  fastp_report <- jsonlite::read_json(file.path(pema_dir, "fastp/qc", paste0(sample_ids[i], ".json")))
  read_tracking$raw_pairs[i] <- cutadapt_report$read_counts$input
  read_tracking$with_primers[i] <- cutadapt_report$read_counts$output
  read_tracking$after_fastp[i] <- fastp_report$summary$after_filtering$total_reads / 2
}
read_tracking <- read_tracking |>
  dplyr::left_join(dplyr::select(dada2_tracking, sample_id = sample, denoised_forward, denoised_reverse, merged, non_chimeric),
                   by = "sample_id")
read_tracking$asv_reads <- reads_all_asvs[read_tracking$sample_id]
read_tracking$bacteria_archaea_reads <- colSums(asv_counts)[read_tracking$sample_id]
# A sample is kept when it has the reads for the normalisation to the common depth.
read_tracking$kept <- read_tracking$bacteria_archaea_reads >= config$normalisation$depth
cat("samples kept (", config$normalisation$depth, "reads or more ):", sum(read_tracking$kept), "of", nrow(read_tracking), "\n")

# 6. ASV sequences for the phylogeny ----
# An ASV of a single sample adds nothing to a comparison between samples, and
# leaving those out keeps the alignment and the tree feasible.
asv_hashes <- readr::read_tsv(file.path(pema_dir, "asvs_contingency_hash.tsv"), show_col_types = FALSE)[, c("ASV", "Seed")]
asv_taxonomy$sequence_hash <- asv_hashes$Seed[match(asv_taxonomy$asv_id, asv_hashes$ASV)]
fasta_lines <- readLines(file.path(pema_dir, "asvs_representatives.fa"))
sequences <- fasta_lines[seq(2, length(fasta_lines), by = 2)]
names(sequences) <- sub("^>", "", fasta_lines[seq(1, length(fasta_lines), by = 2)])

kept_samples <- read_tracking$sample_id[read_tracking$kept]
samples_per_asv <- rowSums(asv_counts[, kept_samples, drop = FALSE] > 0)
asvs_for_tree <- asv_taxonomy[samples_per_asv >= config$phylogeny$min_samples, ]
writeLines(paste0(">", asvs_for_tree$asv_id, "\n", sequences[asvs_for_tree$sequence_hash]),
           "results/objects/05_asvs_phylogeny.fasta")
cat("ASVs for the phylogeny (in", config$phylogeny$min_samples, "or more kept samples):", nrow(asvs_for_tree), "\n")

# 7. Write the tables ----
asv_taxonomy <- asv_taxonomy[, c("asv_id", "taxon_id", "sequence_hash", "domain", "phylum", "class", "order", "family",
                                 "genus", "species", "rank", "lineage", "crest_lineage", "ncbi_last_taxon", "ncbi_taxid",
                                 "ncbi_lineage", "ncbi_lineage_ids")]
taxa <- taxa[, c("taxon_id", "taxon", "rank", "domain", "phylum", "class", "order", "family", "genus", "lineage",
                 "n_asvs", "reads", "ncbi_lineage_ids")]
readr::write_tsv(tibble::as_tibble(asv_counts, rownames = "asv_id"), "results/tables/05_asv_counts.tsv")
readr::write_tsv(asv_taxonomy, "results/tables/05_asv_taxonomy.tsv")
readr::write_tsv(taxa, "results/tables/05_taxa.tsv")
readr::write_tsv(tibble::as_tibble(taxa_counts, rownames = "taxon_id"), "results/tables/05_taxa_counts.tsv")
readr::write_tsv(read_tracking, "results/tables/05_read_tracking.tsv")
