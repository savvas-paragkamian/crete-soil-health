# 10_join_rrndb.R
#
# Purpose: give every taxon the number of 16S rRNA gene copies per genome that
#          rrnDB records for it. Bacteria carry 1 to 15 copies of the gene, so
#          a taxon with many copies is over-counted in amplicon reads; the
#          targets pipeline divides the reads of a taxon by this number to
#          estimate cells (R/community.R). A taxon takes the mean of its genus
#          in rrnDB; when rrnDB has no genome of the genus, that of its family,
#          and so on up to the domain.
# Inputs:  config.yml (rrndb block)
#          data/reference/rrndb/rrnDB-5.10_pantaxa_stats_NCBI.tsv   (scripts/01f)
#          results/tables/05_taxa.tsv
# Outputs: results/tables/10_taxon_copy_numbers.tsv   taxon_id, copy_number, the rank and
#                                                     the rrnDB taxon it comes from
#          results/tables/10_copy_number_ranks.tsv    taxa and reads per rank of the match
#
# How a taxon is found in rrnDB, rank by rank: by the NCBI id (the NCBI
# lineage PEMA looked up for the taxon holds the ids of all its ranks), else by
# the name. A SILVA placeholder such as "67-14" has no NCBI lineage of its
# own: its family, order or class is then found through the ids of the other
# taxa that share that family, order or class.
#
# Run it from the repository root (scripts/run_scripts.sbatch does):
#   Rscript scripts/10_join_rrndb.R > results/logs/10_join_rrndb.log 2>&1

library(yaml)
library(readr)
library(dplyr)

# 1. Config and tables ----
config <- yaml::read_yaml("config.yml")
rank_names <- unlist(config$rrndb$ranks)       # genus first, domain last
taxa <- readr::read_tsv("results/tables/05_taxa.tsv", show_col_types = FALSE)
rrndb <- readr::read_tsv(file.path(config$rrndb$dir, config$rrndb$file), show_col_types = FALSE)
rrndb <- rrndb[rrndb$rank %in% rank_names, c("taxid", "rank", "name", "childcount", "mean")]

# The NCBI ids on the lineage of every taxon, as numbers.
lineage_ids <- lapply(strsplit(dplyr::coalesce(taxa$ncbi_lineage_ids, ""), ";"), as.numeric)

# 2. The rrnDB entry of every name at every rank ----
# For a name of the samples at one rank (a family, say), the NCBI lineages of
# its taxa hold the NCBI id of that family. The rrnDB entry of that rank whose
# id is on the lineage of more than half of those taxa is the family's entry.
# More than half, not all: SILVA and NCBI do not always agree (SILVA's phylum
# Chloroflexi holds orders that NCBI has moved to another phylum). If there
# is no such entry, the rrnDB entry with the same name is taken.
rrndb_of_name <- list()
for (rank in rank_names) {
  rrndb_rank <- rrndb[rrndb$rank == rank, ]
  for (name in unique(stats::na.omit(taxa[[rank]]))) {
    members <- which(taxa[[rank]] %in% name & lengths(lineage_ids) > 0)
    taxa_per_id <- table(unlist(lineage_ids[members]))
    candidates <- rrndb_rank[as.character(rrndb_rank$taxid) %in% names(taxa_per_id), ]
    candidates$member_taxa <- as.numeric(taxa_per_id[as.character(candidates$taxid)])
    entry <- candidates[candidates$member_taxa > length(members) / 2, ]
    if (nrow(entry) == 0) entry <- rrndb_rank[rrndb_rank$name == name, ]
    if (nrow(entry) > 0) rrndb_of_name[[paste(rank, name)]] <- entry[1, ]
  }
}

# 3. The copy number of every taxon: its deepest rank that rrnDB knows ----
copy_numbers <- tibble::tibble(taxon_id = taxa$taxon_id, taxon = taxa$taxon, copy_number = NA_real_,
                               copy_number_rank = NA_character_, rrndb_taxid = NA_real_,
                               rrndb_name = NA_character_, rrndb_children = NA_real_)
for (i in seq_len(nrow(taxa))) {
  for (rank in rank_names) {
    entry <- rrndb_of_name[[paste(rank, taxa[[rank]][i])]]
    if (is.null(entry)) next
    copy_numbers$copy_number[i] <- entry$mean
    copy_numbers$copy_number_rank[i] <- rank
    copy_numbers$rrndb_taxid[i] <- entry$taxid
    copy_numbers$rrndb_name[i] <- entry$name
    copy_numbers$rrndb_children[i] <- entry$childcount
    break
  }
}

# 4. How deep the matches are ----
# The correction is as good as the rank it comes from: a genus mean is close
# to the taxon, a phylum mean is a rough guess.
copy_numbers$copy_number_rank <- dplyr::coalesce(copy_numbers$copy_number_rank, "not found")
rank_summary <- tibble::tibble(copy_number_rank = copy_numbers$copy_number_rank, reads = taxa$reads) |>
  dplyr::summarise(taxa = dplyr::n(), reads = sum(reads), .by = copy_number_rank) |>
  dplyr::mutate(share_of_reads = reads / sum(reads)) |>
  dplyr::arrange(match(copy_number_rank, c(rank_names, "not found")))

# 5. Write ----
readr::write_tsv(copy_numbers, "results/tables/10_taxon_copy_numbers.tsv")
readr::write_tsv(rank_summary, "results/tables/10_copy_number_ranks.tsv")
print(as.data.frame(rank_summary))
cat("copy numbers found: min", min(copy_numbers$copy_number, na.rm = TRUE), " median",
    stats::median(copy_numbers$copy_number, na.rm = TRUE), " max", max(copy_numbers$copy_number, na.rm = TRUE), "\n")
