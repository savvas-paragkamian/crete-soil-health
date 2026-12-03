# 07_join_metatraits.R
#
# Purpose: give every taxon the traits metaTraits records for its genus, or
#          for its family when the genus is not in metaTraits or the taxon is
#          resolved to family only. metaTraits summarises, per NCBI taxon, each
#          trait over the genomes and strains of the taxon: for a yes/no trait
#          the majority value (given only when 85 % or more agree), for a
#          measured trait the median.
# Inputs:  config.yml (metatraits block)
#          data/reference/metatraits/ncbi_{genus,family}_summary_{all,no_predictions}.tsv.gz   (scripts/01e)
#          results/tables/05_taxa.tsv
# Outputs: results/tables/07_taxon_match.tsv        taxon_id, how it was matched, metaTraits taxon
#          results/tables/07_taxon_traits.tsv       taxon_id, trait, unit, groups, value, value from cultures only
#          results/tables/07_traits_available.tsv   every trait with its unit, groups and number of taxa
#
# The match, in this order: the NCBI id of the genus (PEMA's NCBI lineage of
# the taxon holds it), the genus name, the NCBI id of the family, the family
# name. The names matter because PEMA looks up only the lowest name of a
# lineage, and a SILVA placeholder such as "67-14" is not in NCBI.
#
# Run it from the repository root (scripts/run_scripts.sbatch does):
#   Rscript scripts/07_join_metatraits.R > results/logs/07_join_metatraits.log 2>&1

library(yaml)
library(readr)
library(dplyr)

# 1. Config and tables ----
config <- yaml::read_yaml("config.yml")
metatraits <- config$metatraits
taxa <- readr::read_tsv("results/tables/05_taxa.tsv", show_col_types = FALSE)

read_traits <- function(file_name) {
  readr::read_tsv(file.path(metatraits$dir, file_name), show_col_types = FALSE, guess_max = 200000, na = c("", "NA"))
}
genus_traits <- read_traits(metatraits$files$genus_all)
family_traits <- read_traits(metatraits$files$family_all)
genus_cultures <- read_traits(metatraits$files$genus_cultures)
family_cultures <- read_traits(metatraits$files$family_cultures)

genus_names <- dplyr::distinct(genus_traits, taxon_id, taxon_name)
family_names <- dplyr::distinct(family_traits, taxon_id, taxon_name)

# 2. Match every taxon to a metaTraits genus or family ----
taxon_match <- tibble::tibble(taxon_id = taxa$taxon_id, taxon = taxa$taxon, rank = taxa$rank,
                              matched_by = NA_character_, metatraits_level = NA_character_,
                              metatraits_id = NA_real_, metatraits_name = NA_character_)
for (i in seq_len(nrow(taxa))) {
  lineage_ids <- as.numeric(strsplit(dplyr::coalesce(taxa$ncbi_lineage_ids[i], ""), ";")[[1]])

  genus_by_id <- genus_names[genus_names$taxon_id %in% lineage_ids, ]
  genus_by_name <- genus_names[genus_names$taxon_name %in% taxa$genus[i], ]
  family_by_id <- family_names[family_names$taxon_id %in% lineage_ids, ]
  family_by_name <- family_names[family_names$taxon_name %in% taxa$family[i], ]

  # a genus match only for a taxon that is resolved to genus
  if (taxa$rank[i] == "genus" && nrow(genus_by_id) > 0) {
    matched <- c("genus NCBI id", "genus", genus_by_id$taxon_id[1], genus_by_id$taxon_name[1])
  } else if (taxa$rank[i] == "genus" && nrow(genus_by_name) > 0) {
    matched <- c("genus name", "genus", genus_by_name$taxon_id[1], genus_by_name$taxon_name[1])
  } else if (nrow(family_by_id) > 0) {
    matched <- c("family NCBI id", "family", family_by_id$taxon_id[1], family_by_id$taxon_name[1])
  } else if (nrow(family_by_name) > 0) {
    matched <- c("family name", "family", family_by_name$taxon_id[1], family_by_name$taxon_name[1])
  } else {
    next
  }
  taxon_match$matched_by[i] <- matched[1]
  taxon_match$metatraits_level[i] <- matched[2]
  taxon_match$metatraits_id[i] <- as.numeric(matched[3])
  taxon_match$metatraits_name[i] <- matched[4]
}
taxon_match$matched_by[is.na(taxon_match$matched_by)] <- "not matched"

# 3. The traits of every matched taxon ----
# value: the majority value of a yes/no or class trait, the median of a
# measured trait. value_cultures: the same from culture records only, empty
# when the trait of the taxon rests on genome-based predictions alone.
trait_columns <- c("taxon_id", "trait_name", "unit", "group_1", "group_2", "total_observations",
                   "consensus_value", "consensus_percentage", "median")
all_traits <- dplyr::bind_rows(genus_traits[, trait_columns], family_traits[, trait_columns])
culture_traits <- dplyr::bind_rows(genus_cultures[, trait_columns], family_cultures[, trait_columns])
all_traits$value <- dplyr::coalesce(as.character(all_traits$consensus_value), as.character(all_traits$median))
culture_traits$value_cultures <- dplyr::coalesce(as.character(culture_traits$consensus_value), as.character(culture_traits$median))

taxon_traits <- taxon_match[taxon_match$matched_by != "not matched", c("taxon_id", "metatraits_level", "metatraits_id")] |>
  dplyr::inner_join(all_traits, by = c("metatraits_id" = "taxon_id"), relationship = "many-to-many") |>
  dplyr::left_join(culture_traits[, c("taxon_id", "trait_name", "value_cultures")],
                   by = c("metatraits_id" = "taxon_id", "trait_name")) |>
  dplyr::filter(!is.na(value)) |>
  dplyr::select(taxon_id, metatraits_level, trait = trait_name, unit, group_1, group_2,
                observations = total_observations, value, value_cultures)

traits_available <- taxon_traits |>
  dplyr::summarise(taxa = dplyr::n_distinct(taxon_id), taxa_from_cultures = sum(!is.na(value_cultures)),
                   .by = c(trait, unit, group_1, group_2)) |>
  dplyr::arrange(group_1, group_2, trait)

# 4. Write ----
readr::write_tsv(taxon_match, "results/tables/07_taxon_match.tsv")
readr::write_tsv(taxon_traits, "results/tables/07_taxon_traits.tsv")
readr::write_tsv(traits_available, "results/tables/07_traits_available.tsv")

cat("taxa:", nrow(taxa), "\n")
print(table(taxon_match$matched_by))
matched_reads <- sum(taxa$reads[taxon_match$matched_by != "not matched"]) / sum(taxa$reads)
genus_reads <- sum(taxa$reads[taxon_match$metatraits_level %in% "genus"]) / sum(taxa$reads)
cat("share of the reads in matched taxa:", round(matched_reads, 3), " matched at genus:", round(genus_reads, 3), "\n")
cat("traits with a value for at least one taxon:", nrow(traits_available), "\n")
