# 11c_score_mock.R
#
# Purpose: score the PEMA runs on the mock communities against what is known
#          of them. For every run: the reads kept at each step and the ASVs.
#          For the runs of the ZymoBIOMICS standard also: which ASVs are
#          exactly a sequence of one of its eight bacteria, whether crest4
#          names the right genus, and how far the composition is from the
#          theoretical one. The expected sequences are cut from the genomes
#          between the primers, every 16S copy, because a species can hold
#          more than one V3-V4 sequence. A run whose primer removal, merging
#          or dominant sequences are beyond the limits of config.yml gets the
#          verdict "investigate"; what depends on the source library or on
#          the reference database goes to the column notes.
# Inputs:  config.yml (reads and mock blocks)
#          data/metadata/mock_runs.tsv, data/metadata/mock_zymo_expected.tsv
#          data/reference/zymo/ZymoBIOMICS.STD.refseq.v3/Genomes/<species>_complete_genome.fna
#          results/objects/11a_cutadapt_reports/<run>.json
#          results/objects/11b_pema_<mock set>/dada2/dada2_read_tracking.tsv
#          results/objects/11b_pema_<mock set>/asvs_contingency_hash.tsv, asvs_representatives.fa
#          results/objects/11b_pema_<mock set>/crest_assignment/tax_assigned_table.tsv
# Outputs: results/tables/11c_mock_runs.tsv         one row per run: reads, ASVs, matches, verdict
#          results/tables/11c_mock_asvs.tsv         one row per ASV and run: class, nearest species, lineage
#          results/tables/11c_mock_composition.tsv  Zymo runs: expected and observed share per species
#          results/tables/11c_zymo_expected_sequences.tsv   the expected sequences per primer pair
#
# Run it from the repository root (scripts/run_mock.sbatch does):
#   Rscript scripts/11c_score_mock.R > results/logs/11c_score_mock.log 2>&1

library(Biostrings)   # loaded first, so that the dplyr verbs keep their names
library(yaml)
library(readr)
library(dplyr)
library(tidyr)
library(stringr)
library(jsonlite)

# 1. Config and the tables of the mock runs ----
config <- yaml::read_yaml("config.yml")
limits <- config$mock$limits
mock_runs <- readr::read_tsv(config$mock$runs, show_col_types = FALSE)
zymo_expected <- readr::read_tsv(config$mock$zymo_expected, show_col_types = FALSE)

# 2. Expected sequences of the Zymo bacteria, for each primer pair ----
# An in-silico PCR: on each genome, the bases between a forward primer and
# the next reverse primer. The two primer pairs end at different bases, so
# each gives its own set of sequences.
primer_pairs <- list(
  study = c(config$reads$forward_primer, config$reads$reverse_primer),
  "341F_785R" = c(config$mock$forward_primer_341f, config$mock$reverse_primer_785r)
)
# Letters such as R and W in a primer match the bases they stand for.
match_primer_letters <- c(pattern = FALSE, subject = TRUE)

expected_rows <- list()
for (primers in names(primer_pairs)) {
  forward_primer <- DNAString(primer_pairs[[primers]][1])
  # the reverse primer as it reads on the strand of the forward primer
  reverse_primer_site <- reverseComplement(DNAString(primer_pairs[[primers]][2]))

  for (i in seq_len(nrow(zymo_expected))) {
    genome <- readDNAStringSet(file.path(config$mock$zymo_genomes, zymo_expected$genome_file[i]))
    # 16S genes lie on both strands of a genome
    both_strands <- c(genome, reverseComplement(genome))

    amplicons <- character(0)
    for (record in seq_along(both_strands)) {
      forward_hits <- matchPattern(forward_primer, both_strands[[record]], fixed = match_primer_letters)
      reverse_hits <- matchPattern(reverse_primer_site, both_strands[[record]], fixed = match_primer_letters)
      for (forward_end in end(forward_hits)) {
        amplicon_lengths <- start(reverse_hits) - forward_end - 1
        in_range <- amplicon_lengths >= config$mock$amplicon_length_min &
          amplicon_lengths <= config$mock$amplicon_length_max
        if (any(in_range)) {
          amplicon_end <- min(start(reverse_hits)[in_range]) - 1
          amplicon <- subseq(both_strands[[record]], forward_end + 1, amplicon_end)
          amplicons <- c(amplicons, as.character(amplicon))
        }
      }
    }

    # one row per distinct sequence, with the number of 16S copies that carry it
    copies_per_sequence <- table(amplicons)
    expected_rows[[paste(primers, i)]] <- tibble(
      primers = primers,
      species = zymo_expected$species[i],
      copies = as.integer(copies_per_sequence),
      dominant = copies == max(copies),
      length = nchar(names(copies_per_sequence)),
      sequence = names(copies_per_sequence)
    )
  }
}
expected_sequences <- bind_rows(expected_rows)

# Every species must give an amplicon with both primer pairs; if not, the
# genome files or the primers are not the ones this script was written for.
species_per_primer_pair <- tapply(expected_sequences$species, expected_sequences$primers, n_distinct)
stopifnot(all(species_per_primer_pair == nrow(zymo_expected)))
readr::write_tsv(expected_sequences, "results/tables/11c_zymo_expected_sequences.tsv")

# 3. Score each mock set, run by run ----
run_rows <- list()
asv_rows <- list()
composition_rows <- list()

for (mock_set in unique(mock_runs$mock_set)) {
  set_runs <- mock_runs[mock_runs$mock_set == mock_set, ]
  community <- set_runs$community[1]
  pema_dir <- file.path("results/objects", paste0("11b_pema_", mock_set))

  # PEMA's tables, the ones stage 05 reads for the study
  tracking <- readr::read_tsv(file.path(pema_dir, "dada2/dada2_read_tracking.tsv"), show_col_types = FALSE)
  asv_counts <- readr::read_tsv(file.path(pema_dir, "asvs_contingency_hash.tsv"), show_col_types = FALSE)
  asv_fasta <- readDNAStringSet(file.path(pema_dir, "asvs_representatives.fa"))
  asv_taxonomy <- readr::read_tsv(file.path(pema_dir, "crest_assignment/tax_assigned_table.tsv"),
                                  show_col_types = FALSE)

  asvs <- tibble(asv_id = asv_counts$ASV, sequence_hash = asv_counts$Seed)
  asvs$sequence <- as.character(asv_fasta[asvs$sequence_hash])
  asvs$length <- nchar(asvs$sequence)
  asvs$lineage <- asv_taxonomy$Taxonomy[match(asvs$asv_id, asv_taxonomy$ASV)]

  # Zymo: the number of differences (substitutions, insertions, deletions)
  # between each ASV and the nearest expected sequence, and the species of it.
  if (community == "zymo") {
    expected <- expected_sequences[expected_sequences$primers == set_runs$primers[1], ]
    differences <- adist(asvs$sequence, expected$sequence)
    nearest <- apply(differences, 1, which.min)
    asvs$differences <- differences[cbind(seq_len(nrow(asvs)), nearest)]
    asvs$nearest_species <- expected$species[nearest]
    asvs$class <- case_when(
      asvs$differences == 0 ~ "exact",
      asvs$differences <= config$mock$near_miss_max_differences ~ "near",
      TRUE ~ "other"
    )
    asvs$dominant_sequence <- asvs$class == "exact" & expected$dominant[nearest]
    # crest4 is right when the lineage holds the genus of the nearest species
    expected_genus <- zymo_expected$genus_in_crest4[match(asvs$nearest_species, zymo_expected$species)]
    asvs$right_genus <- stringr::str_detect(asvs$lineage, stringr::fixed(expected_genus))
  }

  for (run in set_runs$sample_id) {
    in_run <- asv_counts[[run]] > 0
    run_asvs <- asvs[in_run, ]
    run_asvs$reads <- asv_counts[[run]][in_run]
    run_asvs$share_reads <- run_asvs$reads / sum(run_asvs$reads)

    cutadapt_report <- jsonlite::fromJSON(file.path("results/objects/11a_cutadapt_reports", paste0(run, ".json")))
    run_tracking <- tracking[tracking$sample == run, ]

    run_row <- tibble(
      sample_id = run,
      mock_set = mock_set,
      community = community,
      pairs_raw = cutadapt_report$read_counts$input,
      pairs_with_primers = cutadapt_report$read_counts$output,
      pairs_into_dada2 = run_tracking$input,
      pairs_merged = run_tracking$merged,
      reads_non_chimeric = run_tracking$non_chimeric,
      share_pairs_with_primers = pairs_with_primers / pairs_raw,
      # of the pairs left after denoising, the smaller of the two directions
      share_merged = pairs_merged / min(run_tracking$denoised_forward, run_tracking$denoised_reverse),
      share_chimeric = 1 - reads_non_chimeric / pairs_merged,
      asvs = nrow(run_asvs),
      reads_in_asvs = sum(run_asvs$reads),
      # lengths of the ASVs that hold 1 % of the reads or more
      main_asv_lengths = paste(sort(unique(run_asvs$length[run_asvs$share_reads >= 0.01])), collapse = ",")
    )

    # Two kinds of checks. "problems" make the verdict: they test what the
    # settings of this pipeline control (primer removal, read lengths,
    # denoising). "notes" depend on the laboratory that made the library
    # (PCR chimeras, reads of other libraries, amplification bias) or on the
    # reference database (genus); they are reported, not judged.
    problems <- character(0)
    notes <- character(0)
    if (run_row$share_pairs_with_primers < limits$min_share_pairs_with_primers) problems <- c(problems, "primers")
    if (run_row$share_merged < limits$min_share_merged) problems <- c(problems, "merging")
    if (run_row$share_chimeric > limits$max_share_chimeric) notes <- c(notes, "chimeras")

    if (community == "zymo") {
      # Composition: the reads of the exact and near ASVs, summed per species,
      # against the share of each species in the 16S copies of the standard.
      matched_asvs <- run_asvs[run_asvs$class != "other", ]
      species_reads <- tapply(matched_asvs$reads, matched_asvs$nearest_species, sum)
      composition <- tibble(
        sample_id = run,
        mock_set = mock_set,
        species = zymo_expected$species,
        expected_percent = zymo_expected$percent_16s,
        reads = as.integer(species_reads[zymo_expected$species])
      )
      composition$reads[is.na(composition$reads)] <- 0L
      composition$observed_percent <- 100 * composition$reads / sum(composition$reads)
      fold <- composition$observed_percent / composition$expected_percent
      composition$fold_error <- pmax(fold, 1 / fold)
      composition_rows[[run]] <- composition

      exact_asvs <- run_asvs[run_asvs$class == "exact", ]
      run_row$dominant_sequences_found <- sum(run_asvs$dominant_sequence)
      run_row$minor_variants_found <- sum(run_asvs$class == "exact" & !run_asvs$dominant_sequence)
      run_row$near_asvs <- sum(run_asvs$class == "near")
      run_row$other_asvs <- sum(run_asvs$class == "other")
      run_row$share_reads_exact <- sum(exact_asvs$share_reads)
      run_row$share_reads_near <- sum(run_asvs$share_reads[run_asvs$class == "near"])
      run_row$share_reads_other <- sum(run_asvs$share_reads[run_asvs$class == "other"])
      run_row$species_with_right_genus <- n_distinct(exact_asvs$nearest_species[exact_asvs$right_genus %in% TRUE])
      run_row$max_fold_error <- max(composition$fold_error)

      n_species <- nrow(zymo_expected)
      if (run_row$dominant_sequences_found < n_species) problems <- c(problems, "dominant sequence missing")
      if (run_row$share_reads_exact < limits$min_share_reads_exact) notes <- c(notes, "reads outside the expected sequences")
      if (run_row$species_with_right_genus < n_species) notes <- c(notes, "genus not reached for every species")
      if (run_row$max_fold_error > limits$max_fold_error) notes <- c(notes, "composition")
    }

    run_row$verdict <- "pass"
    if (length(problems) > 0) run_row$verdict <- paste("investigate:", paste(problems, collapse = "; "))
    run_row$notes <- paste(notes, collapse = "; ")

    run_asvs$sample_id <- run
    run_asvs$mock_set <- mock_set
    run_rows[[run]] <- run_row
    asv_rows[[run]] <- run_asvs
  }
}

# 4. Write the tables ----
mock_run_table <- bind_rows(run_rows)
mock_asv_table <- bind_rows(asv_rows) |>
  relocate(sample_id, mock_set, asv_id, reads, share_reads) |>
  relocate(lineage, sequence, .after = last_col()) |>
  arrange(mock_set, sample_id, desc(reads))
mock_composition_table <- bind_rows(composition_rows)

readr::write_tsv(mock_run_table, "results/tables/11c_mock_runs.tsv")
readr::write_tsv(mock_asv_table, "results/tables/11c_mock_asvs.tsv")
readr::write_tsv(mock_composition_table, "results/tables/11c_mock_composition.tsv")

# The verdicts in the log.
print(as.data.frame(mock_run_table[, c("sample_id", "mock_set", "asvs", "verdict", "notes")]))
