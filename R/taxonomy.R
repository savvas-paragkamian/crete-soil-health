## taxonomy.R
##
## Who is there: how deep the ASVs are classified, the phyla, and how widely
## each taxon occurs over the samples (generalists and specialists).
## All on the normalised (SRS) tables.

## How deep the classification goes: for every rank, the ASVs and the reads
## whose deepest named rank is that rank. One row per rank.
taxonomic_depth <- function(asv_srs, asv_taxonomy) {
  asv_reads <- colSums(asv_srs)
  rank_of_asv <- asv_taxonomy$rank[match(names(asv_reads), asv_taxonomy$asv_id)]
  # species is one position deeper than the taxa go: an ASV with a species name
  rank_of_asv[!is.na(asv_taxonomy$species[match(names(asv_reads), asv_taxonomy$asv_id)])] <- "species"
  rank_order <- c("domain", "phylum", "class", "order", "family", "genus", "species")
  tibble::tibble(rank = factor(rank_of_asv, levels = rank_order), reads = asv_reads) |>
    dplyr::summarise(asvs = dplyr::n(), reads = sum(reads), .by = rank) |>
    dplyr::arrange(rank) |>
    dplyr::mutate(share_of_asvs = asvs / sum(asvs), share_of_reads = reads / sum(reads))
}

## The phyla: taxa and ASVs in each, the samples it occurs in, and its share
## of the reads over all samples and per sample (mean, standard deviation).
phyla_summary <- function(taxa_srs, taxa, asv_taxonomy) {
  phylum_of_taxon <- dplyr::coalesce(taxa$phylum[match(colnames(taxa_srs), taxa$taxon_id)], "unclassified")
  phylum_reads <- t(rowsum(t(taxa_srs), phylum_of_taxon))
  phylum_share <- phylum_reads / rowSums(phylum_reads)
  asvs_per_phylum <- table(dplyr::coalesce(asv_taxonomy$phylum, "unclassified"))
  tibble::tibble(
    phylum = colnames(phylum_reads),
    taxa = as.numeric(table(phylum_of_taxon)[colnames(phylum_reads)]),
    asvs = as.numeric(asvs_per_phylum[colnames(phylum_reads)]),
    n_samples = colSums(phylum_reads > 0),
    share_of_reads = colSums(phylum_reads) / sum(phylum_reads),
    mean_share = colMeans(phylum_share),
    sd_share = apply(phylum_share, 2, stats::sd)
  ) |>
    dplyr::arrange(dplyr::desc(share_of_reads))
}

## What the correction for 16S copy number does to the phyla: the share of
## each phylum in the reads and in the estimated cells, over all samples.
## Phyla with few copies per genome (Acidobacteriota) gain, those with many
## (Firmicutes) lose.
phyla_copy_corrected <- function(taxa_srs, taxa, copy_numbers) {
  phylum_of_taxon <- dplyr::coalesce(taxa$phylum[match(colnames(taxa_srs), taxa$taxon_id)], "unclassified")
  reads <- rowsum(colSums(taxa_srs), phylum_of_taxon)[, 1]
  cells <- rowsum(colSums(correct_copy_number(taxa_srs, copy_numbers)), phylum_of_taxon)[, 1]
  tibble::tibble(phylum = names(reads), share_of_reads = reads / sum(reads), share_of_cells = cells / sum(cells)) |>
    dplyr::mutate(mean_copy_number = share_of_reads / share_of_cells * sum(reads) / sum(cells)) |>
    dplyr::arrange(dplyr::desc(share_of_reads))
}

## The share of every phylum in every sample, long: sample_id, phylum, share.
## Phyla outside the `top` by overall share are summed as "other" (eleven
## and "other" are the twelve colours of the figure).
phyla_per_sample <- function(taxa_srs, taxa, top = 11) {
  phylum_of_taxon <- dplyr::coalesce(taxa$phylum[match(colnames(taxa_srs), taxa$taxon_id)], "unclassified")
  phylum_reads <- t(rowsum(t(taxa_srs), phylum_of_taxon))
  top_phyla <- names(sort(colSums(phylum_reads), decreasing = TRUE))[seq_len(min(top, ncol(phylum_reads)))]
  long <- matrix_to_long(phylum_reads, "phylum")
  long$phylum <- ifelse(long$phylum %in% top_phyla, long$phylum, "other")
  dplyr::summarise(long, share = sum(share), .by = c(sample_id, phylum))
}

## Occupancy and abundance of every taxon, after Barberan et al. 2012: the
## samples it occurs in, and its mean share of the reads in those samples.
## A generalist occurs in at least `generalist_min_samples` of the samples; a
## specialist in at most `specialist_max_samples` of them but with a mean
## share of at least `specialist_min_share` where it occurs (shares of the
## samples, config.yml, prevalence block).
taxa_prevalence <- function(taxa_srs, taxa, prevalence) {
  share <- taxa_srs / rowSums(taxa_srs)
  present <- taxa_srs > 0
  mean_share_where_present <- colSums(share) / colSums(present)
  occupancy <- tibble::tibble(
    taxon_id = colnames(taxa_srs),
    n_samples = colSums(present),
    share_of_samples = colMeans(present),
    mean_share = mean_share_where_present,
    mean_share_all_samples = colMeans(share)
  )
  occupancy$prevalence_class <- dplyr::case_when(
    occupancy$share_of_samples >= prevalence$generalist_min_samples ~ "generalist",
    occupancy$share_of_samples <= prevalence$specialist_max_samples &
      occupancy$mean_share >= prevalence$specialist_min_share ~ "specialist",
    TRUE ~ "neither"
  )
  occupancy |>
    dplyr::left_join(taxa[, c("taxon_id", "taxon", "rank", "phylum", "class", "family", "genus")], by = "taxon_id") |>
    dplyr::arrange(dplyr::desc(n_samples), dplyr::desc(mean_share))
}

## Figure: the composition of every sample at phylum level, samples ordered
## by elevation.
plot_phyla <- function(phyla_long, samples, path) {
  phyla_long$sample_id <- factor(phyla_long$sample_id, levels = samples$sample_id[order(samples$elevation)])
  phyla_long <- phyla_long[!is.na(phyla_long$sample_id), ]
  plot <- ggplot2::ggplot(phyla_long, ggplot2::aes(sample_id, share, fill = phylum)) +
    ggplot2::geom_col(width = 1) +
    ggplot2::scale_fill_brewer(palette = "Paired", na.value = "grey70") +
    ggplot2::scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
    ggplot2::labs(x = "samples, from the coast to the mountains", y = "share of the reads", fill = NULL) +
    theme_isd() +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank())
  save_figure(plot, path, width = 24, height = 12)
}

## Figure: occupancy against abundance of the taxa, generalists and
## specialists marked and the commonest of each named.
plot_prevalence <- function(prevalence_table, path) {
  to_label <- prevalence_table |>
    dplyr::filter(prevalence_class != "neither") |>
    dplyr::slice_max(mean_share, n = 12, by = prevalence_class)
  plot <- ggplot2::ggplot(prevalence_table, ggplot2::aes(n_samples, mean_share, colour = prevalence_class)) +
    ggplot2::geom_point(size = 0.8, alpha = 0.7) +
    ggrepel::geom_text_repel(data = to_label, ggplot2::aes(label = taxon), size = 2.3, max.overlaps = 30, show.legend = FALSE) +
    ggplot2::scale_y_log10(labels = scales::percent) +
    ggplot2::scale_colour_manual(values = c(generalist = "#1f78b4", specialist = "#e31a1c", neither = "grey70")) +
    ggplot2::labs(x = "samples the taxon occurs in", y = "mean share of the reads where it occurs", colour = NULL) +
    theme_isd()
  save_figure(plot, path, width = 20, height = 14)
}
