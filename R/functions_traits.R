## functions_traits.R
##
## What the communities can do: the FAPROTAX functional groups per sample
## (scripts/06) and the metaTraits traits of the taxa (scripts/07) brought to
## the sample as community-weighted values, both tested across the map layers.

## The FAPROTAX functions per sample as a matrix of samples by functions
## (share of the sample's reads), keeping the functions found in at least
## `min_samples` samples.
faprotax_matrix <- function(functions_file, min_samples = 5) {
  functions_long <- readr::read_tsv(functions_file, show_col_types = FALSE)
  wide <- tidyr::pivot_wider(functions_long, names_from = `function`, values_from = share, values_fill = 0)
  function_matrix <- as.matrix(wide[, -1])
  rownames(function_matrix) <- wide$sample_id
  function_matrix[, colSums(function_matrix > 0) >= min_samples, drop = FALSE]
}

## Community-weighted traits per sample from the normalised taxa table and the
## traits of the taxa. For a yes/no trait: the share of the reads, among the
## taxa that have a value for the trait, whose taxon has the trait. For a
## measured trait (temperature, pH, genome size): the mean of the taxa's
## medians weighted by their reads. `coverage` is the share of the sample's
## reads in taxa with a value: a trait known for a small part of the community
## says little about it. Class traits other than yes/no are left out.
## Long table: sample_id, trait, unit, group_1, group_2, value, coverage.
community_traits <- function(taxa_srs, taxon_traits_file) {
  taxon_traits <- readr::read_tsv(taxon_traits_file, show_col_types = FALSE, guess_max = 200000)
  taxon_traits <- taxon_traits[taxon_traits$taxon_id %in% colnames(taxa_srs), ]
  is_yes_no <- taxon_traits$value %in% c("true", "false")
  measured <- suppressWarnings(as.numeric(taxon_traits$value))
  taxon_traits$number <- ifelse(is_yes_no, as.numeric(taxon_traits$value == "true"), measured)
  taxon_traits <- taxon_traits[!is.na(taxon_traits$number), ]

  share <- taxa_srs / rowSums(taxa_srs)
  trait_list <- split(taxon_traits, taxon_traits$trait)
  rows <- list()
  for (trait_name in names(trait_list)) {
    one_trait <- trait_list[[trait_name]]
    one_trait <- one_trait[!duplicated(one_trait$taxon_id), ]
    share_of_taxa <- share[, one_trait$taxon_id, drop = FALSE]
    coverage <- rowSums(share_of_taxa)
    rows[[trait_name]] <- tibble::tibble(
      sample_id = rownames(share), trait = trait_name, unit = one_trait$unit[1],
      group_1 = one_trait$group_1[1], group_2 = one_trait$group_2[1],
      value = as.numeric(share_of_taxa %*% one_trait$number) / coverage,
      coverage = coverage)
  }
  dplyr::bind_rows(rows)
}

## How much of each sample the trait annotation reaches: the share of the
## reads in taxa matched to metaTraits at genus level, at family level, or not
## matched. One row per sample.
trait_match_coverage <- function(taxa_srs, taxon_match_file) {
  taxon_match <- readr::read_tsv(taxon_match_file, show_col_types = FALSE)
  level <- dplyr::coalesce(taxon_match$metatraits_level[match(colnames(taxa_srs), taxon_match$taxon_id)], "not matched")
  share <- taxa_srs / rowSums(taxa_srs)
  by_level <- t(rowsum(t(share), level))
  tibble::as_tibble(by_level, rownames = "sample_id")
}

## The traits worth testing: those whose median coverage over the samples is
## at least `min_coverage` and that vary between samples (a trait every taxon
## shares is 1 in every sample, up to rounding in the sixth digit). A matrix of
## samples by traits.
trait_matrix <- function(sample_traits, min_coverage) {
  usable <- sample_traits |>
    dplyr::summarise(median_coverage = stats::median(coverage), spread = stats::sd(signif(value, 6), na.rm = TRUE), .by = trait) |>
    dplyr::filter(median_coverage >= min_coverage, spread > 0)
  wide <- sample_traits[sample_traits$trait %in% usable$trait, c("sample_id", "trait", "value")] |>
    tidyr::pivot_wider(names_from = trait, values_from = value)
  traits <- as.matrix(wide[, -1])
  rownames(traits) <- wide$sample_id
  traits
}

## Kruskal-Wallis test of every column of a samples-by-features matrix
## (functions or traits) between the classes of every layer, at sample or
## site level (see tests.R), with the mean of the feature in every class.
## Benjamini-Hochberg within each layer.
test_features_by_layer <- function(feature_matrix, samples, layers, min_class_n, level) {
  metrics <- tibble::as_tibble(feature_matrix, rownames = "sample_id")
  if (level == "site") metrics <- site_metrics(metrics, samples)
  if (level == "site") samples <- site_table(samples)
  tests <- test_kruskal(metrics, samples, colnames(feature_matrix), layers, min_class_n, level)
  tests |>
    dplyr::rename(feature = metric) |>
    dplyr::mutate(p_adjusted = stats::p.adjust(p_value, "BH"), .by = layer)
}

## The mean of every feature in every class of one layer, as a table for the
## heatmaps: layer, class, feature, mean, and the mean scaled per feature
## (z-score over the classes) so that features of different size compare.
feature_means_by_class <- function(feature_matrix, samples, layers, min_class_n) {
  rows <- list()
  for (layer in layers) {
    class_of_sample <- samples[[layer]][match(rownames(feature_matrix), samples$sample_id)]
    large_classes <- names(which(table(class_of_sample) >= min_class_n))
    keep <- class_of_sample %in% large_classes
    class_means <- rowsum(feature_matrix[keep, , drop = FALSE], class_of_sample[keep], na.rm = TRUE) /
      as.numeric(table(class_of_sample[keep])[sort(unique(class_of_sample[keep]))])
    rows[[layer]] <- tibble::tibble(
      layer = layer,
      class = rownames(class_means)[row(class_means)],
      feature = colnames(class_means)[col(class_means)],
      mean = as.numeric(class_means),
      scaled = as.numeric(scale(class_means)))
  }
  dplyr::bind_rows(rows)
}

## Figure: the features that differ most between the classes of one layer
## (lowest adjusted p at site level), as a heatmap of scaled class means.
plot_features_by_layer <- function(class_means, tests, layer_name, path, top = 30, class_order = NULL) {
  layer_tests <- tests[tests$layer == layer_name & tests$level == "site", ]
  if (nrow(layer_tests) == 0) return(save_empty_figure(paste("no class of", layer_name, "has enough sites to compare"), path))
  top_features <- layer_tests$feature[order(layer_tests$p_value)][seq_len(min(top, nrow(layer_tests)))]
  data <- class_means[class_means$layer == layer_name & class_means$feature %in% top_features, ]
  if (!is.null(class_order)) data$class <- factor(data$class, levels = class_order)
  data$feature <- factor(data$feature, levels = rev(top_features))
  plot <- ggplot2::ggplot(data, ggplot2::aes(class, feature, fill = scaled)) +
    ggplot2::geom_tile(colour = "white") +
    ggplot2::scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", na.value = "grey90") +
    ggplot2::labs(x = layer_name, y = NULL, fill = "class mean\n(z-score)") +
    theme_isd() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  save_figure(plot, path, width = 18, height = 18)
}
