## tests.R
##
## Do the communities differ between the classes of the map layers? Kruskal-
## Wallis for the per-sample measures, PERMANOVA and dispersion for the
## distances, each layer on its own.
##
## The two samples of a site are a few metres apart and share the class of
## every map layer, so they are not independent observations of a class. Every
## test is therefore run twice: on the samples, as the earlier analysis did,
## and on the sites (the mean of a site's samples), which is the test whose
## p-values can be trusted. The `level` column says which.

## The sample table with one row per site: numeric columns averaged over the
## site's samples, class columns from its first sample. The site id takes the
## place of the sample id, so the test functions work on either table.
site_table <- function(samples) {
  samples |>
    dplyr::arrange(sample_id) |>
    dplyr::summarise(dplyr::across(dplyr::where(is.numeric), \(values) mean(values, na.rm = TRUE)),
                     dplyr::across(dplyr::where(is.character) & !dplyr::any_of("sample_id"), dplyr::first),
                     .by = site_id) |>
    dplyr::mutate(sample_id = site_id)
}

## A matrix of samples by taxa as sites by taxa: the mean share of each taxon
## over the samples of the site.
site_matrix <- function(count_matrix, samples) {
  share <- count_matrix / rowSums(count_matrix)
  site_of_sample <- samples$site_id[match(rownames(share), samples$sample_id)]
  rowsum(share, site_of_sample) / as.numeric(table(site_of_sample)[sort(unique(site_of_sample))])
}

## The per-sample measures averaged per site, with the site id as sample_id.
site_metrics <- function(metrics, samples) {
  metrics$site_id <- samples$site_id[match(metrics$sample_id, samples$sample_id)]
  metrics |>
    dplyr::summarise(dplyr::across(dplyr::where(is.numeric), \(values) mean(values, na.rm = TRUE)), .by = site_id) |>
    dplyr::rename(sample_id = site_id)
}

## Kruskal-Wallis test of every measure in `metric_names` between the classes
## of every layer. Classes with fewer than `min_class_n` units are left out,
## and a layer needs two classes left. Benjamini-Hochberg over all tests.
test_kruskal <- function(metrics, samples, metric_names, layers, min_class_n, level) {
  data <- dplyr::inner_join(metrics[, c("sample_id", metric_names)], samples[, c("sample_id", layers)], by = "sample_id")
  rows <- list()
  for (layer in layers) {
    for (metric in metric_names) {
      complete <- data[!is.na(data[[layer]]) & !is.na(data[[metric]]), ]
      large_classes <- names(which(table(complete[[layer]]) >= min_class_n))
      complete <- complete[complete[[layer]] %in% large_classes, ]
      if (length(large_classes) < 2) next
      test <- stats::kruskal.test(complete[[metric]] ~ factor(complete[[layer]]))
      rows[[paste(layer, metric)]] <- tibble::tibble(
        level = level, layer = layer, metric = metric, n = nrow(complete), classes = length(large_classes),
        chi_squared = unname(test$statistic), df = unname(test$parameter), p_value = test$p.value)
    }
  }
  if (length(rows) == 0) return(tibble::tibble())
  dplyr::bind_rows(rows) |>
    dplyr::mutate(p_adjusted = stats::p.adjust(p_value, "BH"))
}

## PERMANOVA of one distance matrix on every layer, one layer per model, and
## for the class layers the test of dispersion (a difference in spread
## between classes can make PERMANOVA significant without a shift). Classes
## with fewer than `min_class_n` units are left out. Benjamini-Hochberg over
## the layers.
test_permanova <- function(distance, distance_name, samples, categorical_layers, numeric_layers,
                           min_class_n, permutations, level) {
  distance_matrix <- as.matrix(distance)
  meta <- samples[match(rownames(distance_matrix), samples$sample_id), ]
  rows <- list()
  for (layer in c(categorical_layers, numeric_layers)) {
    is_class <- layer %in% categorical_layers
    keep <- !is.na(meta[[layer]])
    if (is_class) keep <- keep & meta[[layer]] %in% names(which(table(meta[[layer]]) >= min_class_n))
    if (sum(keep) < 3 || dplyr::n_distinct(meta[[layer]][keep]) < 2) next
    layer_distance <- stats::as.dist(distance_matrix[keep, keep])
    layer_data <- data.frame(value = meta[[layer]][keep])
    fit <- vegan::adonis2(layer_distance ~ value, data = layer_data, permutations = permutations)
    row <- tibble::tibble(level = level, distance = distance_name, layer = layer,
                          type = ifelse(is_class, "classes", "numeric"), n = sum(keep),
                          df = fit$Df[1], f = fit$F[1], r2 = fit$R2[1], p_value = fit$`Pr(>F)`[1],
                          dispersion_f = NA_real_, dispersion_p = NA_real_)
    if (is_class) {
      dispersion <- vegan::permutest(vegan::betadisper(layer_distance, layer_data$value), permutations = permutations)$tab
      row$dispersion_f <- dispersion$F[1]
      row$dispersion_p <- dispersion$`Pr(>F)`[1]
    }
    rows[[layer]] <- row
  }
  if (length(rows) == 0) return(tibble::tibble())
  dplyr::bind_rows(rows) |>
    dplyr::mutate(p_adjusted = stats::p.adjust(p_value, "BH"))
}

## Spearman correlation between every pair of numeric columns of a table
## (alpha indices, soil measures, climate), long: variable_a, variable_b, rho.
correlate_numeric <- function(table, columns) {
  rho <- stats::cor(table[, columns], method = "spearman", use = "pairwise.complete.obs")
  tibble::tibble(variable_a = rownames(rho)[row(rho)], variable_b = colnames(rho)[col(rho)], rho = as.numeric(rho))
}

## Figure: the variation each layer explains (PERMANOVA R2) on the Bray-Curtis
## distances, at sample and site level, with the significance after adjustment.
plot_permanova <- function(permanova, path) {
  data <- permanova[permanova$distance == "bray", ]
  data$significant <- ifelse(data$p_adjusted < 0.05, "adjusted p < 0.05", "not significant")
  layer_order <- data |> dplyr::summarise(r2 = max(r2), .by = layer) |> dplyr::arrange(r2)
  data$layer <- factor(data$layer, levels = layer_order$layer)
  plot <- ggplot2::ggplot(data, ggplot2::aes(r2, layer, fill = significant)) +
    ggplot2::geom_col() +
    ggplot2::facet_wrap(~level) +
    ggplot2::scale_fill_manual(values = c("adjusted p < 0.05" = "#1f78b4", "not significant" = "grey75")) +
    ggplot2::scale_x_continuous(labels = scales::percent) +
    ggplot2::labs(x = "variation explained (PERMANOVA R2, Bray-Curtis)", y = NULL, fill = NULL) +
    theme_isd() +
    ggplot2::theme(legend.position = "bottom")
  save_figure(plot, path, width = 20, height = 14)
}

## Figure: the Kruskal-Wallis tests as a grid of layers by measures, the
## colour giving -log10 of the adjusted p-value, stars where it is below 0.05.
plot_kruskal <- function(kruskal, path) {
  kruskal$stars <- ifelse(kruskal$p_adjusted < 0.001, "***", ifelse(kruskal$p_adjusted < 0.01, "**",
                          ifelse(kruskal$p_adjusted < 0.05, "*", "")))
  plot <- ggplot2::ggplot(kruskal, ggplot2::aes(metric, layer, fill = -log10(p_adjusted))) +
    ggplot2::geom_tile(colour = "white") +
    ggplot2::geom_text(ggplot2::aes(label = stars), size = 3) +
    ggplot2::facet_wrap(~level) +
    ggplot2::scale_fill_gradient(low = "grey95", high = "#b2182b") +
    ggplot2::labs(x = NULL, y = NULL, fill = "-log10 adjusted p") +
    theme_isd() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1), legend.position = "bottom")
  save_figure(plot, path, width = 24, height = 14)
}
