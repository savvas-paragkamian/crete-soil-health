## differential_abundance.R
##
## Which taxa differ along a variable: every taxon tested against one variable
## at a time, with two methods that correct for compositionality differently,
## ANCOM-BC2 and MaAsLin 3, as in the TREC analysis. A taxon found by both, in
## the same direction, is the result to rely on.
##
## Both models carry the site as a random effect: the two samples of a site
## share the value of nearly every variable and are not independent.
## A variable is a row of config.yml (differential_abundance, variables):
## numeric (the effect is per standard deviation) or categorical (each class
## against the reference).

## What both methods read: the raw reads of the taxa (lineages cut at genus)
## in the kept samples, taxa in rows, keeping the taxa found in at least
## `min_prevalence` of the samples; and the sample table with the site and the
## sequencing depth (log reads, standardised).
da_input <- function(taxa_counts_file, read_tracking, samples, da) {
  keep <- kept_samples(read_tracking)
  counts <- t(read_count_matrix(taxa_counts_file, keep))
  storage.mode(counts) <- "integer"
  counts <- counts[rowMeans(counts > 0) >= da$min_prevalence, , drop = FALSE]
  meta <- as.data.frame(samples[match(keep, samples$sample_id), ])
  rownames(meta) <- meta$sample_id
  meta$reads <- as.numeric(scale(log(colSums(counts))))
  list(counts = counts, meta = meta)
}

## The input of one variable: the samples with a value, and the variable as
## `x`, standardised if numeric, a factor with the reference class first if
## categorical. A class needs `min_class_samples` samples from
## `min_class_sites` sites to be compared; smaller classes are left out.
## Returns NULL when fewer than two classes remain.
da_variable_input <- function(input, variable, da) {
  meta <- input$meta[!is.na(input$meta[[variable$column]]), ]
  if (variable$type == "numeric") {
    meta$x <- as.numeric(scale(meta[[variable$column]]))
  } else {
    class_sizes <- meta |>
      dplyr::summarise(samples = dplyr::n(), sites = dplyr::n_distinct(site_id), .by = dplyr::all_of(variable$column))
    large <- class_sizes[[1]][class_sizes$samples >= da$min_class_samples & class_sizes$sites >= da$min_class_sites]
    if (length(large) < 2 || !variable$reference %in% large) return(NULL)
    meta <- meta[meta[[variable$column]] %in% large, ]
    meta$x <- factor(meta[[variable$column]], levels = c(variable$reference, sort(setdiff(large, variable$reference))))
  }
  counts <- input$counts[, rownames(meta), drop = FALSE]
  list(counts = counts[rowSums(counts) > 0, , drop = FALSE], meta = meta[, c("x", "site_id", "reads")])
}

## The name of a contrast: "per SD" for a numeric variable, "<class> vs
## <reference>" for a class of a categorical one.
contrast_name <- function(class, meta) {
  if (is.factor(meta$x)) paste(class, "vs", levels(meta$x)[1]) else "per SD"
}

## ANCOM-BC2 of every taxon on one variable. It estimates the sampling
## fraction of each sample and tests the log fold change of the absolute
## abundance; `robust` says whether the result holds over the pseudo-counts
## tried for the zeros (its sensitivity test). With three or more classes the
## adjusted p-values are those of its Dunnett-type test against the reference.
## One row per taxon and contrast; effect in log2.
run_ancombc2 <- function(input, variable, da) {
  variable_input <- da_variable_input(input, variable, da)
  if (is.null(variable_input)) return(NULL)
  meta <- variable_input$meta
  several_classes <- nlevels(meta$x) > 2
  fit <- ANCOMBC::ancombc2(
    data = variable_input$counts, taxa_are_rows = TRUE, meta_data = meta,
    fix_formula = "x", rand_formula = da$random_effect,
    p_adj_method = "BH", alpha = da$alpha, pseudo_sens = da$ancombc2$pseudo_sens,
    prv_cut = 0, lib_cut = 0, s0_perc = da$ancombc2$s0_perc, struc_zero = FALSE, neg_lb = FALSE,
    group = if (several_classes) "x" else NULL, dunnet = several_classes,
    mdfdr_control = list(fwer_ctrl_method = "holm", B = da$ancombc2$dunnett_draws),
    n_cl = da$cores, verbose = FALSE)

  # The package names its columns lfc_<term>, se_<term>, p_<term>, q_<term> and
  # passed_ss_<term>, the term being "x" or "x<class>".
  main <- fit$res
  adjusted <- if (several_classes) fit$res_dunn else main
  adjusted <- adjusted[match(main$taxon, adjusted$taxon), ]
  terms <- sub("^lfc_", "", grep("^lfc_x", names(main), value = TRUE))
  variable_name <- variable$variable
  variable_type <- variable$type
  rows <- list()
  for (term in terms) {
    passed <- adjusted[[paste0("passed_ss_", term)]]
    rows[[term]] <- tibble::tibble(
      variable = variable_name, type = variable_type, method = "ancombc2", model = "abundance",
      contrast = contrast_name(sub("^x", "", term), meta), taxon_id = main$taxon,
      effect = main[[paste0("lfc_", term)]] / log(2),      # natural log to log2
      se = main[[paste0("se_", term)]] / log(2),
      p_value = main[[paste0("p_", term)]],
      q_value = adjusted[[paste0("q_", term)]],
      robust = if (is.null(passed)) NA else passed,
      n_samples = nrow(meta), n_sites = dplyr::n_distinct(meta$site_id))
  }
  result <- dplyr::bind_rows(rows)
  # For a few taxa the model is not fitted (no effect): they get no p-value either.
  not_fitted <- is.na(result$effect) | is.na(result$se)
  result$p_value[not_fitted] <- NA
  result$q_value[not_fitted] <- NA
  result$robust[not_fitted] <- NA
  result
}

## MaAsLin 3 of every taxon on one variable: a linear mixed model of the log
## relative abundance where the taxon is present (model "abundance", with the
## median effect subtracted to correct for compositionality), and a logistic
## one of its presence (model "prevalence"). The sequencing depth is a
## covariate. `robust` is FALSE where the model gave a warning. With two
## samples per site MaAsLin 3 warns on every prevalence model (fewer than four
## observations per group of the random effect), so only the abundance model
## enters the comparison with ANCOM-BC2; its other answer to that, site as a
## fixed effect, cannot be used when the variable is the same within a site.
## One row per taxon, model and contrast; the abundance effect is in log2.
run_maaslin3 <- function(input, variable, da) {
  variable_input <- da_variable_input(input, variable, da)
  if (is.null(variable_input)) return(NULL)
  meta <- variable_input$meta
  output_dir <- tempfile("maaslin3_")
  fit <- suppressMessages(maaslin3::maaslin3(
    input_data = as.data.frame(t(variable_input$counts)), input_metadata = meta, output = output_dir,
    formula = paste("~ x + reads +", da$random_effect),
    normalization = "TSS", transform = "LOG", max_significance = da$alpha,
    standardize = FALSE,            # x and reads are already standardised
    subtract_median = TRUE,
    min_prevalence = 0, min_abundance = 0, min_variance = 0, zero_threshold = 0,
    plot_summary_plot = FALSE, plot_associations = FALSE, cores = da$cores, verbosity = "WARN"))
  unlink(output_dir, recursive = TRUE)

  variable_name <- variable$variable
  variable_type <- variable$type
  rows <- list()
  for (model in c("abundance", "prevalence")) {
    results <- fit[[paste0("fit_data_", model)]]$results
    results <- results[results$metadata == "x", ]
    rows[[model]] <- tibble::tibble(
      variable = variable_name, type = variable_type, method = "maaslin3", model = model,
      contrast = contrast_name(results$value, meta), taxon_id = results$feature,
      effect = results$coef, se = results$stderr, p_value = results$pval_individual,
      robust = is.na(results$error),
      n_samples = nrow(meta), n_sites = dplyr::n_distinct(meta$site_id))
  }
  dplyr::bind_rows(rows) |>
    dplyr::mutate(q_value = stats::p.adjust(p_value, "BH"), .after = p_value)
}

## Both methods side by side: one row per variable, contrast and taxon, with
## the effect and adjusted p of ANCOM-BC2 and of the two MaAsLin 3 models, and
## `both_methods`: significant and robust in ANCOM-BC2, significant in the
## MaAsLin 3 abundance model, and the same direction.
summarise_da <- function(ancombc2_results, maaslin3_results, taxa, alpha) {
  keys <- c("variable", "type", "contrast", "taxon_id")
  ancombc2 <- ancombc2_results |>
    dplyr::select(dplyr::all_of(keys), n_samples, n_sites, ancombc2_effect = effect, ancombc2_q = q_value, ancombc2_robust = robust)
  abundance <- maaslin3_results[maaslin3_results$model == "abundance", ] |>
    dplyr::select(dplyr::all_of(keys), maaslin3_effect = effect, maaslin3_q = q_value, maaslin3_robust = robust)
  prevalence <- maaslin3_results[maaslin3_results$model == "prevalence", ] |>
    dplyr::select(dplyr::all_of(keys), maaslin3_prevalence_effect = effect, maaslin3_prevalence_q = q_value,
                  maaslin3_prevalence_robust = robust)
  combined <- ancombc2 |>
    dplyr::full_join(abundance, by = keys) |>
    dplyr::full_join(prevalence, by = keys)
  combined$ancombc2_significant <- !is.na(combined$ancombc2_q) & combined$ancombc2_q < alpha & combined$ancombc2_robust %in% c(TRUE, NA)
  combined$maaslin3_significant <- !is.na(combined$maaslin3_q) & combined$maaslin3_q < alpha & combined$maaslin3_robust %in% TRUE
  combined$both_methods <- combined$ancombc2_significant & combined$maaslin3_significant &
    sign(combined$ancombc2_effect) == sign(combined$maaslin3_effect)
  combined |>
    dplyr::left_join(taxa[, c("taxon_id", "taxon", "rank", "phylum", "family", "genus")], by = "taxon_id") |>
    dplyr::arrange(variable, contrast, dplyr::desc(both_methods), ancombc2_q)
}

## The number of taxa each method finds per variable and contrast, and the
## number both find.
count_da <- function(da_summary) {
  da_summary |>
    dplyr::summarise(taxa_tested = dplyr::n(), ancombc2 = sum(ancombc2_significant), maaslin3 = sum(maaslin3_significant),
                     both_methods = sum(both_methods), n_samples = dplyr::first(n_samples), n_sites = dplyr::first(n_sites),
                     .by = c(variable, type, contrast))
}

## Figure: one volcano per contrast of a variable: the ANCOM-BC2 effect (log2)
## against its adjusted p, the taxa both methods find in colour and the
## strongest of them named. One file per variable.
plot_da_volcano <- function(da_summary, variable_name, alpha, path) {
  data <- da_summary[da_summary$variable == variable_name & !is.na(da_summary$ancombc2_q), ]
  if (nrow(data) == 0) return(save_empty_figure(paste(variable_name, "was not tested: too few samples or sites per class"), path))
  data$found_by <- ifelse(data$both_methods, "both methods", ifelse(data$ancombc2_significant, "ANCOM-BC2 only", "not significant"))
  to_label <- data[data$both_methods, ] |>
    dplyr::slice_max(abs(ancombc2_effect), n = 8, by = contrast, with_ties = FALSE)
  plot <- ggplot2::ggplot(data, ggplot2::aes(ancombc2_effect, -log10(ancombc2_q), colour = found_by)) +
    ggplot2::geom_hline(yintercept = -log10(alpha), linetype = "dashed", colour = "grey50") +
    ggplot2::geom_point(size = 0.9, alpha = 0.8) +
    ggrepel::geom_text_repel(data = to_label, ggplot2::aes(label = taxon), size = 2.2, max.overlaps = 30, show.legend = FALSE) +
    ggplot2::facet_wrap(~contrast) +
    ggplot2::scale_colour_manual(values = c("both methods" = "#b2182b", "ANCOM-BC2 only" = "#f4a582", "not significant" = "grey75")) +
    ggplot2::labs(x = "log2 fold change (ANCOM-BC2)", y = "-log10 adjusted p", colour = NULL, title = variable_name) +
    theme_isd() +
    ggplot2::theme(legend.position = "bottom")
  n_panels <- dplyr::n_distinct(data$contrast)
  save_figure(plot, path, width = min(30, 10 + 6 * ceiling(sqrt(n_panels))), height = 8 + 5 * ceiling(n_panels / ceiling(sqrt(n_panels))))
}

## The volcano figures of all variables that were tested: one file per
## variable, results/plots/da_volcano_<variable>.png. Returns the paths.
plot_da_volcanoes <- function(da_summary, alpha, plot_dir) {
  paths <- c()
  for (variable_name in unique(da_summary$variable)) {
    paths <- c(paths, plot_da_volcano(da_summary, variable_name, alpha,
                                      file.path(plot_dir, paste0("da_volcano_", variable_name, ".png"))))
  }
  paths
}
