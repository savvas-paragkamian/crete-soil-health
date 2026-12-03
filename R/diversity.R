## diversity.R
##
## Diversity within a sample (alpha) and between samples (beta), on the
## normalised (SRS) tables: indices, distances, clusters of samples and the
## maps of the samples in few dimensions (PCoA, NMDS, UMAP) with their colours.

## Richness, Shannon index and Chao1 of the ASVs, and richness and Shannon of
## the taxa (lineages cut at genus), per sample.
alpha_diversity <- function(asv_srs, taxa_srs) {
  asv_estimates <- vegan::estimateR(asv_srs)
  tibble::tibble(
    sample_id = rownames(asv_srs),
    asv_richness = vegan::specnumber(asv_srs),
    asv_shannon = vegan::diversity(asv_srs, index = "shannon"),
    asv_chao1 = asv_estimates["S.chao1", ],
    taxa_richness = vegan::specnumber(taxa_srs),
    taxa_shannon = vegan::diversity(taxa_srs, index = "shannon")
  )
}

## Faith's phylogenetic diversity per sample: the summed branch length of the
## part of the tree that joins the ASVs of the sample. The tree of scripts/09
## holds only the ASVs found in several samples, so the ASVs outside it do
## not count; the last column says what share of the sample's reads they are.
## The tree has no root and needs none for this sum.
faith_diversity <- function(asv_srs, tree_file) {
  tree <- ape::read.tree(tree_file)
  asvs_in_tree <- intersect(colnames(asv_srs), tree$tip.label)
  tree <- ape::keep.tip(tree, asvs_in_tree)
  diversity <- picante::pd(asv_srs[, asvs_in_tree], tree, include.root = FALSE)
  tibble::tibble(sample_id = rownames(diversity), faith_pd = diversity$PD, asvs_in_tree = diversity$SR,
                 share_of_reads_in_tree = as.numeric(rowSums(asv_srs[, asvs_in_tree]) / rowSums(asv_srs)))
}

## Distances between samples on the taxa: Bray-Curtis on the reads, Jaccard on
## presence, the robust Aitchison distance (a log-ratio distance that takes
## zeros as missing), and Bray-Curtis on the shares after the correction for
## 16S copy number (community.R), to see whether a result depends on it.
## A named list of `dist` objects.
community_distances <- function(taxa_srs, copy_numbers) {
  aitchison <- vegan::vegdist(taxa_srs, method = "robust.aitchison")
  attr(aitchison, "Labels") <- rownames(taxa_srs)   # this method returns the distances without the sample names
  cells <- correct_copy_number(taxa_srs, copy_numbers)
  list(
    bray = vegan::vegdist(taxa_srs, method = "bray"),
    jaccard = vegan::vegdist(taxa_srs, method = "jaccard", binary = TRUE),
    aitchison = aitchison,
    bray_copy_corrected = vegan::vegdist(cells / rowSums(cells), method = "bray")
  )
}

## Clusters of samples: hierarchical clustering (complete linkage) of the
## Bray-Curtis distances, cut into `k` groups.
cluster_samples <- function(bray, k) {
  tree <- stats::hclust(bray)
  tibble::tibble(sample_id = tree$labels, cluster = as.character(stats::cutree(tree, k = k)))
}

## The samples in few dimensions from the Bray-Curtis distances: the first
## three PCoA axes with the share of variation each explains, and a
## two-dimensional NMDS with its stress.
ordinate_samples <- function(bray, nmds_trymax) {
  pcoa <- stats::cmdscale(bray, k = 3, eig = TRUE)
  explained <- pcoa$eig[1:3] / sum(pcoa$eig[pcoa$eig > 0])
  nmds <- vegan::metaMDS(bray, k = 2, trymax = nmds_trymax, trace = 0)
  tibble::tibble(
    sample_id = rownames(pcoa$points),
    pcoa1 = pcoa$points[, 1], pcoa2 = pcoa$points[, 2], pcoa3 = pcoa$points[, 3],
    pcoa1_explained = explained[1], pcoa2_explained = explained[2], pcoa3_explained = explained[3],
    nmds1 = nmds$points[, 1], nmds2 = nmds$points[, 2], nmds_stress = nmds$stress
  )
}

## UMAP of the samples from the Bray-Curtis distances, in two dimensions (for
## plots) and in three (for the colours below). UMAP keeps the neighbours of
## each sample together; `n_neighbors` and `min_dist` are those of the earlier
## analysis. One thread and a seed make the result repeatable.
embed_umap <- function(bray, umap) {
  two_dimensions <- uwot::umap(bray, n_neighbors = umap$n_neighbors, min_dist = umap$min_dist,
                               n_components = 2, n_threads = 1, seed = umap$seed)
  three_dimensions <- uwot::umap(bray, n_neighbors = umap$n_neighbors, min_dist = umap$min_dist,
                                 n_components = 3, n_threads = 1, seed = umap$seed)
  tibble::tibble(
    sample_id = labels(bray),
    umap1 = two_dimensions[, 1], umap2 = two_dimensions[, 2],
    umap3d_1 = three_dimensions[, 1], umap3d_2 = three_dimensions[, 2], umap3d_3 = three_dimensions[, 3]
  )
}

## A colour per sample that shows where it lies among the others: U-CIE fits
## the cloud of the samples in three dimensions into the CIELab colour space,
## so that samples with similar communities get similar colours. Done for the
## three PCoA axes and for the three-dimensional UMAP.
ucie_colours <- function(ordination, umap) {
  # the function wants three numeric columns with the sample ids as row names,
  # and returns the ids with their colours
  colour_of <- function(coordinates) {
    colours <- ucie::data2cielab(coordinates)
    colours[[2]][match(rownames(coordinates), colours[[1]])]
  }
  pcoa_axes <- as.data.frame(ordination[, c("pcoa1", "pcoa2", "pcoa3")])
  rownames(pcoa_axes) <- ordination$sample_id
  umap_axes <- as.data.frame(umap[, c("umap3d_1", "umap3d_2", "umap3d_3")])
  rownames(umap_axes) <- umap$sample_id
  tibble::tibble(sample_id = ordination$sample_id,
                 colour_pcoa = colour_of(pcoa_axes),
                 colour_umap = colour_of(umap_axes)[match(ordination$sample_id, umap$sample_id)])
}

## One table per sample with every diversity result: alpha indices, Faith's
## PD, the mean 16S copy number, cluster, ordination axes, UMAP and colours.
join_diversity <- function(alpha, faith, copy_number, clusters, ordination, umap, colours) {
  alpha |>
    dplyr::left_join(faith[, c("sample_id", "faith_pd")], by = "sample_id") |>
    dplyr::left_join(copy_number, by = "sample_id") |>
    dplyr::left_join(clusters, by = "sample_id") |>
    dplyr::left_join(ordination, by = "sample_id") |>
    dplyr::left_join(umap, by = "sample_id") |>
    dplyr::left_join(colours, by = "sample_id")
}

## Figure: the samples on the first two axes of PCoA, NMDS and UMAP, coloured
## by the classes of one layer of the sample table. With `class_order` (the
## desertification layers) the classes keep that order and their map colours.
plot_ordinations <- function(diversity, samples, layer, path, class_order = NULL) {
  data <- dplyr::left_join(diversity, samples[, c("sample_id", layer)], by = "sample_id")
  if (!is.null(class_order)) data[[layer]] <- factor(data[[layer]], levels = class_order)
  panels <- dplyr::bind_rows(
    tibble::tibble(method = "PCoA", axis1 = data$pcoa1, axis2 = data$pcoa2, class = data[[layer]]),
    tibble::tibble(method = "NMDS", axis1 = data$nmds1, axis2 = data$nmds2, class = data[[layer]]),
    tibble::tibble(method = "UMAP", axis1 = data$umap1, axis2 = data$umap2, class = data[[layer]])
  )
  panels$method <- factor(panels$method, levels = c("PCoA", "NMDS", "UMAP"))
  plot <- ggplot2::ggplot(panels, ggplot2::aes(axis1, axis2, colour = class)) +
    ggplot2::geom_point(size = 1.3, alpha = 0.85) +
    ggplot2::facet_wrap(~method, scales = "free") +
    ggplot2::labs(x = "axis 1", y = "axis 2", colour = layer) +
    theme_isd() +
    ggplot2::theme(legend.position = "bottom")
  if (!is.null(class_order)) plot <- plot + ggplot2::scale_colour_manual(values = desertification_colours)
  save_figure(plot, path, width = 26, height = 11)
}

## Figure: the alpha indices by the classes of one layer, the classes in
## `class_order` when it is given.
plot_alpha_by_layer <- function(diversity, samples, layer, path, class_order = NULL) {
  data <- dplyr::left_join(diversity, samples[, c("sample_id", layer)], by = "sample_id")
  if (!is.null(class_order)) data[[layer]] <- factor(data[[layer]], levels = class_order)
  long <- tidyr::pivot_longer(data[, c(layer, "asv_richness", "asv_shannon", "faith_pd", "taxa_richness")],
                              -dplyr::all_of(layer), names_to = "index", values_to = "value")
  names(long)[1] <- "class"
  long <- long[!is.na(long$class), ]
  plot <- ggplot2::ggplot(long, ggplot2::aes(class, value)) +
    ggplot2::geom_boxplot(outlier.shape = NA, fill = "grey92") +
    ggplot2::geom_jitter(width = 0.15, size = 0.6, alpha = 0.6) +
    ggplot2::facet_wrap(~index, scales = "free_y", nrow = 1) +
    ggplot2::labs(x = layer, y = NULL) +
    theme_isd() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  save_figure(plot, path, width = 28, height = 12)
}
