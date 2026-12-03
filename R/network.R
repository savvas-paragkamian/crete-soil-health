## network.R
##
## The co-occurrence network of the taxa that scripts/08b inferred with
## FlashWeave (the "static" network of all samples), described as a whole and
## node by node, and the sample-specific subnetworks after Deutschmann et al.
## 2024: for the samples of each class of a map layer, the part of the static
## network that is present there. Follows the TREC analysis.

## The edge list FlashWeave saved: source, target, weight, with an edge id.
## Its first lines are comments. Every node must be a feature of the table
## the network was inferred from.
read_network_edges <- function(edgelist_file, features) {
  edges <- readr::read_tsv(edgelist_file, comment = "#", col_names = c("source", "target", "weight"), col_types = "ccd")
  unknown <- setdiff(c(edges$source, edges$target), features$taxon_id)
  if (length(unknown) > 0) stop(edgelist_file, ": nodes that are not features: ", paste(utils::head(unknown, 3), collapse = ", "))
  dplyr::mutate(edges, edge_id = sprintf("e%06d", dplyr::row_number()), .before = 1)
}

## The network as an igraph graph: undirected, nodes named by taxon id, the
## signed weight of an edge as the attribute `w` (not `weight`, which igraph
## would take as a length in path measures), edges in the order of `edges`.
network_graph <- function(edges) {
  graph <- igraph::graph_from_data_frame(edges[, c("source", "target")], directed = FALSE)
  igraph::E(graph)$w <- edges$weight
  graph
}

## Measures of a whole network (the static one or a subnetwork): nodes with
## an edge, edges, the share of the nodes in the largest connected piece,
## edge density, the share of positive edges, clustering (global
## transitivity), the mean shortest path, the mean degree, and whether
## connected nodes tend to have similar degree or the same phylum
## (assortativity). `phylum_of_node` is a named vector.
graph_metrics <- function(graph, phylum_of_node) {
  if (igraph::ecount(graph) == 0) {
    return(tibble::tibble(nodes = 0L, edges = 0L, largest_component = NA_real_, density = NA_real_, positive_share = NA_real_,
                          transitivity = NA_real_, mean_distance = NA_real_, mean_degree = NA_real_,
                          assortativity_degree = NA_real_, assortativity_phylum = NA_real_))
  }
  weights <- igraph::E(graph)$w
  phylum_number <- as.integer(factor(dplyr::coalesce(phylum_of_node[igraph::V(graph)$name], "unclassified")))
  tibble::tibble(
    nodes = igraph::vcount(graph), edges = igraph::ecount(graph),
    largest_component = max(igraph::components(graph)$csize) / igraph::vcount(graph),
    density = igraph::edge_density(graph),
    positive_share = mean(weights > 0),
    transitivity = igraph::transitivity(graph, type = "global"),
    mean_distance = igraph::mean_distance(graph, directed = FALSE, unconnected = TRUE),
    mean_degree = mean(igraph::degree(graph)),
    assortativity_degree = igraph::assortativity_degree(graph, directed = FALSE),
    assortativity_phylum = if (dplyr::n_distinct(phylum_number) > 1) igraph::assortativity_nominal(graph, phylum_number, directed = FALSE) else NA_real_
  )
}

## The nodes of the static network: degree, split into positive and negative
## edges, strength (the summed absolute weights), betweenness, closeness,
## local clustering, and the Louvain community on the absolute weights, with
## the names of the taxon. Sorted by degree: the first rows are the hubs.
describe_nodes <- function(edges, features) {
  graph <- network_graph(edges)
  weights <- igraph::E(graph)$w
  ends <- igraph::ends(graph, igraph::E(graph), names = TRUE)
  node_names <- igraph::V(graph)$name
  degree_in <- function(keep) as.integer(table(factor(c(ends[keep, 1], ends[keep, 2]), levels = node_names)))
  communities <- igraph::cluster_louvain(graph, weights = abs(weights))
  tibble::tibble(
    taxon_id = node_names, degree = igraph::degree(graph),
    degree_positive = degree_in(weights > 0), degree_negative = degree_in(weights < 0),
    strength = igraph::strength(graph, weights = abs(weights)),
    betweenness = igraph::betweenness(graph, directed = FALSE),
    closeness = igraph::closeness(graph),
    transitivity = igraph::transitivity(graph, type = "local"),
    community = as.integer(igraph::membership(communities))
  ) |>
    dplyr::left_join(features, by = "taxon_id") |>
    dplyr::arrange(dplyr::desc(degree))
}

## The measures of the static network, one row, with the number of taxa
## that went in and the modularity of its Louvain communities.
describe_network <- function(edges, features) {
  graph <- network_graph(edges)
  phylum_of_node <- stats::setNames(features$phylum, features$taxon_id)
  communities <- igraph::cluster_louvain(graph, weights = abs(igraph::E(graph)$w))
  graph_metrics(graph, phylum_of_node) |>
    dplyr::mutate(taxa_tested = nrow(features), modularity = igraph::modularity(communities), .before = 1)
}

## The subnetwork of every sample, for one grouping of the samples (a class
## column of the sample table). An edge of the static network is in a
## sample's subnetwork when both its taxa are in the sample and, among the
## samples of the sample's class, the two occur together often enough: the
## samples with both are more than `jaccard_min` of the samples with either.
## Returns `member`, a matrix of samples by edges (TRUE: in the subnetwork),
## and `classes`, one row per edge and class with the Jaccard index and the
## share of the class's subnetworks that hold the edge.
subnetwork_members <- function(abundance, edges, class_of_sample, classes, jaccard_min) {
  present <- abundance > 0
  both <- present[, edges$source, drop = FALSE] & present[, edges$target, drop = FALSE]
  member <- matrix(FALSE, nrow(present), nrow(edges), dimnames = list(rownames(present), edges$edge_id))
  class_rows <- list()
  for (class_name in classes) {
    in_class <- which(class_of_sample %in% class_name)
    together <- colSums(both[in_class, , drop = FALSE])
    occurrences <- colSums(present[in_class, , drop = FALSE])
    either <- occurrences[edges$source] + occurrences[edges$target] - together
    jaccard <- ifelse(either > 0, together / either, 0)
    kept <- jaccard > jaccard_min
    member[in_class, ] <- both[in_class, , drop = FALSE] & matrix(kept, length(in_class), nrow(edges), byrow = TRUE)
    class_rows[[class_name]] <- tibble::tibble(
      edge_id = edges$edge_id, class = class_name, samples = length(in_class), jaccard = as.numeric(jaccard),
      kept = as.logical(kept), prevalence = colMeans(member[in_class, , drop = FALSE]))
  }
  list(member = member, classes = dplyr::bind_rows(class_rows))
}

## The network table of scripts/08a as a matrix of samples by taxa.
read_network_abundance <- function(abundance_file) {
  table <- readr::read_tsv(abundance_file, show_col_types = FALSE)
  abundance <- as.matrix(table[, -1])
  rownames(abundance) <- table$sample_id
  abundance
}

## The classes of one grouping that have enough samples for subnetworks, and
## the class of every sample of the network table.
grouping_classes <- function(abundance, samples, grouping, min_group_samples) {
  class_of_sample <- samples[[grouping]][match(rownames(abundance), samples$sample_id)]
  class_sizes <- table(class_of_sample)
  list(class_of_sample = class_of_sample, classes = names(class_sizes)[class_sizes >= min_group_samples])
}

## The measures of every sample's subnetwork for one grouping: one row per
## sample with its class and the graph measures of its subnetwork.
subnetwork_metrics <- function(abundance, edges, features, samples, grouping, subnetworks) {
  groups <- grouping_classes(abundance, samples, grouping, subnetworks$min_group_samples)
  members <- subnetwork_members(abundance, edges, groups$class_of_sample, groups$classes, subnetworks$jaccard_min)
  phylum_of_node <- stats::setNames(features$phylum, features$taxon_id)
  static_graph <- network_graph(edges)
  rows <- list()
  for (sample_id in rownames(abundance)[groups$class_of_sample %in% groups$classes]) {
    sample_graph <- igraph::subgraph_from_edges(static_graph, which(members$member[sample_id, ]), delete.vertices = TRUE)
    rows[[sample_id]] <- graph_metrics(sample_graph, phylum_of_node) |>
      dplyr::mutate(grouping = grouping, sample_id = sample_id,
                    class = groups$class_of_sample[match(sample_id, rownames(abundance))], .before = 1)
  }
  dplyr::bind_rows(rows)
}

## The edges of the static network labelled across the classes of one
## grouping, by the share of each class's subnetworks that hold the edge
## (config.yml, networks, edge_classes): global, prevalent or low-frequency
## when the share is above that limit in every class; specific when the edge
## occurs in one class only; absent when in none; other otherwise.
## One row per edge.
subnetwork_edge_classes <- function(abundance, edges, samples, grouping, subnetworks, limits) {
  groups <- grouping_classes(abundance, samples, grouping, subnetworks$min_group_samples)
  members <- subnetwork_members(abundance, edges, groups$class_of_sample, groups$classes, subnetworks$jaccard_min)
  prevalence <- tidyr::pivot_wider(members$classes[, c("edge_id", "class", "prevalence")], names_from = class, values_from = prevalence)
  prevalence_matrix <- as.matrix(prevalence[, -1])
  in_every_class <- function(limit) rowSums(prevalence_matrix > limit) == ncol(prevalence_matrix)
  label <- rep("other", nrow(prevalence_matrix))
  label[rowSums(prevalence_matrix > 0) == 0] <- "absent"
  label[in_every_class(limits$low_frequency)] <- "low-frequency"
  label[in_every_class(limits$prevalent)] <- "prevalent"
  label[in_every_class(limits$global)] <- "global"
  in_one_class <- rowSums(prevalence_matrix > 0) == 1
  label[in_one_class] <- "specific"
  tibble::tibble(grouping = grouping, edge_id = prevalence$edge_id, label = label,
                 specific_class = ifelse(in_one_class, colnames(prevalence_matrix)[max.col(prevalence_matrix > 0, ties.method = "first")], NA_character_)) |>
    dplyr::left_join(edges, by = "edge_id")
}

## Figure: the static network, nodes coloured by phylum and sized by degree,
## positive edges grey and negative edges red.
plot_network <- function(edges, nodes, path) {
  graph <- network_graph(edges)
  layout <- igraph::layout_with_fr(graph)
  node_table <- tibble::tibble(taxon_id = igraph::V(graph)$name, x = layout[, 1], y = layout[, 2]) |>
    dplyr::left_join(nodes[, c("taxon_id", "phylum", "degree", "taxon")], by = "taxon_id")
  top_phyla <- names(sort(table(node_table$phylum), decreasing = TRUE))[1:min(10, dplyr::n_distinct(node_table$phylum))]
  node_table$phylum <- ifelse(node_table$phylum %in% top_phyla, node_table$phylum, "other")
  edge_table <- edges |>
    dplyr::mutate(x = node_table$x[match(source, node_table$taxon_id)], y = node_table$y[match(source, node_table$taxon_id)],
                  xend = node_table$x[match(target, node_table$taxon_id)], yend = node_table$y[match(target, node_table$taxon_id)],
                  sign = ifelse(weight > 0, "positive", "negative"))
  hubs <- dplyr::slice_max(node_table, degree, n = 15, with_ties = FALSE)
  plot <- ggplot2::ggplot() +
    ggplot2::geom_segment(data = edge_table, ggplot2::aes(x, y, xend = xend, yend = yend, colour = sign), linewidth = 0.15, alpha = 0.5) +
    ggplot2::scale_colour_manual(values = c(positive = "grey60", negative = "#d73027"), name = "edge") +
    ggplot2::geom_point(data = node_table, ggplot2::aes(x, y, fill = phylum, size = degree), shape = 21, colour = "grey20", stroke = 0.2) +
    ggrepel::geom_text_repel(data = hubs, ggplot2::aes(x, y, label = taxon), size = 2.3, max.overlaps = 30) +
    ggplot2::scale_fill_brewer(palette = "Paired", name = "phylum") +
    ggplot2::scale_size_continuous(range = c(0.8, 5)) +
    ggplot2::guides(fill = ggplot2::guide_legend(override.aes = list(size = 3))) +
    ggplot2::theme_void(base_size = 9)
  save_figure(plot, path, width = 26, height = 20)
}

## Figure: the measures of the samples' subnetworks by the classes of one grouping.
plot_subnetwork_metrics <- function(metrics, grouping_name, path, class_order = NULL) {
  data <- metrics[metrics$grouping == grouping_name, c("class", "nodes", "edges", "density", "positive_share", "transitivity", "mean_degree")]
  if (nrow(data) == 0) return(save_empty_figure(paste("no class of", grouping_name, "has enough samples for subnetworks"), path))
  long <- tidyr::pivot_longer(data, -class, names_to = "measure", values_to = "value")
  if (!is.null(class_order)) long$class <- factor(long$class, levels = class_order)
  plot <- ggplot2::ggplot(long, ggplot2::aes(class, value)) +
    ggplot2::geom_boxplot(outlier.shape = NA, fill = "grey92") +
    ggplot2::geom_jitter(width = 0.15, size = 0.5, alpha = 0.6) +
    ggplot2::facet_wrap(~measure, scales = "free_y", nrow = 2) +
    ggplot2::labs(x = grouping_name, y = NULL) +
    theme_isd() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  save_figure(plot, path, width = 24, height = 14)
}
