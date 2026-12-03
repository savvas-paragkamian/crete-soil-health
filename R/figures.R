## figures.R
##
## The figures and tables of the manuscript: the plots of the other topics
## written to manuscript/ under the manuscript's numbering. They do no
## analysis. Each figure is one plot for now; joining plots into panels is
## done when the text settles which results it shows.
##
##   fig_01_maps                     MEDALUS-R 2016-2025 with the samples
##   fig_02_isd_microbiome           phyla of the samples; figS_01: generalists and specialists
##   fig_03_community_stats          PERMANOVA across the map layers; figS_02: Kruskal-Wallis
##   fig_04_differential_abundance   volcano along the MEDALUS-R class; figS_03: the 2018 ESA class
##   fig_05_traits                   traits by MEDALUS-R class; figS_04: FAPROTAX functions
##   fig_06_networks                 the static network; figS_05: subnetworks by MEDALUS-R class
##   tab_01, tab_02, tabS_01, tabS_02   read tracking, taxonomic depth, data cube, differential abundance

## Write the manuscript figures and return their paths.
write_manuscript_figures <- function(samples, diversity, phyla_long, prevalence, permanova, kruskal, da_summary, da_counts,
                                     trait_means, trait_tests, function_means, function_tests, network_edges,
                                     network_nodes, subnetworks, raster_files, crete_file, config) {
  classes <- unlist(config$spatial$desertification_classes)
  medalus_file <- raster_files[basename(raster_files) == "02b_medalus.tif"]
  c(plot_desertification_map(medalus_file, "decade_2016_2025", "MEDALUS-R desertification susceptibility, 2016-2025",
                             crete_file, samples, config$spatial, out_manuscript("fig_01_maps.png")),
    plot_phyla(phyla_long, samples, out_manuscript("fig_02_isd_microbiome.png")),
    plot_prevalence(prevalence, out_manuscript("figS_01_prevalence.png")),
    plot_permanova(permanova, out_manuscript("fig_03_community_stats.png")),
    plot_kruskal(kruskal, out_manuscript("figS_02_kruskal.png")),
    plot_da_volcano(da_summary, "medalus_2016_2025", config$differential_abundance$alpha,
                    out_manuscript("fig_04_differential_abundance.png")),
    plot_da_volcano(da_summary, "esa_karamesouti", config$differential_abundance$alpha,
                    out_manuscript("figS_03_differential_abundance_esa.png")),
    plot_features_by_layer(trait_means, trait_tests, "medalus_2016_2025", out_manuscript("fig_05_traits.png"), class_order = classes),
    plot_features_by_layer(function_means, function_tests, "medalus_2016_2025", out_manuscript("figS_04_functions.png"), class_order = classes),
    plot_network(network_edges, network_nodes, out_manuscript("fig_06_networks.png")),
    plot_subnetwork_metrics(subnetworks, "medalus_2016_2025", out_manuscript("figS_05_subnetworks.png"), class_order = classes))
}

## Write the manuscript tables and return their paths. The differential
## abundance table holds the taxa both methods find.
write_manuscript_tables <- function(read_tracking, depth, cube, da_summary) {
  # reads at every step, summed over the samples, with the share of the raw pairs
  steps <- c("raw_pairs", "with_primers", "after_fastp", "merged", "non_chimeric", "bacteria_archaea_reads")
  step_totals <- colSums(read_tracking[, steps])
  tracking_summary <- tibble::tibble(step = steps, reads = step_totals, share_of_raw = step_totals / step_totals[["raw_pairs"]],
                                     samples = nrow(read_tracking), samples_kept = sum(read_tracking$kept))
  found_by_both <- da_summary[da_summary$both_methods, ]
  c(write_tsv_file(tracking_summary, out_manuscript("tab_01_read_tracking.tsv")),
    write_tsv_file(depth, out_manuscript("tab_02_taxonomic_depth.tsv")),
    write_tsv_file(cube, out_manuscript("tabS_01_data_cube.tsv")),
    write_tsv_file(found_by_both, out_manuscript("tabS_02_differential_abundance.tsv")))
}
