## _targets.R
##
## Part 3 of the pipeline: all statistics, ecology and figures of the Crete
## soil microbiome. Run with targets::tar_make() from the repository root
## (scripts/run_targets.sbatch does). Only what is outdated is run again.
##
## The pipeline reads config.yml, data/metadata/ and the files the scripts
## wrote to results/ (stages 02 and 05 to 10); it never goes online. Each
## target calls one function of R/, named after its topic:
##
##   samples      ENA attributes with every spatial layer          R/samples.R
##   community    count tables, SRS normalisation, 16S copy number R/community.R
##   taxonomy     depth, phyla, generalists and specialists        R/taxonomy.R
##   diversity    alpha, beta, clusters, PCoA, NMDS, UMAP, U-CIE   R/diversity.R
##   tests        Kruskal-Wallis, PERMANOVA across map layers      R/tests.R
##   functions    FAPROTAX functions and metaTraits traits         R/functions_traits.R
##   da           ANCOM-BC2 and MaAsLin 3                          R/differential_abundance.R
##   network      static network, sample-specific subnetworks      R/network.R
##   maps         data cube, maps of layers and samples            R/maps.R
##   manuscript   the figures and tables of the manuscript         R/figures.R
##
## Tables go to results/tables/, figures to results/plots/, both named by
## topic; the manuscript's figures and tables go to manuscript/.

library(targets)

config <- yaml::read_yaml("config.yml")
statistics <- config$statistics
da <- config$differential_abundance
networks <- config$networks

tar_option_set(
  packages = c("dplyr", "tidyr", "readr", "tibble", "ggplot2"),
  format = "rds",
  seed = statistics$seed
)
options(rgl.useNULL = TRUE)   # the colour package loads rgl, which must not open a window
tar_source("R")

list(
  # --- inputs: the files of the scripts ---------------------------------------
  tar_target(attributes_file, config$samples$attributes, format = "file"),
  tar_target(crete_file, "results/objects/02a_crete.gpkg", format = "file"),
  tar_target(clc_file, "results/objects/02a_clc.gpkg", format = "file"),
  tar_target(protected_file, "results/objects/02a_protected_areas.gpkg", format = "file"),
  tar_target(geology_file, "results/objects/02a_geology.gpkg", format = "file"),
  tar_target(raster_files, list.files("results/objects", "^02b_.*\\.tif$", full.names = TRUE), format = "file"),
  tar_target(soil_units_file, "results/tables/02b_hwsd2_soil_units.tsv", format = "file"),
  tar_target(hilda_names_file, "results/tables/02b_hilda_change_names.tsv", format = "file"),
  tar_target(asv_counts_file, "results/tables/05_asv_counts.tsv", format = "file"),
  tar_target(asv_taxonomy_file, "results/tables/05_asv_taxonomy.tsv", format = "file"),
  tar_target(taxa_file, "results/tables/05_taxa.tsv", format = "file"),
  tar_target(taxa_counts_file, "results/tables/05_taxa_counts.tsv", format = "file"),
  tar_target(read_tracking_file, "results/tables/05_read_tracking.tsv", format = "file"),
  tar_target(faprotax_file, "results/tables/06_faprotax_functions.tsv", format = "file"),
  tar_target(taxon_match_file, "results/tables/07_taxon_match.tsv", format = "file"),
  tar_target(taxon_traits_file, "results/tables/07_taxon_traits.tsv", format = "file"),
  tar_target(network_abundance_file, "results/tables/08a_network_abundance.tsv", format = "file"),
  tar_target(network_features_file, "results/tables/08a_network_features.tsv", format = "file"),
  tar_target(network_edgelist_file, "results/objects/08b_network.edgelist", format = "file"),
  tar_target(tree_file, "results/objects/09_asv_tree.nwk", format = "file"),
  tar_target(copy_numbers_file, "results/tables/10_taxon_copy_numbers.tsv", format = "file"),

  # --- samples: attributes and the value of every layer -------------------------
  tar_target(sample_attributes, read_samples(attributes_file)),
  tar_target(vector_values, annotate_vector_layers(sample_attributes, clc_file, protected_file, geology_file)),
  tar_target(raster_long, raster_values(sample_attributes, raster_files, config$spatial$snap_max_m)),
  tar_target(samples, merge_sample_layers(sample_attributes, vector_values, raster_long, soil_units_file,
                                          hilda_names_file, config$spatial)),
  tar_target(sites, site_table(samples)),

  # --- community: counts and normalisation ----------------------------------------
  tar_target(read_tracking, readr::read_tsv(read_tracking_file, show_col_types = FALSE)),
  tar_target(asv_taxonomy, readr::read_tsv(asv_taxonomy_file, show_col_types = FALSE, guess_max = 100000)),
  tar_target(taxa, readr::read_tsv(taxa_file, show_col_types = FALSE)),
  tar_target(asv_srs, normalise_srs(read_count_matrix(asv_counts_file, kept_samples(read_tracking)),
                                    config$normalisation$depth, config$normalisation$seed)),
  tar_target(taxa_srs, sum_by_taxon(asv_srs, asv_taxonomy)),
  tar_target(copy_numbers, readr::read_tsv(copy_numbers_file, show_col_types = FALSE)),
  tar_target(copy_number_samples, community_copy_number(taxa_srs, copy_numbers)),

  # --- taxonomy -------------------------------------------------------------------
  tar_target(depth, taxonomic_depth(asv_srs, asv_taxonomy)),
  tar_target(phyla, phyla_summary(taxa_srs, taxa, asv_taxonomy)),
  tar_target(phyla_long, phyla_per_sample(taxa_srs, taxa)),
  tar_target(phyla_corrected, phyla_copy_corrected(taxa_srs, taxa, copy_numbers)),
  tar_target(phyla_long_corrected, phyla_per_sample(correct_copy_number(taxa_srs, copy_numbers), taxa)),
  tar_target(prevalence, taxa_prevalence(taxa_srs, taxa, config$prevalence)),

  # --- diversity ------------------------------------------------------------------
  tar_target(alpha, alpha_diversity(asv_srs, taxa_srs)),
  tar_target(faith, faith_diversity(asv_srs, tree_file)),
  tar_target(distances, community_distances(taxa_srs, copy_numbers)),
  tar_target(clusters, cluster_samples(distances$bray, config$diversity$hclust_k)),
  tar_target(ordination, ordinate_samples(distances$bray, config$diversity$nmds_trymax)),
  tar_target(umap, embed_umap(distances$bray, config$umap)),
  tar_target(colours, ucie_colours(ordination, umap)),
  tar_target(diversity, join_diversity(alpha, faith, copy_number_samples, clusters, ordination, umap, colours)),

  # --- tests across the map layers, on samples and on sites ----------------------------
  tar_target(kruskal_samples, test_kruskal(diversity, samples, unlist(statistics$alpha_metrics),
                                           unlist(statistics$categorical_layers), statistics$min_class_n, "sample")),
  tar_target(kruskal_sites, test_kruskal(site_metrics(diversity, samples), sites, unlist(statistics$alpha_metrics),
                                         unlist(statistics$categorical_layers), statistics$min_class_n, "site")),
  tar_target(kruskal, dplyr::bind_rows(kruskal_samples, kruskal_sites)),
  tar_target(site_distances, community_distances(site_matrix(taxa_srs, samples), copy_numbers)),
  tar_target(distance_name, c("bray", "jaccard", "aitchison", "bray_copy_corrected")),
  tar_target(permanova_samples, test_permanova(distances[[distance_name]], distance_name, samples,
                                               unlist(statistics$categorical_layers), unlist(statistics$numeric_layers),
                                               statistics$min_class_n, statistics$permutations, "sample"),
             pattern = map(distance_name)),
  tar_target(permanova_sites, test_permanova(site_distances[[distance_name]], distance_name, sites,
                                             unlist(statistics$categorical_layers), unlist(statistics$numeric_layers),
                                             statistics$min_class_n, statistics$permutations, "site"),
             pattern = map(distance_name)),
  tar_target(permanova, dplyr::bind_rows(permanova_samples, permanova_sites)),
  tar_target(correlations, correlate_numeric(dplyr::left_join(diversity, samples, by = "sample_id"),
                                             c("asv_richness", "asv_shannon", "faith_pd", "mean_copy_number", unlist(statistics$numeric_layers)))),

  # --- functions (FAPROTAX 2) and traits (metaTraits) ---------------------------------
  tar_target(functions, faprotax_matrix(faprotax_file)),
  tar_target(function_tests, dplyr::bind_rows(
    test_features_by_layer(functions, samples, unlist(statistics$categorical_layers), statistics$min_class_n, "sample"),
    test_features_by_layer(functions, samples, unlist(statistics$categorical_layers), statistics$min_class_n, "site"))),
  tar_target(function_means, feature_means_by_class(functions, samples, unlist(statistics$categorical_layers), statistics$min_class_n)),
  tar_target(sample_traits, community_traits(taxa_srs, taxon_traits_file)),
  tar_target(trait_coverage, trait_match_coverage(taxa_srs, taxon_match_file)),
  tar_target(traits, trait_matrix(sample_traits, config$metatraits$min_read_coverage)),
  tar_target(trait_tests, dplyr::bind_rows(
    test_features_by_layer(traits, samples, unlist(statistics$categorical_layers), statistics$min_class_n, "sample"),
    test_features_by_layer(traits, samples, unlist(statistics$categorical_layers), statistics$min_class_n, "site"))),
  tar_target(trait_means, feature_means_by_class(traits, samples, unlist(statistics$categorical_layers), statistics$min_class_n)),

  # --- differential abundance: one branch per variable and method ----------------------
  tar_target(da_data, da_input(taxa_counts_file, read_tracking, samples, da)),
  tar_target(da_variable, da$variables, iteration = "list"),
  tar_target(da_ancombc2, run_ancombc2(da_data, da_variable, da), pattern = map(da_variable)),
  tar_target(da_maaslin3, run_maaslin3(da_data, da_variable, da), pattern = map(da_variable)),
  tar_target(da_summary, summarise_da(da_ancombc2, da_maaslin3, taxa, da$alpha)),
  tar_target(da_counts, count_da(da_summary)),

  # --- network: the static network and the subnetworks of every grouping ----------------
  tar_target(network_features, readr::read_tsv(network_features_file, show_col_types = FALSE)),
  tar_target(network_abundance, read_network_abundance(network_abundance_file)),
  tar_target(network_edges, read_network_edges(network_edgelist_file, network_features)),
  tar_target(network_nodes, describe_nodes(network_edges, network_features)),
  tar_target(network_summary, describe_network(network_edges, network_features)),
  tar_target(network_grouping, unlist(networks$groupings)),
  tar_target(subnetworks, subnetwork_metrics(network_abundance, network_edges, network_features, samples,
                                             network_grouping, networks$subnetworks),
             pattern = map(network_grouping)),
  tar_target(subnetwork_edges, subnetwork_edge_classes(network_abundance, network_edges, samples, network_grouping,
                                                       networks$subnetworks, networks$edge_classes),
             pattern = map(network_grouping)),

  # --- maps: areas of the classes and the data cube -------------------------------------
  tar_target(areas, layer_areas(crete_file, clc_file, protected_file, geology_file, raster_files, soil_units_file,
                                hilda_names_file, config$spatial)),
  tar_target(cube, data_cube(areas, samples, diversity)),

  # --- tables -----------------------------------------------------------------------------
  tar_target(file_samples, write_tsv_file(samples, out_table("samples_annotated.tsv")), format = "file"),
  tar_target(file_snap, write_tsv_file(raster_long, out_table("samples_raster_values.tsv")), format = "file"),
  tar_target(file_depth, write_tsv_file(depth, out_table("taxonomy_depth.tsv")), format = "file"),
  tar_target(file_phyla, write_tsv_file(phyla, out_table("taxonomy_phyla.tsv")), format = "file"),
  tar_target(file_prevalence, write_tsv_file(prevalence, out_table("taxonomy_prevalence.tsv")), format = "file"),
  tar_target(file_phyla_corrected, write_tsv_file(phyla_corrected, out_table("taxonomy_phyla_copy_corrected.tsv")), format = "file"),
  tar_target(file_diversity, write_tsv_file(diversity, out_table("diversity_samples.tsv")), format = "file"),
  tar_target(file_kruskal, write_tsv_file(kruskal, out_table("tests_kruskal.tsv")), format = "file"),
  tar_target(file_permanova, write_tsv_file(permanova, out_table("tests_permanova.tsv")), format = "file"),
  tar_target(file_correlations, write_tsv_file(correlations, out_table("tests_spearman.tsv")), format = "file"),
  tar_target(file_function_tests, write_tsv_file(function_tests, out_table("functions_tests.tsv")), format = "file"),
  tar_target(file_function_means, write_tsv_file(function_means, out_table("functions_class_means.tsv")), format = "file"),
  tar_target(file_sample_traits, write_tsv_file(sample_traits, out_table("traits_samples.tsv")), format = "file"),
  tar_target(file_trait_coverage, write_tsv_file(trait_coverage, out_table("traits_match_coverage.tsv")), format = "file"),
  tar_target(file_trait_tests, write_tsv_file(trait_tests, out_table("traits_tests.tsv")), format = "file"),
  tar_target(file_trait_means, write_tsv_file(trait_means, out_table("traits_class_means.tsv")), format = "file"),
  tar_target(file_da_ancombc2, write_tsv_file(da_ancombc2, out_table("da_ancombc2.tsv")), format = "file"),
  tar_target(file_da_maaslin3, write_tsv_file(da_maaslin3, out_table("da_maaslin3.tsv")), format = "file"),
  tar_target(file_da_summary, write_tsv_file(da_summary, out_table("da_summary.tsv")), format = "file"),
  tar_target(file_da_counts, write_tsv_file(da_counts, out_table("da_counts.tsv")), format = "file"),
  tar_target(file_network_nodes, write_tsv_file(network_nodes, out_table("network_nodes.tsv")), format = "file"),
  tar_target(file_network_edges, write_tsv_file(network_edges, out_table("network_edges.tsv")), format = "file"),
  tar_target(file_network_summary, write_tsv_file(network_summary, out_table("network_summary.tsv")), format = "file"),
  tar_target(file_subnetworks, write_tsv_file(subnetworks, out_table("network_subnetwork_metrics.tsv")), format = "file"),
  tar_target(file_subnetwork_edges, write_tsv_file(subnetwork_edges, out_table("network_edge_classes.tsv")), format = "file"),
  tar_target(file_areas, write_tsv_file(areas, out_table("maps_layer_areas.tsv")), format = "file"),
  tar_target(file_cube, write_tsv_file(cube, out_table("maps_data_cube.tsv")), format = "file"),

  # --- figures ----------------------------------------------------------------------------
  tar_target(fig_phyla, plot_phyla(phyla_long, samples, out_plot("taxonomy_phyla.png")), format = "file"),
  tar_target(fig_prevalence, plot_prevalence(prevalence, out_plot("taxonomy_prevalence.png")), format = "file"),
  tar_target(fig_phyla_corrected, plot_phyla(phyla_long_corrected, samples, out_plot("taxonomy_phyla_copy_corrected.png")), format = "file"),
  tar_target(fig_permanova, plot_permanova(permanova, out_plot("tests_permanova.png")), format = "file"),
  tar_target(fig_kruskal, plot_kruskal(kruskal, out_plot("tests_kruskal.png")), format = "file"),
  tar_target(figure_layer, unlist(statistics$figure_layers)),
  tar_target(fig_ordinations, plot_ordinations(diversity, samples, figure_layer,
                                               out_plot(paste0("diversity_ordinations_", figure_layer, ".png")),
                                               class_order = layer_class_order(figure_layer, config$spatial)),
             pattern = map(figure_layer), format = "file"),
  tar_target(fig_alpha, plot_alpha_by_layer(diversity, samples, figure_layer,
                                            out_plot(paste0("diversity_alpha_", figure_layer, ".png")),
                                            class_order = layer_class_order(figure_layer, config$spatial)),
             pattern = map(figure_layer), format = "file"),
  tar_target(fig_functions, plot_features_by_layer(function_means, function_tests, figure_layer,
                                                   out_plot(paste0("functions_", figure_layer, ".png")),
                                                   class_order = layer_class_order(figure_layer, config$spatial)),
             pattern = map(figure_layer), format = "file"),
  tar_target(fig_traits, plot_features_by_layer(trait_means, trait_tests, figure_layer,
                                                out_plot(paste0("traits_", figure_layer, ".png")),
                                                class_order = layer_class_order(figure_layer, config$spatial)),
             pattern = map(figure_layer), format = "file"),
  tar_target(fig_da_volcanoes, plot_da_volcanoes(da_summary, da$alpha, "results/plots"), format = "file"),
  tar_target(fig_network, plot_network(network_edges, network_nodes, out_plot("network_static.png")), format = "file"),
  tar_target(fig_subnetworks, plot_subnetwork_metrics(subnetworks, network_grouping,
                                                      out_plot(paste0("network_subnetworks_", network_grouping, ".png")),
                                                      class_order = layer_class_order(network_grouping, config$spatial)),
             pattern = map(network_grouping), format = "file"),
  tar_target(fig_desertification_maps, plot_desertification_maps(raster_files, crete_file, samples, config$spatial, "results/plots"),
             format = "file"),
  tar_target(fig_sample_maps, plot_sample_maps(samples, diversity, crete_file, "results/plots"), format = "file"),

  # --- manuscript: figures and tables ---------------------------------------------------------
  tar_target(manuscript_figures, write_manuscript_figures(
    samples, diversity, phyla_long, prevalence, permanova, kruskal, da_summary, da_counts, trait_means, trait_tests,
    function_means, function_tests, network_edges, network_nodes, subnetworks, raster_files, crete_file, config),
    format = "file"),
  tar_target(manuscript_tables, write_manuscript_tables(read_tracking, depth, cube, da_summary), format = "file")
)
