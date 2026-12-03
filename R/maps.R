## maps.R
##
## The map layers themselves: how much of Crete each class of each layer
## covers and how the samples spread over the classes (the "data cube" table
## of the manuscript), and the maps of the layers and of the samples.
## The layers are the cuts of scripts/02a and 02b.

## The area of every class of one raster layer on the island, in km2. The
## raster is masked with the island's outline; the area of a cell is computed
## on the ellipsoid, so the grid's projection does not matter. `class_names`
## turns the stored value into the class name (a named vector, names = values);
## without it the values themselves are the classes.
raster_class_areas <- function(layer, crete, layer_name, class_names = NULL) {
  crete_in_layer <- terra::project(crete, terra::crs(layer))
  on_island <- terra::mask(terra::crop(layer, crete_in_layer), crete_in_layer)
  cell_km2 <- terra::cellSize(on_island, unit = "km")
  areas <- terra::zonal(cell_km2, on_island, fun = "sum", na.rm = TRUE)
  names(areas) <- c("value", "area_km2")
  class <- if (is.null(class_names)) as.character(areas$value) else class_names[as.character(areas$value)]
  tibble::tibble(layer = layer_name, class = class, area_km2 = areas$area_km2)
}

## The area of every class of every class layer on Crete: the polygon layers
## (land cover, protected areas, geology) and the raster layers (aridity
## class, both desertification products in all their periods, soil, land use
## change, erosion, elevation bins). One row per layer and class, with the
## share of the island.
layer_areas <- function(crete_file, clc_file, protected_file, geology_file, raster_files, soil_units_file,
                        hilda_names_file, spatial) {
  crete_sf <- sf::st_read(crete_file, quiet = TRUE)
  crete <- terra::vect(crete_sf)
  # Polygon areas are measured on the Greek Grid, in metres.
  crete_metric <- sf::st_transform(crete_sf, spatial$crs_metric)
  island_km2 <- as.numeric(sf::st_area(crete_metric)) / 1e6
  raster_file <- function(name) raster_files[basename(raster_files) == paste0("02b_", name, ".tif")]
  rows <- list()

  # Polygon layers: the area of the polygons of each class.
  clc <- sf::st_transform(sf::st_read(clc_file, quiet = TRUE), spatial$crs_metric)
  clc$area_km2 <- as.numeric(sf::st_area(clc)) / 1e6
  for (level in c("LABEL1", "LABEL2", "LABEL3")) {
    areas <- stats::aggregate(clc$area_km2, list(class = clc[[level]]), sum)
    rows[[level]] <- tibble::tibble(layer = paste0("clc_", tolower(level)), class = areas$class, area_km2 = areas$x)
  }
  geology <- sf::st_transform(sf::st_read(geology_file, quiet = TRUE), spatial$crs_metric)
  geology_areas <- stats::aggregate(as.numeric(sf::st_area(geology)) / 1e6, list(class = geology$geology_na), sum)
  rows$geology <- tibble::tibble(layer = "geology_unit", class = geology_areas$class, area_km2 = geology_areas$x)
  # Protected areas overlap: the area of each designation is that of its union, on the island.
  protected <- sf::st_make_valid(sf::st_transform(sf::st_read(protected_file, quiet = TRUE), spatial$crs_metric))
  for (designation in unique(protected$designation)) {
    union <- sf::st_intersection(sf::st_union(protected[protected$designation == designation, ]), sf::st_geometry(crete_metric))
    rows[[designation]] <- tibble::tibble(layer = "protected_area", class = designation, area_km2 = sum(as.numeric(sf::st_area(union))) / 1e6)
  }

  # Raster layers.
  desertification <- stats::setNames(unlist(spatial$desertification_classes), seq_along(spatial$desertification_classes))
  esa <- terra::rast(raster_file("esa_karamesouti"))
  for (period in names(esa)) rows[[period]] <- raster_class_areas(esa[[period]], crete, paste0("esa_karamesouti_", period), desertification)
  medalus <- terra::rast(raster_file("medalus"))
  for (decade in names(medalus)) rows[[decade]] <- raster_class_areas(medalus[[decade]], crete, sub("decade", "medalus", decade), desertification)

  aridity <- terra::classify(terra::rast(raster_file("aridity_index")), unlist(spatial$aridity_class_limits))
  aridity_names <- stats::setNames(unlist(spatial$aridity_class_names), seq_along(spatial$aridity_class_names) - 1)
  rows$aridity <- raster_class_areas(aridity, crete, "aridity_class", aridity_names)

  soil_units <- readr::read_tsv(soil_units_file, show_col_types = FALSE)
  soil <- raster_class_areas(terra::rast(raster_file("hwsd2")), crete, "hwsd2_soil", stats::setNames(soil_units$wrb_name, soil_units$hwsd2_unit))
  rows$soil <- dplyr::summarise(soil, area_km2 = sum(area_km2), .by = c(layer, class))   # several units share a soil

  hilda_names <- readr::read_tsv(hilda_names_file, show_col_types = FALSE)
  rows$hilda <- raster_class_areas(terra::rast(raster_file("hilda_change")), crete, "hilda_name",
                                   stats::setNames(hilda_names$hilda_name, hilda_names$hilda_id))
  g2_names <- sapply(spatial$g2_classes, function(g2_class) g2_class$class)
  rows$g2 <- raster_class_areas(terra::rast(raster_file("g2_erosion")), crete, "g2_erosion", stats::setNames(g2_names, seq_along(g2_names)))

  # Elevation in bins: the 25 m grid is first averaged to 250 m, enough for areas.
  elevation <- terra::aggregate(terra::rast(raster_file("elevation")), fact = 10, fun = "mean", na.rm = TRUE)
  bin_limits <- seq(0, 2600, by = spatial$elevation_bin_m)
  elevation_bins <- terra::classify(elevation, bin_limits, include.lowest = TRUE)
  bin_names <- stats::setNames(levels(cut(1, bin_limits, dig.lab = 5, include.lowest = TRUE)), seq_along(bin_limits[-1]) - 1)
  rows$elevation <- raster_class_areas(elevation_bins, crete, "elevation_bin", bin_names)

  dplyr::bind_rows(rows) |>
    dplyr::filter(!is.na(class)) |>
    dplyr::mutate(share_of_island = area_km2 / island_km2)
}

## The data cube: for every class of every layer its area, and the samples and
## sites in it with their mean ASV richness and Shannon index. Classes without
## samples stay in the table: they show what the sampling missed.
data_cube <- function(areas, samples, diversity) {
  sample_values <- dplyr::left_join(samples, diversity[, c("sample_id", "asv_richness", "asv_shannon")], by = "sample_id")
  sample_values$protected_area <- NULL
  rows <- list()
  for (layer in setdiff(unique(areas$layer), "protected_area")) {
    if (!layer %in% names(sample_values)) next
    rows[[layer]] <- sample_values |>
      dplyr::summarise(samples = dplyr::n(), sites = dplyr::n_distinct(site_id),
                       samples_sequenced = sum(!is.na(asv_richness)),
                       mean_asv_richness = mean(asv_richness, na.rm = TRUE),
                       mean_asv_shannon = mean(asv_shannon, na.rm = TRUE),
                       .by = dplyr::all_of(layer)) |>
      dplyr::rename(class = dplyr::all_of(layer)) |>
      dplyr::mutate(layer = layer, class = as.character(class))
  }
  # Protected areas: a sample can be in several designations.
  for (designation in c("spa", "sac", "wildlife_refuge")) {
    inside <- sample_values[sample_values[[designation]], ]
    rows[[designation]] <- tibble::tibble(
      layer = "protected_area", class = ifelse(designation == "wildlife_refuge", designation, toupper(designation)),
      samples = nrow(inside), sites = dplyr::n_distinct(inside$site_id), samples_sequenced = sum(!is.na(inside$asv_richness)),
      mean_asv_richness = mean(inside$asv_richness, na.rm = TRUE), mean_asv_shannon = mean(inside$asv_shannon, na.rm = TRUE))
  }
  areas |>
    dplyr::left_join(dplyr::bind_rows(rows), by = c("layer", "class")) |>
    dplyr::mutate(dplyr::across(c(samples, sites, samples_sequenced), \(count) dplyr::coalesce(count, 0L))) |>
    dplyr::arrange(layer, dplyr::desc(area_km2))
}

## Figure: one desertification layer (a period of Karamesouti et al. 2018 or a
## decade of MEDALUS-R) with the samples on top. `layer_name` is the name of
## the layer inside the cut.
plot_desertification_map <- function(raster_file, layer_name, title, crete_file, samples, spatial, path) {
  crete <- sf::st_read(crete_file, quiet = TRUE)
  layer <- terra::project(terra::rast(raster_file)[[layer_name]], "EPSG:4326", method = "near")
  layer <- terra::mask(layer, terra::vect(crete))
  cells <- terra::as.data.frame(layer, xy = TRUE, na.rm = TRUE)
  names(cells)[3] <- "value"
  class_names <- unlist(spatial$desertification_classes)
  cells$class <- factor(class_names[cells$value], levels = class_names)
  plot <- ggplot2::ggplot() +
    ggplot2::geom_tile(data = cells, ggplot2::aes(x, y, fill = class), show.legend = TRUE) +
    ggplot2::geom_sf(data = crete, fill = NA, colour = "grey30", linewidth = 0.2) +
    ggplot2::geom_point(data = samples, ggplot2::aes(longitude, latitude), size = 0.6, shape = 21, fill = "white", colour = "black", stroke = 0.3) +
    ggplot2::scale_fill_manual(values = desertification_colours, drop = FALSE, name = NULL) +
    ggplot2::labs(x = NULL, y = NULL, title = title) +
    theme_isd()
  save_figure(plot, path, width = 22, height = 9)
}

## Figure: the samples on the island, coloured by one column of a table:
## classes (cluster, land cover) or a number (richness, a trait, a function).
## With `colours_are_values` the column already holds colours (U-CIE).
plot_sample_map <- function(samples, values, column, title, crete_file, path, colours_are_values = FALSE) {
  crete <- sf::st_read(crete_file, quiet = TRUE)
  data <- dplyr::inner_join(samples[, c("sample_id", "longitude", "latitude")], values[, c("sample_id", column)], by = "sample_id")
  names(data)[4] <- "value"
  plot <- ggplot2::ggplot() +
    ggplot2::geom_sf(data = crete, fill = "grey95", colour = "grey50", linewidth = 0.2) +
    ggplot2::labs(x = NULL, y = NULL, title = title) +
    theme_isd()
  if (colours_are_values) {
    plot <- plot + ggplot2::geom_point(data = data, ggplot2::aes(longitude, latitude, colour = value), size = 1.6) +
      ggplot2::scale_colour_identity()
  } else if (is.numeric(data$value)) {
    plot <- plot + ggplot2::geom_point(data = data, ggplot2::aes(longitude, latitude, colour = value), size = 1.6) +
      ggplot2::scale_colour_viridis_c(name = NULL)
  } else {
    plot <- plot + ggplot2::geom_point(data = data, ggplot2::aes(longitude, latitude, colour = value), size = 1.6) +
      ggplot2::labs(colour = NULL)
  }
  save_figure(plot, path, width = 22, height = 9)
}

## The maps of both desertification products with the samples: the three
## periods of Karamesouti et al. 2018 and the three decades of MEDALUS-R, one
## file each, results/plots/maps_<layer>.png. Returns the paths.
plot_desertification_maps <- function(raster_files, crete_file, samples, spatial, plot_dir) {
  esa_file <- raster_files[basename(raster_files) == "02b_esa_karamesouti.tif"]
  medalus_file <- raster_files[basename(raster_files) == "02b_medalus.tif"]
  paths <- c()
  for (period in names(terra::rast(esa_file))) {
    paths <- c(paths, plot_desertification_map(esa_file, period, paste("Environmentally Sensitive Areas, Karamesouti et al. 2018,", period),
                                               crete_file, samples, spatial, file.path(plot_dir, paste0("maps_esa_karamesouti_", period, ".png"))))
  }
  for (decade in names(terra::rast(medalus_file))) {
    years <- gsub("_", "-", sub("decade_", "", decade))
    paths <- c(paths, plot_desertification_map(medalus_file, decade, paste("MEDALUS-R desertification susceptibility,", years),
                                               crete_file, samples, spatial, file.path(plot_dir, paste0("maps_medalus_", sub("decade_", "", decade), ".png"))))
  }
  paths
}

## The maps of the samples by what was found in them: the cluster of the
## community, its U-CIE colours (PCoA and UMAP), ASV richness and Faith's PD.
## One file each, results/plots/maps_samples_<what>.png. Returns the paths.
plot_sample_maps <- function(samples, diversity, crete_file, plot_dir) {
  c(plot_sample_map(samples, diversity, "cluster", "Clusters of the communities (Bray-Curtis)", crete_file,
                    file.path(plot_dir, "maps_samples_cluster.png")),
    plot_sample_map(samples, diversity, "colour_pcoa", "Community composition as colour (U-CIE on PCoA)", crete_file,
                    file.path(plot_dir, "maps_samples_colour_pcoa.png"), colours_are_values = TRUE),
    plot_sample_map(samples, diversity, "colour_umap", "Community composition as colour (U-CIE on UMAP)", crete_file,
                    file.path(plot_dir, "maps_samples_colour_umap.png"), colours_are_values = TRUE),
    plot_sample_map(samples, diversity, "asv_richness", "ASV richness", crete_file,
                    file.path(plot_dir, "maps_samples_asv_richness.png")),
    plot_sample_map(samples, diversity, "faith_pd", "Faith's phylogenetic diversity", crete_file,
                    file.path(plot_dir, "maps_samples_faith_pd.png")))
}
