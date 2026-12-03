## samples.R
##
## The sample table: the ENA attributes of every run, and the value of every
## spatial layer at the position of the sample. The layers are the cuts to
## Crete that scripts/02a and 02b write to results/objects/.

## The ENA attributes as one row per sample. The long table has one row per
## sample and attribute; the sample id is the run accession (ERR...). The site
## and the location within it come from the source material identifier,
## isd_<route>_site_<n>_loc_<n>: two locations of a site are a few metres apart.
read_samples <- function(attributes_file) {
  # Rows have two to four fields (a link has no value, most attributes no
  # units), and a primer is written with inch marks, which are not quotes.
  attributes_long <- utils::read.delim(attributes_file, quote = "", fill = TRUE)
  attributes_long$VALUE <- gsub("\r", "", attributes_long$VALUE)
  attributes_wide <- attributes_long |>
    dplyr::select(file, TAG, VALUE) |>
    tidyr::pivot_wider(names_from = TAG, values_from = VALUE)

  source_id <- attributes_wide[["source material identifiers"]]
  samples <- tibble::tibble(
    sample_id = attributes_wide[["ENA-RUN"]],
    source_material_id = source_id,
    route = sub("isd_(.*)_site.*", "\\1", source_id),
    site_id = sub("_loc_.*", "", source_id),
    location = sub(".*_loc_", "", source_id),
    place_name = attributes_wide[["place name"]],
    collection_date = attributes_wide[["collection date"]],
    latitude = as.numeric(attributes_wide[["geographic location (latitude)"]]),
    longitude = as.numeric(attributes_wide[["geographic location (longitude)"]]),
    elevation = as.numeric(attributes_wide[["geographic location (elevation)"]]),
    vegetation_zone = attributes_wide[["vegetation zone"]],
    total_organic_carbon = as.numeric(attributes_wide[["total organic carbon"]]),
    total_nitrogen = as.numeric(attributes_wide[["total nitrogen"]]),
    water_content = as.numeric(attributes_wide[["water content"]]),
    dna_concentration = as.numeric(attributes_wide[["DNA concentration"]])
  )
  # the ratio has no value where no nitrogen was measured
  samples$carbon_nitrogen_ratio <- ifelse(samples$total_nitrogen > 0, samples$total_organic_carbon / samples$total_nitrogen, NA)
  dplyr::arrange(samples, sample_id)
}

## The polygon layers at the samples: the CORINE class (the nearest polygon,
## as a sample on a beach can fall just outside the island's outline), whether
## the sample is inside a protected area of each designation, and the nearest
## geological unit. One row per sample.
annotate_vector_layers <- function(samples, clc_file, protected_file, geology_file) {
  points <- sf::st_as_sf(samples[, c("sample_id", "longitude", "latitude")],
                         coords = c("longitude", "latitude"), crs = 4326)

  clc <- sf::st_read(clc_file, quiet = TRUE)
  clc_at_points <- sf::st_drop_geometry(clc)[sf::st_nearest_feature(points, clc), ]

  protected <- sf::st_read(protected_file, quiet = TRUE)
  inside <- function(designation) {
    lengths(sf::st_intersects(points, protected[protected$designation == designation, ])) > 0
  }

  geology <- sf::st_read(geology_file, quiet = TRUE)
  geology_at_points <- sf::st_drop_geometry(geology)[sf::st_nearest_feature(points, geology), ]

  tibble::tibble(
    sample_id = samples$sample_id,
    clc_code = clc_at_points$Code_18,
    clc_label1 = clc_at_points$LABEL1,
    clc_label2 = clc_at_points$LABEL2,
    clc_label3 = clc_at_points$LABEL3,
    spa = inside("SPA"),
    sac = inside("SAC"),
    wildlife_refuge = inside("wildlife_refuge"),
    geology_unit = geology_at_points$geology_na,
    geology_formation = geology_at_points$geology_fo
  )
}

## The value of one raster layer at each point. A point on a cell without a
## value (sea, a lake, a gap in the layer) takes the value of the nearest
## valued cell within `snap_max_m` metres. Returns the value and the distance
## moved: 0 when the point's own cell has a value, NA when no valued cell is
## near enough.
value_at_points <- function(layer, points, snap_max_m) {
  points <- terra::project(points, terra::crs(layer))
  value <- terra::extract(layer, points, ID = FALSE)[[1]]
  snap_m <- ifelse(is.na(value), NA_real_, 0)
  for (i in which(is.na(value))) {
    # the valued cells within the distance around this point, as points
    window <- terra::buffer(points[i], snap_max_m)
    near_cells <- terra::as.points(terra::crop(layer, window), na.rm = TRUE)
    if (nrow(near_cells) == 0) next
    distance_m <- as.numeric(terra::distance(points[i], near_cells))
    if (min(distance_m) > snap_max_m) next
    value[i] <- terra::values(near_cells)[which.min(distance_m), 1]
    snap_m[i] <- min(distance_m)
  }
  data.frame(value = value, snap_m = snap_m)
}

## Every layer of every raster cut at the samples, as a long table: sample_id,
## layer, value, snap_m. The layer names are the names the cuts carry
## (elevation, bio_1, period3, decade_2016_2025, ...); a cut with several
## layers gets its file's name in front (esa_karamesouti_period3).
raster_values <- function(samples, raster_files, snap_max_m) {
  points <- terra::vect(as.data.frame(samples[, c("sample_id", "longitude", "latitude")]),
                        geom = c("longitude", "latitude"), crs = "EPSG:4326")
  rows <- list()
  for (raster_file in raster_files) {
    cut <- terra::rast(raster_file)
    cut_name <- sub("^02b_", "", tools::file_path_sans_ext(basename(raster_file)))
    for (layer_name in names(cut)) {
      at_points <- value_at_points(cut[[layer_name]], points, snap_max_m)
      full_name <- if (terra::nlyr(cut) > 1 && cut_name != "worldclim_bio") paste(cut_name, layer_name, sep = "_") else layer_name
      rows[[paste(cut_name, layer_name)]] <- tibble::tibble(sample_id = samples$sample_id, layer = full_name,
                                                             value = at_points$value, snap_m = at_points$snap_m)
    }
  }
  dplyr::bind_rows(rows)
}

## The sample table with all layers: the attributes, the polygon layers and
## the raster values, with the class layers given their names and, where the
## classes have an order, a score (1 = lowest) for the models.
merge_sample_layers <- function(samples, vector_values, raster_long, soil_units_file, hilda_names_file, spatial) {
  raster_wide <- raster_long |>
    dplyr::select(sample_id, layer, value) |>
    tidyr::pivot_wider(names_from = layer, values_from = value)
  merged <- samples |>
    dplyr::left_join(vector_values, by = "sample_id") |>
    dplyr::left_join(raster_wide, by = "sample_id") |>
    dplyr::rename(eudem_elevation = elevation.y, elevation = elevation.x)

  merged$protection_status <- ifelse(merged$spa | merged$sac | merged$wildlife_refuge, "protected", "none")
  bin_m <- spatial$elevation_bin_m
  merged$elevation_bin <- as.character(cut(merged$elevation, breaks = seq(0, 2600, by = bin_m), dig.lab = 5, include.lowest = TRUE))
  merged$aridity_class <- as.character(cut(merged$aridity_index, breaks = unlist(spatial$aridity_class_limits),
                                           labels = unlist(spatial$aridity_class_names)))

  # Desertification: the cuts hold 1 to 8; the score stays, the class name is added.
  class_names <- unlist(spatial$desertification_classes)
  for (column in grep("^(esa_karamesouti_period|medalus_decade_)", names(merged), value = TRUE)) {
    new_name <- sub("medalus_decade_", "medalus_", column)
    merged[[paste0(new_name, "_score")]] <- merged[[column]]
    merged[[new_name]] <- class_names[merged[[column]]]
    if (new_name != column) merged[[column]] <- NULL
  }
  # How the MEDALUS-R class of a sample moved between the first and the last decade.
  merged$medalus_change <- merged$medalus_2016_2025_score - merged$medalus_1996_2005_score
  merged$medalus_trend <- ifelse(merged$medalus_change > 0, "worsened", ifelse(merged$medalus_change < 0, "improved", "stable"))

  # Soil: the WRB soil of the mapping unit.
  soil_units <- readr::read_tsv(soil_units_file, show_col_types = FALSE)
  merged$hwsd2_soil <- soil_units$wrb_name[match(merged$hwsd2_unit, soil_units$hwsd2_unit)]

  # Land use change 1976-2016: the name of the change, and whether there was one.
  hilda_names <- readr::read_tsv(hilda_names_file, show_col_types = FALSE)
  merged$hilda_name <- hilda_names$hilda_name[match(merged$hilda_change, hilda_names$hilda_id)]
  merged$hilda_stable <- ifelse(merged$hilda_change %/% 10 == merged$hilda_change %% 10, "stable", "changed")

  # Soil erosion: the class as t/ha per year, the class number as the score.
  g2_class_names <- sapply(spatial$g2_classes, function(g2_class) g2_class$class)
  merged$g2_erosion_score <- merged$g2_erosion
  merged$g2_erosion <- g2_class_names[merged$g2_erosion]
  merged
}
