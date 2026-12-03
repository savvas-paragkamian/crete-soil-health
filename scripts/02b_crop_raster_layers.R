# 02b_crop_raster_layers.R
#
# Purpose: cut the raster layers to Crete, each on its own grid (no
#          resampling), and bring the class layers to plain class numbers:
#          elevation, WorldClim bio 1-19, aridity index, the two
#          desertification products (Karamesouti et al. 2018, three periods;
#          MEDALUS-R, three decades), HWSD2 soil units, land use change from
#          HILDA+ and the G2 soil erosion classes.
# Inputs:  config.yml (spatial and medalus blocks)
#          results/objects/02a_crete.gpkg
#          data/external/...   the layers named in config.yml
# Outputs: results/objects/02b_elevation.tif         metres
#          results/objects/02b_worldclim_bio.tif     19 layers, bio_1 ... bio_19
#          results/objects/02b_aridity_index.tif     the index itself (file value x 0.0001)
#          results/objects/02b_esa_karamesouti.tif   3 layers, classes 1-8
#          results/objects/02b_medalus.tif           3 layers, classes 1-8
#          results/objects/02b_hwsd2.tif             soil mapping unit id
#          results/objects/02b_hilda_change.tif      10 x state of the first year + state of the last
#          results/objects/02b_g2_erosion.tif        classes 1-7
#          results/tables/02b_hwsd2_soil_units.tsv   unit id, WRB soil code and name
#          results/tables/02b_hilda_change_names.tsv change id and its name
#          results/tables/02b_raster_layers.tsv      grid and coverage of every cut
#
# Classes 1 to 8 of both desertification products are N, P, F1, F2, F3, C1, C2, C3.
# Runs on the workstation only: data/external is the shared spatial folder.
#   Rscript scripts/02b_crop_raster_layers.R > results/logs/02b_crop_raster_layers.log 2>&1

library(yaml)
library(sf)
library(terra)
library(readr)

# 1. Config and the box around Crete ----
config <- yaml::read_yaml("config.yml")
spatial <- config$spatial

crete <- sf::st_read("results/objects/02a_crete.gpkg", quiet = TRUE)
crete_box <- sf::st_bbox(crete) + c(-1, -1, 1, 1) * spatial$bbox_margin_degrees
crete_box <- terra::vect(sf::st_as_sfc(sf::st_bbox(crete_box, crs = 4326)))

# Cut a raster to the box, given in the raster's own coordinates.
crop_to_crete <- function(layer) {
  terra::crop(layer, terra::project(crete_box, terra::crs(layer)), snap = "out")
}

# 2. Elevation, climate, aridity ----
elevation <- crop_to_crete(terra::rast(spatial$elevation))
names(elevation) <- "elevation"
terra::writeRaster(elevation, "results/objects/02b_elevation.tif", overwrite = TRUE,
                   gdal = "COMPRESS=DEFLATE")

# WorldClim: one file per variable, wc2.1_30s_bio_<n>.tif; kept in the order 1 to 19.
worldclim_files <- file.path(spatial$worldclim_dir, paste0("wc2.1_30s_bio_", 1:19, ".tif"))
worldclim <- crop_to_crete(terra::rast(worldclim_files))
names(worldclim) <- paste0("bio_", 1:19)
terra::writeRaster(worldclim, "results/objects/02b_worldclim_bio.tif", overwrite = TRUE)

# The aridity file stores the index times 10,000, and 0 where there is no value (sea).
aridity <- crop_to_crete(terra::rast(spatial$aridity))
aridity[aridity == 0] <- NA
aridity <- aridity * spatial$aridity_scale
names(aridity) <- "aridity_index"
terra::writeRaster(aridity, "results/objects/02b_aridity_index.tif", overwrite = TRUE)

# 3. Desertification: Karamesouti et al. 2018 ----
# Each period's grid numbers its classes differently (2 is P in the first
# period and F2 in the third), so the numbers are replaced through the class
# names by 1 to 8. "Other areas" (water, urban) become no value.
class_names <- unlist(spatial$desertification_classes)
esa_periods <- list()
for (period in names(spatial$esa_karamesouti_periods)) {
  folder <- spatial$esa_karamesouti_periods[[period]]
  esa <- terra::rast(file.path(spatial$esa_karamesouti_dir, folder, "w001001.adf"))
  terra::crs(esa) <- spatial$esa_karamesouti_crs
  class_table <- terra::cats(esa)[[1]]            # columns: VALUE, <class name>, COUNT
  new_value <- match(class_table[[2]], class_names)
  esa <- terra::classify(esa, cbind(class_table$VALUE, new_value), others = NA)
  esa_periods[[period]] <- crop_to_crete(esa)
}
esa_karamesouti <- terra::rast(esa_periods)
names(esa_karamesouti) <- names(spatial$esa_karamesouti_periods)
terra::writeRaster(esa_karamesouti, "results/objects/02b_esa_karamesouti.tif", overwrite = TRUE, datatype = "INT1U")

# 4. Desertification: MEDALUS-R ----
# Already 1 to 8 in the files; 0 or 255 outside the mapped land become no value.
medalus_files <- file.path(config$medalus$dir, sapply(config$medalus$files, function(f) f$name))
medalus <- crop_to_crete(terra::rast(medalus_files))
medalus[medalus < 1 | medalus > 8] <- NA
names(medalus) <- paste0("decade_", sapply(config$medalus$files, function(f) f$decade))
terra::writeRaster(medalus, "results/objects/02b_medalus.tif", overwrite = TRUE, datatype = "INT1U")

# 5. Soil: HWSD v2 ----
# The raster file names no coordinate system; it is longitude and latitude.
hwsd2 <- terra::rast(spatial$hwsd2)
terra::crs(hwsd2) <- "EPSG:4326"
hwsd2 <- crop_to_crete(hwsd2)
names(hwsd2) <- "hwsd2_unit"
terra::writeRaster(hwsd2, "results/objects/02b_hwsd2.tif", overwrite = TRUE)

# The WRB soil of every unit present on Crete, with its name.
soil_units <- readr::read_tsv(spatial$hwsd2_units, show_col_types = FALSE)
wrb_names <- readr::read_tsv(spatial$hwsd2_wrb_names, show_col_types = FALSE)
units_on_crete <- unique(terra::values(hwsd2)[, 1])
soil_units <- unique(soil_units[soil_units$HWSD2_SMU_ID %in% units_on_crete, c("HWSD2_SMU_ID", "WRB4")])
soil_units$wrb_name <- trimws(wrb_names$VALUE[match(soil_units$WRB4, wrb_names$CODE)])
names(soil_units) <- c("hwsd2_unit", "wrb_code", "wrb_name")
readr::write_tsv(soil_units, "results/tables/02b_hwsd2_soil_units.tsv")

# 6. Land use change: HILDA+ ----
# States are 11 urban, 22 cropland, 33 pasture, 44 forest, 55 unmanaged
# grass/shrubland, 66 sparse, 77 water, 0 sea. The change between the two years
# is written as 10 x first digit of the first year + first digit of the last
# (23 = cropland to pasture), the ids of hilda_transitions_names.tsv.
# Sea and water cells get no value: a soil sample cannot lie on them.
hilda_first <- terra::rast(file.path(spatial$hilda_dir, sub("YEAR", spatial$hilda_years[[1]], spatial$hilda_file)))
hilda_last <- terra::rast(file.path(spatial$hilda_dir, sub("YEAR", spatial$hilda_years[[2]], spatial$hilda_file)))
hilda_change <- (hilda_first %/% 11) * 10 + (hilda_last %/% 11)
hilda_change[hilda_first %in% c(0, 77) | hilda_last %in% c(0, 77)] <- NA
hilda_change <- crop_to_crete(hilda_change)
names(hilda_change) <- "hilda_change"
terra::writeRaster(hilda_change, "results/objects/02b_hilda_change.tif", overwrite = TRUE, datatype = "INT1U")
# The names of the changes travel with the cut: the cluster has no data/external.
file.copy(spatial$hilda_names, "results/tables/02b_hilda_change_names.tsv", overwrite = TRUE)

# 7. Soil erosion: G2 model ----
# The supplement of Panagos et al. 2014 is a coloured image (red, green, blue,
# transparency). A cell gets the class whose legend colour it has; cells of
# any other colour, or transparent, get no value.
g2_image <- terra::rast(spatial$g2_erosion)
g2_colour <- grDevices::rgb(terra::values(g2_image[[1]]), terra::values(g2_image[[2]]),
                            terra::values(g2_image[[3]]), maxColorValue = 255)
legend_colours <- sapply(spatial$g2_classes, function(g2_class) g2_class$colour)
g2_class_number <- match(g2_colour, legend_colours)
g2_class_number[terra::values(g2_image[[4]]) == 0] <- NA
g2_erosion <- terra::rast(g2_image[[1]])
terra::values(g2_erosion) <- g2_class_number
names(g2_erosion) <- "g2_erosion"
terra::writeRaster(g2_erosion, "results/objects/02b_g2_erosion.tif", overwrite = TRUE, datatype = "INT1U")

# 8. What was written ----
cut_files <- list.files("results/objects", pattern = "^02b_.*\\.tif$", full.names = TRUE)
cut_rows <- list()
for (cut_file in cut_files) {
  cut <- terra::rast(cut_file)
  cut_rows[[cut_file]] <- data.frame(
    file = basename(cut_file),
    crs = terra::crs(cut, describe = TRUE)$code,
    resolution = paste(signif(terra::res(cut), 4), collapse = " x "),
    layers = terra::nlyr(cut),
    cells = terra::ncell(cut),
    valued_share = round(mean(!is.na(terra::values(cut[[1]]))), 3)
  )
}
raster_summary <- do.call(rbind, cut_rows)
readr::write_tsv(raster_summary, "results/tables/02b_raster_layers.tsv")
print(raster_summary, row.names = FALSE)
