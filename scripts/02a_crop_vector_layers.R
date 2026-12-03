# 02a_crop_vector_layers.R
#
# Purpose: cut the polygon layers to Crete: the island outline, CORINE Land
#          Cover 2018 with its three levels of names, the protected areas the
#          analysis uses (SPA, SAC, wildlife refuges) and the geological map.
# Inputs:  config.yml (spatial block)
#          data/external/...   GADM 4.1, CLC 2018, WDPA Dec 2022, Crete geology
# Outputs: results/objects/02a_crete.gpkg            the island, one polygon layer
#          results/objects/02a_clc.gpkg              CLC polygons with LABEL1-3 and colour
#          results/objects/02a_protected_areas.gpkg  one row per area, column designation
#          results/objects/02a_geology.gpkg          geological units
#          results/tables/02a_vector_layers.tsv      features per layer
#
# All four are written in longitude and latitude (EPSG:4326).
# Runs on the workstation only: data/external is the shared spatial folder.
#   Rscript scripts/02a_crop_vector_layers.R > results/logs/02a_crop_vector_layers.log 2>&1

library(yaml)
library(sf)
library(dplyr)
library(readr)

# 1. Config and the island ----
config <- yaml::read_yaml("config.yml")
spatial <- config$spatial

greek_regions <- sf::st_read(spatial$gadm, quiet = TRUE)
crete <- greek_regions[greek_regions$NAME_1 == spatial$crete_region, ]
crete <- sf::st_transform(crete, 4326)
sf::st_write(crete, "results/objects/02a_crete.gpkg", delete_dsn = TRUE, quiet = TRUE)

# The box around the island with a margin, as a polygon: the filter of every layer.
crete_box <- sf::st_bbox(crete) + c(-1, -1, 1, 1) * spatial$bbox_margin_degrees
crete_box <- sf::st_as_sfc(sf::st_bbox(crete_box, crs = 4326))

# 2. CORINE Land Cover 2018 ----
# The file covers Europe: only the polygons that touch the box are read.
# The box is given in the layer's own coordinates (EPSG:3035).
crete_box_3035 <- sf::st_transform(crete_box, 3035)
clc <- sf::st_read(spatial$clc, layer = spatial$clc_layer,
                   wkt_filter = sf::st_as_text(crete_box_3035), quiet = TRUE)
clc <- sf::st_transform(clc, 4326)
clc <- sf::st_make_valid(clc)
# Only land cover on the island: the box also holds islets and open sea.
clc <- sf::st_intersection(clc, sf::st_geometry(crete))

# The legend gives the names of the three levels and the map colour of a class.
clc_legend <- sf::st_read(spatial$clc_legend, quiet = TRUE)
clc_legend$colour <- grDevices::rgb(clc_legend$Red, clc_legend$Green, clc_legend$Blue, maxColorValue = 255)
clc_legend <- clc_legend[, c("CLC_CODE", "LABEL1", "LABEL2", "LABEL3", "colour")]
clc <- dplyr::left_join(clc, clc_legend, by = c("Code_18" = "CLC_CODE"))
sf::st_write(clc, "results/objects/02a_clc.gpkg", delete_dsn = TRUE, quiet = TRUE)

# 3. Protected areas ----
# WDPA of Greece is delivered in three files. The three designations of
# config.yml are kept, with the short name used in the sample table.
protected_parts <- list()
for (wdpa_file in spatial$wdpa) {
  wdpa_part <- sf::st_read(wdpa_file, quiet = TRUE)
  wdpa_part <- wdpa_part[wdpa_part$DESIG_ENG %in% unlist(spatial$wdpa_designations), ]
  protected_parts[[wdpa_file]] <- wdpa_part[, c("WDPAID", "NAME", "DESIG_ENG")]
}
protected_areas <- dplyr::bind_rows(protected_parts)
protected_areas <- sf::st_make_valid(protected_areas)
protected_areas <- protected_areas[lengths(sf::st_intersects(protected_areas, crete_box)) > 0, ]
designation_names <- unlist(spatial$wdpa_designations)
protected_areas$designation <- names(designation_names)[match(protected_areas$DESIG_ENG, designation_names)]
sf::st_write(protected_areas, "results/objects/02a_protected_areas.gpkg", delete_dsn = TRUE, quiet = TRUE)

# 4. Geology ----
# The map is of Crete already; one polygon has a self-crossing ring.
geology <- sf::st_read(spatial$geology, quiet = TRUE)
geology <- sf::st_make_valid(geology)
geology <- geology[, c("geology_id", "geology_na", "geology_fo")]
sf::st_write(geology, "results/objects/02a_geology.gpkg", delete_dsn = TRUE, quiet = TRUE)

# 5. What was written ----
layer_summary <- data.frame(
  layer = c("crete", "clc", "protected_areas", "geology"),
  features = c(nrow(crete), nrow(clc), nrow(protected_areas), nrow(geology))
)
readr::write_tsv(layer_summary, "results/tables/02a_vector_layers.tsv")
print(layer_summary)
print(table(protected_areas$designation))
