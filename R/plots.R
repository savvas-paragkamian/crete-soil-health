## plots.R
##
## What every table and figure of the pipeline shares: where they are written,
## how a table is saved, and the look of the figures.

## Paths of the outputs: tables and exploratory figures in results/, the
## figures and tables of the manuscript in manuscript/.
out_table <- function(name) file.path("results/tables", name)
out_plot <- function(name) file.path("results/plots", name)
out_manuscript <- function(name) file.path("manuscript", name)

## Write a table to TSV and return the path, for format = "file" targets.
## Tabs and line breaks inside a text field would break the table: they
## become spaces.
write_tsv_file <- function(table, path) {
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  if (inherits(table, "sf")) table <- sf::st_drop_geometry(table)
  table <- dplyr::mutate(table, dplyr::across(dplyr::where(is.character), \(text) gsub("[\t\r\n]+", " ", text)))
  readr::write_tsv(table, path)
  path
}

## Save a figure as PNG at 300 dpi and return the path. Sizes are in cm.
save_figure <- function(plot, path, width = 20, height = 14) {
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  ggplot2::ggsave(path, plot, width = width, height = height, units = "cm", dpi = 300, bg = "white")
  path
}

## The theme of all figures.
theme_isd <- function(base_size = 10) {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   strip.background = ggplot2::element_rect(fill = "grey95", colour = NA),
                   legend.key.size = ggplot2::unit(0.4, "cm"))
}

## Colours of the eight desertification classes, from not affected (green) to
## critical (dark red), for both products (Karamesouti et al. 2018, MEDALUS-R).
desertification_colours <- c(N = "#1a9850", P = "#91cf60", F1 = "#d9ef8b", F2 = "#fee08b",
                             F3 = "#fdae61", C1 = "#f46d43", C2 = "#d73027", C3 = "#7f0000")

## The order of the classes of a layer when they have one: the eight
## desertification classes for the layers of both products, NULL otherwise
## (the classes are then shown in alphabetical order).
layer_class_order <- function(layer, spatial) {
  if (grepl("^(esa_karamesouti_period|medalus_[0-9])", layer)) unlist(spatial$desertification_classes) else NULL
}

## A figure that only says why there is nothing to show, so that a target
## whose data are empty still writes its file.
save_empty_figure <- function(message, path) {
  plot <- ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0, y = 0, label = message, size = 3.5) +
    ggplot2::theme_void()
  save_figure(plot, path, width = 14, height = 6)
}
