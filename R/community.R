## community.R
##
## The count tables of scripts/05_build_taxon_tables.R as matrices with the
## samples in rows, and their normalisation to a common depth.

## A count table (features in rows, the id first, then one column per sample)
## as a matrix with samples in rows and features in columns. With
## `keep_samples`, only those samples, in that order.
read_count_matrix <- function(counts_file, keep_samples = NULL) {
  counts <- readr::read_tsv(counts_file, show_col_types = FALSE)
  count_matrix <- t(as.matrix(counts[, -1]))
  colnames(count_matrix) <- counts[[1]]
  if (!is.null(keep_samples)) count_matrix <- count_matrix[keep_samples, , drop = FALSE]
  count_matrix
}

## The samples with enough reads for the normalisation (column kept of the
## read tracking table).
kept_samples <- function(read_tracking) {
  sort(read_tracking$sample_id[read_tracking$kept])
}

## Scaling with ranked subsampling (SRS, Beule and Karlovsky 2020): every
## sample is brought to `depth` reads, keeping the proportions of its ASVs as
## closely as whole numbers allow. Unlike rarefying it does not draw reads at
## random, except to break ties, hence the seed. ASVs left without reads are
## dropped. Samples in rows.
normalise_srs <- function(counts, depth, seed) {
  # SRS wants features in rows and samples in columns
  by_feature <- as.data.frame(t(counts))
  normalised <- SRS::SRS(by_feature, Cmin = depth, set_seed = TRUE, seed = seed)
  normalised <- t(as.matrix(normalised))
  colnames(normalised) <- colnames(counts)
  normalised[, colSums(normalised) > 0, drop = FALSE]
}

## The reads of the ASVs summed per taxon (the lineage cut at genus): a matrix
## of samples by taxa.
sum_by_taxon <- function(asv_matrix, asv_taxonomy) {
  taxon_of_asv <- asv_taxonomy$taxon_id[match(colnames(asv_matrix), asv_taxonomy$asv_id)]
  t(rowsum(t(asv_matrix), taxon_of_asv))
}

## A matrix of samples by features as a long table: sample_id, the feature id
## under `id_name`, reads, and share (reads over the sample's total). Zeros
## are left out.
matrix_to_long <- function(count_matrix, id_name) {
  long <- tibble::tibble(
    sample_id = rownames(count_matrix)[row(count_matrix)],
    feature = colnames(count_matrix)[col(count_matrix)],
    reads = as.numeric(count_matrix),
    share = as.numeric(count_matrix / rowSums(count_matrix))
  )
  long <- long[long$reads > 0, ]
  names(long)[2] <- id_name
  long
}

## The reads of every taxon divided by its number of 16S rRNA gene copies per
## genome (rrnDB, scripts/10): an abundance proportional to cells instead of
## gene copies. A taxon with ten copies of the gene gives ten times the reads
## of a taxon with one, cell for cell. The copy number of a taxon comes from
## its genus in rrnDB or, when the genus has no sequenced genome, from a
## higher rank, so the correction is rough for the many soil taxa without a
## genus. `taxa_table` is samples (or sites) by taxa, reads or shares.
correct_copy_number <- function(taxa_table, copy_numbers) {
  copies <- copy_numbers$copy_number[match(colnames(taxa_table), copy_numbers$taxon_id)]
  sweep(taxa_table, 2, copies, "/")
}

## The mean number of 16S rRNA gene copies per cell in each sample: its reads
## over its estimated cells. Communities of fast-growing bacteria, which carry
## many copies, have a high mean; it is read as a sign of nutrient-rich or
## disturbed soil (Roller et al. 2016). One row per sample.
community_copy_number <- function(taxa_srs, copy_numbers) {
  cells <- correct_copy_number(taxa_srs, copy_numbers)
  tibble::tibble(sample_id = rownames(taxa_srs), mean_copy_number = as.numeric(rowSums(taxa_srs) / rowSums(cells)))
}
