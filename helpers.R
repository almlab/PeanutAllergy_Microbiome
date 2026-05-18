# =============================================================================
# helpers.R
#
# Shared utility functions for the 16S rRNA microbiome analyses of the
# Peanut Allergy FMT study (human cohort) and follow-up mouse FMT experiments.
#
# Functions cover the recurring patterns used throughout the analysis pipeline:
#   * Loading and pooling FMT donor replicates (human data)
#   * Rarefying counts and filtering low-prevalence features
#   * Computing per-sample Bray-Curtis distances to a reference sample
#     (the FMT donor or the patient's own baseline)
#   * Running PCoA and producing a standardised ggplot
#   * A combined Maaslin2 + PERMANOVA + PCoA workflow
#   * Summing relative abundances of taxa matching a taxonomic pattern
#
# Author: Mathieu Groussin
# =============================================================================


# -----------------------------------------------------------------------------
# remove_rare()
#
# Filter a sample-by-feature count table, keeping only features (columns) that
# are present (count > 0) in at least `cutoff_pro` of the samples.
#
# Args:
#   table       sample-by-feature numeric matrix (samples in rows).
#   cutoff_pro  minimum proportion of samples a feature must be present in
#               (e.g. 0.10 = present in >=10% of samples).
#
# Returns:
#   The filtered table (matrix), preserving row/column names.
# -----------------------------------------------------------------------------
remove_rare <- function(table, cutoff_pro) {
  cutoff <- ceiling(cutoff_pro * nrow(table))
  keep   <- apply(table, 2, function(x) sum(x > 0) > cutoff)
  table[, keep, drop = FALSE]
}


# -----------------------------------------------------------------------------
# pool_donor_replicates()
#
# In the human cohort, FMT donor B and donor C were each sequenced from three
# aliquots; donor A from a single aliquot. This function:
#   1. Removes negative controls and technical replicates ("-b" samples).
#   2. Renames the single donor-A sample to "FMT-A".
#   3. Pools the three donor-B and three donor-C replicates by summing
#      their counts column-wise, replacing the originals with "FMT-B" and
#      "FMT-C".
#
# Args:
#   otu_table   sample-by-feature matrix of raw counts.
#   donor_a     name of the donor-A sample in the original table.
#   donor_b     length-3 character vector of donor-B replicate names.
#   donor_c     length-3 character vector of donor-C replicate names.
#
# Returns:
#   The cleaned, pooled count matrix.
# -----------------------------------------------------------------------------
pool_donor_replicates <- function(otu_table, donor_a, donor_b, donor_c) {

  # Drop negative controls (anything matching "NC" or "NegCT")
  neg_idx <- c(grep("NC", rownames(otu_table)),
               grep("NegCT", rownames(otu_table)))
  if (length(neg_idx) > 0) otu_table <- otu_table[-neg_idx, ]

  # Drop technical replicates (sample IDs ending in "-b")
  reps <- grep("-b", rownames(otu_table))
  if (length(reps) > 0) otu_table <- otu_table[-reps, ]

  # Donor A: simple rename
  rownames(otu_table)[rownames(otu_table) == donor_a] <- "FMT-A"

  # Donor B and C: pool by summing the three replicates
  fmtb <- colSums(otu_table[donor_b, , drop = FALSE])
  fmtc <- colSums(otu_table[donor_c, , drop = FALSE])

  otu_table <- otu_table[!rownames(otu_table) %in% c(donor_b, donor_c), ]

  pooled <- rbind(otu_table, fmtb, fmtc)
  rownames(pooled) <- c(rownames(otu_table), "FMT-B", "FMT-C")

  pooled
}


# -----------------------------------------------------------------------------
# preprocess_counts()
#
# Standard preprocessing applied to each taxonomic-level count table:
#   1. Rarefy to a fixed depth (vegan::rrarefy).
#   2. Drop samples that fall short of the rarefaction depth.
#   3. Filter rare features (see remove_rare()).
#   4. Convert to relative abundances.
#
# Args:
#   otu_table   sample-by-feature matrix of raw counts.
#   depth       rarefaction depth (default 10000 reads).
#   prevalence  prevalence cutoff for remove_rare() (default 0.10 = 10%).
#
# Returns:
#   A list with elements:
#     rarefied  the rarefied count matrix (post sample-depth filter)
#     filtered  rarefied counts after rare-feature filtering
#     relative  filtered counts converted to per-sample proportions
# -----------------------------------------------------------------------------
preprocess_counts <- function(otu_table, depth = 10000, prevalence = 0.10) {

  rarefied <- vegan::rrarefy(otu_table, depth)

  # Drop any sample whose total fell below the target depth
  low_depth <- which(rowSums(rarefied) < depth)
  if (length(low_depth) > 0) rarefied <- rarefied[-low_depth, ]

  filtered <- remove_rare(rarefied, cutoff_pro = prevalence)
  relative <- filtered / rowSums(filtered)

  list(rarefied = rarefied, filtered = filtered, relative = relative)
}


# -----------------------------------------------------------------------------
# distance_to_donor()
#
# For each patient sample, return the Bray-Curtis distance to that patient's
# assigned FMT donor sample.
#
# Args:
#   dist_matrix  full sample-by-sample distance matrix (must include the
#                three donor samples and the patient samples).
#   metadata     metadata data frame indexed by sample ID. Must contain the
#                column named by `donor_col` whose values map to keys of
#                `donor_lookup`.
#   donor_lookup named character vector mapping the donor ID coded in the
#                metadata (e.g. "A") to the donor sample name in the
#                distance matrix (e.g. "FMT-A").
#   donor_col    name of the metadata column holding the donor assignment.
#                Default: "FMT_DonorID".
#   donor_prefix prefix identifying donor samples in the distance matrix;
#                these are excluded from the output. Default: "FMT-".
#
# Returns:
#   Numeric vector of distances, named by patient-sample ID.
# -----------------------------------------------------------------------------
distance_to_donor <- function(dist_matrix, metadata, donor_lookup,
                              donor_col = "FMT_DonorID",
                              donor_prefix = "FMT-") {

  patient_samples <- setdiff(rownames(dist_matrix),
                             grep(donor_prefix, rownames(dist_matrix),
                                  value = TRUE))

  vapply(patient_samples,
         function(s) dist_matrix[s, donor_lookup[metadata[s, donor_col]]],
         numeric(1))
}


# -----------------------------------------------------------------------------
# distance_to_baseline()
#
# For each (non-baseline) patient sample, return the Bray-Curtis distance to
# the same patient's baseline sample.
#
# Sample IDs are assumed to be of the form "<PatientID>.<TimePoint>", and the
# baseline sample is found by replacing the time-point with "Baseline".
#
# Args:
#   dist_matrix     full sample-by-sample distance matrix.
#   donor_prefix    prefix identifying donor samples to exclude
#                   (default "FMT-").
#   baseline_label  time-point string identifying baseline samples
#                   (default "Baseline").
#
# Returns:
#   Named numeric vector of distances; samples lacking a matching baseline
#   are dropped silently.
# -----------------------------------------------------------------------------
distance_to_baseline <- function(dist_matrix,
                                 donor_prefix  = "FMT-",
                                 baseline_label = "Baseline") {

  samples <- rownames(dist_matrix)
  to_remove <- c(grep(donor_prefix, samples),
                 grep(baseline_label, samples))
  candidates <- samples[-to_remove]

  out   <- numeric(0)
  names <- character(0)
  for (s in candidates) {
    patient  <- sapply(strsplit(s, "\\."), "[", 1)
    base_id  <- paste(patient, baseline_label, sep = ".")
    if (base_id %in% samples) {
      out   <- c(out, dist_matrix[s, base_id])
      names <- c(names, s)
    }
  }
  names(out) <- names
  out
}


# -----------------------------------------------------------------------------
# pcoa_plot()
#
# Run a PCoA (with Cailliez correction for non-Euclidean distances) and
# produce a ggplot of the first two axes coloured by a grouping variable.
# Optionally a second variable can be encoded as point shape (used for the
# FMT donor when overlaying donor samples on a patient ordination).
#
# Args:
#   dist_matrix  sample-by-sample distance matrix.
#   metadata     data frame indexed by sample ID; rows are matched to the
#                rows of dist_matrix.
#   color_var    name of the metadata column used for point colour.
#   shape_var    optional metadata column used for point shape.
#   out_file     output PDF path; if NULL, returns the ggplot object
#                without writing to disk.
#   width_cm     plot panel width in cm (default 10).
#   height_in    plot panel height in inches (default 4).
#
# Returns:
#   Invisibly, the ggplot object.
# -----------------------------------------------------------------------------
pcoa_plot <- function(dist_matrix, metadata, color_var,
                      shape_var = NULL, out_file = NULL,
                      width_cm = 10, height_in = 4) {

  pcoa_res <- ape::pcoa(dist_matrix, correction = "cailliez")

  # The eigenvalue column is named "Relative_eig" in older ape versions and
  # "Rel_corr_eig" once the Cailliez correction kicks in. Pick whichever
  # column is present.
  eig <- pcoa_res$values
  eig_col <- if ("Rel_corr_eig" %in% names(eig)) "Rel_corr_eig" else "Relative_eig"

  pcoa_df <- data.frame(PCOA1   = pcoa_res$vectors[, 1],
                        PCOA2   = pcoa_res$vectors[, 2],
                        Group   = metadata[, color_var])
  if (!is.null(shape_var)) pcoa_df$Shape <- metadata[, shape_var]

  aes_main <- if (is.null(shape_var)) {
    ggplot2::aes(x = PCOA1, y = PCOA2, color = Group)
  } else {
    ggplot2::aes(x = PCOA1, y = PCOA2, color = Group, shape = Shape)
  }

  p <- ggplot2::ggplot(pcoa_df, aes_main) +
    ggplot2::geom_point(alpha = 0.9, size = 2) +
    ggplot2::theme_bw() +
    ggplot2::theme(panel.grid.major = ggplot2::element_blank(),
                   panel.grid.minor = ggplot2::element_blank(),
                   axis.line        = ggplot2::element_line(colour = "black")) +
    ggplot2::labs(x = sprintf("PC1 (%.0f%%)", eig[1, eig_col] * 100),
                  y = sprintf("PC2 (%.0f%%)", eig[2, eig_col] * 100),
                  color = color_var,
                  shape = shape_var) +
    ggplot2::scale_color_brewer(palette = "Dark2")

  if (!is.null(out_file)) {
    grDevices::pdf(file = out_file)
    p_fixed <- egg::set_panel_size(p,
                                   width  = grid::unit(width_cm, "cm"),
                                   height = grid::unit(height_in, "in"))
    grid::grid.draw(p_fixed)
    grDevices::dev.off()
  }

  invisible(p)
}


# -----------------------------------------------------------------------------
# run_responder_comparison()
#
# Convenience wrapper for the recurring "compare two groups of samples"
# workflow used throughout this study. Given an OTU table and a metadata
# data frame, it runs:
#   1. Maaslin2 (CLR-normalised, no further transformation) for per-feature
#      differential abundance.
#   2. PERMANOVA (vegan::adonis2) on the Bray-Curtis distances for a
#      community-level test.
#   3. A PCoA plot coloured by the grouping variable.
#
# Args:
#   otu_table    sample-by-feature count matrix.
#   metadata     data frame indexed by sample ID.
#   group_var    metadata column used as the predictor.
#   reference    reference level for `group_var`, in Maaslin2's
#                "<colname>,<level>" format.
#   out_prefix   filename prefix for Maaslin2 output directory and the
#                adonis/PCoA result files.
#   random_eff   optional character vector of random-effect column names
#                passed to Maaslin2 (NULL = no random effects).
#
# Side effects:
#   Writes Maaslin2 output, an adonis2 results table, and a PCoA PDF.
#
# Returns:
#   A list with elements `maaslin`, `adonis`, `pcoa` (the ggplot).
# -----------------------------------------------------------------------------
run_responder_comparison <- function(otu_table, metadata, group_var,
                                     reference, out_prefix,
                                     random_eff = NULL) {

  # Align metadata to the table's sample ordering
  meta_sub <- metadata[rownames(otu_table), , drop = FALSE]

  # --- Per-feature differential abundance with Maaslin2 ---
  df_in <- data.frame(meta_sub[, group_var], row.names = rownames(otu_table))
  colnames(df_in) <- group_var
  if (!is.null(random_eff)) {
    df_in <- cbind(df_in, meta_sub[, random_eff, drop = FALSE])
  }

  maaslin_res <- Maaslin2::Maaslin2(
    input_data     = otu_table,
    input_metadata = df_in,
    output         = paste0("Maaslin2_", out_prefix),
    normalization  = "CLR",
    transform      = "NONE",
    fixed_effects  = group_var,
    random_effects = random_eff,
    reference      = paste(group_var, reference, sep = ",")
  )

  # --- Community-level PERMANOVA ---
  bc  <- as.matrix(vegan::vegdist(otu_table, method = "bray"))
  fml <- stats::as.formula(paste("bc ~", group_var))
  adonis_res <- vegan::adonis2(fml, data = meta_sub)
  utils::write.table(adonis_res,
                     file = paste0("adonis_", out_prefix, ".txt"),
                     sep  = "\t", quote = FALSE)

  # --- PCoA ordination ---
  p <- pcoa_plot(bc, meta_sub,
                 color_var = group_var,
                 out_file  = paste0("pcoa_", out_prefix, ".pdf"))

  list(maaslin = maaslin_res, adonis = adonis_res, pcoa = p)
}


# -----------------------------------------------------------------------------
# taxon_abundance_sum()
#
# Sum the relative abundances of all features whose taxonomy string matches a
# given pattern. Used to track high-level groups (e.g. p__Firmicutes,
# o__Clostridiales) across samples without a separate collapsed table.
#
# Args:
#   rel_table    sample-by-feature relative-abundance matrix.
#   taxonomy_df  taxonomy data frame indexed by feature ID, with a "Taxon"
#                column holding the full taxonomy string.
#   pattern      pattern to grep in the Taxon column (e.g. "p__Firmicutes").
#
# Returns:
#   Named numeric vector of per-sample summed abundances.
# -----------------------------------------------------------------------------
taxon_abundance_sum <- function(rel_table, taxonomy_df, pattern) {
  matches <- grep(pattern, taxonomy_df[colnames(rel_table), "Taxon"])
  if (length(matches) == 0) {
    return(setNames(rep(0, nrow(rel_table)), rownames(rel_table)))
  }
  rowSums(rel_table[, matches, drop = FALSE])
}


# -----------------------------------------------------------------------------
# per_sample_taxon_change()
#
# For a set of post-baseline samples, return both the taxon abundance at the
# post-baseline time-point and the change from that patient's baseline.
#
# Args:
#   samples     character vector of post-baseline sample IDs.
#   abundances  named numeric vector of per-sample taxon abundances (typically
#               the output of taxon_abundance_sum()).
#   baseline_id function mapping a sample ID to its baseline-sample ID.
#               Default: replace the suffix after the first "." with
#               "Baseline".
#
# Returns:
#   A data frame with columns `sample`, `value`, `delta_baseline`. The
#   `delta_baseline` column is NA where no baseline exists for that patient.
# -----------------------------------------------------------------------------
per_sample_taxon_change <- function(samples, abundances, baseline_id = NULL) {

  if (is.null(baseline_id)) {
    baseline_id <- function(s) {
      patient <- sapply(strsplit(s, "\\."), "[", 1)
      paste(patient, "Baseline", sep = ".")
    }
  }

  values <- abundances[samples]
  deltas <- vapply(samples, function(s) {
    b <- baseline_id(s)
    if (b %in% names(abundances)) abundances[s] - abundances[b] else NA_real_
  }, numeric(1))

  data.frame(sample          = samples,
             value           = unname(values),
             delta_baseline  = unname(deltas),
             stringsAsFactors = FALSE)
}
