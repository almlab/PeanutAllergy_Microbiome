# =============================================================================
# 01_human_FMT_analysis.R
#
# 16S rRNA microbiome analysis of the human peanut-allergy FMT trial.
#
# Patients with peanut allergy received fecal microbiota transplantation (FMT)
# from one of three healthy donors (A, B, C). Stool samples were collected at
# multiple time points (Baseline, post-antibiotics, Weeks 1-6, Months 2-12)
# and 16S rRNA gene amplicons were sequenced. Patients were retrospectively
# classified as responders (R) or non-responders (NR) based on clinical
# outcome.
#
# Outline of the analyses below:
#   1. Setup and data loading at ASV, species, genus and family levels.
#   2. Pooling of replicate sequencing runs from donors B and C.
#   3. Rarefaction (10,000 reads) and prevalence filtering (>=10%).
#   4. Bray-Curtis-based community comparisons between R and NR at baseline,
#      Week 3-4, and Month 4 (with and without donor samples overlaid).
#   5. Distance-to-donor and distance-to-own-baseline trajectories.
#   6. Stratified analyses by sex and by antibiotic pre-treatment.
#   7. Per-feature differential abundance via Maaslin2 (CLR) and ALDEx2 at
#      multiple taxonomic levels.
#   8. Targeted analyses of the Firmicutes/Bacteroidetes ratio and of
#      Clostridia/Clostridiales abundance over time.
#
# Author: Mathieu Groussin
# =============================================================================


# ----------------------------- Libraries -------------------------------------

library(vegan)
library(ggplot2)
library(dplyr)
library(readr)
library(ape)
library(seqinr)
library(ALDEx2)
library(Maaslin2)
library(egg)
library(grid)
library(RColorBrewer)

# Load shared helper functions
source("R/helpers.R")


# ----------------------------- Configuration ---------------------------------

set.seed(151)

# Working directory: edit to the location of the Qiime2 export folder for
# the human cohort. The expected files are described in the README.
# setwd("/path/to/PeanutAllergy/Qiime_analysis")

# Rarefaction depth and rare-feature prevalence threshold used throughout.
RAREFY_DEPTH <- 10000
PREV_CUTOFF  <- 0.10

# Map from metadata donor ID (one letter) to the pooled donor sample name
# used in the OTU table.
donor_lookup <- c(A = "FMT-A", B = "FMT-B", C = "FMT-C")

# Replicate sample IDs that should be pooled into single donor entries.
DONOR_A <- "FMT-A1.RFF021929"
DONOR_B <- c("FMT-B1.RFF022018", "FMT-B2.RFF021883", "FMT-B3.RFF022035")
DONOR_C <- c("FMT-C1.RFF021427", "FMT-C2.RFF021697", "FMT-C3.RFF021783")


# ----------------------------- Data loading ----------------------------------

# Per-feature taxonomy (rows: ASV IDs; "Taxon" column gives the full lineage).
taxonomies <- read.table("taxonomy.tsv", sep = "\t", header = TRUE,
                         row.names = 1, check.names = FALSE)

# Read the four count tables at different taxonomic ranks. The tsv files are
# produced by `qiime tools export` / `biom convert` (see qiime2/preprocessing.sh).
read_otu_tsv <- function(path) {
  tab <- read.table(path, header = TRUE, row.names = 1, sep = "\t",
                    check.names = FALSE)
  t(tab)  # transpose so samples are in rows
}

otutable   <- read_otu_tsv("export/otu-feature-table.tsv")        # ASV level
otutable_s <- read_otu_tsv("export/strain-feature-table.tsv")     # species
otutable_g <- read_otu_tsv("export/genus-feature-table.tsv")      # genus
otutable_f <- read_otu_tsv("export/family-feature-table.tsv")     # family


# ----------------------------- Donor replicate pooling -----------------------

# Donors B and C were each sequenced from three aliquots; donor A from one.
# We pool the three B replicates and the three C replicates by summing
# counts, and rename the donor-A sample. Negative controls and technical
# replicates ("-b" samples) are also removed here.

otutable   <- pool_donor_replicates(otutable,   DONOR_A, DONOR_B, DONOR_C)
otutable_s <- pool_donor_replicates(otutable_s, DONOR_A, DONOR_B, DONOR_C)
otutable_g <- pool_donor_replicates(otutable_g, DONOR_A, DONOR_B, DONOR_C)
otutable_f <- pool_donor_replicates(otutable_f, DONOR_A, DONOR_B, DONOR_C)


# Persist the cleaned-up tables, the corresponding taxonomy and the ASV
# sequence FASTA for downstream sharing / supplementary materials.
write.table(otutable,   file = "export/asv-feature-table_human.tsv",
            sep = "\t", quote = FALSE, col.names = NA)
write.table(otutable_s, file = "export/species-feature-table_human.tsv",
            sep = "\t", quote = FALSE, col.names = NA)
write.table(otutable_g, file = "export/genera-feature-table_human.tsv",
            sep = "\t", quote = FALSE, col.names = NA)
write.table(otutable_f, file = "export/family-feature-table_human.tsv",
            sep = "\t", quote = FALSE, col.names = NA)

write.table(taxonomies[colnames(otutable), ], file = "taxonomy_final.tsv",
            sep = "\t", quote = FALSE, col.names = NA)

asvsqs <- read.fasta("dna-sequences.fasta")
write.fasta(sequences = asvsqs[colnames(otutable)],
            names     = colnames(otutable),
            file.out  = "asv-sequences_human.fasta",
            open      = "w", nbchar = 300, as.string = FALSE)


# ----------------------------- Rarefaction and filtering ---------------------

# Rarefy to 10,000 reads, drop samples that don't reach that depth, keep
# features present in >= 10% of samples, and convert to relative abundance.

pp   <- preprocess_counts(otutable,   depth = RAREFY_DEPTH, prevalence = PREV_CUTOFF)
pp_s <- preprocess_counts(otutable_s, depth = RAREFY_DEPTH, prevalence = PREV_CUTOFF)
pp_g <- preprocess_counts(otutable_g, depth = RAREFY_DEPTH, prevalence = PREV_CUTOFF)
pp_f <- preprocess_counts(otutable_f, depth = RAREFY_DEPTH, prevalence = PREV_CUTOFF)

otutable_r_filt      <- pp$filtered;   otutable_r_filt_rel      <- pp$relative
otutable_s_r_filt    <- pp_s$filtered; otutable_s_r_filt_rel    <- pp_s$relative
otutable_g_r_filt    <- pp_g$filtered; otutable_g_r_filt_rel    <- pp_g$relative
otutable_f_r_filt    <- pp_f$filtered; otutable_f_r_filt_rel    <- pp_f$relative


# ----------------------------- Metadata --------------------------------------

metadata <- read.table("metadata_single_donors_May2021_ancom.txt",
                       header = TRUE, sep = "\t", row.names = 1,
                       check.names = FALSE)

# Fix the level orders for ordinal/categorical variables.
metadata$TimePoint <- factor(metadata$TimePoint,
  levels = c("Baseline", "PostAntibiotics", "Week-1", "Week-2", "Week-3",
             "Week-4", "Week-6", "Month-2", "Month-3", "Month-4",
             "Month-6", "Month-12", "na"))
metadata$Responder <- factor(metadata$Responder,
  levels = c("responder", "non-responder", "na"))


# Pre-defined sample groupings used repeatedly below.
table_baseline <- c("Patient-001.Baseline", "Patient-003.Baseline",
                    "Patient-008.Baseline", "Patient-010.Baseline",
                    "Patient-011.Baseline", "Patient-012.Baseline",
                    "Patient-013.Baseline", "Patient-015.Baseline",
                    "Patient-018.Baseline", "Patient-021.Baseline",
                    "Patient-022.Baseline", "Patient-024.Baseline",
                    "Patient-025.Baseline", "Patient-027.Baseline")

# Week 3/4 set: most patients sampled at Week 4, two only at Week 3.
samples_w34 <- c(grep("Week-4", rownames(otutable_r_filt), value = TRUE),
                 "Patient-021.Week-3", "Patient-022.Week-3")
samples_m4  <- grep("Month-4", rownames(otutable_r_filt), value = TRUE)


# ----------------------------- Bray-Curtis distances -------------------------

bray_curtis <- as.matrix(vegdist(otutable_r_filt, method = "bray"))


# Optional: save the workspace at this point so the downstream analyses can
# be reproduced without redoing the heavy preprocessing.
# save.image(file = "Workspace_16S_FMT_Humans_Rima.Rdata", version = 2)


# =============================================================================
# Section 1. Responder vs. non-responder at three key time points
# =============================================================================
# For each time point we (a) test per-feature differential abundance with
# Maaslin2 (CLR), (b) test community-level differences with PERMANOVA, and
# (c) ordinate samples with PCoA. The "_wdonors" variants add the three donor
# samples to the ordination for visual context (donors are labelled by their
# own ID rather than R/NR).

build_baseline_block <- function(sample_subset, label,
                                 extra_donors = TRUE) {

  m  <- metadata[sample_subset, ]
  ot <- otutable[sample_subset, ]

  df <- data.frame(Responder = m[, "Responder"], row.names = rownames(ot))

  # Per-feature differential abundance
  Maaslin2(input_data     = ot,
           input_metadata = df,
           output         = paste0("Maaslin2_", label, "_RespVsNonresp"),
           normalization  = "CLR",
           transform      = "NONE",
           reference      = "Responder,non-responder")
  # NOTE (baseline, W4, M4 at ASV level, also species at M4):
  # Maaslin2 returned "There are no associations to plot" in all cases below.

  # Community-level PERMANOVA on Bray-Curtis
  bc <- as.matrix(vegdist(ot, method = "bray"))
  ad <- adonis2(bc ~ Responder, data = m)
  write.table(ad, sep = "\t", quote = FALSE,
              file = paste0("adonis_otus_asv_", label,
                            "_respondersVsNonResponders.txt"))

  pcoa_plot(bc, m, color_var = "Responder",
            out_file = paste0("pcoa_otus_asv_", label,
                              "_respondersVsNonResponders.pdf"))

  # Optional ordination including the three donor samples
  if (extra_donors) {
    sub_d <- c(sample_subset, "FMT-A", "FMT-B", "FMT-C")
    ot_d  <- otutable[sub_d, ]
    m_d   <- metadata[sub_d, ]
    m_d$Responder <- as.character(m_d$Responder)
    m_d[c("FMT-A", "FMT-B", "FMT-C"), "Responder"] <- c("FMT-A", "FMT-B", "FMT-C")

    bc_d <- as.matrix(vegdist(ot_d, method = "bray"))
    pcoa_plot(bc_d, m_d,
              color_var = "Responder",
              shape_var = "FMT_and_Donor ID",
              out_file  = paste0("pcoa_otus_asv_", label,
                                 "_respondersVsNonResponders_wdonors.pdf"))
  }

  invisible(ad)
}

samples_baseline <- grep("Baseline", rownames(otutable_r_filt), value = TRUE)
build_baseline_block(samples_baseline, "baseline")
build_baseline_block(samples_w34,      "4weeks")
build_baseline_block(samples_m4,       "4months")


# Same comparison at Month 4, but using the species-level table.
ot_s_m4 <- otutable_s[samples_m4, ]
df_s_m4 <- data.frame(Responder = metadata[rownames(ot_s_m4), "Responder"],
                      row.names = rownames(ot_s_m4))
Maaslin2(input_data     = ot_s_m4,
         input_metadata = df_s_m4,
         output         = "Maaslin2_4m_RespVsNonresp_species",
         normalization  = "CLR",
         transform      = "NONE",
         reference      = "Responder,non-responder")
# NOTE: "There are no associations to plot".


# =============================================================================
# Section 2. Distance to FMT donor and to own baseline (ASV level)
# =============================================================================

bray_to_donor <- distance_to_donor(bray_curtis, metadata, donor_lookup)

table_bray_todonor <- data.frame(
  sampleID  = names(bray_to_donor),
  patientID = metadata[names(bray_to_donor), "Patient_ID"],
  timepoint = metadata[names(bray_to_donor), "TimePoint"],
  bray      = unname(bray_to_donor),
  responder = metadata[names(bray_to_donor), "Responder"],
  donor     = metadata[names(bray_to_donor), "FMT_DonorID"],
  row.names = names(bray_to_donor),
  stringsAsFactors = FALSE
)


# --- Boxplots of distance to donor at W4 and M4, faceted by donor and by
#     responder status.

ggsave_boxplot <- function(df, x, y, xlab, ylab, out_file) {
  p <- ggplot(df, aes(x = .data[[x]], y = .data[[y]])) +
    geom_boxplot() + theme_bw() + xlab(xlab) + ylab(ylab)
  ggsave(out_file, p)
}

ggsave_boxplot(table_bray_todonor[samples_w34, ],
               x = "donor", y = "bray",
               xlab = "Donor",
               ylab = "Compositional distance (Bray-Curtis) to FMT donor",
               out_file = "bray_curtis_asv_w4_todonor_bydonor.pdf")
ggsave_boxplot(table_bray_todonor[samples_m4, ],
               x = "donor", y = "bray",
               xlab = "Donor",
               ylab = "Compositional distance (Bray-Curtis) to FMT donor",
               out_file = "bray_curtis_asv_m4_todonor_bydonor.pdf")

# Kruskal-Wallis tests across the three donors.
kruskal.test(bray ~ donor, data = table_bray_todonor[samples_w34, ])
# Kruskal-Wallis chi-squared = 5.8655, df = 2, p-value = 0.05325
kruskal.test(bray ~ donor, data = table_bray_todonor[samples_m4, ])
# Kruskal-Wallis chi-squared = 8.8000, df = 2, p-value = 0.01228


# --- Distance-to-donor trajectory plots (one line per patient).
pdf("bray_curtis_asv_todonor.pdf")
print(
  ggplot(table_bray_todonor,
         aes(x = timepoint, y = bray, group = patientID, color = patientID)) +
    geom_line(aes(linetype = responder)) +
    geom_point(size = 0.8) + theme_bw() +
    theme(axis.text.x = element_text(angle = 45, vjust = 0.5)) +
    xlab("Time point") +
    ylab("Compositional distance (Bray-Curtis) to FMT donor")
)
dev.off()

pdf("bray_curtis_asv_todonor_donorcolored.pdf")
print(
  ggplot(table_bray_todonor,
         aes(x = timepoint, y = bray, group = patientID, color = donor)) +
    geom_line(aes(linetype = responder)) +
    geom_point(size = 0.8) + theme_bw() +
    theme(axis.text.x = element_text(angle = 45, vjust = 0.5)) +
    xlab("Time point") +
    ylab("Compositional distance (Bray-Curtis) to FMT donor")
)
dev.off()


# --- Distance to own baseline (patients with a baseline sample only).
bray_to_baseline <- distance_to_baseline(bray_curtis)

table_bray_tobaseline <- data.frame(
  sampleID  = names(bray_to_baseline),
  patientID = metadata[names(bray_to_baseline), "Patient_ID"],
  timepoint = metadata[names(bray_to_baseline), "TimePoint"],
  bray      = unname(bray_to_baseline),
  responder = metadata[names(bray_to_baseline), "Responder"],
  donor     = metadata[names(bray_to_baseline), "FMT_DonorID"],
  row.names = names(bray_to_baseline),
  stringsAsFactors = FALSE
)

pdf("bray_curtis_asv_tobaseline.pdf")
print(
  ggplot(table_bray_tobaseline,
         aes(x = timepoint, y = bray, group = patientID, color = patientID)) +
    geom_line(aes(linetype = responder)) + geom_point(size = 0.8) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, vjust = 0.5)) +
    xlab("Time point") +
    ylab("Compositional distance (Bray-Curtis) to baseline")
)
dev.off()

pdf("bray_curtis_asv_tobaseline_donorcolored.pdf")
print(
  ggplot(table_bray_tobaseline,
         aes(x = timepoint, y = bray, group = patientID, color = donor)) +
    geom_line(aes(linetype = responder)) + geom_point(size = 0.8) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, vjust = 0.5)) +
    xlab("Time point") +
    ylab("Compositional distance (Bray-Curtis) to baseline")
)
dev.off()


# --- t-tests of donor / baseline distance by responder status at W4 and M4.

ggsave_boxplot(table_bray_todonor[samples_w34, ],
               x = "responder", y = "bray",
               xlab = "Responder",
               ylab = "Compositional distance (Bray-Curtis) to FMT donor",
               out_file = "bray_curtis_asv_w4_todonor_responder.pdf")
ggsave_boxplot(table_bray_todonor[samples_m4, ],
               x = "responder", y = "bray",
               xlab = "Responder",
               ylab = "Compositional distance (Bray-Curtis) to FMT donor",
               out_file = "bray_curtis_asv_m4_todonor_responder.pdf")

t.test(bray ~ responder, data = table_bray_todonor[samples_w34, ])
# t = 0.52132, df = 10.706, p = 0.6128 (responder 0.629 vs. NR 0.599)
t.test(bray ~ responder, data = table_bray_todonor[samples_m4, ])
# t = 0.0067,  df = 7.231,  p = 0.9949 (responder 0.675 vs. NR 0.675)


ggsave_boxplot(
  table_bray_tobaseline[samples_w34[samples_w34 %in%
                                    rownames(table_bray_tobaseline)], ],
  x = "responder", y = "bray",
  xlab = "Responder",
  ylab = "Compositional distance (Bray-Curtis) to baseline",
  out_file = "bray_curtis_asv_w4_tobaseline_responder.pdf")

ggsave_boxplot(
  table_bray_tobaseline[samples_m4[samples_m4 %in%
                                   rownames(table_bray_tobaseline)], ],
  x = "responder", y = "bray",
  xlab = "Responder",
  ylab = "Compositional distance (Bray-Curtis) to baseline",
  out_file = "bray_curtis_asv_m4_tobaseline_responder.pdf")

t.test(bray ~ responder,
       data = table_bray_tobaseline[samples_w34[samples_w34 %in%
                                                rownames(table_bray_tobaseline)], ])
# t = -0.556, df = 11.37, p = 0.589 (responder 0.572 vs. NR 0.609)
t.test(bray ~ responder,
       data = table_bray_tobaseline[samples_m4[samples_m4 %in%
                                               rownames(table_bray_tobaseline)], ])
# t = 0.012,  df = 9.88,  p = 0.991 (responder 0.549 vs. NR 0.548)


# =============================================================================
# Section 3. Distance to FMT donor / baseline at higher taxonomic ranks
# =============================================================================
# Repeat the trajectory plots and Kruskal-Wallis tests at species, genus,
# and family levels. Helper closure to avoid retyping the same plotting block.

plot_bray_trajectories <- function(bray_mat, table_name) {

  to_donor <- distance_to_donor(bray_mat, metadata, donor_lookup)
  td <- data.frame(
    sampleID  = names(to_donor),
    patientID = metadata[names(to_donor), "Patient_ID"],
    timepoint = metadata[names(to_donor), "TimePoint"],
    bray      = unname(to_donor),
    responder = metadata[names(to_donor), "Responder"],
    donor     = metadata[names(to_donor), "FMT_DonorID"],
    row.names = names(to_donor),
    stringsAsFactors = FALSE
  )

  to_base <- distance_to_baseline(bray_mat)
  tb <- data.frame(
    sampleID  = names(to_base),
    patientID = metadata[names(to_base), "Patient_ID"],
    timepoint = metadata[names(to_base), "TimePoint"],
    bray      = unname(to_base),
    responder = metadata[names(to_base), "Responder"],
    donor     = metadata[names(to_base), "FMT_DonorID"],
    row.names = names(to_base),
    stringsAsFactors = FALSE
  )

  pdf(paste0("bray_curtis_", table_name, "_todonor.pdf"))
  print(ggplot(td, aes(x = timepoint, y = bray,
                       group = patientID, color = patientID)) +
          geom_line(aes(linetype = responder)) + geom_point(size = 0.8) +
          theme_bw() +
          theme(axis.text.x = element_text(angle = 45, vjust = 0.5)) +
          xlab("Time point") +
          ylab("Compositional distance (Bray-Curtis) to FMT donor"))
  dev.off()

  pdf(paste0("bray_curtis_", table_name, "_todonor_donorcolored.pdf"))
  print(ggplot(td, aes(x = timepoint, y = bray,
                       group = patientID, color = donor)) +
          geom_line(aes(linetype = responder)) + geom_point(size = 0.8) +
          theme_bw() +
          theme(axis.text.x = element_text(angle = 45, vjust = 0.5)) +
          xlab("Time point") +
          ylab("Compositional distance (Bray-Curtis) to FMT donor"))
  dev.off()

  pdf(paste0("bray_curtis_", table_name, "_tobaseline.pdf"))
  print(ggplot(tb, aes(x = timepoint, y = bray,
                       group = patientID, color = patientID)) +
          geom_line(aes(linetype = responder)) + geom_point(size = 0.8) +
          theme_bw() +
          theme(axis.text.x = element_text(angle = 45, vjust = 0.5)) +
          xlab("Time point") +
          ylab("Compositional distance (Bray-Curtis) to baseline"))
  dev.off()

  pdf(paste0("bray_curtis_", table_name, "_tobaseline_donorcolored.pdf"))
  print(ggplot(tb, aes(x = timepoint, y = bray,
                       group = patientID, color = donor)) +
          geom_line(aes(linetype = responder)) + geom_point(size = 0.8) +
          theme_bw() +
          theme(axis.text.x = element_text(angle = 45, vjust = 0.5)) +
          xlab("Time point") +
          ylab("Compositional distance (Bray-Curtis) to baseline"))
  dev.off()

  invisible(list(todonor = td, tobaseline = tb))
}

# Species
bray_curtis_s <- as.matrix(vegdist(otutable_s_r_filt, method = "bray"))
bray_s_tabs   <- plot_bray_trajectories(bray_curtis_s, "species")

# Kruskal-Wallis: distance-to-donor differs across donors?
kruskal.test(bray ~ donor,
             data = bray_s_tabs$todonor[
               rownames(bray_s_tabs$todonor) %in% samples_w34, ])
# Week-3/4 (species):  chi-sq = 5.282, df = 2, p = 0.07128
kruskal.test(bray ~ donor,
             data = bray_s_tabs$todonor[
               rownames(bray_s_tabs$todonor) %in% samples_m4, ])
# Month-4  (species):  chi-sq = 6.672, df = 2, p = 0.03557

# Genus (trajectories only; tests not run in the original analysis)
bray_curtis_g <- as.matrix(vegdist(otutable_g_r_filt, method = "bray"))
plot_bray_trajectories(bray_curtis_g, "genera")

# Family (trajectories only; tests not run in the original analysis)
bray_curtis_f <- as.matrix(vegdist(otutable_f_r_filt, method = "bray"))
plot_bray_trajectories(bray_curtis_f, "family")


# =============================================================================
# Section 4. Stratified analyses: sex and antibiotic pre-treatment
# =============================================================================

# --- Sex effect at baseline and at Week 3/4 (all patients).
adonis2(as.matrix(vegdist(otutable[table_baseline, ], method = "bray")) ~ Sex,
        data = metadata[table_baseline, ])
# Sex: df=1, R2=0.106, F=1.424, p=0.084
adonis2(as.matrix(vegdist(otutable[samples_w34, ], method = "bray")) ~ Sex,
        data = metadata[samples_w34, ])
# Sex: df=1, R2=0.070, F=0.982, p=0.441


# --- Sex effect restricted to the patients who did NOT receive antibiotics.
abno_baseline <- table_baseline[metadata[table_baseline, "Antibiotic_treatment"] == "No"]
abno_w34      <- samples_w34[metadata[samples_w34, "Antibiotic_treatment"] == "No"]

adonis2(as.matrix(vegdist(otutable[abno_baseline, ], method = "bray")) ~ Sex,
        data = metadata[abno_baseline, ])
# Sex: df=1, R2=0.151, F=1.241, p=0.268
adonis2(as.matrix(vegdist(otutable[abno_w34, ], method = "bray")) ~ Sex,
        data = metadata[abno_w34, ])
# Sex: df=1, R2=0.138, F=1.278, p=0.152


# --- Sex effect in the antibiotic-treated subgroup. NOTE: too few samples
#     for a stable permutation distribution; output flagged "permutations
#     < minperm; complete enumeration".
abyes_w34 <- samples_w34[metadata[samples_w34, "Antibiotic_treatment"] == "Yes"]
adonis2(as.matrix(vegdist(otutable[abyes_w34, ], method = "bray")) ~ Sex,
        data = metadata[abyes_w34, ])


# --- Distance-to-donor by antibiotic status at W4 and M4.
table_bray_todonor$antibiotics <- metadata[rownames(table_bray_todonor),
                                           "Antibiotic_treatment"]

ggsave_boxplot(table_bray_todonor[samples_w34, ],
               x = "antibiotics", y = "bray",
               xlab = "Antibiotic_treatment",
               ylab = "Compositional distance (Bray-Curtis) to FMT donor",
               out_file = "bray_curtis_asv_w4_todonor_antibiotictreatment.pdf")
ggsave_boxplot(table_bray_todonor[samples_m4, ],
               x = "antibiotics", y = "bray",
               xlab = "Antibiotic_treatment",
               ylab = "Compositional distance (Bray-Curtis) to FMT donor",
               out_file = "bray_curtis_asv_m4_todonor_antibiotictreatment.pdf")

t.test(bray ~ antibiotics, data = table_bray_todonor[samples_w34, ])
# t = 0.097, df = 9.88, p = 0.9247 (No 0.612 vs Yes 0.606)
t.test(bray ~ antibiotics, data = table_bray_todonor[samples_m4, ])
# t = 0.253, df = 7.99, p = 0.8069 (No 0.677 vs Yes 0.666)


# --- Within the antibiotic-treated group, R vs NR distance to donor.
abyes_w34 <- samples_w34[metadata[samples_w34, "Antibiotic_treatment"] == "Yes"]
abyes_m4  <- samples_m4 [metadata[samples_m4 , "Antibiotic_treatment"] == "Yes"]

ggsave_boxplot(table_bray_todonor[abyes_w34, ],
               x = "responder", y = "bray",
               xlab = "Antibiotic_treatment (Yes)",
               ylab = "Compositional distance (Bray-Curtis) to FMT donor",
               out_file = "bray_curtis_asv_w4_AntibioticsYes_todonor_responder.pdf")
ggsave_boxplot(table_bray_todonor[abyes_m4, ],
               x = "responder", y = "bray",
               xlab = "Antibiotic_treatment (Yes)",
               ylab = "Compositional distance (Bray-Curtis) to FMT donor",
               out_file = "bray_curtis_asv_m4_AntibioticsYes_todonor_responder.pdf")

t.test(bray ~ responder, data = table_bray_todonor[abyes_w34, ])
# t = -0.077, df = 3.00, p = 0.9435 (R 0.604 vs NR 0.610)
t.test(bray ~ responder, data = table_bray_todonor[abyes_m4, ])
# t =  0.281, df = 2.98, p = 0.7971 (R 0.669 vs NR 0.662)


# --- Within the antibiotic-treated group, R vs NR PCoA + PERMANOVA.
ot_4w_abyes <- otutable[abyes_w34, ]
m_4w_abyes  <- metadata[rownames(ot_4w_abyes), ]
bc_4w_abyes <- as.matrix(vegdist(ot_4w_abyes, method = "bray"))

pcoa_plot(bc_4w_abyes, m_4w_abyes, color_var = "Responder",
          out_file = "pcoa_otus_asv_4weeks_AntibioticsYes_respondersVsNonResponders.pdf")
adonis2(bc_4w_abyes ~ Responder, data = m_4w_abyes)
# Responder: df=1, R2=0.363, F=1.712, p=0.2 (n_perm=119)

ot_4m_abyes <- otutable[abyes_m4, ]
m_4m_abyes  <- metadata[rownames(ot_4m_abyes), ]
bc_4m_abyes <- as.matrix(vegdist(ot_4m_abyes, method = "bray"))
pcoa_plot(bc_4m_abyes, m_4m_abyes, color_var = "Responder",
          out_file = "pcoa_otus_asv_4months_AntibioticsYes_respondersVsNonResponders.pdf")
adonis2(bc_4m_abyes ~ Responder, data = m_4m_abyes)


# =============================================================================
# Section 5. Species-level differential abundance (Maaslin2)
#            Bacteroides ovatus and other species across time points
# =============================================================================
# Same Maaslin2 setup, but at species level. No significant associations were
# found at baseline, Week 3/4 or Month 4.

species_maaslin <- function(samples, label) {
  ot <- otutable_s[samples, ]
  m  <- metadata[rownames(ot), ]
  df <- data.frame(Responder = m[, "Responder"], row.names = rownames(ot))
  Maaslin2(input_data     = ot,
           input_metadata = df,
           output         = paste0("Maaslin2_s_", label, "_RespVsNonresp"),
           normalization  = "CLR",
           transform      = "NONE",
           reference      = "Responder,non-responder")
}

species_maaslin(samples_baseline, "baseline")
species_maaslin(samples_w34,      "4w")
species_maaslin(samples_m4,       "4m")


# =============================================================================
# Section 6. Firmicutes / Bacteroidetes ratio
# =============================================================================

firmicutes_rel    <- taxon_abundance_sum(otutable_r_filt_rel, taxonomies,
                                         "p__Firmicutes")
bacteroidetes_rel <- taxon_abundance_sum(otutable_r_filt_rel, taxonomies,
                                         "p__Bacteroidetes")
fb_ratio <- firmicutes_rel / bacteroidetes_rel  # per-sample F/B

# Helper: F/B ratio for a sample subset, plus the delta vs. each patient's
# baseline if a baseline sample exists.
fb_table <- function(samples) {
  out_vals  <- fb_ratio[samples]
  delta     <- vapply(samples, function(s) {
    patient <- sapply(strsplit(s, "\\."), "[", 1)
    base_id <- paste(patient, "Baseline", sep = ".")
    if (base_id %in% names(fb_ratio)) fb_ratio[s] - fb_ratio[base_id]
    else NA_real_
  }, numeric(1))
  data.frame(sample    = samples,
             fb        = unname(out_vals),
             fb_delta  = unname(delta),
             responder = metadata[samples, "Responder"],
             donor     = metadata[samples, "FMT_DonorID"],
             stringsAsFactors = FALSE)
}

fb_w4 <- fb_table(samples_w34)
fb_m4 <- fb_table(samples_m4)


# Week 3/4 raw F/B (no significant difference between R and NR).
ggplot(fb_w4, aes(x = responder, y = fb)) + geom_boxplot()
t.test(fb ~ responder, data = fb_w4)
# t = 0.414, df = 6.82, p = 0.691

# Week 3/4 F/B delta vs. baseline.
ggplot(fb_w4[!is.na(fb_w4$fb_delta), ], aes(x = responder, y = fb_delta)) +
  geom_boxplot()
t.test(fb_delta ~ responder, data = fb_w4)
# t = 0.666, df = 7.72, p = 0.5245

# Month-4 raw F/B
pdf("firm_bact_ratio_month4.pdf")
print(
  ggplot(fb_m4, aes(x = responder, y = fb)) + geom_boxplot() + theme_bw() +
    xlab("Responder") + ylab("Firmicutes / Bacteroidetes ratio at Month-4")
)
dev.off()
t.test(fb ~ responder, data = fb_m4)
# t = 1.083, df = 10.96, p = 0.302

# Month-4 F/B delta vs. baseline
pdf("firm_bact_ratio_diffBaseline_month4.pdf")
print(
  ggplot(fb_m4[!is.na(fb_m4$fb_delta), ], aes(x = responder, y = fb_delta)) +
    geom_boxplot() + theme_bw() + xlab("Responder") +
    ylab("Difference in Firm / Bact ratio at Month-4 from baseline")
)
dev.off()
t.test(fb_delta ~ responder, data = fb_m4)
# t = 0.861, df = 9.88, p = 0.4094


# =============================================================================
# Section 7. Clostridiales (order) and Clostridia (class) abundance
# =============================================================================

# --- Clostridiales (order level).
clostridiales_rel <- taxon_abundance_sum(otutable_r_filt_rel, taxonomies,
                                         "o__Clostridiales")

clost_w4 <- per_sample_taxon_change(samples_w34, clostridiales_rel)
clost_w4$responder <- metadata[clost_w4$sample, "Responder"]

t.test(value          ~ responder, data = clost_w4)
# t = -0.085, df = 9.78, p = 0.9341
t.test(delta_baseline ~ responder, data = clost_w4)
# t =  0.238, df = 9.95, p = 0.8167

clost_m4 <- per_sample_taxon_change(samples_m4, clostridiales_rel)
clost_m4$responder <- metadata[clost_m4$sample, "Responder"]

pdf("clostridiales_month4.pdf")
print(
  ggplot(clost_m4, aes(x = responder, y = value)) + geom_boxplot() +
    theme_bw() + xlab("Responder") + ylab("Clostridiales level at Month-4")
)
dev.off()
t.test(value ~ responder, data = clost_m4)
# t = 1.188, df = 9.82, p = 0.2628 (R 0.538 vs NR 0.454)

pdf("clostridiales_month4_tobaseline.pdf")
print(
  ggplot(clost_m4[!is.na(clost_m4$delta_baseline), ],
         aes(x = responder, y = delta_baseline)) + geom_boxplot() +
    theme_bw() + xlab("Responder") +
    ylab("Difference in Clostridiales level at Month-4 from baseline")
)
dev.off()
t.test(delta_baseline ~ responder, data = clost_m4)
# t = 0.706, df = 9.76, p = 0.4969


# --- Clostridia (class level).
clostridia_rel <- taxon_abundance_sum(otutable_r_filt_rel, taxonomies,
                                      "c__Clostridia")

clost_class_w4 <- per_sample_taxon_change(samples_w34, clostridia_rel)
clost_class_w4$responder <- metadata[clost_class_w4$sample, "Responder"]

t.test(value          ~ responder, data = clost_class_w4)
# t = -0.101, df = 9.80, p = 0.9217
t.test(delta_baseline ~ responder, data = clost_class_w4)
# t =  0.255, df =  9.87, p = 0.8042

clost_class_m4 <- per_sample_taxon_change(samples_m4, clostridia_rel)
clost_class_m4$responder <- metadata[clost_class_m4$sample, "Responder"]

pdf("clostridia_month4.pdf")
print(
  ggplot(clost_class_m4, aes(x = responder, y = value)) + geom_boxplot() +
    theme_bw() + xlab("Responder") + ylab("Clostridia level at Month-4")
)
dev.off()
t.test(value ~ responder, data = clost_class_m4)
# t = 1.165, df = 10.18, p = 0.2704 (R 0.542 vs NR 0.460)

pdf("clostridia_month4_tobaseline.pdf")
print(
  ggplot(clost_class_m4[!is.na(clost_class_m4$delta_baseline), ],
         aes(x = responder, y = delta_baseline)) + geom_boxplot() +
    theme_bw() + xlab("Responder") +
    ylab("Difference in Clostridia level at Month-4 from baseline")
)
dev.off()
t.test(delta_baseline ~ responder, data = clost_class_m4)
# t = 0.707, df = 9.76, p = 0.4963


# =============================================================================
# Section 8. Compositional differential abundance with ALDEx2
# =============================================================================
# ALDEx2 (Welch t and Wilcoxon on CLR-transformed Monte-Carlo replicates)
# applied at four taxonomic levels at Week 3/4 and Month 4. None reached
# significance after BH correction.

aldex_resp <- function(ot, samples, label) {
  ot_sub <- ot[samples, , drop = FALSE]
  zero   <- which(colSums(ot_sub) == 0)
  if (length(zero) > 0) ot_sub <- ot_sub[, -zero]
  res <- aldex(t(ot_sub),
               as.character(metadata[samples, "Responder"]),
               test = "t")
  message(label,
          ": min eBH (Welch) = ", round(min(res$we.eBH), 4),
          ", min eBH (Wilcoxon) = ", round(min(res$wi.eBH), 4))
  res
}

aldex_w34_asv     <- aldex_resp(otutable_r_filt, samples_w34, "ASV W3/4")
aldex_m4_asv      <- aldex_resp(otutable_r_filt, samples_m4,  "ASV M4")
# Best ASV hit at both time points: Blautia (Lachnospiraceae); not significant.
# Min Welch eBH: W3/4 = 0.835; M4 = 0.904. Min Wilcoxon eBH: W3/4 = 0.817; M4 = 0.924.

aldex_w34_species <- aldex_resp(otutable_s, samples_w34, "Species W3/4")
aldex_m4_species  <- aldex_resp(otutable_s, samples_m4,  "Species M4")
# Min Welch eBH: W3/4 = 0.920; M4 = 0.656.

aldex_w34_genus   <- aldex_resp(otutable_g, samples_w34, "Genus W3/4")
aldex_m4_genus    <- aldex_resp(otutable_g, samples_m4,  "Genus M4")
# Min Welch eBH: W3/4 = 0.382; M4 = 0.765.

aldex_w34_family  <- aldex_resp(otutable_f, samples_w34, "Family W3/4")
aldex_m4_family   <- aldex_resp(otutable_f, samples_m4,  "Family M4")
# Min Welch eBH: W3/4 = 0.706; M4 = 0.713.


# Reproducibility footer
sessionInfo()
