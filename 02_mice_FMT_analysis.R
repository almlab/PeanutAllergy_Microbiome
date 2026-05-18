# =============================================================================
# 02_mice_FMT_analysis.R
#
# 16S rRNA microbiome analysis of the germ-free mouse FMT experiments
# (follow-up to the human peanut-allergy FMT trial).
#
# Three independent experiments were carried out, each transferring stool
# from a defined set of human patients into germ-free mice:
#   Experiment 1: Responders vs. Non-responders, 4 months after FMT.
#   Experiment 2: Responders only, paired baseline vs. 4 months samples.
#   Experiment 3: Non-responders only, paired baseline vs. 4 months samples.
#
# Mice were sampled before sensitization (BS) and at the experimental
# endpoint (EP) after peanut challenge. The script tests for compositional
# differences associated with donor responder status, donor time-point,
# and their interactions, controlling for cage / patient when relevant.
#
# Tables are typically loaded at genus level (rank6); set the `rank` variable
# below to switch to species (rank7) or ASV (empty string).
#
# Author: Mathieu Groussin
# =============================================================================


# ----------------------------- Libraries -------------------------------------

library(vegan)
library(ggplot2)
library(ape)
library(Maaslin2)
library(egg)
library(grid)
library(seqinr)

source("R/helpers.R")


# ----------------------------- Configuration ---------------------------------

# Taxonomic rank suffix used in the Qiime2-exported file names.
#   ""       -> ASV-level (raw feature table)
#   "_rank6" -> genus level (qiime taxa collapse, p-level 6)
#   "_rank7" -> species level (qiime taxa collapse, p-level 7)
rank <- "_rank6"

# Working directory (Qiime2 export folder for the mouse cohort).
# setwd("/path/to/Rima/Mice_FMT_exp_2022/Qiime2")


# ----------------------------- Data loading ----------------------------------

otus <- read.table(paste0("feature-table.Mice_FMT", rank, ".tsv"),
                   header = TRUE, row.names = 1, sep = "\t",
                   stringsAsFactors = FALSE)
otus <- t(otus)  # samples in rows

metadata <- read.table("../metadata_Mice_FMT_exp_2022.txt",
                       header = TRUE, sep = "\t", row.names = 1,
                       stringsAsFactors = FALSE)

# Drop the "5th" cage/run (sequencing artefact / failed batch).
otus     <- otus[-grep("5th", rownames(otus)), ]
metadata <- metadata[-grep("5th", rownames(metadata)), ]

# Coerce key categorical variables.
metadata$Responder       <- as.factor(metadata$Responder)
metadata$TimePoint_human <- as.factor(metadata$TimePoint_human)
metadata$TimePoint_mice  <- as.factor(metadata$TimePoint_mice)

otus <- otus[rownames(metadata), ]

# Per-feature taxonomy
taxonomies <- read.table("rep-seqs-dada2.Mice_FMT.taxonomy.txt",
                         sep = "\t", row.names = 1, header = TRUE)


# Split by experiment for the within-experiment analyses below.
otus_1 <- otus[metadata$Experiment == 1, ]; metadata_1 <- metadata[rownames(otus_1), ]
otus_2 <- otus[metadata$Experiment == 2, ]; metadata_2 <- metadata[rownames(otus_2), ]
otus_3 <- otus[metadata$Experiment == 3, ]; metadata_3 <- metadata[rownames(otus_3), ]


# Persist the cleaned tables and sequence FASTA for sharing.
write.table(otus, file = "asv-feature-table_mice.tsv",
            sep = "\t", quote = FALSE, col.names = NA)
write.table(taxonomies[colnames(otus), ], file = "taxonomy_final_mice.tsv",
            sep = "\t", quote = FALSE, col.names = NA)

asvsqs <- read.fasta("dna-sequences_Mice_FMT.fasta")
write.fasta(sequences = asvsqs[colnames(otus)],
            names     = colnames(otus),
            file.out  = "asv-sequences_mice.fasta",
            open = "w", nbchar = 300, as.string = FALSE)


# When working at ASV level the feature IDs are hashes; this helper relabels
# them to their taxonomic assignment so the Maaslin2 output stays readable.
maybe_relabel <- function(ot) {
  if (rank == "") colnames(ot) <- taxonomies[colnames(ot), "Taxon"]
  ot
}

# Wrapper around run_responder_comparison() that adds the rank suffix to
# every output file name automatically.
compare_groups <- function(ot, meta, group_var, reference, prefix,
                           random_eff = NULL) {
  run_responder_comparison(otu_table  = maybe_relabel(ot),
                           metadata   = meta,
                           group_var  = group_var,
                           reference  = reference,
                           out_prefix = paste0(prefix, rank),
                           random_eff = random_eff)
}


# =============================================================================
# Experiment 1. Responders vs. Non-responders (4 months after FMT)
# =============================================================================

# --- Before sensitization (BS).
ot_1_bs <- otus_1[metadata_1$TimePoint_mice == "BS", ]
compare_groups(ot_1_bs, metadata_1,
               group_var  = "Responder",
               reference  = "NR",
               prefix     = "otus_1_bs")

# --- At endpoint (EP).
ot_1_ep <- otus_1[metadata_1$TimePoint_mice == "EP", ]
compare_groups(ot_1_ep, metadata_1,
               group_var  = "Responder",
               reference  = "NR",
               prefix     = "otus_1_ep")


# =============================================================================
# Batch-effect controls
# =============================================================================
# Compare R from one experimental batch against NR from a different batch.
# If R-vs-NR signal is driven by the human donor (rather than by run-to-run
# differences) we expect significance to survive these cross-batch tests.

# --- R from Exp2 vs NR from Exp1, at BS and EP, donor time-point = 4M.
sel_resp_e2 <- function(tp_mice) {
  rownames(metadata)[metadata$TimePoint_mice == tp_mice &
                     metadata$Experiment == "2" &
                     metadata$Responder == "R" &
                     metadata$TimePoint_human == "4M"]
}
sel_nresp_e1 <- function(tp_mice) {
  rownames(metadata)[metadata$TimePoint_mice == tp_mice &
                     metadata$Experiment == "1" &
                     metadata$Responder == "NR" &
                     metadata$TimePoint_human == "4M"]
}

ot_bs_c_1 <- otus[c(sel_resp_e2("BS"), sel_nresp_e1("BS")), ]
compare_groups(ot_bs_c_1, metadata,
               group_var = "Responder", reference = "NR",
               prefix    = "otus_bs_c_1")

ot_ep_c_1 <- otus[c(sel_resp_e2("EP"), sel_nresp_e1("EP")), ]
compare_groups(ot_ep_c_1, metadata,
               group_var = "Responder", reference = "NR",
               prefix    = "otus_ep_c_1")


# --- R from Exp1 vs NR from Exp3, at BS and EP, donor time-point = 4M.
sel_resp_e1 <- function(tp_mice) {
  rownames(metadata)[metadata$TimePoint_mice == tp_mice &
                     metadata$Experiment == "1" &
                     metadata$Responder == "R" &
                     metadata$TimePoint_human == "4M"]
}
sel_nresp_e3 <- function(tp_mice) {
  rownames(metadata)[metadata$TimePoint_mice == tp_mice &
                     metadata$Experiment == "3" &
                     metadata$Responder == "NR" &
                     metadata$TimePoint_human == "4M"]
}

ot_bs_c_2 <- otus[c(sel_resp_e1("BS"), sel_nresp_e3("BS")), ]
compare_groups(ot_bs_c_2, metadata,
               group_var = "Responder", reference = "NR",
               prefix    = "otus_bs_c_2")

ot_ep_c_2 <- otus[c(sel_resp_e1("EP"), sel_nresp_e3("EP")), ]
compare_groups(ot_ep_c_2, metadata,
               group_var = "Responder", reference = "NR",
               prefix    = "otus_ep_c_2")


# =============================================================================
# Experiment 2. Baseline vs. 4-month donor sample (Responders only)
# =============================================================================
# Same recipients (mice) but the donor time-point varies. Tests whether the
# donor's gut composition before vs. after immunotherapy transfers a
# different community to the mice.

ot_2_bs <- otus_2[metadata_2$TimePoint_mice == "BS", ]
compare_groups(ot_2_bs, metadata_2,
               group_var = "TimePoint_human", reference = "BL",
               prefix    = "otus_2_bs")

ot_2_ep <- otus_2[metadata_2$TimePoint_mice == "EP", ]
compare_groups(ot_2_ep, metadata_2,
               group_var = "TimePoint_human", reference = "BL",
               prefix    = "otus_2_ep")


# =============================================================================
# Experiment 3. Baseline vs. 4-month donor sample (Non-responders only)
# =============================================================================

ot_3_bs <- otus_3[metadata_3$TimePoint_mice == "BS", ]
compare_groups(ot_3_bs, metadata_3,
               group_var = "TimePoint_human", reference = "BL",
               prefix    = "otus_3_bs")

ot_3_ep <- otus_3[metadata_3$TimePoint_mice == "EP", ]
# Drop a known outlier sample from this comparison.
ot_3_ep <- ot_3_ep[rownames(ot_3_ep) != "NR_4M_5_EP_bis", ]
compare_groups(ot_3_ep, metadata_3,
               group_var = "TimePoint_human", reference = "BL",
               prefix    = "otus_3_ep")


# =============================================================================
# Longitudinal comparisons: BS vs. EP within R/NR x BL/4M conditions
# =============================================================================
# For each (Responder, donor TimePoint_human) condition, compare the mouse
# microbiome before sensitization vs. at the experimental endpoint, treating
# the human patient (and sometimes the experiment) as a random effect.

# --- Responders, donor BL: BS vs EP.
ot_1vs2 <- otus[metadata$TimePoint_human == "BL" & metadata$Responder == "R", ]
compare_groups(ot_1vs2, metadata,
               group_var  = "TimePoint_mice", reference = "BS",
               prefix     = "otus_1vs2",
               random_eff = c("Patient"))

# --- Responders, donor 4M: BS vs EP.
ot_3vs4 <- otus[metadata$TimePoint_human == "4M" & metadata$Responder == "R", ]
compare_groups(ot_3vs4, metadata,
               group_var  = "TimePoint_mice", reference = "BS",
               prefix     = "otus_3vs4",
               random_eff = c("Patient", "Experiment"))

# --- Non-responders, donor BL: BS vs EP. Drop all-zero features after subset.
ot_5vs6 <- otus[metadata$TimePoint_human == "BL" & metadata$Responder == "NR", ]
ot_5vs6 <- ot_5vs6[, colSums(ot_5vs6) > 0]
compare_groups(ot_5vs6, metadata,
               group_var  = "TimePoint_mice", reference = "BS",
               prefix     = "otus_5vs6",
               random_eff = c("Patient"))

# --- Non-responders, donor 4M: BS vs EP.
ot_7vs8 <- otus[metadata$TimePoint_human == "4M" & metadata$Responder == "NR", ]
compare_groups(ot_7vs8, metadata,
               group_var  = "TimePoint_mice", reference = "BS",
               prefix     = "otus_7vs8",
               random_eff = c("Patient", "Experiment"))


# =============================================================================
# Four-way comparison: Responder x donor time-point, at BS and at EP
# =============================================================================
# Combine R/NR and BL/4M into a single 4-level factor (newvar) and ask which
# combinations differ. Also a 2-factor design with the interaction term.

build_newvar <- function(meta_sub) {
  factor(paste(meta_sub$Responder, meta_sub$TimePoint_human, sep = "_"),
         levels = c("NR_BL", "NR_4M", "R_BL", "R_4M"))
}

# --- BS samples, conditions 1 (R_BL) / 3 (R_4M) / 5 (NR_BL) / 7 (NR_4M).
ot_bs_all <- otus[metadata$TimePoint_mice == "BS", ]
ot_bs_all <- ot_bs_all[!grepl("_bis", rownames(ot_bs_all)), ]

meta_bs_all <- metadata[rownames(ot_bs_all), ]
meta_bs_all$newvar <- build_newvar(meta_bs_all)

compare_groups(ot_bs_all, meta_bs_all,
               group_var = "newvar", reference = "NR_BL",
               prefix    = "otus_1vs3vs5vs7")

# Two-factor model with interaction:
adonis2(as.matrix(vegdist(maybe_relabel(ot_bs_all), method = "bray")) ~
          TimePoint_human * Responder, data = meta_bs_all)
# TimePoint_human            df=1, R2=0.117, F=3.755, p=0.004 **
# Responder                  df=1, R2=0.165, F=5.302, p=0.001 ***
# TimePoint_human:Responder  df=1, R2=0.066, F=2.132, p=0.058 .


# --- EP samples, conditions 2/4/6/8 (same coding, EP time-point).
ot_ep_all <- otus[metadata$TimePoint_mice == "EP", ]
ot_ep_all <- ot_ep_all[!grepl("_bis", rownames(ot_ep_all)), ]

meta_ep_all <- metadata[rownames(ot_ep_all), ]
meta_ep_all$newvar <- build_newvar(meta_ep_all)

compare_groups(ot_ep_all, meta_ep_all,
               group_var = "newvar", reference = "NR_BL",
               prefix    = "otus_2vs4vs6vs8")

# Two-factor model with interaction:
adonis2(as.matrix(vegdist(maybe_relabel(ot_ep_all), method = "bray")) ~
          TimePoint_human * Responder, data = meta_ep_all)
# TimePoint_human            df=1, R2=0.326, F=12.440, p=0.001 ***
# Responder                  df=1, R2=0.101, F= 3.846, p=0.013 *
# TimePoint_human:Responder  df=1, R2=0.024, F= 0.919, p=0.433


# =============================================================================
# All-samples R vs. NR comparisons, pooling across experiments
# =============================================================================

# --- BS, donor TimePoint_human == 4M, all experiments combined.
ot_all_4m_bs <- otus[metadata$TimePoint_mice  == "BS" &
                     metadata$TimePoint_human == "4M", ]
compare_groups(ot_all_4m_bs, metadata,
               group_var  = "Responder", reference = "NR",
               prefix     = "otus_respNonresp_all_4m_bs",
               random_eff = c("Patient"))

# --- BS, donor TimePoint_human == BL, all experiments combined.
ot_all_bl_bs <- otus[metadata$TimePoint_mice  == "BS" &
                     metadata$TimePoint_human == "BL", ]
compare_groups(ot_all_bl_bs, metadata,
               group_var = "Responder", reference = "NR",
               prefix    = "otus_respNonresp_all_baseline_bs")


# Reproducibility footer
sessionInfo()
