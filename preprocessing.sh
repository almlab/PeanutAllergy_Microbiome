#!/usr/bin/env bash
# =============================================================================
# preprocessing.sh
#
# Qiime2 preprocessing pipeline for the mouse FMT 16S rRNA dataset.
# Extracts the DADA2 feature table and the taxonomic classification, and
# produces collapsed tables at species, genus and family ranks for use by
# the R scripts in this repository.
#
# The same exports were done for the human cohort against its own Qiime2
# artifacts; only the file names differ.
#
# Requirements:
#   - Qiime2 (tested with 2019.1)
#   - biom-format command-line tool (bundled with Qiime2)
#
# Usage:
#   conda activate qiime2-2019.1
#   bash preprocessing.sh
#
# Expected inputs (in the working directory):
#   feature-table.Mice_FMT.biom
#   feature-table_Mice_FMT.qza
#   rep-seqs-dada2.Mice_FMT.taxonomy.qza
# =============================================================================

set -euo pipefail

# ----------------------------- ASV feature table -----------------------------

# Convert the raw DADA2 biom table to a tab-separated text file readable by R.
biom convert \
    -i feature-table.Mice_FMT.biom \
    -o feature-table.Mice_FMT.tsv \
    --to-tsv

# Export the per-ASV taxonomic assignments.
qiime tools export \
    --input-path  rep-seqs-dada2.Mice_FMT.taxonomy.qza \
    --output-path .
mv taxonomy.tsv rep-seqs-dada2.Mice_FMT.taxonomy.txt


# ----------------------------- Collapsed tables ------------------------------
# qiime taxa collapse aggregates the ASV feature table at a given taxonomic
# level (--p-level: 7 = species, 6 = genus, 5 = family, etc.).

collapse_level () {
    local level=$1
    local label="rank${level}"

    qiime taxa collapse \
        --i-table          feature-table_Mice_FMT.qza \
        --i-taxonomy       rep-seqs-dada2.Mice_FMT.taxonomy.qza \
        --p-level          "${level}" \
        --o-collapsed-table "feature-table.Mice_FMT_${label}.qza"

    qiime tools export \
        --input-path  "feature-table.Mice_FMT_${label}.qza" \
        --output-path .
    mv feature-table.biom "feature-table.Mice_FMT_${label}.biom"

    biom convert \
        -i "feature-table.Mice_FMT_${label}.biom" \
        -o "feature-table.Mice_FMT_${label}.tsv" \
        --to-tsv
}

# Species (rank 7), genus (rank 6), family (rank 5).
collapse_level 7
collapse_level 6
collapse_level 5

echo "Done. Exported tables:"
ls -1 feature-table.Mice_FMT*.tsv
