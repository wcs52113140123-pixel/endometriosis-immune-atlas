#!/usr/bin/env Rscript
# R2a_cycle_reference_pseudobulk.R -- pseudobulk counts of the S7 cycle-phase reference
# (Wang et al. 2020 Nat Med, GSE111976, 10x dataset): sum of UMI counts per donor x compartment
# (stromal fibroblasts; unciliated epithelium = "Unciliated epithelia 1" + "Unciliated epithelia 2").
# The C1 dataset is a plain CSV and is pseudobulked in R2b_cycle_phase_classifier.py.
#
#   Rscript scripts/revision/R2a_cycle_reference_pseudobulk.R <GSE111976 dir>
# needs GSE111976_ct_endo_10x.rds (gunzipped once: the GEO file is gzip over a gzip-compressed RDS)
# and GSE111976_summary_10x_day_donor_ctype.csv.gz; writes ref10x_pseudobulk.csv.gz there.
suppressPackageStartupMessages({library(Matrix); library(data.table)})
d <- commandArgs(trailingOnly = TRUE)[1]
x <- readRDS(file.path(d, "GSE111976_ct_endo_10x.rds"))
ann <- fread(file.path(d, "GSE111976_summary_10x_day_donor_ctype.csv.gz"))
setnames(ann, 1, "cell")
ann <- ann[cell %in% colnames(x)]
ann[, compartment := fifelse(cell_type == "Stromal fibroblasts", "stromal",
                     fifelse(cell_type %in% c("Unciliated epithelia 1", "Unciliated epithelia 2"), "epithelial", NA_character_))]
ann <- ann[!is.na(compartment)]
ann[, key := paste(donor, compartment, sep = "|")]
keys <- sort(unique(ann$key))
M <- sapply(keys, function(k) Matrix::rowSums(x[, ann[key == k, cell], drop = FALSE]))
out <- data.table(gene = rownames(x), M)
fwrite(out, file.path(d, "ref10x_pseudobulk.csv.gz"))
ncell <- ann[, .N, by = .(donor, compartment)]
fwrite(ncell, file.path(d, "ref10x_pseudobulk_ncells.csv"))
cat("pseudobulks:", length(keys), "genes:", nrow(x), "\n")
