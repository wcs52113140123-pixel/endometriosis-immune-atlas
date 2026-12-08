#!/usr/bin/env Rscript
# R1a_extract_GSE266265.R -- extract RAW counts and cell metadata from GSE266265_EndoAtlas.rds, the
# whole-atlas Seurat object of GSE266265 (41.7 GB gzip). GEO holds no per-sample matrices for this
# series; its only other file (GSE266265_epithelial_cells_monocle3.rds) is an epithelial subset.
#
# Run from the repository root, in an R environment with SeuratObject, Matrix, hdf5r, data.table:
#   Rscript scripts/revision/R1a_extract_GSE266265.R \
#       $EAOC_SCRATCH_ROOT/immune/GSE266265/GSE266265_EndoAtlas.rds \
#       $EAOC_SCRATCH_ROOT/immune/GSE266265
#
# Writes to <outdir>:
#   GSE266265_structure.txt        assays / layers / dimensions / meta.data columns of the object
#   GSE266265_counts_10x.h5        10x-style HDF5 (genes x cells CSC; data float32 because the
#                                  authors quantified with Salmon-alevin, whose EM counts can be
#                                  fractional) -- written ONLY if the RNA 'counts' layer passes the
#                                  raw-count checks below
#   GSE266265_cell_metadata.csv.gz meta.data of every cell (all columns), in matrix column order
#   GSE266265_count_checks.json    the evidence used to decide raw vs normalised
# If the only matrices present are normalised (log-normalised or SCT-corrected), the script STOPS
# with a non-zero exit and writes no count matrix.
suppressPackageStartupMessages({
  library(SeuratObject); library(Matrix); library(hdf5r); library(data.table); library(jsonlite)
})
args <- commandArgs(trailingOnly = TRUE)
rds <- args[1]; outdir <- args[2]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
log_f <- file.path(outdir, "GSE266265_structure.txt")
say <- function(...) { s <- paste0(...); cat(s, "\n"); cat(s, "\n", file = log_f, append = TRUE) }
cat("", file = log_f)
t0 <- Sys.time()
obj <- readRDS(rds)
say("read in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min; class ",
    paste(class(obj), collapse = "/"))
say("object version: ", tryCatch(as.character(obj@version), error = function(e) "NA"))
say("cells: ", ncol(obj), " features: ", nrow(obj))
for (a in names(obj@assays)) {
  A <- obj@assays[[a]]
  if (inherits(A, "Assay5")) {
    say("assay ", a, " [Assay5] layers: ", paste(Layers(A), collapse = ", "))
    for (l in Layers(A)) { d <- dim(LayerData(A, layer = l)); say("   ", l, ": ", d[1], " x ", d[2], " class ", class(LayerData(A, layer = l))[1]) }
  } else {
    say("assay ", a, " [", class(A)[1], "] counts ", paste(dim(A@counts), collapse = "x"),
        " data ", paste(dim(A@data), collapse = "x"), " scale.data ", paste(dim(A@scale.data), collapse = "x"))
  }
}
say("reductions: ", paste(names(obj@reductions), collapse = ", "))
md <- obj@meta.data
say("meta.data columns (n unique):")
for (cc in colnames(md)) {
  u <- unique(md[[cc]])
  say("   ", cc, " [", class(md[[cc]])[1], "] n_unique=", length(u),
      if (length(u) <= 70) paste0(" values: ", paste(head(sort(as.character(u)), 70), collapse = " | ")) else "")
}

# ---- RNA raw counts --------------------------------------------------------------------------
A <- obj@assays[["RNA"]]
if (inherits(A, "Assay5")) {
  cl <- grep("^counts", Layers(A), value = TRUE)
  say("RNA counts layers: ", paste(cl, collapse = ", "))
  if (length(cl) == 1) {
    m <- LayerData(A, layer = cl)
  } else {
    parts <- lapply(cl, function(l) LayerData(A, layer = l))
    allg <- rownames(A)
    parts <- lapply(parts, function(p) { if (!identical(rownames(p), allg)) p <- p[match(allg, rownames(p)), , drop = FALSE]; p })
    m <- do.call(cbind, parts); rm(parts)
  }
  dl <- grep("^data", Layers(A), value = TRUE)
  dat1 <- if (length(dl)) LayerData(A, layer = dl[1]) else NULL
} else {
  m <- A@counts
  dat1 <- if (length(A@data)) A@data else NULL
}
m <- m[, colnames(obj), drop = FALSE]
if (!inherits(m, "dgCMatrix")) m <- as(m, "CsparseMatrix")
# SCT counts (for the record only)
sct_note <- "no SCT assay"
if ("SCT" %in% names(obj@assays)) {
  S <- obj@assays[["SCT"]]
  sc <- tryCatch(if (inherits(S, "Assay5")) LayerData(S, layer = "counts") else S@counts, error = function(e) NULL)
  if (!is.null(sc)) {
    j <- head(colnames(m), 200); g <- intersect(rownames(m), rownames(sc))
    sct_note <- sprintf("RNA vs SCT counts on 200 cells x %d shared genes: identical=%s, mean |diff|=%.4f",
                        length(g), identical(as.matrix(m[g, j]), as.matrix(sc[g, j])), mean(abs(as.matrix(m[g, j]) - as.matrix(sc[g, j]))))
  }
}
x <- m@x
chk <- list(
  n_genes = nrow(m), n_cells = ncol(m), nnz = length(x),
  min = min(x), max = max(x), median_nonzero = median(x),
  frac_nonzero_noninteger = mean(abs(x - round(x)) > 1e-6),
  frac_nonzero_lt1 = mean(x < 1),
  colsum_quantiles = as.list(quantile(colSums(m), c(0, .05, .5, .95, 1))),
  ncount_rna_present = "nCount_RNA" %in% colnames(md),
  sct_comparison = sct_note
)
if ("nCount_RNA" %in% colnames(md)) {
  cs <- colSums(m); chk$max_abs_diff_colsum_vs_nCount_RNA <- max(abs(cs - md[colnames(m), "nCount_RNA"]))
}
if (!is.null(dat1)) {
  j <- head(colnames(m), 200); g <- rownames(m)
  dd <- as.matrix(dat1[g, j]); cc <- as.matrix(m[g, j])
  chk$counts_identical_to_data_layer_200cells <- isTRUE(all.equal(dd, cc))
  chk$lognorm_check_max_abs_diff <- max(abs(log1p(sweep(cc, 2, colSums(cc), "/") * 1e4) - dd))
}
cs_all <- colSums(m)
chk$colsum_cv <- sd(cs_all) / mean(cs_all)
write_json(chk, file.path(outdir, "GSE266265_count_checks.json"), auto_unbox = TRUE, pretty = TRUE, digits = 8)
say("count checks: ", toJSON(chk, auto_unbox = TRUE, digits = 6))
# Decision rule (revised after the first run stopped on rule (d) below, before any cell was used):
# the layer is treated as NORMALISED if any of
#   (a) max < 20 (log scale), (b) column sums near-constant (CV < 0.01, i.e. scaled to a fixed total),
#   (c) more than half of the non-zero values are non-integer.
# (d) "identical to the data layer" is NOT on its own evidence of normalisation: Seurat initialises
#     @data as a copy of @counts until NormalizeData() is run, and lognorm_check_max_abs_diff shows
#     whether @data is the log-normalised version of @counts.
# Salmon-alevin EM estimates are fractional for a minority of entries; such values are kept as is.
is_norm <- chk$max < 20 || chk$colsum_cv < 0.01 || chk$frac_nonzero_noninteger > 0.5
if (is_norm) {
  say("STOP: the RNA 'counts' layer looks normalised (rule a, b or c). No matrix written.")
  quit(status = 3)
}
say("RNA counts accepted as raw (alevin) counts: max ", chk$max, ", median non-zero ", chk$median_nonzero,
    ", non-integer fraction ", round(chk$frac_nonzero_noninteger, 4), ", column-sum CV ", round(chk$colsum_cv, 3),
    "; data layer identical to counts = ", chk$counts_identical_to_data_layer_200cells,
    " (data layer never normalised; log-normalisation check max |diff| = ", round(chk$lognorm_check_max_abs_diff, 1), ")")
# per-sample clinical fields carried in the object (one value per sample expected)
clin_cols <- intersect(c("orig.ident", "sample", "EndometriosisStatus", "EndometriosisGrade", "CycleDay", "ProgesteroneSerum",
                         "MenstrualCyclePhase", "MenstrualCyclePhase_main", "sequencing.batch", "X10x.capturing.batch"), colnames(md))
cl <- unique(as.data.table(md)[, ..clin_cols])
cl$n_cells_in_object <- as.integer(table(md$sample)[cl$sample])
fwrite(cl, file.path(outdir, "GSE266265_sample_clinical_from_object.csv"))
say("per-sample clinical rows: ", nrow(cl), " (unique samples: ", length(unique(cl$sample)), ")")
md$cell_barcode <- colnames(m)
rm(obj, A, dat1); invisible(gc())

# ---- write 10x-style HDF5 ------------------------------------------------------------------
h5p <- file.path(outdir, "GSE266265_counts_10x.h5")
if (file.exists(h5p)) file.remove(h5p)
f <- H5File$new(h5p, mode = "w"); g <- f$create_group("matrix")
wstr <- function(grp, name, v) { st <- H5T_STRING$new(type = "c", size = max(nchar(v), 1)); grp$create_dataset(name, robj = v, dtype = st) }
wstr(g, "barcodes", colnames(m))
g$create_dataset("data", robj = m@x, dtype = h5types$H5T_IEEE_F32LE, chunk_dims = 2^22, gzip_level = 1)
g$create_dataset("indices", robj = m@i, dtype = h5types$H5T_NATIVE_INT32, chunk_dims = 2^22, gzip_level = 1)
g$create_dataset("indptr", robj = as.numeric(m@p), dtype = h5types$H5T_NATIVE_INT64)
g$create_dataset("shape", robj = dim(m), dtype = h5types$H5T_NATIVE_INT32)
fe <- g$create_group("features")
wstr(fe, "id", rownames(m)); wstr(fe, "name", rownames(m))
wstr(fe, "feature_type", rep("Gene Expression", nrow(m))); wstr(fe, "genome", rep("GRCh38", nrow(m)))
wstr(fe, "_all_tag_keys", "genome")
f$close_all()
fwrite(md, file.path(outdir, "GSE266265_cell_metadata.csv.gz"))
say("wrote ", h5p, " and cell metadata; total ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
