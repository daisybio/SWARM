#!/usr/bin/env Rscript
# [158: per-nucleus Tn5 footprint export, at10_4a]
# Signac GetFootprintData returns footprints averaged per cell type. To test sub-groups of a cell type
# (e.g. nuclei mapped near vs far from the PROGENy-Hypoxia hotspot) the per-nucleus insertion rows are needed.
# Reads the dissociated RDS of the pipeline's FOOTPRINTING step; no new Footprint() call.
# For each selected motif key footprint_<id> in positionEnrichment: rows = cell barcodes (+ 'expected' and 'motif' rows),
# columns = positions. Writes
#   results/footprints_ap1/158_fp_cells_<motif>.csv.gz  (barcode + one column per position; 'expected'/'motif' rows dropped)
#   results/footprints_ap1/158_fp_expected.csv          (motif, position, expected)  = Tn5 bias row of each key
#   results/footprints_ap1/158_fp_cell_meta.csv         (barcode, annotation_coarse)
# Run (Docker):
#   docker run --rm --platform linux/amd64 -v "$PWD":/w -w /w ghcr.io/annikafomm/swarm_nextflow/multiome:main \
#     Rscript use_cases/gbm/analysis/158_footprint_per_nucleus_export.R
suppressPackageStartupMessages({ library(Seurat); library(Signac) })

args <- commandArgs(trailingOnly = TRUE)
rds <- if (length(args) >= 1) args[1] else
  "/path/to/nextflow_work/7d/fb539c5153d397dac2db3e8f5fafe2/at10_4a_footprinting_dissociated.rds"
outdir <- if (length(args) >= 2) args[2] else "use_cases/gbm/analysis/results/footprints_ap1"
group_col <- "annotation_coarse"
assay <- "peaks"
motifs <- c("MA0478.2", "MA1130.2", "MA1128.2", "MA1141.2", "MA0490.3", "MA1634.2", "MA0462.3",   # AP-1
            "MA0670.2", "MA1100.3", "MA1109.2", "MA0081.3", "MA0687.2")                         # controls

message("Reading ", rds)
obj <- readRDS(rds)
if (!assay %in% names(obj@assays)) assay <- DefaultAssay(obj)
pe <- obj[[assay]]@positionEnrichment
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
exp_rows <- list()
for (m in motifs) {
  k <- paste0("footprint_", m)
  if (!k %in% names(pe)) { message("missing: ", k); next }
  x <- as.matrix(pe[[k]])
  pos <- as.integer(colnames(x))
  if (anyNA(pos)) pos <- seq_len(ncol(x)) - (ncol(x) + 1) / 2   # fall back to centred index
  exp_rows[[m]] <- data.frame(motif = m, position = pos, expected = as.numeric(x["expected", ]))
  cells <- x[!rownames(x) %in% c("expected", "motif"), , drop = FALSE]
  df <- data.frame(barcode = rownames(cells), cells, check.names = FALSE)
  colnames(df) <- c("barcode", pos)
  f <- file.path(outdir, paste0("158_fp_cells_", m, ".csv.gz"))
  con <- gzfile(f, "w"); write.csv(df, con, row.names = FALSE); close(con)
  message(m, ": ", nrow(cells), " cells x ", ncol(cells), " positions -> ", f)
}
write.csv(do.call(rbind, exp_rows), file.path(outdir, "158_fp_expected.csv"), row.names = FALSE)
meta <- data.frame(barcode = colnames(obj), annotation_coarse = as.character(obj@meta.data[[group_col]]))
write.csv(meta, file.path(outdir, "158_fp_cell_meta.csv"), row.names = FALSE)
message("Wrote expected + meta (", nrow(meta), " cells)")
