# 104: SPONGE (List 2019) on TCGA-GBM (cBioPortal gbm_tcga_pub, 198 paired tumours, Agilent mRNA + Agilent miRNA arrays).
# Prior = canonical_mir_gene_candidates.tsv restricted to rows with source mirtarbase and/or targetscan (mircode-only and lncbase-only rows dropped).
# Gene ids stay HGNC symbols (SPONGE does not need ENSG); ENSG/symbol matching to SPONGEdb is done in 105_sponge_tcga_gbm_check.py.
# Usage (via Rscript 104_sponge_tcga_gbm.R / 104b_sponge_tcga_gbm_allsources.sbatch): Rscript 104_sponge_tcga_gbm.R <outdir> <n_cores> [source_regex, default "mirtarbase|targetscan"; "ALL" = whole prior file, no source filter]
# Stages are cached as RDS in <outdir> so a rerun resumes. Log: results/104_sponge_tcga_gbm.log
suppressMessages({library(SPONGE); library(data.table); library(doParallel); library(miRBaseConverter)})
a <- commandArgs(TRUE); out <- a[1]; nc <- as.integer(a[2]); dir.create(out, showWarnings=FALSE, recursive=TRUE)
SRC <- if (length(a) >= 3) a[3] else "mirtarbase|targetscan"
set.seed(1)
D <- "/path/to/swarm_data/01_raw_data/human_brain_glioblastoma/tcga_gbm_cbioportal"
PRIOR <- "/path/to/SWARM/canonical_mir_gene_candidates.tsv"
cat("start", format(Sys.time()), "cores", nc, "SPONGE", as.character(packageVersion("SPONGE")), "\n")
registerDoParallel(nc)

## --- 1. expression ---------------------------------------------------------
if (!file.exists(file.path(out, "stage1_inputs.rds"))) {
  g <- fread(file.path(D, "pub_mrna_agilent.txt")); m <- fread(file.path(D, "pub_data_mirna.txt"))
  cat("mRNA raw", nrow(g), "x", ncol(g)-1, "| miRNA raw", nrow(m), "x", ncol(m)-1, "\n")
  gm <- as.matrix(g[, -1]); rownames(gm) <- g[[1]]; mm <- as.matrix(m[, -1]); rownames(mm) <- m[[1]]
  gm <- gm[rownames(gm) != "" & !is.na(rownames(gm)), ]
  # duplicated symbols: average
  if (anyDuplicated(rownames(gm))) { cat("duplicated gene symbols:", sum(duplicated(rownames(gm))), "-> averaged\n"); gm <- rowsum(gm, rownames(gm)) / as.vector(table(rownames(gm))[unique(rownames(gm))][rownames(rowsum(gm, rownames(gm)))]) }
  gm <- gm[rowSums(is.na(gm)) == 0, ]
  mm <- mm[grepl("^hsa-", rownames(mm)), ]; mm <- mm[rowSums(is.na(mm)) == 0, ]
  s <- intersect(colnames(gm), colnames(mm)); cat("paired samples:", length(s), "\n")
  gm <- t(gm[, s]); mm <- t(mm[, s])
  # miRNA names array -> miRBase v22 mature names (prior uses -3p/-5p names)
  mn <- colnames(mm); ver <- tryCatch(checkMiRNAVersion(mn, verbose=FALSE), error=function(e) NA); cat("detected miRBase version:", ver, "\n")
  cv <- miRNAVersionConvert(mn, targetVersion="v22", exact=TRUE)
  cat("converted:", sum(!is.na(cv$TargetName)), "of", length(mn), "\n")
  newn <- ifelse(is.na(cv$TargetName), mn, cv$TargetName); colnames(mm) <- newn
  mm <- mm[, !duplicated(colnames(mm)), drop=FALSE]
  write.csv(data.frame(array_name=mn, v22_name=newn), file.path(out, "mirna_name_conversion.csv"), row.names=FALSE)
  saveRDS(list(gene_expr=gm, mir_expr=mm), file.path(out, "stage1_inputs.rds"))
}
x <- readRDS(file.path(out, "stage1_inputs.rds")); gene_expr <- x$gene_expr; mir_expr <- x$mir_expr
cat("genes", ncol(gene_expr), "miRNAs", ncol(mir_expr), "samples", nrow(gene_expr), "\n")

## --- 2. prior -> binary gene x miRNA matrix --------------------------------
p <- fread(PRIOR); cat("prior rows", nrow(p), "\n")
if (SRC != "ALL") p <- p[grepl(SRC, sources)]; cat("source filter:", SRC, "| rows kept:", nrow(p), "\n")
p <- p[target_symbol %in% colnames(gene_expr) & mirna %in% colnames(mir_expr)]
cat("rows with measured gene+miRNA:", nrow(p), "| genes", uniqueN(p$target_symbol), "miRNAs", uniqueN(p$mirna), "\n")
cat("array miRNAs with a prior entry:", uniqueN(p$mirna), "of", ncol(mir_expr), "\n")
for (k in c("hsa-miR-181a-5p","hsa-miR-181b-5p","hsa-miR-181c-5p","hsa-miR-181d-5p","hsa-miR-10b-5p","hsa-miR-21-5p")) cat(k, "in array:", k %in% colnames(mir_expr), "| prior targets:", sum(p$mirna == k), "\n")
gs <- sort(unique(p$target_symbol)); ms <- sort(unique(p$mirna))
pm <- matrix(0, length(gs), length(ms), dimnames=list(gs, ms)); pm[cbind(match(p$target_symbol, gs), match(p$mirna, ms))] <- 1
gene_expr <- gene_expr[, gs]; mir_expr <- mir_expr[, ms]
gene_expr <- gene_expr[, apply(gene_expr, 2, sd) > 0]; pm <- pm[colnames(gene_expr), ]
cat("final: genes", ncol(gene_expr), "miRNAs", ncol(mir_expr), "prior pairs", sum(pm), "\n")

## --- 3. elastic net candidate filter ---------------------------------------
f2 <- file.path(out, "stage3_candidates.rds")
if (!file.exists(f2)) {
  cand <- sponge_gene_miRNA_interaction_filter(gene_expr=gene_expr, mir_expr=mir_expr, mir_predicted_targets=pm, elastic.net=TRUE, F.test=TRUE, F.test.p.adj.threshold=0.05,
                                               coefficient.threshold=-0.05, coefficient.direction="<", log.level="INFO", random_seed=1, parallel.chunks=100)
  saveRDS(cand, f2)
}
cand <- readRDS(f2); cat("genes with >=1 candidate miRNA:", sum(lengths(cand) > 0), "| mean miRNAs/gene", mean(lengths(cand[lengths(cand) > 0])), "\n"); flush.console()

## --- 4. SPONGE ceRNA interaction scores ------------------------------------
f3 <- file.path(out, "stage4_sponge.rds")
if (!file.exists(f3)) {
  res <- sponge(gene_expr=gene_expr, mir_expr=mir_expr, mir_interactions=cand, log.level="INFO", log.every.n=1e6, min.cor=0.1, parallel.chunks=1000, random_seed=1)
  saveRDS(res, f3)
}
res <- readRDS(f3); cat("candidate ceRNA pairs (before p-values):", nrow(res), "\n"); flush.console()

## --- 5. null model + p-values ----------------------------------------------
f4 <- file.path(out, "stage5_nullmodel.rds")
if (!file.exists(f4)) saveRDS(sponge_build_null_model(number_of_datasets=1e5, number_of_samples=nrow(gene_expr), log.level="INFO"), f4)
nm <- readRDS(f4)
pv <- sponge_compute_p_values(sponge_result=res, null_model=nm)
saveRDS(pv, file.path(out, "stage6_pvalues.rds"))
sig <- pv[pv$p.adj < 0.05, ]; cat("ceRNA edges FDR<0.05:", nrow(sig), "| mscor>=0.1:", sum(sig$mscor >= 0.1), "| mscor>=0.3:", sum(sig$mscor >= 0.3), "\n")
fwrite(pv, file.path(out, "sponge_tcga_gbm_interactionNetwork_all.csv.gz")); fwrite(sig, file.path(out, "sponge_tcga_gbm_interactionNetwork_fdr05.csv.gz"))
cat("done", format(Sys.time()), "\n")
