#!/usr/bin/env python
"""[22b: case-insensitive recheck of 'are AP-1 / HIF-target genes Tangram training genes?'. Script 22 compared upper-case symbols with the lower-case train_genes_df index, so its check never matched (all False).]
Run: OMP_NUM_THREADS=2 python -I 22b_training_gene_check.py > results/22b_training_gene_check.log"""
import anndata as ad
mp = ad.read_h5ad("/path/to/nextflow_work/64/e5e40b48760e496290e3c8185a32e5/at10_4a_mapping.h5ad", backed="r")
idx = {str(g).upper() for g in mp.uns["train_genes_df"].index}; print("n training genes:", len(idx))
ap1 = "FOS FOSB JUN JUNB JUND FOSL1 FOSL2 ATF3".split(); hif = "VEGFA LDHA PGK1 BNIP3 SLC2A1 ENO1 ADM NDRG1 ERO1A PDK1 BNIP3L CA9".split()
print("AP-1:", {g: g in idx for g in ap1}); print("HIF targets:", {g: g in idx for g in hif})
