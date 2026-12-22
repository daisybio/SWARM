#!/usr/bin/env python
"""[33: are the served spot-level chromVAR scores a weighted SUM (C %*% M, as in swarm_nextflow bin/spatial_projection.R) or a weighted MEAN (as its doc comment says)? at10_4a]
Compares the served mapped obsm chromvar scores with M.T @ C (sum) and (M.T @ C)/mass (mean), and reports corr(served motif score, mass).
Run: OMP_NUM_THREADS=2 python -I 33_chromvar_projection_check.py > results/33_chromvar_projection_check.log"""
import numpy as np, pandas as pd, anndata as ad
W = "/path/to/nextflow_work/"; D = "/path/to/swarm_data/04_live/data"
mp = ad.read_h5ad(W + "64/e5e40b48760e496290e3c8185a32e5/at10_4a_mapping.h5ad"); M = np.asarray(mp.X, np.float64); nuc = list(mp.obs_names); spots = list(mp.var_names)
cv = pd.read_csv(W + "c0/90cad6f836de80bc757fd67b6cd63f/at10_4a_chromvar_scores.csv", index_col=0).reindex(nuc); C = cv.values.astype(np.float64)
mapped = ad.read_h5ad(f"{D}/gbm_at10_4a_mapped/at10_4a_mapped_swarm_tool.h5ad", backed="r"); print("obsm keys with chromvar:", [k for k in mapped.obsm if "chromvar" in k.lower()])
S = mapped.obsm["chromvar_spot_scores"]; S = S.reindex(spots) if hasattr(S, "reindex") else pd.DataFrame(np.asarray(S), index=mapped.obs_names).reindex(spots)
mass = M.sum(0); Ssum = M.T @ C; Smean = Ssum / mass[:, None]; print("mass CV %.3f; served %s; motifs: nuclei file %d, served %d" % (mass.std() / mass.mean(), S.shape, C.shape[1], S.shape[1]))
print("first columns: nuclei file", list(cv.columns[:3]), "| served", list(S.columns[:3]))
if not set(cv.columns) & set(S.columns): print("column names differ; matching by position (720 = 720), validated by the correlations below")
ci = list(range(C.shape[1])); sv = S.values
def rowcorr(a, b): return np.array([np.corrcoef(a[:, j], b[:, j])[0, 1] for j in range(a.shape[1])])
print("median corr(served, weighted SUM) %.4f | median corr(served, weighted MEAN) %.4f" % (np.nanmedian(rowcorr(sv, Ssum[:, ci])), np.nanmedian(rowcorr(sv, Smean[:, ci]))))
print("max abs diff served vs SUM (scaled): %.3g" % np.nanmax(np.abs(sv - Ssum[:, ci])))
print("median |corr(served motif score, mass)| %.3f | same for the weighted mean %.3f" % (np.nanmedian(np.abs([np.corrcoef(sv[:, j], mass)[0, 1] for j in range(sv.shape[1])])), np.nanmedian(np.abs([np.corrcoef(Smean[:, ci][:, j], mass)[0, 1] for j in range(len(ci))]))))
