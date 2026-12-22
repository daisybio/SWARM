#!/usr/bin/env python
"""[34: does 'score nuclei first, then map' give TF activities that agree better with ULM on the MEASURED Visium counts than 'project expression, then score' (the pipeline's mapped ULM)? at10_4a]
1) ULM (decoupler, same GRN + prefilter as 15_score_measured_visium.py) on the 12,050 multiome nuclei (log-normalised X of at10_4a_resolved.h5ad).
2) Map to spots with the pipeline mapping M: weighted MEAN = (M.T @ U) / mass and weighted SUM = M.T @ U.
3) Per TF Spearman across spots vs measured ULM (obsm tf_activity_score_ulm of the patched dissociated h5ad, script 15), for: nucleus-first mean, nucleus-first sum, projected-then-score (served mapped obsm cell_comp_tf_activity_score_ulm). Also after regressing out Tangram composition (tangram_ct_pred).
Run inside the pipeline container: slurm/34_nucleus_first_ulm.sbatch -> results/34_nucleus_first_ulm.{log,csv}"""
import sys, os, numpy as np, pandas as pd, scanpy as sc, anndata as ad, decoupler as dc
from scipy.stats import spearmanr, rankdata
sys.path.insert(0, "/path/to/SWARM-Nextflow/bin"); from liana_bivariate import prefilter_network
D = "/path/to/swarm_data"; W = "/path/to/nextflow_work/64/e5e40b48760e496290e3c8185a32e5/"; OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
nu = sc.read_h5ad(W + "at10_4a_resolved.h5ad"); nuc = list(nu.obs_names); nu.var_names = nu.var["symbol"].astype(str).str.upper().values; nu.var_names_make_unique(); nu.var.index.name = None
net = pd.read_csv(f"{D}/01_raw_data/human_brain_glioblastoma/grn_at10/grn_at10_grnboost2.csv"); net = net.rename(columns=dict(zip(net.columns[:3], ["source", "target", "weight"]))); net = prefilter_network(net, top_n_edges=100000, tf_only=True)
dc.mt.ulm(nu, net=net, raw=False, verbose=True); U = pd.DataFrame(nu.obsm["score_ulm"]); U.index = nuc; print("nucleus ULM", U.shape)
mp = ad.read_h5ad(W + "at10_4a_mapping.h5ad"); M = np.asarray(mp.X, np.float64); assert list(mp.obs_names) == nuc; spots = list(mp.var_names); mass = M.sum(0)
Smean = pd.DataFrame((M.T @ U.values) / mass[:, None], index=spots, columns=U.columns); Ssum = pd.DataFrame(M.T @ U.values, index=spots, columns=U.columns)
meas = ad.read_h5ad(f"{D}/03_job_data/gbm_measured_scores/at10_4a/at10_4a_dissociated_swarm_tool_patched.h5ad", backed="r"); mapd = ad.read_h5ad(f"{D}/04_live/data/gbm_at10_4a_mapped/at10_4a_mapped_swarm_tool.h5ad", backed="r")
Me = pd.read_csv(f"{D}/03_job_data/gbm_measured_scores_tfonly/at10_4a/at10_4a_measured_tf_activity_score_ulm.csv.gz", index_col=0).reindex(spots)  # Me = tool-filtered measured ULM (script 93)
Mp = mapd.obsm["cell_comp_tf_activity_score_ulm"].reindex(spots); comp = pd.DataFrame(np.asarray(mapd.obsm["tangram_ct_pred"]), index=mapd.obs_names).reindex(spots).values
tfs = [t for t in U.columns if t in Me.columns and t in Mp.columns]; print("TFs shared (nucleus ULM, measured, mapped):", len(tfs))
def resid(Y): X = np.column_stack([np.ones(len(comp)), comp]); b = np.linalg.lstsq(X, Y, rcond=None)[0]; return Y - X @ b
def rhos(A, B, res=False):
    a, b = A[tfs].values, B[tfs].values
    if res: a, b = resid(a), resid(b)
    ra, rb = np.apply_along_axis(rankdata, 0, a), np.apply_along_axis(rankdata, 0, b); ra -= ra.mean(0); rb -= rb.mean(0); return (ra * rb).sum(0) / np.sqrt((ra ** 2).sum(0) * (rb ** 2).sum(0))
res = pd.DataFrame(index=tfs)
for nm, A in [("nucleus_first_mean", Smean), ("nucleus_first_sum", Ssum), ("project_then_score", Mp)]:
    res[nm] = rhos(A, Me); res[nm + "_composition_removed"] = rhos(A, Me, True)
res.to_csv(f"{OUT}/34_nucleus_first_ulm.csv"); print(res.describe().loc[["mean", "50%", "25%", "75%"]].round(3).T.to_string())
print("share of TFs with rho > 0.5:", {c: round(float((res[c] > 0.5).mean()), 3) for c in res.columns})
print("key TFs:\n", res.loc[[t for t in ["EPAS1", "FOSL2", "SOX10", "OLIG2", "HIF1A", "JUN", "FOS", "MYC"] if t in res.index]].round(2).to_string())
