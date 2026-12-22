#!/usr/bin/env python
"""[35: deterministic mapping for Visium? Tangram paper: 'deterministic mapping = assigning the most likely cell to each spatial voxel' (single-cell resolution data). Test on at10_4a Visium spots (multi-cell).]
Nucleus ULM (as in 34) -> spot scores by (a) weighted mean over all nuclei (34), (b) ARGMAX: the single nucleus with the largest M[c,s] per spot, (c) top-k nuclei per spot (k=4, 10), weighted mean within the top-k.
Metrics: per-TF Spearman vs measured ULM (raw and composition removed), and seed reproducibility: (i) share of spots whose argmax nucleus is identical between seeds, (ii) median per-TF correlation of spot scores between seeds, original (5 seeds) vs combi (5 seeds).
Run: slurm/35_deterministic_mapping_test.sbatch -> results/35_deterministic_mapping_test.{log,csv}"""
import sys, os, itertools, numpy as np, pandas as pd, scanpy as sc, anndata as ad, decoupler as dc
from scipy.stats import rankdata
sys.path.insert(0, "/path/to/SWARM-Nextflow/bin"); from liana_bivariate import prefilter_network
D = "/path/to/swarm_data"; W = "/path/to/nextflow_work/64/e5e40b48760e496290e3c8185a32e5/"; V = f"{D}/03_job_data/gbm_tangram_variants/at10_4a"; OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
nu = sc.read_h5ad(W + "at10_4a_resolved.h5ad"); nuc = list(nu.obs_names); nu.var_names = nu.var["symbol"].astype(str).str.upper().values; nu.var_names_make_unique(); nu.var.index.name = None
net = pd.read_csv(f"{D}/01_raw_data/human_brain_glioblastoma/grn_at10/grn_at10_grnboost2.csv"); net = net.rename(columns=dict(zip(net.columns[:3], ["source", "target", "weight"]))); net = prefilter_network(net, top_n_edges=100000, tf_only=True)
dc.mt.ulm(nu, net=net, raw=False, verbose=False); U = pd.DataFrame(nu.obsm["score_ulm"]); U.index = nuc
mp = ad.read_h5ad(W + "at10_4a_mapping.h5ad"); M0 = np.asarray(mp.X, np.float32); spots = list(mp.var_names)
meas = ad.read_h5ad(f"{D}/03_job_data/gbm_measured_scores/at10_4a/at10_4a_dissociated_swarm_tool_patched.h5ad", backed="r"); mapd = ad.read_h5ad(f"{D}/04_live/data/gbm_at10_4a_mapped/at10_4a_mapped_swarm_tool.h5ad", backed="r")
Me = pd.read_csv(f"{D}/03_job_data/gbm_measured_scores_tfonly/at10_4a/at10_4a_measured_tf_activity_score_ulm.csv.gz", index_col=0).reindex(spots)  # Me = tool-filtered measured ULM (script 93)
comp = pd.DataFrame(np.asarray(mapd.obsm["tangram_ct_pred"]), index=mapd.obs_names).reindex(spots).values
tfs = [t for t in U.columns if t in Me.columns]; Uv = U[tfs].values.astype(np.float64)
def spot_scores(M, mode, k=None):
    if mode == "mean": return (M.T @ Uv) / M.sum(0)[:, None]
    idx = np.argsort(-M, axis=0)[: (1 if mode == "argmax" else k)]            # (k, n_spots) nucleus indices
    w = np.take_along_axis(M, idx, 0).astype(np.float64); w = w / w.sum(0, keepdims=True)
    return np.einsum("ks,kst->st", w, Uv[idx])
def resid(Y): X = np.column_stack([np.ones(len(comp)), comp]); b = np.linalg.lstsq(X, Y, rcond=None)[0]; return Y - X @ b
def rhos(a, b):
    ra, rb = np.apply_along_axis(rankdata, 0, a), np.apply_along_axis(rankdata, 0, b); ra -= ra.mean(0); rb -= rb.mean(0); return (ra * rb).sum(0) / np.sqrt((ra ** 2).sum(0) * (rb ** 2).sum(0) + 1e-12)
B = Me[tfs].values; Br = resid(B); rows = []; res = pd.DataFrame(index=tfs)
for nm, mode, k in [("mean_all", "mean", None), ("argmax", "argmax", None), ("top4", "topk", 4), ("top10", "topk", 10)]:
    S = spot_scores(M0, mode, k); res[nm] = rhos(S, B); res[nm + "_comp_removed"] = rhos(resid(S), Br)
res.to_csv(f"{OUT}/35_deterministic_mapping_test.csv"); print("agreement with measured ULM (854 TFs):"); print(pd.DataFrame({"median": res.median(), "share>0.5": (res > 0.5).mean()}).round(3).to_string())
G = {"original_5seeds": ["v0_default_seed1", "v0_default_seed2", "o3_orig_seed3", "o4_orig_seed4", "o5_orig_seed5"], "combi_5seeds": [f"c{k}_combi_seed{k}" for k in range(1, 6)]}
for g, names in G.items():
    Ms = {n: np.load(f"{V}/{n}/M_float16.npy").astype(np.float32) for n in names}; top = {n: Ms[n].argmax(0) for n in names}
    out = {"mean_all": [], "argmax": [], "top4": []}; same = []
    S = {m: {n: spot_scores(Ms[n], *( ("mean", None) if m == "mean_all" else ("argmax", None) if m == "argmax" else ("topk", 4))) for n in names} for m in out}
    for a, b in itertools.combinations(names, 2):
        same.append(float((top[a] == top[b]).mean()))
        for m in out: out[m].append(float(np.median(rhos(S[m][a], S[m][b]))))
    print(f"{g}: same argmax nucleus per spot across seed pairs {np.mean(same):.3f}; median per-TF seed-to-seed spot-score correlation: " + ", ".join(f"{m} {np.mean(v):.3f}" for m, v in out.items()))
    del Ms, S
