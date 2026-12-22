#!/usr/bin/env python
"""[93: measured Visium TF activity (ULM) with the SAME GRN prefilter as the tool's mapped ULM]
The mapped pipeline run (bin/liana_bivariate.py, liana_grn_tf_only + liana_grn_top_n_edges) keeps only CollecTRI TFs and then the 100,000 strongest
edges by |weight|. To make measured and mapped TF activity comparable, the measured Visium counts are scored with prefilter_network(net, top_n_edges=100000, tf_only=True).
Method: adata.X (log-normalised measured counts), var_names = upper-case symbols, dc.mt.ulm(raw=False).
CollecTRI TF list: dc.op.collectri (OmniPath) if reachable; otherwise the cached list 01_raw_data/human_brain_glioblastoma/grn_at*/tf_list_collectri.txt (the TF list GRN inference used); the log says which.
Output: <outdir>/<sample>_measured_tf_activity_{score,padj}_ulm.csv.gz (obs = spots, columns = TFs), plus <sample>_measured_vs_mapped_tf_rho.csv; the comparison with the mapped object and the old unfiltered scores is printed in the log.
Must run inside the pipeline container (decoupler 2, liana): python 93_measured_tf_activity_filtered.py
Usage: 93_measured_tf_activity_filtered.py <dissociated_h5ad> <grn_csv> <outdir> <sample> [bin_dir]"""
import sys, os, numpy as np, pandas as pd, scanpy as sc, decoupler as dc, anndata as ad
from scipy.stats import spearmanr
h5, grn, out, sample = sys.argv[1:5]; bindir = sys.argv[5] if len(sys.argv) > 5 else "/path/to/SWARM-Nextflow/bin"
sys.path.insert(0, bindir)
from liana_bivariate import prefilter_network
os.makedirs(out, exist_ok=True)
a = sc.read_h5ad(h5); orig_names = a.obs_names.copy()
a.var_names = a.var["symbol"].astype(str).str.upper().values; a.var_names_make_unique(); a.var.index.name = None   # as in liana_scores.py
net = pd.read_csv(grn); net = net.rename(columns=dict(zip(net.columns[:3], ["source", "target", "weight"])))
try:
    dc.op.collectri(organism="human"); print("CollecTRI TF list: OmniPath (online)")
except Exception as e:
    tf_file = os.path.join(os.path.dirname(grn), "tf_list_collectri.txt"); tfs = [t.strip() for t in open(tf_file) if t.strip()]
    print(f"CollecTRI TF list: OmniPath unreachable ({type(e).__name__}); using cached {tf_file} ({len(tfs)} TFs)")
    dc.op.collectri = lambda organism="human", **k: pd.DataFrame({"source": tfs})
net = prefilter_network(net, top_n_edges=100000, tf_only=True)
dc.mt.ulm(a, net=net, raw=False, verbose=True)
ulm, ulm_p = pd.DataFrame(a.obsm["score_ulm"]).copy(), pd.DataFrame(a.obsm["padj_ulm"]).copy()
ulm.index = ulm_p.index = orig_names
ulm.to_csv(f"{out}/{sample}_measured_tf_activity_score_ulm.csv.gz"); ulm_p.to_csv(f"{out}/{sample}_measured_tf_activity_padj_ulm.csv.gz")
print("TFs scored:", ulm.shape, "edges", len(net), "sources", net.source.nunique())

# ---- validation against the mapped object and the earlier unfiltered measured scores
m = ad.read_h5ad(f"{os.path.dirname(os.path.dirname(h5))}/gbm_{sample}_mapped/{sample}_mapped_swarm_tool.h5ad", backed="r")
mp = pd.DataFrame(m.obsm["cell_comp_tf_activity_score_ulm"]); mp.index = m.obs_names
assert (mp.index == ulm.index).all(), "spot order differs"
shared = [c for c in ulm.columns if c in mp.columns]
print(f"TF sets: measured {ulm.shape[1]}, mapped {mp.shape[1]}, shared {len(shared)}, only measured {sorted(set(ulm.columns) - set(mp.columns))[:20]}, only mapped {sorted(set(mp.columns) - set(ulm.columns))[:20]}")
def rho(df): return pd.Series({c: spearmanr(df[c], mp[c], nan_policy="omit")[0] for c in shared})
new = rho(ulm)
old_f = f"/path/to/swarm_data/03_job_data/gbm_measured_scores/{sample}/{sample}_measured_tf_activity_score_ulm.csv.gz"
old = rho(pd.read_csv(old_f, index_col=0)) if os.path.exists(old_f) else None
print(f"Spearman measured vs mapped per TF: NEW (filtered) median {new.median():.3f}" + (f" | OLD (unfiltered) median {old.median():.3f}" if old is not None else ""))
for t in ["EPAS1", "FOSL2", "HIF1A", "JUN", "STAT3"]:
    if t in new.index: print(f"  {t}: new {new[t]:.3f}" + (f" old {old.get(t, np.nan):.3f}" if old is not None else ""))
new.rename("rho_new").to_frame().assign(rho_old=old if old is not None else np.nan).to_csv(f"{out}/{sample}_measured_vs_mapped_tf_rho.csv")
