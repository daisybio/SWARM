#!/usr/bin/env python
"""15: RNA-only scores of the mapped pipeline branch, computed on the measured Visium counts (dissociated object) with the pipeline's own code.
 - TF activity: dc.mt.ulm with the sample's GRN csv and the prefilter of the pipeline (CollecTRI TFs, 100,000 strongest edges), on adata.X
 - Pathway activity: PROGENy via dc.mt.mlm (bin/liana_unsupervised.pathway_activities)
Output: <outdir>/<sample>_dissociated_swarm_tool_patched.h5ad = copy of the dissociated object with the four score tables in obsm, plus CSVs.
Must run inside the pipeline container (decoupler 2, liana).
Usage: 15_score_measured_visium.py <dissociated_h5ad> <grn_csv> <outdir> <sample> [bin_dir]
"""
import sys, os, numpy as np, pandas as pd, scanpy as sc, decoupler as dc
h5, grn, out, sample = sys.argv[1:5]; bindir = sys.argv[5] if len(sys.argv) > 5 else "/path/to/SWARM-Nextflow/bin"
sys.path.insert(0, bindir)
from liana_bivariate import prefilter_network
from liana_unsupervised import pathway_activities
os.makedirs(out, exist_ok=True)
a = sc.read_h5ad(h5); orig_names = a.obs_names.copy()
a.var_names = a.var["symbol"].astype(str).str.upper().values; a.var_names_make_unique(); a.var.index.name = None   # as in liana_scores.py
net = pd.read_csv(grn); net = net.rename(columns=dict(zip(net.columns[:3], ["source", "target", "weight"]))); net = prefilter_network(net, top_n_edges=100000, tf_only=True)
dc.mt.ulm(a, net=net, raw=False, verbose=True)
ulm, ulm_p = a.obsm["score_ulm"].copy(), a.obsm["padj_ulm"].copy(); del a.obsm["score_ulm"], a.obsm["padj_ulm"]
pathway_activities(a, dc.op.progeny())
mlm, mlm_p = a.obsm["pathway_activity_score_mlm"].copy(), a.obsm["pathway_activity_padj_mlm"].copy()
for n, df in [("tf_activity_score_ulm", ulm), ("tf_activity_padj_ulm", ulm_p), ("pathway_activity_score_mlm", mlm), ("pathway_activity_padj_mlm", mlm_p)]:
    df = pd.DataFrame(df); df.index = orig_names; df.to_csv(f"{out}/{sample}_measured_{n}.csv.gz")
b = sc.read_h5ad(h5)
for n, df in [("tf_activity_score_ulm", ulm), ("tf_activity_padj_ulm", ulm_p), ("pathway_activity_score_mlm", mlm), ("pathway_activity_padj_mlm", mlm_p)]:
    df = pd.DataFrame(df); df.index = b.obs_names; b.obsm[n] = df
b.write_h5ad(f"{out}/{sample}_dissociated_swarm_tool_patched.h5ad")
print("done", ulm.shape, mlm.shape, "TFs in net:", net.source.nunique())
