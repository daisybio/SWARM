#!/usr/bin/env python
"""[158: gene-level fibrous vs inflamed stroma contrast on M2, 1,448-spot object vs all 1,848 annotated in-tissue spots.]

Part 1 (live tool function): backend group_contrast.compute_group_contrast, gene layer (TOP_GENES = 1,000 highest-variance genes
of adata.X over all spots), 3,000 Moran spectral surrogates, BH over the 1,000; unadjusted / depth / depth + composition.
Part 2 (offline): genes detected in >= 5% of all spots (deduplicated), partial rank correlation
with Moran surrogates (heart_avn/analysis/spatial_contrast.py), covariates nuis = [1, log10 nUMI], comp = nuis + 4 CLR PCs of the
stereoscope scores; 2,000 and 10,000 surrogates; also BH on the normal-approximation p (z from the surrogate SD).
Groups: pathologist "Tumor stroma fibrous" vs "Tumor stroma with inflammation".
Run (from the repo root or anywhere): python 158_m2_gene_layer_allspots.py [old_1448_h5ad] [new_1848_h5ad]
"""
import sys, pathlib, time
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
from scipy.stats import rankdata
HERE = pathlib.Path(__file__).resolve().parent; REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "backend"))
sys.path.insert(0, str(REPO / "use_cases" / "heart_avn" / "analysis"))
import group_contrast as gc
from spatial_contrast import contrast, bh, clr_pcs
def _first(*cands):
    for c in cands:
        if (REPO / c).exists(): return str(REPO / c)
    return str(REPO / cands[-1])
OLD = sys.argv[1] if len(sys.argv) > 1 else _first("backend/data/_backups/brca_visium_before_allspots_20261221/adata.h5ad", "backend/data/brca_visium/adata.h5ad")
NEW = sys.argv[2] if len(sys.argv) > 2 else _first("backend/data/brca_visium_allspots/adata.h5ad", "backend/data/brca_visium/adata.h5ad")
G1, G2 = "Tumor stroma fibrous", "Tumor stroma with inflammation"
def live(path, tag):
    a = ad.read_h5ad(path)
    for dep, comp in [(False, False), (True, False), (True, True)]:
        t = time.time()
        r = gc.compute_group_contrast(a, "pathologist_annotation", G1, G2, gc.GENE_LAYER, comp, dep, gc.DEFAULT_SURROGATES)
        f = pd.DataFrame(r["features"])
        print(f"[live fn] {tag} n={r['n1']}/{r['n2']} depth={dep} comp={comp} genes={len(f)} nsurr={r['n_surrogates']} "
              f"q<0.05={(f.q<0.05).sum()} min_q={f.q.min():.4f} min_p={f.p.min():.5f} n_at_floor={(f.p<=r['p_resolution']+1e-12).sum()} "
              f"top={f.head(3)[['symbol','r','q']].round(3).to_dict('records')} ({time.time()-t:.0f}s)", flush=True)
    return a
live(OLD, "LIVE 1448")
a = live(NEW, "ALL 1848")
# offline 141 method on 1,848 spots
X = a.X.tocsr() if sp.issparse(a.X) else sp.csr_matrix(a.X)
lab = a.obs["pathologist_annotation"].astype(object).values
nu = np.log10(a.obs["n_counts"].values.astype(float) + 1)
det = np.asarray((X > 0).mean(0)).ravel() >= 0.05
gn = np.asarray(a.var_names.astype(str))[det]
_, first = np.unique(gn, return_index=True); kk = np.sort(first)
Xd = X.tocsc()[:, det].toarray().astype(np.float32)[:, kk]; gn = gn[kk]
cpcs = clr_pcs(np.asarray(pd.DataFrame(a.obsm["celltype_scores"]).values, float), 4)
xy = np.asarray(a.obsm["spatial"], float)[:, :2]
ia = np.where(lab == G1)[0]; ib = np.where(lab == G2)[0]; u = np.r_[ia, ib]; ind = np.r_[np.ones(len(ia)), np.zeros(len(ib))]
print(f"[offline 141] expressed genes (>=5% of {a.n_obs} spots, dedup)={len(gn)} n={len(ia)}/{len(ib)} log10nUMI {nu[ia].mean():.2f} vs {nu[ib].mean():.2f}", flush=True)
R = np.apply_along_axis(rankdata, 0, Xd[u])
for ver, Zc in [("nuis", np.column_stack([np.ones(len(u)), nu[u]])), ("comp", np.column_stack([np.ones(len(u)), nu[u], cpcs[u]]))]:
    for ns in (2000, 10000):
        res = contrast(R, ind, Zc, xy[u], nsurr=ns, seed=141); q = bh(res["p"]); qz = bh(res["p_z"])
        o = np.argsort(res["p"])[:3]
        print(f"[offline 141] {ver} nsurr={ns}: q<0.05={(q<0.05).sum()} min_q={q.min():.4f} at_floor={(res['p']<=1/(1+ns)+1e-12).sum()} | "
              f"z-based q<0.05={(qz<0.05).sum()} min_qz={qz.min():.4g} | top {[(gn[j], round(float(res['r'][j]),3), round(float(q[j]),3)) for j in o]}", flush=True)
        del res
