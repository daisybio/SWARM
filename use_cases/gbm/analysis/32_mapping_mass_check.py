#!/usr/bin/env python
"""[32: is the Tangram mapping-mass factor inflating per-gene Moran's I in the CURRENT pipeline outputs? same test as use_cases/heart_avn/heart_mapping_mass_check.py]
Projected gene at spot s = sum_c M[c,s] x_g[c] (tangram project_genes, used unchanged by swarm_nextflow bin/tangram_mapping.py). mass_s = sum_c M[c,s].
Usage: 32_mapping_mass_check.py <label> <mapped_h5ad> <dissociated_h5ad> [<mapping_h5ad with M>]
Without M the proxy 'mass' is the spot's total projected signal (row sum of projected X), which carries the same multiplicative factor.
Graph: 6 nearest spatial neighbours (Visium hex grid), row-standardised. Measured expression: log1p(CP10k) if X looks like counts, else X as is.
Outputs (stdout): Moran's I of mass; median |corr(projected gene, mass)|; median Moran's I projected raw / mass regressed out / measured; share of genes I>0.2; plus PROGENy-style scores in obsm if present."""
import sys, numpy as np, anndata as ad, scipy.sparse as sp
from scipy.spatial import cKDTree
lab, fm, fd = sys.argv[1:4]; fmap = sys.argv[4] if len(sys.argv) > 4 else None; rng = np.random.default_rng(0); NG = 1500
mp = ad.read_h5ad(fm, backed="r"); ds = ad.read_h5ad(fd, backed="r"); common_obs = [o for o in mp.obs_names if o in set(ds.obs_names)]; print(f"== {lab}: mapped {mp.shape}, dissociated {ds.shape}, shared spots {len(common_obs)}")
ip = mp.obs_names.get_indexer(common_obs); idd = ds.obs_names.get_indexer(common_obs); xy = np.asarray(ds.obsm["spatial"], float)[idd]
nn = cKDTree(xy).query(xy, k=7)[1][:, 1:]; n = len(xy); W = sp.csr_matrix((np.full(n * 6, 1 / 6), (np.repeat(np.arange(n), 6), nn.ravel())), shape=(n, n))
def moran(Z): Z = Z - Z.mean(0); return np.asarray((Z * (W @ Z)).sum(0) / (Z * Z).sum(0)).ravel()
mp_names = [str(g).upper() for g in mp.var_names]; ds_names = [str(g).upper() for g in ds.var_names]; common = sorted(set(mp_names) & set(ds_names)); print("genes in both:", len(common))
g = np.sort(rng.choice(len(common), min(NG, len(common)), replace=False)); names = [common[i] for i in g]
pi = {n: i for i, n in enumerate(mp_names)}; si = {n: i for i, n in enumerate(ds_names)}
def cols(a, idx_obs, idx_g):
    o = np.argsort(idx_g); out = np.zeros((len(idx_obs), len(idx_g)), np.float32); X = a.X[:, np.asarray(idx_g)[o]]; X = X.toarray() if sp.issparse(X) else np.asarray(X); out[:, o] = X[idx_obs]; return out
Xp = cols(mp, ip, [pi[x] for x in names]); Xm = cols(ds, idd, [si[x] for x in names])
if np.allclose(Xm, np.round(Xm)):   # raw counts -> log1p CP10k needs library size; use total of the selected subset is wrong, so read library size from obs if available
    lib = np.asarray(ds.obs["total_counts"])[idd] if "total_counts" in ds.obs else Xm.sum(1) * 1.0
    Xm = np.log1p(Xm / np.maximum(lib, 1)[:, None] * 1e4); print("measured: counts -> log1p CP10k")
keep = (Xp.std(0) > 0) & (Xm.std(0) > 0); Xp, Xm = Xp[:, keep], Xm[:, keep]; print("genes tested:", Xp.shape[1])
if fmap:
    M = ad.read_h5ad(fmap); Mx = M.X.toarray() if sp.issparse(M.X) else np.asarray(M.X); mi = M.var_names.get_indexer(common_obs) if set(common_obs) <= set(M.var_names) else None
    mass = Mx.sum(0)[mi] if mi is not None else Mx.sum(0); print("mass source: M (rows sum to 1: %s) | mass CV %.3f" % (np.allclose(Mx.sum(1), 1, atol=1e-4), mass.std() / mass.mean()))
else:
    mass = np.asarray(mp.X[:, :]).sum(1)[ip] if not sp.issparse(mp.X) else np.asarray(mp.X.sum(1)).ravel()[ip]; print("mass source: PROXY row sum of projected X | CV %.3f" % (mass.std() / mass.mean()))
print("Moran's I of mass: %.3f" % moran(mass[:, None])[0])
r = np.array([np.corrcoef(Xp[:, j], mass)[0, 1] for j in range(Xp.shape[1])]); Ip, Im = moran(Xp), moran(Xm)
mc = mass - mass.mean(); beta = (Xp - Xp.mean(0)).T @ mc / (mc @ mc); Xr = Xp - np.outer(mc, beta)
print("median |corr(projected gene, mass)| %.3f | share |r|>0.9 %.3f" % (np.median(np.abs(r)), (np.abs(r) > 0.9).mean()))
print("median Moran's I: projected raw %.3f | mass regressed out %.4f | measured %.4f | share I>0.2 projected %.3f measured %.3f" % (np.median(Ip), np.median(moran(Xr)), np.median(Im), (Ip > 0.2).mean(), (Im > 0.2).mean()))
for k in ["pathway_activity_score_mlm", "tf_activity_score_ulm", "aucell_scores_genie3", "viper_scores_genie3"]:
    if k in mp.obsm and k in ds.obsm:
        a = np.asarray(mp.obsm[k])[ip]; b = np.asarray(ds.obsm[k])[idd]
        if a.shape[1] and b.shape[1]: print(f"score {k}: median Moran's I mapped {np.nanmedian(moran(a)):.3f} (n={a.shape[1]}) | dissociated {np.nanmedian(moran(b)):.3f} (n={b.shape[1]})")
