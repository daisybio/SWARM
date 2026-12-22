#!/usr/bin/env python
"""Ground-truth test of Tangram settings with Xenium (AT10-BRA-5-FO-1, 315-gene panel): cells are known, so spot composition is known.
1) pick a 5x5 mm window (densest), place Visium-like pseudo-spots (55 um diameter, 100 um hex pitch), sum counts of cells with centroid inside -> pseudo-ST; truth = cell-type composition per spot (Xenium predicted_cell_type; Macrophages -> Myeloid to match the multiome labels; 'Undefined' not in Xenium).
2) map the donor multiome nuclei (at10_4a_resolved.h5ad, same inputs as the pipeline) onto the pseudo-spots with a given Tangram setting (cells mode, panel genes only, 10% genes held out).
3) report per cell type Pearson/Spearman(mapped composition M^T onehot, true composition) over spots, mean over types, held-out gene cosine, diffuseness.
Caveat: Xenium labels were themselves produced by Tangram (clusters mode) from the same snRNA -> not fully independent; reference nuclei come from an adjacent section (composition differs).
Variants: x_orig_s{1,2} (upstream defaults), x_g2_s1 (lambda_g2=1), x_combi_s{1,2} (daisybio combi). Usage: 29_xenium_pseudospot_tangram.py <variant>   (tangram container, slurm/29_xenium_pseudospot.sbatch)"""
import sys, os, json, time, numpy as np, pandas as pd, scanpy as sc, anndata as ad, torch, tangram as tg
from scipy.stats import spearmanr
pd.options.future.infer_string = False
sys.path.append("/path/to/pylibs/libpysal")
COMBI = dict(learning_rate=0.72, lambda_g1=0.99, lambda_neighborhood_g1=0.96, lambda_ct_islands=0.17, lambda_getis_ord=0.71, lambda_r=2.95e-9, lambda_l2=1e-18)
VARIANTS = {"x_orig_s1": dict(random_state=1), "x_orig_s2": dict(random_state=2), "x_g2_s1": dict(lambda_g2=1, random_state=1), "x_combi_s1": dict(COMBI, random_state=1), "x_combi_s2": dict(COMBI, random_state=2)}
name = sys.argv[1]; kw = VARIANTS[name]; torch.set_num_threads(int(os.environ.get("OMP_NUM_THREADS", 4))); t0 = time.time()
D = "/path/to/swarm_data"; B = "/path/to/nextflow_work/64/e5e40b48760e496290e3c8185a32e5/"
OUT = f"{D}/03_job_data/gbm_tangram_variants/xenium_fo1/{name}"; os.makedirs(OUT, exist_ok=True)
xe = sc.read_h5ad(f"{D}/02_processed_data/human_brain_glioblastoma/xenium/AT10-BRA-5-FO-1_xenium.h5ad")
xy = np.asarray(xe.obsm["spatial"], float); lab = xe.obs["predicted_cell_type"].astype(str).replace({"Macrophages": "Myeloid"}).values
Xc = xe.X.tocsr() if hasattr(xe.X, "tocsr") else np.asarray(xe.X); print("Xenium", xe.shape, "X max", Xc.max(), "integer-valued:", float(np.abs(Xc.data - np.round(Xc.data)).max()) if hasattr(Xc, "data") else "", flush=True)
# densest 5x5 mm window (fixed, deterministic)
W = 5000; best = None
for x0 in np.arange(xy[:, 0].min(), xy[:, 0].max() - W, 500):
    for y0 in np.arange(xy[:, 1].min(), xy[:, 1].max() - W, 500):
        n = ((xy[:, 0] >= x0) & (xy[:, 0] < x0 + W) & (xy[:, 1] >= y0) & (xy[:, 1] < y0 + W)).sum()
        if best is None or n > best[0]: best = (n, x0, y0)
n, x0, y0 = best; print("window", best, flush=True)
P = 100.0; R = 27.5; cx = []; cy = []
for j, y in enumerate(np.arange(y0, y0 + W, P * np.sqrt(3) / 2)):
    for x in np.arange(x0 + (P / 2 if j % 2 else 0), x0 + W, P): cx.append(x); cy.append(y)
cen = np.column_stack([cx, cy]); from scipy.spatial import cKDTree
tree = cKDTree(xy); nb = tree.query_ball_point(cen, R)
types = sorted(set(lab)); ti = {t: i for i, t in enumerate(types)}; rows = []; cols = []
for s, idx in enumerate(nb):
    rows += [s] * len(idx); cols += list(idx)
import scipy.sparse as sp
A = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(cen), xy.shape[0])); ncell = np.asarray(A.sum(1)).ravel(); keep = ncell >= 3
A = A[keep]; cen = cen[keep]; ncell = ncell[keep]
Y = np.stack([A @ (lab == t).astype(float) for t in types], 1); truth = pd.DataFrame(Y / Y.sum(1, keepdims=True), columns=types)
print(f"pseudo-spots {A.shape[0]}, cells/spot median {np.median(ncell):.0f} (IQR {np.quantile(ncell,.25):.0f}-{np.quantile(ncell,.75):.0f})", flush=True)
st = ad.AnnData(X=sp.csr_matrix(A @ Xc), obs=pd.DataFrame(index=[f"ps{i}" for i in range(A.shape[0])]), var=pd.DataFrame(index=[str(g) for g in xe.var_names]))
st.obsm["spatial"] = cen
ad_sc = sc.read_h5ad(B + "at10_4a_resolved.h5ad"); ad_sc.var_names = ad_sc.var["symbol"].astype(str).values; ad_sc.var_names_make_unique(); ad_sc.obs["annotation_coarse"] = ad_sc.obs["annotation_coarse"].astype(str)
ad_sc = ad_sc[ad_sc.obs["annotation_coarse"] != "Undefined"].copy()
low = lambda xs: [str(x).lower() for x in xs]; st.var_names = low(st.var_names); st.var_names_make_unique(); ad_sc.var_names = low(ad_sc.var_names)
gl = sorted(set(st.var_names) & set(ad_sc.var_names)); rng = np.random.default_rng(123); hold = set(rng.choice(gl, size=len(gl) // 10, replace=False)); train = [g for g in gl if g not in hold]
print(name, kw, f"| panel genes shared {len(gl)} train {len(train)} held-out {len(hold)}", flush=True)
tg.pp_adatas(ad_sc, st, genes=train)
am = tg.map_cells_to_space(ad_sc, st, mode="cells", device="cpu", cluster_label="annotation_coarse", **kw)
M = np.asarray(am.X, np.float32); np.save(f"{OUT}/M_float16.npy", M.astype(np.float16)); truth.to_csv(f"{OUT}/truth_composition.csv", index=False); print("fit done", round(time.time() - t0), "s", M.shape, flush=True)
ct = ad_sc.obs.loc[list(am.obs_names), "annotation_coarse"].values; comp = pd.DataFrame(M.T @ np.stack([(ct == t).astype(np.float32) for t in types if t in set(ct)], 1), columns=[t for t in types if t in set(ct)])
res = dict(name=name, kwargs=kw, n_spots=int(A.shape[0]), n_nuclei=int(M.shape[0]), n_genes=len(gl), pearson={}, spearman={})
for t in comp.columns:
    if truth[t].std() > 0 and comp[t].std() > 0: res["pearson"][t] = float(np.corrcoef(truth[t], comp[t])[0, 1]); res["spearman"][t] = float(spearmanr(truth[t], comp[t])[0])
res["pearson_mean"] = float(np.mean(list(res["pearson"].values()))); res["spearman_mean"] = float(np.mean(list(res["spearman"].values())))
res["pearson_weighted"] = float(np.average([res["pearson"][t] for t in res["pearson"]], weights=[truth[t].mean() for t in res["pearson"]]))
Cm = comp.values; Tm = truth[list(comp.columns)].values; res["spot_composition_cosine_mean"] = float(((Cm * Tm).sum(1) / (np.linalg.norm(Cm, axis=1) * np.linalg.norm(Tm, axis=1) + 1e-12)).mean())
Xs = ad_sc.X.toarray() if hasattr(ad_sc.X, "toarray") else np.asarray(ad_sc.X); gix = {g: i for i, g in enumerate(ad_sc.var_names)}; six = {g: i for i, g in enumerate(st.var_names)}; Xt = st.X.toarray() if hasattr(st.X, "toarray") else np.asarray(st.X)
def cosg(gs):
    gs = [g for g in gs if g in gix and g in six]; Pm = M.T @ Xs[:, [gix[g] for g in gs]]; T = Xt[:, [six[g] for g in gs]].astype(np.float64); return (Pm * T).sum(0) / (np.sqrt((Pm.astype(np.float64) ** 2).sum(0) * (T ** 2).sum(0)) + 1e-12)
res["cos_train_mean"] = float(np.nanmean(cosg(train))); res["cos_heldout_mean"] = float(np.nanmean(cosg(sorted(hold))))
ent = -(np.where(M > 0, M * np.log(np.where(M > 0, M, 1)), 0)).sum(1); res["eff_spots_per_nucleus_mean"] = float(np.exp(ent).mean()); res["runtime_s"] = round(time.time() - t0)
json.dump(res, open(f"{OUT}/metrics.json", "w"), indent=1); print(json.dumps(res, indent=1))
