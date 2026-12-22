#!/usr/bin/env python
"""Is AP-1 chromatin accessibility (per-nucleus chromVAR) higher in nuclei that Tangram places near the necrotic zone, WITHIN one cell type?  (at10_4a)
d_i = expected distance (in spot pitches) of nucleus i to the annotated necrotic zone = sum_j M_ij * dnec_j  (M = Tangram cells-mode mapping, rows sum to 1).
Within each coarse type: Spearman(d_i, AP-1 chromVAR_i); permutation null = shuffle d among nuclei of the same type (removes which-nucleus-went-where, keeps everything else).
Controls: (a) neutral motif panel (CTCF, SP1, ...) and HIF motifs; (b) RNA state of the same nuclei (HIF-target and AP-1 RNA mean) vs d  -> shows that spatial information enters only through Tangram's RNA-based placement;
(c) partial Spearman of AP-1 vs d controlling for nucleus RNA AP-1 / HIF-target score and ATAC QC (nFrags, TSS enrichment, nCount_RNA).
Also reports whether AP-1 genes are Tangram training genes (circularity).
Run (slurm): python 22_ap1_nuclei_proximity.py   -> results/22_ap1_nuclei_proximity.{log,csv}"""
import os, re, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
from scipy.spatial import cKDTree
from scipy.stats import rankdata, spearmanr
W = "/path/to/nextflow_work/"; D = "/path/to/swarm_data"
MAP = W + "64/e5e40b48760e496290e3c8185a32e5/at10_4a_mapping.h5ad"; SC = W + "5e/e6a82d01ca0b228c4fbc0ad058f798/at10_4a_resolved.h5ad"; CV = W + "c0/90cad6f836de80bc757fd67b6cd63f/at10_4a_chromvar_scores.csv"
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results"); rng = np.random.default_rng(0); NP = 2000
mp = ad.read_h5ad(MAP); M = np.asarray(mp.X, np.float32); ct = mp.obs["annotation_coarse"].astype(str).values; nuc = mp.obs_names.values; spots = mp.var_names.values
train = set(mp.uns["train_genes_df"].index.astype(str)) if hasattr(mp.uns["train_genes_df"], "index") else set()
dis = ad.read_h5ad(f"{D}/04_live/data/gbm_at10_4a_dissociated/at10_4a_dissociated_swarm_tool.h5ad", backed="r")
xy = np.asarray(dis.obsm["spatial"], float); pitch = np.median(cKDTree(xy).query(xy, k=2)[0][:, 1]); ho = dis.obsm["histopath_overlap"]
zone = (ho[["Necrosis", "Perinecrotic zone", "Pseudopalisading cells around necrosis"]].max(axis=1) >= .5).values; dnec = pd.Series(cKDTree(xy[zone]).query(xy)[0] / pitch, index=dis.obs_names).reindex(spots).values
assert not np.isnan(dnec).any(), "spot barcodes differ"
dn = M @ dnec                                                                   # expected distance per nucleus
cv = pd.read_csv(CV, index_col=0); print("chromVAR matrix", cv.shape, "| nuclei overlap with mapping:", len(set(cv.index) & set(nuc)), "of", len(nuc))
m2tf = ad.read_h5ad(f"{D}/04_live/data/gbm_at10_4a_mapped/at10_4a_mapped_swarm_tool.h5ad", backed="r").uns["chromvar_motif_tf"]; m2tf = {str(k): str(v) for k, v in dict(m2tf).items()}
tf = pd.Series({c: m2tf.get(c, "") for c in cv.columns}); up = tf.str.upper()
def motifs(names): return [c for c in cv.columns if any(re.fullmatch(n, str(up[c])) for n in names)]
# 33-motif AP-1 set as in 32/33/33e/50b/102
AP1 = motifs([r"FOS(\.\d)?", r"FOSB.*", r"FOSL[12].*", r"FOS::JUN.*", r"JUN.*", r"ATF3", r"BATF.*"]); HIF = motifs(["HIF1A", "EPAS1", "ARNT.*", "HIF1A::ARNT"]); NEU = motifs(["CTCF", "SP1", "SP2", "KLF4", "ZBTB7A", "NRF1", "YY1", "MAZ", "ELK1"])
print('AP-1 motifs:', len(AP1))
print("motifs: AP-1", [up[c] for c in AP1], "| HIF", [up[c] for c in HIF], "| neutral", [up[c] for c in NEU])
z = (cv - cv.mean()) / cv.std(); zscore = lambda cols: z[cols].mean(1) if cols else pd.Series(np.nan, index=z.index)
feat = pd.DataFrame({"AP1": zscore(AP1), "HIFmotif": zscore(HIF), "neutral": zscore(NEU)}).reindex(nuc)
sc = ad.read_h5ad(SC); assert (sc.obs_names == mp.obs_names).all(); X = sc.X.tocsr() if sp.issparse(sc.X) else sp.csr_matrix(sc.X); genes = np.array(sc.var_names)
if X.max() > 50: X = sp.diags(1e4 / np.maximum(np.asarray(X.sum(1)).ravel(), 1)) @ X; X.data = np.log1p(X.data)
def rnamean(gs):
    ix = [int(np.where(genes == g)[0][0]) for g in gs if g in set(genes)]; return np.asarray(X[:, ix].mean(1)).ravel() if ix else np.full(len(nuc), np.nan)
AP1G = ["FOS", "FOSB", "JUN", "JUNB", "JUND", "FOSL1", "FOSL2", "ATF3"]; HIFG = ["VEGFA", "LDHA", "PGK1", "BNIP3", "SLC2A1", "ENO1", "ADM", "NDRG1", "ERO1A", "PDK1", "BNIP3L", "CA9"]
print("AP-1 genes among Tangram training genes:", {g: g in train for g in AP1G}); print("HIF-target genes among training genes:", {g: g in train for g in HIFG})
feat["rnaAP1"] = rnamean(AP1G); feat["rnaHIF"] = rnamean(HIFG)
qc = {c: mp.obs[c].astype(float).values for c in ["atac_nFrags", "atac_TSSEnrichment", "nCount_RNA"] if c in mp.obs}
def prank(v): return rankdata(v)
def partial(a, b, covs):
    A = np.column_stack([np.ones(len(a))] + [prank(c) for c in covs]); ra = prank(a) - A @ np.linalg.lstsq(A, prank(a), rcond=None)[0]; rb = prank(b) - A @ np.linalg.lstsq(A, prank(b), rcond=None)[0]; return np.corrcoef(ra, rb)[0, 1]
rows = []; types = [t for t in ["AC-gliosis-like", "Gliosis-like", "AC-progenitor-like", "Hypoxic", "OPC-NPC-like", "NPC-neuronal-like"] if (ct == t).sum() >= 50]
for t in types:
    ii = np.where(ct == t)[0]; d = dn[ii]
    for name in ["AP1", "HIFmotif", "neutral", "rnaAP1", "rnaHIF"]:
        v = feat[name].values[ii]; ok = np.isfinite(v)
        if ok.sum() < 50: continue
        r = spearmanr(d[ok], v[ok])[0]; rv = prank(v[ok]); null = np.array([np.corrcoef(prank(rng.permutation(d[ok])), rv)[0, 1] for _ in range(NP)])
        lo, hi = np.quantile(d[ok], [.25, .75]); near, far = v[ok][d[ok] <= lo], v[ok][d[ok] >= hi]
        rows.append(dict(type=t, n=int(ok.sum()), feature=name, spearman_d_feature=r, null_mean=null.mean(), null_sd=null.std(), z=(r - null.mean()) / null.std(), p_two_sided=(1 + (abs(null) >= abs(r)).sum()) / (NP + 1),
                         near_minus_far_quartile=near.mean() - far.mean(), d_q25=lo, d_q75=hi))
    if t in ("AC-gliosis-like", "AC-progenitor-like") and np.isfinite(feat.AP1.values[ii]).sum() > 50:
        ok = np.isfinite(feat.AP1.values[ii]) & np.isfinite(feat.rnaAP1.values[ii]); covs = [feat.rnaAP1.values[ii][ok], feat.rnaHIF.values[ii][ok]] + [q[ii][ok] for q in qc.values()]
        print(f"[{t}] partial Spearman(d, AP1 chromVAR | RNA AP-1, RNA HIF, QC) = {partial(d[ok], feat.AP1.values[ii][ok], covs):.3f}  (raw {spearmanr(d[ok], feat.AP1.values[ii][ok])[0]:.3f}, n={ok.sum()})")
res = pd.DataFrame(rows); res.to_csv(f"{OUT}/22_ap1_nuclei_proximity.csv", index=False); print("\nnuclei per type:", {t: int((ct == t).sum()) for t in types}); print("spread of d within type (median, IQR in pitches):", {t: (round(float(np.median(dn[ct == t])), 1), round(float(np.subtract(*np.quantile(dn[ct == t], [.75, .25]))), 1)) for t in types})
print(res.round(3).to_string(index=False))
