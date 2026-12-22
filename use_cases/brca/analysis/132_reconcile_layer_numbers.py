#!/usr/bin/env python
"""[132: reconcile the BRCA layer-check numbers of scripts 69, 75, 78]
Discrepancies: (a) CAF score vs non-collagen CAF markers 0.51 (69) vs 0.53/0.55 (75/storyline); (b) stereoscope B / T score vs marker 0.25 (69) vs 0.09/0.11 (78, single genes) vs 0.13 (75); T -0.06..-0.12 (69) vs -0.04/-0.15 (75); (c) 1,371 (69) vs 1,448 (live) spots; also M5 B-cell rho NaN in 69.
Method: Spearman rho (stereoscope score vs marker module) recomputed over a grid of spot sets (M2: live 1,448; raw annotated-3-class 1,371 [69]; raw all annotated 1,672; raw all with stereoscope 1,848; M5: raw annotated 1,684 [69/75], raw with stereoscope 2,104), expression source (live X vs raw CP10k+log1p), marker definition (69: B=MS4A1 CD79A CD19, CAF=FAP PDGFRB ACTA2 THY1, T=CD3E CD3D CD2; 75: CAF=DCN LUM FAP PDGFRB THY1; single genes), module (mean log vs mean per-gene z) and 69's detection filter (gene detected in >=5% of annotated spots, which silently drops genes).
Outputs: results/132_reconcile_layer_numbers.csv, results/132_reconcile_layer_numbers.log. Run: python -I 132_reconcile_layer_numbers.py"""
import sys, numpy as np, pandas as pd, h5py, scipy.sparse as sp
from scipy.stats import spearmanr
sys.path.insert(0, "/path/to/SWARM/use_cases/mtg/analysis"); from common import read_obs, read_var
LIVE = "/path/to/swarm_data/04_live/data/brca_visium/adata.h5ad"; RAW = "/path/to/swarm_data/01_raw_data/human_breast_cancer/"
ST = ["B-cells", "T-cells", "CAFs", "Cancer Epithelial"]
MODS = {("B-cells", "69 MS4A1 CD79A CD19"): "MS4A1 CD79A CD19", ("B-cells", "MS4A1 only"): "MS4A1", ("B-cells", "CD79A only"): "CD79A", ("T-cells", "69 CD3E CD3D CD2"): "CD3E CD3D CD2", ("T-cells", "CD3E only"): "CD3E",
        ("CAFs", "69 FAP PDGFRB ACTA2 THY1"): "FAP PDGFRB ACTA2 THY1", ("CAFs", "75 DCN LUM FAP PDGFRB THY1"): "DCN LUM FAP PDGFRB THY1", ("Cancer Epithelial", "69 EPCAM KRT19"): "EPCAM KRT19", ("Cancer Epithelial", "75 EPCAM KRT19 KRT8 KRT18"): "EPCAM KRT19 KRT8 KRT18"}
def raw_load(fn):
    f = h5py.File(RAW + fn, "r"); o = read_obs(f, ["pathologist_annotation"] + ST); v = f["var"]["feature_name"]; cats = np.asarray([x.decode() if isinstance(x, bytes) else x for x in v["categories"][:]], object)
    sym = np.asarray([str(x).split("_ENSG")[0] for x in cats[v["codes"][:]]], object); g = f["X"]
    X = sp.csr_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=tuple(g.attrs["shape"])); return o, X, sym
def cp10k(X): t = np.asarray(X.sum(1)).ravel(); Y = sp.diags(1e4 / np.maximum(t, 1)) @ X.tocsr(); Y.data = np.log1p(Y.data); return Y.tocsc()
def run(tag, sec, o, Xlog, sym, rows, rawcounts=None):
    """o: obs frame (stereoscope cols), Xlog csc log-expression (spots x genes)"""
    idx = {}
    for i, g in enumerate(sym):
        idx.setdefault(g, i)
    ann = o.pathologist_annotation.notna().values & ~o.pathologist_annotation.isin(["Artifacts"]).values
    det = None
    if rawcounts is not None: det = np.asarray((rawcounts[np.where(ann)[0]] > 0).mean(0)).ravel() >= 0.05   # 69's filter, over annotated spots
    sc = o[ST].apply(pd.to_numeric)
    for (cell, mname), gl in MODS.items():
        for filt in ([False, True] if det is not None else [False]):
            gs = [g for g in gl.split() if g in idx and (not filt or det[idx[g]])]
            if not gs: rows.append(dict(spot_set=tag, section=sec, n_spots=len(o), cell_type=cell, markers=mname, detection_filter=filt, genes_used="none", module="NA", rho=np.nan)); continue
            M = Xlog[:, [idx[g] for g in gs]].toarray(); ok = np.isfinite(sc[cell].values)
            for mod, v in [("mean_log", M.mean(1)), ("mean_z", ((M - M.mean(0)) / (M.std(0) + 1e-9)).mean(1))]:
                if len(gs) == 1 and mod == "mean_z": continue
                rows.append(dict(spot_set=tag, section=sec, n_spots=int(ok.sum()), cell_type=cell, markers=mname, detection_filter=filt, genes_used=",".join(gs), module=mod, rho=spearmanr(sc[cell].values[ok], v[ok])[0]))
rows = []
# M2 live
f = h5py.File(LIVE, "r"); olive = read_obs(f, ["pathologist_annotation"] + ST); vv = read_var(f); g = f["X"]; Xl = sp.csr_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=(len(olive), len(vv))).tocsc()
run("M2 live 1448 (live X)", "M2", olive, Xl, np.asarray(vv.index.astype(str)), rows)
o2, X2, s2 = raw_load("GSM6592049_M2.h5ad"); has = o2[ST].apply(pd.to_numeric).notna().all(1).values
a3 = o2.pathologist_annotation.isin(["Tumor stroma fibrous", "Tumor cells", "Tumor stroma with inflammation"]).values; aall = o2.pathologist_annotation.notna().values
sets = {"M2 raw 3-class 1371 (69)": a3, "M2 raw all annotated 1672": aall, "M2 raw with stereoscope 1848": has}
for tag, m in sets.items():
    k = np.where(m)[0]; run(tag, "M2", o2.iloc[k], cp10k(X2[k]), s2, rows, rawcounts=X2[k] if tag.startswith("M2 raw 3") or tag.startswith("M2 raw all") else None)
# M2 raw restricted to barcodes of the live object, normalised CP10k
com = o2.index.isin(olive.index); k = np.where(com)[0]; run(f"M2 raw CP10k, live barcodes {len(k)}", "M2", o2.iloc[k], cp10k(X2[k]), s2, rows)
print("live barcodes in raw:", int(com.sum()), "of", len(olive), "; live spots with annotation:", int(olive.pathologist_annotation.notna().sum()))
print("raw M2 annotated 1672 -> in live:", int(o2.index[aall].isin(olive.index).sum()), "; 3-class 1371 -> in live:", int(o2.index[a3].isin(olive.index).sum()))
o5, X5, s5 = raw_load("GSM6592052_M5.h5ad"); has5 = o5[ST].apply(pd.to_numeric).notna().all(1).values; a5 = o5.pathologist_annotation.notna().values
for tag, m in {"M5 raw annotated 1684 (69/75)": a5, "M5 raw with stereoscope 2104": has5}.items():
    k = np.where(m)[0]; run(tag, "M5", o5.iloc[k], cp10k(X5[k]), s5, rows, rawcounts=X5[k] if "annotated" in tag else None)
R = pd.DataFrame(rows); R.to_csv("results/132_reconcile_layer_numbers.csv", index=False, float_format="%.4g")
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500); pd.set_option("display.max_colwidth", 40)
print(R.round(3).to_string(index=False))
