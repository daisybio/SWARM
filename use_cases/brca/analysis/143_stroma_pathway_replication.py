#!/usr/bin/env python
"""[143: does the fibrous-vs-immune stroma pathway contrast replicate across the four annotated GSE213688 sections?]

Sections: M2 (GSM6592049, CL-like1; the live tool dataset), M5 (GSM6592052), M8 (GSM6592055), M11 (GSM6592058).
GEO files in results/140_geo_m2 (M2) and results/143_geo_sections (M5, M8, M11): filtered_feature_bc_matrix.h5,
tissue_positions_list.csv.gz, pathologist_annotations.csv.gz. All four carry a fibrous and a lymphoid/TIL stroma class.

Per section: CP10k+log1p over in-tissue spots, PROGENy activity with the same model and the same estimator as the tool
(backend/data/progeny_model_human.csv, decoupler `mlm`), then the fibrous-vs-immune contrast on the annotated stroma
spots: partial rank correlation of the class indicator with every pathway given [1, log10 nUMI] (Frisch-Waugh),
p from 3,000 Moran spectral surrogates (spatial_contrast.contrast), BH q over the 14 pathways. AUC is the raw effect
size. The depth covariate is not optional: without it the test is strongly anti-conservative in these sections.

Replication statistic: for every pathway, the sign in the other three sections and how many reach |z| > 1.96.
Output: results/143_stroma_pathway_replication.csv + .log
Run: python 143_stroma_pathway_replication.py [nsurr]
"""
import sys, time, pathlib, numpy as np, pandas as pd, h5py, scipy.sparse as sp
from scipy.stats import rankdata
HERE = pathlib.Path(__file__).resolve().parent; UC = HERE.parents[1]
sys.path.insert(0, str(UC / "heart_avn" / "analysis"))
from spatial_contrast import contrast, bh
import anndata as ad, decoupler as dc

NS = int(sys.argv[1]) if len(sys.argv) > 1 else 3000
PROGENY = UC.parents[0] / "backend" / "data" / "progeny_model_human.csv"
SEC = {
    "M2":  (HERE / "results" / "140_geo_m2", "GSM6592049_M2",
            {"Tumor stroma fibrous": "fibrous", "Tumor stroma with inflammation": "immune", "Tumor cells": "tumour"}),
    "M5":  (HERE / "results" / "143_geo_sections", "GSM6592052_M5",
            {"Fibrosis": "fibrous", "High TILs Stroma": "immune", "Tumour Cells": "tumour"}),
    "M8":  (HERE / "results" / "143_geo_sections", "GSM6592055_M8",
            {"Fibrous stroma": "fibrous", "Lymphoid stroma": "immune", "In situ Carcinoma*": "tumour"}),
    "M11": (HERE / "results" / "143_geo_sections", "GSM6592058_M11",
            {"Fibrosis": "fibrous", "Lymphocytes": "immune", "In Situ Carcinoma": "tumour"}),
}
t0 = time.time(); log = lambda *a: print(f"[{time.time()-t0:5.0f}s]", *a, flush=True)
net = pd.read_csv(PROGENY)[["source", "target", "weight"]]
log("PROGENy model:", net.source.nunique(), "pathways,", len(net), "edges")

def auc(x, m):
    r = rankdata(x); n1 = m.sum(); return float((r[m].sum() - n1 * (n1 + 1) / 2) / (n1 * (len(x) - n1)))

rows = []
for sec, (folder, stem, cls_map) in SEC.items():
    fm = h5py.File(folder / f"{stem}_filtered_feature_bc_matrix.h5", "r")["matrix"]
    shape = tuple(fm["shape"][:])
    X = sp.csc_matrix((fm["data"][:], fm["indices"][:], fm["indptr"][:]), shape=shape).T.tocsr()
    bc = np.asarray([b.decode() for b in fm["barcodes"][:]], object)
    sym = np.asarray([b.decode() for b in fm["features"]["name"][:]], object)
    pos = pd.read_csv(folder / f"{stem}_tissue_positions_list.csv.gz", header=None, index_col=0)
    ann = pd.read_csv(folder / f"{stem}_pathologist_annotations.csv.gz", index_col=0).iloc[:, 0]
    xy = pos.loc[bc, [5, 4]].values.astype(float)
    cls = ann.reindex(bc).map(cls_map).values
    tot = np.asarray(X.sum(1)).ravel(); nu = np.log10(tot + 1)
    Xn = sp.diags(1e4 / np.maximum(tot, 1)) @ X; Xn.data = np.log1p(Xn.data)
    A = ad.AnnData(Xn.tocsr(), obs=pd.DataFrame(index=pd.Index(bc.astype(str))),
                   var=pd.DataFrame(index=pd.Index(pd.Series(sym.astype(str)).values)))
    A.var_names_make_unique()
    dc.mt.mlm(data=A, net=net, verbose=False, raw=False)
    S = A.obsm["score_mlm"]
    S = S if isinstance(S, pd.DataFrame) else pd.DataFrame(S)
    log(f"{sec}: {X.shape[0]} spots, {X.shape[1]} genes | classes {pd.Series(cls).value_counts(dropna=True).to_dict()} "
        f"| pathways scored {S.shape[1]}")

    ia = np.where(cls == "fibrous")[0]; ib = np.where(cls == "immune")[0]
    u = np.r_[ia, ib]; ind = np.r_[np.ones(len(ia)), np.zeros(len(ib))]
    M = S.values[u].astype(float)
    res = contrast(np.apply_along_axis(rankdata, 0, M), ind, np.column_stack([np.ones(len(u)), nu[u]]),
                   xy[u], nsurr=NS, seed=143)
    q = bh(res["p"])
    log(f"{sec}: fibrous {len(ia)} vs immune {len(ib)} | mean log10 nUMI {nu[ia].mean():.2f} vs {nu[ib].mean():.2f} "
        f"| pathways q<0.05: {int((q < 0.05).sum())}/{S.shape[1]}")
    for j, pw in enumerate(S.columns):
        rows.append(dict(section=sec, pathway=str(pw), n_fibrous=len(ia), n_immune=len(ib),
                         auc_fibrous_gt_immune=round(auc(M[:, j], ind == 1), 3),
                         partial_r=round(float(res["r"][j]), 3), z=round(float(res["z"][j]), 2),
                         p=float(res["p"][j]), q=float(q[j])))

df = pd.DataFrame(rows)
out = HERE / "results" / "143_stroma_pathway_replication.csv"; df.to_csv(out, index=False)
pv = df.pivot(index="pathway", columns="section", values="z")[["M2", "M5", "M8", "M11"]]
av = df.pivot(index="pathway", columns="section", values="auc_fibrous_gt_immune")[["M2", "M5", "M8", "M11"]]
summary = pd.DataFrame({
    "z_M2": pv.M2, "z_M5": pv.M5, "z_M8": pv.M8, "z_M11": pv.M11,
    "same_sign_as_M2": (np.sign(pv).eq(np.sign(pv.M2), axis=0)).sum(1),
    "n_sections_z_gt_1.96": (pv.abs() > 1.96).sum(1),
    "min_auc": av.min(1).round(3), "max_auc": av.max(1).round(3),
}).sort_values("n_sections_z_gt_1.96", ascending=False)
pd.set_option("display.width", 220, "display.max_columns", 20)
print("\n== fibrous vs immune stroma, PROGENy activity, z (positive = higher in fibrous) ==")
print(summary.to_string())
print("\nPathways with the same sign in all 4 sections and |z|>1.96 in at least 3:")
print(summary[(summary["same_sign_as_M2"] == 4) & (summary["n_sections_z_gt_1.96"] >= 3)].index.tolist())
summary.to_csv(HERE / "results" / "143_stroma_pathway_summary.csv")
log("wrote", out)
