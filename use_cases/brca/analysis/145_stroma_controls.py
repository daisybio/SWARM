#!/usr/bin/env python
"""[145: two controls of the stroma use case: lymphocyte content and gene-set specificity]

A  Lymphocyte content. A composition control based on the stereoscope layer is weak here: its B/T columns
   agree poorly with marker genes in this dataset (132). Here the lymphocyte content is measured instead: a marker module of
   LINEAGE markers only (PTPRC CD3D CD3E CD2 CD8A MS4A1 CD79A; CD74 is deliberately excluded, it is interferon-inducible)
   enters the contrast as a third covariate, in all four sections.
B  Specificity of the pathway. Competitive test: is the JAK-STAT target set shifted more than gene sets of
   the same size matched on mean expression and detection rate (1,000 draws)? This asks for specificity of the set, where
   the Moran-surrogate p of the pathway score asks for spatial significance; the two are complementary.

Sections and loader as in 143. Output: results/145_stroma_controls.csv + .log
"""
import sys, time, pathlib, numpy as np, pandas as pd, h5py, scipy.sparse as sp
from scipy.stats import rankdata
HERE = pathlib.Path(__file__).resolve().parent; UC = HERE.parents[1]
sys.path.insert(0, str(UC / "heart_avn" / "analysis"))
from spatial_contrast import contrast, bh
import anndata as ad, decoupler as dc

NS = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
NDRAW = 1000
PROGENY = UC.parents[0] / "backend" / "data" / "progeny_model_human.csv"
LIVE = "/path/to/SWARM/backend/data/brca_visium/adata.h5ad"
LINEAGE = ["PTPRC", "CD3D", "CD3E", "CD2", "CD8A", "MS4A1", "CD79A"]
SEC = {
    "M2":  (HERE / "results" / "140_geo_m2", "GSM6592049_M2",
            {"Tumor stroma fibrous": "fibrous", "Tumor stroma with inflammation": "immune"}),
    "M5":  (HERE / "results" / "143_geo_sections", "GSM6592052_M5",
            {"Fibrosis": "fibrous", "High TILs Stroma": "immune"}),
    "M8":  (HERE / "results" / "143_geo_sections", "GSM6592055_M8",
            {"Fibrous stroma": "fibrous", "Lymphoid stroma": "immune"}),
    "M11": (HERE / "results" / "143_geo_sections", "GSM6592058_M11",
            {"Fibrosis": "fibrous", "Lymphocytes": "immune"}),
}
t0 = time.time(); log = lambda *a: print(f"[{time.time()-t0:5.0f}s]", *a, flush=True)
net = pd.read_csv(PROGENY)[["source", "target", "weight"]]

# live barcodes, so M2 can also be run on exactly the spot set the tool serves
with h5py.File(LIVE, "r") as fl:
    live_bc = set(np.asarray([b.decode() if isinstance(b, bytes) else b for b in fl["obs"]["_index"][:]], object))

rows = []
for sec, (folder, stem, cls_map) in SEC.items():
    fm = h5py.File(folder / f"{stem}_filtered_feature_bc_matrix.h5", "r")["matrix"]
    X = sp.csc_matrix((fm["data"][:], fm["indices"][:], fm["indptr"][:]), shape=tuple(fm["shape"][:])).T.tocsr()
    bc = np.asarray([b.decode() for b in fm["barcodes"][:]], object)
    sym = np.asarray([b.decode() for b in fm["features"]["name"][:]], object)
    pos = pd.read_csv(folder / f"{stem}_tissue_positions_list.csv.gz", header=None, index_col=0)
    ann = pd.read_csv(folder / f"{stem}_pathologist_annotations.csv.gz", index_col=0).iloc[:, 0]
    xy = pos.loc[bc, [5, 4]].values.astype(float)
    cls = ann.reindex(bc).map(cls_map).values
    tot = np.asarray(X.sum(1)).ravel(); nu = np.log10(tot + 1)
    Xn = sp.diags(1e4 / np.maximum(tot, 1)) @ X; Xn.data = np.log1p(Xn.data); Xn = Xn.tocsr()
    A = ad.AnnData(Xn, obs=pd.DataFrame(index=pd.Index(bc.astype(str))), var=pd.DataFrame(index=pd.Index(sym.astype(str))))
    A.var_names_make_unique()
    dc.mt.mlm(data=A, net=net, verbose=False, raw=False)
    S = A.obsm["score_mlm"]; S = S if isinstance(S, pd.DataFrame) else pd.DataFrame(S)

    variants = {"all annotated spots": np.ones(len(bc), bool)}
    if sec == "M2":
        variants["live spot set"] = np.array([b in live_bc for b in bc])
    for vname, keep in variants.items():
        ia = np.where((cls == "fibrous") & keep)[0]; ib = np.where((cls == "immune") & keep)[0]
        u = np.r_[ia, ib]; ind = np.r_[np.ones(len(ia)), np.zeros(len(ib))]
        # lineage module on the contrast spots (z per gene, then mean)
        gi = {g: i for i, g in enumerate(A.var_names)}
        cols = [gi[g] for g in LINEAGE if g in gi]
        Lm = np.asarray(Xn[u][:, cols].todense())
        imm = ((Lm - Lm.mean(0)) / (Lm.std(0) + 1e-9)).mean(1)
        Rk = np.apply_along_axis(rankdata, 0, S.values[u].astype(float))
        out = {}
        for cov, Z in [("depth", np.column_stack([np.ones(len(u)), nu[u]])),
                       ("depth+lymphocyte", np.column_stack([np.ones(len(u)), nu[u], imm]))]:
            res = contrast(Rk, ind, Z, xy[u], nsurr=NS, seed=145); q = bh(res["p"])
            out[cov] = (res, q)
        for j, pw in enumerate(S.columns):
            r0, q0 = out["depth"]; r1, q1 = out["depth+lymphocyte"]
            rows.append(dict(section=sec, spot_set=vname, pathway=str(pw), n_fibrous=len(ia), n_immune=len(ib),
                             r_depth=round(float(r0["r"][j]), 3), z_depth=round(float(r0["z"][j]), 2),
                             p_depth=float(r0["p"][j]), q_depth=float(q0[j]),
                             r_lymph=round(float(r1["r"][j]), 3), z_lymph=round(float(r1["z"][j]), 2),
                             p_lymph=float(r1["p"][j]), q_lymph=float(q1[j])))
        js = [r for r in rows if r["section"] == sec and r["spot_set"] == vname and r["pathway"] == "JAK-STAT"][0]
        log(f"{sec} [{vname}] fibrous {len(ia)} vs immune {len(ib)} | lymphocyte module markers {len(cols)}/{len(LINEAGE)} "
            f"| JAK-STAT r {js['r_depth']:+.3f} (p {js['p_depth']:.4f}) -> with lymphocyte covariate {js['r_lymph']:+.3f} "
            f"(p {js['p_lymph']:.4f}, q {js['q_lymph']:.3f})")

        # ---- B: competitive, expression- and detection-matched gene sets (M2 live set only) ----
        if sec == "M2" and vname == "live spot set":
            det = np.asarray((Xn[u] > 0).mean(0)).ravel()
            keep_g = det >= 0.05
            Xd = np.asarray(Xn[u][:, keep_g].todense()); gn = np.asarray(A.var_names)[keep_g]
            Rg = np.apply_along_axis(rankdata, 0, Xd)
            Zc = np.column_stack([np.ones(len(u)), nu[u], imm])
            rg = contrast(Rg, ind, Zc, xy[u], nsurr=50, seed=145)["r"]
            mean_expr = Xd.mean(0); detg = det[keep_g]
            tgt = set(net[net.source == "JAK-STAT"].target)
            inset = np.array([g in tgt for g in gn])
            obs = float(rg[inset].mean())
            # match on (expression decile, detection decile)
            eb = pd.qcut(pd.Series(mean_expr), 10, labels=False, duplicates="drop").values
            db = pd.qcut(pd.Series(detg), 10, labels=False, duplicates="drop").values
            key = eb * 100 + db
            pool = {k: np.where(key == k)[0] for k in np.unique(key)}
            rng = np.random.default_rng(145); null = np.empty(NDRAW)
            want = key[inset]
            for d in range(NDRAW):
                pick = [rng.choice(pool[k]) for k in want]
                null[d] = rg[pick].mean()
            p_set = (1 + (null <= obs).sum()) / (1 + NDRAW)
            log(f"M2 live: JAK-STAT targets in matrix {int(inset.sum())} of {len(gn)} genes | set mean partial r {obs:+.4f} "
                f"| matched-set null mean {null.mean():+.4f} sd {null.std():.4f} | one-sided p {p_set:.4f} "
                f"(genes with lymphocyte covariate included)")
            rows.append(dict(section="M2", spot_set="live spot set", pathway="[JAK-STAT target set, competitive test]",
                             n_fibrous=len(ia), n_immune=len(ib), r_depth=np.nan, z_depth=np.nan, p_depth=np.nan,
                             q_depth=np.nan, r_lymph=round(obs, 4), z_lymph=round((obs - null.mean()) / null.std(), 2),
                             p_lymph=float(p_set), q_lymph=np.nan))

df = pd.DataFrame(rows); out = HERE / "results" / "145_stroma_controls.csv"; df.to_csv(out, index=False)
pd.set_option("display.width", 220, "display.max_columns", 20)
j = df[df.pathway == "JAK-STAT"]
print("\n== JAK-STAT: depth-adjusted vs depth + measured lymphocyte content ==")
print(j[["section", "spot_set", "n_fibrous", "n_immune", "r_depth", "p_depth", "r_lymph", "p_lymph", "q_lymph"]].to_string(index=False))
log("wrote", out)
