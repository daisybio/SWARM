#!/usr/bin/env python
"""[149: per-spot values behind the box plots of the lymphocyte-control panel of the BRCA figure.]

145 reports one partial rank correlation per section: JAK-STAT vs the class indicator (fibrous vs lymphocyte-rich stroma),
given log10 nUMI ("depth") and given depth + the measured lymphocyte lineage module ("depth+lymphocyte"). A box plot needs
the spots behind that number. By Frisch-Waugh the partial correlation is the correlation of the class indicator with the
JAK-STAT ranks after both are residualised on the covariates, so the per-spot quantity drawn is
    adjusted JAK-STAT = (rank of JAK-STAT among the contrast spots, residualised on the covariates) / n
i.e. the covariate-adjusted rank in fractions of the spot count; fibrous minus lymphocyte-rich is what r measures.

Sections, loader, normalisation, PROGENy MLM and lineage module exactly as 145. MLM: decoupler's dc.mt.mlm (as 145); the script
asserts that every r reproduces 145. No surrogates here: p/q stay those of 145.
Output: results/149_stroma_box_residuals.csv (one row per contrast spot and covariate set) + .log
--m2-all: M2 on all 1,848 annotated in-tissue spots (the version used in the paper); without it, on the 1,448 spots of the
CELLxGENE object. Output with --m2-all: results/149_stroma_box_residuals_m2all.csv.
"""
import sys, time, pathlib, numpy as np, pandas as pd, h5py, scipy.sparse as sp
from scipy.stats import rankdata
HERE = pathlib.Path(__file__).resolve().parent; UC = HERE.parents[1]
PROGENY = UC.parents[0] / "backend" / "data" / "progeny_model_human.csv"
LIVE = "/path/to/SWARM/backend/data/brca_visium/adata.h5ad"
import os
LIVE = os.environ.get("SWARM_BRCA_ADATA", LIVE)
M2ALL = "--m2-all" in sys.argv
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


def mlm_jakstat(Xn, genes):
    """JAK-STAT MLM score per spot, decoupler as in 145 (an own OLS refit did not reproduce 145's r, so none is offered)."""
    import anndata as ad, decoupler as dc
    A = ad.AnnData(Xn, obs=pd.DataFrame(index=[str(i) for i in range(Xn.shape[0])]), var=pd.DataFrame(index=genes))
    A.var_names_make_unique()
    dc.mt.mlm(data=A, net=net, verbose=False, raw=False)
    S = A.obsm["score_mlm"]; S = S if isinstance(S, pd.DataFrame) else pd.DataFrame(S)
    return np.asarray(S["JAK-STAT"], float), "decoupler"


with h5py.File(LIVE, "r") as fl:
    live_bc = set(np.asarray([b.decode() if isinstance(b, bytes) else b for b in fl["obs"]["_index"][:]], object))
ref = pd.read_csv(HERE / "results" / "145_stroma_controls.csv")
rows = []
for sec, (folder, stem, cls_map) in SEC.items():
    fm = h5py.File(folder / f"{stem}_filtered_feature_bc_matrix.h5", "r")["matrix"]
    X = sp.csc_matrix((fm["data"][:], fm["indices"][:], fm["indptr"][:]), shape=tuple(fm["shape"][:])).T.tocsr()
    bc = np.asarray([b.decode() for b in fm["barcodes"][:]], object)
    sym = np.asarray([b.decode() for b in fm["features"]["name"][:]], object)
    ann = pd.read_csv(folder / f"{stem}_pathologist_annotations.csv.gz", index_col=0).iloc[:, 0]
    cls = ann.reindex(bc).map(cls_map).values
    tot = np.asarray(X.sum(1)).ravel(); nu = np.log10(tot + 1)
    Xn = sp.diags(1e4 / np.maximum(tot, 1)) @ X; Xn.data = np.log1p(Xn.data); Xn = Xn.tocsr()
    js, how = mlm_jakstat(Xn, sym.astype(str))
    keep = np.array([b in live_bc for b in bc]) if (sec == "M2" and not M2ALL) else np.ones(len(bc), bool)   # M2: old live set
    vname = "live spot set" if (sec == "M2" and not M2ALL) else "all annotated spots"
    ia = np.where((cls == "fibrous") & keep)[0]; ib = np.where((cls == "immune") & keep)[0]
    u = np.r_[ia, ib]; ind = np.r_[np.ones(len(ia)), np.zeros(len(ib))]
    gi = {}
    for i, gname in enumerate(sym):
        gi.setdefault(gname, i)
    cols = [gi[gname] for gname in LINEAGE if gname in gi]
    Lm = np.asarray(Xn[u][:, cols].todense())
    imm = ((Lm - Lm.mean(0)) / (Lm.std(0) + 1e-9)).mean(1)
    rk = rankdata(js[u])
    for cov, Z in [("depth", np.column_stack([np.ones(len(u)), nu[u]])),
                   ("depth+lymphocyte", np.column_stack([np.ones(len(u)), nu[u], imm]))]:
        Zp = np.linalg.pinv(Z)
        e = rk - Z @ (Zp @ rk); dres = ind - Z @ (Zp @ ind)
        r = float(dres @ e / (np.linalg.norm(dres) * np.linalg.norm(e)))
        want = ref[(ref.section == sec) & (ref.spot_set == vname) & (ref.pathway == "JAK-STAT")].iloc[0]
        r145 = float(want.r_depth if cov == "depth" else want.r_lymph)
        log(f"{sec} [{vname}] {cov}: fibrous {len(ia)} vs lymphocyte-rich {len(ib)} | MLM {how} | partial r {r:+.3f} "
            f"(145: {r145:+.3f}) | median adjusted rank fibrous {np.median(e[:len(ia)]) / len(u):+.3f}, "
            f"lymphocyte-rich {np.median(e[len(ia):]) / len(u):+.3f}")
        assert abs(r - r145) < 0.006, f"{sec} {cov}: r {r:.3f} does not reproduce 145 ({r145:.3f})"
        rows += [dict(section=sec, spot_set=vname, covariates=cov, barcode=bc[k],
                      stroma=("fibrous" if ind[i] == 1 else "lymphocyte-rich"), adj_rank=round(float(e[i]) / len(u), 5),
                      partial_r=round(r, 3)) for i, k in enumerate(u)]
out = HERE / "results" / ("149_stroma_box_residuals_m2all.csv" if M2ALL else "149_stroma_box_residuals.csv")
pd.DataFrame(rows).to_csv(out, index=False)
log("saved", out, len(rows), "rows")
