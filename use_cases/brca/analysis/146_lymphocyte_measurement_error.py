#!/usr/bin/env python
"""[146: how much residual lymphocyte confounding can the marker control leave?]

145 adjusts the fibrous-vs-immune JAK-STAT contrast for a 7-gene lymphocyte lineage module and the effect attenuates by
7-16%. This does not prove independence: the module is sparse and noisy, and a covariate
measured with error leaves residual confounding, so a small attenuation is also what imperfect measurement produces.

This script does not claim independence. It asks the answerable version: given how reliably the module measures
*something* (Cronbach alpha over the markers on the contrast spots), what does the contrast look like if the covariate
is disattenuated, and how unreliable would the module have to be for the effect to reach zero?

Model: ranks, everything first residualised on [1, log10 nUMI]. With W = T + e and reliability rho,
r_xT = r_xW/sqrt(rho), r_yT = r_yW/sqrt(rho), partial r(x,y|T) = (r_xy - r_xT r_yT)/sqrt((1-r_xT^2)(1-r_yT^2)).
rho_crit is the reliability at which that expression hits 0 (below it the formula is out of range / the effect could be
explained away). Sensitivity analysis, not a significance test: it bounds one confounder, measured as a module, and says
nothing about myeloid cells or about validity (whether the module measures abundance at all).
Output: results/146_lymphocyte_measurement_error.csv + .log
"""
import sys, time, pathlib, numpy as np, pandas as pd, h5py, scipy.sparse as sp
from scipy.stats import rankdata
HERE = pathlib.Path(__file__).resolve().parent; UC = HERE.parents[1]
import anndata as ad, decoupler as dc
PROGENY = UC.parents[0] / "backend" / "data" / "progeny_model_human.csv"
LIVE = "/path/to/SWARM/backend/data/brca_visium/adata.h5ad"
LINEAGE = ["PTPRC", "CD3D", "CD3E", "CD2", "CD8A", "MS4A1", "CD79A"]
SEC = {"M2":  (HERE / "results" / "140_geo_m2", "GSM6592049_M2", {"Tumor stroma fibrous": "fibrous", "Tumor stroma with inflammation": "immune"}),
       "M5":  (HERE / "results" / "143_geo_sections", "GSM6592052_M5", {"Fibrosis": "fibrous", "High TILs Stroma": "immune"}),
       "M8":  (HERE / "results" / "143_geo_sections", "GSM6592055_M8", {"Fibrous stroma": "fibrous", "Lymphoid stroma": "immune"}),
       "M11": (HERE / "results" / "143_geo_sections", "GSM6592058_M11", {"Fibrosis": "fibrous", "Lymphocytes": "immune"})}
t0 = time.time(); log = lambda *a: print(f"[{time.time()-t0:5.0f}s]", *a, flush=True)
net = pd.read_csv(PROGENY)[["source", "target", "weight"]]
with h5py.File(LIVE, "r") as fl:
    live_bc = set(np.asarray([b.decode() if isinstance(b, bytes) else b for b in fl["obs"]["_index"][:]], object))

def resid(v, Z):
    v = np.asarray(v, float); return v - Z @ (np.linalg.pinv(Z) @ v)

def partial_given_rho(r_xy, r_xw, r_yw, rho):
    a, b = r_xw / np.sqrt(rho), r_yw / np.sqrt(rho)
    if abs(a) >= 1 or abs(b) >= 1: return np.nan
    return (r_xy - a * b) / np.sqrt((1 - a ** 2) * (1 - b ** 2))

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
    A = ad.AnnData(Xn, obs=pd.DataFrame(index=pd.Index(bc.astype(str))), var=pd.DataFrame(index=pd.Index(sym.astype(str))))
    A.var_names_make_unique(); dc.mt.mlm(data=A, net=net, verbose=False, raw=False)
    S = A.obsm["score_mlm"]; S = S if isinstance(S, pd.DataFrame) else pd.DataFrame(S)
    gi = {g: i for i, g in enumerate(A.var_names)}
    sets = {"all annotated spots": np.ones(len(bc), bool)}
    if sec == "M2": sets["live spot set"] = np.array([b in live_bc for b in bc])
    for vname, keep in sets.items():
        ia = np.where((cls == "fibrous") & keep)[0]; ib = np.where((cls == "immune") & keep)[0]
        u = np.r_[ia, ib]; d = np.r_[np.ones(len(ia)), np.zeros(len(ib))]
        M = np.asarray(Xn[u][:, [gi[g] for g in LINEAGE]].todense())
        det = (M > 0).mean(0)
        Zm = (M - M.mean(0)) / (M.std(0) + 1e-9)
        k = Zm.shape[1]; C = np.corrcoef(Zm, rowvar=False)
        rbar = (C.sum() - k) / (k * (k - 1)); alpha = k * rbar / (1 + (k - 1) * rbar)   # Cronbach, standardised items
        Z = np.column_stack([np.ones(len(u)), nu[u]])
        x = resid(rankdata(d), Z); y = resid(rankdata(S["JAK-STAT"].values[u]), Z); w = resid(rankdata(Zm.mean(1)), Z)
        n = lambda v: v / (np.linalg.norm(v) + 1e-12)
        r_xy, r_xw, r_yw = float(n(x) @ n(y)), float(n(x) @ n(w)), float(n(y) @ n(w))
        grid = np.linspace(0.05, 1.0, 191)
        vals = np.array([partial_given_rho(r_xy, r_xw, r_yw, g) for g in grid])
        ok = np.isfinite(vals)
        crit = next((g for g, v in zip(grid[ok], vals[ok]) if v >= 0), np.nan)  # reliability where the effect reaches 0
        rows.append(dict(section=sec, spot_set=vname, n_fibrous=len(ia), n_immune=len(ib),
                         marker_detection_min=round(float(det.min()), 3), marker_detection_median=round(float(np.median(det)), 3),
                         cronbach_alpha=round(float(alpha), 3), r_unadjusted=round(r_xy, 3),
                         r_adj_observed_module=round(partial_given_rho(r_xy, r_xw, r_yw, 1.0), 3),
                         r_adj_rho_alpha=round(partial_given_rho(r_xy, r_xw, r_yw, max(alpha, 0.05)), 3),
                         r_adj_rho_050=round(partial_given_rho(r_xy, r_xw, r_yw, 0.5), 3),
                         r_adj_rho_030=round(partial_given_rho(r_xy, r_xw, r_yw, 0.3), 3),
                         rho_crit=(round(float(crit), 2) if np.isfinite(crit) else "never in 0.05-1"),
                         corr_class_vs_module=round(r_xw, 3), corr_jakstat_vs_module=round(r_yw, 3)))
        log(f"{sec} [{vname}] alpha {alpha:.2f} | marker detection {det.min():.3f}-{det.max():.3f} | r {r_xy:+.3f} "
            f"-> adj {rows[-1]['r_adj_observed_module']:+.3f} | disattenuated rho=0.5 {rows[-1]['r_adj_rho_050']:+.3f}, "
            f"rho=0.3 {rows[-1]['r_adj_rho_030']:+.3f} | reaches 0 at rho {rows[-1]['rho_crit']}")
df = pd.DataFrame(rows); df.to_csv(HERE / "results" / "146_lymphocyte_measurement_error.csv", index=False)
pd.set_option("display.width", 240, "display.max_columns", 25)
print("\n== lymphocyte module: reliability and disattenuated contrast (JAK-STAT, fibrous vs immune) ==")
print(df.to_string(index=False))
