#!/usr/bin/env python
"""[155: how often does the Spatial Gradient tab call an unrelated feature significant? Calibration of its random-region comparison on the four
BRCA sections (M2, M5, M8, M11), run with the tool's own code (backend/spatial_gradient.py).]
Question: for a reference region that has nothing to do with the features, which share of features gets p < 0.05? A correct test gives 5 %.
Regions without any relation to the tested section:
  compact   a random centre spot plus its nearest spots, 5 / 10 / 30 % of the section (what the random-region null assumes).
  hotspot   the top 10 % of a PROGENy score of ANOTHER patient's section, laid over this section by relative position. Patchy, like a hotspot
            defined from a score, but unrelated to the values of this section.
Features: 14 PROGENy pathways + 8 cell-type shares of the section itself (real maps with their real autocorrelation). Tested spots: outside the
region and whole section. With and without adjustment (sequencing depth, and cell-type composition for the pathways).
For comparison: Moran surrogates of the distance map (the null of the Group Contrast tab, used for a gradient in script 73), whole section only.
Limits: four sections of one study; the features of a section are correlated, so the rates carry more uncertainty than their number suggests. A
region with a fixed relation to the tissue shape (e.g. in the centre) is not covered: there a centre-to-edge trend gives small p by itself.
Output: results/155_gradient_null_calibration.csv (one row per region and setting), printed summary. Run: python 155_gradient_region_null_calibration.py"""
import os, sys, warnings
import numpy as np, pandas as pd, scanpy as sc
from scipy.spatial import cKDTree
from scipy.stats import rankdata
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
BACKEND = os.path.abspath(os.path.join(HERE, "../../../backend")); sys.path.insert(0, BACKEND)
import group_contrast as gc, spatial_correlation as scorr, spatial_gradient as sg  # noqa: E402

SECTIONS = {"M2": "brca_visium", "M5": "brca_visium_m5", "M8": "brca_visium_m8", "M11": "brca_visium_m11"}
N_COMPACT, FRACTIONS, LAYERS, PATHWAYS = 25, (0.05, 0.10, 0.30), ("pathway", "celltype_scores"), "pathway_activity_score_mlm"


class MoranSurrogates(sg.GradientMethod):
    """Rank correlation with distance against sign-flip surrogates of the distance ranks, as in Group Contrast."""
    id, draws_default, draws_options = "moran", 1000, (1000,)

    def fit(self, pb):
        y = sg._unit(np.apply_along_axis(rankdata, 0, pb.Y).T, pb.Q)
        d = scorr.residualise(pb.Q, rankdata(pb.reg.distance)[None, :])[0]
        V = gc._eigvecs(pb.adata, pb.reg.tested, np.asarray(pb.adata.obsm["spatial"], float)[pb.reg.tested, :2])
        signs = np.random.default_rng(pb.seed).choice([-1.0, 1.0], size=(pb.draws, V.shape[1]))
        null = sg._unit((signs * (V.T @ d)) @ V.T, pb.Q) @ y.T
        r = (d / np.linalg.norm(d)) @ y.T
        return sg.MethodResult(effect=r, p=(1 + (np.abs(null) >= np.abs(r)).sum(0)) / (1 + pb.draws), n_draws=pb.draws)


sg.METHODS["moran"] = MoranSurrogates()


def unit_box(xy):
    return (xy - xy.min(0)) / np.ptp(xy, axis=0)


def rate(adata, mask, tested, method, adjust, seed):
    """Share of features with p < 0.05 for the region `mask`."""
    adata.obs["synthetic_region"] = pd.Categorical(np.where(mask, "region", "other"))
    spec = sg.RegionSpec("synthetic_region", ("region",), tested=tested)
    p = [f["p"] for layer in LAYERS for f in sg.compute_gradient(
        adata, spec, layer, method=method, adjust_depth=adjust, adjust_composition=adjust and layer == "pathway", seed=seed)["features"]]
    return float(np.mean(np.array(p) < 0.05)), len(p)


data = {k: sc.read_h5ad(os.path.join(BACKEND, "data", v, "adata.h5ad")) for k, v in SECTIONS.items()}
rng, rows = np.random.default_rng(11), []
for name, adata in data.items():
    xy = np.asarray(adata.obsm["spatial"], float)[:, :2]; tree = cKDTree(xy); regions = []
    for frac in FRACTIONS:
        for _ in range(N_COMPACT):
            m = np.zeros(adata.n_obs, bool); m[tree.query(xy[rng.integers(adata.n_obs)], k=int(frac * adata.n_obs))[1]] = True
            regions.append(("compact", f"{frac:.0%}", m))
    for other, odata in data.items():
        if other == name: continue
        near = cKDTree(unit_box(np.asarray(odata.obsm["spatial"], float)[:, :2])).query(unit_box(xy))[1]
        for pw in odata.obsm[PATHWAYS].columns:
            v = np.asarray(odata.obsm[PATHWAYS][pw], float)[near]
            regions.append(("hotspot", "10%", v >= np.quantile(v, 0.9)))
    for i, (kind, size, m) in enumerate(regions):
        largest = sg._patches(sg._coordinates(adata), np.flatnonzero(m))[1]
        for method, tested in (("rank_region", "outside"), ("rank_region", "all"), ("moran", "all")):
            for adjust in (False, True):
                r, n = rate(adata, m, tested, method, adjust, i)
                rows.append(dict(section=name, region=kind, size=size, largest_patch=largest, method=method, tested=tested, adjusted=adjust, n_features=n, share_p05=r))
    print(name, "done", len(regions), "regions", flush=True)
out = pd.DataFrame(rows); out.to_csv(os.path.join(HERE, "results", "155_gradient_null_calibration.csv"), index=False, float_format="%.4g")
keys = ["method", "tested", "adjusted", "region", "size"]
per_section = out.groupby(keys + ["section"]).share_p05.mean().unstack()
per_section.insert(0, "mean", per_section.mean(axis=1))
print((100 * per_section).round(1).to_string())
