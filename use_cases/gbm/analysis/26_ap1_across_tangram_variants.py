#!/usr/bin/env python
"""Is the AP-1 vs distance-to-hypoxia-hotspot association (AC-gliosis-like, AC-progenitor-like, Hypoxic; at10_4a) robust to the arbitrary part of Tangram's nucleus placement?
Uses the pipeline mapping and the 7 variant mappings of 25_tangram_variants.py (seed 2, lambda_g2, lambda_r ...). For each: d_hot,i = M_i . dhot (expected distance of nucleus i to the top-10% measured-Hypoxia spots),
Spearman(d_hot, AP-1 chromVAR) and neutral-motif control within each coarse type, within-type shuffle null (z), and a spatially realistic null (300 random compact regions of hotspot size).
Run: python 26_ap1_across_tangram_variants.py -> results/26_ap1_across_tangram_variants.{log,csv}"""
import os, re, numpy as np, pandas as pd, anndata as ad
from scipy.spatial import cKDTree
from scipy.stats import spearmanr, rankdata
# SERVER_COPY (optional): prefix of a local copy of the input files
RC = os.environ.get("SERVER_COPY", "")
W = RC + "/path/to/nextflow_work/"; D = RC + "/path/to/swarm_data"; V = f"{D}/03_job_data/gbm_tangram_variants/at10_4a"
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results"); rng = np.random.default_rng(0); NP = 1000; NR = 300
mp = ad.read_h5ad(W + "64/e5e40b48760e496290e3c8185a32e5/at10_4a_mapping.h5ad"); ct = mp.obs["annotation_coarse"].astype(str).values; nuc = list(mp.obs_names); spots = list(mp.var_names)
dis = ad.read_h5ad(f"{D}/04_live/data/gbm_at10_4a_dissociated/at10_4a_dissociated_swarm_tool.h5ad", backed="r"); xy = np.asarray(dis.obsm["spatial"], float); pitch = np.median(cKDTree(xy).query(xy, k=2)[0][:, 1])
pt = ad.read_h5ad(f"{D}/03_job_data/gbm_measured_scores/at10_4a/at10_4a_dissociated_swarm_tool_patched.h5ad", backed="r"); assert (pt.obs_names == dis.obs_names).all()
h = np.asarray(pt.obsm["pathway_activity_score_mlm"]["Hypoxia"]); hot = h >= np.quantile(h, .9); tr = cKDTree(xy); sp_idx = pd.Series(np.arange(len(xy)), index=dis.obs_names).reindex(spots).values; assert not np.isnan(sp_idx).any(); sp_idx = sp_idx.astype(int)
dhot = (cKDTree(xy[hot]).query(xy)[0] / pitch)[sp_idx]
cv = pd.read_csv(W + "c0/90cad6f836de80bc757fd67b6cd63f/at10_4a_chromvar_scores.csv", index_col=0)
MAPPED = f"{D}/04_live/data/gbm_at10_4a_mapped/at10_4a_mapped_swarm_tool.h5ad"
if os.path.exists(MAPPED): m2tf = ad.read_h5ad(MAPPED, backed="r").uns["chromvar_motif_tf"]; m2tf = {str(k): str(v) for k, v in dict(m2tf).items()}
else:  # local copy without the 650 MB mapped h5ad: same motif -> TF table exported by the pipeline
    _mt = pd.read_csv(f"{D}/04_live/data/gbm_at10_4a_mapped/extra/multiome/at10_4a_motif_tf_mapping.csv"); m2tf = dict(zip(_mt.motif_id.astype(str), _mt.TF.astype(str))); up = pd.Series({c: m2tf.get(c, "") for c in cv.columns}).str.upper()
motifs = lambda names: [c for c in cv.columns if any(re.fullmatch(n, str(up[c])) for n in names)]
# 33-motif AP-1 set as in 32/33/33e/50b/102
AP1 = motifs([r"FOS(\.\d)?", r"FOSB.*", r"FOSL[12].*", r"FOS::JUN.*", r"JUN.*", r"ATF3", r"BATF.*"]); NEU = motifs(["CTCF", "SP1", "SP2", "KLF4", "ZBTB7A", "NRF1", "YY1", "MAZ", "ELK1"])
print('AP-1 motifs:', len(AP1))
# z-score each motif over the malignant nuclei only, exactly as 32_axis_prep.py does for the cache read by 33e
# which shifted rho in the third decimal against the main text / Figure e)
MAL = ["OPC-like", "OPC-NPC-like", "OPC-neuronal-like", "NPC-neuronal-like", "AC-progenitor-like", "AC-gliosis-like", "Gliosis-like", "Hypoxic", "Proliferative"]
malig = mp.obs_names[(mp.obs["cell_status"].astype(str) == "Malignant").values & np.isin(ct, MAL)]
cv = cv.reindex(malig); print("chromVAR z-scored over malignant nuclei:", len(malig))
z = (cv - cv.mean()) / cv.std(); feat = pd.DataFrame({"AP1": z[AP1].mean(1), "neutral": z[NEU].mean(1)}).reindex(nuc)
TYPES = ["AC-gliosis-like", "AC-progenitor-like", "Hypoxic", "Gliosis-like", "OPC-NPC-like", "NPC-neuronal-like"]
maps = {"pipeline_default": np.asarray(mp.X, np.float32)}
# the paper's 17 mappings = pipeline default + the 16 v*/w* variants; c*/o* seed runs were added to the folder later (set ALL_VARIANTS=1 to include them)
for n in sorted(x for x in os.listdir(V) if os.environ.get("ALL_VARIANTS") or x[0] in "vw"):
    f = f"{V}/{n}/M_float16.npy"
    if os.path.exists(f):
        assert [l.strip() for l in open(f"{V}/{n}/nuclei.csv")] == nuc and [l.strip() for l in open(f"{V}/{n}/spots.csv")] == spots, n
        maps[n] = np.load(f).astype(np.float32)
nh = int(hot.sum()); cent = rng.choice(len(xy), NR, replace=False); regions = []
for c in cent:
    msk = np.zeros(len(xy), bool); msk[tr.query(xy[c], k=nh)[1]] = True; regions.append((cKDTree(xy[msk]).query(xy)[0] / pitch)[sp_idx])
def rho(M, d_spot, t, f):
    ii = np.where(ct == t)[0]; v = feat[f].values[ii]; ok = np.isfinite(v); return spearmanr((M[ii] @ d_spot)[ok], v[ok])[0]
rows = []
for name, M in maps.items():
    ent = -(np.where(M > 0, M * np.log(np.where(M > 0, M, 1)), 0)).sum(1)
    for t in TYPES:
        ii = np.where(ct == t)[0]; d = M[ii] @ dhot; row = dict(variant=name, type=t, n=len(ii), eff_spots=float(np.exp(ent).mean()))
        for f in ["AP1", "neutral"]:
            v = feat[f].values[ii]; ok = np.isfinite(v); r = spearmanr(d[ok], v[ok])[0]; rv = rankdata(v[ok]); nl = np.array([np.corrcoef(rankdata(rng.permutation(d[ok])), rv)[0, 1] for _ in range(NP)])
            row[f"rho_{f}"] = r; row[f"z_shuffle_{f}"] = (r - nl.mean()) / nl.std()
        if t in ("AC-gliosis-like", "AC-progenitor-like", "Hypoxic"):
            nr = np.array([rho(M, dr, t, "AP1") for dr in regions]); row["p_random_regions_AP1"] = (1 + (nr <= row["rho_AP1"]).sum()) / (len(nr) + 1); row["region_null_sd_AP1"] = nr.std()
        rows.append(row)
res = pd.DataFrame(rows); res.to_csv(f"{OUT}/26_ap1_across_tangram_variants.csv", index=False); pd.set_option("display.width", 250)
print(res.pivot(index="variant", columns="type", values="rho_AP1")[TYPES].round(3).to_string()); print("\nneutral-motif control:"); print(res.pivot(index="variant", columns="type", values="rho_neutral")[TYPES].round(3).to_string())
print("\np (random compact regions, one-sided negative):"); print(res.pivot(index="variant", columns="type", values="p_random_regions_AP1")[TYPES[:3]].round(3).to_string()); print("\nfull table:"); print(res.round(3).to_string(index=False))
