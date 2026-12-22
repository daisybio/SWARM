#!/usr/bin/env python
"""[102: nucleus-level table for the plot 'AP-1 score vs expected distance to the hypoxia hotspot', all four GBM slides]
Same quantities as 33e (cached nuclei tables of 32_axis_prep.py): per slide s in {at10_4a, at10_2a, at3_3c, at11_1a}
  hotspot R = spots with measured PROGENy Hypoxia (MLM, script 15) >= quantile 0.9 over all spots;
  d_i = sum_s M_is d(s, R) in spot pitches (Tangram stock mapping of the pipeline run, nuclei x spots);
  AP-1 = cached 'motif_AP-1' of nuclei_<s>.parquet (family of 33 motifs by name regex FOS(.\\d)?, FOSB.*, FOSL[12].*, FOS::JUN.*, JUN.*, ATF3, BATF.*; mean z over the family, as in 32/33/33e), 'motifrel_AP-1' (AP-1 minus the nucleus' mean over all motifs), 'motif_neutral';
  state = coarse cell state of the reference nucleus (cached 'state').
Output: results/102_ap1_vs_distance_nuclei.csv.gz (slide, nucleus, state, d_i, ap1, ap1_rel, neutral, n_hot_spots, pitch_units)
Run: python 102_export_ap1_vs_distance.py"""
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
from scipy.spatial import cKDTree
D = "/path/to/swarm_data"; C = f"{D}/03_job_data/gbm_axis"; MS = f"{D}/03_job_data/gbm_measured_scores"; W = "/path/to/nextflow_work/"
MAP = {"at10_4a": "64/e5e40b48760e496290e3c8185a32e5", "at10_2a": "17/4a6b8303c8ccffbf1475de00d3c64a", "at3_3c": "39/3a80572b8d665ef32421add68940ec", "at11_1a": "ca/d6583d10d6510f2cfe26c150023af0"}
out = []
for s, mpath in MAP.items():
    nuc = pd.read_parquet(f"{C}/nuclei_{s}.parquet"); spt = pd.read_parquet(f"{C}/spots_{s}.parquet")
    prog = pd.read_csv(f"{MS}/{s}/{s}_measured_pathway_activity_score_mlm.csv.gz", index_col=0)["Hypoxia"]; assert spt.index.isin(prog.index).all(); h = prog.loc[spt.index].values.astype(float)
    mp = ad.read_h5ad(f"{W}{mpath}/{s}_mapping.h5ad"); X = mp.X.toarray() if sp.issparse(mp.X) else np.asarray(mp.X); spots = pd.Index(mp.var_names.astype(str)); assert (spots == spt.index.astype(str)).all()
    rws = pd.Index(mp.obs_names.astype(str)).get_indexer(nuc.index.astype(str)); assert (rws >= 0).all(); Mm = X.astype(np.float32)[rws]; del mp, X
    xy = spt[["x", "y"]].values.astype(float); pitch = float(np.median(cKDTree(xy).query(xy, k=2)[0][:, 1])); hot = h >= np.quantile(h, .9)
    d_i = Mm @ (cKDTree(xy[hot]).query(xy)[0] / pitch).astype(np.float32)
    out.append(pd.DataFrame({"slide": s, "nucleus": nuc.index.astype(str), "state": nuc["state"].astype(str).values, "d_i": d_i, "ap1": nuc["motif_AP-1"].values, "ap1_rel": nuc["motifrel_AP-1"].values, "neutral": nuc["motif_neutral"].values, "n_hot_spots": int(hot.sum()), "pitch_units": pitch}))
    print(s, "nuclei", len(nuc), "hot spots", int(hot.sum()), "pitch", round(pitch, 1), "d_i range", round(float(d_i.min()), 2), round(float(d_i.max()), 2), flush=True)
pd.concat(out).to_csv("results/102_ap1_vs_distance_nuclei.csv.gz", index=False, float_format="%.5g"); print("done")
