#!/usr/bin/env python
"""[50b: data for the two gradient panels (h, i) of the use-case figure, at10_4a]
h  Binned profile of AP-1 against distance to the hypoxia hotspot. Same quantities as 33e: per malignant nucleus d_i = sum_s M_is d(s, R) (Tangram stock
   mapping, pitches; R = top-10% measured PROGENy Hypoxia spots), AP-1 = relative AP-1 family score (motifrel_AP-1: AP-1 minus the nucleus' mean over all
   motifs). Per state (AC-progenitor-like, AC-gliosis-like, Hypoxic; >= 50 nuclei), nuclei are cut into 6 equal-count bins of d_i (near -> far); y = mean AP-1
   per bin minus the state mean. Null band: the same profile for the 300 random compact regions of 33e (|R| nearest spots to a random centre, centres
   default_rng(0)), each with its own distance quantile bins; band = 5th-95th percentile over regions.
i  AP-1 along the injury axis within each state: nuclei cut into 5 equal-count bins of the axis (A_AC for AC-lineage states, A_RNA otherwise, as in 33e),
   y = mean relative AP-1 per bin minus the state mean; plus within-state Spearman rho(axis, AP-1).
Output: results/50b_gradient_profiles_hotspot.csv, results/50b_gradient_profiles_axis.csv, results/50b_gradient_profiles.log
Run: python 50b_gradient_profiles_primary3_20261126.py"""
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
from scipy.spatial import cKDTree
from scipy.stats import spearmanr

D = "/path/to/swarm_data"; C = f"{D}/03_job_data/gbm_axis"; MS = f"{D}/03_job_data/gbm_measured_scores"
W = "/path/to/nextflow_work/64/e5e40b48760e496290e3c8185a32e5"; s = "at10_4a"
STATES = ["OPC-like", "OPC-NPC-like", "NPC-neuronal-like", "AC-progenitor-like", "AC-gliosis-like", "Gliosis-like", "Hypoxic"]
AC_LIN = {"AC-progenitor-like", "AC-gliosis-like", "Gliosis-like", "Hypoxic"}; HOT = ["AC-progenitor-like", "AC-gliosis-like", "Hypoxic"]
NB_H, NB_A, NR, NMIN = 6, 5, 300, 50

nuc = pd.read_parquet(f"{C}/nuclei_{s}.parquet"); spt = pd.read_parquet(f"{C}/spots_{s}.parquet")
prog = pd.read_csv(f"{MS}/{s}/{s}_measured_pathway_activity_score_mlm.csv.gz", index_col=0)["Hypoxia"]; h = prog.loc[spt.index].values.astype(float); hot = h >= np.quantile(h, .9)
mp = ad.read_h5ad(f"{W}/{s}_mapping.h5ad"); X = mp.X.toarray() if sp.issparse(mp.X) else np.asarray(mp.X)
assert (pd.Index(mp.var_names.astype(str)) == spt.index.astype(str)).all(), "spot order differs"
rws = pd.Index(mp.obs_names.astype(str)).get_indexer(nuc.index.astype(str)); assert (rws >= 0).all(); Mm = X.astype(np.float32)[rws]; del mp, X
xy = spt[["x", "y"]].values.astype(float); pitch = float(np.median(cKDTree(xy).query(xy, k=2)[0][:, 1])); tree = cKDTree(xy); nh = int(hot.sum())
d_obs = Mm @ (cKDTree(xy[hot]).query(xy)[0] / pitch).astype(np.float32)
cents = np.random.default_rng(0).choice(len(xy), NR, replace=False); Dn = np.zeros((len(xy), NR), np.float32)
for k, c0 in enumerate(cents):
    m = np.zeros(len(xy), bool); m[tree.query(xy[c0], k=nh)[1]] = True; Dn[:, k] = cKDTree(xy[m]).query(xy)[0] / pitch
Dnuc = Mm @ Dn
ap = nuc["motifrel_AP-1"].values.astype(float)

def profile(values, x, nb):
    """mean of values per equal-count bin of x (ascending), minus the overall mean"""
    order = np.argsort(x, kind="stable"); bins = np.array_split(order, nb)
    return np.array([values[b].mean() for b in bins]) - values.mean()

rows = []
for t in HOT:
    ii = np.where((nuc.state.values == t) & np.isfinite(ap))[0]
    if len(ii) < NMIN: continue
    obs = profile(ap[ii], d_obs[ii], NB_H); nulls = np.array([profile(ap[ii], Dnuc[ii, k], NB_H) for k in range(NR)])
    lo, hi = np.percentile(nulls, [5, 95], axis=0); rho = spearmanr(d_obs[ii], ap[ii])[0]
    print(f"[h] {t}: n {len(ii)}, rho(d, AP-1 relative) {rho:+.3f}; profile near->far {np.round(obs, 2).tolist()}; null 5-95% first/last bin {lo[0]:+.2f}..{hi[0]:+.2f} / {lo[-1]:+.2f}..{hi[-1]:+.2f}")
    for b in range(NB_H): rows.append(dict(state=t, bin=b, n=len(ii), mean_ap1_centred=obs[b], null_lo=lo[b], null_hi=hi[b], rho=rho))
pd.DataFrame(rows).to_csv("results/50b_gradient_profiles_hotspot.csv", index=False)

rows = []
for t in STATES:
    ii = np.where((nuc.state.values == t) & np.isfinite(ap))[0]
    if len(ii) < NMIN: continue
    ax = nuc["A_AC" if t in AC_LIN else "A_RNA"].values.astype(float)[ii]; ok = np.isfinite(ax); ii, ax = ii[ok], ax[ok]
    prof = profile(ap[ii], ax, NB_A); rho = spearmanr(ax, ap[ii])[0]
    print(f"[i] {t}: n {len(ii)}, axis {'A_AC' if t in AC_LIN else 'A_RNA'}, rho(axis, AP-1 relative) {rho:+.3f}; profile low->high axis {np.round(prof, 2).tolist()}")
    for b in range(NB_A): rows.append(dict(state=t, bin=b, n=len(ii), mean_ap1_centred=prof[b], rho=rho))
pd.DataFrame(rows).to_csv("results/50b_gradient_profiles_axis.csv", index=False)
