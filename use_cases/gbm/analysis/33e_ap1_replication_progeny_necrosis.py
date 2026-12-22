#!/usr/bin/env python
"""[33e: AP-1 replication with the at10_4a hotspot definition, and 'AP-1 rises toward necrosis' in every annotated section]
(1) replication with the at10_4a definition (top 10% measured PROGENy Hypoxia) in all sections. (2) test 'AP-1 rises toward necrosis' in all sections
with a histology annotation. Note: (2) was suggested by an exploratory map, so it is not independent of that look.

Per sample (at10_4a, at10_2a, at3_3c, at11_1a) and reference R:
  progeny_top10 : spots with measured PROGENy Hypoxia (MLM t, script 15) >= Q0.9 over all spots (numpy quantile, >=), as in at10_4a
  necrotic_zone : spots with overlap >= 0.5 with necrosis, perinecrotic zone or pseudopalisading cells (at11_1a has no histology)
  d_i = sum_s M_is d(s, R) (Tangram stock mapping, pitches); within each state with >= 50 nuclei (Proliferative excluded):
  rho      = Spearman(d_i, AP-1 family score) (motif_AP-1, 33 motifs, as in notebook section 9); negative = AP-1 higher nearer R
  partial  = Pearson of rank residuals on [1, rank(axis)] (axis = A_AC for AC-lineage states, A_RNA otherwise), as in section 9
  controls = rho with the neutral and promoter-GC motif families, and with relative AP-1 (motifrel_AP-1)
  null     = 300 random compact regions with |R| spots (n_R nearest spots to a random centre; centres default_rng(0) as in 32);
             p = (1 + #{rho_r <= rho_obs}) / 301, one-sided, for rho and for the partial
  primary states (the at10_4a claim): AC-progenitor-like, AC-gliosis-like, Hypoxic; the others are reported as secondary.
Also reports the overlap of the PROGENy hotspot with the HIF read-out hotspot and with the annotated zone.
Run: python 33e_ap1_replication_progeny_necrosis.py -> results/33e_ap1_replication_progeny_necrosis.{log,csv}"""
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
from scipy.spatial import cKDTree
from scipy.stats import rankdata, spearmanr

D = "/path/to/swarm_data"; C = f"{D}/03_job_data/gbm_axis"; MS = f"{D}/03_job_data/gbm_measured_scores"
W = "/path/to/nextflow_work/"
MAP = {"at10_4a": "64/e5e40b48760e496290e3c8185a32e5", "at10_2a": "17/4a6b8303c8ccffbf1475de00d3c64a",
       "at3_3c": "39/3a80572b8d665ef32421add68940ec", "at11_1a": "ca/d6583d10d6510f2cfe26c150023af0"}   # TANGRAM_MAPPING work dirs (= 32)
STATES = ["OPC-like", "OPC-NPC-like", "OPC-neuronal-like", "NPC-neuronal-like", "AC-progenitor-like", "AC-gliosis-like", "Gliosis-like", "Hypoxic"]
AC_LIN = {"AC-progenitor-like", "AC-gliosis-like", "Gliosis-like", "Hypoxic"}; PRIMARY = {"AC-progenitor-like", "AC-gliosis-like", "Hypoxic"}
NR = 300; NMIN = 50

def colrank_unit(R):   # centre columns and scale to unit norm (input already ranked / residualised)
    R = R - R.mean(0); return R / np.sqrt((R ** 2).sum(0))
def rank_cols(X): return np.apply_along_axis(rankdata, 0, X)
def resid(R, A): return R - A @ np.linalg.lstsq(A, R, rcond=None)[0]

rows, ov = [], []
for s, mpath in MAP.items():
    nuc = pd.read_parquet(f"{C}/nuclei_{s}.parquet"); spt = pd.read_parquet(f"{C}/spots_{s}.parquet")
    prog = pd.read_csv(f"{MS}/{s}/{s}_measured_pathway_activity_score_mlm.csv.gz", index_col=0)["Hypoxia"]
    assert spt.index.isin(prog.index).all(), "PROGENy table lacks spots of the cache"; h = prog.loc[spt.index].values.astype(float)
    mp = ad.read_h5ad(f"{W}{mpath}/{s}_mapping.h5ad"); X = mp.X.toarray() if sp.issparse(mp.X) else np.asarray(mp.X)
    spots = pd.Index(mp.var_names.astype(str)); assert (spots == spt.index.astype(str)).all(), "spot order differs from the mapping"
    rws = pd.Index(mp.obs_names.astype(str)).get_indexer(nuc.index.astype(str)); assert (rws >= 0).all(); Mm = X.astype(np.float32)[rws]; del mp, X
    xy = spt[["x", "y"]].values.astype(float); pitch = float(np.median(cKDTree(xy).query(xy, k=2)[0][:, 1])); tree = cKDTree(xy)
    hot_p = h >= np.quantile(h, .9); hot_h = spt.hot_hif.values.astype(bool); zone = spt.zone.values.astype(bool) if "zone" in spt and spt.zone.notna().all() else None
    o = dict(sample=s, spots=len(xy), progeny_top10=int(hot_p.sum()), hif_top10=int(hot_h.sum()), progeny_and_hif=int((hot_p & hot_h).sum()),
             jaccard_progeny_hif=(hot_p & hot_h).sum() / (hot_p | hot_h).sum())
    if zone is not None and zone.any():
        o.update(necrotic_zone=int(zone.sum()), progeny_in_zone=int((hot_p & zone).sum()), jaccard_progeny_zone=(hot_p & zone).sum() / (hot_p | zone).sum(),
                 hif_in_zone=int((hot_h & zone).sum()))
    if s == "at10_4a": o["check_vs_cached_hot_progeny"] = int((hot_p != spt.hot_progeny.values.astype(bool)).sum())
    ov.append(o)
    refs = [("progeny_top10", hot_p)] + ([("necrotic_zone", zone)] if zone is not None and zone.any() else [])
    for ref, mask in refs:
        nh = int(mask.sum()); d_all = Mm @ (cKDTree(xy[mask]).query(xy)[0] / pitch).astype(np.float32)
        cents = np.random.default_rng(0).choice(len(xy), NR, replace=False); Dn = np.zeros((len(xy), NR), np.float32)
        for k, c0 in enumerate(cents):
            m = np.zeros(len(xy), bool); m[tree.query(xy[c0], k=nh)[1]] = True; Dn[:, k] = cKDTree(xy[m]).query(xy)[0] / pitch
        Dnuc = Mm @ Dn
        for t in STATES:
            ii = np.where(nuc.state.values == t)[0]
            if len(ii) < NMIN: continue
            axis = "A_AC" if t in AC_LIN else "A_RNA"
            cols = ["motif_AP-1", "motifrel_AP-1", "motif_neutral", "motif_promoter GC (SP/KLF/NRF1/YY1)", axis]
            sub = nuc.iloc[ii][cols]; ok = np.isfinite(sub.values).all(1) & np.isfinite(d_all[ii]); n = int(ok.sum())
            ap1 = sub["motif_AP-1"].values[ok]; ax_ = sub[axis].values[ok]; d = d_all[ii][ok]; Dr = Dnuc[ii][ok]
            A = np.column_stack([np.ones(n), rankdata(ax_)])
            r_ap1 = colrank_unit(rankdata(ap1)[:, None]); rd = colrank_unit(rank_cols(Dr)); rho_null = (rd * r_ap1).sum(0)
            e_ap1 = colrank_unit(resid(rankdata(ap1)[:, None], A)); e_null = colrank_unit(resid(rank_cols(Dr), A)); par_null = (e_null * e_ap1).sum(0)
            rho = spearmanr(d, ap1)[0]; par = float((colrank_unit(resid(rankdata(d)[:, None], A)) * e_ap1).sum())
            rows.append(dict(sample=s, reference=ref, ref_spots=nh, state=t, primary=t in PRIMARY, n=n, axis=axis,
                             rho_d_AP1=rho, p_region=(1 + (rho_null <= rho).sum()) / (NR + 1), null_mean=rho_null.mean(), null_sd=rho_null.std(),
                             partial_given_axis=par, p_region_partial=(1 + (par_null <= par).sum()) / (NR + 1),
                             rho_d_AP1_relative=spearmanr(d, sub["motifrel_AP-1"].values[ok])[0],
                             rho_d_neutral=spearmanr(d, sub["motif_neutral"].values[ok])[0],
                             rho_d_promGC=spearmanr(d, sub["motif_promoter GC (SP/KLF/NRF1/YY1)"].values[ok])[0]))
    print(f"{s}: done ({', '.join(r for r, _ in refs)})", flush=True)

pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
ovd = pd.DataFrame(ov); print("\nHotspot definitions and overlaps (spots):"); print(ovd.round(2).to_string(index=False))
res = pd.DataFrame(rows); res.to_csv("results/33e_ap1_replication_progeny_necrosis.csv", index=False); ovd.to_csv("results/33e_hotspot_overlap.csv", index=False)
show = ["sample", "reference", "ref_spots", "state", "primary", "n", "rho_d_AP1", "p_region", "null_sd", "partial_given_axis", "p_region_partial", "rho_d_AP1_relative", "rho_d_neutral", "rho_d_promGC"]
for ref in ["progeny_top10", "necrotic_zone"]:
    print(f"\n=== reference: {ref} (negative rho = AP-1 higher nearer the reference; p one-sided vs 300 random regions of the same size)")
    print(res[res.reference == ref][show].round(3).to_string(index=False))
prim = res[res.primary & (res["sample"] != "at10_4a")]
print("\nReplication summary, primary states in at10_2a / at3_3c / at11_1a:")
for ref, g in prim.groupby("reference"):
    print(f"  {ref}: {len(g)} tests, negative rho in {(g.rho_d_AP1 < 0).sum()}, region p < 0.05 in {(g.p_region < 0.05).sum()} (partial: {(g.p_region_partial < 0.05).sum()})")
