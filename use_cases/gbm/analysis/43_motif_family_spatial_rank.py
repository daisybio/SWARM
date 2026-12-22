#!/usr/bin/env python
"""[43: which chromatin programs (motif families) are spatially structured beyond cell-type composition, and where does AP-1 rank?]
Why: the tool's ChromVar table ranks single motifs by Moran's I of the spot-level chromVAR, and raw Moran's I mostly reflects cell-type maps. Here
motif families are ranked by Moran's I after removing cell-type composition, in four Visium sections: at10_4a, at10_2a (same tumour AT10), at3_3c (AT3),
at11_1a (AT11, near-negative control: almost no injury-state malignant nuclei).
Inputs (read-only; h5ad files read with h5py)
  spot chromVAR : 04_live/data/gbm_<s>_mapped/<s>_mapped_swarm_tool.h5ad -> obsm chromvar_spot_scores (spots x 720 motifs; ids uns chromvar_motifs, TF names
                  uns chromvar_motif_tf), obsm spatial, obsm tangram_ct_pred (Tangram mapped mass per type), uns <s>_chromvar_spot_scores_moranI (the tool's
                  per-motif table, reproduction check), obsp spatial_connectivities (the tool's graph, compared with ours)
  spot cache    : 03_job_data/gbm_axis/spots_<s>.parquet (32_axis_prep.py) -> c2l_<state> abundances (the derived c2l_axis, c2l_axis_AC, c2l_malignant_frac,
                  c2l_injury_frac are not used), nUMI, tg_malignant_mass; barcodes, order and x, y checked against the h5ad
  families      : JASPAR 2024 family per motif (backend/resources/jaspar2024_core_hsapiens_annotation.tsv, column jaspar_family, exact string, so heterodimer
                  families such as 'Fos-related::Jun-related' are families of their own); our sets from 03_job_data/gbm_axis/motif_tf.csv: AP-1 (33 motifs)
                  and neutral (the 7 motifs present: CTCF, SP1, SP2, KLF4, ZBTB7A, MAZ, ELK1)
Method (pre-specified)
  1 family score : per motif z-score over the section's spots (ddof 1); family score per spot = mean z over the family's motifs. Ranking universe = JASPAR
                   families with >= 3 motifs, counted over the 720 annotated motifs (the same universe in every section). Motifs without values in a
                   section (all spots NaN: GMEB2 and ZBTB17 in at3_3c, the tool's own I is NaN for them too) are left out of that section's family means
                   and listed in the log. Extra rows, not in the universe: our AP-1 set and our neutral set; their rank = 1 + number of universe families
                   above them. JASPAR AP-1-type families reported: Fos-related, Jun-related, Fos-related::Jun-related.
  2 mass check   : Spearman of the spot chromVAR row sum (raw scores, 720 motifs) and of the spot mean |z| with tg_malignant_mass and with the total Tangram
                   mapped mass (row sum of tangram_ct_pred). Rule (fixed before running): per section, log(mass) of a mass is added to the covariates of
                   step 3 when |rho| > 0.1 for either statistic.
  3 covariates   : primary 'c2l' = shares of the 18 cell2location state abundances (abundance / spot sum over states) with the 'Undefined' share dropped
                   (shares sum to 1; with an intercept the fitted values do not depend on which state is dropped) + log(nUMI) [+ log mass per rule]
                   + intercept. Sensitivity 'tangram' = the same with Tangram type proportions (tangram_ct_pred / row sum), 'Undefined' dropped.
  4 regression   : per family OLS on the covariates (ols_resid of script 42); composition R^2 = R^2 of this model; residual = score - fitted.
  5 Moran's I    : weights and function of script 42: the 6 nearest spots (cKDTree k = 7, self dropped), equal weights 1/6 (row-standardised, directed,
                   not symmetrised); I = sum_i z_i * mean_{j in N(i)} z_j / sum_i z_i^2. Raw I (family score) and residual I (residual). Analytic z under
                   randomisation (Cliff & Ord 1981; E[I] = -1/(n-1), kurtosis from the data). The residual I also gets a 999-permutation p (spot values
                   permuted, one-sided I_perm >= I_obs, p = (1 + count) / 1000, seed 0, the same permutations for every family of a section). The
                   permutation treats residuals as exchangeable and ignores the regression fit, so p is approximate.
  6 ranking      : per section and covariate set, families ranked by residual I (and raw I); ranks of AP-1 (ours and the JASPAR AP-1-type families) and
                   neutral, the median residual I over the universe, and the top 10 families with residual I and composition R^2.
  7 stability    : Spearman of residual I over the universe families for each pair of sections; Jaccard of the top-10 sets for each pair
                   (at10_4a vs at10_2a = same tumour, the others = between tumours).
Pre-specified reading (fixed before looking): AP-1 counts as 'a lead the tool finds by itself' if its residual I is in the top 10% of families in at least
  2 of the 3 tumours with injury nuclei (at10_4a or at10_2a for AT10, at3_3c) and not driven by composition (residual I clearly above the median).
  Operationalised here before running: AP-1 = our 33-motif set with the c2l covariates; top 10% = fewer than 10% of the universe families above it;
  'clearly above the median' = residual I - median residual I > 2 SD of AP-1's own permutation null. Tumour flags AT10 (at10_4a or at10_2a), AT3
  (at3_3c) and AT11 (at11_1a) are printed separately, so the outcome can be read with AT10 + AT3 required or with any 2 of AT10 / AT3 / AT11.
Reproduction check: raw Moran's I of every single motif with these weights vs the tool's table (squidpy spatial_autocorr on obsp spatial_connectivities, a
  generic 6-NN graph, row-normalised), var_norm vs the tool's var_norm, and the number of our directed 6-NN edges missing from the tool's graph.
Run: python 43_motif_family_spatial_rank.py -> results/43_motif_family_spatial_rank.{log,csv}, figures/axis/s14_motif_family_spatial_rank.png"""
import itertools, time, numpy as np, pandas as pd, h5py, scipy.sparse as sp, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.spatial import cKDTree
from scipy.stats import spearmanr

D = "/path/to/swarm_data"; L = f"{D}/04_live/data"; C = f"{D}/03_job_data/gbm_axis"
JASPAR = "/path/to/SWARM/backend/resources/jaspar2024_core_hsapiens_annotation.tsv"
SECTIONS = {"at10_4a": "AT10", "at10_2a": "AT10", "at3_3c": "AT3", "at11_1a": "AT11"}
NPERM = 999
K, MINM, TOPN, MASS_RHO, TOPQ, GAP_SD = 6, 3, 10, 0.1, 0.10, 2.0
DERIVED = {"c2l_axis", "c2l_axis_AC", "c2l_malignant_frac", "c2l_injury_frac"}; DROP = "Undefined"
AP1_JASPAR = ["Fos-related", "Jun-related", "Fos-related::Jun-related"]; OURS = {"AP-1 (ours)": "AP-1", "neutral (ours)": "neutral"}
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40); pd.set_option("display.max_colwidth", 48)
t0 = time.time()
def dec(a): return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in a])
# ---- spatial weights, Moran's I and composition regression: script 42 (functions verbatim) ----
def moran(Y, nb):
    Z = Y - Y.mean(0); return (Z * Z[nb].mean(1)).sum(0) / (Z * Z).sum(0)
def ols_resid(Y, Cm):
    A = np.column_stack([np.ones(len(Cm)), Cm]); B = np.linalg.lstsq(A, Y, rcond=None)[0]; R = Y - A @ B
    return R, 1 - (R ** 2).sum(0) / ((Y - Y.mean(0)) ** 2).sum(0)
# ---- null moments of the same weights (row-standardised 6-NN) ----
def w_moments(nb):
    n, k = nb.shape; W = sp.csr_matrix((np.full(n * k, 1.0 / k), (np.repeat(np.arange(n), k), nb.ravel())), shape=(n, n)); T = W + W.T
    return n, W.sum(), T.multiply(T).sum() / 2, ((np.asarray(W.sum(1)).ravel() + np.asarray(W.sum(0)).ravel()) ** 2).sum()
def z_rand(I, Y, g):
    n, S0, S1, S2 = g; Z = Y - Y.mean(0); b2 = n * (Z ** 4).sum(0) / ((Z ** 2).sum(0) ** 2); EI = -1 / (n - 1)
    VI = (n * ((n * n - 3 * n + 3) * S1 - n * S2 + 3 * S0 ** 2) - b2 * ((n * n - n) * S1 - 2 * n * S2 + 6 * S0 ** 2)) / ((n - 1) * (n - 2) * (n - 3) * S0 ** 2) - EI ** 2
    return (I - EI) / np.sqrt(VI)
def var_norm(g):
    n, S0, S1, S2 = g; return (n * n * S1 - n * S2 + 3 * S0 ** 2) / ((n * n - 1) * S0 ** 2) - 1 / (n - 1) ** 2

ann = pd.read_csv(JASPAR, sep="\t").set_index("motif_id"); mt = pd.read_csv(f"{C}/motif_tf.csv").set_index("motif")
vc = ann.jaspar_family.value_counts(); UNIV = sorted(vc[vc >= MINM].index)   # universe from the annotation of the 720 motifs, identical in every section
print(f"weights: {K} nearest spots (cKDTree k={K + 1}, self dropped), equal weights 1/{K} (row-standardised, directed) = script 42 | permutations {NPERM} (seed 0)")
print(f"JASPAR families {len(vc)} over {len(ann)} motifs; ranking universe (>= {MINM} motifs): {len(UNIV)} families with {int(vc[UNIV].sum())} motifs; top 10% = fewer than "
      f"{TOPQ * len(UNIV):.1f} universe families above | JASPAR AP-1-type families: " + ", ".join(f"{a} ({int(vc.get(a, 0))} motifs, in universe {a in UNIV})" for a in AP1_JASPAR))
print("our sets (motif_tf.csv): " + "; ".join(f"{k}: {int(mt[c].astype(bool).sum())} motifs ({', '.join(mt.loc[mt[c].astype(bool), 'tf'].head(40))})" for k, c in OURS.items()))
rows = []
for s, tum in SECTIONS.items():
    print(f"\n==================== {s} ({tum}) ====================", flush=True)
    with h5py.File(f"{L}/gbm_{s}_mapped/{s}_mapped_swarm_tool.h5ad", "r") as f:
        bc = dec(f["obs"][f["obs"].attrs["_index"]][:]); xy = f["obsm/spatial"][:].astype(np.float64)
        S = f["obsm/chromvar_spot_scores"]; S = (S[:] if isinstance(S, h5py.Dataset) else np.column_stack([S[k][:] for k in dec(S.attrs["column-order"])])).astype(np.float64)
        mot = dec(f["uns/chromvar_motifs"][:]); g = f["uns/chromvar_motif_tf"]; m2t = {k: (g[k][()].decode() if isinstance(g[k][()], bytes) else str(g[k][()])) for k in g.keys()}
        t = f["obsm/tangram_ct_pred"]; tcols = list(dec(t.attrs["column-order"])); T = np.column_stack([t[c][:] for c in tcols]).astype(np.float64); tbc = dec(t[t.attrs["_index"]][:])
        m = f[f"uns/{s}_chromvar_spot_scores_moranI"]; tool = pd.DataFrame({"I_tool": m["I"][:], "var_norm_tool": m["var_norm"][:]}, index=dec(m[m.attrs["_index"]][:]))
        G = f["obsp/spatial_connectivities"]; G = sp.csr_matrix((G["data"][:], G["indices"][:], G["indptr"][:]), shape=tuple(G.attrs["shape"]))
    n = len(bc)
    spt = pd.read_parquet(f"{C}/spots_{s}.parquet"); same = spt.index.equals(pd.Index(bc)); spt = spt.reindex(bc)
    if spt.x.isna().any(): raise SystemExit(f"{s}: spot cache misses {int(spt.x.isna().sum())} spots of the h5ad")
    xy_ok = bool(np.allclose(spt[["x", "y"]].values.astype(float), xy)); t_ok = bool((tbc == bc).all())
    if not (xy_ok and t_ok): raise SystemExit(f"{s}: x/y of the spot cache or Tangram rows do not match the h5ad")
    tf_mis = int(sum(str(mt.tf.get(x, "")) != m2t.get(x, "") for x in mot))
    print(f"spots {n} | spot cache: same barcodes in the same order {same} (joined by barcode), x/y identical {xy_ok} | Tangram rows in obs order {t_ok} | "
          f"motifs {len(mot)}, TF names motif_tf.csv vs uns chromvar_motif_tf: {tf_mis} mismatches")
    # 1 per-motif z, families (motifs without values in a section, all-NaN or constant, are left out of that section's family means)
    if set(mot) != set(ann.index): raise SystemExit(f"{s}: motif set differs from the JASPAR annotation")
    sd = S.std(0, ddof=1); ok = np.isfinite(S).all(0) & (sd > 0); Z = (S - S.mean(0)) / np.where(ok, sd, 1.0)
    for j in np.where(~ok)[0]: print(f"motif left out in {s}: {mot[j]} {m2t.get(mot[j], '')} ({ann.jaspar_family[mot[j]]}): NaN spots {int(np.isnan(S[:, j]).sum())} of {n}, tool I {tool.I_tool.get(mot[j])}")
    cid = np.asarray(np.unique(S.T, axis=0, return_inverse=True)[1]).ravel()
    print(f"motifs with values {int(ok.sum())} of {len(mot)} | distinct spot chromVAR columns among them {len(np.unique(cid[ok]))} "
          f"(motifs with byte-identical columns each count once in a family mean, as specified; see n_distinct_motif_columns)")
    fam = ann.jaspar_family.reindex(mot).values
    gall = {a: np.where(fam == a)[0] for a in UNIV}
    for nm, col in OURS.items(): gall[nm] = np.where(mt[col].reindex(mot).fillna(False).astype(bool).values)[0]
    grp = {k: v[ok[v]] for k, v in gall.items()}
    if min(len(v) for v in grp.values()) == 0: raise SystemExit(f"{s}: a family has no motif with values")
    names = list(grp); F = np.column_stack([Z[:, grp[k]].mean(1) for k in names])
    print("our sets: " + "; ".join(f"{k}: {len(grp[k])} motifs, {len(np.unique(cid[grp[k]]))} distinct columns" for k in OURS))
    # 5 weights (script 42) and reproduction of the tool's per-motif Moran table
    nb = cKDTree(xy).query(xy, k=K + 1)[1][:, 1:]
    if (nb == np.arange(n)[:, None]).any(): raise SystemExit(f"{s}: a spot is its own neighbour (duplicate coordinates)")
    gm = w_moments(nb); A = sp.csr_matrix((np.ones(n * K), (np.repeat(np.arange(n), K), nb.ravel())), shape=(n, n))
    miss = int(A.nnz - A.multiply((G > 0).astype(np.float64)).sum())
    Zk = Z[:, ok]; cmp = pd.DataFrame({"tf": [m2t.get(x, "") for x in mot[ok]], "I_ours": moran(Zk, nb)}, index=mot[ok]).join(tool)
    Gn = sp.diags(1 / np.maximum(np.asarray(G.sum(1)).ravel(), 1e-12)) @ G; Zc = Zk - Zk.mean(0); cmp["I_tool_graph"] = (Zc * (Gn @ Zc)).sum(0) / (Zc * Zc).sum(0)
    dI = (cmp.I_ours - cmp.I_tool).abs(); dG = (cmp.I_tool_graph - cmp.I_tool).abs()
    print(f"reproduction of the tool's Moran table ({len(cmp)} motifs with values): our weights: max |I_ours - I_tool| {dI.max():.2e}, median {dI.median():.2e}, "
          f"Pearson r {cmp.I_ours.corr(cmp.I_tool):.6f} | diagnostic, same formula on the tool's own graph (obsp spatial_connectivities, row-normalised): "
          f"max |diff| {dG.max():.2e} | var_norm ours {var_norm(gm):.6e}, tool {cmp.var_norm_tool.median():.6e} | our directed 6-NN edges missing from the tool's graph: {miss} of {A.nnz}")
    pick = list(tool.sort_values("I_tool", ascending=False).index[:3]) + [next((x for x in mot if m2t.get(x, "") == w), None) for w in ["FOS::JUN", "JUNB", "CTCF"]]
    print(cmp.reindex([x for x in pick if x is not None])[["tf", "I_tool", "I_ours", "I_tool_graph"]].round(6).to_string())
    # 2 mass check (row sum over the motifs with values)
    tot = T.sum(1); mal = spt.tg_malignant_mass.values.astype(np.float64); rs = S[:, ok].sum(1); maz = np.abs(Zk).mean(1); masses = {"total_mapped_mass": tot, "tg_malignant_mass": mal}; add = []
    for mn, mv in masses.items():
        r1, r2_ = spearmanr(rs, mv)[0], spearmanr(maz, mv)[0]; hit = max(abs(r1), abs(r2_)) > MASS_RHO
        if hit: add.append(mn)
        print(f"mass check {mn} (median {np.median(mv):.3g}): Spearman with chromVAR row sum {r1:+.3f}, with mean |z| {r2_:+.3f} -> "
              f"{'log(' + mn + ') added' if hit else 'not added'} (rule |rho| > {MASS_RHO})")
    # 3 covariates
    cc = [c for c in spt.columns if c.startswith("c2l_") and c not in DERIVED]
    if f"c2l_{DROP}" not in cc or DROP not in tcols: raise SystemExit(f"{s}: reference state {DROP} missing")
    if (spt.nUMI.values <= 0).any() or (tot <= 0).any() or (mal <= 0).any(): raise SystemExit(f"{s}: non-positive nUMI or mass")
    Ab = spt[cc].values.astype(np.float64); sh = Ab / np.maximum(Ab.sum(1, keepdims=True), 1e-12); Tp = T / T.sum(1, keepdims=True)
    extra = [np.log(spt.nUMI.values.astype(np.float64))] + [np.log(masses[x]) for x in add]
    COV = {"c2l": np.column_stack([sh[:, [j for j, c in enumerate(cc) if c != f"c2l_{DROP}"]]] + extra),
           "tangram": np.column_stack([Tp[:, [j for j, c in enumerate(tcols) if c != DROP]]] + extra)}
    print(f"covariates: c2l = {len(cc)} state shares ({DROP} dropped) + log nUMI{''.join(' + log ' + x for x in add)} + intercept ({COV['c2l'].shape[1] + 1} columns) | "
          f"tangram = {len(tcols)} type proportions ({DROP} dropped) + the same ({COV['tangram'].shape[1] + 1} columns) | min c2l spot sum {Ab.sum(1).min():.3g}")
    # 4-6 regression, Moran before / after, permutations, ranks
    Iraw = moran(F, nb); zraw = z_rand(Iraw, F, gm); P = np.argsort(np.random.default_rng(0).random((n, NPERM)), axis=0)
    for cs, X in COV.items():
        R, r2 = ols_resid(F, X); Ires = moran(R, nb); zres = z_rand(Ires, R, gm); null = np.array([moran(R[:, j][P], nb) for j in range(R.shape[1])])
        d = pd.DataFrame({"section": s, "tumour": tum, "covariates": cs, "mass_covariates": ";".join(add) or "none", "family": names,
                          "source": ["ours (motif_tf.csv)" if k in OURS else "JASPAR family" for k in names], "in_universe": [k not in OURS for k in names],
                          "ap1_type": [k == "AP-1 (ours)" or k in AP1_JASPAR for k in names], "n_motifs_annotation": [len(gall[k]) for k in names], "n_motifs": [len(grp[k]) for k in names],
                          "n_distinct_motif_columns": [len(np.unique(cid[grp[k]])) for k in names], "n_spots": n, "raw_I": Iraw, "raw_z_rand": zraw,
                          "comp_r2": r2, "resid_I": Ires, "resid_z_rand": zres, "resid_perm_p": (1 + (null >= Ires[:, None]).sum(1)) / (NPERM + 1),
                          "perm_null_mean": null.mean(1), "perm_null_sd": null.std(1, ddof=1)})
        U = d[d.in_universe]; d["n_universe"] = len(U)
        d["rank_raw"] = [1 + int((U.raw_I > v).sum()) for v in d.raw_I]; d["rank_resid"] = [1 + int((U.resid_I > v).sum()) for v in d.resid_I]
        d["median_resid_I_universe"] = U.resid_I.median(); d["share_universe_above_resid"] = (d.rank_resid - 1) / len(U); d["top10pct_resid"] = d.share_universe_above_resid < TOPQ
        d["gap_to_median_in_null_sd"] = (d.resid_I - d.median_resid_I_universe) / d.perm_null_sd; d["clearly_above_median"] = d.gap_to_median_in_null_sd > GAP_SD
        d["motifs"] = [";".join(mot[grp[k]]) for k in names]; rows.append(d); U = d[d.in_universe]
        print(f"\n-- {s} | covariates {cs}: {len(U)} universe families | median raw I {U.raw_I.median():.3f}, median residual I {U.resid_I.median():.3f}, "
              f"median composition R^2 {U.comp_r2.median():.3f} | permutation null SD (median over families) {U.perm_null_sd.median():.4f}")
        print(d[d.ap1_type | (d.family == "neutral (ours)")][["family", "n_motifs", "n_distinct_motif_columns", "raw_I", "rank_raw", "comp_r2", "resid_I", "rank_resid",
              "resid_z_rand", "resid_perm_p", "gap_to_median_in_null_sd", "top10pct_resid"]].round(3).to_string(index=False))
        print(f"top {TOPN} families by residual I:")
        print(U.sort_values("resid_I", ascending=False).head(TOPN)[["family", "n_motifs", "raw_I", "rank_raw", "comp_r2", "resid_I", "resid_z_rand", "resid_perm_p"]].round(3).to_string(index=False))
    print(f"[{time.time() - t0:.0f}s] {s} done", flush=True)

res = pd.concat(rows, ignore_index=True); res.to_csv("results/43_motif_family_spatial_rank.csv", index=False)
secs = [s for s in SECTIONS if s in set(res.section)]
for cs in ["c2l", "tangram"]:
    print(f"\n==================== stability across sections, covariates {cs} (universe families) ====================")
    u = res[res.in_universe & (res.covariates == cs)]; pv = u.pivot(index="family", columns="section", values="resid_I")[secs]; pr = u.pivot(index="family", columns="section", values="raw_I")[secs]
    top = {s: set(pv[s].sort_values(ascending=False).index[:TOPN]) for s in secs}
    for a, b in itertools.combinations(secs, 2):
        print(f"{a} vs {b} ({'same tumour' if SECTIONS[a] == SECTIONS[b] else 'between tumours'}): Spearman residual I {spearmanr(pv[a], pv[b])[0]:+.2f} "
              f"(raw I {spearmanr(pr[a], pr[b])[0]:+.2f}) | top-{TOPN} Jaccard {len(top[a] & top[b]) / len(top[a] | top[b]):.2f}, shared: {', '.join(sorted(top[a] & top[b])) or 'none'}")
print("\n==================== sensitivity: c2l vs Tangram covariates ====================")
for s in secs:
    a = res[(res.section == s) & (res.covariates == "c2l")].set_index("family"); b = res[(res.section == s) & (res.covariates == "tangram")].set_index("family"); u = a.index[a.in_universe]
    ta, tb = set(a.loc[u, "resid_I"].sort_values(ascending=False).index[:TOPN]), set(b.loc[u, "resid_I"].sort_values(ascending=False).index[:TOPN])
    print(f"{s}: Spearman residual I (c2l vs tangram) {spearmanr(a.loc[u, 'resid_I'], b.loc[u, 'resid_I'])[0]:+.2f} | top-{TOPN} Jaccard {len(ta & tb) / len(ta | tb):.2f} | "
          f"median composition R^2 c2l {a.loc[u, 'comp_r2'].median():.2f}, tangram {b.loc[u, 'comp_r2'].median():.2f} | residual rank c2l / tangram: "
          + ", ".join(f"{k} {a.loc[k, 'rank_resid']} / {b.loc[k, 'rank_resid']}" for k in ["AP-1 (ours)"] + AP1_JASPAR + ["neutral (ours)"]))
print("\n==================== pre-specified reading (c2l covariates; AP-1 = our 33-motif set; JASPAR AP-1-type families for information) ====================")
for fam_ in ["AP-1 (ours)"] + AP1_JASPAR:
    pr = res[(res.covariates == "c2l") & (res.family == fam_)].set_index("section"); lead = (pr.top10pct_resid & pr.clearly_above_median).to_dict()
    for s in secs:
        print(f"  {fam_:26s} {s}: residual rank {pr.loc[s, 'rank_resid']}/{pr.loc[s, 'n_universe']} (share of universe above {pr.loc[s, 'share_universe_above_resid']:.2f}, "
              f"top 10% {pr.loc[s, 'top10pct_resid']}), residual I {pr.loc[s, 'resid_I']:.3f} vs median {pr.loc[s, 'median_resid_I_universe']:.3f} = "
              f"{pr.loc[s, 'gap_to_median_in_null_sd']:.1f} null SD above -> {'meets' if lead[s] else 'does not meet'} the per-section criterion")
    tf_ = {"AT10": bool(lead.get("at10_4a", False) or lead.get("at10_2a", False)), "AT3": bool(lead.get("at3_3c", False)), "AT11": bool(lead.get("at11_1a", False))}
    print(f"  {fam_:26s} tumour flags {tf_} -> AT10 and AT3 (the tumours with injury nuclei named in the plan): {'MET' if tf_['AT10'] and tf_['AT3'] else 'NOT MET'}; "
          f">= 2 of AT10 / AT3 / AT11: {'MET' if sum(tf_.values()) >= 2 else 'NOT MET'}")

# figure: raw vs residual Moran's I per family (c2l covariates), one panel per section
COL = dict(other="#b4b2aa", ap1="#2a78d6", jas="#eb6834", neu="#1baf7a", ink="#3b3a37", ref="#8a8984", grid="#e6e5e0")
SHORT = {"Fos-related": "Fos-rel.", "Jun-related": "Jun-rel.", "Fos-related::Jun-related": "Fos::Jun-rel.", "AP-1 (ours)": "AP-1 ours", "neutral (ours)": "neutral"}
MASSNAME = {"total_mapped_mass": "total", "tg_malignant_mass": "malignant"}
def short(x, k=32): return x if len(x) <= k else x[: k - 1] + "\u2026"
def stack(L_, gap):   # label heights: top-down at least `gap` apart, then shifted back so the group keeps its mean height
    L_ = sorted(L_, key=lambda l: -l[1]); ty, prev = [], np.inf
    for l in L_: prev = min(l[1], prev - gap); ty.append(prev)
    sh = np.mean([l[1] for l in L_]) - np.mean(ty) if L_ else 0.0; return [(l, t + sh) for l, t in zip(L_, ty)]
FW, FH = 12, 10.5
fig, axs = plt.subplots(2, 2, figsize=(FW, FH)); fig.subplots_adjust(left=0.065, right=0.985, top=0.885, bottom=0.15, hspace=0.36, wspace=0.16)
for ax in axs.ravel()[len(secs):]: ax.axis("off")
for ax, s in zip(axs.ravel(), secs):
    d = res[(res.section == s) & (res.covariates == "c2l")]; U = d[d.in_universe]; oth = U[~U.family.isin(AP1_JASPAR)]
    bb = ax.get_position(); Wpt, Hpt = bb.width * FW * 72, bb.height * FH * 72
    x0 = min(0.0, d.raw_I.min()) - 0.02; x1 = x0 + (d.raw_I.max() - x0) / (1 - 95 / Wpt); y0, y1 = min(0.0, d.resid_I.min()) - 0.012, d.resid_I.max() + 0.03
    ppx, ppy = (x1 - x0) / Wpt, (y1 - y0) / Hpt
    ax.set_xlim(x0, x1); ax.set_ylim(y0, y1); ax.grid(color=COL["grid"], lw=0.6); ax.set_axisbelow(True)
    for sp_ in ["top", "right"]: ax.spines[sp_].set_visible(False)
    ax.plot([min(x0, y0), max(x1, y1)], [min(x0, y0), max(x1, y1)], ls=":", c=COL["ref"], lw=1, zorder=1)
    ax.axhline(U.resid_I.median(), ls="--", c=COL["ref"], lw=1, zorder=1); ax.axhline(np.sort(U.resid_I.values)[::-1][int(np.ceil(TOPQ * len(U))) - 1], ls="-.", c=COL["ref"], lw=1, zorder=1)
    ax.scatter(oth.raw_I, oth.resid_I, s=26, c=COL["other"], edgecolors="white", linewidths=0.6, zorder=2)
    colA, colB = [], [(r.raw_I, r.resid_I, f"{short(r.family)} #{r.rank_resid}") for r in oth.sort_values("resid_I", ascending=False).head(3).itertuples()]
    for k, mk, col, sz, zo in [("jas", "D", COL["jas"], 62, 4), ("ap1", "o", COL["ap1"], 95, 5), ("neu", "s", COL["neu"], 72, 5)]:
        q = d[d.family.isin(AP1_JASPAR)] if k == "jas" else d[d.family == ("AP-1 (ours)" if k == "ap1" else "neutral (ours)")]
        ax.scatter(q.raw_I, q.resid_I, s=sz, marker=mk, c=col, edgecolors="white", linewidths=1.1, zorder=zo)
        (colB if k == "neu" else colA).extend((r.raw_I, r.resid_I, f"{SHORT[r.family]} #{r.rank_resid}") for r in q.itertuples())
    # direct labels: AP-1-type rows in a column right of the data; the top 3 other families and neutral next to their point (left of it in the right half)
    kw = dict(textcoords="data", fontsize=7.5, va="center", color=COL["ink"], zorder=6, arrowprops=dict(arrowstyle="-", color=COL["ref"], lw=0.6, shrinkA=1, shrinkB=4),
              bbox=dict(boxstyle="square,pad=0.08", fc="white", ec="none", alpha=0.75))
    for (lx, ly, txt), ty in stack(colA, 11 * ppy): ax.annotate(txt, (lx, ly), xytext=(d.raw_I.max() + 12 * ppx, ty), ha="left", **kw)
    for side in (1, -1):
        for (lx, ly, txt), ty in stack([l for l in colB if (1 if l[0] < x0 + 0.5 * (x1 - x0) else -1) == side], 11 * ppy):
            ax.annotate(txt, (lx, ly), xytext=(lx + side * 10 * ppx, ty), ha="left" if side == 1 else "right", **kw)
    mc = d.mass_covariates.iloc[0]; mtxt = "" if mc == "none" else ", log mapped mass (" + " and ".join(MASSNAME[x] for x in mc.split(";")) + ")"
    ax.set_title(f"{s} ({SECTIONS[s]}), {d.n_spots.iloc[0]} spots\ncovariates: c2l shares, log nUMI{mtxt}", fontsize=9)
    ax.set_xlabel("raw Moran's I of the family score", fontsize=9); ax.set_ylabel("residual Moran's I (composition removed)", fontsize=9); ax.tick_params(labelsize=8)
H = [Line2D([], [], ls="", marker="o", ms=6, mfc=COL["other"], mec="white", label=f"JASPAR family (>= {MINM} motifs, n = {len(UNIV)})"),
     Line2D([], [], ls="", marker="o", ms=9, mfc=COL["ap1"], mec="white", label="AP-1, our set (33 motifs)"),
     Line2D([], [], ls="", marker="D", ms=7, mfc=COL["jas"], mec="white", label="JASPAR AP-1-type families (Fos-, Jun-, Fos::Jun-related)"),
     Line2D([], [], ls="", marker="s", ms=8, mfc=COL["neu"], mec="white", label="neutral control (7 motifs: CTCF, SP1, SP2, KLF4, ZBTB7A, MAZ, ELK1)"),
     Line2D([], [], ls=":", c=COL["ref"], label="y = x (composition explains nothing)"), Line2D([], [], ls="--", c=COL["ref"], label="median family, residual I"),
     Line2D([], [], ls="-.", c=COL["ref"], label=f"top-10% cut-off, residual I (rank {int(np.ceil(TOPQ * len(UNIV)))} of {len(UNIV)})")]
fig.legend(handles=H, loc="lower center", ncol=3, fontsize=8, frameon=False, bbox_to_anchor=(0.5, 0.01))
fig.suptitle("Motif families: Moran's I of the spot family score before (x) and after (y) removing cell-type composition\n"
             f"# = rank by residual I among the {len(UNIV)} JASPAR families with >= {MINM} motifs (6-nearest-spot weights; Tangram covariates in the CSV)", fontsize=10.5)
fig.savefig("figures/axis/s14_motif_family_spatial_rank.png", dpi=160)
print(f"\n[{time.time() - t0:.0f}s] outputs: results/43_motif_family_spatial_rank.csv ({len(res)} rows), figures/axis/s14_motif_family_spatial_rank.png")
