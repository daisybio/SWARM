#!/usr/bin/env python
"""[33i: AP-1 per annotated cell type with a depth-matched background (at10_4a nuclei, no mapping)]
Why: ranking cell types by mean AP-1 chromVAR z is confounded by depth. Excitatory neurons have the most ATAC fragments (median ~42,700 vs ~9,400-26,600 in every
other type) and chromVAR deviation z-scores tend to be larger in deeper nuclei, so their high AP-1 could partly be sequencing depth.
Method = bias-matched background, the principle of ArchR's marker test (Granja et al. 2021 Nat Genet: background cells matched on TSS enrichment
and log10 nFrags), with the balance check used in matching studies (standardized mean difference < 0.1, Austin 2011 Multivariate Behav Res):
  nuclei, chromVAR, AP-1 family (33 motifs), per-motif z and relative AP-1 computed over all kept nuclei
  bias space : z-scored log10(ATAC fragments) and z-scored TSS fraction over all kept nuclei (Euclidean distance). atac_TSSEnrichment (and
               PromoterRatio, NucleosomeRatio, ReadsInPeaks) are constant 0 placeholders in this obs table,
               so the TSS covariate is the fraction of fragments in TSS regions, atac_ReadsInTSS / atac_nFrags (= atac_TSSfrac of the 32 cache)
  per type T : foreground = nuclei of T; background pool = all other kept nuclei; for every foreground nucleus the K = 10 nearest background
               nuclei (with replacement); paired difference d_i = AP1_i - mean(AP1 of its K matches)
  effect     : mean(d_i), 95% CI mean +- 1.96 sd/sqrt(n) (background nuclei can be reused, so the CI is slightly too narrow)
  caliper    : foreground nuclei whose nearest match is > 0.2 SD away are counted; the effect is also given without them
  balance    : SMD of log10 fragments and TSS fraction, foreground vs all others (before) and vs matched background (after)
  ranking    : by matched AP-1 difference, types with n >= 50 only (smaller types are reported, not ranked)
  comparison : unmatched difference (T vs all other nuclei, Welch CI)
Run: python 33i_ap1_by_celltype_depth_matched.py -> results/33i_ap1_by_celltype_depth_matched.{log,csv}, figures/axis/s13_ap1_by_celltype_depth_matched.png"""
import numpy as np, pandas as pd, anndata as ad, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
from scipy.stats import spearmanr

W = "/path/to/nextflow_work"; C = "/path/to/swarm_data/03_job_data/gbm_axis"
MAL = ["OPC-like", "OPC-NPC-like", "OPC-neuronal-like", "NPC-neuronal-like", "AC-progenitor-like", "AC-gliosis-like", "Gliosis-like", "Hypoxic", "Proliferative"]
K, CAL, NMIN = 10, 0.2, 50
a = ad.read_h5ad(f"{W}/5e/e6a82d01ca0b228c4fbc0ad058f798/at10_4a_resolved.h5ad", backed="r")
obs = a.obs[["annotation_coarse", "cell_status", "atac_nFrags", "atac_ReadsInTSS", "atac_TSSEnrichment"]].copy(); a.file.close()
obs["annotation_coarse"] = obs.annotation_coarse.astype(str); obs["cell_status"] = obs.cell_status.astype(str)
print(f"atac_TSSEnrichment distinct values: {obs.atac_TSSEnrichment.nunique()} (placeholder if 1) -> TSS covariate = atac_ReadsInTSS / atac_nFrags")
obs["tss_fraction"] = obs.atac_ReadsInTSS.astype(float) / obs.atac_nFrags.astype(float); tss_col = "tss_fraction"
if not obs.tss_fraction.std() > 0: raise SystemExit("TSS fraction has no variance")
cv = pd.read_csv(f"{W}/c0/90cad6f836de80bc757fd67b6cd63f/at10_4a_chromvar_scores.csv", index_col=0)
if cv.shape[0] == 720 and cv.shape[1] != 720: cv = cv.T                     # motifs x nuclei -> nuclei x motifs
keep = obs.index[(obs.cell_status.isin(["Malignant", "TME"])) & (obs.annotation_coarse != "Undefined")].intersection(cv.index)
cv = cv.loc[keep].astype(float); o = obs.loc[keep]
Z = (cv - cv.mean()) / cv.std()                                                # as 33g
mt = pd.read_csv(f"{C}/motif_tf.csv"); ap1 = [m for m in mt.loc[mt["AP-1"].astype(bool), "motif"] if m in Z.columns]
df = pd.DataFrame({"type": o.annotation_coarse.values, "malignant": (o.annotation_coarse.isin(MAL) & (o.cell_status == "Malignant")).values,
                   "AP1": Z[ap1].mean(1).values, "AP1_relative": (Z[ap1].mean(1) - Z.mean(1)).values,
                   "log10_frags": np.log10(o.atac_nFrags.astype(float).clip(lower=1)).values, "tss": o[tss_col].astype(float).values}, index=keep)
ok = np.isfinite(df[["AP1", "AP1_relative", "log10_frags", "tss"]].values).all(1); df = df[ok]
print(f"nuclei kept {len(keep)}, with finite AP-1, fragments and TSS {len(df)} | AP-1 motifs {len(ap1)}")
print(f"Spearman over all nuclei: AP-1 vs log10 fragments {spearmanr(df.AP1, df.log10_frags)[0]:+.2f}, AP-1 vs TSS {spearmanr(df.AP1, df.tss)[0]:+.2f}")
Bz = np.column_stack([(df.log10_frags - df.log10_frags.mean()) / df.log10_frags.std(), (df.tss - df.tss.mean()) / df.tss.std()])
smd = lambda x, y: (x.mean() - y.mean()) / np.sqrt((x.var(ddof=1) + y.var(ddof=1)) / 2)
rows, types = [], df.type.values
for t in sorted(df.type.unique()):
    fi = np.where(types == t)[0]; bi = np.where(types != t)[0]; n = len(fi)
    dist, idx = cKDTree(Bz[bi]).query(Bz[fi], k=K); mb = bi[idx]; inside = dist[:, 0] <= CAL
    r = dict(type=t, malignant=bool(df.malignant.values[fi].mean() > .5), n=n, ranked=n >= NMIN, AP1_mean_33g=df.AP1.values[fi].mean())
    for c in ["AP1", "AP1_relative"]:
        v = df[c].values; d = v[fi] - v[mb].mean(1)
        r[f"{c}_unmatched_diff"] = v[fi].mean() - v[bi].mean(); r[f"{c}_unmatched_ci"] = 1.96 * np.sqrt(v[fi].var(ddof=1) / n + v[bi].var(ddof=1) / len(bi))
        r[f"{c}_matched_diff"] = d.mean(); r[f"{c}_matched_ci"] = 1.96 * d.std(ddof=1) / np.sqrt(n)
        r[f"{c}_matched_diff_in_caliper"] = d[inside].mean() if inside.sum() >= 10 else np.nan
    r["share_beyond_caliper"] = 1 - inside.mean()
    for j, nm in enumerate(["frags", "tss"]):
        r[f"smd_{nm}_before"] = smd(Bz[fi, j], Bz[bi, j]); r[f"smd_{nm}_after"] = smd(Bz[fi, j], Bz[mb.ravel(), j])
    r["median_frags"] = 10 ** np.median(df.log10_frags.values[fi]); r["median_frags_matched_bg"] = 10 ** np.median(df.log10_frags.values[mb.ravel()])
    r["n_unique_bg"] = len(np.unique(mb))
    comp = pd.Series(types[mb.ravel()]).value_counts(normalize=True).head(3)
    r["matched_bg_top3"] = "; ".join(f"{k} {v:.0%}" for k, v in comp.items())
    rows.append(r)
res = pd.DataFrame(rows)
res["rank_33g"] = res.loc[res.ranked, "AP1_mean_33g"].rank(ascending=False); res["rank_matched"] = res.loc[res.ranked, "AP1_matched_diff"].rank(ascending=False)
res = res.sort_values(["ranked", "AP1_matched_diff"], ascending=[False, False]); res.to_csv("results/33i_ap1_by_celltype_depth_matched.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40); pd.set_option("display.max_colwidth", 60)
print(f"\nmatched AP-1 difference per type (K={K} nearest background nuclei in (log10 fragments, TSS) z-space; ranked if n >= {NMIN})")
print(res[["type", "malignant", "n", "rank_33g", "rank_matched", "AP1_mean_33g", "AP1_unmatched_diff", "AP1_matched_diff", "AP1_matched_ci", "AP1_matched_diff_in_caliper",
           "AP1_relative_matched_diff", "AP1_relative_matched_ci"]].round(3).to_string(index=False))
print("\nbalance and matching diagnostics (SMD < 0.1 = balanced)")
print(res[["type", "n", "median_frags", "median_frags_matched_bg", "smd_frags_before", "smd_frags_after", "smd_tss_before", "smd_tss_after", "share_beyond_caliper",
           "n_unique_bg", "matched_bg_top3"]].round(3).to_string(index=False))
# figure: unmatched (open grey) vs matched (filled, 95% CI) AP-1 difference per type; dark = malignant states
r2 = res[res.ranked].iloc[::-1]; ys = np.arange(len(r2))
fig, ax = plt.subplots(figsize=(8.5, 6))
ax.errorbar(r2.AP1_matched_diff, ys, xerr=r2.AP1_matched_ci, fmt="none", ecolor="#888888", lw=1, zorder=2)
ax.scatter(r2.AP1_unmatched_diff, ys, facecolors="white", edgecolors="#777777", s=42, lw=1.2, zorder=3, label="vs all other nuclei (unmatched)")
ax.scatter(r2.AP1_matched_diff, ys, c=["#1C5CAB" if m else "#9AB8DE" for m in r2.malignant], s=46, zorder=4, label="vs nuclei matched on depth and TSS fraction (95% CI)")
ax.axvline(0, color="#BBBBBB", lw=1); ax.set_yticks(ys); ax.set_yticklabels([f"{t} (n={n})" for t, n in zip(r2.type, r2.n)], fontsize=8)
ax.set_xlabel("AP-1 family accessibility, difference in mean z"); ax.legend(loc="lower right", fontsize=8, frameon=False)
ax.set_title("at10_4a nuclei: AP-1 per cell type, before and after matching on depth and TSS fraction\n(dark = malignant states; types with n >= 50)", fontsize=10)
fig.tight_layout(); fig.savefig("figures/axis/s13_ap1_by_celltype_depth_matched.png", dpi=160); print("\nfigure: figures/axis/s13_ap1_by_celltype_depth_matched.png")
