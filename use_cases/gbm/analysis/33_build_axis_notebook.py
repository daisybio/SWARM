#!/usr/bin/env python
"""Builds 33_dev_injury_axis.ipynb (run: python 33_build_axis_notebook.py; execute: python 33_build_axis_notebook.py).
Inputs are the caches of 32_axis_prep.py in /path/to/swarm_data/03_job_data/gbm_axis/."""
import nbformat as nbf, os
HERE = os.path.dirname(os.path.abspath(__file__)); cells = []
md = lambda s: cells.append(nbf.v4.new_markdown_cell(s.strip("\n")))
code = lambda s: cells.append(nbf.v4.new_code_cell(s.strip("\n")))

md(r'''
# GBM: the dev-like ↔ injury-response axis in nuclei, chromatin and space (all samples)

**Question.** de Jong et al. (Nature 2026) state that malignant GB cells "can be mapped onto an axis between developmental-like (dev-like) and injury
response-associated gene expression programs" and that dev-like cells transition via AC-progenitor-like → AC-gliosis-like → gliosis-like → hypoxic
states, which are zonated around necrosis. The companion scDORI paper (Saraswat et al., Nature 2026) uses the same multiome atlas to infer
enhancer-driven GRNs (AP-1/FOSL1/JUN/JUND, NFKB1, CEBPD, EPAS1/HIF1A for gliosis-hypoxia; ASCL1/SOX/OLIG/TCF7L2 for dev-like), reports
*epigenetic priming* (68% of regulators accessible but silent in alternative states) and continuous (Topic) identities. scDORI does **not** use
chromVAR, has no explicit dev → gliosis-hypoxia ordering and no single-tumour / spatial chromatin analysis.

**What this notebook does (4 samples: at10_4a, at10_2a = AT10 sites; at3_3c = AT3; at11_1a = AT11; plus AT10 Xenium FO-1/FO-2).**
1. Finds the axis per nucleus from RNA (gene sets learned leave-one-sample-out on G1 nuclei; TF, immediate-early, HIF-target and cell-cycle genes
   excluded so they stay read-outs) and checks it label-free (PCA, diffusion pseudotime). Two axes: **A_RNA** = global dev-like (OPC/NPC) ↔ injury
   (AC-progenitor-like not used for training: its position is a test) and **A_AC** = AC-progenitor-like ↔ injury (the paper's Fig. 3a transition).
2. Orders the states along it and reproduces the paper's marker gradient.
3. Reads chromatin (per-nucleus chromVAR, 720 JASPAR motifs) along the axis: which motif families gain/lose accessibility, consistently across tumours.
4. Tests continuity: does accessibility change with the axis *within* each state (beyond the state label)?
5. Compares chromatin with RNA: scDORI-style priming at state level and the axis position at which motif accessibility vs TF RNA change (t50).
6. Cross-checks with GRNBoost2 regulon activity (ULM).
7. Space: the axis in measured Visium spots, cell2location composition and the Tangram mapping vs IvyGAP anatomy and distance to necrosis; Xenium single cells.
8. Revisits the AP-1 ↔ hypoxia-hotspot association: is it explained by the axis position of the nuclei?

Inputs: `32_axis_prep.py` (caches in `03_job_data/gbm_axis/`). Figures: `figures/axis/`. Tables: `results/33_*.csv`.
''')
code(r'''
import os, re, json, warnings
import numpy as np, pandas as pd, matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from scipy.stats import spearmanr, rankdata, kendalltau, mannwhitneyu
from scipy.spatial import cKDTree
from scipy import ndimage
from IPython.display import display
warnings.filterwarnings("ignore")
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 60); pd.set_option("display.precision", 3)
OUT = "/path/to/swarm_data/03_job_data/gbm_axis"; FIG = "figures/axis"; os.makedirs(FIG, exist_ok=True); os.makedirs("results", exist_ok=True)
S = ["at10_4a", "at10_2a", "at3_3c", "at11_1a"]
DEV = ["OPC-like", "OPC-NPC-like", "OPC-neuronal-like", "NPC-neuronal-like", "AC-progenitor-like"]; INJ = ["AC-gliosis-like", "Gliosis-like", "Hypoxic"]
STATES = DEV + INJ + ["Proliferative"]; AC_LIN = ["AC-progenitor-like", "AC-gliosis-like", "Gliosis-like", "Hypoxic"]
ORD = {"OPC-like": 0, "OPC-NPC-like": 0, "OPC-neuronal-like": 0, "NPC-neuronal-like": 0, "AC-progenitor-like": 1, "AC-gliosis-like": 2, "Gliosis-like": 3, "Hypoxic": 4}
AXES = {"global": ("A_RNA", list(ORD)), "AC lineage": ("A_AC", AC_LIN)}   # axis column, nuclei it is evaluated on
# colours (dataviz reference palette, validated): samples = categorical slots 1-4 (adjacent pairs pass; legends/direct labels for relief);
# states = ordinal one-hue ramp along the axis (light = dev-like, dark = hypoxic; validated --ordinal); signed values = diverging blue-grey-red
SCOL = {"at10_4a": "#2a78d6", "at10_2a": "#eb6834", "at3_3c": "#1baf7a", "at11_1a": "#eda100"}
RAMP = ["#86b6ef", "#5598e7", "#2a78d6", "#1c5cab", "#0d366b"]; STCOL = {t: RAMP[ORD[t]] for t in ORD}; STCOL["Proliferative"] = "#c3c2b7"
SEQ = LinearSegmentedColormap.from_list("seq", ["#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"])
DIV = LinearSegmentedColormap.from_list("div", ["#104281", "#3987e5", "#f0efec", "#e66767", "#a3221f"])
INK, INK2, MUTED, GRID = "#0b0b0b", "#52514e", "#898781", "#e1e0d9"; HL = {"AP-1": "#eb6834", "SOX": "#2a78d6", "NFI": "#1baf7a"}
mpl.rcParams.update({"figure.dpi": 100, "savefig.dpi": 200, "savefig.bbox": "tight", "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8,
                     "axes.edgecolor": "#c3c2b7", "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False,
                     "axes.spines.right": False, "legend.frameon": False, "figure.facecolor": "#fcfcfb", "axes.facecolor": "#fcfcfb", "lines.linewidth": 2})
nuc = {s: pd.read_parquet(f"{OUT}/nuclei_{s}.parquet") for s in S}; spt = {s: pd.read_parquet(f"{OUT}/spots_{s}.parquet") for s in S}
cv = {s: pd.read_parquet(f"{OUT}/chromvar_{s}.parquet") for s in S}; reg = {s: pd.read_parquet(f"{OUT}/regulon_{s}.parquet") for s in S}
xen = {k: pd.read_parquet(f"{OUT}/xenium_{k}.parquet") for k in ["FO-1", "FO-2"]}
for t_ in xen.values(): t_["predicted_cell_type"] = t_["predicted_cell_type"].astype(str)
SETS = json.load(open(f"{OUT}/gene_sets.json")); mt = pd.read_csv(f"{OUT}/motif_tf.csv")
FAMS = [c[6:] for c in nuc[S[0]].columns if c.startswith("motif_") and c != "motif_all_mean"]; TFN = mt.set_index("motif").tf
def mal(s, prolif=False, states=None):
    d = nuc[s]; d = d if prolif else d[d.state != "Proliferative"]; return d if states is None else d[d.state.isin(states)]
def pct(v): v = np.asarray(v, float); return (rankdata(v) - 0.5) / len(v)
def spear(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float); ok = np.isfinite(a) & np.isfinite(b); return spearmanr(a[ok], b[ok])[0] if ok.sum() > 10 else np.nan
def resid_rank(v, covs):
    A = np.column_stack([np.ones(len(v))] + [rankdata(c) for c in covs]); r = rankdata(v); return r - A @ np.linalg.lstsq(A, r, rcond=None)[0]
def pspear(a, b, covs):
    a, b = np.asarray(a, float), np.asarray(b, float); ok = np.isfinite(a) & np.isfinite(b)
    for c in covs: ok &= np.isfinite(np.asarray(c, float))
    if ok.sum() < 20: return np.nan
    cc = [np.asarray(c, float)[ok] for c in covs]; return np.corrcoef(resid_rank(a[ok], cc), resid_rank(b[ok], cc))[0, 1]
def qc(d):
    out = []
    for c, lg in [("atac_nFrags", True), ("nCount_RNA", True), ("atac_FRiP", False), ("atac_PromoterRatio", False), ("atac_NucleosomeRatio", False), ("atac_TSSfrac", False), ("atac_TSSEnrichment", False)]:
        if c in d:
            v = d[c].astype(float); v = v.fillna(v.median()).values; v = np.log1p(v) if lg else v
            if np.nanstd(v) > 0: out.append(v)   # atac_TSSEnrichment is constant (0) in these objects -> dropped
    return out
def fisher_ci(r, n):
    z, se = np.arctanh(np.clip(r, -.999, .999)), 1 / np.sqrt(max(n - 3, 1)); return np.tanh(z - 1.96 * se), np.tanh(z + 1.96 * se)
def binmeans(x, y, nb=20):
    b = np.minimum((np.asarray(x) * nb).astype(int), nb - 1); g = pd.DataFrame({"b": b, "y": np.asarray(y, float)}).groupby("b").y
    return g.mean().reindex(range(nb)), g.sem().reindex(range(nb))
XB = (np.arange(20) + .5) / 20
def own_motifs(g): return [m for m, t in zip(mt.motif, mt.TF_UP) if re.fullmatch(rf"{g}(\.\d+)?", str(t))]
def zc(s, d): X = cv[s].loc[d.index]; return (X - X.mean()) / X.std()
def savefig(fig, name): fig.savefig(f"{FIG}/{name}.png"); plt.show()
print({s: nuc[s].shape for s in S}, {k: xen[k].shape for k in xen}); print("motif families:", FAMS)
''')
code(r'''
cnt = pd.DataFrame({s: nuc[s].state.value_counts() for s in S}).reindex(STATES).fillna(0).astype(int); cnt.loc["total malignant"] = cnt.sum(); display(cnt)
for k in ["glob", "ac"]:
    print(f"\n{k}: gene sets learned on all sources (first 20): injury-up {SETS[f'ALL_{k}']['up'][:20]}\n      dev-up {SETS[f'ALL_{k}']['dn'][:20]}")
    for s in S: print(f"  LOSO {s}: {len(SETS[f'LOSO_{k}'][s]['up'])} up / {len(SETS[f'LOSO_{k}'][s]['dn'])} down genes")
    print(f"  Xenium panel sets: up {SETS[f'PANEL_{k}']['up']} | down {SETS[f'PANEL_{k}']['dn']}")
''')

md(r'''
## 1. Is there a dev-like ↔ injury axis? (label-free check)
PCA on 2000 variable genes of all malignant nuclei (TF, immediate-early, cycle, mito/ribo genes removed). For each of the first 10 PCs:
η² of the state label and |Spearman| with the axis score. If one of the leading PCs *is* the axis, the axis is the dominant structure of the
malignant transcriptome and not an artefact of the gene-set choice.
''')
code(r'''
rows = []
for s in S:
    d = mal(s, states=list(ORD)); st = d.state.values
    for k in range(1, 11):
        pc = d[f"PC{k}"].values; m = pc.mean(); sst = ((pc - m) ** 2).sum()
        eta = sum((st == t).sum() * (pc[st == t].mean() - m) ** 2 for t in np.unique(st)) / sst
        rows.append(dict(sample=s, PC=k, eta2_state=eta, rho_A_RNA=spear(pc, d.A_RNA), rho_injury_vs_OPCNPC=spear(pc[np.isin(st, INJ + DEV[:4])], np.isin(st, INJ)[np.isin(st, INJ + DEV[:4])].astype(float))))
pcs = pd.DataFrame(rows); best = pcs.loc[pcs.groupby("sample").rho_A_RNA.apply(lambda v: v.abs().idxmax())].set_index("sample").loc[S]
display(best[["PC", "rho_A_RNA", "eta2_state", "rho_injury_vs_OPCNPC"]])
fig, axs = plt.subplots(2, 4, figsize=(13, 4.2), sharex=True)
for j, s in enumerate(S):
    p = pcs[pcs["sample"] == s]
    axs[0, j].bar(p.PC, p.rho_A_RNA.abs(), color=SCOL[s], width=.7); axs[0, j].set_title(s); axs[0, j].set_ylim(0, 1)
    axs[1, j].bar(p.PC, p.eta2_state, color=MUTED, width=.7); axs[1, j].set_ylim(0, 1); axs[1, j].set_xticks(range(1, 11)); axs[1, j].set_xlabel("principal component")
axs[0, 0].set_ylabel("|Spearman| with A_RNA"); axs[1, 0].set_ylabel("η² of state label")
fig.suptitle("Label-free: the axis is one of the leading components of the malignant transcriptome", y=1.02); savefig(fig, "s1_pca_alignment")
''')
code(r'''
rows = []
for s in S:
    d = mal(s); acl = d.state.isin(AC_LIN); bpc = int(best.loc[s, "PC"])
    rows.append(dict(sample=s, n=len(d), A_ALL=spear(d.A_RNA, d.A_ALL), A_paper=spear(d.A_RNA, d.A_paper), dpt=spear(d.A_RNA, d.dpt), DC1=spear(d.A_RNA, d.DC1),
                     best_PC=f"PC{bpc}", best_PC_rho=spear(d.A_RNA, d[f"PC{bpc}"]), G2M=spear(d.A_RNA, d.prog_G2M), n_AC=int(acl.sum()),
                     AC_A_AC_vs_A_paper_AC=spear(d.A_AC[acl], d.A_paper_AC[acl]), AC_A_AC_vs_A_RNA=spear(d.A_AC[acl], d.A_RNA[acl]), AC_A_AC_vs_dpt=spear(d.A_AC[acl], d.dpt[acl])))
conc = pd.DataFrame(rows).set_index("sample"); display(conc); conc.to_csv("results/33_axis_concordance.csv")
''')
code(r'''
fig, axs = plt.subplots(3, 4, figsize=(14, 10))
for j, s in enumerate(S):
    d = mal(s, prolif=True); ax = axs[0, j]
    ax.scatter(d.umap1, d.umap2, c=d.state.map(STCOL), s=2, lw=0, rasterized=True)
    for t, g in d.groupby("state"):
        if len(g) >= 30: ax.text(g.umap1.median(), g.umap2.median(), t.replace("-like", ""), fontsize=6.5, ha="center", color=INK, bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=.75))
    ax.set_title(f"{s}: states (shade = axis order)"); ax.axis("off")
    for i, (col, ttl) in enumerate([("A_RNA", "global axis A_RNA"), ("A_AC", "AC-lineage axis A_AC")]):
        ax = axs[i + 1, j]; ax.scatter(d.umap1, d.umap2, c="#ebeae6", s=2, lw=0, rasterized=True)
        dd = d if col == "A_RNA" else d[d.state.isin(AC_LIN)]
        h = ax.scatter(dd.umap1, dd.umap2, c=pct(dd[col]), cmap=SEQ, s=2, lw=0, rasterized=True, vmin=0, vmax=1); ax.set_title(ttl); ax.axis("off")
fig.colorbar(h, ax=axs[1:, :], shrink=.5, label="axis percentile within sample (dark = injury end)"); savefig(fig, "s1_umap_states_axis")
''')

md(r'''
## 2. States are ordered along the axis; the paper's marker gradient
Kendall τ between the expected order (OPC/NPC dev-like = 0, AC-progenitor-like = 1, AC-gliosis-like = 2, gliosis-like = 3, hypoxic = 4) and the
axis value of each nucleus; AUC = P(next state > previous state) for adjacent AC-lineage states. AC-progenitor-like was not used to learn A_RNA,
so its intermediate position on A_RNA is a prediction, not a construction.
''')
code(r'''
SHORT = {"AC-progenitor-like": "ACprog", "AC-gliosis-like": "ACgli", "Gliosis-like": "Gli", "Hypoxic": "Hyp"}
rows = []
for axname, (col, sts) in AXES.items():
    fig, axs = plt.subplots(1, 4, figsize=(14, 3.1))
    for ax, s in zip(axs, S):
        d = mal(s, states=sts); present = [t for t in sts if (d.state == t).sum() >= 20]; d = d[d.state.isin(present)]
        tau = kendalltau(d.state.map(ORD), d[col])[0]; aucs = {}
        for a_, b_ in zip(AC_LIN[:-1], AC_LIN[1:]):
            if a_ in present and b_ in present:
                x1, x2 = d[col][d.state == a_], d[col][d.state == b_]; aucs[f"AUC {SHORT[a_]}→{SHORT[b_]}"] = mannwhitneyu(x2, x1).statistic / (len(x1) * len(x2))
        rows.append(dict(axis=axname, sample=s, kendall_tau=tau, **aucs, **{f"median {t}": d[col][d.state == t].median() for t in present}))
        parts = ax.violinplot([d[col][d.state == t].values for t in present], showextrema=False, widths=.8)
        for b, t in zip(parts["bodies"], present): b.set_facecolor(STCOL[t]); b.set_edgecolor(INK); b.set_linewidth(.4); b.set_alpha(1)
        ax.scatter(range(1, len(present) + 1), [d[col][d.state == t].median() for t in present], color="white", edgecolor=INK, s=14, zorder=3)
        ax.set_xticks(range(1, len(present) + 1)); ax.set_xticklabels([t.replace("-like", "") for t in present], rotation=40, ha="right")
        ax.set_title(f"{s}  τ = {tau:.2f}"); ax.axhline(0, color=GRID, lw=.8, zorder=0)
    axs[0].set_ylabel(col); fig.suptitle(f"{axname} axis ({col}) by state", y=1.03); savefig(fig, f"s2_state_order_{col}")
order_tab = pd.DataFrame(rows); display(order_tab.set_index(["axis", "sample"]).T); order_tab.to_csv("results/33_state_order.csv", index=False)
''')
code(r'''
PG = [("dev OPC", ["PDGFRA", "OLIG1"]), ("dev neuronal", ["MYT1L", "STMN2"]), ("dev AC", ["EGFR", "SLC1A3", "AQP4", "ALDH1L1"]), ("astrogliosis", ["ITGAV", "ITGB1", "CDH2"]),
      ("gliosis", ["JAK2", "STAT3", "ANXA2", "ANXA5", "YAP1", "AKAP12", "IFI16", "IL6R", "IL1R1", "SERPINE1", "VIM"]), ("hypoxia", ["HILPDA", "BNIP3L", "VEGFA"]),
      ("stress (read-out)", ["JUN", "FOS", "HSPA1B"]), ("HIF targets (read-out)", ["ADM", "NDRG1", "PGK1", "BNIP3", "CA9"])]
GEN = [g for _, gs in PG for g in gs]
def gene_heat(col, sts, title, fname):
    fig, axs = plt.subplots(1, 4, figsize=(14, 6), sharey=True)
    for ax, s in zip(axs, S):
        d = mal(s, states=sts)
        if len(d) < 200 or d.state.isin(INJ).sum() < 50: ax.set_title(f"{s}: too few injury nuclei"); ax.axis("off"); continue
        x = pct(d[col]); M = np.vstack([binmeans(x, d[f"rna_{g}"])[0].values if f"rna_{g}" in d else np.full(20, np.nan) for g in GEN])
        Z = (M - np.nanmean(M, 1, keepdims=True)) / (np.nanstd(M, 1, keepdims=True) + 1e-9)
        im = ax.imshow(Z, aspect="auto", cmap=DIV, vmin=-2, vmax=2, interpolation="nearest"); ax.set_title(f"{s} (n={len(d)})")
        ax.set_xticks([0, 19]); ax.set_xticklabels(["dev end", "injury end"]); ax.set_xlabel(f"{col} percentile bins")
        k = 0
        for _, gs in PG[:-1]: k += len(gs); ax.axhline(k - .5, color="white", lw=1.2)
    axs[0].set_yticks(range(len(GEN))); axs[0].set_yticklabels(GEN, fontsize=7)
    fig.colorbar(im, ax=axs, shrink=.5, label="row z of mean log-expression per bin"); fig.suptitle(title, y=1.0); savefig(fig, fname)
gene_heat("A_AC", AC_LIN, "de Jong Fig. 3a analogue: AC lineage, paper marker genes along A_AC", "s2_markers_AC_lineage")
gene_heat("A_RNA", list(ORD), "All malignant states along the global axis A_RNA", "s2_markers_global")
rows = []
for s in S:
    d = mal(s, states=AC_LIN)
    for g in GEN:
        if f"rna_{g}" in d: rows.append(dict(sample=s, gene=g, rho_A_AC=spear(d.A_AC, d[f"rna_{g}"]), rho_A_paper_AC=spear(d.A_paper_AC, d[f"rna_{g}"])))
display(pd.DataFrame(rows).pivot(index="gene", columns="sample", values="rho_A_AC").reindex(GEN)[S].round(2))
''')

md(r'''
## 3. Chromatin along the axis (chromVAR, 720 motifs)
Spearman of each motif's per-nucleus deviation z with the axis, partial on ATAC/RNA depth (log nFrags, log nCount_RNA, TSS enrichment).
"Consistent" = same sign and |ρ| > 0.05 in all three tumours/sites with injury nuclei (at10_4a, at10_2a, at3_3c). Motif families are means of the
member motifs' z. Note: chromVAR resolves motif *families* (e.g. all FOS/JUN dimers share TGA(C/G)TCA; NFE2/BACH = CNC-bZIP contain it too).
QC covariates: log nFrags, log nCount_RNA, FRiP, promoter ratio, nucleosome ratio, TSS fraction. **Global shift control:** `motifrel_*` = family z minus
the nucleus' mean z over all 720 motifs (relative accessibility). The "neutral" panel is split into CTCF and promoter-GC motifs (SP/KLF/NRF1/YY1/MAZ/
ZBTB7A/ELK1), because a rise of promoter motifs signals a promoter-vs-distal shift of the nucleus rather than TF activity.
''')
code(r'''
E3 = ["at10_4a", "at10_2a", "at3_3c"]
def motif_rho(s, col, sts):
    d = mal(s, states=sts); X = cv[s].loc[d.index]; ok = X.notna().all(1).values & np.isfinite(d[col].values); X = X.values[ok]; a = d[col].values[ok]
    R = np.apply_along_axis(rankdata, 0, X); A = np.column_stack([np.ones(ok.sum())] + [rankdata(c[ok]) for c in qc(d)])
    Y = np.column_stack([rankdata(a), R]); E = Y - A @ np.linalg.lstsq(A, Y, rcond=None)[0]; E = E - E.mean(0)
    return pd.Series((E[:, 1:] * E[:, [0]]).sum(0) / np.sqrt((E[:, 1:] ** 2).sum(0) * (E[:, 0] ** 2).sum()), index=cv[s].columns)
MRP = {ax_: pd.DataFrame({s: motif_rho(s, col, sts) for s in S}) for ax_, (col, sts) in AXES.items()}
for ax_, m in MRP.items():
    m.insert(0, "TF", TFN.reindex(m.index).values); m["mean_3"] = m[E3].mean(1); m["consistent_3"] = m[E3].apply(lambda r: (np.sign(r).nunique() == 1) and (r.abs() > .05).all(), axis=1)
    for f in FAMS: m[f] = mt.set_index("motif")[f].reindex(m.index).values
    m.to_csv(f"results/33_motif_axis_rho_{ax_.replace(' ', '_')}.csv")
    print(f"\n== {ax_} axis: Spearman between samples of the 720 per-motif partial rho"); display(m[S].corr(method="spearman").round(2))
    print(f"motifs consistent in all 3: {int(m.consistent_3.sum())} ({int((m.consistent_3 & (m.mean_3 > 0)).sum())} up toward injury, {int((m.consistent_3 & (m.mean_3 < 0)).sum())} up toward dev)")
    c = m[m.consistent_3]; display(pd.concat([c.sort_values("mean_3", ascending=False).head(20)[["TF"] + S + ["mean_3"]].reset_index(), c.sort_values("mean_3").head(20)[["TF"] + S + ["mean_3"]].reset_index()], axis=1, keys=["injury end (top 20)", "dev end (top 20)"]))
''')
code(r'''
for ax_, m in MRP.items():
    pairs = [("at10_4a", "at10_2a"), ("at10_4a", "at3_3c"), ("at10_2a", "at3_3c"), ("at10_4a", "at11_1a")]
    fig, axs = plt.subplots(1, 4, figsize=(14, 3.4))
    for ax, (a_, b_) in zip(axs, pairs):
        ax.scatter(m[a_], m[b_], s=5, color="#c3c2b7", lw=0, rasterized=True)
        for f, colr in HL.items(): k = m[f].astype(bool); ax.scatter(m[a_][k], m[b_][k], s=12, color=colr, lw=0, label=f"{f} motifs")
        lim = np.nanmax(np.abs(m[[a_, b_]].values)) * 1.05; ax.plot([-lim, lim], [-lim, lim], color=GRID, lw=.8, zorder=0); ax.axhline(0, color=GRID, lw=.6); ax.axvline(0, color=GRID, lw=.6)
        ax.set_xlabel(f"ρ(motif, axis) {a_}"); ax.set_ylabel(f"ρ {b_}"); ax.set_title(f"r = {spearmanr(m[a_], m[b_])[0]:.2f}")
    axs[0].legend(fontsize=7, loc="upper left"); fig.suptitle(f"{ax_} axis: per-motif association replicates across tumours/sites", y=1.03); savefig(fig, f"s3_motif_consistency_{ax_.replace(' ', '_')}")
''')
code(r'''
KEYF = ["AP-1", "CNC-bZIP", "NF-kB", "CEBP", "HIF/ARNT", "BHLHE40/41", "STAT", "RUNX", "TEAD", "MEOX/PRRX", "EGR", "NFI", "TCF/LEF", "RFX", "SOX", "bHLH (OLIG/ASCL/NEUROD)", "CTCF", "promoter GC (SP/KLF/NRF1/YY1)"]
FAMRHO = []
for ax_, (col, sts) in AXES.items():
    fig, axs = plt.subplots(1, 4, figsize=(14, 4.4), sharey=True)
    for ax, s in zip(axs, S):
        d = mal(s, states=sts)
        if d.state.isin(INJ).sum() < 50: ax.set_title(f"{s}: too few injury nuclei"); ax.axis("off"); continue
        x = pct(d[col]); M = np.vstack([binmeans(x, d[f"motif_{f}"])[0].values for f in KEYF]); v = np.nanquantile(np.abs(M), .98)
        im = ax.imshow(M, aspect="auto", cmap=DIV, vmin=-v, vmax=v, interpolation="nearest"); ax.set_title(f"{s}"); ax.set_xticks([0, 19]); ax.set_xticklabels(["dev end", "injury end"])
        for f in KEYF: FAMRHO.append(dict(axis=ax_, sample=s, family=f, rho_partial=pspear(d[col], d[f"motif_{f}"], qc(d)), rho_partial_rel=pspear(d[col], d[f"motifrel_{f}"], qc(d)), n=len(d)))
    axs[0].set_yticks(range(len(KEYF))); axs[0].set_yticklabels(KEYF); fig.colorbar(im, ax=axs, shrink=.6, label="mean family z per bin")
    fig.suptitle(f"Motif-family accessibility along the {ax_} axis ({col})", y=1.0); savefig(fig, f"s3_family_heat_{col}")
FAMRHO = pd.DataFrame(FAMRHO); FAMRHO.to_csv("results/33_family_axis_rho.csv", index=False)
print("partial rho (axis, family z | QC):"); display(FAMRHO.pivot_table(index="family", columns=["axis", "sample"], values="rho_partial").reindex(KEYF).round(2))
print("same, relative accessibility (family z minus the nucleus' mean over all 720 motifs):"); display(FAMRHO.pivot_table(index="family", columns=["axis", "sample"], values="rho_partial_rel").reindex(KEYF).round(2))
rows = []
for ax_, (col, sts) in AXES.items():
    for s in S:
        d = mal(s, states=sts)
        rows.append(dict(axis=ax_, sample=s, **{f"rho({col}, {c})": spear(d[col], d[c]) for c in ["motif_all_mean", "motif_CTCF", "motif_promoter GC (SP/KLF/NRF1/YY1)", "atac_PromoterRatio", "atac_FRiP", "atac_NucleosomeRatio", "atac_nFrags"] if c in d},
                         **{f"rho(promoter GC, {c})": spear(d["motif_promoter GC (SP/KLF/NRF1/YY1)"], d[c]) for c in ["atac_PromoterRatio", "atac_FRiP", "atac_TSSfrac"] if c in d}))
print("global-shift diagnostics:"); display(pd.DataFrame(rows).set_index(["axis", "sample"]).round(2))
''')
code(r'''
for ax_, (col, sts) in AXES.items():
    fig, axs = plt.subplots(3, 6, figsize=(15, 7.2), sharex=True)
    for ax, f in zip(axs.flat, KEYF):
        for s in S:
            d = mal(s, states=sts)
            if d.state.isin(INJ).sum() < 50: continue
            m, se = binmeans(pct(d[col]), d[f"motif_{f}"]); ax.plot(XB, m, color=SCOL[s], lw=1.6, label=s); ax.fill_between(XB, m - se, m + se, color=SCOL[s], alpha=.15, lw=0)
        ax.axhline(0, color=GRID, lw=.8, zorder=0); ax.set_title(f)
    for ax in axs.flat[len(KEYF):]: ax.axis("off")
    for ax in axs[-1]: ax.set_xlabel(f"{col} percentile (dev → injury)")
    axs[0, 0].legend(fontsize=7); fig.suptitle(f"Motif families along the {ax_} axis (mean ± SEM per 5% bin)", y=1.01); fig.tight_layout(); savefig(fig, f"s3_family_lines_{col}")
''')

md(r'''
## 4. A continuum within states?
If the axis were only a relabelling of discrete states, motif accessibility would be flat within each state. Per (sample, state) with ≥ 50
nuclei: partial Spearman of axis vs motif family (controlling depth/QC), pooled with inverse-variance weights (Fisher z), plus ΔR² of the axis
over state + QC with a within-state permutation null (200 permutations). Main read-out: relative accessibility (global shift removed).
''')
code(r'''
FOC = ["AP-1", "NF-kB", "CEBP", "HIF/ARNT", "STAT", "TEAD", "RUNX", "NFI", "SOX", "bHLH (OLIG/ASCL/NEUROD)", "CNC-bZIP", "CTCF", "promoter GC (SP/KLF/NRF1/YY1)"]
rows = []
for ax_, (col, sts) in AXES.items():
    for s in S:
        d = mal(s, states=sts)
        for t in sts:
            dd = d[d.state == t]
            if len(dd) < 50: continue
            cq = qc(dd)
            for f in FOC:
                for meas, pre in [("raw", "motif_"), ("relative", "motifrel_")]:
                    r = pspear(dd[col], dd[f"{pre}{f}"], cq); lo, hi = fisher_ci(r, len(dd))
                    rows.append(dict(axis=ax_, measure=meas, sample=s, state=t, n=len(dd), family=f, rho_partial=r, lo=lo, hi=hi))
ws = pd.DataFrame(rows); ws.to_csv("results/33_within_state_rho.csv", index=False)
def pool(g):
    z = np.arctanh(g.rho_partial.clip(-.999, .999)); w = g.n - 3; zm = (z * w).sum() / w.sum(); se = 1 / np.sqrt(w.sum())
    Q = (w * (z - zm) ** 2).sum(); I2 = max(0, (Q - (len(g) - 1)) / Q) if Q > 0 else 0
    return pd.Series(dict(pooled_rho=np.tanh(zm), lo=np.tanh(zm - 1.96 * se), hi=np.tanh(zm + 1.96 * se), groups=len(g), same_sign=(np.sign(g.rho_partial) == np.sign(zm)).mean(), I2=I2))
pooled = ws.groupby(["axis", "measure", "family"]).apply(pool); display(pooled.round(3))
''')
code(r'''
for ax_ in AXES:
    fams = ["AP-1", "CEBP", "HIF/ARNT", "NFI", "SOX", "promoter GC (SP/KLF/NRF1/YY1)"]; w_ = ws[(ws.axis == ax_) & (ws.measure == "relative")]
    fig, axs = plt.subplots(1, len(fams), figsize=(15, 5.2), sharey=True)
    lab = w_[w_.family == fams[0]].apply(lambda r: f"{r['sample']} | {r.state.replace('-like', '')} (n={r.n})", axis=1).tolist()
    for ax, f in zip(axs, fams):
        g = w_[w_.family == f].reset_index(drop=True); y = np.arange(len(g))[::-1]
        ax.errorbar(g.rho_partial, y, xerr=[g.rho_partial - g.lo, g.hi - g.rho_partial], fmt="none", ecolor=MUTED, elinewidth=1)
        ax.scatter(g.rho_partial, y, c=[SCOL[s] for s in g["sample"]], s=18, zorder=3)
        p = pooled.loc[(ax_, "relative", f)]; ax.errorbar([p.pooled_rho], [-1.5], xerr=[[p.pooled_rho - p.lo], [p.hi - p.pooled_rho]], fmt="D", color=INK, ms=5)
        ax.axvline(0, color=GRID, lw=1, zorder=0); ax.set_title(f"{f}\npooled ρ = {p.pooled_rho:.2f}"); ax.set_xlabel("within-state partial ρ (axis, motif)")
    axs[0].set_yticks(list(np.arange(len(lab))[::-1]) + [-1.5]); axs[0].set_yticklabels(lab + ["pooled"], fontsize=7)
    fig.suptitle(f"{ax_} axis: relative motif accessibility vs axis inside each state (partial on QC; colour = sample)", y=1.02); savefig(fig, f"s4_within_state_forest_{ax_.replace(' ', '_')}")
''')
code(r'''
def r2(X, y): b = np.linalg.lstsq(X, y, rcond=None)[0]; e = y - X @ b; return 1 - (e ** 2).sum() / ((y - y.mean()) ** 2).sum()
rng = np.random.default_rng(0); rows = []
for ax_, (col, sts) in AXES.items():
    for s in S:
        d = mal(s, states=sts); d = d[d.state.isin([t for t in sts if (d.state == t).sum() >= 50])]
        if d.state.nunique() < 2: continue
        st = d.state.values; X0 = np.column_stack([pd.get_dummies(st).values.astype(float)] + [(c - c.mean()) / c.std() for c in qc(d)]); a = d[col].values
        idx = [np.where(st == t)[0] for t in np.unique(st)]
        for f in ["AP-1", "CEBP", "HIF/ARNT", "NFI", "SOX", "promoter GC (SP/KLF/NRF1/YY1)"]:
            y = d[f"motifrel_{f}"].values; base = r2(X0, y); full = r2(np.column_stack([X0, a]), y); null = []
            for _ in range(200):
                ap = a.copy()
                for ix in idx: ap[ix] = rng.permutation(a[ix])
                null.append(r2(np.column_stack([X0, ap]), y) - base)
            rows.append(dict(axis=ax_, sample=s, family=f, R2_state_qc=base, dR2_axis=full - base, p_within_state_perm=(1 + (np.array(null) >= full - base).sum()) / 201))
dr = pd.DataFrame(rows); display(dr.pivot_table(index=["axis", "family"], columns="sample", values=["dR2_axis", "p_within_state_perm"]).round(4)); dr.to_csv("results/33_dR2_axis.csv", index=False)
''')
code(r'''
for ax_, (col, sts) in AXES.items():
    fams = ["AP-1", "HIF/ARNT", "NFI", "SOX"]
    fig, axs = plt.subplots(len(fams), 4, figsize=(14, 10), sharex="col")
    for j, s in enumerate(S):
        d = mal(s, states=sts)
        for i, f in enumerate(fams):
            ax = axs[i, j]; ax.scatter(d[col], d[f"motif_{f}"], s=1, color="#dcdbd5", lw=0, rasterized=True)
            for t in sts:
                g = d[d.state == t]
                if len(g) < 50: continue
                q = pd.qcut(g[col], 5, labels=False, duplicates="drop"); mm = g.groupby(q).agg(x=(col, "mean"), y=(f"motif_{f}", "mean"))
                ax.plot(mm.x, mm.y, color=STCOL[t], lw=2, marker="o", ms=3); ax.text(mm.x.iloc[-1], mm.y.iloc[-1], " " + t.replace("-like", ""), fontsize=6, color=INK, va="center")
            ax.set_ylim(np.nanquantile(d[f"motif_{f}"], [.02, .98]) * 1.3)
            if i == 0: ax.set_title(s)
            if j == 0: ax.set_ylabel(f"{f} motif z")
            if i == len(fams) - 1: ax.set_xlabel(col)
    fig.suptitle(f"{ax_} axis: within-state quintiles (lines) vs between-state offsets", y=1.0); fig.tight_layout(); savefig(fig, f"s4_within_state_lines_{col}")
''')

md(r'''
## 5. Chromatin vs RNA: priming
**5a (scDORI rule, state level).** Per TF: mean RNA of the TF gene and mean accessibility of its own motif(s) per state, min-max scaled across
states; *primed* = scaled accessibility > 0.5 while scaled RNA < 0.3 (Saraswat et al., ED Fig. 6). scDORI: 68% of regulators primed in ≥ 1
alternative state. **5b (along the axis).** Smoothed curves (20 bins, 3-bin moving average) of motif-family accessibility and of the
corresponding RNA (TF genes or, for HIF, HIF-target read-out genes that are not in the axis), each normalised between its dev-end and injury-end
level; t50 = axis percentile at half of the change. Δt50 = t50(motif) − t50(RNA) < 0 means accessibility changes earlier on the axis. 200 bootstraps.
''')
code(r'''
PT = ["FOSL1", "FOSL2", "JUN", "JUNB", "JUND", "FOS", "ATF3", "BATF", "NFKB1", "REL", "RELA", "CEBPB", "CEBPD", "EPAS1", "HIF1A", "BHLHE40", "STAT3", "TEAD1",
      "RUNX1", "MEOX2", "EGR1", "NFIA", "NFIB", "NFIX", "SOX2", "SOX4", "SOX9", "SOX10", "OLIG1", "OLIG2", "ASCL1", "TCF7L2"]
PT = [g for g in PT if own_motifs(g)]; rows = []
for s in S:
    d = mal(s, states=list(ORD)); Z = zc(s, d); states = [t for t in ORD if (d.state == t).sum() >= 50]
    for g in PT:
        if f"rna_{g}" not in d: continue
        A_ = Z[own_motifs(g)].mean(1).groupby(d.state).mean().reindex(states); R_ = d[f"rna_{g}"].groupby(d.state).mean().reindex(states)
        As = (A_ - A_.min()) / (A_.max() - A_.min() + 1e-12); Rs = (R_ - R_.min()) / (R_.max() - R_.min() + 1e-12)
        for t in states: rows.append(dict(sample=s, tf=g, state=t, acc=A_[t], rna=R_[t], acc_s=As[t], rna_s=Rs[t], primed=bool((As[t] > .5) & (Rs[t] < .3)), top_rna_state=R_.idxmax(), top_acc_state=A_.idxmax()))
pr = pd.DataFrame(rows); pr.to_csv("results/33_priming_state_level.csv", index=False)
frac = pr.groupby(["sample", "tf"]).primed.any().groupby("sample").mean(); print("fraction of TFs primed in >= 1 state:", frac.round(2).to_dict(), "(scDORI: 0.68)")
inj_tf = ["FOSL1", "FOSL2", "JUN", "JUNB", "JUND", "FOS", "ATF3", "BATF", "NFKB1", "REL", "RELA", "CEBPB", "CEBPD", "EPAS1", "HIF1A", "BHLHE40", "STAT3", "TEAD1", "RUNX1"]
p_ = pr[pr.tf.isin(inj_tf) & pr.state.isin(DEV) & pr.primed]; print("injury-end TFs primed in dev-like states:"); display(p_.groupby(["tf"]).apply(lambda g: ", ".join(f"{a}:{b.replace('-like','')}" for a, b in zip(g["sample"], g.state))).to_frame("sample:state"))
fig, axs = plt.subplots(4, 1, figsize=(13, 13))
for ax, s in zip(axs, S):
    g = pr[pr["sample"] == s]; tfs = [t for t in PT if t in set(g.tf)]; sts = [t for t in ORD if t in set(g.state)]
    X = g.pivot(index="state", columns="tf", values="acc_s").reindex(index=sts, columns=tfs); R = g.pivot(index="state", columns="tf", values="rna_s").reindex(index=sts, columns=tfs)
    P = g.pivot(index="state", columns="tf", values="primed").reindex(index=sts, columns=tfs).fillna(False).astype(bool)
    yy, xx = np.meshgrid(range(len(sts)), range(len(tfs)), indexing="ij")
    h = ax.scatter(xx.ravel(), yy.ravel(), c=X.values.ravel(), s=10 + 110 * R.values.ravel(), cmap=SEQ, vmin=0, vmax=1, edgecolors=np.where(P.values.ravel(), INK, "none"), linewidths=1.2)
    ax.set_xticks(range(len(tfs))); ax.set_xticklabels(tfs, rotation=60, ha="right"); ax.set_yticks(range(len(sts))); ax.set_yticklabels(sts); ax.invert_yaxis(); ax.set_title(f"{s}: colour = scaled motif accessibility, size = scaled TF RNA, black ring = primed (acc > 0.5, RNA < 0.3)")
fig.colorbar(h, ax=axs, shrink=.3, label="scaled accessibility"); savefig(fig, "s5_priming_dotplot")
''')
code(r'''
PAIRS = {"AP-1": (["FOS", "FOSB", "JUN", "JUNB", "JUND", "FOSL1", "FOSL2", "ATF3"], "AP-1"), "HIF targets": ("prog_hif_readout", "HIF/ARNT"), "HIF1A/EPAS1": (["HIF1A", "EPAS1"], "HIF/ARNT"),
         "NF-kB": (["NFKB1", "REL", "RELA"], "NF-kB"), "CEBP": (["CEBPB", "CEBPD"], "CEBP"), "STAT": (["STAT3", "STAT1"], "STAT"), "TEAD": (["TEAD1"], "TEAD"), "RUNX": (["RUNX1", "RUNX2"], "RUNX"),
         "NFI": (["NFIA", "NFIB", "NFIX"], "NFI"), "SOX": (["SOX2", "SOX4", "SOX9", "SOX10", "SOX11"], "SOX"), "bHLH": (["OLIG1", "OLIG2", "ASCL1"], "bHLH (OLIG/ASCL/NEUROD)")}
def zcol(v): v = np.asarray(v, float); return (v - np.nanmean(v)) / (np.nanstd(v) + 1e-12)
def rna_score(d, spec):
    if isinstance(spec, str): return zcol(d[spec])
    cols = [f"rna_{g}" for g in spec if f"rna_{g}" in d]; return np.nanmean(np.column_stack([zcol(d[c]) for c in cols]), 1)
def curve(x, y):
    m, _ = binmeans(x, y); m = m.interpolate(limit_direction="both").values; return np.convolve(np.r_[m[0], m, m[-1]], np.ones(3) / 3, mode="valid")
def t50(c):
    lo, hi = c[:3].mean(), c[-3:].mean(); amp = hi - lo; n = (c - lo) / amp if amp != 0 else c * np.nan; k = np.where(n >= .5)[0]
    if len(k) == 0 or not np.isfinite(amp): return np.nan
    k = k[0]; return XB[0] if k == 0 else XB[k - 1] + (.5 - n[k - 1]) / (n[k] - n[k - 1]) * (XB[k] - XB[k - 1])
rows, CUR = [], {}; rng = np.random.default_rng(1)
for ax_, (col, sts) in AXES.items():
    for s in S:
        d = mal(s, states=sts)
        if d.state.isin(INJ).sum() < 50: continue
        x = pct(d[col]); n = len(d)
        for nm, (spec, fam) in PAIRS.items():
            r_, m_ = rna_score(d, spec), d[f"motif_{fam}"].values; cr, cm = curve(x, r_), curve(x, m_); CUR[(ax_, s, nm)] = (cr, cm)
            amp_r, amp_m = (cr[-3:].mean() - cr[:3].mean()) / np.nanstd(r_), (cm[-3:].mean() - cm[:3].mean()) / np.nanstd(m_)
            tr, tm = t50(cr), t50(cm); bs = []
            for _ in range(200):
                ii = rng.integers(0, n, n); bs.append(t50(curve(x[ii], m_[ii])) - t50(curve(x[ii], r_[ii])))
            bs = np.array(bs); ok = np.sign(amp_r) == np.sign(amp_m) and min(abs(amp_r), abs(amp_m)) > .15
            rows.append(dict(axis=ax_, sample=s, pair=nm, amp_rna_sd=amp_r, amp_motif_sd=amp_m, same_direction=ok, t50_rna=tr, t50_motif=tm, dt50=tm - tr,
                             lo=np.nanquantile(bs, .025), hi=np.nanquantile(bs, .975)))
tm_ = pd.DataFrame(rows); tm_.to_csv("results/33_timing_t50.csv", index=False); display(tm_.round(3))
''')
code(r'''
show = ["AP-1", "HIF targets", "NF-kB", "CEBP", "STAT", "NFI", "SOX", "bHLH"]
for ax_ in AXES:
    sm = [s for s in S if (ax_, s, "AP-1") in CUR]
    fig, axs = plt.subplots(len(sm), len(show), figsize=(16, 2.2 * len(sm)), sharex=True, squeeze=False)
    for i, s in enumerate(sm):
        for j, nm in enumerate(show):
            ax = axs[i, j]; cr, cm = CUR[(ax_, s, nm)]
            for c_, colr, lab in [(cr, "#2a78d6", "RNA"), (cm, "#eb6834", "motif")]:
                lo, hi = c_[:3].mean(), c_[-3:].mean(); ax.plot(XB, (c_ - lo) / (hi - lo) if hi != lo else c_ * 0, color=colr, lw=1.6, label=lab)
            r = tm_[(tm_.axis == ax_) & (tm_["sample"] == s) & (tm_.pair == nm)].iloc[0]
            for t_, colr in [(r.t50_rna, "#2a78d6"), (r.t50_motif, "#eb6834")]:
                if np.isfinite(t_): ax.axvline(t_, color=colr, lw=.8, ls=":")
            ax.axhline(.5, color=GRID, lw=.6); ax.set_ylim(-.6, 1.6)
            ax.set_title(f"{nm}  Δt50 {r.dt50:+.2f}" + ("" if r.same_direction else " (n/a)"), fontsize=7.5)
            if j == 0: ax.set_ylabel(s)
    axs[0, 0].legend(fontsize=7); fig.suptitle(f"{ax_} axis: normalised RNA (blue) vs motif accessibility (orange); dotted = t50", y=1.01); fig.tight_layout(); savefig(fig, f"s5_timing_{AXES[ax_][0]}")
''')

md(r'''
## 6. GRNBoost2 regulon activity (ULM) vs motif accessibility
Regulon = top-200 GRNBoost2 targets of the TF in the site's network (weights = importance / max), ULM t per nucleus. RNA-based and inferred from
the same nuclei, so partly circular with the RNA axis; used only as a cross-check of the direction of the chromatin result.
''')
code(r'''
rows = []
for s in S:
    d = mal(s, states=list(ORD)); R = reg[s].loc[d.index]; Z = zc(s, d)
    for g in R.columns:
        om = own_motifs(g); m = Z[om].mean(1).values if om else None
        rows.append(dict(sample=s, tf=g, rho_axis_regulon=spear(d.A_RNA, R[g]), rho_axis_motif=spear(d.A_RNA, m) if om else np.nan,
                         rho_regulon_motif=spear(R[g], m) if om else np.nan, rho_axis_tfRNA=spear(d.A_RNA, d[f"rna_{g}"]) if f"rna_{g}" in d else np.nan))
rg = pd.DataFrame(rows); rg.to_csv("results/33_regulon_vs_motif.csv", index=False)
fig, axs = plt.subplots(1, 4, figsize=(14, 3.6))
for ax, s in zip(axs, S):
    g = rg[(rg["sample"] == s)].dropna(subset=["rho_axis_motif"]); ax.scatter(g.rho_axis_motif, g.rho_axis_regulon, s=14, color=SCOL[s])
    for _, r in g.iterrows():
        if abs(r.rho_axis_motif) > .15 or abs(r.rho_axis_regulon) > .3: ax.text(r.rho_axis_motif, r.rho_axis_regulon, " " + r.tf, fontsize=6, color=INK)
    ax.axhline(0, color=GRID, lw=.8); ax.axvline(0, color=GRID, lw=.8); ax.set_xlabel("ρ(axis, own-motif accessibility)"); ax.set_title(f"{s}: r = {spearmanr(g.rho_axis_motif, g.rho_axis_regulon)[0]:.2f} (n = {len(g)} TFs)")
axs[0].set_ylabel("ρ(axis, regulon ULM)"); savefig(fig, "s6_regulon_vs_motif")
display(rg.pivot(index="tf", columns="sample", values="rho_axis_regulon").round(2).sort_values("at3_3c", ascending=False))
''')

md(r'''
## 7. Space: measured Visium, cell2location, Tangram
Spot scores use the same (leave-one-sample-out) gene sets on measured counts; `c2l_axis` = cell2location malignant-state abundances × the
state's mean axis value in that sample's nuclei (no Tangram); `tg_A_RNA` = Tangram-mapped mean axis of the malignant nuclei per spot.
Black outline: annotated necrotic zone (IvyGAP necrosis / perinecrotic / pseudopalisading ≥ 0.5). Last row: reference regions, incl. (at10_4a, orange) the unannotated upper hypoxia hotspot (script 30).
''')
code(r'''
def outline(ax, t, mask, color, lw=.7):
    """draw only the boundary spots of a spot set (fewer than 6 member neighbours) so the values underneath stay visible"""
    xy = t[["x", "y"]].values; m = np.asarray(mask, bool)
    if not m.any(): return
    ii = np.where(m)[0]; inside = set(ii); nb = cKDTree(xy).query_ball_point(xy[ii], 1.2 * float(t.pitch.iloc[0]))
    edge = [i for i, n in zip(ii, nb) if sum(j in inside for j in n) - 1 < 6]; ax.scatter(xy[edge, 0], xy[edge, 1], s=5, facecolors="none", edgecolors=color, lw=lw)
MAPCOLS = [("A_RNA", "measured: global axis"), ("A_AC", "measured: AC-lineage axis"), ("c2l_axis", "cell2location composition axis"), ("tg_A_RNA", "Tangram-mapped axis"),
           ("prog_gliosis_noHIF", "measured: gliosis genes (no hypoxia genes)"), ("prog_hif_readout", "measured: HIF-target read-out")]
fig, axs = plt.subplots(len(MAPCOLS) + 1, 4, figsize=(14, 3.3 * (len(MAPCOLS) + 1)))
for j, s in enumerate(S):
    t = spt[s]
    for i, (c, ttl) in enumerate(MAPCOLS):
        ax = axs[i, j]; ax.scatter(t.x, t.y, c=pct(t[c]), cmap=SEQ, s=5, lw=0, rasterized=True, vmin=0, vmax=1)
        if "zone" in t: outline(ax, t, t.zone.astype(bool), INK)
        ax.set_aspect("equal"); ax.invert_yaxis(); ax.axis("off"); ax.set_title(f"{s}: {ttl}" if i == 0 else ttl, fontsize=8)
    ax = axs[-1, j]; ax.scatter(t.x, t.y, c="#ebeae6", s=5, lw=0, rasterized=True)          # reference regions on their own row
    if "zone" in t and t.zone.astype(bool).any(): z = t.zone.astype(bool); ax.scatter(t.x[z], t.y[z], c=INK, s=5, lw=0, label="annotated necrotic zone")
    if "upper_hotspot" in t and t.upper_hotspot.astype(bool).any(): z = t.upper_hotspot.astype(bool); ax.scatter(t.x[z], t.y[z], c="#eb6834", s=5, lw=0, label="unannotated upper hypoxia hotspot")
    ax.set_aspect("equal"); ax.invert_yaxis(); ax.axis("off"); ax.set_title("reference regions" if ("zone" in t or "upper_hotspot" in t) else "no histology annotation", fontsize=8)
    if j == 0: ax.legend(fontsize=7, loc="lower left")
savefig(fig, "s7_visium_maps")
rows = []
for s in S:
    t = spt[s]; rows.append({"sample": s, **{f"{a} vs {b}": spear(t[a], t[b]) for a, b in [("A_RNA", "c2l_axis"), ("A_RNA", "tg_A_RNA"), ("c2l_axis", "tg_A_RNA"), ("A_RNA", "c2l_injury_frac"), ("A_AC", "c2l_axis_AC"), ("A_RNA", "prog_gliosis_noHIF")]}})
display(pd.DataFrame(rows).set_index("sample").round(2))
''')
code(r'''
IVY = [("Leading edge (grey matter)", "LE"), ("Infiltrating tumor (grey matter)", "IT"), ("Cellular tumor", "CT"), ("Microvascular proliferation", "MVP"),
       ("Hyperplastic blood vessels", "HBV"), ("Perinecrotic zone", "PNZ"), ("Pseudopalisading cells around necrosis", "PAN"), ("Necrosis", "NEC")]
IORD = {"LE": 0, "IT": 1, "CT": 2, "PNZ": 3, "PAN": 4, "NEC": 5}; SA = [s for s in S if "ivy_Cellular tumor" in spt[s]]
rows = []; SC_ = ["A_RNA", "A_AC", "c2l_axis", "tg_A_RNA", "prog_gliosis_noHIF", "A_RNA_dn"]
fig, axs = plt.subplots(len(SA), 3, figsize=(13, 3.2 * len(SA)), squeeze=False)
for i, s in enumerate(SA):
    t = spt[s]; cols = [f"ivy_{c}" for c, _ in IVY if f"ivy_{c}" in t]; M_ = t[cols].fillna(0)
    t["ivy"] = M_.idxmax(1).map({f"ivy_{c}": a for c, a in IVY}).where(M_.max(1) >= .5, "mixed"); spt[s]["ivy"] = t["ivy"]
    ok = t.ivy.isin(IORD)
    for c in SC_: rows.append(dict(sample=s, score=c, kendall_tau=kendalltau(t.ivy[ok].map(IORD), t[c][ok])[0], **{a: t[c][t.ivy == a].median() for _, a in IVY}, **{f"n_{a}": int((t.ivy == a).sum()) for _, a in IVY}))
    for j, c in enumerate(["A_RNA", "c2l_axis", "prog_gliosis_noHIF"]):
        ax = axs[i, j]; cats = [a for _, a in IVY if (t.ivy == a).sum() >= 5]
        bp = ax.boxplot([t[c][t.ivy == a].values for a in cats], widths=.6, patch_artist=True, showfliers=False, medianprops=dict(color=INK))
        for b, a in zip(bp["boxes"], cats): b.set_facecolor(RAMP[min(IORD.get(a, 2), 4)] if a in IORD else "#ebeae6"); b.set_edgecolor(INK2)
        ax.set_xticks(range(1, len(cats) + 1)); ax.set_xticklabels([f"{a}\n{int((t.ivy == a).sum())}" for a in cats], fontsize=7)
        tau = kendalltau(t.ivy[ok].map(IORD), t[c][ok])[0]; ax.set_title(f"{s}: {c}  (τ over LE→IT→CT→PNZ→PAN→NEC = {tau:.2f})", fontsize=8)
savefig(fig, "s7_ivygap_order"); ivy_tab = pd.DataFrame(rows); display(ivy_tab.set_index(["sample", "score"]).round(3)); ivy_tab.to_csv("results/33_ivygap_order.csv", index=False)
''')
code(r'''
def moran(xy, v, k=6, nperm=499, rng=np.random.default_rng(0)):
    nb = cKDTree(xy).query(xy, k=k + 1)[1][:, 1:]; z = (v - v.mean()) / v.std(); I = (z * z[nb].mean(1)).mean()
    null = np.array([(lambda zp: (zp * zp[nb].mean(1)).mean())(rng.permutation(z)) for _ in range(nperm)]); return I, (1 + (null >= I).sum()) / (nperm + 1)
rows = []
for s in S:
    t = spt[s]; xy = t[["x", "y"]].values
    for c in ["A_RNA", "A_AC", "c2l_axis", "tg_A_RNA", "prog_gliosis_noHIF"]: I, p = moran(xy, t[c].values); rows.append(dict(sample=s, score=c, moran_I=I, p=p))
display(pd.DataFrame(rows).pivot(index="score", columns="sample", values="moran_I").round(3))
fig, axs = plt.subplots(1, 3, figsize=(13, 3.3))
for s in SA:
    t = spt[s]; b = np.minimum(t.d_zone.round().astype(int), 20)
    for ax, c in zip(axs, ["A_RNA", "c2l_axis", "prog_gliosis_noHIF"]):
        g = t.groupby(b)[c].agg(["mean", "sem", "size"]); g = g[g["size"] >= 10]; ax.plot(g.index, g["mean"], color=SCOL[s], marker="o", ms=3, label=f"{s} (ρ = {spear(t.d_zone, t[c]):.2f})")
        ax.fill_between(g.index, g["mean"] - g["sem"], g["mean"] + g["sem"], color=SCOL[s], alpha=.15, lw=0)
for ax, c in zip(axs, ["A_RNA", "c2l_axis", "prog_gliosis_noHIF"]): ax.set_xlabel("distance to annotated necrotic zone (spot pitches)"); ax.set_title(c); ax.legend(fontsize=7)
savefig(fig, "s7_gradient_annotated_zone")
t = spt["at10_4a"]; dup = cKDTree(t[["x", "y"]].values[t.upper_hotspot.astype(bool).values]).query(t[["x", "y"]].values)[0] / t.pitch.iloc[0]; b = np.minimum(np.round(dup).astype(int), 20)
fig, ax = plt.subplots(figsize=(5, 3.2))
for c, colr in [("A_RNA", "#2a78d6"), ("c2l_axis", "#eb6834"), ("prog_gliosis_noHIF", "#1baf7a")]:
    v = (t[c] - t[c].mean()) / t[c].std(); g = v.groupby(b).agg(["mean", "size"]); g = g[g["size"] >= 10]; ax.plot(g.index, g["mean"], color=colr, marker="o", ms=3, label=f"{c} (ρ = {spear(dup, t[c]):.2f})")
ax.set_xlabel("distance to the unannotated upper hypoxia hotspot (pitches)"); ax.set_ylabel("score (z)"); ax.legend(fontsize=7); ax.set_title("at10_4a"); savefig(fig, "s7_gradient_upper_hotspot")
''')

md(r'''
## 8. Xenium (AT10 FO-1, FO-2): single cells, 315 genes
Panel-restricted scores: `A_panel` (global axis genes in the panel), `A_paper_AC` (paper AC-progenitor genes EGFR/AQP4 vs injury genes AKAP12, SERPINE1,
VEGFA, HILPDA, BNIP3L), `A_panel_dn` (dev genes only), `gliosis_noHIF_panel` (AKAP12, SERPINE1), `hypoxia_panel` (HILPDA, BNIP3L, VEGFA, LOX).
Smoothed = mean over each cell's 30 nearest cells. State labels are Tangram (clusters mode) transfers from the snRNA atlas, i.e. not independent.
''')
code(r'''
for k, t in xen.items():
    xy = t[["x", "y"]].values; nb = cKDTree(xy).query(xy, k=30)[1]
    for c in ["A_panel", "A_panel_dn", "A_panel_AC", "A_paper_AC", "hypoxia_panel", "gliosis_noHIF_panel"]:
        if c in t: t[f"{c}_s"] = t[c].values[nb].mean(1)
fig, axs = plt.subplots(2, 4, figsize=(16, 8.4))
for i, (k, t) in enumerate(xen.items()):
    for j, (c, ttl) in enumerate([("A_panel_s", "global axis (panel genes), smoothed"), ("A_paper_AC_s", "AC-lineage paper axis, smoothed"), ("hypoxia_panel_s", "hypoxia genes, smoothed")]):
        ax = axs[i, j]; ax.scatter(t.x, t.y, c=pct(t[c]), cmap=SEQ, s=.08, lw=0, rasterized=True, vmin=0, vmax=1); ax.set_aspect("equal"); ax.invert_yaxis(); ax.axis("off"); ax.set_title(f"{k}: {ttl}")
    ax = axs[i, 3]; ax.hexbin(t.x, t.y, gridsize=120, cmap="Greys", mincnt=1, bins="log"); ax.set_aspect("equal"); ax.invert_yaxis(); ax.axis("off"); ax.set_title(f"{k}: cell density (log)")
savefig(fig, "s8_xenium_maps")
rows = []
for k, t in xen.items():
    m = t[t.predicted_cell_type.isin(ORD)]
    for c in ["A_panel", "A_paper_AC", "A_panel_AC"]:
        sub = m if c == "A_panel" else m[m.predicted_cell_type.isin(AC_LIN)]
        rows.append(dict(section=k, score=c, kendall_tau=kendalltau(sub.predicted_cell_type.map(ORD), sub[c])[0], **{st_: sub[c][sub.predicted_cell_type == st_].median() for st_ in ORD if (sub.predicted_cell_type == st_).sum() > 0}))
display(pd.DataFrame(rows).set_index(["section", "score"]).round(3))
''')
code(r'''
def voids(t, px=25, min_area_mm2=.02):
    x0, y0 = t.x.min(), t.y.min(); gx = ((t.x - x0) / px).astype(int).values; gy = ((t.y - y0) / px).astype(int).values
    occ = np.zeros((gy.max() + 1, gx.max() + 1), bool); occ[gy, gx] = True
    tissue = ndimage.binary_fill_holes(ndimage.binary_closing(occ, structure=np.ones((3, 3)), iterations=4))
    empty = tissue & ~ndimage.binary_dilation(occ, iterations=1); lab, n = ndimage.label(empty)
    sizes = ndimage.sum(empty, lab, range(1, n + 1)) * px * px / 1e6; keep = np.isin(lab, np.where(sizes >= min_area_mm2)[0] + 1)
    dist = ndimage.distance_transform_edt(~keep) * px; return occ, keep, dist[gy, gx], float(sizes[sizes >= min_area_mm2].sum())
rows = []; fig, axs = plt.subplots(2, 3, figsize=(15, 8))
for i, (k, t) in enumerate(xen.items()):
    occ, keep, dvoid, area = voids(t); t["d_void"] = dvoid
    core = t.hypoxia_panel_s.values >= np.quantile(t.hypoxia_panel_s.values, .95); t["d_core"] = cKDTree(t[["x", "y"]].values[core]).query(t[["x", "y"]].values)[0]
    ax = axs[i, 0]; ax.imshow(np.where(keep, 2, occ.astype(int)), cmap=LinearSegmentedColormap.from_list("v", ["#fcfcfb", "#c3c2b7", "#e34948"]), origin="upper", interpolation="nearest")
    ax.axis("off"); ax.set_title(f"{k}: cell-free regions inside the tissue hull (red, ≥ 0.02 mm²; {area:.2f} mm²) - exploratory", fontsize=8)
    m = t[t.predicted_cell_type.isin(ORD)]
    for j, (dc, lab) in enumerate([("d_core", "distance to hypoxia-gene core (µm)"), ("d_void", "distance to cell-free region (µm)")]):
        ax = axs[i, j + 1]; b = np.minimum((m[dc] // 100).astype(int), 15)
        grp = m.predicted_cell_type.astype(str).where(~m.predicted_cell_type.astype(str).isin(DEV[:4]), "dev-like (OPC/NPC/neuronal)"); GORD = ["dev-like (OPC/NPC/neuronal)"] + AC_LIN
        gcol = {"dev-like (OPC/NPC/neuronal)": RAMP[0], **{t_: STCOL[t_] for t_ in AC_LIN}}
        comp = pd.crosstab(b, grp, normalize="index")[[x for x in GORD if x in set(grp)]]
        bottom = np.zeros(len(comp))
        for st_ in comp.columns: ax.bar(comp.index * 100 + 50, comp[st_], bottom=bottom, width=92, color=gcol[st_], label=st_.replace("-like", "") if "dev" not in st_ else st_); bottom += comp[st_].values
        ax.set_xlabel(lab); ax.set_ylabel("share of malignant cells"); ax.set_title(f"{k}: state composition vs {dc}")
        for st_ in ORD:
            g = m[m.predicted_cell_type == st_]
            if len(g) > 100: rows.append(dict(section=k, distance=dc, state=st_, median_um=g[dc].median(), n=len(g)))
    rows.append(dict(section=k, distance="rho(d_void, hypoxia_panel)", state="all cells", median_um=spear(t.d_void, t.hypoxia_panel), n=len(t)))
h_, l_ = axs[0, 1].get_legend_handles_labels(); fig.legend(h_[::-1], l_[::-1], loc="center right", bbox_to_anchor=(1.08, .5), fontsize=7); fig.tight_layout(); savefig(fig, "s8_xenium_layers")
lay = pd.DataFrame(rows); display(lay.pivot_table(index="state", columns=["section", "distance"], values="median_um").reindex(list(ORD) + ["all cells"]).round(2)); lay.to_csv("results/33_xenium_layers.csv", index=False)
''')

md(r'''
## 9. AP-1 vs distance to the hypoxia hotspot: explained by the axis?
Earlier (scripts 22-30): within AC-gliosis-like / AC-progenitor-like / hypoxic nuclei, AP-1 accessibility is higher in nuclei that Tangram places
closer to the hypoxia hotspot. Here: the same Spearman (`rho_d_AP1`, negative = more AP-1 nearer the hotspot) and the partial correlation given
the nucleus' own axis position (RNA only, no spatial input). If the partial is ~0, the "spatial" AP-1 association is the axis (state continuum)
seen through the mapping; Tangram places nuclei from their RNA, so d and the axis are linked by construction.
''')
code(r'''
AP1G = ["FOS", "FOSB", "JUN", "JUNB", "JUND", "FOSL1", "FOSL2", "ATF3"]
def zcol0(v): v = np.asarray(v, float); return (v - np.nanmean(v)) / (np.nanstd(v) + 1e-12)
rows = []
for s in S:
    d = mal(s, states=list(ORD)); refs = [c for c in ["tg_d_hot_progeny", "tg_d_hot", "tg_d_zone"] if c in d and d[c].notna().all()]
    for ref in refs:
        for t in [x for x in ORD if (d.state == x).sum() >= 50]:
            dd = d[d.state == t]; col = "A_AC" if t in AC_LIN else "A_RNA"
            ap1rna = np.nanmean(np.column_stack([zcol0(dd[f"rna_{g}"]) for g in AP1G if f"rna_{g}" in dd]), 1)
            rows.append(dict(sample=s, reference=ref, state=t, n=len(dd), rho_d_AP1=spear(dd[ref], dd["motif_AP-1"]), rho_d_axis=spear(dd[ref], dd[col]), rho_axis_AP1=spear(dd[col], dd["motif_AP-1"]),
                             partial_given_axis=pspear(dd[ref], dd["motif_AP-1"], [dd[col].values]), partial_given_axis_qc=pspear(dd[ref], dd["motif_AP-1"], [dd[col].values] + qc(dd)),
                             partial_given_axis_rna_qc=pspear(dd[ref], dd["motif_AP-1"], [dd[col].values, dd.prog_hif_readout.values, ap1rna] + qc(dd)),
                             rho_d_AP1_relative=spear(dd[ref], dd["motifrel_AP-1"]), rho_d_neutral=spear(dd[ref], dd["motif_neutral"]), rho_d_promGC=spear(dd[ref], dd["motif_promoter GC (SP/KLF/NRF1/YY1)"])))
ap = pd.DataFrame(rows)
sel = ap[ap.state.isin(AC_LIN) & (((ap["sample"] == "at10_4a") & (ap.reference == "tg_d_hot_progeny")) | ((ap["sample"] != "at10_4a") & (ap.reference == "tg_d_hot")))].copy()
for i, r in sel.iterrows():   # spatially realistic null: 300 random compact regions of hotspot size (32_axis_prep.py)
    nl = pd.read_parquet(f"{OUT}/ap1_region_null_{r['sample']}.parquet"); nl = nl[nl.state == r.state]
    if len(nl): sel.loc[i, "p_region_raw"] = (1 + (nl.rho <= r.rho_d_AP1).sum()) / (len(nl) + 1); sel.loc[i, "p_region_partial_axis"] = (1 + (nl.partial_given_axis <= r.partial_given_axis).sum()) / (len(nl) + 1); sel.loc[i, "region_null_sd"] = nl.rho.std()
ap.to_csv("results/33_ap1_given_axis.csv", index=False); sel.to_csv("results/33_ap1_given_axis_regionnull.csv", index=False)
print("hotspot reference: at10_4a = top-10% measured PROGENy Hypoxia (as in scripts 26/30); other samples = top-10% measured HIF-target read-out score")
display(sel.drop(columns=["reference"]).round(3))
fig, axs = plt.subplots(1, 4, figsize=(14, 3), sharey=True)
for ax, s in zip(axs, S):
    g = sel[sel["sample"] == s].set_index("state").reindex([x for x in AC_LIN if x in set(sel[sel["sample"] == s].state)]); x = np.arange(len(g))
    ax.bar(x - .2, g.rho_d_AP1, width=.38, color="#c3c2b7", label="ρ(d, AP-1)"); ax.bar(x + .2, g.partial_given_axis_qc, width=.38, color=SCOL[s], label="partial | axis, QC")
    ax.axhline(0, color=INK2, lw=.8); ax.set_xticks(x); ax.set_xticklabels([t.replace("-like", "") for t in g.index], rotation=30, ha="right"); ax.set_title(s); ax.legend(fontsize=6.5)
axs[0].set_ylabel("Spearman (negative = more AP-1 near hotspot)"); savefig(fig, "s9_ap1_given_axis")
''')

md(r'''
## 10. Comparison with de Jong et al. and Saraswat et al. (scDORI)
Built from the tables above (directions per sample; `+` = higher toward the injury end).
''')
code(r'''
def sgn(v): return "n/a" if not np.isfinite(v) else f"{v:+.2f}"
fr_ = FAMRHO[FAMRHO.axis == "global"].pivot(index="family", columns="sample", values="rho_partial").reindex(columns=S)
fa_ = FAMRHO[FAMRHO.axis == "AC lineage"].pivot(index="family", columns="sample", values="rho_partial").reindex(columns=S)
ot = order_tab.set_index(["axis", "sample"])
rows = [
 ("de Jong", "a dev-like ↔ injury axis is a leading transcriptome component", "; ".join(f"{s}: PC{int(best.loc[s,'PC'])} |ρ| {abs(best.loc[s,'rho_A_RNA']):.2f}" for s in S)),
 ("de Jong", "order AC-prog < AC-gliosis < gliosis < hypoxic (A_AC, Kendall τ)", "; ".join(f"{s}: {ot.loc[('AC lineage', s), 'kendall_tau']:.2f}" for s in S)),
 ("de Jong", "AC-progenitor-like lies between OPC/NPC dev-like and injury on the global axis (not used for training)", "; ".join(f"{s}: τ {ot.loc[('global', s), 'kendall_tau']:.2f}" for s in S)),
 ("de Jong", "zonation: axis rises LE → IT → CT → PNZ → PAN → NEC (measured spots, Kendall τ)", "; ".join(f"{r['sample']}: {r.kendall_tau:+.2f}" for _, r in ivy_tab[ivy_tab.score == "A_RNA"].iterrows())),
 ("scDORI", "AP-1 accessibility rises toward gliosis-hypoxia (global / AC axis)", "; ".join(f"{s}: {sgn(fr_.loc['AP-1', s])} / {sgn(fa_.loc['AP-1', s])}" for s in S)),
 ("scDORI", "NF-kB accessibility rises toward gliosis-hypoxia", "; ".join(f"{s}: {sgn(fr_.loc['NF-kB', s])} / {sgn(fa_.loc['NF-kB', s])}" for s in S)),
 ("scDORI", "CEBP accessibility rises toward gliosis-hypoxia", "; ".join(f"{s}: {sgn(fr_.loc['CEBP', s])} / {sgn(fa_.loc['CEBP', s])}" for s in S)),
 ("scDORI", "HIF/ARNT accessibility rises toward gliosis-hypoxia", "; ".join(f"{s}: {sgn(fr_.loc['HIF/ARNT', s])} / {sgn(fa_.loc['HIF/ARNT', s])}" for s in S)),
 ("scDORI", "SOX accessibility higher at the dev end", "; ".join(f"{s}: {sgn(fr_.loc['SOX', s])} / {sgn(fa_.loc['SOX', s])}" for s in S)),
 ("scDORI", "bHLH (ASCL1/OLIG) accessibility higher at the dev end", "; ".join(f"{s}: {sgn(fr_.loc['bHLH (OLIG/ASCL/NEUROD)', s])} / {sgn(fa_.loc['bHLH (OLIG/ASCL/NEUROD)', s])}" for s in S)),
 ("scDORI", "TCF/LEF (TCF7L2) accessibility higher at the dev end", "; ".join(f"{s}: {sgn(fr_.loc['TCF/LEF', s])} / {sgn(fa_.loc['TCF/LEF', s])}" for s in S)),
 ("scDORI", "priming: TFs accessible but silent in alternative states (68% of TRs)", "; ".join(f"{s}: {frac[s]:.0%}" for s in S if s in frac)),
 ("new here", "NFI / TEAD / RUNX / STAT motifs along the axis (global)", "; ".join(f"{f}: " + "/".join(sgn(fr_.loc[f, s]) for s in S) for f in ["NFI", "TEAD", "RUNX", "STAT"])),
 ("new here", "within-state continuity of AP-1 accessibility (pooled partial ρ, relative accessibility, global / AC)", f"{pooled.loc[('global','relative','AP-1'),'pooled_rho']:+.2f} / {pooled.loc[('AC lineage','relative','AP-1'),'pooled_rho']:+.2f}"),
 ("new here", "AP-1 relative accessibility (global shift removed) rises along the AC axis", "; ".join(f"{s}: {sgn(FAMRHO[(FAMRHO.axis == 'AC lineage') & (FAMRHO['sample'] == s) & (FAMRHO.family == 'AP-1')].rho_partial_rel.squeeze())}" for s in S)),
 ("new here", "NFI relative accessibility falls along the AC axis (astrocyte TFs)", "; ".join(f"{s}: {sgn(FAMRHO[(FAMRHO.axis == 'AC lineage') & (FAMRHO['sample'] == s) & (FAMRHO.family == 'NFI')].rho_partial_rel.squeeze())}" for s in S)),
 ("new here", "AP-1 vs hotspot distance replicates (within state, region-null p; AC-prog / AC-gliosis / hypoxic)", "; ".join(f"{s}: " + ", ".join(f"{r.rho_d_AP1:+.2f} (p {r.p_region_raw:.3f})" for _, r in sel[sel['sample'] == s].iterrows() if r.state != 'Gliosis-like') for s in S)),
 ("new here", "AP-1 vs hotspot distance remains after conditioning on the axis (partial | axis, region-null p)", "; ".join(f"{s}: " + ", ".join(f"{r.partial_given_axis:+.2f} (p {r.p_region_partial_axis:.3f})" for _, r in sel[sel['sample'] == s].iterrows() if r.state != 'Gliosis-like') for s in S)),
 ("new here", "AP-1 motif vs AP-1 RNA timing along the axis (Δt50, global axis)", "; ".join(f"{r['sample']}: {r.dt50:+.2f} [{r.lo:+.2f},{r.hi:+.2f}]" for _, r in tm_[(tm_.axis == "global") & (tm_.pair == "AP-1")].iterrows())),
]
comp = pd.DataFrame(rows, columns=["source", "prediction / claim", "our result (per sample)"]); comp.to_csv("results/33_comparison_papers.csv", index=False)
with pd.option_context("display.max_colwidth", 200): display(comp)
''')

nb = nbf.v4.new_notebook(); nb["cells"] = cells; nb["metadata"]["kernelspec"] = {"name": "python3", "display_name": "Python 3", "language": "python"}
nbf.write(nb, os.path.join(HERE, "33_dev_injury_axis.ipynb")); print("wrote", len(cells), "cells")
