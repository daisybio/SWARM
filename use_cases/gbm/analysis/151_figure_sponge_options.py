#!/usr/bin/env python
"""[151: SPONGE module panels of the GBM use case; option A is Fig. S2]
  A  within-state gradient of the 50 module scores: pooled within-strata rho (consensus of 6 tables) per module vs AP-1 accessibility, injury axis (RNA) and hypoxia, coloured by family; filled = pass rule (|rho|>=0.2, same sign in >=5/6 tables, spin q<0.05) (results/146_within_strata_modules_vs_axes.csv, family from 113_module_families.csv)
  B  control ladder per module: raw -> adjusted for cell2location -> adjusted for Tangram -> within strata (110_module_target_rho.csv, 146 csv); lines = family medians
  D  bulk TCGA-GBM (198 tumours, Agilent array): family-1 score vs miR-181d-5p, coloured by Verhaak subtype, regression line per subtype (loading as in 141; family-1 score = mean per-gene z of the family-1 genes)
Outputs: figures/paper_draft/fig_sponge_option_{A,B,D}.{png,pdf}; numbers printed to results/151_figure_sponge_options.log
Run (login node, light): OMP_NUM_THREADS=2 python -I 151_figure_sponge_options.py | tee results/151_figure_sponge_options.log"""
import os, json, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
A_ = os.path.dirname(os.path.abspath(__file__)); R = f"{A_}/results"; OUT = f"{A_}/figures/paper_draft"; os.makedirs(OUT, exist_ok=True)
MM = 25.4; W, H = 90 / MM, 62 / MM
plt.rcParams.update({"font.family": ["Liberation Sans", "Arial", "DejaVu Sans"], "font.size": 6, "axes.labelsize": 6, "xtick.labelsize": 5.5, "ytick.labelsize": 5.5, "axes.linewidth": 0.5,
                     "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2, "ytick.major.size": 2, "legend.fontsize": 5.5, "pdf.fonttype": 42, "ps.fonttype": 42,
                     "axes.spines.top": False, "axes.spines.right": False})
F1C, F2C, F3C = "#B2182B", "#2166AC", "#888888"           # family colours as in the s22 figure (red / blue / grey singleton)
FC = {1: F1C, 2: F2C, 3: F3C}
rng = np.random.default_rng(151)
fam = pd.read_csv(f"{R}/113_module_families.csv"); fam = fam.set_index(fam.columns[0])["family"]
w = pd.read_csv(f"{R}/146_within_strata_modules_vs_axes.csv"); w["family"] = w.module.map(fam)
T = {"AP1_motif": "AP-1 accessibility", "injury_A_RNA": "injury axis (RNA)", "hypoxia": "hypoxia (PROGENy)"}
_a = w[w.target == "AP1_motif"]; n1, n2 = (_a.family == 1).sum(), (_a.family == 2).sum()   # modules in the 50-module spot set (family 1 has 14 in bulk, 13 here)

def save(fig, name):
    fig.savefig(f"{OUT}/{name}.png", dpi=300, bbox_inches="tight"); fig.savefig(f"{OUT}/{name}.pdf", bbox_inches="tight"); plt.close(fig)

# ---------------- A
fig, ax = plt.subplots(figsize=(W, H))
for ti, (tk, tl) in enumerate(T.items()):
    g = w[w.target == tk]
    for f, off in ((1, -0.19), (2, 0.19), (3, 0.0)):
        h = g[g.family == f]
        if h.empty: continue
        x = ti + off + rng.uniform(-0.09, 0.09, len(h)); y = h.pooled_consensus.values; ps = h["pass"].values.astype(bool)
        ax.scatter(x[ps], y[ps], s=9, color=FC[f], edgecolor="none", zorder=3); ax.scatter(x[~ps], y[~ps], s=9, facecolor="white", edgecolor=FC[f], linewidth=0.6, zorder=3)
        if f != 3: ax.hlines(np.median(y), ti + off - 0.16, ti + off + 0.16, color="black", linewidth=1.0, zorder=4)
        if f != 3: ax.text(ti + off, -0.52 if f == 2 else 0.43, f"{ps.sum()}/{len(h)}", ha="center", va="center", fontsize=5.5, color=FC[f])
ax.axhline(0, color="black", linewidth=0.5, zorder=1); ax.set_xticks(range(3)); ax.set_xticklabels(list(T.values())); ax.set_xlim(-0.6, 2.6); ax.set_ylim(-0.58, 0.5)
ax.set_ylabel("pooled within-state ρ (module score vs. target)")
ax.scatter([], [], s=9, color=F1C, label=f"family 1, mesenchymal/AP-1-like ({n1})"); ax.scatter([], [], s=9, color=F2C, label=f"family 2, neuronal-like ({n2})")
ax.scatter([], [], s=9, facecolor="white", edgecolor="black", linewidth=0.6, label="did not pass rule"); ax.legend(frameon=False, loc="upper right", bbox_to_anchor=(1.0, 1.12), handletextpad=0.2, borderaxespad=0)
ax.text(0.0, -0.18, "numbers = modules passing |ρ|≥0.2, same sign in ≥5/6 score tables, spin q<0.05; bars = family medians", transform=ax.transAxes, fontsize=5, va="top")
save(fig, "fig_sponge_option_A")
print("A  pass counts per target and family:", {(tk, int(f)): f"{int(h['pass'].sum())}/{len(h)}" for tk in T for f, h in w[w.target == tk].groupby("family")})
print("A  medians:", {(tk, int(f)): round(h.pooled_consensus.median(), 2) for tk in T for f, h in w[w.target == tk].groupby("family")})

# ---------------- B
d = pd.read_csv(f"{R}/110_module_target_rho.csv"); VN = {"raw": "raw", "adj_nuis_c2l": "adj. c2l", "adj_nuis_tangram": "adj. Tangram"}
TN = {"AP1_motif": "AP-1 motif (mapped)", "injury_A_RNA": "injury axis A_RNA (mapped)", "hypoxia": "hypoxia (PROGENy)"}
fig, axs = plt.subplots(1, 3, figsize=(W, H * 0.8), sharey=True); stages = list(VN.values()) + ["within strata"]
for ax, (tk, tl) in zip(axs, T.items()):
    s = d[d.target == TN[tk]].assign(stage=lambda x: x.version.map(VN)).dropna(subset=["stage"]).pivot(index="module", columns="stage", values="rho")
    s["within strata"] = w[w.target == tk].set_index("module").pooled_consensus; s["family"] = s.index.map(fam)
    for f in (1, 2):
        h = s[s.family == f]
        for i, st in enumerate(stages): ax.scatter(i + (-0.12 if f == 1 else 0.12) + rng.uniform(-0.06, 0.06, len(h)), h[st], s=3, color=FC[f], alpha=0.55, edgecolor="none")
        ax.plot([i + (-0.12 if f == 1 else 0.12) for i in range(4)], [h[st].median() for st in stages], color=FC[f], linewidth=1.2, marker="o", markersize=2.5, zorder=4)
    ax.axhline(0, color="black", linewidth=0.5); ax.set_xticks(range(4)); ax.set_xticklabels(stages, rotation=40, ha="right"); ax.set_title(tl, fontsize=6)
    print("B ", tk, {st: (round(s[s.family == 1][st].median(), 2), round(s[s.family == 2][st].median(), 2)) for st in stages}, "(median family 1, family 2)")
axs[0].set_ylabel("ρ module score vs. target"); fig.tight_layout(w_pad=0.4); save(fig, "fig_sponge_option_B")

# ---------------- D
RAW = "/path/to/swarm_data/01_raw_data/human_brain_glioblastoma"; CB = f"{RAW}/tcga_gbm_cbioportal"; ST = "/path/to/swarm_data/03_job_data/gbm_sponge_tcga_test"
mods = json.load(open(f"{ST}/bundle/at10_4a_mapped/extra/modules/at10_4a_mapped_sponge_modules.json")); mods = {k: sorted(set([k] + v)) for k, v in mods.items()}
F1 = sorted({g for m in fam.index[fam == 1] for g in mods[m]})
g = pd.read_csv(f"{CB}/pub_mrna_agilent.txt", sep="\t", low_memory=False); g = g[g.Hugo_Symbol.notna() & (g.Hugo_Symbol != "")].groupby("Hugo_Symbol").mean(numeric_only=True); g = g.loc[g.notna().all(axis=1)]; E = g.T
m = pd.read_csv(f"{CB}/pub_data_mirna.txt", sep="\t"); m = m[m.Hugo_Symbol.str.startswith("hsa-", na=False)].set_index("Hugo_Symbol"); m = m.loc[m.notna().all(axis=1)]
s_ = [c for c in E.index if c in m.columns]; E = E.loc[s_]; M = m[s_].T
cv = pd.read_csv(f"{R}/104_sponge_tcga_gbm/mirna_name_conversion.csv"); cmap = dict(zip(cv.array_name, cv.v22_name)); M.columns = [cmap.get(c, c) for c in M.columns]; M = M.loc[:, ~M.columns.duplicated()]
Z = (E - E.mean()) / E.std(); f1 = Z[[x for x in F1 if x in Z.columns]].mean(axis=1)
cm = pd.read_csv(f"{RAW}/tcga_gbm_xena/legacy/GBM_clinicalMatrix", sep="\t", usecols=["sampleID", "GeneExp_Subtype"]).drop_duplicates("sampleID").set_index("sampleID").GeneExp_Subtype
sub = pd.Series([cm.get(x[:15], np.nan) for x in E.index], index=E.index)
SC = {"Mesenchymal": "#D55E00", "Proneural": "#0072B2", "Classical": "#009E73", "Neural": "#CC79A7"}
mi = "hsa-miR-181d-5p"; x, y = f1.values, M[mi].values
fig, ax = plt.subplots(figsize=(W, H)); rs, ws = [], []
for k, c in SC.items():
    i = (sub == k).values
    ax.scatter(x[i], y[i], s=6, color=c, alpha=0.75, edgecolor="none", label=f"{k} (n={i.sum()})")
    b = np.polyfit(x[i], y[i], 1); xx = np.linspace(x[i].min(), x[i].max(), 20); ax.plot(xx, np.polyval(b, xx), color=c, linewidth=1.2)
    rs.append(np.arctanh(spearmanr(x[i], y[i])[0])); ws.append(i.sum() - 3)
ok = sub.notna().values; b = np.polyfit(x[ok], y[ok], 1); xx = np.linspace(x.min(), x.max(), 20); ax.plot(xx, np.polyval(b, xx), color="black", linestyle="--", linewidth=0.8)
ov = spearmanr(x, y)[0]; pooled = np.tanh(np.average(rs, weights=ws))
ax.text(0.03, 0.04, f"all tumours ρ = {ov:.2f}\nwithin-subtype pooled ρ = {pooled:.2f}", transform=ax.transAxes, fontsize=5.5, va="bottom")
ax.set_xlabel("family-1 score (mean z of family-1 genes)"); ax.set_ylabel("miR-181d-5p expression (array, log)"); ax.legend(frameon=False, loc="upper right", handletextpad=0.1, markerscale=1.2)
save(fig, "fig_sponge_option_D"); print(f"D  {mi}: overall rho {ov:.3f}; within-subtype pooled rho {pooled:.3f}; subtype n", sub.value_counts().to_dict())

print("done")
