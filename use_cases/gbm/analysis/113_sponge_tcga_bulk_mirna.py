"""113: TCGA-GBM SPONGE network (51 modules, mapped stage, symbols) -- bulk side.
Data: cBioPortal gbm_tcga_pub Agilent mRNA (198 paired tumours, the same 198 SPONGE was run on), Agilent miRNA array, Xena GDC survival/clinical (patient id = first 12 characters).
Module score in bulk = mean over member genes (hub + members, genes with data) of the per-gene z-score across the 198 tumours.
1  module families: average-linkage clustering of the module-module Spearman matrix of bulk scores (distance 1 - rho, cut at 0.7 = rho 0.3).
2  expression subtype axes (simple marker-gene scores, NOT the Verhaak classifier): mesenchymal, proneural, classical, neuronal(normal brain); Spearman with module scores.
3  survival: Cox PH (statsmodels PHReg) per module score (z), univariate and adjusted for age; BH over modules; log-rank-free, effect = HR per 1 SD.
4  miRNA layer: prior = canonical_mir_gene_candidates.tsv rows with source mirtarbase/targetscan (as in 104); per module x miRNA: hypergeometric enrichment of the miRNA's prior targets among module genes
   (background = genes of the SPONGE input universe that are in the prior) and Spearman(miRNA expression, module score) over the 198 tumours. ceRNA expectation: enrichment > 0 AND negative correlation (miRNA high -> module genes repressed).
   Array miRNA names (miRBase v16) -> v22 via results/104_sponge_tcga_gbm/mirna_name_conversion.csv (written by 104).
Usage: 113_sponge_tcga_bulk_mirna.py     Log: results/113_sponge_tcga_bulk_mirna.log; outputs results/113_*.csv"""
import os, json, gzip, time
import numpy as np, pandas as pd
from scipy.stats import spearmanr, hypergeom
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
import statsmodels.api as sm

t0 = time.time(); log = lambda *a: print(f"[{time.time() - t0:5.0f}s]", *a, flush=True)
RAW = "/path/to/swarm_data/01_raw_data/human_brain_glioblastoma"; CB = f"{RAW}/tcga_gbm_cbioportal"; XE = f"{RAW}/tcga_gbm_xena"
ST = "/path/to/swarm_data/03_job_data/gbm_sponge_tcga_test"
PRIOR = "/path/to/SWARM/canonical_mir_gene_candidates.tsv"
A = os.path.dirname(os.path.abspath(__file__)); R = f"{A}/results"
mods = json.load(open(f"{ST}/bundle/at10_4a_mapped/extra/modules/at10_4a_mapped_sponge_modules.json")); mods = {k: [k] + [g for g in v if g != k] for k, v in mods.items()}
log("modules", len(mods), "genes", len({g for v in mods.values() for g in v}))

# ---- expression
g = pd.read_csv(f"{CB}/pub_mrna_agilent.txt", sep="\t", low_memory=False); g = g[g.Hugo_Symbol.notna() & (g.Hugo_Symbol != "")]
g = g.groupby("Hugo_Symbol").mean(numeric_only=True); g = g.loc[g.notna().all(axis=1)]; E = g.T  # samples x genes
m = pd.read_csv(f"{CB}/pub_data_mirna.txt", sep="\t"); m = m[m.Hugo_Symbol.str.startswith("hsa-", na=False)].set_index("Hugo_Symbol"); m = m.loc[m.notna().all(axis=1)]
s = [c for c in E.index if c in m.columns]; E = E.loc[s]; M = m[s].T; log("paired tumours", len(s), "genes", E.shape[1], "miRNAs", M.shape[1])
cv = pd.read_csv(f"{R}/104_sponge_tcga_gbm/mirna_name_conversion.csv"); cmap = dict(zip(cv.array_name, cv.v22_name)); M.columns = [cmap.get(c, c) for c in M.columns]; M = M.loc[:, ~M.columns.duplicated()]
Z = (E - E.mean()) / E.std(); pat = pd.Series([c[:12] for c in E.index], index=E.index)
S = pd.DataFrame({k: Z[[x for x in v if x in Z.columns]].mean(axis=1) for k, v in mods.items()}); log("module scores", S.shape, "median genes with data per module", int(np.median([sum(x in Z.columns for x in v) for v in mods.values()])))

# ---- 1 families
rho = pd.DataFrame(spearmanr(S.values)[0], index=S.columns, columns=S.columns); d = 1 - rho.values; np.fill_diagonal(d, 0)
lk = linkage(squareform((d + d.T) / 2, checks=False), "average"); fam = fcluster(lk, 0.7, "distance")
fa = pd.DataFrame({"module": S.columns, "family": fam, "n_genes": [len(mods[k]) for k in S.columns]})
fa["members"] = [";".join(mods[k][:8]) for k in fa.module]; fa.to_csv(f"{R}/113_module_families.csv", index=False); rho.to_csv(f"{R}/113_module_bulk_corr.csv")
log("families (distance 0.7):", fa.family.value_counts().to_dict()); [log(f" family {f}:", ", ".join(x.module for x in fa[fa.family == f].itertuples())) for f in sorted(fa.family.unique()) if (fa.family == f).sum() >= 2]

# ---- 2 subtype axes (marker lists, simple)
SIG = {"mesenchymal": "CHI3L1 CD44 VIM SERPINE1 TGFBI LGALS3 ANXA1 TIMP1 FN1 CEBPB STAT3 TNC S100A11 COL1A1 LOX".split(),
       "proneural": "OLIG2 DLL3 ASCL1 SOX2 NKX2-2 OLIG1 PDGFRA SOX10 TCF12 NCAM1 BCAN".split(),
       "classical": "EGFR NES NOTCH3 JAG1 SOX9 AKT2 FGFR3 PTPRZ1 GABRA1 CCND2".split(),
       "neuronal_normal_brain": "SYT1 SNAP25 GABRA1 SLC12A5 STMN2 NEFL NEFM RBFOX3 SYN1 GAD1".split(),
       "hypoxia_Buffa": "CA9 VEGFA SLC2A1 LDHA PGK1 BNIP3 ADM NDRG1 ENO1 PFKP".split(), "AP1": "FOS FOSB FOSL1 FOSL2 JUN JUNB JUND ATF3".split()}
sg = pd.DataFrame({k: Z[[x for x in v if x in Z.columns]].mean(axis=1) for k, v in SIG.items()}); log("signature genes with data:", {k: sum(x in Z.columns for x in v) for k, v in SIG.items()})
cs = pd.DataFrame({k: [spearmanr(S[mm], sg[k])[0] for mm in S.columns] for k in SIG}, index=S.columns); cs.insert(0, "family", fa.family.values); cs.round(3).to_csv(f"{R}/113_module_vs_signatures.csv")
log("module vs signature (Spearman), top |rho| per signature:\n" + "\n".join(f" {k}: " + ", ".join(f"{i}({cs.loc[i, k]:+.2f})" for i in cs[k].abs().sort_values(ascending=False).index[:6]) for k in SIG))
log("signature-signature:\n" + sg.corr(method="spearman").round(2).to_string())

# ---- 3 survival
sv = pd.read_csv(f"{XE}/TCGA-GBM.survival.tsv.gz", sep="\t"); sv["pat"] = sv["_PATIENT"]; sv = sv.sort_values("OS.time").drop_duplicates("pat").set_index("pat")
cl = pd.read_csv(f"{XE}/TCGA-GBM.clinical.tsv.gz", sep="\t", low_memory=False); agecol = [c for c in cl.columns if "age_at" in c.lower()][:3]; log("age columns:", agecol)
cl["pat"] = cl.get("cases.submitter_id", cl.iloc[:, 0]).astype(str).str[:12]; age = pd.to_numeric(cl.drop_duplicates("pat").set_index("pat")[agecol[0]], errors="coerce") if agecol else pd.Series(dtype=float)
D = pd.DataFrame({"pat": pat.values}, index=E.index); D = D.join(sv[["OS", "OS.time"]], on="pat").join(age.rename("age"), on="pat"); ok = D["OS.time"].notna() & D.OS.notna(); log("tumours with survival:", int(ok.sum()), "events", int(D.OS[ok].sum()), "with age", int(D.age[ok].notna().sum()))
rows = []
for k in list(S.columns) + list(SIG):
    x = (S[k] if k in S else sg[k]); x = (x - x.mean()) / x.std()
    for adj in ("uni", "age"):
        X = pd.DataFrame({"x": x[ok]});
        if adj == "age": X["age"] = D.age[ok]; X = X.loc[X.age.notna()]
        mod = sm.PHReg(D["OS.time"][X.index].values, X.values, status=D.OS[X.index].values.astype(int)).fit(disp=0)
        rows.append(dict(item=k, kind="module" if k in S else "signature", adj=adj, n=len(X), HR_per_SD=float(np.exp(mod.params[0])), p=float(mod.pvalues[0])))
sv_ = pd.DataFrame(rows)
def bh(p): p = np.asarray(p); o = np.argsort(p); q = np.empty(len(p)); q[o] = np.minimum.accumulate((p[o] * len(p) / (np.arange(len(p)) + 1))[::-1])[::-1]; return np.minimum(q, 1)
for adj in ("uni", "age"):
    i = (sv_.kind == "module") & (sv_.adj == adj); sv_.loc[i, "q_bh"] = bh(sv_.loc[i, "p"].values)
sv_.to_csv(f"{R}/113_module_survival.csv", index=False); log("survival, modules with p<0.05 (adj):\n" + sv_[(sv_.p < .05)].sort_values(["adj", "p"]).round(4).to_string(index=False)); log("signatures:\n" + sv_[sv_.kind == "signature"].round(4).to_string(index=False))

# ---- 4 miRNA layer
pr = pd.read_csv(PRIOR, sep="\t", usecols=["target_symbol", "mirna", "sources"]); pr = pr[pr.sources.str.contains("mirtarbase|targetscan")]
uni = set(E.columns) & set(pr.target_symbol); mirs = [c for c in M.columns if c in set(pr.mirna)]; log("prior pairs", len(pr), "universe genes", len(uni), "miRNAs on array with prior targets", len(mirs))
tg = {mi: set(pr.target_symbol[pr.mirna == mi]) & uni for mi in mirs}
mr = pd.DataFrame({k: [spearmanr(M[mi], S[k])[0] for mi in mirs] for k in S.columns}, index=mirs)  # miRNAs x modules
rows = []
for k, v in mods.items():
    mem = set(v) & uni
    for mi in mirs:
        a = len(tg[mi] & mem)
        if a == 0: continue
        rows.append(dict(module=k, mirna=mi, n_targets_in_module=a, module_size=len(mem), mirna_targets=len(tg[mi]), p_enrich=hypergeom.sf(a - 1, len(uni), len(tg[mi]), len(mem)), rho_expr=mr.loc[mi, k]))
mt = pd.DataFrame(rows); mt["q_enrich"] = bh(mt.p_enrich.values); mt.sort_values("p_enrich").to_csv(f"{R}/113_module_mirna.csv", index=False)
cand = mt[(mt.q_enrich < .05) & (mt.rho_expr < -0.2)].sort_values("p_enrich"); log(f"module-miRNA pairs with enrichment q<.05: {(mt.q_enrich < .05).sum()}; of those with rho<-0.2 (miRNA high, module low): {len(cand)}"); log(cand.head(40).round(4).to_string(index=False))
# literature miRNAs
LIT = ["hsa-miR-181a-5p", "hsa-miR-181b-5p", "hsa-miR-181c-5p", "hsa-miR-181d-5p", "hsa-miR-10b-5p", "hsa-miR-21-5p", "hsa-miR-34a-5p", "hsa-miR-29a-3p", "hsa-miR-29b-3p", "hsa-miR-29c-3p", "hsa-miR-124-3p", "hsa-miR-128-3p", "hsa-miR-221-3p", "hsa-miR-222-3p", "hsa-miR-137", "hsa-miR-7-5p", "hsa-miR-200a-3p", "hsa-miR-200b-3p", "hsa-miR-218-5p", "hsa-miR-17-5p", "hsa-miR-93-5p", "hsa-miR-155-5p", "hsa-miR-210-3p"]
lr = []
for mi in LIT:
    if mi not in M.columns: lr.append(dict(mirna=mi, on_array=False)); continue
    sub = mt[mt.mirna == mi]; ex = pd.Series({k: mr.loc[mi, k] for k in S.columns}) if mi in mr.index else pd.Series(dtype=float)
    lr.append(dict(mirna=mi, on_array=True, prior_targets=len(tg.get(mi, [])), modules_enriched_q05=int((sub.q_enrich < .05).sum()), best_module=sub.sort_values("p_enrich").module.iloc[0] if len(sub) else "", best_q=sub.q_enrich.min() if len(sub) else np.nan,
                   rho_with_mesenchymal=spearmanr(M[mi], sg.mesenchymal)[0], rho_with_proneural=spearmanr(M[mi], sg.proneural)[0], median_rho_all_modules=ex.median() if len(ex) else np.nan,
                   HR_expr=np.nan))
    X = pd.DataFrame({"x": (M[mi] - M[mi].mean()) / M[mi].std()})[ok]; mod = sm.PHReg(D["OS.time"][X.index].values, X.values, status=D.OS[X.index].values.astype(int)).fit(disp=0); lr[-1]["HR_expr"] = float(np.exp(mod.params[0])); lr[-1]["p_surv"] = float(mod.pvalues[0])
lr = pd.DataFrame(lr); lr.to_csv(f"{R}/113_mirna_literature.csv", index=False); log("literature miRNAs:\n" + lr.round(3).to_string(index=False))
# miRNA expression vs signatures (all miRNAs) -> which miRNAs track the mesenchymal axis
ms = pd.DataFrame({mi: [spearmanr(M[mi], sg[k])[0] for k in ("mesenchymal", "proneural", "classical", "neuronal_normal_brain")] for mi in M.columns}, index=["mesenchymal", "proneural", "classical", "neuronal"]).T
ms.round(3).to_csv(f"{R}/113_mirna_vs_signatures.csv"); log("miRNAs most positively/negatively correlated with the mesenchymal score:\n" + ms.mesenchymal.sort_values().iloc[list(range(8)) + list(range(-8, 0))].round(2).to_string())
log("done")
