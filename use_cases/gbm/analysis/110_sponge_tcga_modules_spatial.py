#!/usr/bin/env python
"""[110: ceRNA modules of the TCGA-GBM SPONGE network vs hypoxia / injury axis / AP-1 / HIF in at10_4a. ]
Scores: 3 methods (AUCell, GSVA, ssGSEA) x 2 stages (dissociated, mapped) = 6 tables (modules x spots). Consensus score per module = mean over the 6 tables of the per-table z-score (no table chosen).
STEP 2  Spearman rho(consensus, target) for targets: progeny_hypoxia, tg_A_AC, tg_A_RNA (injury axes, mapped), d_hot_progeny (distance to PROGENy hypoxia hotspot; sign: rho with -d reported as 'hotspot proximity'),
        tg_motif_AP-1, tg_motif_HIF/ARNT, prog_hif_readout. Versions: raw; partial given nuisance [log nUMI, tg_malignant_mass, c2l_malignant_frac]; partial given nuisance + c2l composition (18 types, fractions);
        partial given nuisance + Tangram composition (18 coarse types, mapping-mass fractions). Partial = Pearson of rank residuals. Null = SPIN test (500 random rotations/reflections of the target map about the section centre,
        value taken from the nearest spot of the pulled-back position, spots whose pulled-back position is > 2 pitches from any spot dropped for that spin; adjusted versions spin the residualised target); p two-sided empirical (1+#)/(1+500), BH over the modules per target and version.
        Per-table rho (raw) is stored to show agreement across scoring methods.
STEP 3  Cell-type confounding: R^2 of consensus ~ c2l composition and ~ Tangram composition (+ nuisance), Moran's I (kNN k=6 row-standardised graph) of the raw score and of the residual after each composition.
        Pre-specified SURVIVOR for a target: raw spin q<0.05 AND both composition-adjusted versions keep the sign with |partial rho| >= 0.20 and spin q<0.05.
STEP 4  AP-1 / HIF genes in the network (degree, betweenness, PageRank percentile), their modules, enrichment of the sets in modules positively/negatively associated with hypoxia (hypergeometric, background = all module member genes).
STEP 5  Gradient profiles of the (up to 5) modules with best adjusted evidence (survivors first, else top |adjusted rho| flagged as non-survivor) against distance to the hotspot (6 equal-count bins, 300 random compact regions as null band, as 50b) and along tg_A_AC (5 bins).
Outputs: results/110_*.csv/.log, figures/sponge/s20_sponge_tcga_modules_at10_4a.png. Run: python 110_sponge_tcga_modules_spatial.py"""
import os, json, time, numpy as np, pandas as pd, anndata as ad
from scipy.spatial import cKDTree
from scipy.stats import rankdata, hypergeom
t0 = time.time(); log = lambda *a: print(f"[{time.time() - t0:5.0f}s]", *a, flush=True)
D = "/path/to/swarm_data/03_job_data"; ST = f"{D}/gbm_sponge_tcga_test"; C = f"{D}/gbm_axis"; M52 = f"{D}/gbm_axis_module"
RAW = "/path/to/swarm_data/01_raw_data/human_brain_glioblastoma/sponge_tcga_gbm"
NSPIN, NREG, NB_H, NB_A = 500, 300, 6, 5
os.makedirs("figures/sponge", exist_ok=True)
sp = pd.read_parquet(f"{C}/spots_at10_4a.parquet"); n = len(sp); xy = sp[["x", "y"]].values.astype(float)
# ---- scores, consensus
tabs = {}
for stage in ["dissociated", "mapped"]:
    for sc in ["aucell", "gsva", "ssgsea"]:
        t = pd.read_csv(f"{ST}/{stage}/at10_4a_{stage}_{sc}_sponge_scores.csv", index_col=0); assert (t.columns == sp.index).all() or set(t.columns) == set(sp.index); tabs[f"{stage}_{sc}"] = t[sp.index]
common = [g for g in tabs["mapped_aucell"].index if all(g in t.index for t in tabs.values())]; print("modules in all 6 tables (dissociated tables have a different row order and 1 different module):", len(common), "of", len(tabs["mapped_aucell"]), flush=True)
tabs = {k: t.loc[common] for k, t in tabs.items()}
ens = list(tabs["mapped_aucell"].index); assert all(list(t.index) == ens for t in tabs.values())
rawmod = json.load(open(f"{ST}/mapped/at10_4a_mapped_sponge_modules.json")); symmod = json.load(open(f"{ST}/bundle/at10_4a_mapped/extra/modules/at10_4a_mapped_sponge_modules.json"))
fullens = list(rawmod); assert len(symmod) == len(fullens); _k = dict(zip(fullens, symmod)); symmod = {_k[e]: symmod[_k[e]] for e in ens}; rawmod = {e: rawmod[e] for e in ens}  # restrict to the modules present in all 6 tables, mapped order
assert list(rawmod) == ens and len(symmod) == len(ens) and all(len(rawmod[e]) == len(symmod[s]) for e, s in zip(ens, symmod))
sym = dict(zip(ens, symmod)); e2s = {}
for e, s in zip(ens, symmod): e2s.update(dict(zip(rawmod[e], symmod[s])))
Z = {k: ((t.values - t.values.mean(1, keepdims=True)) / t.values.std(1, keepdims=True)) for k, t in tabs.items()}; cons = np.mean(list(Z.values()), 0)  # modules x spots
log("modules", len(ens), "spots", n, "consensus", cons.shape)
# ---- targets, covariates, compositions
TARG = {"hypoxia (PROGENy)": sp.progeny_hypoxia.values, "injury axis A_AC (mapped)": sp.tg_A_AC.values, "injury axis A_RNA (mapped)": sp.tg_A_RNA.values, "hotspot proximity (-distance)": -sp.d_hot_progeny.values,
        "AP-1 motif (mapped)": sp["tg_motif_AP-1"].values, "HIF/ARNT motif (mapped)": sp["tg_motif_HIF/ARNT"].values, "HIF readout genes": sp.prog_hif_readout.values}
TARG = {k: v.astype(float) for k, v in TARG.items()}; log("NaN in targets:", {k: int(np.isnan(v).sum()) for k, v in TARG.items()})
nuis = np.c_[np.ones(n), np.log10(sp.nUMI.values + 1), sp.tg_malignant_mass.values, sp.c2l_malignant_frac.values].astype(float)
c2l = sp[[c for c in sp.columns if c.startswith("c2l_") and c not in ("c2l_axis", "c2l_axis_AC", "c2l_malignant_frac", "c2l_injury_frac")]].astype(float); c2l = c2l.div(c2l.sum(1), axis=0).fillna(0).values
mp = ad.read_h5ad(f"{M52}/mapping_at10_4a_prefixed.h5ad"); X = mp.X.toarray() if hasattr(mp.X, "toarray") else np.asarray(mp.X); assert (mp.var_names.astype(str) == sp.index.astype(str)).all()
lab = pd.Categorical(mp.obs.annotation_coarse.astype(str).values); tgc = np.stack([X[lab.codes == k].sum(0) for k in range(len(lab.categories))], 1); tgc = tgc / np.maximum(tgc.sum(1, keepdims=True), 1e-12); del X, mp
log("c2l comp", c2l.shape, "tangram comp", tgc.shape, list(lab.categories))
COV = {"raw": None, "adj_nuis_c2l": np.c_[nuis, c2l], "adj_nuis_tangram": np.c_[nuis, tgc]}
def resid(Y, Zc):  # Y: (m, n); regress rows on Zc (n, p)
    return Y - (Zc @ (np.linalg.pinv(Zc) @ Y.T)).T
rk = lambda Y: np.apply_along_axis(rankdata, -1, Y)
def corr_rows(A, b):  # A (m, k) rows, b (k,) -> Pearson per row
    A = A - A.mean(1, keepdims=True); b = b - b.mean(); return (A @ b) / (np.sqrt((A ** 2).sum(1)) * np.sqrt((b ** 2).sum()) + 1e-12)
# ---- spin neighbour indices
tree = cKDTree(xy); pitch = float(np.median(tree.query(xy, k=2)[0][:, 1])); c0 = xy.mean(0); rng = np.random.default_rng(0)
SPIN = []
for _ in range(NSPIN):
    th = rng.uniform(0, 2 * np.pi); R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
    if rng.random() < .5: R = R @ np.diag([1, -1])
    d, j = tree.query((xy - c0) @ R + c0); SPIN.append((j, d <= 2 * pitch))
log("pitch", round(pitch, 2), "mean kept fraction per spin", round(float(np.mean([m.mean() for _, m in SPIN])), 3))
def bh(p):
    p = np.asarray(p); o = np.argsort(p); q = np.empty(len(p)); q[o] = np.minimum.accumulate((p[o] * len(p) / (np.arange(len(p)) + 1))[::-1])[::-1]; return np.minimum(q, 1)
# ---- Step 2
Rcons = rk(cons); res_rows = []; store = {}
for ver, Zc in COV.items():
    Mr = Rcons if Zc is None else resid(Rcons, Zc)
    for tn, tv in TARG.items():
        ok = np.isfinite(tv); tr = np.where(ok, rankdata(np.where(ok, tv, np.nanmedian(tv))), 0.0)
        if Zc is not None: tr = resid(tr[None, :], Zc)[0]
        obs = corr_rows(Mr[:, ok], tr[ok]); nul = np.empty((len(ens), NSPIN))
        for s_, (j, m) in enumerate(SPIN):
            mm = m & ok & ok[j]; nul[:, s_] = corr_rows(Mr[:, mm], tr[j][mm]) if mm.sum() > 200 else np.nan
        p = (1 + (np.abs(nul) >= np.abs(obs)[:, None]).sum(1)) / (1 + np.isfinite(nul).sum(1)); q = bh(p); store[(ver, tn)] = (obs, q)
        for i, e in enumerate(ens): res_rows.append(dict(module=sym[e], ensembl=e, version=ver, target=tn, rho=obs[i], spin_p=p[i], spin_q=q[i]))
    log("step2 done", ver)
res = pd.DataFrame(res_rows); res.to_csv("results/110_module_target_rho.csv", index=False)
# per-table agreement (raw)
pt = []
for tn, tv in TARG.items():
    ok = np.isfinite(tv); tr = rankdata(tv[ok])
    rr = np.stack([corr_rows(rk(Z[k][:, ok]), tr) for k in Z], 1); pt.append(pd.DataFrame(rr, index=[sym[e] for e in ens], columns=list(Z)).assign(target=tn))
pt = pd.concat(pt); pt["n_same_sign_as_consensus"] = [int((np.sign(r[list(Z)]) == np.sign(store[("raw", r.target)][0][ens.index([e for e in ens if sym[e] == i][0])])).sum()) for i, r in pt.iterrows()]; pt.to_csv("results/110_module_target_rho_per_table.csv")
# ---- Step 3
Wk = tree.query(xy, k=7)[1][:, 1:]
def moran(v): z = v - v.mean(); return float(n * (z * z[Wk].mean(1)).sum() / ((z ** 2).sum() * n))
rows = []
for i, e in enumerate(ens):
    y = cons[i]; r = {"module": sym[e], "ensembl": e, "n_genes": len(rawmod[e]), "moran_raw": moran(y)}
    for ver, Zc in COV.items():
        if Zc is None: continue
        res_ = resid(y[None, :], Zc)[0]; r[f"R2_{ver}"] = 1 - res_.var() / y.var(); r[f"moran_resid_{ver}"] = moran(res_)
    rows.append(r)
conf = pd.DataFrame(rows);
conf.to_csv("results/110_module_confounding.csv", index=False); log("step3: median R2 c2l", conf.R2_adj_nuis_c2l.median().round(3), "tangram", conf.R2_adj_nuis_tangram.median().round(3), "; median Moran raw/resid c2l/resid tangram", conf.moran_raw.median().round(3), conf.moran_resid_adj_nuis_c2l.median().round(3), conf.moran_resid_adj_nuis_tangram.median().round(3))
surv = {}
for tn in TARG:
    ro, qo = store[("raw", tn)]; rc, qc = store[("adj_nuis_c2l", tn)]; rt, qt = store[("adj_nuis_tangram", tn)]
    s = (qo < .05) & (qc < .05) & (qt < .05) & (np.sign(rc) == np.sign(ro)) & (np.sign(rt) == np.sign(ro)) & (np.abs(rc) >= .2) & (np.abs(rt) >= .2); surv[tn] = [sym[e] for e, k in zip(ens, s) if k]
    log(f"SURVIVORS {tn}: raw q<.05 n={(qo < .05).sum()}; c2l-adj q<.05 n={(qc < .05).sum()}; tangram-adj n={(qt < .05).sum()}; survive n={int(s.sum())}: {surv[tn][:15]}")
wide = res.pivot_table(index="module", columns=["target", "version"], values="rho"); wide.to_csv("results/110_module_target_rho_wide.csv")
# ---- Step 4
V = ad.read_h5ad(f"{ST}/bundle/at10_4a_mapped/at10_4a_mapped_swarm_tool.h5ad", backed="r").var; s2e = {}
for e, s in zip(V["ensembl_id"].astype(str), V["symbol"].astype(str)): s2e.setdefault(s, e)  # var index is lower-cased; the symbol column is not
na_ = pd.read_csv(f"{RAW}/sponge_tcga_gbm_networkAnalysis.csv").set_index("gene"); pr = na_.rank(pct=True)
SETS = {"AP-1": "FOS FOSB FOSL1 FOSL2 JUN JUNB JUND ATF3 BATF".split(), "HIF TF": "HIF1A EPAS1 ARNT".split(), "HIF target": "CA9 VEGFA BNIP3 BNIP3L SLC2A1 LDHA PGK1 ENO1 ADM NDRG1 EGLN3 HK2".split()}
allmem = set(g for e in ens for g in rawmod[e]) | set(ens)
mods_of = {}
for e in ens:
    for g in [e] + rawmod[e]: mods_of.setdefault(g, []).append(sym[e])
rows = []
for sn, gl in SETS.items():
    for g in gl:
        e = s2e.get(g); inn = e in na_.index if e else False
        rows.append(dict(set=sn, gene=g, ensembl=e, in_network=inn, degree=na_.degree.get(e) if inn else None, degree_pct=pr.degree.get(e) if inn else None, betw_pct=pr.betweenness.get(e) if inn else None, pagerank_pct=pr.page_rank.get(e) if inn else None,
                         in_modules=";".join(mods_of.get(e, [])), is_hub_of=sym.get(e)))
g4 = pd.DataFrame(rows); g4.to_csv("results/110_ap1_hif_genes_in_network.csv", index=False); log("step4 genes:\n" + g4.drop(columns=["ensembl"]).to_string(index=False))
enr = []
for tn in ["hypoxia (PROGENy)", "injury axis A_AC (mapped)", "AP-1 motif (mapped)"]:
    for ver in ["raw", "adj_nuis_c2l"]:
        rho, q = store[(ver, tn)]
        for dirn, sel in [("positive", (q < .05) & (rho > 0)), ("negative", (q < .05) & (rho < 0))]:
            selm = [e for e, k in zip(ens, sel) if k]; mem = set(g for e in selm for g in [e] + rawmod[e])
            for sn, gl in SETS.items():
                es = {s2e[g] for g in gl if g in s2e and s2e[g] in allmem}; k = len(es & mem)
                enr.append(dict(target=tn, version=ver, direction=dirn, n_modules=len(selm), set=sn, set_genes_in_modules=len(es), in_assoc_modules=k, expected=len(es) * len(mem) / max(len(allmem), 1), p_hyper=hypergeom.sf(k - 1, len(allmem), len(es), len(mem)) if len(es) else np.nan))
enr = pd.DataFrame(enr); enr.to_csv("results/110_ap1_hif_module_enrichment.csv", index=False); log("step4 enrichment (rows with >=1 gene in assoc. modules):\n" + enr[enr.in_assoc_modules > 0].round(3).to_string(index=False))
# ---- Step 5
cand = []; tn = "hypoxia (PROGENy)"
if surv[tn]: cand += [(m, "survivor") for m in surv[tn]]
rc, rt = store[("adj_nuis_c2l", tn)][0], store[("adj_nuis_tangram", tn)][0]; ro = store[("raw", tn)][0]; ordr = np.argsort(-np.minimum(np.abs(rc), np.abs(rt)) * (np.sign(rc) == np.sign(rt)) * (np.sign(rc) == np.sign(ro)))
for i in ordr:
    if len(cand) >= 5: break
    if sym[ens[i]] not in [c[0] for c in cand]: cand.append((sym[ens[i]], "not survivor: best adjusted evidence"))
cand = cand[:5]; log("step 5 modules:", cand)
hot = sp.hot_progeny.values.astype(bool); nh = int(hot.sum()); dh = sp.d_hot_progeny.values.astype(float); ax = sp.tg_A_AC.values.astype(float)
Dn = np.zeros((n, NREG), np.float32); cents = np.random.default_rng(0).choice(n, NREG, replace=False)
for k, c_ in enumerate(cents): m = np.zeros(n, bool); m[tree.query(xy[c_], k=nh)[1]] = True; Dn[:, k] = cKDTree(xy[m]).query(xy)[0] / pitch
def prof(v, x, nb):
    o = np.argsort(x, kind="stable"); return np.array([v[b].mean() for b in np.array_split(o, nb)]) - v.mean()
prow = []; PR = {}
for m, why in cand:
    y = cons[[sym[e] for e in ens].index(m)]; yy = np.where(np.isfinite(y), y, 0); obs = prof(yy, dh, NB_H); nulls = np.array([prof(yy, Dn[:, k], NB_H) for k in range(NREG)]); lo, hi = np.percentile(nulls, [5, 95], 0); pa = prof(yy, np.nan_to_num(ax), NB_A)
    PR[m] = (obs, lo, hi, pa, why)
    for b in range(NB_H): prow.append(dict(module=m, why=why, panel="hotspot_distance_bin_near_to_far", bin=b, mean_z_centred=obs[b], null_lo=lo[b], null_hi=hi[b]))
    for b in range(NB_A): prow.append(dict(module=m, why=why, panel="injury_axis_bin_low_to_high", bin=b, mean_z_centred=pa[b], null_lo=np.nan, null_hi=np.nan))
pd.DataFrame(prow).to_csv("results/110_module_gradient_profiles.csv", index=False)
# ---- figure
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 6.5, "axes.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False})
mm = 1 / 25.4; fig = plt.figure(figsize=(183 * mm, 120 * mm)); gs = fig.add_gridspec(2, 6, hspace=0.55, wspace=1.1)
a = fig.add_subplot(gs[0, 0:2]); a.scatter(conf.moran_raw, conf.R2_adj_nuis_c2l, s=5, c="#555", lw=0, label="c2l composition"); a.scatter(conf.moran_raw, conf.R2_adj_nuis_tangram, s=5, c="#E08214", lw=0, label="Tangram composition")
a.set_xlabel("Moran's I of module score"); a.set_ylabel("R² explained by composition\n+ nuisance"); a.legend(frameon=False, fontsize=5.5); a.set_title("a  Structure vs composition", loc="left", fontsize=7.5, fontweight="bold")
a = fig.add_subplot(gs[0, 2:4]); ro, qo = store[("raw", "hypoxia (PROGENy)")]; rc, qc = store[("adj_nuis_c2l", "hypoxia (PROGENy)")]; rt, qt = store[("adj_nuis_tangram", "hypoxia (PROGENy)")]
a.scatter(ro, rc, s=5, c="#555", lw=0, label="adj. c2l"); a.scatter(ro, rt, s=5, c="#E08214", lw=0, label="adj. Tangram"); a.plot([-1, 1], [-1, 1], "k", lw=.4); a.axhline(0, c="k", lw=.4); a.axvline(0, c="k", lw=.4)
a.set_xlabel("ρ with hypoxia, raw"); a.set_ylabel("ρ with hypoxia, adjusted"); a.legend(frameon=False, fontsize=5.5); a.set_title("b  Hypoxia: raw vs adjusted", loc="left", fontsize=7.5, fontweight="bold")
a = fig.add_subplot(gs[0, 4:6]); tn2 = [t for t in TARG]; sv = [len(surv[t]) for t in tn2]; a.barh(range(len(tn2)), sv, color="#5E3C99"); a.set_yticks(range(len(tn2))); a.set_yticklabels(tn2, fontsize=5.3); a.invert_yaxis(); a.set_xlabel("Modules surviving composition adjustment"); a.set_title("c  Survivors per target", loc="left", fontsize=7.5, fontweight="bold")
for k, (m, (obs, lo, hi, pa, why)) in enumerate(list(PR.items())[:3]):
    a = fig.add_subplot(gs[1, 2 * k:2 * k + 2]); x = np.arange(NB_H); a.fill_between(x, lo, hi, color="#CCC", label="random regions 5-95%"); a.plot(x, obs, "o-", c="#B2182B", ms=3, lw=1, label="module"); a.axhline(0, c="k", lw=.4)
    a.set_xlabel("Distance to hotspot (near → far, bins)"); a.set_ylabel("Mean z (centred)"); a.set_title(f"{'def'[k]}  {m}" + ("" if why == "survivor" else " (not a survivor)"), loc="left", fontsize=7.2, fontweight="bold")
    if k == 0: a.legend(frameon=False, fontsize=5.3)
fig.savefig("figures/sponge/s20_sponge_tcga_modules_at10_4a.png", dpi=300, bbox_inches="tight", facecolor="white"); log("figure written")
