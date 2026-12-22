#!/usr/bin/env python
"""[59: do the SPONGEdb ceRNA modules/edges carry information beyond cell-type composition and the other layers? 200 random sets per module.]
Expression: measured Visium, dissociated object (log-normalised X) of the SPONGE test bundle; genes detected in >= 1% of spots. Score = mean over the set of per-gene z-scores (the SAME score for modules and random sets, so that the control is fair;
this is not AUCell/GSVA/ssGSEA). Targets (spots, from spots_at10_4a.parquet): hypoxia (PROGENy), hotspot proximity (-d), injury axis tg_A_AC, AP-1 motif, HIF/ARNT motif. Composition = c2l fractions (18) or Tangram mapping fractions (18);
nuisance = log10 nUMI, tg_malignant_mass, c2l_malignant_frac (as 58).
CONTROL  per module 200 random gene sets of the same size (after detection filter) drawn from the 3,964 network genes, each gene replaced by a random network gene from the same decile of mean expression. Empirical two-sided p = (1+#{null >= obs})/(1+200); BH within each statistic over the 94 modules.
A  residual layer: (A1) Moran's I (kNN 6, row-standardised) of the raw score and of the score after regressing out nuisance + composition; (A2) partial Spearman rho(adjusted score, target) for each composition; (A3) within-stratum version: strata = dominant c2l type with >= 150 spots,
   nuisance regressed within the stratum, rho pooled by Fisher z (weights n-3).
B  combination: spatially blocked cross-validation (10 k-means blocks of spot coordinates, leave-one-block-out) of OLS: baseline vs baseline + the set score. Task H: hypoxia ~ nuisance + composition + AP-1 motif + HIF/ARNT motif; task P: AP-1 motif ~ nuisance + composition + hypoxia + HIF/ARNT motif.
   Gain = (SSE_base - SSE_with) / SST pooled over held-out blocks (Frisch-Waugh implementation, identical for modules and random sets).
C  gene/edge level: C1 network genes: partial rho with the targets after nuisance+composition, spin null (500 rotations, as 58), BH over genes; C2 edges (SPONGEdb mscor >= 0.3, 33,016 after removing 3 identical-paralog edges): Pearson r of the composition-residualised expression of the two genes,
   compared with 20 random gene pairs per edge matched on the expression decile of both genes (null); by mscor bin; also the raw (unadjusted) r.
Outputs: results/59_*.csv, results/59_sponge_residual_layer.log, figures/sponge/s20_sponge_residual_at10_4a.png. Run: python 59_sponge_residual_layer.py"""
import os, json, time, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sps
from scipy.spatial import cKDTree
from scipy.stats import rankdata
from scipy.cluster.vq import kmeans2
t0 = time.time(); log = lambda *a: print(f"[{time.time() - t0:5.0f}s]", *a, flush=True)
D = "/path/to/swarm_data/03_job_data"; ST = f"{D}/gbm_sponge_test"; C = f"{D}/gbm_axis"; M52 = f"{D}/gbm_axis_module"
RAW = "/path/to/swarm_data/01_raw_data/human_brain_glioblastoma/spongedb_lgg_idhwt"
NRAND, NSPIN, MIN_DET, MIN_STRATUM, NB_BLOCK, NPAIR = 200, 500, 0.01, 150, 10, 20
rng = np.random.default_rng(0); os.makedirs("figures/sponge", exist_ok=True)
sp = pd.read_parquet(f"{C}/spots_at10_4a.parquet"); n = len(sp); xy = sp[["x", "y"]].values.astype(float)
TARG = {"hypoxia": sp.progeny_hypoxia.values, "hotspot_proximity": -sp.d_hot_progeny.values, "injury_A_AC": sp.tg_A_AC.values, "AP1_motif": sp["tg_motif_AP-1"].values, "HIF_motif": sp["tg_motif_HIF/ARNT"].values}
TARG = {k: np.asarray(v, float) for k, v in TARG.items()}; TN = list(TARG)
nuis = np.c_[np.ones(n), np.log10(sp.nUMI.values + 1), sp.tg_malignant_mass.values, sp.c2l_malignant_frac.values].astype(float)
c2l_df = sp[[c for c in sp.columns if c.startswith("c2l_") and c not in ("c2l_axis", "c2l_axis_AC", "c2l_malignant_frac", "c2l_injury_frac")]].astype(float); c2l = c2l_df.div(c2l_df.sum(axis=1), axis=0).fillna(0).values
mp = ad.read_h5ad(f"{M52}/mapping_at10_4a_prefixed.h5ad"); Xm = mp.X.toarray() if hasattr(mp.X, "toarray") else np.asarray(mp.X); assert (mp.var_names.astype(str) == sp.index.astype(str)).all()
lab = pd.Categorical(mp.obs.annotation_coarse.astype(str).values); tgc = np.stack([Xm[lab.codes == k].sum(0) for k in range(len(lab.categories))], 1); tgc = tgc / np.maximum(tgc.sum(1, keepdims=True), 1e-12); del Xm, mp
COMP = {"c2l": np.c_[nuis, c2l], "tangram": np.c_[nuis, tgc]}; PINV = {k: np.linalg.pinv(v) for k, v in COMP.items()}; PN = np.linalg.pinv(nuis)
res_ = lambda Y, Zc, P: Y - Zc @ (P @ Y)
# ---- expression and sets
rawmod = json.load(open(f"{ST}/dissociated/at10_4a_dissociated_sponge_modules.json")); symmod = json.load(open(f"{ST}/bundle/at10_4a_dissociated/extra/modules/at10_4a_dissociated_sponge_modules.json")); ens = list(rawmod); sym = dict(zip(ens, symmod)); assert len(symmod) == len(ens)
net = pd.read_csv(f"{RAW}/spongedb_lgg_idhwt_networkAnalysis.csv").set_index("gene"); edges = pd.read_csv(f"{RAW}/spongedb_lgg_idhwt_interactionNetwork.csv", usecols=["geneA", "geneB", "mscor"])
edges = edges[(edges.mscor >= 0.3) & (edges.mscor < 1.5)].reset_index(drop=True); log("edges (mscor>=0.3, paralog edges dropped)", len(edges), "network genes", len(net))
A = ad.read_h5ad(f"{ST}/bundle/at10_4a_dissociated/at10_4a_dissociated_swarm_tool.h5ad"); assert (A.obs_names == sp.index).all()
e2i = {}
for i, e in enumerate(A.var["ensembl_id"].astype(str).values): e2i.setdefault(e, i)
poolg = [g for g in net.index if g in e2i]; Xp = A.X[:, [e2i[g] for g in poolg]]; Xp = Xp.toarray() if sps.issparse(Xp) else np.asarray(Xp); Xp = Xp.astype(np.float32)
det = (Xp > 0).mean(0) >= MIN_DET; poolg = [g for g, d in zip(poolg, det) if d]; Xp = Xp[:, det]; mexp = Xp.mean(0); gi = {g: i for i, g in enumerate(poolg)}
Zx = ((Xp - mexp) / (Xp.std(0) + 1e-6)).astype(np.float32); del A
bins = np.digitize(mexp, np.quantile(mexp, np.linspace(0, 1, 11)[1:-1])); log("pool genes (network, detected)", len(poolg), "of", len(net))
byb = {b: np.where(bins == b)[0] for b in range(10)}
mods = {}; 
for e in ens:
    idx = [gi[g] for g in rawmod[e] if g in gi]; mods[e] = np.array(idx)
log("module sizes after detection filter: median", int(np.median([len(v) for v in mods.values()])), "min", min(len(v) for v in mods.values()))
# random sets: columns = 94 modules (col 0..93) then 94*200 random sets
cols = [mods[e] for e in ens]; owner = list(range(len(ens)))
for k, e in enumerate(ens):
    for _ in range(NRAND):
        cols.append(np.array([rng.choice(byb[bins[i]]) for i in mods[e]])); owner.append(k)
owner = np.array(owner); isrand = np.r_[np.zeros(len(ens), bool), np.ones(len(cols) - len(ens), bool)]
G = sps.lil_matrix((len(poolg), len(cols)), dtype=np.float32)
for j, ix in enumerate(cols):
    for i in ix: G[i, j] += 1.0 / len(ix)
G = G.tocsc(); log("sets", len(cols))
# ---- kNN, strata, blocks
tree = cKDTree(xy); pitch = float(np.median(tree.query(xy, k=2)[0][:, 1])); Wk = tree.query(xy, k=7)[1][:, 1:]
def moran(M): Z_ = M - M.mean(0); return (Z_ * Z_[Wk].mean(1)).sum(0) / (Z_ ** 2).sum(0)
dom = c2l_df.values.argmax(1); strata = [np.where(dom == k)[0] for k in range(c2l_df.shape[1])]; strata = [(c2l_df.columns[k][4:], s) for k, s in enumerate(strata) if len(s) >= MIN_STRATUM]; log("strata", [(a, len(b)) for a, b in strata])
blk = kmeans2(xy, NB_BLOCK, minit="++", seed=1)[1]
def colcorr(R, t): R = R - R.mean(0); t = t - t.mean(); return (t @ R) / (np.sqrt((R ** 2).sum(0)) * np.sqrt((t ** 2).sum()) + 1e-12)
rk_t = {k: rankdata(v) for k, v in TARG.items()}
tres = {(cn, k): res_(rk_t[k][:, None], COMP[cn], PINV[cn])[:, 0] for cn in COMP for k in TN}
def fz(r, w): z = np.arctanh(np.clip(r, -.999, .999)); return np.tanh((z * w[:, None]).sum(0) / w.sum()) if r.ndim == 2 else None
# ---- B baselines
def base_design(task, cn): return np.c_[COMP[cn], sp.progeny_hypoxia.values if task == "P" else TARG["AP1_motif"], TARG["HIF_motif"]] if False else None
def design(task, cn):
    if task == "H": return np.c_[COMP[cn], TARG["AP1_motif"], TARG["HIF_motif"]], TARG["hypoxia"]
    return np.c_[COMP[cn], TARG["hypoxia"], TARG["HIF_motif"]], TARG["AP1_motif"]
def gain(M, task, cn):
    Zb, y = design(task, cn); Zb = (Zb - np.r_[0, Zb[:, 1:].mean(0)] ) if False else Zb; sse_b = 0.0; sse_w = np.zeros(M.shape[1]); sst = ((y - y.mean()) ** 2).sum(); sse_b = 0.0
    for b in range(NB_BLOCK):
        te = blk == b; tr = ~te; Zt, Ze = Zb[tr], Zb[te]; P = np.linalg.pinv(Zt); bb = P @ y[tr]; yr = y[tr] - Zt @ bb; base_te = y[te] - Ze @ bb
        Gm = P @ M[tr]; Xr = M[tr] - Zt @ Gm; Xe = M[te] - Ze @ Gm; beta = (yr @ Xr) / ((Xr ** 2).sum(0) + 1e-9)
        sse_b += (base_te ** 2).sum(); sse_w += ((base_te[:, None] - Xe * beta) ** 2).sum(0)
    return (sse_b - sse_w) / sst
# ---- compute statistics in chunks
CH = 4000; out = {}
def put(name, v, sl):
    out.setdefault(name, np.zeros(len(cols), np.float32))[sl] = v
for s0 in range(0, len(cols), CH):
    sl = slice(s0, min(s0 + CH, len(cols))); M = (Zx @ G[:, sl]).astype(np.float32); M = (M - M.mean(0)) / (M.std(0) + 1e-9)
    put("moran_raw", moran(M), sl)
    Rk = np.apply_along_axis(rankdata, 0, M).astype(np.float32)
    for cn in COMP:
        put(f"moran_resid_{cn}", moran(res_(M, COMP[cn], PINV[cn])), sl); Rr = res_(Rk, COMP[cn], PINV[cn])
        for k in TN: put(f"rho_{cn}_{k}", colcorr(Rr, tres[(cn, k)]), sl)
        for task in ["H", "P"]: put(f"gain_{task}_{cn}", gain(M, task, cn), sl)
    for k in TN:  # strata-pooled (nuisance within stratum)
        rs, ws = [], []
        for nm, s in strata:
            Rs = np.apply_along_axis(rankdata, 0, M[s]).astype(np.float32); Zs = nuis[s]; Rs = Rs - Zs @ (np.linalg.pinv(Zs) @ Rs); ts = rankdata(TARG[k][s]); ts = ts - Zs @ (np.linalg.pinv(Zs) @ ts)
            rs.append(colcorr(Rs, ts)); ws.append(len(s) - 3)
        put(f"rho_strata_{k}", fz(np.stack(rs, 1) if False else np.array(rs).T, np.array(ws, float)) if False else np.tanh((np.arctanh(np.clip(np.array(rs), -.999, .999)) * np.array(ws, float)[:, None]).sum(0) / sum(ws)), sl)
    log("chunk", s0, "of", len(cols))
st = pd.DataFrame(out); st["owner"] = owner; st["is_random"] = isrand; st.to_csv("results/59_set_statistics_all.csv.gz", index=False, float_format="%.5g")
# ---- empirical p vs matched random sets
def bh(p): p = np.asarray(p); o = np.argsort(p); q = np.empty(len(p)); q[o] = np.minimum.accumulate((p[o] * len(p) / (np.arange(len(p)) + 1))[::-1])[::-1]; return np.minimum(q, 1)
rows = []; STATS = [c for c in out]
for k in range(len(ens)):
    r = {"module": sym[ens[k]], "ensembl": ens[k], "n_genes_scored": len(mods[ens[k]])}; nul = st[(st.owner == k) & st.is_random]
    for c in STATS:
        v = st.loc[k, c]; x = nul[c].values; two = c.startswith("rho_")
        cmp = np.abs(x) >= abs(v) if two else x >= v; r[c] = v; r[c + "_null_mean"] = x.mean(); r[c + "_p"] = (1 + cmp.sum()) / (1 + len(x))
    rows.append(r)
mt = pd.DataFrame(rows)
for c in STATS: mt[c + "_q"] = bh(mt[c + "_p"].values)
mt.to_csv("results/59_module_vs_random.csv", index=False)
summ = pd.DataFrame([dict(stat=c, median_module=mt[c].median(), median_random=st[st.is_random][c].median(), n_q05=int((mt[c + "_q"] < .05).sum()), n_p05=int((mt[c + "_p"] < .05).sum()), expected_p05=0.05 * len(mt)) for c in STATS]); summ.to_csv("results/59_summary_vs_random.csv", index=False)
log("SUMMARY (modules vs matched random sets; effect = median):\n" + summ.round(3).to_string(index=False))
for c in ["gain_H_c2l", "gain_P_c2l", "rho_c2l_hypoxia", "rho_c2l_AP1_motif", "moran_resid_c2l"]:
    t = mt.sort_values(c + "_p").head(6)[["module", c, c + "_null_mean", c + "_p", c + "_q"]]; log(f"top by {c}:\n" + t.round(4).to_string(index=False))
# ---- C1 genes
GP = len(poolg); Zg = Zx; Rk_g = np.apply_along_axis(rankdata, 0, Zg).astype(np.float32)
SPIN = []
for _ in range(NSPIN):
    th = rng.uniform(0, 2 * np.pi); R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]]); R = R @ np.diag([1, -1]) if rng.random() < .5 else R
    d, j = tree.query((xy - xy.mean(0)) @ R + xy.mean(0)); SPIN.append((j, d <= 2 * pitch))
genes = pd.DataFrame({"gene": poolg, "degree": net.degree.reindex(poolg).values, "mean_expr": mexp}); symg = {}
for cn in COMP:
    Rg = res_(Rk_g, COMP[cn], PINV[cn])
    for k in TN:
        obs = colcorr(Rg, tres[(cn, k)]); nul = np.empty((GP, NSPIN))
        for s_, (j, m) in enumerate(SPIN): nul[:, s_] = colcorr(Rg[m], tres[(cn, k)][j][m])
        p = (1 + (np.abs(nul) >= np.abs(obs)[:, None]).sum(1)) / (1 + NSPIN); genes[f"rho_{cn}_{k}"] = obs; genes[f"q_{cn}_{k}"] = bh(p)
    log("C1", cn)
A2 = ad.read_h5ad(f"{ST}/bundle/at10_4a_dissociated/at10_4a_dissociated_swarm_tool.h5ad", backed="r"); e2s = dict(zip(A2.var["ensembl_id"].astype(str), A2.var["symbol"].astype(str))); genes["symbol"] = [e2s.get(g, g) for g in genes.gene]; genes.to_csv("results/59_gene_screen.csv", index=False)
both = {k: (genes[f"q_c2l_{k}"] < .05) & (genes[f"q_tangram_{k}"] < .05) & (np.sign(genes[f"rho_c2l_{k}"]) == np.sign(genes[f"rho_tangram_{k}"])) & (genes[[f"rho_c2l_{k}", f"rho_tangram_{k}"]].abs().min(axis=1) >= .2) for k in TN}
for k in TN:
    t = genes[both[k]].assign(m=genes[[f"rho_c2l_{k}", f"rho_tangram_{k}"]].abs().min(axis=1)).sort_values("m", ascending=False).head(12)
    log(f"C1 {k}: genes with q<.05 in both compositions and |rho|>=0.2: {int(both[k].sum())} of {GP}; top: " + ", ".join(f"{r.symbol}({r.rho_c2l_hypoxia if False else r[f'rho_c2l_{k}']:+.2f}/{r[f'rho_tangram_{k}']:+.2f},deg {r.degree:.0f})" for _, r in t.iterrows()))
# ---- C2 edges
ea = edges.geneA.map(gi); eb = edges.geneB.map(gi); ok = ea.notna() & eb.notna(); ed = edges[ok].reset_index(drop=True); ia = ea[ok].astype(int).values; ib = eb[ok].astype(int).values; log("edges with both genes detected", len(ed))
def pairr(R, a, b): R = R - R.mean(0); nr = np.sqrt((R ** 2).sum(0)) + 1e-9; return np.array([(R[:, x] * R[:, y]).sum() / (nr[x] * nr[y]) for x, y in zip(a, b)]) if len(a) < 5 else ((R[:, a] * R[:, b]).sum(0) / (nr[a] * nr[b]))
na = np.array([rng.choice(byb[bins[i]], NPAIR) for i in ia]); nb_ = np.array([rng.choice(byb[bins[i]], NPAIR) for i in ib])
rowsE = []
for nm, R in [("raw", Zx), ("resid_nuisance", res_(Zx, nuis, PN)), ("resid_c2l", res_(Zx, COMP["c2l"], PINV["c2l"])), ("resid_tangram", res_(Zx, COMP["tangram"], PINV["tangram"]))]:
    r_e = pairr(R, ia, ib); r_n = np.concatenate([pairr(R, na[:, j], nb_[:, j]) for j in range(NPAIR)]); thr = np.percentile(r_n, 95); ed[f"r_{nm}"] = r_e
    for lo, hi in [(0.3, 0.4), (0.4, 0.5), (0.5, 1.5), (0.3, 1.5)]:
        m = ((ed.mscor >= lo) & (ed.mscor < hi)).values; rowsE.append(dict(layer=nm, mscor_bin=f"{lo}-{min(hi, 1.0)}", n_edges=int(m.sum()), median_r_edges=np.median(r_e[m]), median_r_null=np.median(r_n), frac_edges_above_null95=float((r_e[m] > thr).mean()), expected=0.05, frac_edges_pos=float((r_e[m] > 0).mean()), frac_null_pos=float((r_n > 0).mean())))
Es = pd.DataFrame(rowsE); Es.to_csv("results/59_edge_coupling_summary.csv", index=False); ed.to_csv("results/59_edge_coupling_per_edge.csv.gz", index=False, float_format="%.4g"); log("C2 edges:\n" + Es.round(3).to_string(index=False))
# ---- figure
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 6.5, "axes.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False})
mm = 1 / 25.4; fig, ax = plt.subplots(1, 3, figsize=(183 * mm, 62 * mm)); rnd = st[st.is_random]
for a, c, t in [(ax[0], "moran_resid_c2l", "a  Residual spatial structure"), (ax[1], "gain_H_c2l", "b  Gain for hypoxia (blocked CV)")]:
    a.hist(rnd[c], bins=60, color="#BBB", density=True, label="random sets"); a.hist(mt[c], bins=30, color="#B2182B", alpha=.7, density=True, label="SPONGE modules"); a.set_xlabel(c.replace("_", " ")); a.set_title(t, loc="left", fontsize=7.5, fontweight="bold"); a.legend(frameon=False, fontsize=5.5)
e = Es[(Es.mscor_bin == "0.3-1.0")]; xx = np.arange(len(e)); ax[2].bar(xx, e.frac_edges_above_null95, color="#5E3C99"); ax[2].axhline(.05, c="k", lw=.5); ax[2].set_xticks(xx); ax[2].set_xticklabels(e.layer, rotation=30, ha="right"); ax[2].set_ylabel("Edges above null 95th pct"); ax[2].set_title("c  Edge coupling", loc="left", fontsize=7.5, fontweight="bold")
fig.tight_layout(); fig.savefig("figures/sponge/s20_sponge_residual_at10_4a.png", dpi=300, bbox_inches="tight", facecolor="white"); log("figure written")
