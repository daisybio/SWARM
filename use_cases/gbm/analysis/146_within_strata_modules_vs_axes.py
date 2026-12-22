"""146: SPONGE modules (TCGA-GBM network, at10_4a, 50 shared modules) vs AP-1 motif / hypoxia (PROGENy) / injury A_RNA, A_AC, compared WITHIN cell-state strata
(instead of adjusting for cell2location/Tangram shares). 
Strata = dominant c2l cell state per spot, only strata with >=150 spots (as 112). Inside each stratum ONLY nuisance is removed (intercept, log10 nUMI, tg_malignant_mass; NO composition shares,
NO c2l_malignant_frac, which 110/112 had in their nuisance set); Spearman = Pearson of rank residuals. Per stratum: raw Spearman rho and partial rho. Pooling across strata: Fisher z, weights n-3.
Tables: 6 (dissociated/mapped x aucell/gsva/ssgsea) + consensus (mean of per-table z, as 110). Null = SPIN (500 rotations/reflections about the section centre, nearest spot, >2 pitches dropped, as 110/112):
the RAW target map is spun, then the whole within-stratum procedure (rank, nuisance-regress at the receiving spot's stratum, pool) is repeated; p two-sided empirical (1+#)/(1+500), BH over modules per target.
Module score residuals are computed once per stratum on all stratum spots (not recomputed per spin). Residual composition inside strata remains (as in 112).
Pre-specified: top 10 modules by raw Moran's I (110_module_confounding.csv) + HMGB1; other modules exploratory.
Usage: python 146_within_strata_modules_vs_axes.py   Outputs: results/146_*.csv, results/146_within_strata_modules_vs_axes.log"""
import json, time, numpy as np, pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import rankdata
t0 = time.time(); log = lambda *a: print(f"[{time.time() - t0:5.0f}s]", *a, flush=True)
D = "/path/to/swarm_data/03_job_data"; ST = f"{D}/gbm_sponge_tcga_test"; C = f"{D}/gbm_axis"
NSPIN, MIN_STRATUM = 500, 150
sp = pd.read_parquet(f"{C}/spots_at10_4a.parquet"); n = len(sp); xy = sp[["x", "y"]].values.astype(float)
tabs = {}
for stage in ["dissociated", "mapped"]:
    for sc in ["aucell", "gsva", "ssgsea"]:
        t = pd.read_csv(f"{ST}/{stage}/at10_4a_{stage}_{sc}_sponge_scores.csv", index_col=0); tabs[f"{stage}_{sc}"] = t[sp.index]
common = [g for g in tabs["mapped_aucell"].index if all(g in t.index for t in tabs.values())]; tabs = {k: t.loc[common] for k, t in tabs.items()}
ens = list(common); rawmod = json.load(open(f"{ST}/mapped/at10_4a_mapped_sponge_modules.json")); symmod = json.load(open(f"{ST}/bundle/at10_4a_mapped/extra/modules/at10_4a_mapped_sponge_modules.json"))
fullens = list(rawmod); _k = dict(zip(fullens, symmod)); sym = [_k[e] for e in ens]; m_ = len(ens)
TN = list(tabs); Z = {k: (t.values - t.values.mean(1, keepdims=True)) / t.values.std(1, keepdims=True) for k, t in tabs.items()}; Z["consensus"] = np.mean([Z[k] for k in TN], 0)
NAMES = TN + ["consensus"]; ROWS = np.concatenate([Z[k] for k in NAMES], 0).astype(float)  # (7*m, n)
TARG = {"hypoxia": sp.progeny_hypoxia.values, "AP1_motif": sp["tg_motif_AP-1"].values, "injury_A_RNA": sp.tg_A_RNA.values, "injury_A_AC": sp.tg_A_AC.values}; TARG = {k: np.asarray(v, float) for k, v in TARG.items()}
log("modules", m_, "spots", n, "NaN targets", {k: int(np.isnan(v).sum()) for k, v in TARG.items()}, "NaN scores", int(np.isnan(ROWS).sum()))
nuis = np.c_[np.ones(n), np.log10(sp.nUMI.values + 1), sp.tg_malignant_mass.values].astype(float)
nuis112 = np.c_[nuis, sp.c2l_malignant_frac.values.astype(float)]
c2l_df = sp[[c for c in sp.columns if c.startswith("c2l_") and c not in ("c2l_axis", "c2l_axis_AC", "c2l_malignant_frac", "c2l_injury_frac")]].astype(float)
dom = c2l_df.idxmax(axis=1).values; ss = pd.Series(dom).value_counts(); strata = [s for s in ss.index if ss[s] >= MIN_STRATUM]; log("strata", {s: int(ss[s]) for s in strata})
SI = {s: np.where(dom == s)[0] for s in strata}
def resid(Y, N): return Y - N @ np.linalg.lstsq(N, Y, rcond=None)[0]   # Y (k, p) columns regressed
def cc(A, b):  # rows of A (R,k) vs b (k,)
    A = A - A.mean(1, keepdims=True); b = b - b.mean(); return (A @ b) / (np.sqrt((A ** 2).sum(1)) * np.sqrt((b ** 2).sum()) + 1e-12)
def bh(p): p = np.asarray(p); o = np.argsort(p); q = np.empty(len(p)); q[o] = np.minimum.accumulate((p[o] * len(p) / (np.arange(len(p)) + 1))[::-1])[::-1]; return np.minimum(q, 1)
# per stratum: rank-residualised module rows (partial) and rank rows (raw)
YR, YP = {}, {}
for s, ix in SI.items():
    R = np.apply_along_axis(rankdata, 1, ROWS[:, ix]); YR[s] = R; YP[s] = resid(R.T, nuis[ix]).T
def pooled(tv, jmap=None, mask=None, partial=True):
    """tv: target values (n,); if jmap given, target for spot i is tv[jmap[i]] and spots with ~mask are dropped. Returns pooled rho (7m,), per-stratum dict."""
    zs, ws, per = np.zeros(len(ROWS)), 0.0, {}
    for s, ix in SI.items():
        v = tv[jmap[ix]] if jmap is not None else tv[ix]; ok = np.isfinite(v)
        if mask is not None: ok &= mask[ix]
        if ok.sum() < 30: continue
        t = rankdata(v[ok])
        if partial: t = resid(t[:, None], nuis[ix][ok])[:, 0]; Y = YP[s][:, ok]
        else: Y = YR[s][:, ok]
        r = cc(Y, t); per[s] = r; w = ok.sum() - 3; zs += np.arctanh(np.clip(r, -.999, .999)) * w; ws += w
    return np.tanh(zs / ws), per
tree = cKDTree(xy); pitch = float(np.median(tree.query(xy, k=2)[0][:, 1])); c0 = xy.mean(0); rng = np.random.default_rng(0); SPIN = []
for _ in range(NSPIN):
    th = rng.uniform(0, 2 * np.pi); R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]]); R = R @ np.diag([1, -1]) if rng.random() < .5 else R
    d, j = tree.query((xy - c0) @ R + c0); SPIN.append((j, d <= 2 * pitch))
rows = []; ci = {k: np.arange(i * m_, (i + 1) * m_) for i, k in enumerate(NAMES)}
for tn, tv in TARG.items():
    po, per = pooled(tv); pr, perr = pooled(tv, partial=False)
    nul = np.empty((NSPIN, len(ROWS)))
    for k, (j, mk) in enumerate(SPIN): nul[k] = pooled(tv, j, mk)[0]
    p = (1 + (np.abs(nul) >= np.abs(po)[None]).sum(0)) / (1 + NSPIN)
    # sensitivity: pooled partial rho with the 112/110 nuisance set (incl. c2l_malignant_frac), consensus only
    zs, ws = np.zeros(m_), 0.0
    for s, ix in SI.items():
        ok = np.isfinite(tv[ix]); t = resid(rankdata(tv[ix][ok])[:, None], nuis112[ix][ok])[:, 0]; Y = resid(YR[s][ci["consensus"]][:, ok].T, nuis112[ix][ok]).T; r = cc(Y, t); zs += np.arctanh(np.clip(r, -.999, .999)) * (ok.sum() - 3); ws += ok.sum() - 3
    p112 = np.tanh(zs / ws)
    for i in range(m_):
        r = dict(module=sym[i], target=tn)
        for k in NAMES:
            r[f"pooled_{k}"] = po[ci[k][i]]; r[f"spin_p_{k}"] = p[ci[k][i]]
        r["pooled_raw_consensus"] = pr[ci["consensus"][i]]; r["pooled_partial_consensus_nuis112"] = p112[i]
        for s in strata:
            r[f"rho_{s}"] = perr[s][ci["consensus"][i]]; r[f"partial_{s}"] = per[s][ci["consensus"][i]]
            r[f"partial_aucell_{s}"] = per[s][ci["mapped_aucell"][i]]
        rows.append(r)
    log("done target", tn)
res = pd.DataFrame(rows)
for k in ["consensus", "mapped_aucell", "dissociated_aucell"]: res[f"spin_q_{k}"] = res.groupby("target")[f"spin_p_{k}"].transform(lambda x: pd.Series(bh(x.values), index=x.index))
sgn = np.sign(res[[f"pooled_{k}" for k in TN]].values); res["n_same_sign_as_consensus"] = (sgn == np.sign(res.pooled_consensus.values)[:, None]).sum(1)
res["all6_same_sign"] = res.n_same_sign_as_consensus == 6
res["pass"] = (res.pooled_consensus.abs() >= .2) & (res.n_same_sign_as_consensus >= 5) & (res.spin_q_consensus < .05)
conf = pd.read_csv("results/110_module_confounding.csv").set_index("module"); top10 = list(conf.moran_raw.sort_values(ascending=False).index[:10]); PRE = top10 + ["HMGB1"]
res["prespecified"] = res.module.isin(PRE); res["moran_raw"] = res.module.map(conf.moran_raw)
res.to_csv("results/146_within_strata_modules_vs_axes.csv", index=False)
pd.set_option("display.width", 300); pd.set_option("display.max_columns", 50)
log("pre-specified:", PRE, "missing:", [m for m in PRE if m not in sym])
sc = [f"partial_{s}" for s in strata]
for tn in TARG:
    x = res[(res.target == tn) & res.prespecified].set_index("module").loc[[m for m in PRE if m in sym]]
    log(f"PRE-SPECIFIED {tn} (partial rho per stratum [consensus], pooled consensus, pooled AUCell(mapped), spin q consensus, AUCell, n tables same sign)\n" +
        x[sc + ["pooled_consensus", "pooled_mapped_aucell", "pooled_dissociated_aucell", "spin_p_consensus", "spin_q_consensus", "spin_q_mapped_aucell", "n_same_sign_as_consensus"]].round(3).to_string())
log("strata sizes", {s: int(ss[s]) for s in strata})
for tn in TARG:
    x = res[res.target == tn]; pre = x[x.prespecified]
    log(f"{tn}: PASS (|pooled consensus rho|>=.2, >=5/6 tables same sign, spin q<.05) n={int(x['pass'].sum())}/{len(x)} (pre-specified {int(pre['pass'].sum())}/{len(pre)}); all-6 same sign & |rho|>=.2 n={int((x.all6_same_sign & (x.pooled_consensus.abs() >= .2)).sum())}; "
        f"AUCell(mapped) |pooled|>=.2 & q<.05 n={int(((x.pooled_mapped_aucell.abs() >= .2) & (x.spin_q_mapped_aucell < .05)).sum())}; median |pooled rho| all {x.pooled_consensus.abs().median():.3f}, pre-spec {pre.pooled_consensus.abs().median():.3f}; passers: {list(x.module[x['pass']])}")
    log(f"   median pooled partial rho {x.pooled_consensus.median():+.3f}; sensitivity with 110/112 nuisance (+c2l_malignant_frac): pass-equivalent |rho|>=.2 n={int((x.pooled_partial_consensus_nuis112.abs() >= .2).sum())}; pooled raw (no nuisance) |rho|>=.2 n={int((x.pooled_raw_consensus.abs() >= .2).sum())}")
log("done")
