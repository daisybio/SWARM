#!/usr/bin/env python
"""[44: AP-1 and STAT3 accessibility of malignant nuclei toward myeloid-rich vs hypoxic regions, each beyond the other]
Purpose: do AP-1 and STAT3 motif accessibility of malignant nuclei rise toward myeloid-rich regions beyond hypoxia, and toward hypoxia beyond
  myeloid-rich regions?
Provenance: Hara et al. 2021 (Cancer Cell): macrophage-derived oncostatin M drives malignant cells into mesenchymal-like (injury) states via STAT3;
  JUN depletion did not affect those genes. Haley et al. 2024 (Sci Adv): myeloid cells concentrate in hypoxic niches. Our finding (26/30/33e):
  AP-1 accessibility of malignant nuclei rises toward the hypoxia hotspot within cell states in at10_4a. Machinery reused from 33e (regions,
  expected distance, rank-residual partial, region null) and 41 (own-motif z of a single TF, QC covariates).
Inputs (= 33e): caches of 32_axis_prep.py in 03_job_data/gbm_axis (nuclei_<s>, chromvar_<s>, spots_<s>.parquet, motif_tf.csv); measured
  PROGENy (03_job_data/gbm_measured_scores/<s>/<s>_measured_pathway_activity_score_mlm.csv.gz, script 15); Tangram stock mapping M (work dirs of 32/33e).
Regions per sample (spots):
  H_hyp = measured PROGENy Hypoxia (MLM t) >= Q0.9 over all spots (numpy quantile, >=), exactly as 33e (at10_4a: checked against cached hot_progeny)
  H_mye = cell2location myeloid share >= Q0.9; share = c2l_Myeloid / sum of the spot's c2l abundance columns (derived columns c2l_axis, c2l_axis_AC,
          c2l_malignant_frac, c2l_injury_frac excluded; c2l_Undefined is an abundance and stays in the denominator, as in c2l_malignant_frac of 32)
  d_i(R) = sum_s M_is d(s, R), d in spot pitches (= 33e)
Readouts per malignant nucleus: AP-1 family score (motif_AP-1 of the cache, = 33e); STAT3 = mean chromVAR z of the JASPAR motifs whose TF name is
  exactly STAT3 (z over the sample's malignant nuclei, as 41); neutral family (motif_neutral of the cache) = negative control.
Tests per sample x state (>= 50 nuclei, Proliferative excluded; primary = AC-progenitor-like, AC-gliosis-like, Hypoxic, as 33e) x readout:
  (a) partial Spearman(readout, d_mye | d_hyp, QC)        (b) partial Spearman(readout, d_hyp | d_mye, QC)
  partial = Pearson of rank residuals on [1, rank(other distance), rank(QC covariates)] (rank-residual code of 33e); negative = higher nearer R.
  QC covariates = qc() of notebook 33 / script 41: log1p ATAC fragments, log1p RNA counts, FRiP, promoter ratio, nucleosome ratio, TSS fraction,
  TSS enrichment; non-finite -> median, constant ones dropped (in these objects FRiP, promoter/nucleosome ratio and TSS enrichment are constant 0).
  Note: 33e's own partial was on the axis (A_AC / A_RNA), not on QC; here QC covariates are used, so the axis is not a covariate here.
  Region null: the tested region is replaced by 300 random compact regions with as many spots (nearest spots to a random centre, centres
  numpy default_rng(0), = 33e), the other region is kept (covariates unchanged); p = (1 + #{null <= observed}) / (n_null + 1), one-sided.
Collinearity first: Jaccard(H_mye, H_hyp) on spots; Spearman(d_mye, d_hyp) over all malignant nuclei of the cache; > 0.8 -> not separable there.
Pre-specified reading (fixed before running): "myeloid effect" in a sample = (a) negative with region p < 0.05 in >= 2 of the 3 primary states;
  "hypoxia effect beyond myeloid" = the same for (b); the neutral control should show neither. at11_1a (almost no injury nuclei): descriptive only.
Run: python 44_myeloid_vs_hypoxia_ap1_stat3.py -> results/44_myeloid_vs_hypoxia_ap1_stat3.{log,csv}, figures/axis/s15_myeloid_vs_hypoxia.png"""
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.spatial import cKDTree
from scipy.stats import rankdata, spearmanr

D = "/path/to/swarm_data"; C = f"{D}/03_job_data/gbm_axis"; MS = f"{D}/03_job_data/gbm_measured_scores"
W = "/path/to/nextflow_work/"
MAP = {"at10_4a": "64/e5e40b48760e496290e3c8185a32e5", "at10_2a": "17/4a6b8303c8ccffbf1475de00d3c64a",
       "at3_3c": "39/3a80572b8d665ef32421add68940ec", "at11_1a": "ca/d6583d10d6510f2cfe26c150023af0"}   # TANGRAM_MAPPING work dirs (= 32, 33e)
DESCRIPTIVE = {"at11_1a"}                                                                                # not used for the reading
STATES = ["OPC-like", "OPC-NPC-like", "OPC-neuronal-like", "NPC-neuronal-like", "AC-progenitor-like", "AC-gliosis-like", "Gliosis-like", "Hypoxic"]
PRIMARY = ["AC-progenitor-like", "AC-gliosis-like", "Hypoxic"]; ORDER = PRIMARY + [t for t in STATES if t not in PRIMARY]
DERIVED = {"c2l_axis", "c2l_axis_AC", "c2l_malignant_frac", "c2l_injury_frac"}
NR, NMIN, Q, SEP = 300, 50, 0.9, 0.8
READOUTS = ["AP-1", "STAT3", "neutral"]
TESTS = {"a": ("H_mye", "H_hyp"), "b": ("H_hyp", "H_mye")}                                               # test: (tested region, adjusted-for region)
QC_COLS = [("atac_nFrags", True), ("nCount_RNA", True), ("atac_FRiP", False), ("atac_PromoterRatio", False), ("atac_NucleosomeRatio", False),
           ("atac_TSSfrac", False), ("atac_TSSEnrichment", False)]
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)

def colrank_unit(R):   # centre columns and scale to unit norm (input already ranked / residualised), = 33e
    R = R - R.mean(0); return R / np.sqrt((R ** 2).sum(0))
def rank_cols(X): return np.apply_along_axis(rankdata, 0, X)
def resid(R, A): return R - A @ np.linalg.lstsq(A, R, rcond=None)[0]
def qc(d):   # QC covariates of notebook 33 / script 41; returns (names, arrays)
    names, out = [], []
    for c, lg in QC_COLS:
        if c not in d: continue
        v = d[c].astype(float).values; v = np.log1p(v) if lg else v; v = np.where(np.isfinite(v), v, np.nanmedian(v))
        if np.nanstd(v) > 0: names.append(c); out.append(v)
    return names, out

mt = pd.read_csv(f"{C}/motif_tf.csv"); STAT3 = list(mt.motif[mt.tf.astype(str) == "STAT3"])
print("JASPAR motifs with TF name exactly 'STAT3':", STAT3 if STAT3 else "none -> STAT3 readout dropped")
print("  other motifs with 'STAT' in the TF name (not used):", [f"{m} ({t})" for m, t in zip(mt.motif, mt.tf.astype(str)) if "STAT" in t.upper() and t != "STAT3"])
if not STAT3: READOUTS.remove("STAT3")
print(f"AP-1 family (motif_AP-1 of the 32 cache): {int(mt['AP-1'].astype(bool).sum())} motifs; neutral family: {int(mt['neutral'].astype(bool).sum())} motifs "
      f"({', '.join(sorted(set(mt.tf[mt['neutral'].astype(bool)].astype(str))))})", flush=True)

rows, col_rows, AB = [], [], {}
for s, mpath in MAP.items():
    nuc = pd.read_parquet(f"{C}/nuclei_{s}.parquet"); spt = pd.read_parquet(f"{C}/spots_{s}.parquet")
    prog = pd.read_csv(f"{MS}/{s}/{s}_measured_pathway_activity_score_mlm.csv.gz", index_col=0)["Hypoxia"]
    assert spt.index.isin(prog.index).all(), "PROGENy table lacks spots of the cache"; h = prog.loc[spt.index].values.astype(float)
    mp = ad.read_h5ad(f"{W}{mpath}/{s}_mapping.h5ad"); X = mp.X.toarray() if sp.issparse(mp.X) else np.asarray(mp.X)
    spots = pd.Index(mp.var_names.astype(str)); assert (spots == spt.index.astype(str)).all(), "spot order differs from the mapping"
    rws = pd.Index(mp.obs_names.astype(str)).get_indexer(nuc.index.astype(str)); assert (rws >= 0).all(); Mm = X.astype(np.float32)[rws]; del mp, X
    xy = spt[["x", "y"]].values.astype(float); pitch = float(np.median(cKDTree(xy).query(xy, k=2)[0][:, 1])); tree = cKDTree(xy)
    # regions
    ab = [c for c in spt.columns if c.startswith("c2l_") and c not in DERIVED]; AB[s] = tuple(ab); tot = spt[ab].astype(float).sum(1).values
    share = spt["c2l_Myeloid"].astype(float).values / np.maximum(tot, 1e-9); assert np.isfinite(share).all() and np.isfinite(h).all()
    reg = {"H_hyp": h >= np.quantile(h, Q), "H_mye": share >= np.quantile(share, Q)}
    # readouts
    cv = pd.read_parquet(f"{C}/chromvar_{s}.parquet").reindex(nuc.index)
    val = {"AP-1": nuc["motif_AP-1"].values.astype(float), "neutral": nuc["motif_neutral"].values.astype(float)}
    if STAT3: Z = (cv[STAT3] - cv[STAT3].mean()) / cv[STAT3].std(); val["STAT3"] = Z.mean(1).values.astype(float)
    del cv
    # expected distances (observed regions) and region nulls (same random centres for both regions, = 33e)
    dist = {k: Mm @ (cKDTree(xy[m]).query(xy)[0] / pitch).astype(np.float32) for k, m in reg.items()}
    cents = np.random.default_rng(0).choice(len(xy), NR, replace=False); null = {}
    for k, m0 in reg.items():
        nh = int(m0.sum()); Dn = np.zeros((len(xy), NR), np.float32)
        for j, c0 in enumerate(cents):
            m = np.zeros(len(xy), bool); m[tree.query(xy[c0], k=nh)[1]] = True; Dn[:, j] = cKDTree(xy[m]).query(xy)[0] / pitch
        null[k] = Mm @ Dn
    # collinearity
    okn = np.isfinite(dist["H_mye"]) & np.isfinite(dist["H_hyp"]); rho_dd = spearmanr(dist["H_mye"][okn], dist["H_hyp"][okn])[0]
    p1, p2 = reg["H_mye"].mean(), reg["H_hyp"].mean(); inter = int((reg["H_mye"] & reg["H_hyp"]).sum()); union = int((reg["H_mye"] | reg["H_hyp"]).sum())
    col_rows.append(dict(sample=s, descriptive_only=s in DESCRIPTIVE, spots=len(xy), H_hyp=int(reg["H_hyp"].sum()), H_mye=int(reg["H_mye"].sum()), overlap=inter,
                         jaccard=inter / union, jaccard_if_independent=p1 * p2 / (p1 + p2 - p1 * p2), n_malignant=int(okn.sum()), rho_dmye_dhyp=rho_dd,
                         separable=bool(rho_dd <= SEP), myeloid_share_q90=float(np.quantile(share, Q)), myeloid_share_median=float(np.median(share)),
                         c2l_total_median_all=float(np.median(tot)), c2l_total_median_H_mye=float(np.median(tot[reg["H_mye"]])),
                         H_mye_spots_c2l_total_below_1=int((reg["H_mye"] & (tot < 1)).sum()),
                         hot_progeny_mismatch=int((reg["H_hyp"] != spt.hot_progeny.values.astype(bool)).sum()) if "hot_progeny" in spt else np.nan))
    # tests
    for t in STATES:
        ii = np.where(nuc.state.values == t)[0]
        if len(ii) < NMIN: continue
        ok = np.isfinite(dist["H_mye"][ii]) & np.isfinite(dist["H_hyp"][ii])
        for r in READOUTS: ok &= np.isfinite(val[r][ii])
        jj = ii[ok]; n = len(jj); qn, qv = qc(nuc.iloc[jj]); rho_dd_state = spearmanr(dist["H_mye"][jj], dist["H_hyp"][jj])[0]
        for te, (rt, ra) in TESTS.items():
            A = np.column_stack([np.ones(n), rankdata(dist[ra][jj])] + [rankdata(c) for c in qv])
            e_d = colrank_unit(resid(rankdata(dist[rt][jj])[:, None], A)); e_null = colrank_unit(resid(rank_cols(null[rt][jj]), A))
            for r in READOUTS:
                v = val[r][jj]; e_r = colrank_unit(resid(rankdata(v)[:, None], A))
                obs = float((e_d * e_r).sum()); nl = (e_null * e_r).sum(0); nl = nl[np.isfinite(nl)]
                rows.append(dict(sample=s, descriptive_only=s in DESCRIPTIVE, state=t, primary=t in PRIMARY, n=n, readout=r, test=te, tested_region=rt,
                                 adjusted_for=f"d({ra}) + QC", region_spots=int(reg[rt].sum()), rho_partial=obs, p_region=(1 + (nl <= obs).sum()) / (len(nl) + 1),
                                 n_null=len(nl), null_mean=nl.mean(), null_sd=nl.std(), null_q05=np.quantile(nl, .05), null_q95=np.quantile(nl, .95),
                                 rho_raw=spearmanr(dist[rt][jj], v)[0], rho_dmye_dhyp_state=rho_dd_state, qc_covariates=";".join(qn)))
    print(f"{s}: done (pitch {pitch:.1f}, malignant nuclei {len(nuc)}, states tested {sorted(set(r['state'] for r in rows if r['sample'] == s), key=ORDER.index)})", flush=True)
    del Mm, null, dist

col = pd.DataFrame(col_rows); res = pd.DataFrame(rows)
res["readout"] = pd.Categorical(res["readout"], READOUTS); res["state_o"] = res["state"].map(ORDER.index)
res = res.sort_values(["sample", "readout", "state_o", "test"], key=lambda c: c.map(list(MAP).index) if c.name == "sample" else c).drop(columns="state_o")
res.to_csv("results/44_myeloid_vs_hypoxia_ap1_stat3.csv", index=False)

print("\n=== 1. Collinearity of the two regions (spots) and of the two expected distances (all malignant nuclei of the cache, incl. Proliferative)")
print(col[["sample", "descriptive_only", "spots", "H_hyp", "H_mye", "overlap", "jaccard", "jaccard_if_independent", "n_malignant", "rho_dmye_dhyp", "separable"]].round(3).to_string(index=False))
for r in col.itertuples():
    print(f"  {r.sample}: Spearman(d_mye, d_hyp) = {r.rho_dmye_dhyp:+.2f} -> " + (f"exceeds {SEP}: the two drivers cannot be separated in this sample (numbers still reported)" if not r.separable else f"<= {SEP}: separable by the pre-specified rule"))
grp = {}
for s_, ab_ in AB.items(): grp.setdefault(ab_, []).append(s_)
for ab_, ss_ in grp.items(): print(f"\nc2l abundance columns in the myeloid-share denominator ({len(ab_)}; samples {ss_}): {[c[4:] for c in ab_]}")
print("region diagnostics: myeloid share (c2l_Myeloid / sum of the c2l abundances) and total c2l abundance; H_hyp vs cached hot_progeny (at10_4a)")
print(col[["sample", "myeloid_share_median", "myeloid_share_q90", "c2l_total_median_all", "c2l_total_median_H_mye", "H_mye_spots_c2l_total_below_1", "hot_progeny_mismatch"]].round(3).to_string(index=False))
print("QC covariates used (non-constant within the state):", sorted(set(res.qc_covariates)))

ka = ["sample", "state", "primary", "n", "readout", "rho_dmye_dhyp_state"]; va = ["rho_partial", "p_region", "null_q05", "null_q95", "rho_raw"]
wide = res[res["test"] == "a"].set_index(ka)[va].add_prefix("a_").join(res[res["test"] == "b"].set_index(ka)[va].add_prefix("b_")).reset_index()
print("\n=== 2. Tests (partial Spearman, negative = higher accessibility nearer the region; p one-sided vs 300 random compact regions of the same size)")
print("  a_ = toward myeloid-rich spots (H_mye) given d(H_hyp) + QC;  b_ = toward hypoxic spots (H_hyp) given d(H_mye) + QC;  rho_raw = unadjusted Spearman (descriptive)")
for s in MAP:
    print(f"\n-- {s}" + (" (descriptive only, not used for the reading)" if s in DESCRIPTIVE else ""))
    print(wide[wide["sample"] == s].drop(columns="sample").round(3).to_string(index=False))

print("\n=== 3. Pre-specified reading: effect = test negative with region p < 0.05 in >= 2 primary states (count / primary states tested)")
rd = []
for s in [x for x in MAP if x not in DESCRIPTIVE]:
    sep = bool(col.set_index("sample").loc[s, "separable"])
    for r in READOUTS:
        out = dict(sample=s, readout=r, drivers_separable=sep)
        for te, lab in [("a", "myeloid_effect"), ("b", "hypoxia_beyond_myeloid")]:
            g = res[(res["sample"] == s) & res["primary"] & (res["readout"] == r) & (res["test"] == te)]; k = int(((g.rho_partial < 0) & (g.p_region < 0.05)).sum())
            out[f"{lab}_count"] = f"{k}/{len(g)}"; out[lab] = "met" if k >= 2 else "not met"
        rd.append(out)
rd = pd.DataFrame(rd); print(rd.to_string(index=False))
bad = [f"{x.sample} ({', '.join(l for l, v in [('a', x.myeloid_effect), ('b', x.hypoxia_beyond_myeloid)] if v == 'met')})"
       for x in rd[rd["readout"] == "neutral"].itertuples() if "met" in (x.myeloid_effect, x.hypoxia_beyond_myeloid)]
print("neutral control: " + ("shows neither effect in any sample (as required)" if not bad else "meets the effect rule in " + "; ".join(bad) + " -> negative control fails there"))

# reproduction check: unadjusted rho(d_hyp, AP-1) must equal 33e's rho_d_AP1 (progeny_top10) where the nuclei are the same
try:
    e = pd.read_csv("results/33e_ap1_replication_progeny_necrosis.csv"); e = e[e.reference == "progeny_top10"][["sample", "state", "n", "rho_d_AP1"]]
    m = res[(res["test"] == "b") & (res["readout"] == "AP-1")][["sample", "state", "n", "rho_raw"]].merge(e, on=["sample", "state"], suffixes=("", "_33e"))
    print(f"\nreproduction of 33e (unadjusted rho(d_hyp, AP-1) vs 33e rho_d_AP1, progeny_top10): {len(m)} sample x state pairs, same n in {(m.n == m.n_33e).sum()}, "
          f"max |difference| {np.abs(m.rho_raw - m.rho_d_AP1).max():.2e}")
except FileNotFoundError: print("\n33e results not found, reproduction check skipped")

# figure: partial rho per state with the region-null band, (a) and (b) side by side; rows = samples, columns = readouts
COLS = {"a": "#2a78d6", "b": "#eb6834"}; MK = {"a": "o", "b": "s"}; OFF = {"a": -0.18, "b": 0.18}
INK, INK2, MUTED, BAND, GRIDC = "#0b0b0b", "#52514e", "#898781", "#c3c2b7", "#e1e0d9"
fs = list(MAP); fig, axs = plt.subplots(len(fs), len(READOUTS), figsize=(4.3 * len(READOUTS), 2.6 * len(fs) + 1.0), sharey=True, squeeze=False)
fig.patch.set_facecolor("#fcfcfb")
for i, s in enumerate(fs):
    for j, r in enumerate(READOUTS):
        ax = axs[i, j]; ax.set_facecolor("#fcfcfb"); g = res[(res["sample"] == s) & (res["readout"] == r)]; order = [t for t in ORDER if t in set(g["state"])]
        for x, t in enumerate(order):
            for te in "ab":
                q = g[(g["state"] == t) & (g["test"] == te)].iloc[0]; xx = x + OFF[te]; sig = (q.rho_partial < 0) and (q.p_region < 0.05)
                ax.plot([xx, xx], [q.null_q05, q.null_q95], color=BAND, lw=6, alpha=.7, solid_capstyle="butt", zorder=1)
                ax.scatter([xx], [q.rho_partial], marker=MK[te], s=34, facecolors=COLS[te] if sig else "white", edgecolors=COLS[te], linewidths=1.4, zorder=3)
        npri = sum(t in PRIMARY for t in order)
        if 0 < npri < len(order): ax.axvline(npri - .5, color=GRIDC, lw=1, zorder=0)
        ax.axhline(0, color=MUTED, lw=.8, zorder=0); ax.tick_params(colors=MUTED, labelsize=7.5); ax.set_xlim(-.6, len(order) - .4)
        ax.set_xticks(range(len(order))); ax.set_xticklabels([t.replace("-like", "") for t in order], rotation=35, ha="right", fontsize=7.5, color=INK2)
        for lab, t in zip(ax.get_xticklabels(), order): lab.set_fontweight("bold" if t in PRIMARY else "normal")
        ax.set_title(f"{s}{' (descriptive only)' if s in DESCRIPTIVE else ''} · {r}", fontsize=9, color=INK)
        for k_ in ["top", "right"]: ax.spines[k_].set_visible(False)
        for k_ in ["left", "bottom"]: ax.spines[k_].set_color(BAND)
    axs[i, 0].set_ylabel("partial Spearman ρ", fontsize=8, color=INK2)
handles = [Line2D([], [], marker="o", ls="", mfc=COLS["a"], mec=COLS["a"], ms=6, label="(a) toward myeloid-rich spots, given distance to hypoxic spots + QC"),
           Line2D([], [], marker="s", ls="", mfc=COLS["b"], mec=COLS["b"], ms=6, label="(b) toward hypoxic spots, given distance to myeloid-rich spots + QC"),
           Line2D([], [], color=BAND, lw=6, alpha=.7, label="null: 5-95% range over 300 random compact regions of the same size"),
           Line2D([], [], marker="o", ls="", mfc="white", mec=MUTED, ms=6, label="filled = negative and one-sided region p < 0.05; open = not")]
fig.legend(handles=handles, loc="upper center", ncol=2, fontsize=8, frameon=False, bbox_to_anchor=(.5, .985), labelcolor=INK2)
fig.suptitle("Malignant nuclei within states: motif accessibility vs expected distance to myeloid-rich and hypoxic spots (negative ρ = higher nearer; "
             "bold = primary states)", fontsize=10, color=INK, y=.999)
fig.tight_layout(rect=[0, 0, 1, .95]); fig.savefig("figures/axis/s15_myeloid_vs_hypoxia.png", dpi=160, facecolor=fig.get_facecolor())
print("\nfigure: figures/axis/s15_myeloid_vs_hypoxia.png\ncsv: results/44_myeloid_vs_hypoxia_ap1_stat3.csv")
