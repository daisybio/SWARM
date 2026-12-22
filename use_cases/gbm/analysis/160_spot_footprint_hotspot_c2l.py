#!/usr/bin/env python
"""[160: spot-level AP-1 footprints, hypoxia hotspot vs rest, controlled for cell2location composition, at10_4a]
By cell2location the hypoxia hotspot is mostly Gliosis-like, so composition is controlled here. Projected spot footprints
(footprinting.R: fp_spots = t(norm_M) %*% fp_cells, Signac flank normalisation, minus expected, 5 bp mean; flank 20-100 bp,
centre <= 5 bp, depth = flank - centre), same hotspot (hot_progeny, 296 spots), same motifs.
 1. Composition of hotspot vs rest: cell2location shares (spots_at10_4a.parquet c2l_<state> abundances / their sum) and
    authors' c2l_top_state / c2l_top_coarse / top_niche (at10_4a_dissociated_swarm_tool_patched.h5ad),
    and Tangram shares (sum of M over a type's nuclei / sum of M) with the Tangram top type per spot.
 2. Delta (hotspot - comparison) for: all rest; rest matched 1:1 on c2l shares of Gliosis-like, AC-gliosis-like,
    Hypoxic (greedy nearest neighbour without replacement, z-scored); rest matched on ALL c2l shares; and two strata:
    spots whose c2l_top_coarse is Gliosis-like, and spots whose c2l_top_coarse is Gliosis-like or AC-gliosis-like ('gliosis'),
    hotspot vs non-hotspot inside the stratum (c2l_top_state splits AC-gliosis-like into sub-states, so the coarse label is used). Stratum null: 300 random compact regions of the stratum's hotspot size grown
    from random stratum spots over stratum spots only (default_rng(0)); p two-sided empirical. Regions in a small
    stratum overlap the hotspot, so the stratum null is conservative; mean overlap is reported.
Output: results/footprints_ap1/160_c2l_composition.csv, 160_spot_hotspot_c2l_matched.csv,
        figures/footprints_ap1/fig_gbm_supp_footprint_spot_hotspot_c2l[_vN].{pdf,png}; figures never overwrite (next free _vN).
        results/footprints_ap1/160_stratum_curves.csv (FOSL2 and NFIA in the gliosis stratum: hotspot, non-hotspot and the
        5-95 % random-region band per position; read by 166_figure_gbm_usecase_v8.py, panel f).
Run: python -I 160_spot_footprint_hotspot_c2l.py [--no-fig]"""
import sys
import os, re, h5py, numpy as np, pandas as pd, anndata as ad, matplotlib
from scipy.spatial import cKDTree
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "results", "footprints_ap1"); FIG = os.path.join(HERE, "figures", "footprints_ap1")
SW = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
MAPPING = f"/path/to/nextflow_work/64/e5e40b48760e496290e3c8185a32e5/at10_4a_mapping.h5ad"
D3 = f"/path/to/swarm_data/03_job_data"
SPOTS = f"{D3}/gbm_axis/spots_at10_4a.parquet"
STOOL = f"{D3}/gbm_measured_scores/at10_4a/at10_4a_dissociated_swarm_tool_patched.h5ad"
MM = 25.4
plt.rcParams.update({"font.family": ["Liberation Sans", "Arial", "DejaVu Sans"], "font.size": 6,
    "axes.labelsize": 6, "xtick.labelsize": 6, "ytick.labelsize": 6, "legend.fontsize": 6,
    "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
    "xtick.major.size": 2, "ytick.major.size": 2, "pdf.fonttype": 42, "ps.fonttype": 42,
    "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 0.6})
VERM, GREY, GREEN, BLUE, LIGHT = "#D55E00", "#4D4D4D", "#009E73", "#0072B2", "#D9D9D9"
MOTIFS = [("MA0478.2", "FOSL2"), ("MA1130.2", "FOSL2::JUN"), ("MA1128.2", "FOSL1::JUN"), ("MA1141.2", "FOS::JUND"),
          ("MA0490.3", "JUNB"), ("MA1634.2", "BATF (= BATF::JUN)"), ("MA0670.2", "NFIA"), ("MA0081.3", "SPIB")]
KEY = ["Gliosis-like", "AC-gliosis-like", "Hypoxic"]
XLIM, SMOOTH, FLANK_N, NREG = 250, 5, 50, 300


def next_version(folder, stem, exts=("pdf", "png")):
    """Never overwrite a plot: stem.ext counts as v1, stem_vN.ext as vN; returns the path stem for the next free number."""
    n = 1 if any(os.path.exists(os.path.join(folder, f"{stem}.{e}")) for e in exts) else 0
    for f in os.listdir(folder):
        m = re.fullmatch(re.escape(stem) + r"_v(\d+)\.(\w+)", f)
        if m and m.group(2) in exts: n = max(n, int(m.group(1)))
    return os.path.join(folder, f"{stem}_v{n + 1}" if n else stem)


def obs_cat(path, col):
    o = h5py.File(path, "r")["obs"]; idx = np.array([i.decode() if isinstance(i, bytes) else i for i in o["_index"][:]])
    g = o[col]; cats = np.array([c.decode() if isinstance(c, bytes) else c for c in g["categories"][:]]); codes = g["codes"][:]
    return idx, np.where(codes >= 0, cats[np.clip(codes, 0, None)], "NA")


meta = pd.read_csv(os.path.join(R, "158_fp_cell_meta.csv"), index_col=0).annotation_coarse.astype(str)
EXP = pd.read_csv(os.path.join(R, "158_fp_expected.csv"))
mp = ad.read_h5ad(MAPPING); spt = pd.read_parquet(SPOTS)
assert (pd.Index(mp.var_names.astype(str)) == spt.index.astype(str)).all()
M = mp.X.toarray() if hasattr(mp.X, "toarray") else np.asarray(mp.X)
rws = pd.Index(mp.obs_names.astype(str)).get_indexer(meta.index.astype(str)); assert (rws >= 0).all()
M = M[rws].astype(np.float64); cs = M.sum(0); normM = np.divide(M, cs, out=np.zeros_like(M), where=cs > 0)
xy = spt[["x", "y"]].values.astype(float); nsp = len(xy)
hot = spt.hot_progeny.values.astype(bool)

# ---- 1. composition
c2l_cols = [c for c in spt.columns if c.startswith("c2l_") and c not in ("c2l_axis", "c2l_axis_AC", "c2l_malignant_frac", "c2l_injury_frac")]
c2l = spt[c2l_cols].div(spt[c2l_cols].sum(1).replace(0, np.nan), axis=0).fillna(0); c2l.columns = [c[4:] for c in c2l_cols]
types = sorted(meta.unique())
tg = pd.DataFrame(np.column_stack([M[(meta == t).values].sum(0) for t in types]) / np.where(cs > 0, cs, 1)[:, None],
                  index=spt.index, columns=types)
lab = {}
for k in ("c2l_top_state", "c2l_top_coarse", "top_niche"):
    ix, v = obs_cat(STOOL, k); assert (ix == spt.index.values).all(); lab[k] = v
lab["tangram_top"] = tg.values.argmax(1); lab["tangram_top"] = np.array(types)[lab["tangram_top"]]
rows = []
for src, tab in (("c2l share", c2l), ("Tangram share", tg)):
    for t in KEY: rows.append(dict(source=src, label=t, hotspot=tab.loc[hot, t].mean(), rest=tab.loc[~hot, t].mean()))
for k, v in lab.items():
    vc_h = pd.Series(v[hot]).value_counts(); vc_r = pd.Series(v[~hot]).value_counts()
    for t in vc_h.index[:6]: rows.append(dict(source=f"{k} (spot count)", label=t, hotspot=int(vc_h[t]), rest=int(vc_r.get(t, 0))))
comp = pd.DataFrame(rows); comp.to_csv(os.path.join(R, "160_c2l_composition.csv"), index=False)
with pd.option_context("display.width", 200): print("Composition, 296 hotspot spots vs 2,660 rest\n", comp.round(3).to_string(index=False))


# ---- 2. comparisons
def match(feat, case, pool):
    z = (feat - feat.mean(0)) / np.where(feat.std(0) > 0, feat.std(0), 1); cand = np.where(pool)[0]; free = np.ones(len(cand), bool); pick = []
    for h in np.where(case)[0]:
        d = np.linalg.norm(z[cand] - z[h], axis=1); d[~free] = np.inf; j = int(np.argmin(d)); free[j] = False; pick.append(cand[j])
    m = np.zeros(nsp, bool); m[pick] = True; return m


def region_null(stratum, n):
    idx = np.where(stratum)[0]; tr = cKDTree(xy[idx]); cents = np.random.default_rng(0).choice(len(idx), NREG, replace=len(idx) < NREG)  # small stratum: centres may repeat
    reg = np.zeros((NREG, nsp), bool)
    for k, c0 in enumerate(cents): reg[k, idx[tr.query(xy[idx[c0]], k=n)[1]]] = True
    return reg


m3 = match(c2l[KEY].values, hot, ~hot); mall = match(c2l.values, hot, ~hot)
quality = pd.DataFrame({"hotspot": c2l.loc[hot, KEY].mean(), "matched_3": c2l.loc[m3, KEY].mean(), "matched_all": c2l.loc[mall, KEY].mean(),
                        "rest": c2l.loc[~hot, KEY].mean()})
print("\nMatch quality, mean c2l shares\n", quality.round(3).to_string())
strata = {"c2l top Gliosis-like": lab["c2l_top_coarse"] == "Gliosis-like",
          "c2l top Gliosis-like or AC-gliosis-like": np.isin(lab["c2l_top_coarse"], ["Gliosis-like", "AC-gliosis-like"])}
comps = [("all rest", hot, ~hot, None), ("c2l-matched (3 states)", hot, m3, None), ("c2l-matched (all states)", hot, mall, None)]
for name, st in strata.items():
    nh = int((st & hot).sum()); reg = region_null(st, nh)
    ov = (reg & hot).sum(1).mean() / nh
    print(f"stratum '{name}': {nh} hotspot vs {int((st & ~hot).sum())} non-hotspot spots; random regions overlap the hotspot by {ov:.0%} on average")
    comps.append((f"within {name}", st & hot, st & ~hot, (reg, st, ov)))


def W(S):
    S = np.atleast_2d(S).astype(np.float64); return (S / S.sum(1, keepdims=True)) @ normM.T


def profiles(X, e, pos, Wm):
    c = Wm @ X; edge = (pos <= pos.min() + FLANK_N - 1) | (pos >= pos.max() - FLANK_N + 1)
    s = c / c[:, edge].mean(1, keepdims=True) - e
    k = np.ones(SMOOTH) / SMOOTH; sm = np.array([np.convolve(r, k, mode="same") for r in s]); h = SMOOTH // 2
    sm[:, :h] = np.nan; sm[:, -h:] = np.nan
    a = np.abs(pos); fl = np.nanmean(sm[:, (a >= 20) & (a <= 100)], 1); de = fl - np.nanmean(sm[:, a <= 5], 1)
    return sm, fl, de


Wc = []
for name, a, b, nl in comps:
    if nl is None: Wc.append((W(a), W(b)))
    else:
        reg, st, _ = nl; Wc.append((W(np.vstack([a, reg])), W(np.vstack([b, st & ~reg]))))
pval = lambda obs, null: min(1.0, 2 * (min(np.sum(null >= obs), np.sum(null <= obs)) + 1) / (len(null) + 1))
out, curves = [], {}
for m, mlab in MOTIFS:
    x = pd.read_csv(os.path.join(R, f"158_fp_cells_{m}.csv.gz"), index_col=0); x.columns = x.columns.astype(int)
    x = x.loc[meta.index]; pos = x.columns.values; X = x.values.astype(np.float64)
    e = EXP[EXP.motif == m].set_index("position").expected.reindex(pos).values
    e = e / e[(pos <= pos.min() + FLANK_N - 1) | (pos >= pos.max() - FLANK_N + 1)].mean()
    for (name, a, b, nl), (Wa, Wb) in zip(comps, Wc):
        pa, fa, da = profiles(X, e, pos, Wa); pb, fb, db = profiles(X, e, pos, Wb)
        r = dict(comparison=name, motif=m, label=mlab, n_hot=int(a.sum()), n_cmp=int(b.sum()), flank_hot=fa[0], flank_cmp=fb[0],
                 d_flank=fa[0] - fb[0], d_depth=da[0] - db[0])
        if nl is not None:
            r.update(p_flank=pval(fa[0] - fb[0], fa[1:] - fb[1:]), p_depth=pval(da[0] - db[0], da[1:] - db[1:]),
                     null_d_flank_median=np.median(fa[1:] - fb[1:]), null_overlap_hotspot=nl[2])
        out.append(r)
        if m in ("MA0478.2", "MA0670.2"): curves[(m, name)] = (pos, pa, pb)
res = pd.DataFrame(out); res.to_csv(os.path.join(R, "160_spot_hotspot_c2l_matched.csv"), index=False)
with pd.option_context("display.width", 250):
    print("\n", res[["comparison", "label", "n_hot", "n_cmp", "d_flank", "d_depth", "p_flank", "p_depth"]].round(3).to_string(index=False))

# ---- curves for the paper figure (161 panel g)
cv = []
for m, mlab in (("MA0478.2", "FOSL2"), ("MA0670.2", "NFIA")):
    pos, pa, pb = curves[(m, "within c2l top Gliosis-like or AC-gliosis-like")]; band = pa[1:] - pb[1:] + pb[0]
    cv.append(pd.DataFrame(dict(motif=m, label=mlab, position=pos, hotspot=pa[0], non_hotspot=pb[0],
                                null_lo=np.nanpercentile(band, 5, 0), null_hi=np.nanpercentile(band, 95, 0))))
pd.concat(cv).to_csv(os.path.join(R, "160_stratum_curves.csv"), index=False)
if "--no-fig" in sys.argv: sys.exit(0)

# ---- figure: FOSL2 (all spots: rest vs c2l-matched rest; within the gliosis stratum with null band) and NFIA in the stratum
SN = "within c2l top Gliosis-like or AC-gliosis-like"
fig, axs = plt.subplots(1, 3, figsize=(178 / MM, 45 / MM))
pos, pa, pb = curves[("MA0478.2", "all rest")]; v = (pos >= -XLIM) & (pos <= XLIM)
ax = axs[0]; ax.plot(pos[v], pb[0][v], color=GREY, lw=0.6, label="rest")
for name, c, ls in (("c2l-matched (3 states)", GREEN, "-"), ("c2l-matched (all states)", BLUE, (0, (2, 1.2)))):
    ax.plot(pos[v], curves[("MA0478.2", name)][2][0][v], color=c, lw=0.6, ls=ls, label=f"rest, {name}")
ax.plot(pos[v], pa[0][v], color=VERM, lw=0.7, label="hypoxia hotspot (296)")
ax.set_title("FOSL2, all spots", fontsize=6, loc="left", pad=2)
ax.legend(loc="upper left", frameon=False, handlelength=1.4, labelspacing=0.1, borderaxespad=0.0)
for ax, m, mlab in ((axs[1], "MA0478.2", "FOSL2"), (axs[2], "MA0670.2", "NFIA")):
    pos, pa, pb = curves[(m, SN)]; v = (pos >= -XLIM) & (pos <= XLIM)
    band = pa[1:] - pb[1:] + pb[0]
    ax.fill_between(pos[v], np.nanpercentile(band, 5, 0)[v], np.nanpercentile(band, 95, 0)[v], color=LIGHT, lw=0, label="random stratum regions, 5-95 %")
    ax.plot(pos[v], pb[0][v], color=GREY, lw=0.6, label="non-hotspot gliosis spots")
    ax.plot(pos[v], pa[0][v], color=VERM, lw=0.7, label="hotspot gliosis spots")
    r = res[(res.comparison == SN) & (res.motif == m)].iloc[0]
    fp = lambda q: "p < 0.01" if q <= 2 / (NREG + 1) + 1e-12 else f"p = {q:.2f}"
    tx, ty, ha = (0.02, 0.76, "left") if m == "MA0478.2" else (0.98, 0.99, "right")   # FOSL2 axis: below its legend
    ax.text(tx, ty, f"\u0394flank {r.d_flank:+.2f} ({fp(r.p_flank)})\n\u0394depth {r.d_depth:+.2f} ({fp(r.p_depth)})",
            transform=ax.transAxes, ha=ha, va="top", fontsize=6)
    ax.set_title(f"{mlab}, c2l gliosis spots only ({int(r.n_hot)} vs {int(r.n_cmp)})", fontsize=6, loc="left", pad=2)
axs[1].legend(loc="upper left", bbox_to_anchor=(0.0, 1.0), frameon=False, handlelength=1.4, labelspacing=0.1, borderaxespad=0.0)
for ax in axs:
    ax.axhline(0, color="#8C8C8C", lw=0.3, ls=":", zorder=0); ax.set_xlim(-XLIM, XLIM); ax.set_xlabel("Distance from motif centre (bp)")
    yl = ax.get_ylim(); ax.set_ylim(yl[0], yl[1] + 0.55 * (yl[1] - yl[0]))
axs[0].set_ylabel("Tn5 insertion, bias-subtracted")
fig.subplots_adjust(left=0.06, right=0.99, bottom=0.2, top=0.9, wspace=0.22)
OUT = next_version(FIG, "fig_gbm_supp_footprint_spot_hotspot_c2l")
for ext in ("pdf", "png"): fig.savefig(f"{OUT}.{ext}", dpi=300)
print("\nwrote", OUT + ".{pdf,png}")
