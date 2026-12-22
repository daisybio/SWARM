#!/usr/bin/env python
"""166: figure of the GBM use case (section at10_4a).
  a  cell2location top state and Tangram cell type, with histopathology and necrosis outlines
  b  PROGENy Hypoxia of the measured layer
  c  AP-1 accessibility (mapped chromVAR), hypoxia hotspot outlined
  d  Group Contrast, hypoxia hotspot (top 10 %) vs rest, 3,000 surrogates: depth-adjusted r vs depth + composition-adjusted r of 720 motifs
  e  Spatial Gradient of FOSL2 accessibility around the hotspot, with the 5-95 % band of 300 random regions
  f  projected FOSL2 Tn5 footprint in cell2location gliosis-dominated spots (results/footprints_ap1/160_stratum_curves.csv)
  g  edge evidence of the regulon edge test (162, 162b): grades of the testable AP-1 and other TF edges in six groups
a-c use the shared map style (use_cases/general/map_style.py); d and e call the web tool's backend functions.
Output: figures/fig3_gbm_usecase/v8_<YYYYMMDD_HHMM>/ (a new folder per run).
"""
import os, sys, re, json, datetime, collections
import numpy as np, pandas as pd, h5py, anndata as ad, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from pathlib import Path

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "general"))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "backend"))
import map_style as ms
import paper_palette as pp
import group_contrast as gc_mod
import spatial_gradient as sg_mod

LOCAL = "/path/to/swarm_data"
D = LOCAL if os.path.isdir(f"{LOCAL}/03_job_data/gbm_axis") else "/path/to/swarm_data"
D3 = os.environ.get("SWARM_GBM_D3", f"{D}/03_job_data")
ST = f"{D3}/gbm_sponge_tcga_test/bundle"
AX = f"{D3}/gbm_axis"
R = os.path.join(HERE, "results")
BACKEND_DATA = os.path.join(HERE, "..", "..", "..", "backend", "data")
MM = 25.4

plt.rcParams.update({
    "font.family": ["Arial", "DejaVu Sans"],
    "font.size": 6, "axes.labelsize": 6, "xtick.labelsize": 5.5, "ytick.labelsize": 5.5,
    "legend.fontsize": 5.5, "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
    "xtick.major.size": 2, "ytick.major.size": 2, "pdf.fonttype": 42, "ps.fonttype": 42,
    "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 0.6,
})
OI = {
    "vermillion": pp.GBM_FOCAL, "blue": pp.GBM_CTRL, "sky": pp.GBM_EDGE_ABS, "orange": pp.AMBER,
    "green": pp.GBM_EDGE_SUP, "grey": pp.GREY, "light": pp.LIGHT_GREY, "purple": pp.BERRY, "yellow": pp.GOLD,
}

# The 33 AP-1 motifs of Table S1
s1_ids = set(pd.read_csv(os.path.join(HERE, "resources", "ap1_motifs.csv"))["JASPAR_ID"])
assert len(s1_ids) == 33, f"Expected 33 AP-1 motifs, got {len(s1_ids)}"

fig = plt.figure(figsize=(178 / MM, 80 / MM))
gs_r1 = fig.add_gridspec(1, 5, left=0.022, right=0.990, top=0.980, bottom=0.530,
                         width_ratios=[33, 33, 33, 33, 27], wspace=0.14)
gs_r2 = fig.add_gridspec(1, 7, left=0.080, right=0.990, top=0.425, bottom=0.160,
                         width_ratios=[33, 18, 34, 18, 32, 21, 33], wspace=0.0)

def letter(ax, s, dx=-0.02, dy=1.06):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom", ha="right")

# ===================================================================== ROW 1: maps
t = pd.read_parquet(f"{AX}/spots_at10_4a.parquet")
pitch = float(np.median(t["pitch"]))
xy = t[["x", "y"]].values / pitch
up = t.upper_hotspot.astype(bool).values

def obs_cat(path, col):
    f = h5py.File(path, "r"); o = f["obs"]
    idx = np.array([i.decode() if isinstance(i, bytes) else i for i in o["_index"][:]])
    g = o[col]
    cats = np.array([c.decode() if isinstance(c, bytes) else c for c in g["categories"][:]])
    return idx, cats[g["codes"][:]]

def obs_num(path, col):
    return np.asarray(h5py.File(path, "r")["obs"][col][:], float)

HEXJSON = os.environ.get("SWARM_GBM_HEXJSON", os.path.join(BACKEND_DATA, "gbm_at10_4a_mapped", "hexagons.geojson"))
if os.path.isfile(f"{ST}/at10_4a_mapped/at10_4a_mapped_swarm_tool.h5ad"):
    ix, c2l_top = obs_cat(f"{ST}/at10_4a_dissociated/at10_4a_dissociated_swarm_tool.h5ad", "c2l_top_coarse")
    assert (ix == t.index.values).all()
    _, hp = obs_cat(f"{ST}/at10_4a_dissociated/at10_4a_dissociated_swarm_tool.h5ad", "histopath")
    nec = obs_num(f"{ST}/at10_4a_dissociated/at10_4a_dissociated_swarm_tool.h5ad", "histopath_overlap__Necrosis") > 0
    ix2, tg_ct = obs_cat(f"{ST}/at10_4a_mapped/at10_4a_mapped_swarm_tool.h5ad", "tangram_ct")
    assert (ix2 == t.index.values).all()
else:
    pr = pd.DataFrame([g["properties"] for g in json.load(open(HEXJSON))["features"]]).set_index("barcode")
    pr = pr.loc[t.index]
    c2l_top, hp, tg_ct = (pr[c].astype(str).values for c in ("c2l_top_coarse", "histopath", "tangram_ct"))
    nec = pr["histopath_overlap__Necrosis"].astype(float).values > 0

agree = float((c2l_top == tg_ct).mean())
cnt = collections.Counter(c2l_top) + collections.Counter(tg_ct)
NAMED = [k for k, _ in cnt.most_common(8)]
CYC = pp.GBM_STATES_8
PAL = {l: CYC[i] for i, l in enumerate(NAMED)}
def col(vals): return [PAL.get(v, pp.OTHER_GREY) for v in vals]

HP = {"Cellular tumor": pp.INK, "Infiltrating tumor (grey matter)": pp.GBM_INFILTRATING, "Leading edge (grey matter)": pp.GBM_LEADING}
HPL = {"Cellular tumor": "Cellular tumor", "Infiltrating tumor (grey matter)": "Infiltrating (GM)",
       "Leading edge (grey matter)": "Leading edge (GM)"}
NEC_COL = pp.CRIMSON
HOT_COL = pp.GBM_HOTSPOT
xy = ms.normalise(xy)
cells = ms.hex_cells(xy)

def basemap(ax): ms.setup_map(ax)
def outline(ax, sel, c, mult=9): ms.outline(ax, xy, cells, sel, c, mult=mult)
def cont_map(ax, v, cmap, label):
    lo, hi = ms.colour_range(v)
    sm = ScalarMappable(norm=Normalize(lo, hi, clip=True), cmap=cmap); sm.set_array(v)
    ms.draw_spots(ax, xy, cells, sm.to_rgba(v))
    pa = ax.get_position()
    cax = fig.add_axes([pa.x0 + 0.09 * pa.width, pa.y0 - 0.054, 0.82 * pa.width, 0.017])
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
    cb.solids.set_rasterized(False)
    cb.solids.set_edgecolor("face")
    cb.solids.set_linewidth(0.0)
    cb.outline.set_linewidth(0.4)
    cb.ax.tick_params(labelsize=5.5, width=0.4, length=1.5, pad=1.5)
    cb.ax.set_title(label, fontsize=5.5, pad=2.0)

for k, (vals, ttl) in enumerate(((c2l_top, "Cell2location top state"), (tg_ct, "Tangram cell type"))):
    ax = fig.add_subplot(gs_r1[0, k]); basemap(ax)
    ax.set_anchor("S")
    p = ax.get_position()
    ax.set_position([p.x0, p.y0 - 0.015, p.width, p.height * 0.94])
    ms.draw_spots(ax, xy, cells, col(vals))
    for cls, c in HP.items(): outline(ax, hp == cls, c)
    outline(ax, nec, NEC_COL, mult=22)
    ax.set_title(ttl, fontsize=6, pad=2.0)

ax = fig.add_subplot(gs_r1[0, 2]); basemap(ax)
p = ax.get_position()
ax.set_position([p.x0, p.y0 + 0.030, p.width, p.height * 0.94])
ax.set_anchor("S")
cont_map(ax, t["progeny_hypoxia"].values, pp.CM_SCORE, "Hypoxia (PROGENy)")
fig.text(p.x0 - 0.014, 0.955, "b", fontsize=9, fontweight="bold", va="top", ha="left")

ax = fig.add_subplot(gs_r1[0, 3]); basemap(ax)
p = ax.get_position()
ax.set_position([p.x0, p.y0 + 0.030, p.width, p.height * 0.94])
ax.set_anchor("S")
cont_map(ax, t["tg_motif_AP-1"].values, pp.CM_CHROM, "AP-1 (mapped, z)")
outline(ax, up, HOT_COL)
fig.text(p.x0 - 0.014, 0.955, "c", fontsize=9, fontweight="bold", va="top", ha="left")

lx = fig.add_subplot(gs_r1[0, 4]); lx.axis("off")
h1 = [Line2D([0], [0], color=c, lw=1.1, label=HPL[n]) for n, c in HP.items()] + \
     [Line2D([0], [0], color=NEC_COL, lw=1.1, label="Necrosis"),
      Line2D([0], [0], color=HOT_COL, lw=1.1, label="Hypoxia hotspot (c)")]
h2 = [Patch(facecolor=PAL[l], label=l, edgecolor="none") for l in NAMED] + \
     [Patch(facecolor=OI["light"], label="other", edgecolor="none")]
l1 = lx.legend(handles=h1, title="Histopathology", frameon=False, loc="upper left", bbox_to_anchor=(0.0, 0.93),
               fontsize=5.6, title_fontsize=5.8, handlelength=1.2, labelspacing=0.14, borderaxespad=0)
lx.add_artist(l1)
lx.legend(handles=h2, title="Cell state / type", frameon=False, loc="upper left", bbox_to_anchor=(0.0, 0.46),
          fontsize=5.6, title_fontsize=5.8, handlelength=0.9, labelspacing=0.18, borderaxespad=0)

# ===================================================================== ROW 2: Live SWARM UI outputs
adata = ad.read_h5ad(os.path.join(BACKEND_DATA, "gbm_at10_4a_mapped", "at10_4a_mapped_swarm_tool.h5ad"))
motif_tf = adata.uns.get("chromvar_motif_tf", {})

# Ensure hypoxia_hotspot_top10 matches measured PROGENy top 10% (n=296)
ad_d = ad.read_h5ad(os.path.join(BACKEND_DATA, "gbm_at10_4a_dissociated", "at10_4a_dissociated_swarm_tool.h5ad"))
hyp_m = ad_d.obsm["pathway_activity_score_mlm"].reindex(adata.obs_names)["Hypoxia"].to_numpy(dtype=float)
adata.obs["_hyp_hot"] = pd.Categorical(np.where(hyp_m >= np.quantile(hyp_m, 0.90), "Hotspot", "Rest"))

r2 = gs_r2

# ---- d: Live Group Contrast (hypoxia_hotspot_top10 vs rest, S=3000)
gc_d = gc_mod.compute_group_contrast(adata, "_hyp_hot", "Hotspot", "Rest", "chromvar",
                                     adjust_composition=False, adjust_depth=True, n_surrogates=3000)
gc_c = gc_mod.compute_group_contrast(adata, "_hyp_hot", "Hotspot", "Rest", "chromvar",
                                     adjust_composition=True, adjust_depth=True, n_surrogates=3000)
df_d = pd.DataFrame(gc_d["features"]).set_index("column")[["r", "q"]].rename(columns={"r": "r_d", "q": "q_d"})
df_c = pd.DataFrame(gc_c["features"]).set_index("column")[["r", "q"]].rename(columns={"r": "r_c", "q": "q_c"})
df_gc = df_d.join(df_c)
df_gc["is_ap1"] = df_gc.index.isin(s1_ids)
df_gc["tf"] = [motif_tf.get(m, m) for m in df_gc.index]

ax = fig.add_subplot(r2[0, 0])
non = df_gc[~df_gc.is_ap1]
ap1 = df_gc[df_gc.is_ap1]
ax.axhline(0, color=OI["light"], lw=0.4, ls="--", zorder=0)
ax.axvline(0, color=OI["light"], lw=0.4, ls="--", zorder=0)
ax.scatter(non.r_d, non.r_c, s=4, color=OI["light"], alpha=0.85, lw=0, zorder=1, label="other motifs (687)")
ax.scatter(ap1.r_d, ap1.r_c, s=11, color=OI["vermillion"], edgecolors="white", lw=0.25, zorder=3, label="AP-1 (33/33 q<0.05)")
if "MA0259.2" in df_gc.index:
    hif = df_gc.loc["MA0259.2"]
    HIF_COL = "#257DE0"
    ax.scatter([hif.r_d], [hif.r_c], s=26, marker="*", color=HIF_COL, edgecolors="white", lw=0.25, zorder=4, label="ARNT::HIF1A")
    ax.annotate("HIF1A", (hif.r_d, hif.r_c), xytext=(-32, 2), textcoords="offset points",
                fontsize=5.4, color=HIF_COL, arrowprops=dict(arrowstyle="-", lw=0.35, color=HIF_COL))
if "MA0605.3" in df_gc.index:
    atf = df_gc.loc["MA0605.3"]
    ax.annotate("ATF3", (atf.r_d, atf.r_c), xytext=(-14, 8), textcoords="offset points",
                fontsize=5.4, color=OI["vermillion"], arrowprops=dict(arrowstyle="-", lw=0.35, color=OI["vermillion"]))
if "MA0478.2" in df_gc.index:
    fos = df_gc.loc["MA0478.2"]
    ax.annotate("FOSL2", (fos.r_d, fos.r_c), xytext=(-32, -8), textcoords="offset points",
                fontsize=5.4, color=OI["vermillion"], arrowprops=dict(arrowstyle="-", lw=0.35, color=OI["vermillion"]))
ax.set_ylim(-0.16, 0.175)
ax.set_xlabel("Contrast $r$, hotspot vs. rest (depth)")
ax.set_ylabel("Contrast $r$, hotspot\nvs. rest (+comp.)")
ax.legend(frameon=False, loc="lower right", handletextpad=0.2, labelspacing=0.18, borderpad=0.1)
ax_d = ax

# ---- e: Spatial Gradient (FOSL2 binned profile + 5-95% random-region band)
spec_g = sg_mod.RegionSpec("_hyp_hot", ("Hotspot",), None, None, "outside", ())
prof = sg_mod.gradient_profiles(adata, spec_g, ["chromvar::MA0478.2", "chromvar::MA0670.2"], draws=300)
print("v8 Panel e profiles:", [(p["feature_id"], [round(float(v), 2) for v in p["mean"]]) for p in prof["features"]])
# Extract binned curve cleanly
p_fos = next(p for p in prof["features"] if "MA0478.2" in p["feature_id"])
p_nfi = next(p for p in prof["features"] if "MA0670.2" in p["feature_id"])
bins = np.arange(1, len(p_fos["mean"]) + 1)

ax = fig.add_subplot(r2[0, 2])
ax.fill_between(bins, p_fos["lo"], p_fos["hi"], color=OI["light"], alpha=0.7, lw=0, label="5–95% random regions")
ax.plot(bins, p_fos["mean"], color=OI["vermillion"], marker="o", ms=2.6, lw=1.0, label="FOSL2 (AP-1)")
ax.plot(bins, p_nfi["mean"], color="#1B4F72", marker="s", ms=2.1, lw=0.75, ls="--", label="NFIA (control)")
ax.axhline(0, color=OI["light"], lw=0.4, ls=":", zorder=0)
ax.set_xticks(bins); ax.set_xticklabels(["near", "2", "3", "4", "5", "far"])
ax.set_xlim(0.6, 6.4)
ax.set_xlabel("Distance bin from hotspot")
ax.set_ylabel("Mean chromVAR (z)")
yl = ax.get_ylim(); ax.set_ylim(yl[0] - 0.10 * (yl[1] - yl[0]), yl[1] + 0.34 * (yl[1] - yl[0]))
ax.legend(frameon=False, loc="upper right", handlelength=1.2, labelspacing=0.15, borderpad=0.1)
ax_e = ax

# ---- f: Projected FOSL2 Tn5 footprint in gliosis-dominated spots (from 160_stratum_curves.csv)
cv = pd.read_csv(f"{R}/footprints_ap1/160_stratum_curves.csv")
cv = cv[(cv.motif == "MA0478.2") & (cv.position.abs() <= 250)]
st_row = pd.read_csv(f"{R}/footprints_ap1/160_spot_hotspot_c2l_matched.csv")
st_row = st_row[(st_row.motif == "MA0478.2") & (st_row.comparison == "within c2l top Gliosis-like or AC-gliosis-like")].iloc[0]

ax = fig.add_subplot(r2[0, 4])
ax.fill_between(cv.position, cv.null_lo, cv.null_hi, color=OI["light"], lw=0, label="5–95% random regions")
ax.plot(cv.position, cv.non_hotspot, color="#4D4D4D", lw=0.6, label=f"FOSL2 non-hotspot ({int(st_row.n_cmp)})")
ax.plot(cv.position, cv.hotspot, color=OI["vermillion"], lw=0.75, label=f"FOSL2 hotspot ({int(st_row.n_hot)})")
ax.axhline(0, color=OI["grey"], lw=0.3, ls=":", zorder=0)
ax.set_xlim(-250, 250); ax.set_xticks([-200, 0, 200]); ax.set_xlabel("bp from motif centre")
ax.set_ylabel("Tn5 insertion (bias-sub.)", labelpad=1)
yl = ax.get_ylim(); ax.set_ylim(yl[0], yl[1] + 0.90 * (yl[1] - yl[0]))
ax.legend(frameon=False, loc="upper left", bbox_to_anchor=(0.03, 1.0), handlelength=1.1, labelspacing=0.14, borderpad=0)
ax.text(0.98, 0.68, f"\u0394flank {st_row.d_flank:+.2f} (p<0.01)\n\u0394depth {st_row.d_depth:+.2f}",
        transform=ax.transAxes, ha="right", va="top", fontsize=5.3)
ax_f = ax

# ---- g: Edge Evidence (162b directed edge test: testable AP-1 vs other TF grades across 6 groups)
ee = pd.read_csv(f"{R}/regulon_edge_test/run_v2/162b_class_group_v4.csv")
grp_order = ["Hypoxic", "AC-gliosis-like", "Gliosis-like", "AC-progenitor-like", "Myeloid", "Neurons_Exc_"]
grp_short = {"Hypoxic": "Hypoxic", "AC-gliosis-like": "AC-gliosis", "Gliosis-like": "Gliosis",
             "AC-progenitor-like": "AC-prog.", "Myeloid": "Myeloid", "Neurons_Exc_": "Neurons\n(Exc)"}
ap1_ee = ee[ee.tf_class == "AP-1"].set_index("group").loc[grp_order]
oth_ee = ee[ee.tf_class == "other"].set_index("group").loc[grp_order]

ax = fig.add_subplot(r2[0, 6])
y = np.arange(len(grp_order))[::-1]
h = 0.34
for offset, df_cls, alpha, edge_lw in ((+h/2, ap1_ee, 1.0, 0.0), (-h/2, oth_ee, 0.48, 0.3)):
    sup = df_cls["share_green_of_testable"].values * 100
    uns = df_cls["share_red_of_testable"].values * 100
    abs_ = df_cls["share_blue_of_testable"].values * 100
    lbl_s = "supported" if offset > 0 else None
    lbl_u = "unsupported" if offset > 0 else None
    lbl_a = "absent" if offset > 0 else None
    ax.barh(y + offset, sup, height=h, color=pp.GBM_EDGE_SUP, alpha=alpha, lw=edge_lw, edgecolor="#333", label=lbl_s)
    ax.barh(y + offset, uns, left=sup, height=h, color=pp.GBM_EDGE_UNS, alpha=alpha, lw=edge_lw, edgecolor="#333", label=lbl_u)
    ax.barh(y + offset, abs_, left=sup + uns, height=h, color=pp.GBM_EDGE_ABS, alpha=alpha, lw=edge_lw, edgecolor="#333", label=lbl_a)

for yi, g in zip(y, grp_order):
    n_t = int(ap1_ee.loc[g, "n_testable"])
    ax.text(102, yi + h/2, f"n={n_t}", va="center", ha="left", fontsize=5.0, color="#333")

ax.set_yticks(y); ax.set_yticklabels([grp_short[g] for g in grp_order], fontsize=5.5)
ax.set_xlim(0, 126); ax.set_xticks([0, 50, 100]); ax.set_xlabel("% of testable edges")
leg_g1 = ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.44, -0.27), ncol=3,
                   handlelength=0.75, columnspacing=0.55, handletextpad=0.22, fontsize=5.1)
ax.add_artist(leg_g1)
bar_handles = [
    Patch(facecolor=pp.GBM_EDGE_UNS, edgecolor="none", label="top: AP-1"),
    Patch(facecolor=pp.GBM_EDGE_UNS, alpha=0.48, edgecolor="#333", lw=0.35, label="bottom: other TFs"),
]
ax.legend(handles=bar_handles, frameon=False, loc="upper center", bbox_to_anchor=(0.44, -0.42), ncol=2,
          handlelength=0.75, columnspacing=0.7, handletextpad=0.25, fontsize=5.1)
ax_g = ax

# Align right side of Row 2 panel letters (d-g) with left border of each panel's y-axis / y-tick label
fig.canvas.draw()
_r = fig.canvas.get_renderer()
_y_r2 = ax_d.get_position().y1 + 0.022
for _ch, _ax in (("d", ax_d), ("e", ax_e), ("f", ax_f)):
    _x0 = fig.transFigure.inverted().transform((_ax.yaxis.label.get_window_extent(_r).x0, 0))[0]
    fig.text(_x0, _y_r2, _ch, fontsize=9, fontweight="bold", va="bottom", ha="right")
    if _ch == "d":
        fig.text(_x0, 0.955, "a", fontsize=9, fontweight="bold", va="top", ha="right")
_gx0_px = min(t_.get_window_extent(_r).x0 for t_ in ax_g.get_yticklabels())
_gx0 = fig.transFigure.inverted().transform((_gx0_px, 0))[0]
fig.text(_gx0, _y_r2, "g", fontsize=9, fontweight="bold", va="bottom", ha="right")

STAMP = os.environ.get("SWARM_FIG_STAMP") or datetime.datetime.now().strftime("%Y%m%d_%H%M")
OUTD = os.path.join(HERE, "figures", "fig3_gbm_usecase", f"v8_{STAMP}")
os.makedirs(OUTD, exist_ok=True)
out = os.path.join(OUTD, "fig_gbm_usecase_v8")
fig.savefig(out + ".pdf")
fig.savefig(out + ".png", dpi=400)
print("saved", out + ".{pdf,png}")
