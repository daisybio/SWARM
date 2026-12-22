#!/usr/bin/env python
"""157: figure of the BRCA stroma use case (GSE213688 sections M2, M5, M8, M11).
  a  PROGENy JAK-STAT activity of section M2 with the two pathologist stroma classes outlined, in the web tool's map style
     (use_cases/general/map_style.py). Uses the served M2 object when it holds all 1,848 annotated in-tissue spots, else the GEO
     section scored as in backend/scripts/build_geo_visium_section.py (CP10k + log1p, PROGENy, decoupler mlm).
  b  Fibrous vs lymphocyte-rich stroma across sections, as in the tool's cross-section Group Contrast: one row per PROGENy
     pathway, one dot per section (z of the depth-adjusted partial rank correlation against 3,000 Moran spectral surrogates,
     results/145_stroma_controls.csv), black tick = median of the four sections, shaded band |z| <= 1.96.
  c  Lymphocyte control: covariate-adjusted JAK-STAT rank of every fibrous and lymphocyte-rich spot per section
     (results/149_stroma_box_residuals_m2all.csv), given depth (filled) and depth + measured lymphocyte markers (open);
     boxes = quartiles, whiskers = 5-95 %; q = BH q of the depth + markers fit (145).
Drawn at 178 mm width. Output: figures/fig2_brca_stroma/v9_<YYYYMMDD_HHMM>/ (a new folder per run).
"""
import os, sys, datetime, numpy as np, pandas as pd, h5py, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize

A_ = os.path.dirname(os.path.abspath(__file__)); R = f"{A_}/results"
sys.path.insert(0, os.path.join(A_, "..", "..", "general"))
import map_style as ms

STAMP = os.environ.get("SWARM_FIG_STAMP") or datetime.datetime.now().strftime("%Y%m%d_%H%M")
OUT = f"{A_}/figures/fig2_brca_stroma/v9_{STAMP}"
os.makedirs(OUT, exist_ok=True)
MM = 1 / 25.4
LIVE = os.environ.get("SWARM_BRCA_ADATA", "/path/to/SWARM/backend/data/brca_visium/adata.h5ad")
plt.rcParams.update({"font.family": ["Arial", "DejaVu Sans"], "font.size": 6, "axes.labelsize": 6,
                     "xtick.labelsize": 6, "ytick.labelsize": 6, "legend.fontsize": 6, "axes.linewidth": 0.5,
                     "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2, "ytick.major.size": 2,
                     "pdf.fonttype": 42, "ps.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False})
PROGENY_CSV = os.environ.get("SWARM_PROGENY", os.path.join(A_, "..", "..", "..", "backend", "data", "progeny_model_human.csv"))
FIB, IMM = "Tumor stroma fibrous", "Tumor stroma with inflammation"     # exact obs categories
WEB = {"neg": "#257de0", "pos": "#ec4647", "mid": "#9ca3af", "ink": "#191919", "band": "#f1f5f9", "ref": "#666666"}
OUTL = {"fib": "#000000", "imm": "#E6007A"}

# ---- data ----
with h5py.File(LIVE, "r") as f:
    n_live = len(f["obs"]["_index"])
if n_live >= 1848:
    with h5py.File(LIVE, "r") as f:
        codes = f["obs"]["pathologist_annotation"]["codes"][:]
        cats = np.array([c.decode() if isinstance(c, bytes) else c for c in f["obs"]["pathologist_annotation"]["categories"][:]], object)
        xy = f["obsm"]["spatial"][:].astype(float)
        js_map = f["obsm"]["pathway_activity_score_mlm"]["JAK-STAT"][:]
    ann = np.array([cats[i] if i >= 0 else "unlabelled" for i in codes], object)
    print("panel a from the live object,", n_live, "spots")
else:                                                   # old 1,448-spot object: score the GEO section the way the build script does
    import scipy.sparse as sp, anndata as ad, decoupler as dc
    G = f"{R}/140_geo_m2"; STEM = "GSM6592049_M2"
    fm = h5py.File(f"{G}/{STEM}_filtered_feature_bc_matrix.h5", "r")["matrix"]
    X = sp.csc_matrix((fm["data"][:], fm["indices"][:], fm["indptr"][:]), shape=tuple(fm["shape"][:])).T.tocsr()
    bc = np.asarray([b.decode() for b in fm["barcodes"][:]], object)
    sym = np.asarray([b.decode() for b in fm["features"]["name"][:]], object).astype(str)
    tot = np.asarray(X.sum(1)).ravel()
    Xn = sp.diags(1e4 / np.maximum(tot, 1)) @ X; Xn.data = np.log1p(Xn.data)
    A = ad.AnnData(Xn.tocsr(), obs=pd.DataFrame(index=bc.astype(str)), var=pd.DataFrame(index=sym)); A.var_names_make_unique()
    dc.mt.mlm(data=A, net=pd.read_csv(PROGENY_CSV)[["source", "target", "weight"]], verbose=False, raw=False)
    S = A.obsm["score_mlm"]; js_map = np.asarray(S["JAK-STAT"], float)
    pos = pd.read_csv(f"{G}/{STEM}_tissue_positions_list.csv.gz", header=None, index_col=0)
    xy = pos.loc[bc, [5, 4]].values.astype(float)
    ann = pd.read_csv(f"{G}/{STEM}_pathologist_annotations.csv.gz", index_col=0).iloc[:, 0].reindex(bc).fillna("unlabelled").values.astype(object)
    print("panel a from the GEO section (old live object has", n_live, "spots):", len(bc), "spots")
xy = ms.normalise(xy)
ctl = pd.read_csv(f"{R}/145_stroma_controls.csv")
ctl = ctl[ctl.spot_set.eq("all annotated spots")]
rep = ctl[~ctl.pathway.str.startswith("[")]
mex = pd.read_csv(f"{R}/146_lymphocyte_measurement_error.csv")
mex = mex[mex.spot_set.eq("all annotated spots")].set_index("section")
secs = ["M2", "M5", "M8", "M11"]
n_fib, n_imm = int((ann == FIB).sum()), int((ann == IMM).sum())
print("spots", len(ann), "| fibrous", n_fib, "| inflamed", n_imm)

fig = plt.figure(figsize=(178 * MM, 60 * MM))
gs = fig.add_gridspec(1, 3, left=0.025, right=0.99, top=0.95, bottom=0.40, wspace=0.0, width_ratios=[0.88, 1.12, 1.14])
panel_labels = {}

LEG_Y = 0.235                 # top of all three legends, figure fraction: one line under the x-axis labels
# ---- a: map (shared map style) ----
ax = fig.add_subplot(gs[0, 0]); ms.setup_map(ax)
_p = gs[0, 0].get_position(fig)                      # the map reaches down to the legend band (it is height-limited)
ax.set_position([_p.x0 + 0.035, LEG_Y + 0.03, _p.width - 0.04, 0.96 - LEG_Y - 0.03]); ax.set_anchor("W")
cells = ms.hex_cells(xy)
stroma = np.isin(ann, [FIB, IMM])
vmin, vmax = ms.colour_range(js_map[stroma])
sm = ScalarMappable(norm=Normalize(vmin, vmax, clip=True), cmap="YlOrRd"); sm.set_array(js_map[stroma])
cols = np.tile(matplotlib.colors.to_rgba(ms.OTHER_GREY), (len(xy), 1)); cols[stroma] = sm.to_rgba(js_map[stroma])
ms.draw_spots(ax, xy, cells, cols)
cb = ms.colorbar(fig, ax, sm, "JAK-STAT (PROGENy)", shrink=0.70, pad=0.0, location="left", fraction=0.05, aspect=18, use_gridspec=False)
panel_labels["a"] = cb.ax.yaxis.label
nr = (ms.outline(ax, xy, cells, ann == FIB, OUTL["fib"]), ms.outline(ax, xy, cells, ann == IMM, OUTL["imm"]))
print("outline mode", ms.OUTLINE_MODE, "| rings (fibrous, inflamed):", nr, "| colour range %.2f..%.2f" % (vmin, vmax))
n_oth = int((~stroma).sum())
leg = ax.legend(handles=[Line2D([0], [0], color=OUTL["fib"], lw=1.0, label=f"fibrous stroma ({n_fib} spots)"),
                   Line2D([0], [0], color=OUTL["imm"], lw=1.0, label=f"lymphocyte-rich stroma ({n_imm} spots)"),
                   Patch(facecolor=ms.OTHER_GREY, edgecolor="none", label=f"tumor, adipose, other ({n_oth} spots)")],
          title=f"BRCA section M2 ({len(xy):,} spots)", alignment="left", title_fontproperties={"size": 6},
          loc="upper left", bbox_to_anchor=(gs[0, 0].get_position(fig).x0 + 0.03, LEG_Y), bbox_transform=fig.transFigure, frameon=False, handlelength=1.3, borderaxespad=0.0,
          labelspacing=0.25, handletextpad=0.5, fontsize=5.5)

# ---- b: cross-section group contrast overview (web tool z-plot) ----
zs = rep.pivot(index="pathway", columns="section", values="z_depth")[secs]
med = zs.median(axis=1)
Z = 1.96
def _ui_sort_key(pwy):
    vals = zs.loc[pwy].values
    d = 1 if med[pwy] >= 0 else -1
    same = [v for v in vals if (v > 0 if d > 0 else v < 0)]
    n_strong = sum(1 for v in same if abs(v) > Z)
    return (-n_strong, -len(same), -abs(med[pwy]))
order = sorted(zs.index.tolist(), key=_ui_sort_key)
sub = gs[0, 1].subgridspec(1, 3, width_ratios=[0.19, 0.69, 0.12], wspace=0.0)
ax = fig.add_subplot(sub[0, 1])
ax.axvspan(-Z, Z, color=WEB["band"], zorder=0, lw=0)
for s in (-Z, Z):
    ax.axvline(s, color=WEB["ref"], lw=0.6, ls=(0, (4, 3)), zorder=1)
ax.axvline(0, color="#c2c2c2", lw=0.5, zorder=1)
for i, pwy in enumerate(order):
    z = zs.loc[pwy].values
    c = [WEB["mid"] if abs(v) <= Z else (WEB["neg"] if v < 0 else WEB["pos"]) for v in z]
    ax.scatter(z, np.full(4, i), s=9, c=c, linewidths=0, zorder=3)
    ax.plot([med[pwy]] * 2, [i - 0.33, i + 0.33], color=WEB["ink"], lw=1.0, solid_capstyle="round", zorder=4)
ax.set_yticks(range(len(order)))
ax.set_yticklabels(order)
for t in ax.get_yticklabels():
    if t.get_text() == "JAK-STAT": t.set_fontweight("bold")
ax.set_ylim(len(order) - 0.5, -0.6)
ax.set_ylabel(f"PROGENy pathway ({len(order)})", labelpad=2); ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
lim = float(np.ceil(np.abs(zs.values).max() + 0.3))
ax.set_xlim(-lim, lim)
ax.set_xlabel("z, fibrous vs lymphocyte-rich stroma, given log10 nUMI\n(negative = lower in fibrous)")
ax.legend(handles=[Line2D([0], [0], marker="o", color="none", markerfacecolor=WEB["neg"], markeredgecolor="none", markersize=3.5,
                          label="lower in fibrous"),
                   Line2D([0], [0], marker="o", color="none", markerfacecolor=WEB["pos"], markeredgecolor="none", markersize=3.5,
                          label="higher in fibrous"),
                   Patch(facecolor=WEB["band"], edgecolor=WEB["ref"], linestyle=(0, (2, 1.5)), linewidth=0.5,
                         label="|z| \u2264 1.96 (grey dots)"),
                   Line2D([0], [0], marker="|", color="none", markeredgecolor=WEB["ink"], markersize=6, markeredgewidth=1.0,
                          label="median of 4 sections")],
          title="BRCA four sections", alignment="left", title_fontproperties={"size": 6},
          loc="upper left", bbox_to_anchor=(gs[0, 1].get_position(fig).x0 + 0.02, LEG_Y), bbox_transform=fig.transFigure, ncol=2, frameon=False, handletextpad=0.3, borderaxespad=0.0,
          labelspacing=0.2, columnspacing=0.8, handlelength=1.2, fontsize=5.5)
panel_labels["b"] = ax.yaxis.label
js = zs.loc["JAK-STAT"]
print("JAK-STAT z:", js.round(2).to_dict(), "| pathways with all |z|>1.96 and one sign:",
      [p for p in order if (zs.loc[p].abs() > Z).all() and len(set(np.sign(zs.loc[p]))) == 1])

# ---- c: lymphocyte control as box plots (per-spot values from 149) ----
bx = pd.read_csv(f"{R}/149_stroma_box_residuals_m2all.csv")
sub = gs[0, 2].subgridspec(1, 2, width_ratios=[0.21, 0.79], wspace=0.0)
ax = fig.add_subplot(sub[0, 1])
CF, CL = "#4D4D4D", OUTL["imm"]                         # fibrous / lymphocyte-rich, as the outlines in a
W, OFF = 0.17, (-0.30, -0.11, 0.11, 0.30)               # box width; fib|depth, lymph|depth, fib|+markers, lymph|+markers
spec = [("depth", "fibrous", CF, True), ("depth", "lymphocyte-rich", CL, True),
        ("depth+lymphocyte", "fibrous", CF, False), ("depth+lymphocyte", "lymphocyte-rich", CL, False)]
ymax = 0.0
for i, sec in enumerate(secs):
    for (cov, cl, colr, filled), dx in zip(spec, OFF):
        v = bx[(bx.section == sec) & (bx.covariates == cov) & (bx.stroma == cl)].adj_rank.values
        b = ax.boxplot([v], positions=[i + dx], widths=W, showfliers=False, patch_artist=True, whis=(5, 95),
                       medianprops=dict(color=("white" if filled else colr), lw=0.9),
                       boxprops=dict(facecolor=(colr if filled else "white"), edgecolor=colr, lw=0.6),
                       whiskerprops=dict(color=colr, lw=0.6), capprops=dict(color=colr, lw=0.6))
        ymax = max(ymax, float(np.percentile(v, 95)))
    j = rep[(rep.section == sec) & (rep.pathway == "JAK-STAT")].iloc[0]
    ax.text(i, 0.47, f"q = {j.q_lymph:.3f}", ha="center", va="bottom", fontsize=6,
            color=("black" if j.q_lymph < 0.05 else WEB["ref"]))
ax.axhline(0, color="#c2c2c2", lw=0.5, zorder=0)
ax.set_xticks(range(len(secs)))
ax.set_xticklabels([f"{s}\n{int(rep[rep.section == s].n_fibrous.iloc[0])} vs {int(rep[rep.section == s].n_immune.iloc[0])}" for s in secs])
ax.tick_params(axis="x", length=0)
ax.set_xlim(-0.55, len(secs) - 0.45); ax.set_ylim(-0.50, 0.56)
ax.set_ylabel("JAK-STAT rank adjusted for depth\n(open: and lymphocyte content)", labelpad=0)
ax.legend(handles=[Patch(facecolor=CF, edgecolor=CF, lw=0.6, label="fibrous"),
                   Patch(facecolor=CL, edgecolor=CL, lw=0.6, label="lymphocyte-rich"),
                   Patch(facecolor="#9a9a9a", edgecolor="#9a9a9a", lw=0.6, label="given depth"),
                   Patch(facecolor="white", edgecolor="#4D4D4D", lw=0.6, label="+ lymphocyte content")],
          title="Adjusted rank, fraction of spots", alignment="left", title_fontproperties={"size": 6},
          loc="upper left", bbox_to_anchor=(gs[0, 2].get_position(fig).x0 + 0.04, LEG_Y), bbox_transform=fig.transFigure, ncol=2, frameon=False, handletextpad=0.4, borderaxespad=0.0,
          labelspacing=0.2, columnspacing=0.8, handlelength=1.0, handleheight=0.8, fontsize=5.5)
panel_labels["c"] = ax.yaxis.label
fig.canvas.draw()
_r = fig.canvas.get_renderer()
for _ch, _lbl in panel_labels.items():
    _x0 = fig.transFigure.inverted().transform((_lbl.get_window_extent(_r).x0, 0))[0]
    fig.text(_x0, 0.985, _ch, fontsize=9, fontweight="bold", va="top", ha="right")
print("c: q (+ lymphocyte markers):", {s: round(float(rep[(rep.section == s) & (rep.pathway == "JAK-STAT")].q_lymph.iloc[0]), 3) for s in secs})

fig.savefig(f"{OUT}/fig2_brca_stroma_usecase_v9.pdf")
fig.savefig(f"{OUT}/fig2_brca_stroma_usecase_v9.png", dpi=600)
print("saved", OUT, "(178 x 60 mm, scale 1.00) | outline mode:", ms.OUTLINE_MODE)
r = fig.canvas.get_renderer()
texts = [(t, t.get_window_extent(r)) for t in fig.findobj(matplotlib.text.Text) if t.get_text().strip() and t.get_visible()]
print("text overlaps:", [(a.get_text()[:24], b.get_text()[:24]) for i, (a, ba) in enumerate(texts) for b, bb in texts[i + 1:] if ba.overlaps(bb)])
print("outside figure:", [t.get_text()[:30] for t, b in texts if not (fig.bbox.containsx(b.x0) and fig.bbox.containsx(b.x1)
      and fig.bbox.containsy(b.y0) and fig.bbox.containsy(b.y1))])
