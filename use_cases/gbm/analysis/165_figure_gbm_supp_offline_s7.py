#!/usr/bin/env python
"""[165: Supplementary Fig. S7 — Offline GBM validation panels.]
Panel a: Residual Moran's I of 57 JASPAR motif families across 4 GBM sections (c2l covariates).
Panel b: Nucleus-level binned relative AP-1 accessibility along hotspot distance (left) and AC-lineage injury axis (right) in at10_4a.
"""
import os, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "results")
MM = 25.4

plt.rcParams.update({
    "font.family": ["Arial", "DejaVu Sans"],
    "font.size": 7, "axes.labelsize": 7.5, "xtick.labelsize": 6.8, "ytick.labelsize": 6.8,
    "legend.fontsize": 6.5, "axes.linewidth": 0.55, "xtick.major.width": 0.55, "ytick.major.width": 0.55,
    "pdf.fonttype": 42, "ps.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False,
})
OI = {"vermillion": "#D55E00", "blue": "#0072B2", "sky": "#56B4E9", "orange": "#E69F00", "grey": "#8C8C8C", "light": "#C9C9C9"}
STY = {"AC-progenitor-like": OI["sky"], "AC-gliosis-like": OI["orange"], "Hypoxic": OI["vermillion"]}
PRIM = ["AC-progenitor-like", "AC-gliosis-like", "Hypoxic"]
secs = ["at10_4a", "at10_2a", "at3_3c", "at11_1a"]

fig = plt.figure(figsize=(170 / MM, 62 / MM))
gs = fig.add_gridspec(1, 3, width_ratios=[42, 8, 56], left=0.07, right=0.985, top=0.90, bottom=0.22, wspace=0.0)

# Panel a: residual Moran's I across 57 JASPAR families
r = pd.read_csv(f"{R}/43_motif_family_spatial_rank.csv"); r = r[r.covariates == "c2l"]
ax = fig.add_subplot(gs[0, 0]); rng = np.random.default_rng(0)
for i, s in enumerate(secs):
    fam = r[(r.section == s) & (r.source == "JASPAR family") & (r.in_universe.astype(bool))]
    ax.scatter(i + rng.uniform(-0.24, 0.24, len(fam)), fam.resid_I, s=5, color=OI["light"], lw=0, zorder=1)
    a = r[(r.section == s) & (r.family == "AP-1 (ours)")].iloc[0]
    n = r[(r.section == s) & (r.family == "neutral (ours)")].iloc[0]
    ax.scatter(i, a.resid_I, s=26, color=OI["vermillion"], zorder=3, lw=0.45, edgecolors="white")
    ax.scatter(i, n.resid_I, s=22, marker="^", color=OI["blue"], zorder=3, lw=0.45, edgecolors="white")
    ax.text(i + 0.14, a.resid_I, f"#{int(a.rank_resid)}", fontsize=6.8, color=OI["vermillion"], va="center")
ax.set_xticks(range(4)); ax.set_xticklabels(["at10_4a", "at10_2a", "at3_3c", "at11_1a\n(control)"], rotation=20, ha="right")
ax.set_ylabel("Residual Moran's $I$"); ax.set_xlim(-0.55, 3.75); ax.set_ylim(-0.03, 0.42)
ax.scatter([], [], s=5, color=OI["light"], label="57 JASPAR families")
ax.scatter([], [], s=22, color=OI["vermillion"], label="AP-1 (33 motifs)")
ax.scatter([], [], s=20, marker="^", color=OI["blue"], label="comparison (7 motifs)")
ax.legend(frameon=False, loc="upper left", handletextpad=0.25, labelspacing=0.22)
ax.text(-0.14, 1.05, "a", transform=ax.transAxes, fontsize=10, fontweight="bold")

# Panel b: nucleus-level binned profiles (distance | injury axis)
sub = gs[0, 2].subgridspec(1, 2, wspace=0.14)
ph = pd.read_csv(f"{R}/50b_gradient_profiles_hotspot_primary3_20261126.csv")
pa = pd.read_csv(f"{R}/50b_gradient_profiles_axis_primary3_20261126.csv"); pa = pa[pa.state.isin(PRIM)]
axl = fig.add_subplot(sub[0, 0]); axr = fig.add_subplot(sub[0, 1], sharey=axl)
for st in PRIM:
    d = ph[ph.state == st]; c = STY[st]
    axl.fill_between(d.bin + 1, d.null_lo, d.null_hi, color=c, alpha=0.13, lw=0)
    axl.plot(d.bin + 1, d.mean_ap1_centred, color=c, marker="o", ms=3.0, lw=1.1, label=st)
    e = pa[pa.state == st]
    axr.plot(e.bin + 1, e.mean_ap1_centred, color=c, marker="o", ms=3.0, lw=1.1)
for a, ticks, lab in ((axl, ["near", "2", "3", "4", "5", "far"], "Distance bin to hotspot"),
                      (axr, ["low", "2", "3", "4", "high"], "AC-lineage injury axis")):
    a.axhline(0, color=OI["light"], lw=0.5); a.set_xticks(range(1, len(ticks) + 1))
    a.set_xticklabels(ticks); a.set_xlabel(lab)
axl.set_xlim(0.55, 6.45); axr.set_xlim(0.55, 5.45)
for i, st in enumerate(PRIM):
    axl.text(0.03, 0.04 + 0.11 * (2 - i), f"$\\rho$ {ph[ph.state == st].rho.iloc[0]:+.2f}",
             transform=axl.transAxes, fontsize=6.5, color=STY[st], ha="left", va="bottom")
    axr.text(0.97, 0.04 + 0.11 * (2 - i), f"$\\rho$ {pa[pa.state == st].rho.iloc[0]:+.2f}",
             transform=axr.transAxes, fontsize=6.5, color=STY[st], ha="right", va="bottom")
axl.set_ylabel("Relative AP-1 (z), state-centred")
axl.legend(frameon=False, loc="upper right", fontsize=6.2, handlelength=1.2, labelspacing=0.18)
axl.text(-0.20, 1.05, "b", transform=axl.transAxes, fontsize=10, fontweight="bold")
axr.tick_params(labelleft=False); axr.spines["left"].set_visible(False); axr.tick_params(axis="y", length=0)

out_dir = os.path.join(HERE, "figures", "paper_draft")
os.makedirs(out_dir, exist_ok=True)
out = os.path.join(out_dir, "figS7_gbm_offline_validation")
fig.savefig(out + ".pdf"); fig.savefig(out + ".png", dpi=350)
print("saved", out + ".{pdf,png}")
