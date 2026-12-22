#!/usr/bin/env python
"""155: supplementary figures of the GBM use case.
  S3  fig_gbm_supp_S3_ap1_celltype  AP-1 per cell type, matched on ATAC depth and TSS fraction, with the balance check of the matching
  S4  fig_gbm_supp_S4_forest8       within-state association for the full grid of 8 states x 4 sections, with p-values
  fig_gbm_supp_sponge_ladder        SPONGE ceRNA control ladder (raw, adjusted for cell2location, adjusted for Tangram, within strata);
                                    not part of the supplement, its last column is Fig. S2
Drawn at 178 mm width, PDF and PNG. Run: python 155_figure_gbm_supplement.py
"""
import os, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

LOCAL = "/path/to/swarm_data"
D = LOCAL if os.path.isdir(f"{LOCAL}/03_job_data/gbm_axis") else "/path/to/swarm_data"
D3 = f"{D}/03_job_data"; AX = f"{D3}/gbm_axis"; SP = f"{D3}/gbm_sponge_tcga_test"
HERE = os.path.dirname(os.path.abspath(__file__))
R = f"{HERE}/results"; OUT = f"{HERE}/figures/paper_draft"
os.makedirs(OUT, exist_ok=True)
MM = 25.4
SUPP_LADDER = False   # True -> the SPONGE ladder becomes a numbered supplementary figure; see the docstring
print(f"data root: {D}")

plt.rcParams.update({"font.family": ["Liberation Sans", "Arial", "DejaVu Sans"], "font.size": 6,
    "axes.labelsize": 7, "xtick.labelsize": 6, "ytick.labelsize": 6, "legend.fontsize": 6,
    "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
    "xtick.major.size": 2, "ytick.major.size": 2, "pdf.fonttype": 42, "ps.fonttype": 42,
    "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 0.6})
OI = {"vermillion": "#D55E00", "blue": "#0072B2", "sky": "#56B4E9", "orange": "#E69F00",
      "green": "#009E73", "grey": "#8C8C8C", "light": "#C9C9C9", "purple": "#CC79A7", "yellow": "#F0E442"}
# same state colours as 153/154 (STY), extended to the five secondary states 154 does not show
STY = {"AC-progenitor-like": OI["sky"], "AC-gliosis-like": OI["orange"], "Hypoxic": OI["vermillion"],
       "Gliosis-like": OI["purple"], "OPC-like": OI["green"], "OPC-NPC-like": "#1B7F66",
       "OPC-neuronal-like": "#4FA38C", "NPC-neuronal-like": "#7F5A3C"}
PRIM = ["AC-progenitor-like", "AC-gliosis-like", "Hypoxic"]
SEC = ["Gliosis-like", "OPC-like", "OPC-NPC-like", "OPC-neuronal-like", "NPC-neuronal-like"]
ROWS = PRIM + SEC
secs = ["at10_4a", "at10_2a", "at3_3c", "at11_1a"]


def letter(ax, s, dx=-0.02, dy=1.03):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom", ha="right")


def save(fig, stem, note):
    fig.savefig(f"{OUT}/{stem}.pdf"); fig.savefig(f"{OUT}/{stem}.png", dpi=400)
    plt.close(fig)
    print(f"saved {OUT}/{stem}.{{pdf,png}}  ({note})")


# ===================================================================== S3: AP-1 per cell type (153 d)
m = pd.read_csv(f"{R}/33i_ap1_by_celltype_depth_matched.csv")
m = m[m.ranked].sort_values("AP1_matched_diff").reset_index(drop=True)
print(f"S3: {len(m)} ranked cell types ({int(m.malignant.sum())} malignant)")

figS1 = plt.figure(figsize=(178 / MM, 94 / MM))
gs = figS1.add_gridspec(1, 3, width_ratios=[62, 6, 44], wspace=0.0,
                        left=0.215, right=0.985, top=0.845, bottom=0.115)
y = np.arange(len(m))
axA = figS1.add_subplot(gs[0, 0])
cols = [OI["blue"] if k else OI["sky"] for k in m.malignant]
axA.errorbar(m.AP1_matched_diff, y, xerr=m.AP1_matched_ci, fmt="none", ecolor=OI["grey"],
             elinewidth=0.6, capsize=0, zorder=1)
axA.scatter(m.AP1_matched_diff, y, c=cols, s=20, zorder=3, linewidths=0.4, edgecolors="white")
axA.scatter(m.AP1_unmatched_diff, y, marker="|", s=26, color="#777777", zorder=2, linewidths=0.7)
axA.axvline(0, color=OI["light"], lw=0.6)
axA.set_yticks(y); axA.set_yticklabels(m.type, fontsize=6)
axA.set_ylim(-0.7, len(m) - 0.3)
axA.set_xlabel("AP-1 difference to depth/TSS-matched nuclei (z)")
axA.set_xlim(right=max(axA.get_xlim()[1], 2.25))   # room for the n= column right of the widest CI
for i, row in m.iterrows():
    axA.text(0.995, i, f"n={int(row.n):,}", transform=axA.get_yaxis_transform(),
             ha="right", va="center", fontsize=6, color="#555555")
letter(axA, "a", dx=-0.285, dy=1.075)
hA = [Line2D([0], [0], marker="o", ls="none", color=OI["blue"], ms=3.6, label="malignant state"),
      Line2D([0], [0], marker="o", ls="none", color=OI["sky"], ms=3.6, label="non-malignant type"),
      Line2D([0], [0], marker="|", ls="none", color="#777777", ms=4.5, mew=0.9, label="unmatched difference"),
      Line2D([0], [0], color=OI["grey"], lw=0.6, label="95% CI (matched)")]
axA.legend(handles=hA, frameon=False, loc="upper left", handletextpad=0.4,
           borderaxespad=0.3, labelspacing=0.3)

axB = figS1.add_subplot(gs[0, 2], sharey=axA)
for key, c, lab in (("frags", OI["vermillion"], "log fragments"), ("tss", OI["green"], "TSS fraction")):
    axB.scatter(np.abs(m[f"smd_{key}_before"]), y, s=15, facecolors="none", edgecolors=c, linewidths=0.7, zorder=2)
    axB.scatter(np.abs(m[f"smd_{key}_after"]), y, s=15, color=c, linewidths=0, zorder=3)
    for i in y:
        axB.plot([abs(m[f"smd_{key}_before"][i]), abs(m[f"smd_{key}_after"][i])], [i, i],
                 color=c, lw=0.4, alpha=0.45, zorder=1)
axB.axvline(0.1, color=OI["grey"], lw=0.5, ls="--")
# the dashed line sits on the 0.1 tick, so it needs no label of its own (one used to overlap the bottom row)
axB.set_xlabel("|standardised mean difference|")
axB.set_xscale("symlog", linthresh=0.01); axB.set_xlim(-0.002, 3)
axB.set_xticks([0, 0.01, 0.1, 1]); axB.set_xticklabels(["0", "0.01", "0.1", "1"])
axB.tick_params(axis="y", left=False, labelleft=False)
axB.spines["left"].set_visible(False)
letter(axB, "b", dx=-0.03, dy=1.075)
hB = [Line2D([0], [0], marker="o", ls="none", mfc="none", mec="#444444", ms=3.4, mew=0.7, label="before matching"),
      Line2D([0], [0], marker="o", ls="none", color="#444444", ms=3.4, label="after matching"),
      Line2D([0], [0], color=OI["vermillion"], lw=1.2, label="log fragments"),
      Line2D([0], [0], color=OI["green"], lw=1.2, label="TSS fraction")]
axB.legend(handles=hB, frameon=False, loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2,
           handletextpad=0.4, borderaxespad=0.0, labelspacing=0.3, columnspacing=1.2)
save(figS1, "fig_gbm_supp_ap1_celltype", "178 x 92 mm, scale 1.00")


# ===================================================================== S2: full 8-state forest (153 f, full)
t33 = pd.read_csv(f"{R}/33e_ap1_replication_progeny_necrosis.csv")
t33 = t33[t33.reference == "progeny_top10"]
figS2 = plt.figure(figsize=(178 / MM, 84 / MM))
sub = figS2.add_gridspec(1, 4, wspace=0.10, left=0.148, right=0.995, top=0.855, bottom=0.145)
fax = []
n_tested = n_neg = n_sig = 0
for k, s in enumerate(secs):
    ax = figS2.add_subplot(sub[0, k], sharey=fax[0] if fax else None); fax.append(ax)
    dd = t33[t33["sample"] == s].set_index("state")
    nlp = f"{AX}/ap1_region_null_{s}.parquet"
    nl = pd.read_parquet(nlp) if os.path.exists(nlp) else None
    for i, st in enumerate(ROWS):
        yy = len(ROWS) - 1 - i
        if st not in dd.index or dd.loc[st, "n"] < 50: continue
        row = dd.loc[st]; c = STY[st]
        n_tested += 1; n_neg += int(row.rho_d_AP1 < 0); n_sig += int(row.p_region < 0.05)
        if nl is not None and (nl.state == st).any():
            q = np.percentile(nl[nl.state == st].rho, [5, 50, 95]); approx = False
        else:
            q = [row.null_mean - 1.645 * row.null_sd, row.null_mean,
                 row.null_mean + 1.645 * row.null_sd]; approx = True
        ax.plot([q[0], q[2]], [yy, yy], color=OI["light"], lw=3.6, solid_capstyle="butt", zorder=1)
        ax.plot([q[1]] * 2, [yy - 0.22, yy + 0.22], color="#707070", lw=0.5, zorder=2)
        if approx:
            ax.plot([q[0], q[2]], [yy, yy], color="#707070", lw=0.4, ls="--", zorder=2)
        sig = row.p_region < 0.05
        ax.scatter(row.rho_d_AP1, yy, s=24, facecolors=c if sig else "white", edgecolors=c, lw=0.9, zorder=4)
        ax.scatter(row.rho_d_neutral, yy, marker="D", s=9, color="#555555", zorder=3, lw=0)
        ax.text(1.44, yy, f"{row.p_region:.3f}", ha="right", va="center", fontsize=6,
                color="#222222" if sig else "#777777")
    ax.axvline(0, color=OI["grey"], lw=0.4)
    ax.set_xlim(-0.95, 1.50); ax.set_xticks([-0.5, 0, 0.5])
    ax.set_xticklabels(["\u22120.5", "0", "0.5"])
    ax.set_ylim(-0.7, len(ROWS) - 0.3)
    ax.axhline(len(SEC) - 0.5, color=OI["light"], lw=0.5, ls=":")
    ax.set_title(s + ("  (control)" if s == "at11_1a" else ""), fontsize=6, loc="left", pad=3)
    ax.text(1.44, len(ROWS) - 0.45, "$p$", ha="right", va="center", fontsize=6, color="#555555")
    ax.spines["right"].set_visible(False)
    if k == 0:
        ax.set_yticks(range(len(ROWS))); ax.set_yticklabels(ROWS[::-1], fontsize=6)
        for tl, st_ in zip(ax.get_yticklabels(), ROWS[::-1]): tl.set_color(STY[st_])
    else:
        ax.tick_params(axis="y", left=False, labelleft=False)
print(f"S2: {n_tested} testable state-section pairs, {n_neg} negative, {n_sig} with region p < 0.05")
fax[1].set_xlabel(r"Spearman $\rho$, distance to hotspot vs AP-1", x=1.06)
hF = [Line2D([0], [0], marker="o", ls="none", color="#444444", ms=3.6, label="observed $\\rho$, $p<0.05$"),
      Line2D([0], [0], marker="o", ls="none", mfc="white", mec="#444444", mew=0.9, ms=3.6, label="observed $\\rho$, n.s."),
      Line2D([0], [0], marker="D", ls="none", color="#555555", ms=2.6, label="comparison motif set"),
      Line2D([0], [0], color=OI["light"], lw=3.2, label="5\u201395% of 300 random regions"),
      Line2D([0], [0], color="#707070", lw=0.6, ls="--", label="normal approximation (no region draws)")]
figS2.legend(handles=hF, frameon=False, ncol=5, loc="lower center", bbox_to_anchor=(0.55, -0.005),
             handletextpad=0.4, columnspacing=1.1, fontsize=6)
save(figS2, "fig_gbm_supp_forest8", "178 x 84 mm, scale 1.00")


# ===================================================================== S3: SPONGE control ladder (153 j)
fam = pd.read_csv(f"{R}/113_module_families.csv")
fam = fam.set_index(fam.columns[0])["family"]
dd_ = pd.read_csv(f"{R}/110_module_target_rho.csv")
w = pd.read_csv(f"{R}/146_within_strata_modules_vs_axes.csv")
FC = {1: "#B2182B", 2: "#2166AC"}
rng2 = np.random.default_rng(152)
TT = {"AP1_motif": "AP-1 accessibility", "injury_A_RNA": "injury axis (RNA)", "hypoxia": "hypoxia (PROGENy)"}
TN = {"AP1_motif": "AP-1 motif (mapped)", "injury_A_RNA": "injury axis A_RNA (mapped)",
      "hypoxia": "hypoxia (PROGENy)"}
VN = {"raw": "raw", "adj_nuis_c2l": "adj. c2l", "adj_nuis_tangram": "adj. Tangram"}
stages = list(VN.values()) + ["within strata"]

figS3 = plt.figure(figsize=(178 / MM, 72 / MM))
gl = figS3.add_gridspec(1, 3, wspace=0.09, left=0.072, right=0.995, top=0.90, bottom=0.235)
axs_ = [figS3.add_subplot(gl[i]) for i in range(3)]
for i, (ax, (tk, tl)) in enumerate(zip(axs_, TT.items())):
    s = (dd_[dd_.target == TN[tk]].assign(stage=lambda x: x.version.map(VN))
         .dropna(subset=["stage"]).pivot(index="module", columns="stage", values="rho"))
    s["within strata"] = w[w.target == tk].set_index("module").pooled_consensus
    s["family"] = s.index.map(fam)
    for f in (1, 2):
        h = s[s.family == f]; off = -0.13 if f == 1 else 0.13
        for j, st in enumerate(stages):
            ax.scatter(j + off + rng2.uniform(-0.07, 0.07, len(h)), h[st], s=5, color=FC[f],
                       alpha=0.5, edgecolor="none", rasterized=True)
        ax.plot([j + off for j in range(4)], [h[st].median() for st in stages], color=FC[f],
                lw=1.3, marker="o", ms=3.2, zorder=4,
                label=f"family {f} (n = {len(h)})" if i == 0 else None)
        if i == 0:
            print(f"S3 {tk} family {f}: medians " +
                  ", ".join(f"{st} {h[st].median():+.2f}" for st in stages))
    ax.axhline(0, color="black", lw=0.5)
    ax.set_xticks(range(4)); ax.set_xticklabels(stages, rotation=35, ha="right")
    ax.set_xlim(-0.55, 3.55); ax.set_ylim(-0.72, 0.72)
    ax.set_title(tl, fontsize=7, pad=3)
    if i > 0:
        ax.tick_params(labelleft=False, axis="y", length=0); ax.spines["left"].set_visible(False)
    else:
        letter(ax, "a", dx=-0.09, dy=1.055)
axs_[0].set_ylabel(r"$\rho$, module score vs. target")
axs_[0].legend(frameon=False, loc="lower left", handlelength=1.3, labelspacing=0.3, borderaxespad=0.3)
save(figS3, "fig_gbm_supp_sponge_ladder", "178 x 72 mm, scale 1.00")

# ---- skipped panel, reported explicitly
need = [f"{SP}/dissociated/at10_4a_dissociated_aucell_sponge_scores.csv",
        f"{SP}/mapped/at10_4a_mapped_sponge_modules.json"]
missing = [p for p in need if not os.path.exists(p)]
if missing:
    print("SKIPPED: SPONGE ceRNA family maps (153 panel i) -- missing input(s):")
    for p in missing: print("   ", p)
else:
    print("NOTE: SPONGE score tables are present; the family-map panel can be added to this script.")
