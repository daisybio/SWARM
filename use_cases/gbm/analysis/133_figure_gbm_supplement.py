#!/usr/bin/env python
"""[133: supplementary figure for the GBM use case (Fig. S1)]
  a  AP-1 along the global injury axis within the four developmental-like states, at10_4a (results/50b_gradient_profiles_axis.csv, axis A_RNA)
  b  rho(distance, AP-1) in the three primary states of at10_4a: raw, given the injury axis, given axis + ATAC QC, given axis + RNA AP-1/HIF + QC (results/33_ap1_given_axis.csv, reference tg_d_hot_progeny)
  c  within-state rho(AC-lineage axis, relative AP-1) with 95% CI, 13 state x tumour groups (results/33_within_state_rho.csv); line = pooled partial rho (Fisher z weighted by n-3)
Run (login node, light): OMP_NUM_THREADS=2 python -I 133_figure_gbm_supplement.py | tee results/133_figure_gbm_supplement.log"""
import os, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
MM = 25.4
plt.rcParams.update({"font.family": ["Liberation Sans", "Arial", "DejaVu Sans"], "font.size": 6, "axes.labelsize": 6, "xtick.labelsize": 5.5, "ytick.labelsize": 5.5, "axes.linewidth": 0.5,
                     "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2, "ytick.major.size": 2, "legend.fontsize": 5.5, "pdf.fonttype": 42, "ps.fonttype": 42,
                     "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 0.5})
OI = {"vermillion": "#D55E00", "blue": "#0072B2", "sky": "#56B4E9", "orange": "#E69F00", "green": "#009E73", "grey": "#8C8C8C", "light": "#C9C9C9"}
STY = {"AC-progenitor-like": (OI["sky"], "-"), "AC-gliosis-like": (OI["orange"], "-"), "Hypoxic": (OI["vermillion"], "-"), "Gliosis-like": ("#CC79A7", "-"),
       "OPC-like": (OI["green"], "-"), "OPC-NPC-like": (OI["green"], "--"), "OPC-neuronal-like": (OI["green"], "-."), "NPC-neuronal-like": (OI["green"], ":")}
def letter(ax, s): ax.text(-0.02, 1.07, s, transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom", ha="right")
fig, axs = plt.subplots(1, 3, figsize=(183 / MM, 62 / MM), gridspec_kw=dict(left=0.07, right=0.99, bottom=0.2, top=0.84, wspace=0.55, width_ratios=[1.0, 1.0, 1.15]))

# a: developmental-like states, global axis
ax = axs[0]; pa = pd.read_csv("results/50b_gradient_profiles_axis.csv")
for k in ["OPC-like", "OPC-NPC-like", "OPC-neuronal-like", "NPC-neuronal-like"]:
    d = pa[pa.state == k]; c, ls = STY[k]; ax.plot(d.bin + 1, d.mean_ap1_centred, color=c, ls=ls, marker="o", ms=2.2, lw=0.9, label=f"{k} (rho {d.rho.iloc[0]:+.2f})")
ax.axhline(0, color=OI["light"], lw=0.5); ax.set_xticks(range(1, 6)); ax.set_xticklabels(["lowest", "2", "3", "4", "highest"], fontsize=5); ax.set_xlabel("position on the global injury axis, equal-count bins")
ax.set_ylabel("relative AP-1 (z), state-centred"); ax.set_title("Developmental-like states, global axis, at10_4a", fontsize=6, loc="left", pad=3); letter(ax, "a"); ax.legend(frameon=False, loc="upper left", handletextpad=0.3, borderaxespad=0.1, fontsize=4.8)

# b: raw vs partial correlations
ax = axs[1]; g = pd.read_csv("results/33_ap1_given_axis.csv"); g = g[(g["sample"] == "at10_4a") & (g.reference == "tg_d_hot_progeny")].set_index("state")
cols = [("rho_d_AP1", "raw", OI["grey"]), ("partial_given_axis", "given axis", OI["blue"]), ("partial_given_axis_qc", "axis + ATAC QC", OI["sky"]), ("partial_given_axis_rna_qc", "axis + RNA AP-1/HIF + QC", OI["vermillion"])]
PRIM = ["AC-progenitor-like", "AC-gliosis-like", "Hypoxic"]
for i, st in enumerate(PRIM):
    y = len(PRIM) - 1 - i; v = [g.loc[st, c] for c, _, _ in cols]; ax.plot([min(v), max(v)], [y, y], color=OI["light"], lw=1.2, zorder=1)
    for (c, lab, col), val in zip(cols, v): ax.scatter(val, y, s=14, color=col, zorder=3, linewidths=0, label=lab if i == 0 else None)
    ax.text(0.02, y + 0.28, f"{g.loc[st, 'partial_given_axis'] / g.loc[st, 'rho_d_AP1'] * 100:.0f}% remain after axis", fontsize=4.6, color="#444", transform=ax.get_yaxis_transform())
ax.axvline(0, color=OI["grey"], lw=0.4); ax.set_yticks(range(len(PRIM))); ax.set_yticklabels(PRIM[::-1]); ax.set_ylim(-0.6, len(PRIM) - 0.2); ax.set_xlim(-0.6, 0.62); ax.set_xticks([-0.6, -0.4, -0.2, 0]); ax.set_xlabel("Spearman rho, distance vs AP-1")
ax.set_title("Controls for the injury axis, at10_4a", fontsize=6, loc="left", pad=3); letter(ax, "b"); ax.legend(frameon=False, loc="lower right", handletextpad=0.2, borderaxespad=0.0, fontsize=4.6, labelspacing=0.25)

# c: within-state rho(axis, AP-1), AC-lineage axis
ax = axs[2]; w = pd.read_csv("results/33_within_state_rho.csv"); w = w[(w.family == "AP-1") & (w.axis == "AC lineage") & (w.measure == "relative")].reset_index(drop=True)
order = {"at10_4a": 0, "at10_2a": 1, "at3_3c": 2, "at11_1a": 3}; w["o"] = w["sample"].map(order); w = w.sort_values(["o", "state"]).reset_index(drop=True)
for i, r in w.iterrows():
    y = len(w) - 1 - i; c = STY[r.state][0]; ax.plot([r.lo, r.hi], [y, y], color=c, lw=0.8); ax.scatter(r.rho_partial, y, s=7 + 30 * np.sqrt(r.n / 3000), color=c, zorder=3, linewidths=0)
z = np.arctanh(w.rho_partial.clip(-.999, .999)); wt = w.n - 3; pooled = float(np.tanh((z * wt).sum() / wt.sum())); ax.axvline(pooled, color="#444", lw=0.6, ls="--"); ax.axvline(0, color=OI["grey"], lw=0.4)
ax.set_yticks(range(len(w))); ax.set_yticklabels([f"{r['sample']}  {r.state}" for _, r in w.iloc[::-1].iterrows()], fontsize=4.4); ax.set_xlabel("partial rho (injury axis, AP-1), 95% CI"); ax.set_xlim(-0.25, 0.7)
ax.text(pooled + 0.01, -0.9, f"pooled {pooled:+.2f}", fontsize=4.8, color="#444"); ax.set_ylim(-1.2, len(w) - 0.4); ax.set_title(f"Within-state rho, AC-lineage axis ({len(w)}/{len(w)} > 0)", fontsize=6, loc="left", pad=3); letter(ax, "c")
print("pooled", round(pooled, 3), "groups", len(w), "all positive", bool((w.rho_partial > 0).all()))
os.makedirs("figures/paper_draft", exist_ok=True); fig.savefig("figures/paper_draft/fig_gbm_supplement_draft.pdf", dpi=300); fig.savefig("figures/paper_draft/fig_gbm_supplement_draft.png", dpi=300)
print("saved figures/paper_draft/fig_gbm_supplement_draft.{pdf,png} (183 x 62 mm)")
