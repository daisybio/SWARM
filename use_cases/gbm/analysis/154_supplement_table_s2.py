#!/usr/bin/env python
"""154: rows of supplementary Table S2 (robustness to the Tangram mapping) from results/26_ap1_across_tangram_variants.csv.
Writes the LaTeX rows to results/154_table_s2_rows.tex and prints the number of mappings with all three primary states negative
and the range of rho for the neutral motif set. Standard library only.
Run: python 154_supplement_table_s2.py
"""
import csv, os
A = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(A, "results", "154_table_s2_rows.tex")
S = ["AC-gliosis-like", "AC-progenitor-like", "Hypoxic"]
P = {"pipeline_default": "pipeline default (unseeded)", "v0_default_seed1": "default, seed 1", "v0_default_seed2": "default, seed 2", "v1_g2": r"$\lambda_{g2}=1$",
     "v2_r1e-6": r"$\lambda_r=10^{-6}$", "v3_r1e-5": r"$\lambda_r=10^{-5}$", "v4_r1e-4": r"$\lambda_r=10^{-4}$", "v5_g2_r1e-5": r"$\lambda_{g2}=1$, $\lambda_r=10^{-5}$",
     "w1_g2_nbr0.5": r"$\lambda_{g2}=1$, neighbourhood 0.5", "w2_g2_nbr2": r"$\lambda_{g2}=1$, neighbourhood 2", "w3_g2_isl1": r"$\lambda_{g2}=1$, cell-type islands 1",
     "w4_g2_isl10": r"$\lambda_{g2}=1$, cell-type islands 10", "w5_g2_moran1": r"$\lambda_{g2}=1$, Moran's I 1", "w6_g2_getis1": r"$\lambda_{g2}=1$, Getis--Ord 1",
     "w7_g2_uniform": r"$\lambda_{g2}=1$, uniform density prior", "w8_g2_nbr1_isl1": r"$\lambda_{g2}=1$, neighbourhood 1, islands 1", "w9_g2_seed2": r"$\lambda_{g2}=1$, seed 2"}
rows = list(csv.DictReader(open(os.path.join(A, "results", "26_ap1_across_tangram_variants.csv"))))
D = {(r["variant"], r["type"]): r for r in rows}; V = list(dict.fromkeys(r["variant"] for r in rows))
out, neg, neu = [], 0, []
for v in V:
    c, allneg = [P.get(v, v)], True
    for s in S:
        x = D[(v, s)]; rho = float(x["rho_AP1"]); allneg &= rho < 0; neu.append(float(x["rho_neutral"]))
        c.append(f"${rho:+.2f}$ & {float(x['p_random_regions_AP1']):.3f}")
    neg += allneg; out.append(" & ".join(c) + r" \\")
open(OUT, "w").write("\n".join(out) + "\n")
print(f"wrote {len(out)} rows to {OUT}\nall three states negative in {neg} of {len(V)} mappings\nneutral rho range {min(neu):+.2f} to {max(neu):+.2f}")
