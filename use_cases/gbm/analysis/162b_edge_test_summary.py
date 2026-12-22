#!/usr/bin/env python
"""[162b: grades of the tested TF -> target edges of 162 (ATAC GRN edge test, at10_4a)]
Reads a 162 run folder (results/regulon_edge_test/run_vN): at10_4a_grn_test_edges.csv (the 850 tested edges) and
<group>/network_edges.csv (network_assembly.R). An edge (TF, target) is taken from the network of its own context
edge_test:<TF>; a tested edge missing there was not graded (the target has motif statistics, but none for the TF's
motifs). Grades as set in network_assembly.R: green (motif in the target's linked peaks + footprint support), red
(motif present, footprint not supported), blue (the TF's motif absent from the target's peaks), yellow (de novo TF,
inconclusive), gray (the target has no motif statistics at all: no linked peak passed the peak filters, so the edge
cannot be tested; network_assembly.R's 'black' case never occurs). Shares are of all 50 tested edges per TF
(n_tested) and of the testable ones (graded and not gray = green + red + blue + yellow).
Groups not finished yet are skipped, so it can be run on a partial run.
Outputs (in the run folder, never overwritten, next free _vN):
  162b_edges[_vN].csv          one row per group x tested edge: grade or 'not_graded'
  162b_tf_group[_vN].csv       per group x TF: n_tested, n_graded, n per grade, shares
  162b_class_group[_vN].csv    per group x TF class (AP-1 / other): pooled counts and shares
Run: python -I 162b_edge_test_summary.py [run_vN]   (default: newest run)"""
import os, re, sys
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.join(HERE, "results", "regulon_edge_test")
GRADES = ["green", "yellow", "red", "blue", "black", "gray"]
RANK = {g: i for i, g in enumerate(GRADES)}
AP1 = {"FOSL1", "FOSL2", "FOS", "FOSB", "JUN", "JUNB", "JUND", "ATF3", "BATF", "BATF2", "BATF3"}
GROUP_ORDER = ["Hypoxic", "Myeloid", "Neurons_Exc_", "Gliosis-like", "AC-gliosis-like", "AC-progenitor-like"]


def next_version(folder, stem, ext="csv"):
    """Never overwrite: stem.ext counts as v1, stem_vN.ext as vN; returns the path for the next free number."""
    n = 1 if os.path.exists(os.path.join(folder, f"{stem}.{ext}")) else 0
    for f in os.listdir(folder):
        m = re.fullmatch(re.escape(stem) + r"_v(\d+)\." + re.escape(ext), f)
        if m: n = max(n, int(m.group(1)))
    return os.path.join(folder, f"{stem}_v{n + 1}.{ext}" if n else f"{stem}.{ext}")


def shares(df):
    out = df.copy()
    testable = out["n_graded"] - out["n_gray"]
    out["n_testable"] = testable
    for g in ("green", "red", "blue", "yellow"):
        out[f"share_{g}_of_tested"] = out[f"n_{g}"] / out["n_tested"]
        out[f"share_{g}_of_testable"] = out[f"n_{g}"] / testable.where(testable > 0)
    out["share_graded"] = out["n_graded"] / out["n_tested"]
    return out


runs = sorted((d for d in os.listdir(BASE) if re.fullmatch(r"run_v\d+", d)), key=lambda d: int(d[5:]))
run = sys.argv[1] if len(sys.argv) > 1 else runs[-1]
RUN = os.path.join(BASE, run)
test = pd.read_csv(os.path.join(RUN, "at10_4a_grn_test_edges.csv"))

rows = []
groups = [g for g in GROUP_ORDER if os.path.exists(os.path.join(RUN, g, "network_edges.csv"))]
groups += sorted(g for g in os.listdir(RUN) if os.path.exists(os.path.join(RUN, g, "network_edges.csv")) and g not in groups)
for g in groups:
    e = pd.read_csv(os.path.join(RUN, g, "network_edges.csv"), dtype=str)
    e = e[e["go_id"] == "edge_test:" + e["from"]]
    e = e.assign(rank=e["color"].map(RANK).fillna(len(GRADES))).sort_values("rank").drop_duplicates(["from", "to"])
    m = test.merge(e[["from", "to", "color", "priorTF", "reg_type", "in.prom"]], left_on=["TF", "target"],
                   right_on=["from", "to"], how="left").drop(columns=["from", "to"])
    m["grade"] = m["color"].fillna("not_graded")
    rows.append(m.drop(columns="color").assign(group=g))
if not rows:
    sys.exit(f"No finished group in {RUN}")
edges = pd.concat(rows, ignore_index=True)
edges["tf_class"] = edges["TF"].map(lambda t: "AP-1" if t in AP1 else "other")


def count(df, keys):
    c = df.groupby(keys).agg(n_tested=("target", "size"), n_graded=("grade", lambda s: int((s != "not_graded").sum())))
    for gr in GRADES:
        c[f"n_{gr}"] = df.assign(x=df["grade"] == gr).groupby(keys)["x"].sum().astype(int)
    return shares(c.reset_index())


tf_group = count(edges, ["group", "TF", "tf_class"])
class_group = count(edges, ["group", "tf_class"])
paths = {}
for stem, df in (("162b_edges", edges), ("162b_tf_group", tf_group), ("162b_class_group", class_group)):
    paths[stem] = next_version(RUN, stem); df.to_csv(paths[stem], index=False, float_format="%.4g")

cols = ["n_tested", "n_graded", "n_green", "n_red", "n_blue", "n_yellow", "n_gray", "share_green_of_testable"]
with pd.option_context("display.width", 250, "display.max_rows", 500):
    print(f"Run {run}, groups: {', '.join(groups)}\n")
    print("AP-1 vs other TFs\n", class_group[["group", "tf_class"] + cols].round(3).to_string(index=False))
    print("\nPer TF\n", tf_group[["group", "TF"] + cols].round(3).to_string(index=False))
print("\nwrote", *paths.values(), sep="\n  ")
