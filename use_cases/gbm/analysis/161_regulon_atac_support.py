#!/usr/bin/env python
"""[161: ATAC edge-test support of the scored GRN regulons, all four GBM sections]
Runs the pipeline tool SWARM-Nextflow/bin/regulon_atac_support.py per section and ST stage on the pipeline
outputs (03_job_data/gbm_at10_4a and gbm_extra):
  regulons = swarm_outputs/<section>_<stage>/extra/modules/<section>_modules.json (the 20 GRNBoost2 regulons scored by
             AUCell / GSVA / ssGSEA / VIPER), edges = <section>/multiome/grn_evaluation/annotation_coarse/*/network_edges.csv.
Also, independent of the scored regulons, the grade distribution of all AP-1 TF edges in the edge test
(FOSL1, FOSL2, FOS, FOSB, JUN, JUNB, JUND, ATF3, BATF, BATF2, BATF3), as a context for the footprint results (160).
Outputs (results/regulon_atac_support/, never overwritten, next free _vN):
  161_regulon_support[_vN].csv   tool output, all sections and stages stacked (section, stage columns added)
  161_section_summary[_vN].csv   per section x stage, cluster 'all': regulons, targets, testable, green, fractions
  161_ap1_edges[_vN].csv         per section x cluster x AP-1 TF: edges per grade
Run: python -I 161_regulon_atac_support.py"""
import glob, os, re, sys
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SW = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
sys.path.insert(0, "/path/to/SWARM-Nextflow/bin")
import regulon_atac_support as ras  # noqa: E402

J = f"/path/to/swarm_data/03_job_data"
OUT = os.path.join(HERE, "results", "regulon_atac_support"); os.makedirs(OUT, exist_ok=True)
SECTIONS = {"at10_4a": "gbm_at10_4a", "at10_2a": "gbm_extra", "at3_3c": "gbm_extra", "at11_1a": "gbm_extra"}
AP1 = ["FOSL1", "FOSL2", "FOS", "FOSB", "JUN", "JUNB", "JUND", "ATF3", "BATF", "BATF2", "BATF3"]


def next_version(folder, stem, ext="csv"):
    """Never overwrite: stem.ext counts as v1, stem_vN.ext as vN; returns the path for the next free number."""
    n = 1 if os.path.exists(os.path.join(folder, f"{stem}.{ext}")) else 0
    for f in os.listdir(folder):
        m = re.fullmatch(re.escape(stem) + r"_v(\d+)\." + re.escape(ext), f)
        if m: n = max(n, int(m.group(1)))
    return os.path.join(folder, f"{stem}_v{n + 1}.{ext}" if n else f"{stem}.{ext}")


tabs, summ, ap1 = [], [], []
for sec, job in SECTIONS.items():
    edge_files = sorted(glob.glob(f"{J}/{job}/results/{sec}/multiome/grn_evaluation/annotation_coarse/*/network_edges.csv"))
    edges = ras.load_edges(edge_files)
    e = edges[edges["from"].isin(AP1)]
    for (cl, tf), g in e.groupby(["cluster", "from"]):
        ap1.append(dict(section=sec, cluster=cl, tf=tf, n_edges=len(g), **{f"n_{c}": int((g.color == c).sum()) for c in ras.GRADES}))
    for stage in ("dissociated", "mapped"):
        mf = f"{J}/{job}/results/swarm_outputs/{sec}_{stage}/extra/modules/{sec}_modules.json"
        if not os.path.exists(mf): print("missing", mf); continue
        regs = ras.load_regulons(mf); t = ras.summarise(regs, edges); t.insert(0, "stage", stage); t.insert(0, "section", sec)
        tabs.append(t); a = t[t.cluster == "all"]
        summ.append(dict(section=sec, stage=stage, n_clusters_edge_test=len(edge_files), n_regulons=len(regs),
                         n_targets=int(a.n_targets.sum()), n_targets_seed=int(a.n_targets_seed.sum()), n_testable=int(a.n_testable.sum()),
                         n_green=int(a.n_green.sum()), n_red=int(a.n_red.sum()),
                         fraction_targets_tested=a.n_testable.sum() / a.n_targets.sum(),
                         fraction_supported=a.n_green.sum() / a.n_testable.sum() if a.n_testable.sum() else float("nan"),
                         regulons_with_testable_target=int((a.n_testable > 0).sum()),
                         regulators_in_edge_test=int(a.regulator_in_edge_test.sum()),
                         ap1_regulons=",".join(sorted(set(regs) & set(AP1))) or "-"))

paths = {}
for stem, df in (("161_regulon_support", pd.concat(tabs)), ("161_section_summary", pd.DataFrame(summ)), ("161_ap1_edges", pd.DataFrame(ap1))):
    paths[stem] = next_version(OUT, stem); df.to_csv(paths[stem], index=False, float_format="%.6g")
s = pd.DataFrame(summ); a1 = pd.DataFrame(ap1)
with pd.option_context("display.width", 250):
    print(s.round(4).to_string(index=False))
    tot = a1.groupby("tf")[[f"n_{c}" for c in ras.GRADES] + ["n_edges"]].sum()
    tot["fraction_green_of_testable"] = tot.n_green / (tot.n_edges - tot.n_gray)
    print("\nAP-1 TF edges in the edge test, all sections and clusters\n", tot.round(3).to_string())
    print("\nAP-1 edges per section x cluster (green / testable)\n",
          a1.assign(testable=a1.n_edges - a1.n_gray).groupby(["section", "cluster"])[["n_green", "testable"]].sum().to_string())
    top = pd.concat(tabs); top = top[top.cluster == "all"].sort_values("n_testable", ascending=False)
    print("\nRegulons with most testable targets\n", top.head(10)[["section", "stage", "regulon", "n_targets", "n_testable", "n_green", "fraction_supported"]].round(3).to_string(index=False))
print("\nwrote", *paths.values(), sep="\n  ")
