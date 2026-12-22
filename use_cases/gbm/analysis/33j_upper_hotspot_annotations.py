#!/usr/bin/env python
"""[33j: lookup, no new statistics. How do the authors' own annotations label the unannotated upper hypoxia hotspot of at10_4a?]
Inputs: the authors' processed Visium object (02_processed_data/.../AT10-BRA-5-FO-1_1.h5ad, obs: histopath = top IvyGAP class, top_niche = their
spatial niche, c2l_top_coarse / c2l_top_state = top cell2location type / state) and the spot cache of 32_axis_prep.py (upper_hotspot of script 30,
hot_progeny = top-10% measured PROGENy Hypoxia, zone = annotated necrotic zone, ivy_* = IvyGAP overlap fractions).
Output: counts and shares per spot group (upper hotspot / rest of the top-10% hotspot / annotated zone / all other spots).
Run (login node, light): OMP_NUM_THREADS=2 python -I 33j_upper_hotspot_annotations.py | tee results/33j_upper_hotspot_annotations.log"""
import h5py, numpy as np, pandas as pd
D = "/path/to/swarm_data"
t = pd.read_parquet(f"{D}/03_job_data/gbm_axis/spots_at10_4a.parquet")
def col(g, k):
    x = g[k]
    if isinstance(x, h5py.Group):                                              # categorical: codes + categories
        cats = np.array([c.decode() if isinstance(c, bytes) else str(c) for c in x["categories"][:]]); codes = x["codes"][:]
        return np.where(codes >= 0, cats[np.clip(codes, 0, None)], "NA")
    v = x[:]; return np.array([s.decode() if isinstance(s, bytes) else s for s in v])
with h5py.File(f"{D}/02_processed_data/human_brain_glioblastoma/visium/AT10-BRA-5-FO-1_1.h5ad", "r") as f:
    o = f["obs"]; idx = col(o, "_index")
    ann = pd.DataFrame({k: col(o, k) for k in ["histopath", "top_niche", "c2l_top_coarse", "c2l_top_state", "in_tissue"]}, index=idx)
common = t.index.intersection(ann.index)
print(f"spot cache {len(t)} spots, authors' object {len(ann)} spots, matched by barcode {len(common)}")
if len(common) < 0.95 * len(t):                                                # cache index may carry a suffix; try the bare barcode
    ann.index = ann.index.str.replace(r"^.*?([ACGT]{16}-\d+).*$", r"\1", regex=True); t2 = t.copy(); t2.index = t2.index.str.replace(r"^.*?([ACGT]{16}-\d+).*$", r"\1", regex=True)
    common = t2.index.intersection(ann.index); t = t2; print(f"  after stripping to bare barcodes: matched {len(common)}")
t = t.loc[common]; ann = ann.loc[common]
up, hot, zone = t.upper_hotspot.astype(bool).values, t.hot_progeny.astype(bool).values, t.zone.astype(bool).values
grp = np.where(up, "upper hotspot", np.where(hot, "rest of top-10% hotspot", np.where(zone, "annotated necrotic zone", "all other spots")))
order = ["upper hotspot", "rest of top-10% hotspot", "annotated necrotic zone", "all other spots"]
print("spots per group:", {g: int((grp == g).sum()) for g in order}, "| upper hotspot inside the annotated zone:", int((up & zone).sum()))
pd.set_option("display.width", 220); pd.set_option("display.max_columns", 20); pd.set_option("display.max_rows", 60)
rows = []
for k in ["top_niche", "histopath", "c2l_top_coarse"]:
    ct = pd.crosstab(ann[k].values, grp)[order]; sh = (ct / ct.sum()).round(3)
    print(f"\n=== {k}: share of spots per group (counts in brackets)")
    print(pd.DataFrame({g: [f"{sh.loc[i, g]:.2f} ({ct.loc[i, g]})" for i in ct.index] for g in order}, index=ct.index).loc[ct["upper hotspot"].sort_values(ascending=False).index].to_string())
    for i in ct.index:
        rows.append(dict(annotation=k, label=i, **{f"n_{g}": int(ct.loc[i, g]) for g in order}, **{f"share_{g}": float(sh.loc[i, g]) for g in order}))
ivy = [c for c in t.columns if c.startswith("ivy_")]
m = pd.DataFrame({g: t.loc[grp == g, ivy].mean() for g in order}).round(3)
print("\n=== mean IvyGAP overlap fraction per group (authors' histopathology annotation)"); print(m.to_string())
pd.DataFrame(rows).to_csv("results/33j_upper_hotspot_annotations.csv", index=False)

# part 2: medians of existing spot values from the 32 cache, no new method.
# Groups: upper hotspot / the whole annotated necrotic zone (41 spots, whether in the hotspot or not) / all other spots.
# c2l shares = a state's cell2location abundance over the sum of all states in the spot.
types = [c for c in t.columns if c.startswith("c2l_") and c not in ("c2l_axis", "c2l_axis_AC", "c2l_malignant_frac", "c2l_injury_frac")]
share = t[types].div(t[types].sum(1), axis=0)
g2 = np.where(up, "upper hotspot", np.where(zone, "annotated necrotic zone", "all other spots")); order2 = ["upper hotspot", "annotated necrotic zone", "all other spots"]
vals = pd.DataFrame({"UMI per spot (nUMI)": t.nUMI, "distance to tissue edge (pitches)": t.d_edge, "PROGENy Hypoxia (measured)": t.progeny_hypoxia,
                     "HIF target read-out (measured)": t.prog_hif_readout, "gliosis program without HIF genes (measured)": t.prog_gliosis_noHIF,
                     "immediate-early genes (measured)": t.prog_ieg, "c2l share Hypoxic": share["c2l_Hypoxic"], "c2l share Gliosis-like": share["c2l_Gliosis-like"],
                     "c2l share AC-gliosis-like": share["c2l_AC-gliosis-like"], "c2l share AC-progenitor-like": share["c2l_AC-progenitor-like"],
                     "c2l malignant fraction": t.c2l_malignant_frac})
med = pd.DataFrame({g: vals[g2 == g].median() for g in order2}).round(3)
print(f"\n=== part 2: medians per group (n: {dict((g, int((g2 == g).sum())) for g in order2)}); program scores are z over the sample's spots")
print(med.to_string()); med.to_csv("results/33j_upper_hotspot_scores.csv")
