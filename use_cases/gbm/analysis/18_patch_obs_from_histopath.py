#!/usr/bin/env python
"""Make histopath_overlap visible in the SWARM tool.
Adds obs columns histopath_overlap__<class> (fractions) and necrotic_zone (0/1: max of Necrosis/Perinecrotic zone/Pseudopalisading >= 0.5) to a COPY of
the dissociated and mapped h5ad (mapped gets them via barcode from the dissociated object) and to the GeoJSON properties.
Usage: 18_patch_obs_from_histopath.py <sample> [<src_swarm_outputs_dir> [<dst_root>]]
  default: source = live data, dst_root = 03_job_data/gbm_obs_patch  ->  <dst_root>/gbm_<sample>_{dissociated,mapped}/ (hexagons.geojson + h5ad + the other pipeline files, copied)
  If histopath_overlap is missing or all zero the folders are only copied (no columns added)."""
import sys, re, json, os, shutil, numpy as np, pandas as pd, anndata as ad
S = sys.argv[1]; L = "/path/to/swarm_data/04_live/data"; SRC = sys.argv[2] if len(sys.argv) > 2 else None; O = sys.argv[3] if len(sys.argv) > 3 else "/path/to/swarm_data/03_job_data/gbm_obs_patch"
def srcdir(stage): return f"{SRC}/{S}_{stage}" if SRC else f"{L}/gbm_{S}_{stage}"
Z = ["Necrosis", "Perinecrotic zone", "Pseudopalisading cells around necrosis"]
d = ad.read_h5ad(f"{srcdir('dissociated')}/{S}_dissociated_swarm_tool.h5ad"); ho = d.obsm["histopath_overlap"] if "histopath_overlap" in d.obsm else None
if ho is None or not np.asarray(ho, float).any():
    print(S, "no (non-zero) histopath_overlap: folders copied unchanged")
    for stage in ["dissociated", "mapped"]: shutil.copytree(srcdir(stage), f"{O}/gbm_{S}_{stage}", dirs_exist_ok=True)
    sys.exit(0)
cols = {f"histopath_overlap__{re.sub(r'[^0-9A-Za-z]+', '_', c).strip('_')}": np.asarray(ho[c], float) for c in ho.columns}
cols["necrotic_zone"] = (ho[[c for c in Z if c in ho.columns]].to_numpy(float).max(1) >= .5).astype(int)
tab = pd.DataFrame(cols, index=d.obs_names); print(S, "necrotic_zone spots:", int(tab.necrotic_zone.sum()), "of", len(tab))
for stage in ["dissociated", "mapped"]:
    src = srcdir(stage); dst = f"{O}/gbm_{S}_{stage}"; shutil.copytree(src, dst, dirs_exist_ok=True, ignore=shutil.ignore_patterns("*.h5ad", "hexagons.geojson"))
    h5 = f"{S}_{stage}_swarm_tool.h5ad"; a = d if stage == "dissociated" else ad.read_h5ad(f"{src}/{h5}")
    t = tab.reindex(a.obs_names); assert t.notna().all().all(), "barcodes differ"
    for c in t.columns: a.obs[c] = t[c].values
    a.write_h5ad(f"{dst}/{h5}", compression="lzf")
    g = json.load(open(f"{src}/hexagons.geojson")); rec = tab.to_dict(orient="index")
    for f in g["features"]:
        f["properties"].update({k: (float(v) if k != "necrotic_zone" else int(v)) for k, v in rec[f["properties"]["barcode"]].items()})
    json.dump(g, open(f"{dst}/hexagons.geojson", "w"), separators=(",", ":")); print(stage, "->", dst)
