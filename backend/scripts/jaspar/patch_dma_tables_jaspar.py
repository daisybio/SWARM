#!/usr/bin/env python
"""Add TF, JASPAR_family and JASPAR_class (right after the motif id column) to the differential motif activity tables
(meta['diff_motif_activity_top_motifs']) of existing hexagons.geojson files in 04_live (Lena, 2026-11-27: "patched in all multiome
datasets"). TF is filled from the dataset's own chromVAR table (meta chromvar_moranI) where missing, JASPAR from backend/resources/
jaspar2024_core_hsapiens_annotation.tsv. Only the GeoJSON metadata changes; h5ad / CSV / configs are not touched. Backups:
03_job_data/backup_04_live_20261127_jaspar_dma/<dataset>/hexagons.geojson (only the first run copies). Idempotent.
Run: python patch_dma_tables_jaspar.py [--apply]   (dry run without --apply; log via tee patch_dma_tables_jaspar.log)"""
import sys, os, json, shutil, pandas as pd

APPLY = "--apply" in sys.argv
L = "/nfs/data3/mopitas/SWARM/data/04_live/data"; BK = "/nfs/data3/mopitas/SWARM/data/03_job_data/backup_04_live_20261127_jaspar_dma"
ANN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "resources", "jaspar2024_core_hsapiens_annotation.tsv")
ann = pd.read_csv(ANN, sep="\t", dtype=str).set_index("motif_id"); fam, cls = ann.jaspar_family.to_dict(), ann.jaspar_class.to_dict()
KEY = "diff_motif_activity_top_motifs"

for ds in sorted(os.listdir(L)):
    gj = f"{L}/{ds}/hexagons.geojson"
    if not os.path.isdir(f"{L}/{ds}/multiome") or not os.path.exists(gj): continue
    g = json.load(open(gj)); meta = g.get("meta", {}); tabs = meta.get(KEY)
    if not isinstance(tabs, dict) or not tabs: print(f"{ds}: no {KEY}"); continue
    cv = meta.get("chromvar_moranI", {}); tfmap = {str(m): str(cv["TF"][r]) for r, m in cv.get("motif_id", {}).items()} if "TF" in cv else {}
    n = rows_n = ann_n = tf_n = changed = 0
    for comp, t in tabs.items():
        idc = next((c for c in ("motif_id", "motif") if c in t), None)
        if idc is None: continue
        n += 1; ids = {r: str(v) for r, v in t[idc].items()}; rows_n += len(ids)
        f = {r: fam.get(i, "") for r, i in ids.items()}; c = {r: cls.get(i, "") for r, i in ids.items()}
        tf = t["TF"] if "TF" in t else {r: tfmap.get(i, "") for r, i in ids.items()}
        ann_n += sum(1 for r in ids if f[r]); tf_n += sum(1 for r in ids if tf.get(r))
        new = {}
        for col, vals in t.items():
            if col in ("TF", "JASPAR_family", "JASPAR_class"): continue
            new[col] = vals
            if col == idc: new["TF"] = tf; new["JASPAR_family"] = f; new["JASPAR_class"] = c
        if list(new) != list(t) or new != t: changed += 1
        tabs[comp] = new
    msg = f"{ds}: {n} tables, {rows_n} rows, JASPAR annotated {ann_n}, TF filled {tf_n}, tables changed {changed}"
    if not APPLY: print(msg, "(dry run)"); continue
    if changed:
        os.makedirs(f"{BK}/{ds}", exist_ok=True)
        if not os.path.exists(f"{BK}/{ds}/hexagons.geojson"): shutil.copy2(gj, f"{BK}/{ds}/hexagons.geojson")
        tmp = gj + ".tmp"; json.dump(g, open(tmp, "w"), separators=(",", ":")); os.replace(tmp, gj)
    chk = json.load(open(gj))["meta"][KEY]
    ok = all(list(t).index("JASPAR_family") == list(t).index("TF") + 1 for t in chk.values() if "TF" in t and "JASPAR_family" in t) and all("JASPAR_class" in t for t in chk.values())
    print(msg, f"| re-read ok: {ok} | backup {BK}/{ds}" if changed else "| already up to date")
print("APPLIED" if APPLY else "DRY RUN (nothing written)")
