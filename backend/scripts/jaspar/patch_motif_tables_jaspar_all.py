#!/usr/bin/env python
"""JASPAR/TF columns in EVERY motif table of EVERY 04_live dataset (Lena 2026-11-28, board row qewdzbq8tf092goh396v: "the jaspar columns
are still empty for some datasets. patch for all 04 live datasets"). Successor of patch_dma_tables_jaspar.py (7 multiome geojsons only).

Places handled (the audit, audit_motif_tables.py, found motif tables only here):
  (a) hexagons.geojson meta: chromvar_moranI, chromvar_gearyC, diff_motif_activity_top_motifs (each comparison table)
  (b) <dataset>/*_swarm_tool.h5ad uns/diff_motif_activity_top_motifs/<comparison> (what the pipeline's MERGE_OUTPUTS wrote; the webtool reads the
      geojson, the h5ad is kept consistent for later geojson rebuilds). Only uns is edited, via h5py, in place.
Per table: TF (existing non-empty kept; else the dataset's chromVAR motif -> TF; else the JASPAR annotation name), JASPAR_family, JASPAR_class
right after the motif id column; motifs the annotation does not know get the visible flag 'not in JASPAR 2024 human CORE', never ''.
Logic = backend/jaspar_annotation.py (same function as the pipeline's bin/swarm_tool_meta.py). Other columns are carried over untouched
(dict level, no DataFrame round trip). Idempotent. Backups of every touched file first: 03_job_data/backup_04_live_20261128_jaspar_all/<dataset>/.
Skips a file modified within the last 10 min (another session may be writing). Dry run by default; --apply writes.
Run: ~/.conda/envs/mybase/bin/python -I patch_motif_tables_jaspar_all.py [--apply] 2>&1 | tee patch_motif_tables_jaspar_all[_apply].log"""
import sys, os, json, shutil, time
import numpy as np, pandas as pd, h5py
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
from jaspar_annotation import add_jaspar_columns, JASPAR_UNANNOTATED

APPLY = "--apply" in sys.argv
L = "/nfs/data3/mopitas/SWARM/data/04_live/data"
BK = "/nfs/data3/mopitas/SWARM/data/03_job_data/backup_04_live_20261128_jaspar_all"
# --root <dir> [--only name ...]: patch another datasets folder instead (e.g. the dev copies in swarm/backend/data; backups then go to <dir>/../jaspar_backup_20261128)
if "--root" in sys.argv:
    L = sys.argv[sys.argv.index("--root") + 1]; BK = os.path.join(os.path.dirname(L.rstrip("/")), "jaspar_backup_20261128")
ONLY = sys.argv[sys.argv.index("--only") + 1:] if "--only" in sys.argv else None
NEW = ("TF", "JASPAR_family", "JASPAR_class"); RECENT = 600
def blank(v): return v is None or (isinstance(v, float) and v != v) or str(v).strip().lower() in ("", "nan", "none")
def recent(p): return time.time() - os.path.getmtime(p) < RECENT

def fix_table(t, motif_tf):
    """t: {col: {row: val}}; returns (new_table, stats) with TF/JASPAR_* after the id column, or (t, None) if no id column."""
    idc = next((c for c in ("motif_id", "motif") if c in t), None)
    if idc is None: return t, None
    rows = list(t[idc]); mini = {idc: [t[idc][r] for r in rows]}
    for c in NEW:
        if c in t: mini[c] = [t[c].get(r) for r in rows]
    out = add_jaspar_columns(pd.DataFrame(mini, index=rows), motif_tf)
    new = {}
    for col, vals in t.items():
        if col in NEW: continue
        new[col] = vals
        if col == idc:
            for c in NEW: new[c] = {r: out.at[r, c] for r in rows}
    if idc not in t: raise RuntimeError("unreachable")
    st = dict(rows=len(rows), tf_empty=sum(blank(new["TF"][r]) for r in rows),
              flagged=sum(new["JASPAR_family"][r] == JASPAR_UNANNOTATED for r in rows),
              fam_empty=sum(blank(new["JASPAR_family"][r]) for r in rows), cls_empty=sum(blank(new["JASPAR_class"][r]) for r in rows))
    return new, st

def motif_tf_from_cv(cv):
    if not cv or "TF" not in cv: return {}
    idc = "motif_id" if "motif_id" in cv else None
    return {str(cv[idc][r]): str(cv["TF"][r]) for r in cv[idc]} if idc else {}

def tables_of(meta):
    for k in meta:
        if k in ("chromvar_moranI", "chromvar_gearyC"): yield k, None, meta[k]
    d = meta.get("diff_motif_activity_top_motifs")
    if isinstance(d, dict):
        for comp, t in d.items(): yield "diff_motif_activity_top_motifs", comp, t

def backup(ds, path):
    dst = f"{BK}/{ds}/{os.path.basename(path)}"
    if APPLY and not os.path.exists(dst):
        os.makedirs(os.path.dirname(dst), exist_ok=True); shutil.copy2(path, dst); print(f"    backup -> {dst}")

def patch_geojson(ds, gj):
    if recent(gj): print(f"  geojson: modified <10 min ago, SKIPPED (rerun later)"); return
    mt0 = os.path.getmtime(gj); raw = open(gj).read(); nan0 = raw.count("NaN"); g = json.loads(raw); del raw
    meta = g.get("meta", {}); motif_tf = motif_tf_from_cv(meta.get("chromvar_moranI"))
    agg = {}; changed = 0
    for key, comp, t in list(tables_of(meta)):
        if not isinstance(t, dict): continue
        new, st = fix_table(t, motif_tf)
        if st is None: continue
        a = agg.setdefault(key, dict(tables=0, rows=0, tf_empty=0, flagged=0, fam_empty=0, cls_empty=0)); a["tables"] += 1
        for k2, v in st.items(): a[k2] += v
        if list(new) != list(t) or any(new[c] != t.get(c) for c in NEW): changed += 1; (meta.__setitem__(key, new) if comp is None else meta[key].__setitem__(comp, new))
    if not agg: print("  geojson: no motif tables"); return
    for key, a in agg.items(): print(f"  geojson {key}: {a['tables']} tables, {a['rows']} rows | after: TF empty {a['tf_empty']}, family empty {a['fam_empty']}, class empty {a['cls_empty']}, flagged-unannotated {a['flagged']}")
    if not changed: print("  geojson: already up to date"); return
    print(f"  geojson: {changed} tables to change" + ("" if APPLY else " (dry run)"))
    if not APPLY: return
    if os.path.getmtime(gj) != mt0: print("  geojson changed while reading, SKIPPED"); return
    backup(ds, gj); tmp = gj + ".tmp-jaspar"; s = json.dumps(g, separators=(",", ":"), allow_nan=True)
    assert s.count("NaN") == nan0, f"NaN tokens changed {nan0}->{s.count('NaN')}"; open(tmp, "w").write(s)
    json.loads(open(tmp).read()); os.replace(tmp, gj)
    chk = json.load(open(gj))["meta"]; bad = 0
    for key, comp, t in tables_of(chk):
        idc = "motif_id" if "motif_id" in t else "motif"; cols = list(t)
        ok = cols[cols.index(idc) + 1:cols.index(idc) + 4] == list(NEW) and all(not blank(v) for c in NEW for v in t[c].values())
        bad += not ok
    print(f"  geojson read-back: {'OK' if not bad else f'{bad} BAD TABLES'} (NaN tokens {nan0} before/after equal)")

def wstr(g, name, vals):
    if name in g: del g[name]
    d = g.create_dataset(name, data=np.array([str(v) for v in vals], dtype=object), dtype=h5py.string_dtype("utf-8"), compression="lzf")
    d.attrs["encoding-type"] = "string-array"; d.attrs["encoding-version"] = "0.2.0"

def patch_h5ad(ds, f):
    if recent(f): print(f"  h5ad {os.path.basename(f)}: modified <10 min ago, SKIPPED"); return
    with h5py.File(f, "r") as h:
        if "uns/diff_motif_activity_top_motifs" not in h: return
        u = h["uns"]; mtf = {k: (v[()].decode() if isinstance(v[()], bytes) else str(v[()])) for k, v in u["chromvar_motif_tf"].items()} if "chromvar_motif_tf" in u else {}
        todo = []
        for comp, g in h["uns/diff_motif_activity_top_motifs"].items():
            order = [c.decode() if isinstance(c, bytes) else str(c) for c in g.attrs["column-order"]]
            idc = next((c for c in ("motif_id", "motif") if c in order), None)
            if idc is None: continue
            cols = {c: [x.decode() if isinstance(x, bytes) else x for x in g[c][()]] for c in [idc] + [c for c in NEW if c in order]}
            out = add_jaspar_columns(pd.DataFrame(cols), mtf)
            tgt = [c for c in order if c not in NEW]; i = tgt.index(idc) + 1; tgt[i:i] = list(NEW)
            if tgt != order or any(list(out[c]) != cols.get(c) for c in NEW): todo.append((comp, out, tgt, idc))
        total = len(h["uns/diff_motif_activity_top_motifs"])
    print(f"  h5ad {os.path.basename(f)}: {total} DMA tables, {len(todo)} to change" + ("" if APPLY or not todo else " (dry run)"))
    if not todo or not APPLY: return
    backup(ds, f)
    with h5py.File(f, "r+") as h:
        for comp, out, tgt, idc in todo:
            g = h[f"uns/diff_motif_activity_top_motifs/{comp}"]
            for c in NEW: wstr(g, c, out[c])
            g.attrs["column-order"] = np.array(tgt, dtype=object)
    with h5py.File(f, "r") as h:
        bad = 0
        for comp, g in h["uns/diff_motif_activity_top_motifs"].items():
            order = [c.decode() if isinstance(c, bytes) else str(c) for c in g.attrs["column-order"]]
            idc = next(c for c in ("motif_id", "motif") if c in order); n = len(g[idc])
            bad += not (order[order.index(idc) + 1:order.index(idc) + 4] == list(NEW) and all(len(g[c]) == n and all(str(x, "utf-8") if isinstance(x, bytes) else x for x in g[c][()]) for c in NEW) and set(order) == set(k for k in g.keys() if k != "_index"))
        print(f"  h5ad read-back: {'OK' if not bad else f'{bad} BAD TABLES'}")

for ds in sorted(ONLY or os.listdir(L)):
    if os.path.islink(f"{L}/{ds}"): continue  # symlinks point at 04_live (patched there)
    gj = f"{L}/{ds}/hexagons.geojson"
    if not os.path.exists(gj): continue
    print(ds); patch_geojson(ds, gj)
    for fn in sorted(os.listdir(f"{L}/{ds}")):
        if fn.endswith("_swarm_tool.h5ad") and os.path.getsize(f"{L}/{ds}/{fn}") < 3e9:
            patch_h5ad(ds, f"{L}/{ds}/{fn}")
print("APPLIED" if APPLY else "DRY RUN (nothing written)")
