#!/usr/bin/env python
"""Read-only audit: every motif-carrying table in each 04_live hexagons.geojson meta (Lena 2026-11-28, row qewdzbq8tf092goh396v).
A table = dict column -> {row: value} having a motif id column (motif_id/motif) or TF. Prints per meta key: n tables, rows, empty TF/JASPAR_family/JASPAR_class."""
import os, sys, json
L = "/nfs/data3/mopitas/SWARM/data/04_live/data"
def istab(d): return isinstance(d, dict) and d and all(isinstance(v, dict) for v in d.values()) and any(c in d for c in ("motif_id","motif","TF"))
def empt(v): return v is None or str(v).strip() in ("", "nan", "None", "NaN")
def scan(o, path, out, depth=0):
    if istab(o): out.append((path, o)); return
    if isinstance(o, dict) and depth < 3:
        for k, v in o.items(): scan(v, path + "/" + k if path else k, out, depth + 1)
for ds in sorted(os.listdir(L)):
    gj = f"{L}/{ds}/hexagons.geojson"
    if not os.path.exists(gj): continue
    meta = json.load(open(gj)).get("meta", {}); out = []
    for k, v in meta.items():
        if k in ("column_types",): continue
        scan(v, k, out, 1)
    groups = {}
    for p, t in out: groups.setdefault(p.split("/")[0], []).append(t)
    if not groups: print(f"{ds}: NO motif tables"); continue
    for k, ts in groups.items():
        cols = set().union(*[set(t) for t in ts]); n = sum(len(next(iter(t.values()))) for t in ts)
        res = {}
        for c in ("motif_id", "motif", "TF", "JASPAR_family", "JASPAR_class"):
            has = [t for t in ts if c in t]
            res[c] = f"{len(has)}/{len(ts)}t empty {sum(sum(empt(x) for x in t[c].values()) for t in has)}/{sum(len(t[c]) for t in has)}" if has else "-"
        print(f"{ds} | {k} | tables {len(ts)} rows {n} | " + " | ".join(f"{c}: {r}" for c, r in res.items()))
