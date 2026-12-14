#!/usr/bin/env python
"""Add a DGEA grouping (an obs column, e.g. the pathologist annotation) to a served dataset's hexagons.geojson.

The tool's DGEA panel reads meta.dgea[<obs column>] = {levels, group_sizes, aggregates, comparisons}. For the BRCA
object only `cell_type` was computed. This script writes the same structure for another obs column, with the settings of
the tool's Seurat workflow (backend/dgea/dgea_draft.R): all pairwise comparisons and every group against the rest,
Wilcoxon rank-sum test on the log-normalised data (Seurat v5 fold change), genes detected in >= 10 % of the spots of either group,
|avg_log2FC| >= 0.25, top 200 by adjusted p, Bonferroni over all genes, groups with fewer than 3 spots skipped, heatmap
context with the 10 strongest up and down genes. Spots without a label are left out (as Seurat does for NA idents).

Only meta.dgea[<column>] of the geojson is written (a backup is made with --backup); the h5ad is only read.

Usage:
  python backend/scripts/backfill_dgea_grouping.py --adata backend/data/brca_visium/adata.h5ad \
      --geojson backend/data/brca_visium/hexagons.geojson --column pathologist_annotation --backup [--dry-run]
  --validate <column> recomputes an existing grouping and compares it with the stored tables (no write).
"""
import argparse
import itertools
import json
import math
import re
import shutil
import sys
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import rankdata, norm

TOP_N, MIN_PCT, LOGFC, MIN_CELLS = 200, 0.10, 0.25, 3
PSEUDOCOUNT = 1e-3  # Seurat v5 FoldChange: log2 of the ratio of the group means of expm1(data), small pseudocount
HEATMAP_N_TOP, HEATMAP_PADJ, HEATMAP_LOGFC = 10, 0.05, 0.5
T0 = time.time()


def log(msg):
    print(f"[{time.time() - T0:5.1f}s] {msg}", flush=True)


def safe_id(x):
    return re.sub(r"[^A-Za-z0-9]+", "_", str(x))


def wilcoxon_p(A, B):
    """Two-sided Wilcoxon rank-sum p per column of the dense matrices A (n1 x g) and B (n2 x g): normal approximation
    with tie correction and continuity correction (what R's wilcox.test does for groups this size)."""
    n1, n2 = A.shape[0], B.shape[0]
    R = rankdata(np.vstack([A, B]), axis=0)
    U = R[:n1].sum(0) - n1 * (n1 + 1) / 2.0
    n = n1 + n2
    # tie correction per gene
    tie = np.zeros(A.shape[1])
    X = np.vstack([A, B])
    for j in range(X.shape[1]):
        _, c = np.unique(X[:, j], return_counts=True)
        tie[j] = (c ** 3 - c).sum()
    sd = np.sqrt(n1 * n2 / 12.0 * ((n + 1) - tie / (n * (n - 1))))
    mu = n1 * n2 / 2.0
    with np.errstate(divide="ignore", invalid="ignore"):
        z = (np.abs(U - mu) - 0.5) / sd
    p = 2 * norm.sf(np.where(np.isfinite(z), np.maximum(z, 0), 0))
    p[~np.isfinite(sd) | (sd == 0)] = 1.0
    return p


def compare(X, genes, i1, i2):
    """FindMarkers(ident.1, ident.2, wilcox, min.pct, logfc.threshold) on the rows i1 / i2 of the log-normalised X."""
    A, B = X[i1], X[i2]
    A = A.toarray() if sp.issparse(A) else np.asarray(A)
    B = B.toarray() if sp.issparse(B) else np.asarray(B)
    pct1, pct2 = (A > 0).mean(0), (B > 0).mean(0)
    keep = (pct1 >= MIN_PCT) | (pct2 >= MIN_PCT)
    a, b = A[:, keep], B[:, keep]
    l2fc = np.log2(np.expm1(a).mean(0) + PSEUDOCOUNT) - np.log2(np.expm1(b).mean(0) + PSEUDOCOUNT)
    keep2 = np.abs(l2fc) >= LOGFC
    a, b = a[:, keep2], b[:, keep2]
    idx = np.flatnonzero(keep)[keep2]
    if idx.size == 0:
        return pd.DataFrame(columns=["gene", "avg_log2FC", "p_val", "p_val_adj", "pct1", "pct2"])
    p = wilcoxon_p(a, b)
    df = pd.DataFrame({"gene": np.asarray(genes)[idx], "avg_log2FC": l2fc[keep2], "p_val": p,
                       "p_val_adj": np.minimum(p * len(genes), 1.0), "pct1": pct1[idx], "pct2": pct2[idx]})
    return df.sort_values(["p_val_adj", "p_val"], kind="stable").head(TOP_N).reset_index(drop=True)


def tabledata(df):
    return {c: {str(g): float(v) for g, v in zip(df["gene"], df[c]) if pd.notna(v)} for c in df.columns if c != "gene"}


def heatmap_context(X, genes, labels, table, first_groups, levels):
    empty = {"groups": [], "rows": []}
    df = table[(table["p_val_adj"] < HEATMAP_PADJ) & (table["avg_log2FC"].abs() >= HEATMAP_LOGFC)]
    pos = df[df["avg_log2FC"] > 0].sort_values("avg_log2FC", ascending=False)["gene"].head(HEATMAP_N_TOP)
    neg = df[df["avg_log2FC"] < 0].sort_values("avg_log2FC")["gene"].head(HEATMAP_N_TOP)
    use = list(dict.fromkeys(list(pos) + list(neg)))
    if not use:
        return empty
    order = list(first_groups) + [g for g in levels if g not in first_groups]
    gi = {g: j for j, g in enumerate(genes)}
    cols = [gi[g] for g in use]
    M = X[:, cols]
    M = M.toarray() if sp.issparse(M) else np.asarray(M)
    raw = np.full((len(use), len(order)), np.nan)
    for j, grp in enumerate(order):
        m = labels == grp
        if m.any():
            raw[:, j] = M[m].mean(0)
    mean = np.nanmean(raw, 1, keepdims=True)
    sd = np.nanstd(raw, 1, ddof=1, keepdims=True)
    with np.errstate(invalid="ignore", divide="ignore"):
        scaled = np.nan_to_num((raw - mean) / sd, nan=0.0, posinf=0.0, neginf=0.0)
    rows = [{"gene": g, "scaled": [round(float(v), 4) for v in scaled[i]],
             "raw": [round(float(v), 4) for v in raw[i]]} for i, g in enumerate(use)]
    return {"groups": order, "rows": rows}


def build_grouping(X, genes, obs_col_values, level_order=None):
    lab = pd.Series(obs_col_values).astype(object)
    ok = lab.notna().to_numpy()
    labels = lab.astype(str).to_numpy()
    sizes = lab[ok].astype(str).value_counts()
    # order of the levels decides the orientation of the pairwise comparisons (ids 'a__vs__b'): keep the stored order when
    # the grouping is recomputed, so existing comparison ids stay valid; otherwise the largest group first
    levels = [l for l in (level_order or []) if l in sizes.index] or list(sizes.index)
    levels += [l for l in sizes.index if l not in levels]
    comps, tables = {}, []

    def one(g1, g2):
        i1 = np.flatnonzero(ok & (labels == g1))
        i2 = np.flatnonzero(ok & (labels != g1)) if g2 is None else np.flatnonzero(ok & (labels == g2))
        gname = "all" if g2 is None else g2
        cid = f"{safe_id(g1)}__vs__{safe_id(gname)}"
        base = {"id": cid, "name": f"{g1} vs {gname}", "group1": g1, "group2": gname, "n1": int(i1.size), "n2": int(i2.size)}
        if i1.size < MIN_CELLS or i2.size < MIN_CELLS:
            comps[cid] = {**base, "skipped": True, "skip_reason": f"min_cells={MIN_CELLS} not met", "table": {},
                          "heatmap_context": {"groups": [], "rows": []}}
            return
        t = compare(X, genes, i1, i2)
        tables.append(t)
        log(f"  {base['name']}: n1={i1.size} n2={i2.size}, {len(t)} genes in table, {int((t['p_val_adj'] < 0.05).sum())} with p_adj < 0.05")
        comps[cid] = {**base, "skipped": False, "table": tabledata(t),
                      "heatmap_context": heatmap_context(X, genes, labels, t, [g1] if g2 is None else [g1, g2], levels)}

    for g1, g2 in itertools.combinations(levels, 2):
        one(g1, g2)
    for g in levels:
        one(g, None)

    best = pd.concat(tables, ignore_index=True).sort_values("p_val_adj", kind="stable").drop_duplicates("gene", keep="first")
    return {"levels": levels, "group_sizes": {k: int(v) for k, v in sizes.items()},
            "aggregates": tabledata(best), "comparisons": comps}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--adata", required=True)
    ap.add_argument("--geojson", required=True)
    ap.add_argument("--column", help="obs column to add as DGEA grouping")
    ap.add_argument("--validate", help="recompute this existing grouping and compare with the stored tables (no write)")
    ap.add_argument("--backup", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--renormalise-like-stored", action="store_true",
                    help="validation only: normalise X to 1e4 per spot and log1p AGAIN, which is what produced the stored cell_type tables")
    ap.add_argument("--force", action="store_true", help="overwrite an existing meta.dgea[column]")
    a = ap.parse_args()
    col = a.validate or a.column
    if not col:
        ap.error("--column or --validate required")

    import anndata as ad
    adata = ad.read_h5ad(a.adata)
    if col not in adata.obs:
        sys.exit(f"{col} is not an obs column")
    X = adata.X.tocsr() if sp.issparse(adata.X) else np.asarray(adata.X)
    genes = np.asarray(adata.var_names)
    if a.renormalise_like_stored:
        rs = np.asarray(X.sum(1)).ravel()
        X = (sp.diags(1e4 / rs) @ X).tocsr()
        X.data = np.log1p(X.data)
    if float(X.max()) > 50:
        sys.exit("X does not look log-normalised (max > 50)")
    log(f"{a.adata}: {adata.n_obs} spots x {adata.n_vars} genes; grouping '{col}': "
        f"{adata.obs[col].value_counts(dropna=False).to_dict()}")

    with open(a.geojson) as fh:
        gj = json.load(fh)
    dg = gj.setdefault("meta", {}).setdefault("dgea", {})

    new = build_grouping(X, genes, adata.obs[col].to_numpy(), (dg.get(col) or {}).get("levels"))

    if a.validate:
        old = dg.get(col)
        if not old:
            sys.exit(f"no stored meta.dgea[{col}] to compare with")
        rows = []
        for cid, oc in old["comparisons"].items():
            nc = new["comparisons"].get(cid)
            if not nc or oc.get("skipped") or not oc["table"].get("avg_log2FC"):
                continue
            og, ng = oc["table"]["avg_log2FC"], nc["table"].get("avg_log2FC", {})
            shared = [g for g in og if g in ng]
            if len(shared) < 5:
                continue
            lf = np.corrcoef([og[g] for g in shared], [ng[g] for g in shared])[0, 1]
            op, np_ = np.log10([max(oc["table"]["p_val"][g], 1e-300) for g in shared]), np.log10([max(nc["table"]["p_val"][g], 1e-300) for g in shared])
            rows.append((cid, len(og), len(shared), lf, np.corrcoef(op, np_)[0, 1], float(np.median(np.abs(op - np_)))))
        print(pd.DataFrame(rows, columns=["comparison", "n_stored", "n_shared_top200", "r_log2FC", "r_log10p", "median_|dlog10p|"]).round(3).to_string())
        return

    if col in dg and not a.force:
        sys.exit(f"meta.dgea['{col}'] already exists (use --force)")
    dg[col] = json.loads(json.dumps(new, default=lambda o: None if (isinstance(o, float) and not math.isfinite(o)) else float(o)))
    log(f"meta.dgea groupings now: {list(dg)}")
    if a.dry_run:
        log("dry run: nothing written")
        return
    if a.backup:
        shutil.copy2(a.geojson, a.geojson + ".bak-predgea-grouping")
        log(f"backup: {a.geojson}.bak-predgea-grouping")
    with open(a.geojson, "w") as fh:
        json.dump(gj, fh)
    log(f"geojson updated: {a.geojson}")


if __name__ == "__main__":
    main()
