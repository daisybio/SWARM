"""Contrast of two spot groups (e.g. two pathologist-annotated stroma classes) over a whole layer of scores.

The DGEA tab contrasts genes. This module does the same for any scored layer of the dataset (PROGENy pathways, TF
activities, ligand-receptor scores, regulon scores, ...), optionally adjusted for sequencing depth and for the
cell-type composition, with a spatially honest p-value:

  statistic   partial rank correlation r between the group indicator (1 = group 1, 0 = group 2) and each feature, given
              the covariates (Frisch-Waugh: both are residualised). r > 0: higher in group 1. AUC (group 1 > group 2) is
              reported as the raw effect size.
  null        Moran spectral randomisation (Wagner and Dray 2015): the residuals of every feature are expanded in the
              eigenvectors of the double-centred symmetric kNN spatial weight matrix of the spots in the contrast and each
              coefficient is multiplied by a random sign (the same signs for all features). This keeps the spatial
              autocorrelation of every feature and breaks only its relation to the group labels. p is the empirical
              two-sided p (resolution 1 / (1 + n_surrogates)); q is Benjamini-Hochberg within the layer.

The same procedure produced the numbers of the BRCA stroma use case (scripts 143 / 145 in use_cases/brca/analysis).
Covariates are the ones of the Spatial Correlation tab (`spatial_correlation.adjustment_basis`).
"""
from __future__ import annotations

from typing import Any, Dict, List, Optional

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.spatial import cKDTree
from scipy.stats import rankdata

import spatial_correlation as scorr

MAX_SPOTS = 4000          # the surrogates need an eigendecomposition of the n x n weight matrix
MIN_GROUP = 5
MAX_LEVELS = 25
MAX_FEATURES = 1500
GENE_LAYER = "gene_expression"   # not a table of the dataset: the TOP_GENES most variable genes of the expression matrix
TOP_GENES = 1000
KNN = 6
DEFAULT_SURROGATES = 3000
_EIG_CACHE: Dict[Any, np.ndarray] = {}


ContrastError = scorr.CorrelationError  # same {code, message, status} error body as the correlation routes


def _bh(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = np.empty(len(p))
    q[o] = np.minimum.accumulate((p[o] * len(p) / (np.arange(len(p)) + 1))[::-1])[::-1]
    return np.minimum(q, 1.0)


def _eigvecs(adata: sc.AnnData, idx: np.ndarray, xy: np.ndarray) -> np.ndarray:
    key = (id(adata), hash(idx.tobytes()), KNN)
    hit = _EIG_CACHE.get(key)
    if hit is not None:
        return hit
    n = len(xy)
    nb = cKDTree(xy).query(xy, k=KNN + 1)[1][:, 1:]
    W = np.zeros((n, n))
    W[np.repeat(np.arange(n), KNN), nb.ravel()] = 1.0
    W = np.maximum(W, W.T)
    H = np.eye(n) - 1.0 / n
    w, V = np.linalg.eigh(H @ W @ H)
    V = V[:, np.abs(w) > 1e-8]
    if len(_EIG_CACHE) >= 6:
        _EIG_CACHE.pop(next(iter(_EIG_CACHE)))
    _EIG_CACHE[key] = V
    return V


def _group_labels(adata: sc.AnnData, col: str) -> pd.Series:
    if col not in adata.obs.columns:
        raise ContrastError("unknown_grouping", f"'{col}' is not a column of this dataset", 404)
    s = adata.obs[col]
    return s.astype(object).where(s.notna(), None).map(lambda v: None if v is None else str(v))


def _top_variable_genes(adata: sc.AnnData, catalog: Any) -> List[int]:
    """Column positions (in adata.X) of the TOP_GENES genes with the largest expression variance over ALL spots of the
    dataset. The ranking does not look at the group labels, so choosing the genes does not bias the contrast."""
    names, var = scorr._gene_variances(adata, catalog)
    if not names:
        return []
    order = np.argsort(-var, kind="stable")
    return [int(i) for i in order[:TOP_GENES] if var[i] > 1e-12]


def _gene_columns(adata: sc.AnnData, positions: List[int], rows: np.ndarray) -> np.ndarray:
    """Expression (spots of `rows` x genes) of the given columns of adata.X as a dense float matrix."""
    X = adata.X
    sub = X[rows]
    sub = sub[:, positions]
    sub = sub.toarray() if hasattr(sub, "toarray") else np.asarray(sub)
    return np.nan_to_num(np.asarray(sub, dtype=float), nan=0.0, posinf=0.0, neginf=0.0)


def layer_description(label: str, n_features: int, category: str) -> str:
    """The hover text of a layer in the panel."""
    if category == GENE_LAYER:
        return (
            f"The {n_features:,} most variable genes of the dataset's main expression matrix (variance over all spots, "
            "computed without looking at the groups, so picking the genes does not bias the contrast). Values are the "
            "expression as stored in the dataset. Each gene is tested like any other score; q corrects over these genes "
            f"only, not over all {TOP_GENES:,}+ genes of the transcriptome. For every gene of the dataset use the "
            "Differential Expression tab, which does not account for spatial autocorrelation.")
    return (
        f"{label}: {n_features:,} scores of this dataset, tested together. q is Benjamini-Hochberg over the features of "
        "this layer only.")


def contrast_options(adata: sc.AnnData) -> Dict[str, Any]:
    """What the panel can offer for this dataset: groupings, feature layers, available adjustments."""
    groupings = []
    for col in adata.obs.columns:
        if col.endswith("_ontology_term_id") or col == "observation_joinid":
            continue
        s = adata.obs[col]
        if not (str(s.dtype) in ("category", "object", "bool", "string")):
            continue
        counts = s.dropna().astype(str).value_counts()
        counts = counts[counts >= MIN_GROUP]
        if not (2 <= len(counts) <= MAX_LEVELS):
            continue
        groupings.append({"column": str(col), "levels": [{"name": k, "n": int(v)} for k, v in counts.items()]})
    catalog = scorr.get_feature_catalog(adata)
    layers = []
    for key, cat in catalog.categories.items():
        low = key.lower()
        if any(m in low for m in scorr._NON_DEFAULT_MARKERS) or len(cat["ids"]) > MAX_FEATURES:
            continue
        layers.append({"category": key, "label": cat["label"], "n_features": len(cat["ids"]),
                       "description": layer_description(cat["label"], len(cat["ids"]), key)})
    n_genes = len(_top_variable_genes(adata, catalog))
    if n_genes >= 2:
        layers.append({"category": GENE_LAYER, "label": "Gene expression, most variable genes", "n_features": n_genes,
                       "description": layer_description("Gene expression", n_genes, GENE_LAYER)})
    layers.sort(key=lambda c: scorr._category_rank(c["category"]))
    return {
        "groupings": groupings,
        "layers": layers,
        "composition_table": scorr.find_composition_table(adata),
        "depth_columns": scorr.find_depth_columns(adata),
        "max_spots": MAX_SPOTS,
        "default_surrogates": DEFAULT_SURROGATES,
    }


def compute_group_contrast(
    adata: sc.AnnData,
    group_col: str,
    group1: str,
    group2: str,
    category: str,
    adjust_composition: bool = False,
    adjust_depth: bool = False,
    n_surrogates: int = DEFAULT_SURROGATES,
    seed: int = 0,
) -> Dict[str, Any]:
    if group1 == group2:
        raise ContrastError("same_group", "Group 1 and group 2 must differ", 422)
    labels = _group_labels(adata, group_col)
    m1, m2 = (labels == group1).to_numpy(), (labels == group2).to_numpy()
    n1, n2 = int(m1.sum()), int(m2.sum())
    if n1 < MIN_GROUP or n2 < MIN_GROUP:
        raise ContrastError("group_too_small", f"Each group needs at least {MIN_GROUP} spots (got {n1} and {n2})", 422)
    idx = np.flatnonzero(m1 | m2)
    if len(idx) > MAX_SPOTS:
        raise ContrastError(
            "too_many_spots",
            f"The contrast covers {len(idx)} spots; the spatial null is limited to {MAX_SPOTS}.", 422)
    if "spatial" not in adata.obsm:
        raise ContrastError("no_coordinates", "This dataset has no spatial coordinates", 422)
    xy = np.asarray(adata.obsm["spatial"], dtype=float)[idx, :2]
    d = m1[idx].astype(float)

    comp_key = scorr.find_composition_table(adata) if adjust_composition else None
    if adjust_composition and comp_key is None:
        raise ContrastError("no_composition", "This dataset has no cell-type composition table to adjust for.", 422)
    depth_cols = scorr.find_depth_columns(adata) if adjust_depth else []
    if adjust_depth and not depth_cols:
        raise ContrastError("no_depth", "This dataset has no sequencing-depth column (n_counts / n_genes) to adjust for.", 422)
    Q = scorr.adjustment_basis(adata, composition_key=comp_key, depth_columns=depth_cols or None, rows=idx)

    catalog = scorr.get_feature_catalog(adata)
    cols, infos, dropped = [], [], []
    if category == GENE_LAYER:
        positions = _top_variable_genes(adata, catalog)
        if len(positions) < 2:
            raise ContrastError("unknown_layer", "This dataset has no gene expression matrix to contrast", 404)
        names = [str(adata.var_names[i]) for i in positions]
        G = _gene_columns(adata, positions, idx)
        cat = {"label": "Gene expression, most variable genes"}
        for j, g in enumerate(names):
            v = G[:, j]
            if np.ptp(v) <= 1e-12:
                dropped.append(f"Gene: {g}")
                continue
            cols.append(v)
            infos.append({"id": f"gene_expression::{g}", "name": f"Gene: {g}", "symbol": g, "category": GENE_LAYER,
                          "column": g})
    else:
        cat = catalog.categories.get(category)
        if cat is None or len(cat["ids"]) > MAX_FEATURES:
            raise ContrastError("unknown_layer", f"Layer '{category}' is not available", 404)
        for fid in cat["ids"]:
            info = catalog.features[fid]
            if (comp_key and info.get("obsm_key") == comp_key) or (info.get("obs_col") in depth_cols):
                dropped.append(info["name"])          # a covariate itself
                continue
            v = np.asarray(scorr.get_feature_vector(adata, info), dtype=float)[idx]
            if not np.isfinite(v).all() or np.ptp(v) <= 1e-12:
                dropped.append(info["name"])
                continue
            cols.append(v)
            infos.append(info)
    if not cols:
        raise ContrastError("no_features", "No feature of this layer varies within the two groups", 422)
    M = np.column_stack(cols)                                   # spots x features, raw values
    R = np.apply_along_axis(rankdata, 0, M)

    e = scorr.residualise(Q, R.T).T                             # spots x features
    dres = d - Q @ (Q.T @ d)
    nd = np.linalg.norm(dres) + 1e-12
    ne = np.linalg.norm(e, axis=0)
    keep = ne > 1e-8 * np.maximum(np.linalg.norm(R - R.mean(0), axis=0), 1.0)
    for j in np.flatnonzero(~keep):
        dropped.append(infos[j]["name"])                         # fully explained by the covariates
    M, R, e, ne = M[:, keep], R[:, keep], e[:, keep], ne[keep]
    infos = [i for i, k in zip(infos, keep) if k]
    if not infos:
        raise ContrastError("no_features", "The covariates explain every feature of this layer", 422)
    r = (dres @ e) / (nd * ne)

    V = _eigvecs(adata, idx, xy)
    a = V.T @ dres
    E = V.T @ e
    rng = np.random.default_rng(seed)
    nsurr = int(max(200, min(n_surrogates, 10000)))
    exceed = np.zeros(len(infos), dtype=np.int64)
    sq = np.zeros(len(infos))
    sm = np.zeros(len(infos))
    chunk = 500
    done = 0
    for i in range(0, nsurr, chunk):
        s = rng.choice([-1.0, 1.0], size=(min(chunk, nsurr - i), V.shape[1]))
        null = ((s * a) @ E) / (nd * ne)
        exceed += (np.abs(null) >= np.abs(r)[None, :] - 1e-12).sum(0)
        sm += null.sum(0)
        sq += (null ** 2).sum(0)
        done += len(s)
    p = (1 + exceed) / (1 + done)
    sd = np.sqrt(np.maximum(sq / done - (sm / done) ** 2, 0)) + 1e-9
    z = r / sd
    q = _bh(p)

    n1u = int(d.sum())
    auc = (R[d > 0].sum(0) - n1u * (n1u + 1) / 2.0) / (n1u * (len(d) - n1u))
    mean1, mean2 = M[d > 0].mean(0), M[d == 0].mean(0)

    rows = [{
        "id": info["id"], "name": info["name"], "symbol": info.get("symbol") or info["name"],
        "category": info.get("category"), "obsm_key": info.get("obsm_key"), "column": info.get("column"),
        "obs_col": info.get("obs_col"),
        "mean1": float(mean1[j]), "mean2": float(mean2[j]), "auc": float(auc[j]),
        "r": float(r[j]), "z": float(z[j]), "p": float(p[j]), "q": float(q[j]),
    } for j, info in enumerate(infos)]
    rows.sort(key=lambda x: (x["q"], x["p"], -abs(x["r"])))

    return {
        "group_col": group_col, "group1": group1, "group2": group2, "n1": n1, "n2": n2,
        "category": category, "label": cat["label"],
        "n_surrogates": done, "p_resolution": 1.0 / (1 + done),
        "adjustment": {
            "composition_applied": bool(comp_key), "composition_table": comp_key,
            "depth_applied": bool(depth_cols), "depth_columns": depth_cols,
            "n_covariates": int(Q.shape[1] - 1),
        },
        "dropped": dropped,
        "features": rows,
    }
