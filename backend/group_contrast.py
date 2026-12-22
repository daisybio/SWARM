"""Contrast of two spot groups (e.g. two pathologist-annotated stroma classes) over a whole layer of scores.

The DGEA tab contrasts genes. This module does the same for any scored layer of the dataset (PROGENy pathways, TF
activities, ligand-receptor scores, regulon scores, ...), optionally adjusted for sequencing depth and for the
cell-type composition, with a spatially honest p-value:

  statistic   partial rank correlation r between the group indicator (1 = group 1, 0 = group 2) and each feature, given
              the covariates (Frisch-Waugh: both are residualised). r > 0: higher in group 1. AUC (group 1 > group 2) is
              reported as the raw effect size.
  null        Moran spectral randomisation (Wagner and Dray 2015): the residualised group indicator is expanded in the
              eigenvectors of the double-centred symmetric kNN spatial weight matrix of the spots in the contrast and each
              coefficient is multiplied by a random sign (one set of surrogates for all features). Each surrogate is
              residualised on the covariates again, like the observed indicator, before its partial correlation with
              the feature residuals is taken. This keeps the spatial autocorrelation spectrum of the indicator and breaks
              only its relation to the features. p is the empirical two-sided p (resolution 1 / (1 + n_surrogates));
              q is Benjamini-Hochberg within the layer.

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
    feature_ids: Optional[List[str]] = None,
) -> Dict[str, Any]:
    """feature_ids: test only these features of the layer (the cross-section mode passes the features all sections
    share, so that q corrects over the same set everywhere); None = the whole layer."""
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
        if feature_ids is None:
            positions = _top_variable_genes(adata, catalog)
        else:
            first: Dict[str, int] = {}
            for i, g in enumerate(adata.var_names.astype(str)):
                first.setdefault(g, i)
            wanted = [f.split("::", 1)[1] for f in feature_ids if f.startswith(f"{GENE_LAYER}::")]
            positions = [first[g] for g in wanted if g in first]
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
        layer_ids = set(cat["ids"])
        for fid in (cat["ids"] if feature_ids is None else [f for f in feature_ids if f in layer_ids]):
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
    # A surrogate d* = V (s * a) has the spectrum of d_res but, after the sign flips, is no longer orthogonal to the
    # covariates. Its statistic must be the observed one, the partial correlation corr(M d*, e) with M = I - QQ^T:
    # the numerator d*^T e needs no change (e is already orthogonal to Q), the norm becomes |M d*| =
    # sqrt(|a|^2 - |Q^T V (s * a)|^2). Dividing by |d_res| instead shrinks every surrogate and makes p too small.
    QV = Q.T @ V
    aa = float(a @ a)
    rng = np.random.default_rng(seed)
    nsurr = int(max(200, min(n_surrogates, 10000)))
    exceed = np.zeros(len(infos), dtype=np.int64)
    sq = np.zeros(len(infos))
    sm = np.zeros(len(infos))
    chunk = 500
    done = 0
    for i in range(0, nsurr, chunk):
        sa = rng.choice([-1.0, 1.0], size=(min(chunk, nsurr - i), V.shape[1])) * a
        nrm = np.sqrt(np.maximum(aa - ((sa @ QV.T) ** 2).sum(1), 1e-24))     # |M d*| per surrogate
        null = (sa @ E) / (nrm[:, None] * ne[None, :])
        exceed += (np.abs(null) >= np.abs(r)[None, :] - 1e-12).sum(0)
        sm += null.sum(0)
        sq += (null ** 2).sum(0)
        done += len(sa)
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


MAX_VALUE_FEATURES = 60   # features per values request (the panel asks page by page)


def group_values(adata: sc.AnnData, group_col: str, group1: str, group2: str, feature_ids: List[str]) -> Dict[str, Any]:
    """The raw values of some features in the two groups (the panel's distribution plot). Same spots and same values as
    the contrast uses: gene expression from adata.X, everything else through the feature catalogue. Values are rounded
    to 4 significant digits (plotting only). Features this dataset does not have are listed in `missing`; none found -> 404."""
    if group1 == group2:
        raise ContrastError("same_group", "Group 1 and group 2 must differ", 422)
    ids = list(dict.fromkeys(feature_ids))
    if not ids:
        raise ContrastError("no_features", "Give at least one feature", 422)
    if len(ids) > MAX_VALUE_FEATURES:
        raise ContrastError("too_many_features", f"At most {MAX_VALUE_FEATURES} features per request", 422)
    labels = _group_labels(adata, group_col)
    m1, m2 = (labels == group1).to_numpy(), (labels == group2).to_numpy()
    if not m1.any() or not m2.any():
        raise ContrastError("group_too_small", f"Group '{group1 if not m1.any() else group2}' has no spots in this dataset", 422)

    found: Dict[str, Any] = {}
    missing: List[str] = []
    genes = [i for i in ids if i.startswith(f"{GENE_LAYER}::")]
    if genes:
        var = pd.Index(adata.var_names.astype(str))
        pos = {}
        for fid in genes:
            hits = np.flatnonzero(var == fid.split("::", 1)[1])
            if len(hits):
                pos[fid] = int(hits[0])
            else:
                missing.append(fid)
        if pos:
            cols = _gene_columns(adata, list(pos.values()), np.arange(adata.n_obs))
            for k, fid in enumerate(pos):
                found[fid] = (f"Gene: {fid.split('::', 1)[1]}", cols[:, k])
    catalog = None
    for fid in ids:
        if fid in found or fid in genes:
            continue
        catalog = catalog or scorr.get_feature_catalog(adata)
        info = catalog.features.get(fid)
        if info is None:
            missing.append(fid)
            continue
        found[fid] = (info["name"], np.asarray(scorr.get_feature_vector(adata, info), dtype=float))
    if not found:
        raise ContrastError("feature_not_found", f"Feature '{ids[0]}' is not in this dataset" if len(ids) == 1
                            else "None of these features is in this dataset", 404)

    def clean(x: np.ndarray) -> List[Optional[float]]:
        return [float(f"{t:.4g}") if np.isfinite(t) else None for t in np.asarray(x, dtype=float)]

    return {
        "group_col": group_col, "group1": group1, "group2": group2, "n1": int(m1.sum()), "n2": int(m2.sum()),
        "features": [{"feature_id": fid, "name": found[fid][0], "group1": clean(found[fid][1][m1]),
                      "group2": clean(found[fid][1][m2])} for fid in ids if fid in found],
        "missing": missing,
    }


# ---------------------------------------------------------------------------------------------------------------------
# Across sections: the same contrast in several sections (e.g. one per patient), lined up by feature.
# Sections are the replicates: every section is tested against its own spatial null, and the summary counts how many
# sections agree in direction (and pass |z| > Z_STRONG) instead of pooling spots, which share patient and slide effects.
# The BRCA stroma use case reports its replication this way (use_cases/brca/analysis/143_stroma_pathway_replication.py).
# ---------------------------------------------------------------------------------------------------------------------
MAX_SECTIONS = 8
Z_STRONG = 1.96


def layer_feature_ids(adata: sc.AnnData, category: str) -> List[str]:
    """The feature ids the layer offers in this dataset (for the gene layer: its most variable genes)."""
    catalog = scorr.get_feature_catalog(adata)
    if category == GENE_LAYER:
        return [f"{GENE_LAYER}::{adata.var_names[i]}" for i in _top_variable_genes(adata, catalog)]
    cat = catalog.categories.get(category)
    if cat is None or len(cat["ids"]) > MAX_FEATURES:
        return []
    return list(cat["ids"])


def _module_genes(adata: sc.AnnData, row: Dict[str, Any]) -> Optional[frozenset]:
    """The gene set behind a module score (GENIE3 regulon or SPONGE module), None for other features. Modules are built
    per dataset, so a regulon of the same name can hold different genes in two sections."""
    key = row.get("obsm_key") or ""
    uns_key = "genie_genesets" if key.endswith("_genie3") else "sponge_genesets" if key.endswith("_sponge") else None
    sets = adata.uns.get(uns_key) if uns_key else None
    if not isinstance(sets, dict) or row.get("column") not in sets:
        return None
    return frozenset(str(g) for g in np.asarray(sets[row["column"]]).ravel())


def _same_section(a: Dict[str, Any], b: Dict[str, Any]) -> bool:
    """Whether two sections of the request are views of one section (e.g. measured and Tangram-mapped)."""
    sa, sb = (a.get("section_info") or {}).get("sample"), (b.get("section_info") or {}).get("sample")
    if sa and sb:
        return sa == sb
    names_a, names_b = pd.Index(a["adata"].obs_names), pd.Index(b["adata"].obs_names)
    common = names_a.intersection(names_b)
    if len(common) < 0.1 * min(len(names_a), len(names_b)):
        return False
    try:
        scorr.check_same_section(a["adata"], b["adata"], names_a.get_indexer(common), names_b.get_indexer(common))
    except scorr.CorrelationError:
        return False
    return True


def compute_cross_section_contrast(
    sections: List[Dict[str, Any]],
    category: str,
    adjust_composition: bool = False,
    adjust_depth: bool = False,
    n_surrogates: int = DEFAULT_SURROGATES,
) -> Dict[str, Any]:
    """
    One contrast per section, each with its own grouping and group labels (pathologists name the same class differently
    in each section), over the features every section has.

    sections: [{"label", "dataset_id", "adata", "group_col", "group1", "group2", "section_info"}], section_info being
    {"sample", "st_stage"} of a pipeline result or None.
    Per feature: the per-section results, the direction (sign of the median z), how many sections share it
    (n_same) and how many of those pass |z| > Z_STRONG (n_strong). No pooled p-value: with few sections the sections
    are the sample size (four of four in the same direction is p = 0.125 in a two-sided sign test).
    """
    if not 2 <= len(sections) <= MAX_SECTIONS:
        raise ContrastError("section_count", f"Choose between 2 and {MAX_SECTIONS} sections.", 422)
    for i, a in enumerate(sections):
        for b in sections[i + 1:]:
            if a["dataset_id"] == b["dataset_id"] or _same_section(a, b):
                raise ContrastError(
                    "duplicate_section",
                    f"'{a['label']}' and '{b['label']}' are views of the same section (for example measured and "
                    "Tangram-mapped data), so they are not independent replicates. Keep one of them.",
                    422, sections=[a["label"], b["label"]])

    per_ids = [layer_feature_ids(s["adata"], category) for s in sections]
    for s, ids in zip(sections, per_ids):
        if not ids:
            raise ContrastError("unknown_layer", f"{s['label']}: this layer is not available.", 404, section=s["label"])
    shared = set(per_ids[0]).intersection(*per_ids[1:])
    common = [f for f in per_ids[0] if f in shared]
    if len(common) < 2:
        raise ContrastError(
            "no_common_features",
            f"The sections share {len(common)} feature(s) of this layer; at least 2 are needed.", 422)

    results = []
    for s in sections:
        try:
            results.append(compute_group_contrast(
                s["adata"], s["group_col"], s["group1"], s["group2"], category,
                adjust_composition, adjust_depth, n_surrogates, seed=0, feature_ids=common))
        except ContrastError as err:
            raise ContrastError(err.code, f"{s['label']}: {err.args[0] if err.args else err.code}", err.status,
                                section=s["label"], **{k: v for k, v in err.details.items() if k != "section"})

    by_id = [{row["id"]: row for row in res["features"]} for res in results]
    stat_keys = ("r", "z", "p", "q", "auc", "mean1", "mean2")
    features = []
    for fid in common:
        rows = [b.get(fid) for b in by_id]
        present = [r for r in rows if r is not None]
        if not present:
            continue
        zs = np.array([r["z"] for r in present])
        med = float(np.median(zs))
        direction = int(np.sign(med) or np.sign(zs.mean()))
        same = [r for r in present if np.sign(r["z"]) == direction and direction != 0]
        gene_sets = [_module_genes(s["adata"], r) for s, r in zip(sections, rows) if r is not None]
        module = None
        if gene_sets and all(g is not None for g in gene_sets):
            jac = [len(x & y) / max(len(x | y), 1) for i, x in enumerate(gene_sets) for y in gene_sets[i + 1:]]
            module = {"identical": all(j == 1.0 for j in jac), "min_jaccard": float(min(jac)) if jac else 1.0}
        ref = present[0]
        features.append({
            "id": fid, "name": ref["name"], "symbol": ref["symbol"], "category": ref["category"],
            "obsm_key": ref["obsm_key"], "column": ref["column"], "obs_col": ref["obs_col"],
            "direction": direction, "n_sections": len(present), "n_same": len(same),
            "n_strong": sum(1 for r in same if abs(r["z"]) > Z_STRONG),
            "median_z": med, "median_r": float(np.median([r["r"] for r in present])),
            "module_genes": module,
            "sections": [None if r is None else {k: r[k] for k in stat_keys} for r in rows],
        })
    features.sort(key=lambda f: (-f["n_strong"], -f["n_same"], -abs(f["median_z"])))

    return {
        "category": category, "label": results[0]["label"], "z_strong": Z_STRONG,
        "n_common": len(common), "n_layer": [len(ids) for ids in per_ids],
        "sections": [{
            "label": s["label"], "dataset_id": s["dataset_id"], "group_col": s["group_col"],
            "group1": s["group1"], "group2": s["group2"], "n1": res["n1"], "n2": res["n2"],
            "n_surrogates": res["n_surrogates"], "p_resolution": res["p_resolution"],
            "adjustment": res["adjustment"], "dropped": res["dropped"],
        } for s, res in zip(sections, results)],
        "features": features,
    }
