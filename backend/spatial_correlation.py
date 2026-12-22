# backend/spatial_correlation.py

"""
On-demand spatial correlation engine for SWARM.
Extracts per-cell continuous score matrices across regulatory and multiomic layers:
- TF Activity (AUCell / GSVA / ssGSEA / VIPER, decoupleR ULM)
- chromVAR Motif Deviations / z-scores
- Pathway Activity (PROGENy / PROSITY)
- Filtered continuous numeric obs attributes (excluding spatial coordinates, IDs, and constant metadata)

Calculates pairwise Pearson correlation, Spearman rank correlation, and Bivariate Moran's I
spatial co-location scores, and detects circularity / dependency relationships between features.

TODO (Performance optimization):
If dataset sizes increase significantly and on-demand calculation becomes a bottleneck,
pre-compute or cache pairwise correlation matrices during dataset ingestion / backend startup.
"""

import re
import weakref
from typing import Any, Dict, List, Optional, Set, Tuple
import numpy as np
import pandas as pd
from scipy import sparse, stats
import scanpy as sc

from gene_lookup import GeneLookupError, resolve_gene

# Default k for spatial k-nearest neighbors in Bivariate Moran's I
DEFAULT_SPATIAL_KNN = 6

# Known spatial coordinates, image indices, and record identifiers to exclude from obs metadata
KNOWN_NON_ATTRIBUTE_KEYS: Set[str] = {
    "barcode",
    "centroid",
    "observation_joinid",
    "cell_id",
    "id",
    "guid",
    "array_row",
    "array_col",
    "arrayrow",
    "arraycol",
    "array_x",
    "array_y",
    "array row",
    "array col",
    "spatial_x",
    "spatial_y",
    "spatial_row",
    "spatial_col",
    "x_original",
    "y_original",
    "original_x",
    "original_y",
    "orig_x",
    "orig_y",
    "x_orig",
    "y_orig",
    "_x",
    "_y",
    "__x",
    "__y",
    "x",
    "y",
    "pxl_col_in_fullres",
    "pxl_row_in_fullres",
    "pxl_col",
    "pxl_row",
    "pixel_x",
    "pixel_y",
    "imagecol",
    "imagerow",
    "image_col",
    "image_row",
    "image_x",
    "image_y",
    "x_coord",
    "y_coord",
    "coord_x",
    "coord_y",
    "coords_x",
    "coords_y",
    "center_x",
    "center_y",
    "centroid_x",
    "centroid_y",
    "x_centroid",
    "y_centroid",
    "grid_x",
    "grid_y",
    "grid_row",
    "grid_col",
    "spot_x",
    "spot_y",
    "spot_row",
    "spot_col",
}

# Known internal/state properties mapped to other dedicated tabs
RESERVED_TAB_KEYS: Set[str] = {
    "leiden",
    "leiden_centrality",
    "leiden_co_occurrence",
    "leiden_nhood_enrichment",
    "degree_centrality",
    "average_clustering",
    "closeness_centrality",
    "co_occurrence",
    "regulatory_scores",
    "aucell_genie3",
    "aucell_sponge",
    "ligand_receptor_relationships",
    "cell_comp_tf_activity_similarity",
    "tf_activity",
    "pathway_activity",
    "gene_expression",
    "chromvar_total_sum",
    "chromvar_moranI",
    "chromvar_gearyC",
    "diff_motif_activity_top_motifs",
    "color",
}


def is_spatial_or_identifier_key(key: str) -> bool:
    """Matches the exact exclusions used across SWARM attribute selection (attribute-filters.ts)."""
    if not key:
        return True
    lower = key.lower().strip()
    if lower in KNOWN_NON_ATTRIBUTE_KEYS:
        return True
    if re.match(r"^_+[xy]$", lower) or re.match(r"^[xy]$", lower):
        return True
    if re.match(r"^(?:spatial|array|grid|pxl|pixel|image|orig(?:inal)?|center|centroid|spot|coord|pos)_(?:x|y|row|col)$", lower):
        return True
    if re.match(r"^(?:x|y)_(?:orig(?:inal)?|coord|centroid|spatial|grid|pixel|pxl|pos|index)$", lower):
        return True
    return False


def is_reserved_tab_key(key: str) -> bool:
    """Excludes keys reserved for other dedicated UI tabs or raw network scores."""
    lower = key.lower().strip()
    if lower in RESERVED_TAB_KEYS or key in RESERVED_TAB_KEYS:
        return True
    if lower.endswith("_genie3") or lower.endswith("_sponge"):
        return True
    return False


class CorrelationError(Exception):
    """A correlation request that cannot be answered. `code` is a stable machine-readable
    identifier, `message` is for people, `status` is the HTTP status the route should use.

    Codes: gene_not_found, gene_ambiguous (409), feature_table_not_found, feature_column_not_found,
    feature_not_found (all 404); feature_not_numeric, feature_constant, feature_all_missing,
    too_few_observations, no_shared_cells, different_sections (all 422)."""

    def __init__(self, code: str, message: str, status: int = 422, **details: Any):
        super().__init__(message)
        self.code = code
        self.message = message
        self.status = status
        self.details = {k: v for k, v in details.items() if v is not None}

    def to_body(self) -> Dict[str, Any]:
        # "detail" (a string) keeps clients that read FastAPI's usual error shape working.
        return {"detail": self.message, "error": {"code": self.code, "message": self.message, **self.details}}


def _gene_error(err: GeneLookupError) -> CorrelationError:
    status = 409 if err.code == "gene_ambiguous" else 404
    return CorrelationError(err.code, err.message, status, gene=err.gene, candidates=err.candidates)


def _extract_raw(matrix: Any, index: int) -> np.ndarray:
    """Extract 1D float array (NaN / inf kept, so missing data can be told from zeros)."""
    if sparse.issparse(matrix):
        vec = matrix[:, index].toarray().ravel()
    elif isinstance(matrix, pd.DataFrame):
        # One column, not DataFrame.values (a copy of the whole table: ~100 MB for the LIANA tables).
        vec = matrix.iloc[:, index].to_numpy()
        if vec.dtype.kind not in "fiub":
            return vec.ravel()  # label column: the callers reject non-numeric vectors
    else:
        vec = np.asarray(matrix[:, index]).ravel()
    # float16 / float32 matrices (X stored as float16 to save space): do all statistics in float64,
    # otherwise np.std underflows and Moran's I is wrong for low-expressed genes
    if vec.dtype.kind == "f" and vec.dtype != np.float64:
        vec = vec.astype(np.float64)
    return vec


def _is_all_missing(vec: np.ndarray) -> bool:
    return vec.dtype.kind == "f" and len(vec) > 0 and not np.isfinite(vec).any()


def _extract_vector(matrix: Any, index: int, missing: Optional[List[bool]] = None) -> np.ndarray:
    """Extract 1D dense float array from sparse matrix or numpy array at given index.
    NaN/inf become 0.0; if `missing` is a list, whether the column was entirely NaN is appended."""
    vec = _extract_raw(matrix, index)
    if missing is not None:
        missing.append(_is_all_missing(vec))
    return np.nan_to_num(vec, nan=0.0, posinf=0.0, neginf=0.0)


# ---------------------------------------------------------------------------------------------
# Feature catalogue: every numeric per-spot quantity of a dataset (obsm tables, obs columns,
# genes), so the correlation heatmap and the feature search can cover all of them.
# ---------------------------------------------------------------------------------------------

# obsm table -> (category id, label shown in the UI, prefix of the feature name). The category ids
# "tf_activity", "chromvar" and "pathway" are what the frontend's map-sync already understands; every
# other table is its own category named after its obsm key, so a feature id `<category>::<column>`
# is also a valid `<obsm key>::<column>` id for resolve_feature_or_dynamic.
_TABLE_LABELS: Dict[str, Tuple[str, str, str]] = {
    "aucell_scores_genie3": ("tf_activity", "TF-GRN AUCell", "TF"),
    "aucell_scores": ("tf_activity", "TF-GRN AUCell", "TF"),
    "tf_activity": ("tf_activity", "TF-GRN AUCell", "TF"),
    # Legacy table name; not AUCell (DoRothEA regulons are scored with a decoupleR method)
    "dorothea": ("dorothea", "TF activity (DoRothEA)", "TF DoRothEA"),
    "tf_auc": ("tf_activity", "TF-GRN AUCell", "TF"),
    "viper_scores_genie3": ("viper_scores_genie3", "TF-GRN VIPER", "VIPER"),
    "spongeffects_ssGSEA_scores_genie3": ("spongeffects_ssGSEA_scores_genie3", "TF-GRN ssGSEA", "ssGSEA"),
    "spongeffects_GSVA_scores_genie3": ("spongeffects_GSVA_scores_genie3", "TF-GRN GSVA", "GSVA"),
    "aucell_scores_sponge": ("aucell_scores_sponge", "SPONGE AUCell", "SPONGE AUCell"),
    "viper_scores_sponge": ("viper_scores_sponge", "SPONGE VIPER", "SPONGE VIPER"),
    "spongeffects_ssGSEA_scores_sponge": ("spongeffects_ssGSEA_scores_sponge", "SPONGE ssGSEA", "SPONGE ssGSEA"),
    "spongeffects_GSVA_scores_sponge": ("spongeffects_GSVA_scores_sponge", "SPONGE GSVA", "SPONGE GSVA"),
    "chromvar_spot_scores": ("chromvar", "ChromVAR motif", "Motif"),
    "chromvar_deviations": ("chromvar", "ChromVAR motif", "Motif"),
    "chromvar_zscores": ("chromvar", "ChromVAR motif", "Motif"),
    "chromvar": ("chromvar", "ChromVAR motif", "Motif"),
    "motif_deviations": ("chromvar", "ChromVAR motif", "Motif"),
    "pathway_activity_score_mlm": ("pathway", "Pathway (PROGENy)", "Pathway"),
    "pathway_activity": ("pathway", "Pathway (PROGENy)", "Pathway"),
    "progeny": ("pathway", "Pathway (PROGENy)", "Pathway"),
    "pathway_scores": ("pathway", "Pathway (PROGENy)", "Pathway"),
    "pathway_activity_padj_mlm": ("pathway_activity_padj_mlm", "Pathway adj. p-value", "Pathway padj"),
    "tf_activity_score_ulm": ("tf_activity_score_ulm", "TF activity (ULM)", "TF ULM"),
    "tf_activity_padj_ulm": ("tf_activity_padj_ulm", "TF activity adj. p-value (ULM)", "TF ULM padj"),
    "cell_comp_tf_activity_score_ulm": ("cell_comp_tf_activity_score_ulm", "TF activity (ULM)", "TF ULM"),
    "cell_comp_tf_activity_padj_ulm": ("cell_comp_tf_activity_padj_ulm", "TF activity adj. p-value (ULM)", "TF ULM padj"),
    "cell_comp_tf_activity_cosine_similarity": ("cell_comp_tf_activity_cosine_similarity", "Cell type - TF similarity", "Cell type-TF"),
    "ligand_receptor_cosine_similarity": ("ligand_receptor_cosine_similarity", "Ligand-receptor similarity", "LR"),
    "ligand_receptor_p_value": ("ligand_receptor_p_value", "Ligand-receptor p-value", "LR p"),
    "ligand_receptor_nmf_factors": ("ligand_receptor_nmf_factors", "Ligand-receptor NMF factor", "LR factor"),
    "tangram_ct_pred": ("tangram_ct_pred", "Cell-type abundance (Tangram)", "Cell type"),
}

# Display order of the categories in the heatmap (anything not listed follows alphabetically).
_CATEGORY_ORDER = [
    "obs_metadata", "gene_expression", "tangram_ct_pred", "pathway", "tf_activity",
    "viper_scores_genie3", "spongeffects_ssGSEA_scores_genie3", "spongeffects_GSVA_scores_genie3",
    "tf_activity_score_ulm", "cell_comp_tf_activity_score_ulm", "chromvar", "ligand_receptor_nmf_factors",
    "ligand_receptor_cosine_similarity", "cell_comp_tf_activity_cosine_similarity",
]

# Tables of significance values: searchable, but not part of the default heatmap.
_NON_DEFAULT_MARKERS = ("padj", "p_value", "pvalue")

# TF scores of the same regulon computed by different methods are not independent of each other.
_TF_SCORE_CATEGORIES = {
    "tf_activity", "viper_scores_genie3", "spongeffects_ssGSEA_scores_genie3",
    "spongeffects_GSVA_scores_genie3", "cell_comp_tf_activity_score_ulm", "tf_activity_score_ulm",
}

DEFAULT_PER_CATEGORY = 25
MAX_PER_CATEGORY = 200
MAX_EXTRA_FEATURES = 60
MAX_MATRIX_FEATURES = 600  # hard cap on the heatmap size
MIN_MATRIX_FEATURES = 40
# n_features * n_cells budget of the float32 matrices (keeps the 186k-cell Xenium sets at a few hundred MB)
FEATURE_CELL_BUDGET = 4e7


def _category_rank(category: str) -> Tuple[int, str]:
    return (_CATEGORY_ORDER.index(category), category) if category in _CATEGORY_ORDER else (len(_CATEGORY_ORDER), category)


def _array_column_names(adata: sc.AnnData, key: str, n_cols: int) -> Optional[List[str]]:
    """Column names of a plain-array obsm table (None when there are none: embeddings etc.)."""
    for uns_key in (f"{key}_colnames", f"{key}_names"):
        if uns_key in adata.uns:
            names = [str(n) for n in list(adata.uns[uns_key])]
            if len(names) == n_cols:
                return names
    if key.startswith("chromvar") and "chromvar_motifs" in adata.uns:
        names = [str(n) for n in list(np.asarray(adata.uns["chromvar_motifs"]))]
        if len(names) == n_cols:
            return names
    return None


class FeatureCatalog:
    """Index of the numeric features of one AnnData: features (id -> info) and categories
    (category -> label/ids). Built from names and dtypes only, no data is read; variances are
    computed lazily and cached."""

    def __init__(self) -> None:
        self.features: Dict[str, Dict[str, Any]] = {}
        self.categories: Dict[str, Dict[str, Any]] = {}
        self._variances: Dict[str, np.ndarray] = {}
        self._genes: Optional[Tuple[List[str], np.ndarray]] = None
        self._gene_names_lower: Optional[List[str]] = None

    def add(self, info: Dict[str, Any], label: str, default: bool) -> None:
        self.features[info["id"]] = info
        cat = self.categories.setdefault(
            info["category"], {"category": info["category"], "label": label, "default": default, "ids": []}
        )
        cat["ids"].append(info["id"])


def _build_catalog(adata: sc.AnnData) -> FeatureCatalog:
    catalog = FeatureCatalog()

    # obsm tables
    for key in list(adata.obsm.keys()):
        if key.startswith("X_") or key in ("spatial", "spatial_grid"):
            continue
        table = adata.obsm[key]
        category, label, prefix = _TABLE_LABELS.get(key, (key, key.replace("_", " ").title(), key.replace("_", " ").title()))
        if isinstance(table, pd.DataFrame):
            names = [str(c) for c in table.columns]
            numeric = [pd.api.types.is_numeric_dtype(t) for t in table.dtypes]
        else:
            if sparse.issparse(table) or getattr(table, "ndim", 0) != 2 or not np.issubdtype(table.dtype, np.number):
                continue
            names = _array_column_names(adata, key, table.shape[1])
            if names is None:
                continue  # unnamed arrays are embeddings, not features
            numeric = [True] * len(names)
        default = not any(m in key.lower() for m in _NON_DEFAULT_MARKERS)
        for idx, (name, ok) in enumerate(zip(names, numeric)):
            fid = f"{category}::{name}"
            if not ok or not name or "::" in name or fid in catalog.features:
                continue
            symbol = name.replace("Motif_", "").replace("_zscore", "").replace("TF_", "").strip().upper()
            catalog.add(
                {
                    "id": fid, "name": f"{prefix}: {name}", "category": category, "label": label,
                    "symbol": symbol, "obsm_key": key, "col_idx": idx, "column": name,
                },
                label, default,
            )

    # obs columns (continuous attributes, strictly filtered)
    for col in adata.obs.columns:
        if is_spatial_or_identifier_key(col) or is_reserved_tab_key(col):
            continue
        if not pd.api.types.is_numeric_dtype(adata.obs[col]):
            continue
        col_series = pd.to_numeric(adata.obs[col], errors="coerce").dropna()
        if len(col_series) < 2 or col_series.nunique() <= 1 or float(col_series.var()) <= 1e-12:
            continue
        catalog.add(
            {
                "id": f"obs::{col}", "name": f"Obs: {col.replace('_', ' ').title()}", "category": "obs_metadata",
                "label": "Observation attribute", "symbol": col.upper(), "obs_col": col, "column": col,
            },
            "Observation attribute", True,
        )
    return catalog


_CATALOGS: "weakref.WeakKeyDictionary[Any, FeatureCatalog]" = weakref.WeakKeyDictionary()


def get_feature_catalog(adata: sc.AnnData) -> FeatureCatalog:
    """The (cached) feature catalogue of an AnnData."""
    try:
        cached = _CATALOGS.get(adata)
        if cached is not None:
            return cached
    except TypeError:
        cached = None
    catalog = _build_catalog(adata)
    try:
        _CATALOGS[adata] = catalog
    except TypeError:
        pass
    return catalog


def extract_all_score_features(adata: sc.AnnData) -> Dict[str, Dict[str, Any]]:
    """All numeric obsm / obs features of the dataset (id -> info); see FeatureCatalog."""
    return get_feature_catalog(adata).features


def _column_block(table: Any, col_idx: np.ndarray) -> np.ndarray:
    if isinstance(table, pd.DataFrame):
        return table.iloc[:, col_idx].to_numpy(dtype=np.float64, na_value=np.nan)
    return np.asarray(table[:, col_idx], dtype=np.float64)


def _category_variances(adata: sc.AnnData, catalog: FeatureCatalog, category: str) -> np.ndarray:
    """Variance of each feature of a category (same order as its ids), in column blocks."""
    cached = catalog._variances.get(category)
    if cached is not None:
        return cached
    ids = catalog.categories[category]["ids"]
    out = np.zeros(len(ids), dtype=np.float64)
    by_table: Dict[str, List[Tuple[int, int]]] = {}
    for pos, fid in enumerate(ids):
        info = catalog.features[fid]
        if "obs_col" in info:
            raw = pd.to_numeric(adata.obs[info["obs_col"]], errors="coerce").to_numpy(dtype=np.float64)
            out[pos] = float(np.nanvar(raw)) if np.isfinite(raw).any() else 0.0
        else:
            by_table.setdefault(info["obsm_key"], []).append((pos, info["col_idx"]))
    for key, pairs in by_table.items():
        table = adata.obsm[key]
        positions = np.array([p for p, _ in pairs])
        cols = np.array([c for _, c in pairs])
        for start in range(0, len(cols), 512):
            block = _column_block(table, cols[start:start + 512])
            with np.errstate(all="ignore"):
                var = np.nanvar(block, axis=0)
            out[positions[start:start + 512]] = np.nan_to_num(var, nan=0.0)
    catalog._variances[category] = out
    return out


def _gene_variances(adata: sc.AnnData, catalog: FeatureCatalog) -> Tuple[List[str], np.ndarray]:
    """(gene names, expression variance) of the main expression matrix; empty when unavailable."""
    if catalog._genes is not None:
        return catalog._genes
    names: List[str] = []
    var = np.zeros(0)
    try:
        X = adata.X
        if X is not None and adata.n_vars > 0:
            if sparse.issparse(X):
                X64 = X.astype(np.float64)
                mean = np.asarray(X64.mean(axis=0)).ravel()
                sq = np.asarray(X64.multiply(X64).mean(axis=0)).ravel()
                var = sq - mean ** 2
            else:
                var = np.zeros(adata.n_vars)
                for start in range(0, adata.n_vars, 512):
                    var[start:start + 512] = np.nanvar(
                        np.asarray(X[:, start:start + 512], dtype=np.float64), axis=0)
            names = [str(g) for g in adata.var_names]
    except Exception as exc:  # a huge or unusual X must not break the whole matrix
        print(f"[spatial_correlation] gene variances unavailable: {type(exc).__name__}: {exc}")
        names, var = [], np.zeros(0)
    catalog._genes = (names, np.nan_to_num(var, nan=0.0))
    return catalog._genes


def _select_default_ids(
    adata: sc.AnnData, catalog: FeatureCatalog, categories: Optional[List[str]],
    per_category: int, max_features: int,
) -> Tuple[List[str], List[Dict[str, Any]]]:
    """Features shown by default: per category the `per_category` most variable ones (all of them
    for small categories), shrunk until the heatmap fits `max_features`. Returns (ids, one summary
    row per available category)."""
    wanted = set(categories) if categories else None

    def pick(limit: int) -> Dict[str, List[str]]:
        picked: Dict[str, List[str]] = {}
        for category, info in catalog.categories.items():
            if (wanted is not None and category not in wanted) or (wanted is None and not info["default"]):
                continue
            ids = info["ids"]
            var = _category_variances(adata, catalog, category)
            order = [i for i in np.argsort(-var, kind="stable") if var[i] > 1e-12]
            cap = limit * 2 if category == "obs_metadata" else limit
            picked[category] = [ids[i] for i in sorted(order[:cap])]
        if wanted is None or "gene_expression" in wanted:
            names, gvar = _gene_variances(adata, catalog)
            if len(names):
                order = [i for i in np.argsort(-gvar, kind="stable")[:limit] if gvar[i] > 1e-12]
                picked["gene_expression"] = [f"gene_expression::{names[i]}" for i in order]
        return picked

    limit = per_category
    picked = pick(limit)
    while sum(len(v) for v in picked.values()) > max_features and limit > 3:
        limit = max(3, int(limit * 0.7))
        picked = pick(limit)

    ids: List[str] = []
    for category in sorted(picked, key=_category_rank):
        ids.extend(picked[category])

    names, _ = _gene_variances(adata, catalog)
    summary = []
    for category in sorted(set(catalog.categories) | {"gene_expression"}, key=_category_rank):
        if category == "gene_expression":
            if not len(names):
                continue
            label, total, default = "Gene expression", len(names), True
        else:
            info = catalog.categories[category]
            label, total, default = info["label"], len(info["ids"]), info["default"]
        summary.append({
            "category": category, "label": label, "n_total": total,
            "n_shown": len(picked.get(category, [])), "default": default,
        })
    return ids, summary


def search_features(adata: sc.AnnData, query: str = "", category: Optional[str] = None, limit: int = 30) -> Dict[str, Any]:
    """Case-insensitive substring search over every feature name (obsm tables, obs columns and genes).
    Exact matches first, then prefix matches, then the rest. With an empty query and a category,
    lists that category's first entries."""
    catalog = get_feature_catalog(adata)
    q = query.strip().lower()
    hits: List[Tuple[int, int, Dict[str, Any]]] = []

    def consider(name: str, info: Dict[str, Any]) -> None:
        lower = name.lower()
        if q and q not in lower:
            return
        rank = 0 if lower == q else 1 if lower.startswith(q) else 2
        if not catalog.categories.get(info["category"], {"default": True})["default"]:
            rank += 3  # significance tables after the scores themselves
        hits.append((rank, len(name), info))

    for fid, info in catalog.features.items():
        if category and info["category"] != category:
            continue
        consider(info.get("column") or info["name"], info)

    if not category or category == "gene_expression":
        if catalog._gene_names_lower is None:
            genes = set(map(str, adata.var_names))
            if adata.raw is not None:
                genes.update(map(str, adata.raw.var_names))
            catalog._gene_names_lower = sorted(genes)
        for gene in catalog._gene_names_lower:
            if q and q not in gene.lower():
                continue
            consider(gene, {"id": f"gene_expression::{gene}", "name": f"Gene: {gene}", "category": "gene_expression",
                            "label": "Gene expression", "column": gene})

    hits.sort(key=lambda h: (h[0], h[1], h[2]["id"]))
    return {
        "features": [
            {"id": i["id"], "name": i["name"], "category": i["category"], "label": i["label"]}
            for _, _, i in hits[:limit]
        ],
        "total": len(hits),
    }


def get_feature_vector(adata: sc.AnnData, feature_info: Dict[str, Any], missing: Optional[List[bool]] = None) -> np.ndarray:
    """Retrieves the 1D numeric vector for a given feature_info dict from AnnData."""
    if "obsm_key" in feature_info:
        matrix = adata.obsm[feature_info["obsm_key"]]  # DataFrames are indexed per column in _extract_raw
        return _extract_vector(matrix, feature_info["col_idx"], missing)
    elif "obs_col" in feature_info:
        raw = pd.to_numeric(adata.obs[feature_info["obs_col"]], errors='coerce').values.astype(float)
        if missing is not None:
            missing.append(_is_all_missing(raw))
        return np.nan_to_num(raw, nan=0.0, posinf=0.0, neginf=0.0)
    else:
        return np.zeros(adata.n_obs, dtype=float)


def build_spatial_weight_matrix(adata_or_coords: Any, k: int = DEFAULT_SPATIAL_KNN) -> sparse.csr_matrix:
    """Builds a spatial k-nearest neighbor row-standardized weight matrix W.

    Accepts either an AnnData (uses its own obsm coordinates) or a raw coordinate array directly
    -- the latter is what cross-dataset correlation needs, since Bivariate Moran's I there must be
    computed over just the cells common to both datasets, not adata.obsm['spatial'] in full.
    """
    if isinstance(adata_or_coords, np.ndarray):
        coords = adata_or_coords
        n_obs = coords.shape[0]
    else:
        adata = adata_or_coords
        coords = None
        if 'spatial' in adata.obsm:
            coords = adata.obsm['spatial']
        elif 'spatial_grid' in adata.obsm:
            coords = adata.obsm['spatial_grid']
        elif 'X_umap' in adata.obsm:
            coords = adata.obsm['X_umap']
        n_obs = adata.n_obs
    if coords is None or n_obs < 2:
        return sparse.csr_matrix((n_obs, n_obs))

    from sklearn.neighbors import NearestNeighbors
    nbrs = NearestNeighbors(n_neighbors=min(k + 1, n_obs), algorithm='auto').fit(coords)
    distances, indices = nbrs.kneighbors(coords)

    row_ind = []
    col_ind = []
    data = []

    for i in range(n_obs):
        nn_indices = indices[i, 1:]
        nn_dists = distances[i, 1:]
        weights = 1.0 / (nn_dists + 1e-6)
        weights_norm = weights / np.sum(weights)

        for j_idx, weight in zip(nn_indices, weights_norm):
            row_ind.append(i)
            col_ind.append(j_idx)
            data.append(weight)

    W = sparse.csr_matrix((data, (row_ind, col_ind)), shape=(n_obs, n_obs))
    return W


# ---------------------------------------------------------------------------------------------
# Adjustment for cell-type composition. Most per-spot scores are spatially structured mainly
# because the cell-type mix changes across the tissue, so a raw correlation of two scores often
# restates "both follow the same cell type". The optional adjustment regresses the cell-type
# abundances (and an intercept) out of both features and correlates the residuals (partial
# correlation given composition).
# ---------------------------------------------------------------------------------------------

# obsm tables that hold per-spot cell-type abundances / proportions, in order of preference.
_COMPOSITION_KEYS = (
    "celltype_scores", "tangram_ct_pred", "cell_type_scores", "celltype_proportions",
    "cell_type_proportions", "cell2location_abundance", "stereoscope_proportions",
)
# a residual with less than this fraction of the feature's own spread counts as "explained by composition"
_COMPOSITION_RESIDUAL_TOL = 1e-6

# obs columns that measure how much was sequenced in a spot, in order of preference. The first two
# groups are real library size / detected genes (written by backend/scripts/backfill_depth_columns.py
# or by the pipeline); `rna_count_based_density` is the fallback for datasets that only carry
# Tangram's density prior, which ranks with depth but is computed from the normalised matrix.
_DEPTH_KEYS = (
    "n_counts", "total_counts", "nCount_RNA", "n_umi", "n_genes", "n_genes_by_counts",
    "nFeature_RNA", "rna_count_based_density",
)
# depth columns entering the design on a log10 scale (counts span orders of magnitude)
_DEPTH_LOG_KEYS = ("n_counts", "total_counts", "nCount_RNA", "n_umi")
# at most this many depth columns are used, in _DEPTH_KEYS order (one size + one detection measure)
_MAX_DEPTH_COVARIATES = 2


def find_composition_table(adata: sc.AnnData) -> Optional[str]:
    """obsm key of the dataset's cell-type composition table (>= 2 numeric columns), or None."""
    for key in _COMPOSITION_KEYS:
        if key not in adata.obsm:
            continue
        table = adata.obsm[key]
        if isinstance(table, pd.DataFrame):
            ok = table.shape[1] >= 2 and all(pd.api.types.is_numeric_dtype(t) for t in table.dtypes)
        else:
            ok = (not sparse.issparse(table) and getattr(table, "ndim", 0) == 2 and table.shape[1] >= 2
                  and np.issubdtype(table.dtype, np.number))
        if ok:
            return key
    return None


def find_depth_columns(adata: sc.AnnData) -> List[str]:
    """obs columns describing the sequencing depth / detection of a spot (at most
    `_MAX_DEPTH_COVARIATES`, in `_DEPTH_KEYS` order), or []."""
    found: List[str] = []
    for key in _DEPTH_KEYS:
        if key not in adata.obs.columns or not pd.api.types.is_numeric_dtype(adata.obs[key]):
            continue
        values = pd.to_numeric(adata.obs[key], errors="coerce")
        if values.notna().sum() < 2 or float(np.nanvar(values.to_numpy(dtype=np.float64))) <= 1e-12:
            continue
        found.append(key)
        if len(found) >= _MAX_DEPTH_COVARIATES:
            break
    return found


def _depth_matrix(adata: sc.AnnData, columns: List[str], rows: Optional[np.ndarray] = None) -> np.ndarray:
    """The depth columns as a design block; count-like columns enter as log10(1 + x)."""
    blocks = []
    for col in columns:
        v = pd.to_numeric(adata.obs[col], errors="coerce").to_numpy(dtype=np.float64)
        v = np.nan_to_num(v, nan=float(np.nanmedian(v)) if np.isfinite(np.nanmedian(v)) else 0.0,
                          posinf=0.0, neginf=0.0)
        if col in _DEPTH_LOG_KEYS:
            v = np.log10(np.clip(v, 0.0, None) + 1.0)
        blocks.append(v[rows] if rows is not None else v)
    return np.column_stack(blocks)


def adjustment_basis(
    adata: sc.AnnData,
    composition_key: Optional[str] = None,
    depth_columns: Optional[List[str]] = None,
    rows: Optional[np.ndarray] = None,
) -> np.ndarray:
    """Orthonormal basis Q (n_spots x rank) of [1, composition?, depth?]. Compositions sum to 1 per
    spot, so the design is rank deficient; the SVD keeps only the independent directions."""
    n = adata.n_obs if rows is None else len(rows)
    blocks = [np.ones((n, 1))]
    if composition_key is not None:
        table = adata.obsm[composition_key]
        C = np.asarray(table.to_numpy() if isinstance(table, pd.DataFrame) else table, dtype=np.float64)
        C = np.nan_to_num(C, nan=0.0, posinf=0.0, neginf=0.0)
        blocks.append(C[rows] if rows is not None else C)
    if depth_columns:
        blocks.append(_depth_matrix(adata, depth_columns, rows))
    X = np.column_stack(blocks)
    U, s, _ = np.linalg.svd(X, full_matrices=False)
    keep = s > s[0] * 1e-8
    return U[:, keep]


def composition_basis(adata: sc.AnnData, key: str, rows: Optional[np.ndarray] = None) -> np.ndarray:
    """Orthonormal basis of [1, composition] (kept for callers that only adjust for composition)."""
    return adjustment_basis(adata, composition_key=key, rows=rows)


def residualise(Q: np.ndarray, V: np.ndarray) -> np.ndarray:
    """Remove the part of V (spots on the last axis) that lies in the span of Q."""
    V = np.asarray(V, dtype=np.float64)
    return V - (V @ Q) @ Q.T


def compute_bivariate_morans_i(x: np.ndarray, y: np.ndarray, W: sparse.csr_matrix) -> float:
    """Computes Bivariate Moran's I (I_xy) for two spatial vectors x and y."""
    std_x = np.std(x)
    std_y = np.std(y)
    if std_x == 0 or std_y == 0:
        return 0.0

    z_x = (x - np.mean(x)) / std_x
    z_y = (y - np.mean(y)) / std_y

    N = len(x)
    if N <= 1 or W.nnz == 0:
        return 0.0

    W_zy = W.dot(z_y)
    bivariate_i = float(np.dot(z_x, W_zy) / (N - 1))
    return float(np.clip(bivariate_i, -1.0, 1.0))


def check_circularity_dependency(feat_a: Dict[str, Any], feat_b: Dict[str, Any]) -> Tuple[bool, str]:
    """
    Checks whether two features have potential circularity or direct computational dependency.
    """
    if feat_a["id"] == feat_b["id"]:
        return True, "Identical feature self-comparison"

    sym_a = feat_a.get("symbol", "").upper()
    sym_b = feat_b.get("symbol", "").upper()

    cat_a = feat_a.get("category")
    cat_b = feat_b.get("category")

    if sym_a and sym_b and sym_a == sym_b:
        if (cat_a == "chromvar" and cat_b == "tf_activity") or (cat_b == "chromvar" and cat_a == "tf_activity"):
            return False, "Independent multiomic cross-layer (RNA Regulon vs ATAC Motif)"
        if cat_a == cat_b:
            return True, f"Both metrics measure the same symbol '{sym_a}' in the same layer"
        if cat_a in _TF_SCORE_CATEGORIES and cat_b in _TF_SCORE_CATEGORIES:
            return True, f"Two scores of the same regulon '{sym_a}' (different methods)"

    return False, "Independent cross-layer comparison"


def compute_spatial_correlation_matrix(
    adata: sc.AnnData,
    selected_genes=None,
    extra_features: Optional[List[str]] = None,
    categories: Optional[List[str]] = None,
    per_category: int = DEFAULT_PER_CATEGORY,
    adjust_composition: bool = False,
    adjust_depth: bool = False,
) -> Dict[str, Any]:
    """
    Pairwise Pearson / bivariate Moran's I matrices over a selection of the dataset's features.

    With `adjust_composition` the cell-type abundances (find_composition_table) and an intercept are
    regressed out of every feature first, so both matrices describe the residuals (partial
    correlation given composition). With `adjust_depth` the same is done for the dataset's
    sequencing-depth columns (find_depth_columns: library size and/or detected genes, counts on a
    log10 scale); the two can be combined, and then one design holds both. The covariate columns
    themselves, and any feature the covariates explain completely, are left out (listed under
    "adjustment"."dropped").

    The selection is every category of the feature catalogue (obs attributes, genes, cell-type
    abundances, pathways, TF scores of every method, ChromVAR motifs, ligand-receptor scores, ...)
    with its `per_category` most variable features (all of a small category), shrunk so the matrix
    stays within a size budget that depends on the number of cells; `categories` restricts it to
    some categories (also the significance tables that are off by default). `selected_genes` and
    `extra_features` (feature ids as listed by search_features) are always added on top.
    """
    catalog = get_feature_catalog(adata)
    features = catalog.features
    n_obs = adata.n_obs
    per_category = int(min(max(per_category, 3), MAX_PER_CATEGORY))
    composition_key = find_composition_table(adata)
    depth_cols = find_depth_columns(adata)
    if adjust_composition and composition_key is None:
        raise CorrelationError(
            "no_composition",
            "This dataset has no cell-type composition table to adjust for.", 422,
        )
    if adjust_depth and not depth_cols:
        raise CorrelationError(
            "no_depth",
            "This dataset has no sequencing-depth column (n_counts / n_genes) to adjust for.", 422,
        )

    requested = [f"gene_expression::{g}" for g in dict.fromkeys(selected_genes or [])]
    requested += [f for f in dict.fromkeys(extra_features or []) if f not in requested]

    max_features = int(min(MAX_MATRIX_FEATURES, max(MIN_MATRIX_FEATURES, FEATURE_CELL_BUDGET // max(1, n_obs))))
    default_ids, category_summary = _select_default_ids(
        adata, catalog, categories, per_category, max(MIN_MATRIX_FEATURES // 2, max_features - len(requested)))

    feat_list: List[Dict[str, Any]] = []
    vectors: List[np.ndarray] = []
    for feature_id in list(dict.fromkeys(default_ids + requested)):
        try:
            # resolve_feature_or_dynamic does the (case-insensitive) gene lookup and raises a
            # CorrelationError (gene_not_found / gene_ambiguous / ...) that the route turns into a
            # JSON error; catalogue ids resolve without any lookup.
            info, vec = resolve_feature_or_dynamic(adata, feature_id, features)
        except CorrelationError:
            if feature_id in requested:
                raise  # the user asked for this one: say what is wrong with it
            continue  # a default pick that cannot be read must not break the whole heatmap
        feat_list.append(info)
        vectors.append(vec)

    dropped: List[str] = []
    n_covariates = 0
    if (adjust_composition or adjust_depth) and feat_list:
        Q = adjustment_basis(adata, composition_key if adjust_composition else None,
                             depth_cols if adjust_depth else None)
        n_covariates = Q.shape[1] - 1
        V = np.vstack(vectors).astype(np.float64)
        spread = V.std(axis=1)
        R = residualise(Q, V)
        kept: List[int] = []
        for i, info in enumerate(feat_list):
            is_covariate = (adjust_composition and info.get("obsm_key") == composition_key) or (
                adjust_depth and info.get("obs_col") in depth_cols)
            explained = not (R[i].std() > _COMPOSITION_RESIDUAL_TOL * max(spread[i], 1e-12))
            if is_covariate or explained:
                dropped.append(info["name"])
            else:
                kept.append(i)
        feat_list = [feat_list[i] for i in kept]
        vectors = [R[i] for i in kept]
        del V, R

    n_feats = len(feat_list)
    if n_feats == 0:
        return {
            "features": [], "pearson_matrix": [], "moran_matrix": [], "circularity_pairs": [],
            "categories": category_summary, "per_category": per_category, "max_features": max_features,
            "adjustment": {
                "available": composition_key is not None, "applied": False, "table": composition_key,
                "depth_available": bool(depth_cols), "depth_applied": False, "depth_columns": depth_cols,
                "dropped": [],
            },
        }

    # Group by category (display order), keeping the variance order inside each category.
    order = sorted(range(n_feats), key=lambda i: (_category_rank(feat_list[i]["category"]), i))
    feat_list = [feat_list[i] for i in order]
    vectors = [vectors[i] for i in order]

    W = build_spatial_weight_matrix(adata)

    # Standardised vectors, float32: n_features x n_cells stays small even for 186k cells.
    Z = np.zeros((n_feats, n_obs), dtype=np.float32)
    for i, v in enumerate(vectors):
        std = float(np.std(v))
        if std > 0:
            Z[i] = (v - np.mean(v)) / std
    del vectors

    if n_obs > 1:
        pearson_mat = np.dot(Z, Z.T) / (n_obs - 1)
        pearson_mat = np.clip(np.nan_to_num(pearson_mat, nan=0.0), -1.0, 1.0)
    else:
        pearson_mat = np.zeros((n_feats, n_feats), dtype=np.float32)

    # Bivariate Moran's I: moran[i, j] = z_i . (W z_j) / (n - 1), W applied in feature blocks.
    moran_mat = np.zeros((n_feats, n_feats), dtype=np.float32)
    if n_obs > 1 and W.nnz > 0:
        for start in range(0, n_feats, 32):
            block = Z[start:start + 32]
            Wz = np.asarray(W.dot(block.T.astype(np.float64)), dtype=np.float32)  # (n_obs, b)
            moran_mat[:, start:start + 32] = np.dot(Z, Wz) / (n_obs - 1)
        moran_mat = np.clip(np.nan_to_num(moran_mat, nan=0.0), -1.0, 1.0)

    # Dependency warnings, only the dependent pairs (not a full n x n matrix of dicts).
    circularity_pairs: List[List[Any]] = []
    by_symbol: Dict[str, List[int]] = {}
    for i, f in enumerate(feat_list):
        sym = str(f.get("symbol", "")).upper()
        if sym:
            by_symbol.setdefault(sym, []).append(i)
    for members in by_symbol.values():
        for a in range(len(members)):
            for b in range(a + 1, len(members)):
                i, j = members[a], members[b]
                is_dep, reason = check_circularity_dependency(feat_list[i], feat_list[j])
                if is_dep:
                    circularity_pairs.append([i, j, reason])
                    circularity_pairs.append([j, i, reason])

    feature_meta = []
    for f in feat_list:
        meta = {
            "id": f["id"], "name": f["name"], "category": f["category"], "symbol": f.get("symbol", ""),
            "label": f.get("label")
            or ("Gene expression" if f["category"] == "gene_expression" else None)
            or (catalog.categories.get(f["category"], {}).get("label"))
            or f["category"],
        }
        for key in ("obsm_key", "column"):
            if f.get(key) is not None:
                meta[key] = f[key]
        feature_meta.append(meta)

    shown: Dict[str, int] = {}
    for f in feat_list:
        shown[f["category"]] = shown.get(f["category"], 0) + 1
    for row in category_summary:
        row["n_shown"] = shown.get(row["category"], 0)

    return {
        "features": feature_meta,
        "pearson_matrix": np.round(pearson_mat, 3).tolist(),
        "moran_matrix": np.round(moran_mat, 3).tolist(),
        "circularity_pairs": circularity_pairs,
        "categories": category_summary,
        "per_category": per_category,
        "max_features": max_features,
        "adjustment": {
            "available": composition_key is not None, "applied": bool(adjust_composition),
            "table": composition_key,
            "depth_available": bool(depth_cols), "depth_applied": bool(adjust_depth),
            "depth_columns": depth_cols if adjust_depth else [],
            "n_covariates": n_covariates, "dropped": dropped,
        },
    }


def extract_obsm_vector(adata: sc.AnnData, obsm_key: str, col_identifier: Any, missing: Optional[List[bool]] = None) -> Optional[np.ndarray]:
    if obsm_key not in adata.obsm:
        return None
    obsm_data = adata.obsm[obsm_key]
    colnames = None
    matrix = None
    if isinstance(obsm_data, pd.DataFrame):
        colnames = list(obsm_data.columns)
        matrix = obsm_data  # indexed per column by _extract_raw (no copy of the whole table)
    elif f"{obsm_key}_colnames" in adata.uns:
        colnames = list(adata.uns[f"{obsm_key}_colnames"])
        matrix = obsm_data
    elif f"{obsm_key}_names" in adata.uns:
        colnames = list(adata.uns[f"{obsm_key}_names"])
        matrix = obsm_data
    else:
        matrix = obsm_data
        names = _array_column_names(adata, obsm_key, matrix.shape[1]) if hasattr(matrix, 'shape') and len(matrix.shape) == 2 else None
        if names is not None:
            colnames = names
        elif hasattr(matrix, 'shape') and len(matrix.shape) == 2:
            colnames = [str(i) for i in range(matrix.shape[1])]

    def _extract_if_numeric(idx: int) -> Optional[np.ndarray]:
        vec = _extract_vector(matrix, idx, missing)
        # A non-numeric obsm column (e.g. a categorical similarity/classification label like
        # "cell_comp_tf_activity_category") comes back here as an object/string array rather than
        # raising -- np.nan_to_num silently passes it through -- and only fails much later with a
        # confusing raw "unsupported operand type(s) for /: 'str' and 'int'" from scipy deep inside
        # the correlation math. Treat it as not-found here instead, same as the obs-column guards
        # in resolve_feature_or_dynamic, so it surfaces as a clear "feature not found" error.
        return vec if np.issubdtype(vec.dtype, np.number) else None

    if colnames is not None and matrix is not None:
        target = str(col_identifier).strip()
        str_cols = [str(c).strip() for c in colnames]
        if target in str_cols:
            idx = str_cols.index(target)
            return _extract_if_numeric(idx)
        # Try case-insensitive or stripped match
        target_lower = target.lower()
        for idx, c in enumerate(str_cols):
            if c.lower() == target_lower:
                return _extract_if_numeric(idx)
        if isinstance(col_identifier, int) and 0 <= col_identifier < matrix.shape[1]:
            return _extract_if_numeric(col_identifier)
    return None


def _find_gene(adata: sc.AnnData, gene: str) -> Optional[Tuple[str, Any, int]]:
    """Locates `gene` with the shared lookup (gene_lookup.resolve_gene: exact var_name, unique
    case-insensitive var_name, unique case-insensitive var['symbol'], Ensembl id), in adata.var_names
    and then adata.raw.var_names. Returns (canonical name, expression matrix, column index), or None
    if the gene is in neither. Raises GeneLookupError when the name is ambiguous."""
    try:
        match, source = resolve_gene(adata, gene, include_raw=True, suggest=False)
    except GeneLookupError as err:
        if err.code == "gene_not_found":
            return None
        raise
    return match.canonical, (adata.X if source == "X" else adata.raw.X), match.index


def _not_found_error(adata: sc.AnnData, feature_id: str, category: str, symbol: str, sub_col: Optional[str], gene_err: Optional[GeneLookupError]) -> CorrelationError:
    """The most specific error for a feature id that nothing resolved."""
    if gene_err is not None:
        return _gene_error(gene_err)
    if category == "obsm" or category in adata.obsm:
        table = symbol if category == "obsm" else category
        column = sub_col if category == "obsm" else symbol
        if table not in adata.obsm:
            return CorrelationError(
                "feature_table_not_found", f"Feature table '{table}' does not exist in this dataset.", 404,
                table=table, feature_id=feature_id,
            )
        return CorrelationError(
            "feature_column_not_found", f"Column '{column}' does not exist in feature table '{table}'.", 404,
            table=table, column=column, feature_id=feature_id,
        )
    if category in ("obs", "obs_metadata"):
        return CorrelationError(
            "feature_column_not_found", f"Column '{symbol}' does not exist in the cell metadata (obs).", 404,
            table="obs", column=symbol, feature_id=feature_id,
        )
    if "::" not in feature_id:
        # A bare name that is neither a metadata column nor a score column: most likely a gene
        try:
            resolve_gene(adata, symbol, include_raw=True)
        except GeneLookupError as err:
            return _gene_error(err)
    return CorrelationError("feature_not_found", f"Feature '{feature_id}' not found in dataset.", 404, feature_id=feature_id)


# Map colour-by views that are derived from an obsm table when the geojson is built
# (visium_to_geojson.py) rather than stored as columns. view -> candidate obsm tables.
DERIVED_VIEWS = {
    "chromvar_total_sum": ("chromvar_activity", "chromvar_spot_scores"),
    "pathway_activity": ("pathway_activity_score_mlm",),
    "tf_activity": ("tf_activity_score_ulm",),
}


def _resolve_derived_view(adata: sc.AnnData, view: str, feature_id: str) -> Optional[Tuple[Dict[str, Any], np.ndarray]]:
    """Reproduces what the map shows for a derived colour-by view, so the correlation drawer's
    default feature matches the map: chromvar_total_sum is the per-cell sum over all motifs;
    pathway_activity / tf_activity show the table's first column (visium_to_geojson.get_obsm
    default). Returns None when the underlying table is absent."""
    for key in DERIVED_VIEWS[view]:
        if key not in adata.obsm:
            continue
        table = adata.obsm[key]
        matrix = table.values if isinstance(table, pd.DataFrame) else np.asarray(table)
        if matrix.ndim != 2 or matrix.shape[1] == 0 or not np.issubdtype(matrix.dtype, np.number):
            continue
        matrix = matrix.astype(float)
        if view == "chromvar_total_sum":
            raw = np.nansum(matrix, axis=1)
            name = "ChromVAR: total sum over all motifs"
        else:
            raw = matrix[:, 0]
            if isinstance(table, pd.DataFrame):
                col = str(table.columns[0])
            else:
                names = adata.uns.get(f"{key}_colnames", adata.uns.get(f"{key}_names"))
                col = str(list(names)[0]) if names is not None and len(names) else "column 0"
            name = f"{view.replace('_', ' ').title()}: {col} (map default)"
        feat = {
            "id": feature_id,
            "name": name,
            "category": view,
            "symbol": view.upper(),
            "obsm_key": key,
            "all_missing": _is_all_missing(raw),
        }
        return feat, np.nan_to_num(raw, nan=0.0, posinf=0.0, neginf=0.0)
    return None


def resolve_feature_or_dynamic(adata: sc.AnnData, feature_id: str, all_features: Dict[str, Any]) -> Tuple[Dict[str, Any], np.ndarray]:
    """Resolves a feature id to (feature info, vector). Raises CorrelationError for anything that
    cannot be resolved; info["all_missing"] is True when the source column held no finite value
    (the vector is then all zeros)."""
    missing: List[bool] = []
    if feature_id in all_features:
        feat = all_features[feature_id]
        vec = get_feature_vector(adata, feat, missing)
        if np.std(vec) > 0 or len(vec) > 0:
            return {**feat, "all_missing": bool(missing and missing[-1])}, vec

    parts = feature_id.split("::")
    category = parts[0]
    symbol = parts[1] if len(parts) > 1 else feature_id
    sub_col = parts[2] if len(parts) > 2 else None

    # 1. Specified obsm key (e.g. obsm::lr_scores::COL12A1^ITGA11_ITGB1 or obsm::aucell_scores_genie3::B-cells)
    if (category == "obsm" or category in adata.obsm) and (sub_col or symbol):
        ob_key = symbol if category == "obsm" else category
        col_target = sub_col if category == "obsm" else symbol
        vec = extract_obsm_vector(adata, ob_key, col_target, missing)
        if vec is not None:
            feat = {
                "id": feature_id,
                "name": f"{ob_key.replace('_', ' ').title()}: {col_target}",
                "category": category,
                "symbol": str(col_target).upper(),
                "obsm_key": ob_key,
                "all_missing": bool(missing and missing[-1]),
            }
            return feat, vec
        missing.clear()
        # An obsm column that exists but is not numeric (a label table) is not a gene either
        if ob_key in adata.obsm and extract_obsm_vector_present(adata, ob_key, col_target):
            raise CorrelationError(
                "feature_not_numeric", f"'{col_target}' in feature table '{ob_key}' holds labels, not numeric values.", 422,
                table=ob_key, column=str(col_target), feature_id=feature_id,
            )

    # 1b. Derived map views. The map's colour-by properties `chromvar_total_sum`, `pathway_activity`
    # and `tf_activity` are computed while building the geojson and are not stored in the h5ad,
    # but the drawer's default feature (before any table row is picked) is `obs::<view>`.
    if category in ("obs", "obs_metadata") and symbol in DERIVED_VIEWS:
        derived = _resolve_derived_view(adata, symbol, feature_id)
        if derived is not None:
            return derived

    # 2. Dynamic Gene Expression
    # Gene names go through the shared lookup (gene_lookup.py): datasets differ in casing convention
    # (a mapped dataset may store `gfap` where its dissociated counterpart has `GFAP`), and the drawer
    # sends whatever casing the gene was picked with -- often from the *other* dataset in compare
    # mode -- or an Ensembl id.
    gene_err: Optional[GeneLookupError] = None
    try:
        gene_source = _find_gene(adata, symbol)
    except GeneLookupError as err:
        gene_source, gene_err = None, err
    if category == "gene_expression" and gene_source is None:
        # Never fall back to an all-zero vector here: that is indistinguishable from a real,
        # unexpressed gene and yields a plausible-looking (flat, r = 0) result.
        if gene_err is not None:
            raise _gene_error(gene_err)
        try:
            resolve_gene(adata, symbol, include_raw=True)
        except GeneLookupError as err:
            raise _gene_error(err)
    if gene_source is not None:
        gene, matrix, idx = gene_source
        vec = _extract_vector(matrix, idx, missing)

        feat = {
            "id": feature_id,
            "name": f"Gene: {gene}",
            "category": "gene_expression",
            "symbol": gene.upper(),
            "all_missing": bool(missing and missing[-1]),
        }
        return feat, vec

    # 3. Dynamic Obs Metadata
    # is_numeric_dtype guard: a categorical column (leiden, cell_type, ...) coerced through
    # pd.to_numeric(errors='coerce').fillna(0.0) doesn't fail loudly, it silently becomes an
    # all-zero vector -- indistinguishable from a real, flat feature. This matters here more than
    # it would look like it should, because the live-correlation drawer's default feature (before
    # the user has picked a real one from a table) is whatever's currently colored on the map,
    # which is leiden/cell_type on first load -- so this path used to be reached on every fresh
    # drawer open, correlating against fabricated zeros instead of surfacing "pick a feature".
    def _obs_feature() -> Tuple[Dict[str, Any], np.ndarray]:
        raw = pd.to_numeric(adata.obs[symbol], errors='coerce').values.astype(float)
        feat = {
            "id": feature_id,
            "name": f"Obs: {symbol.replace('_', ' ').title()}",
            "category": "obs_metadata",
            "symbol": symbol.upper(),
            "all_missing": _is_all_missing(raw),
        }
        return feat, np.nan_to_num(raw, nan=0.0, posinf=0.0, neginf=0.0)

    if (
        (category == "obs" or category == "obs_metadata")
        and symbol in adata.obs.columns
        and pd.api.types.is_numeric_dtype(adata.obs[symbol])
    ):
        return _obs_feature()

    # 4. Search ALL obsm matrices in adata for symbol or sub_col
    search_target = sub_col or symbol
    for ob_key in adata.obsm.keys():
        if ob_key in ['spatial', 'spatial_grid', 'X_umap', 'X_pca', 'X_tsne', 'X_diffmap']:
            continue
        missing.clear()
        vec = extract_obsm_vector(adata, ob_key, search_target, missing)
        if vec is not None and np.std(vec) > 0:
            feat = {
                "id": feature_id,
                "name": f"{ob_key.replace('_', ' ').title()}: {search_target}",
                "category": ob_key,
                "symbol": str(search_target).upper(),
                "obsm_key": ob_key,
                "all_missing": bool(missing and missing[-1]),
            }
            return feat, vec

    # 5. Search obs columns as fallback
    if symbol in adata.obs.columns and pd.api.types.is_numeric_dtype(adata.obs[symbol]):
        return _obs_feature()

    # Nothing numeric matched this id. Note this can legitimately happen for a categorical column
    # that *does* exist (leiden, cell_type, ...) -- steps 3/5 above deliberately skip those rather
    # than "resolving" them into a meaningless all-zero vector, so raise here instead of returning
    # one, so the caller gets a clear error instead of a scatterplot that looks like real (flat)
    # data.
    if symbol in adata.obs.columns:
        raise CorrelationError(
            "feature_not_numeric",
            f"'{symbol}' is a categorical label (e.g. cluster/cell type), not a numeric "
            f"score -- pick a specific gene or score to correlate instead.",
            422, table="obs", column=symbol, feature_id=feature_id,
        )
    raise _not_found_error(adata, feature_id, category, symbol, sub_col, gene_err)


def extract_obsm_vector_present(adata: sc.AnnData, obsm_key: str, col_identifier: Any) -> bool:
    """Whether obsm[obsm_key] has a column called `col_identifier` (numeric or not)."""
    obsm_data = adata.obsm[obsm_key]
    if isinstance(obsm_data, pd.DataFrame):
        cols = [str(c).strip().lower() for c in obsm_data.columns]
    elif f"{obsm_key}_colnames" in adata.uns:
        cols = [str(c).strip().lower() for c in adata.uns[f"{obsm_key}_colnames"]]
    elif f"{obsm_key}_names" in adata.uns:
        cols = [str(c).strip().lower() for c in adata.uns[f"{obsm_key}_names"]]
    else:
        return False
    return str(col_identifier).strip().lower() in cols


# Pearson needs at least 3 points; fewer is not a correlation
MIN_OBSERVATIONS = 3

# Two datasets are paired spot by spot only when both are views of one section: the measured ST data
# and its Tangram projection, which keeps the measured spots with their coordinates (swarm_nextflow
# tangram_mapping.py). A Visium barcode is a position on the capture array and every capture area uses
# the same barcodes, so different sections share hundreds of barcodes that cover unrelated tissue.
# Share of the shared barcodes that must sit at the same position in both datasets
SAME_SECTION_MIN_MATCH = 0.99
SAME_SECTION_HINT = (
    "Spots are only paired between two views of the same section (measured and Tangram-mapped data of "
    "one sample); different sections share barcodes without sharing tissue."
)


def check_same_section(
    adata_a: sc.AnnData,
    adata_b: sc.AnnData,
    idx_a: np.ndarray,
    idx_b: np.ndarray,
    section_a: Optional[Dict[str, Any]] = None,
    section_b: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """
    Decides whether two datasets are views of the same section, so that their spots can be paired by
    barcode, and raises CorrelationError("different_sections") if not. idx_a / idx_b index the shared
    barcodes in each dataset.

    section_a / section_b: {"sample", "st_stage"} from a swarm_nextflow result's config, None for
    other datasets. Both tests must pass:
    1. Sample: if both datasets name a pipeline sample, it is the same one.
    2. Position: at least SAME_SECTION_MIN_MATCH of the shared barcodes have the same coordinates in
       both datasets. Different sections put a shared barcode at different positions (the BRCA
       patients by about 400 px).
    Returns {"kind", "n_shared", "sample", "stages"}; kind is "mapped_vs_measured" when the stages
    say so, otherwise "same_section".
    """
    section_a, section_b = section_a or {}, section_b or {}
    sample_a, sample_b = section_a.get("sample"), section_b.get("sample")
    if sample_a and sample_b and sample_a != sample_b:
        raise CorrelationError(
            "different_sections",
            f"The main dataset is sample '{sample_a}' and the compare dataset is sample '{sample_b}'. "
            + SAME_SECTION_HINT,
            422, sample_a=sample_a, sample_b=sample_b,
        )

    n_shared = len(idx_a)
    key = next((k for k in ("spatial", "spatial_grid") if k in adata_a.obsm and k in adata_b.obsm), None)
    if key is None:
        raise CorrelationError(
            "different_sections",
            "The two datasets cannot be checked for coming from the same section: at least one has no "
            "spot coordinates. " + SAME_SECTION_HINT,
            422, n_shared=int(n_shared),
        )
    coords_a = np.asarray(adata_a.obsm[key], dtype=float)[idx_a, :2]
    coords_b = np.asarray(adata_b.obsm[key], dtype=float)[idx_b, :2]
    # Same position up to float32 rounding, relative to the extent of the section
    extent = float(np.nanmax(np.ptp(np.vstack([coords_a, coords_b]), axis=0))) if n_shared else 0.0
    same_position = np.all(np.abs(coords_a - coords_b) <= 1e-6 * max(extent, 1.0), axis=1)
    n_same = int(same_position.sum())
    if n_same < SAME_SECTION_MIN_MATCH * n_shared:
        raise CorrelationError(
            "different_sections",
            f"The two datasets share {n_shared} barcodes, but only {n_same} of them are at the same position "
            "in both, so they are different sections. " + SAME_SECTION_HINT,
            422, n_shared=int(n_shared), n_same_position=n_same,
        )

    stages = {section_a.get("st_stage"), section_b.get("st_stage")}
    return {
        "kind": "mapped_vs_measured" if stages == {"mapped", "dissociated"} else "same_section",
        "n_shared": int(n_shared),
        "sample": sample_a or sample_b,
        "stages": [section_a.get("st_stage"), section_b.get("st_stage")],
    }


def _canonical_name(feat: Dict[str, Any]) -> str:
    name = feat["name"]
    return name.split(": ", 1)[1] if feat.get("category") == "gene_expression" and ": " in name else name


def _resolve_side(adata: sc.AnnData, feature_id: str, all_features: Dict[str, Any], side: str):
    """resolve_feature_or_dynamic, tagging a CorrelationError with which side ("a"/"b") failed."""
    try:
        return resolve_feature_or_dynamic(adata, feature_id, all_features)
    except CorrelationError as err:
        err.details.setdefault("side", side)
        err.details.setdefault("feature_id", feature_id)
        raise


def get_pair_scatter_data(
    adata: sc.AnnData,
    feature_id_a: str,
    feature_id_b: str,
    adata_b: Optional[sc.AnnData] = None,
    adjust_composition: bool = False,
    adjust_depth: bool = False,
    section_a: Optional[Dict[str, Any]] = None,
    section_b: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """
    Computes cell-by-cell scatterplot vectors and regression stats for a selected pair of features.

    With `adjust_composition` both features are first residualised on the cell-type abundances of
    `adata` (and an intercept): the points, the trend line and every statistic then describe the
    partial association given composition. `adjust_depth` does the same for the sequencing-depth
    columns (find_depth_columns), and the two combine into one design. Pearson's p uses n - 2 - k
    degrees of freedom (k = number of covariates) and, like the unadjusted p, ignores spatial
    autocorrelation; Spearman's rho becomes the partial Spearman correlation (ranks, then the same
    residualisation).

    `adata_b` is the compare-view dataset when the Live Correlation drawer's two features come from
    different datasets (e.g. main map vs. compare map showing separate builtin/uploaded datasets).
    Defaults to `adata` itself when the pair is two properties of the same dataset. Cross-dataset
    pairs are only comparable where the two datasets are views of the same section (a Tangram
    -mapped object and its measured counterpart, which keep the same obs_names and coordinates):
    check_same_section tests this with the shared barcodes, their coordinates and, for pipeline
    results, section_a / section_b ({"sample", "st_stage"} from the datasets' configs).
    """
    adata_b = adata if adata_b is None else adata_b
    same_dataset = adata_b is adata

    all_features_a = extract_all_score_features(adata)
    all_features_b = all_features_a if same_dataset else extract_all_score_features(adata_b)
    # resolve_feature_or_dynamic handles: pre-extracted features, gene_expression, obs/obs_metadata
    # and returns both the feat dict AND the already-extracted vector. Do NOT re-call
    # get_feature_vector afterwards — that only handles obsm_key/obs_col and would return zeros
    # for any dynamically-resolved feature (e.g. obs::ligand_receptor_relationships).
    feat_a, vec_a_full = _resolve_side(adata, feature_id_a, all_features_a, "a")
    feat_b, vec_b_full = _resolve_side(adata_b, feature_id_b, all_features_b, "b")

    if same_dataset:
        common_ids = list(adata.obs_names)
        idx_a = np.arange(len(common_ids))
        vec_a, vec_b = vec_a_full, vec_b_full
        spatial_coords = adata.obsm.get('spatial')
        cluster_source, cluster_idx = adata, idx_a
        pairing = {"kind": "same_dataset", "n_shared": int(len(common_ids))}
    else:
        names_a = pd.Index(adata.obs_names)
        names_b = pd.Index(adata_b.obs_names)
        common_ids = names_a.intersection(names_b)
        if len(common_ids) == 0:
            raise CorrelationError(
                "no_shared_cells",
                "The main and compare datasets don't share any cells/spots to correlate -- "
                "cross-dataset correlation only works between two views of the same underlying "
                "tissue (e.g. Tangram-mapped vs. real-spatial).",
                422,
            )
        idx_a = names_a.get_indexer(common_ids)
        idx_b = names_b.get_indexer(common_ids)
        pairing = check_same_section(adata, adata_b, idx_a, idx_b, section_a, section_b)
        vec_a, vec_b = vec_a_full[idx_a], vec_b_full[idx_b]
        spatial_coords = adata.obsm['spatial'][idx_a] if 'spatial' in adata.obsm else None
        cluster_source, cluster_idx = adata, idx_a

    if len(vec_a) < MIN_OBSERVATIONS:
        raise CorrelationError(
            "too_few_observations",
            f"Only {len(vec_a)} overlapping observation(s); at least {MIN_OBSERVATIONS} are needed to correlate.",
            422, n_observations=int(len(vec_a)), min_observations=MIN_OBSERVATIONS,
        )
    for side, feat, vec in (("a", feat_a, vec_a), ("b", feat_b, vec_b)):
        if feat.get("all_missing"):
            raise CorrelationError(
                "feature_all_missing", f"Feature '{feat['name']}' has no values (all missing) in this dataset.", 422,
                side=side, feature_id=feat["id"], name=feat["name"],
            )
        if not np.std(vec) > 0:
            raise CorrelationError(
                "feature_constant",
                f"Feature '{feat['name']}' is constant over the compared observations (no variance), so it cannot be correlated.",
                422, side=side, feature_id=feat["id"], name=feat["name"],
            )

    composition_key = find_composition_table(adata)
    depth_cols = find_depth_columns(adata)
    adjusted = bool(adjust_composition or adjust_depth)
    n_covariates = 0
    if adjust_composition and composition_key is None:
        raise CorrelationError("no_composition", "This dataset has no cell-type composition table to adjust for.", 422)
    if adjust_depth and not depth_cols:
        raise CorrelationError("no_depth", "This dataset has no sequencing-depth column (n_counts / n_genes) to adjust for.", 422)
    if adjusted:
        what = " and ".join(([f"the cell-type composition ({composition_key})"] if adjust_composition else [])
                            + ([f"the sequencing depth ({', '.join(depth_cols)})"] if adjust_depth else []))
        Q = adjustment_basis(adata, composition_key if adjust_composition else None,
                             depth_cols if adjust_depth else None, idx_a)
        n_covariates = Q.shape[1] - 1
        raw_a, raw_b = vec_a, vec_b
        vec_a, vec_b = residualise(Q, vec_a), residualise(Q, vec_b)
        for side, feat, raw, res in (("a", feat_a, raw_a, vec_a), ("b", feat_b, raw_b, vec_b)):
            is_covariate = (adjust_composition and feat.get("obsm_key") == composition_key) or (
                adjust_depth and feat.get("obs_col") in depth_cols)
            if is_covariate or not (res.std() > _COMPOSITION_RESIDUAL_TOL * max(raw.std(), 1e-12)):
                raise CorrelationError(
                    "feature_explained_by_composition",
                    f"Feature '{feat['name']}' is fully explained by {what}, so nothing is left to correlate after adjusting.",
                    422, side=side, feature_id=feat["id"], name=feat["name"],
                )

    if np.std(vec_a) > 0 and np.std(vec_b) > 0:
        if adjusted:
            dof = max(len(vec_a) - 2 - n_covariates, 1)

            def _partial_p(rv: float) -> float:
                rv = float(np.clip(rv, -1.0, 1.0))
                if abs(rv) >= 1.0:
                    return 0.0
                return float(2 * stats.t.sf(abs(rv) * np.sqrt(dof / (1 - rv ** 2)), dof))

            r = float(np.corrcoef(vec_a, vec_b)[0, 1])
            p_val = _partial_p(r)
            ra = residualise(Q, stats.rankdata(raw_a))
            rb = residualise(Q, stats.rankdata(raw_b))
            rho = float(np.corrcoef(ra, rb)[0, 1]) if ra.std() > 0 and rb.std() > 0 else 0.0
            rho_p = _partial_p(rho)
            slope, intercept, r_val, p_val_ols, std_err = stats.linregress(vec_a, vec_b)
            r2 = float(r_val ** 2)
        else:
            r, p_val = stats.pearsonr(vec_a, vec_b)
            rho, rho_p = stats.spearmanr(vec_a, vec_b)
            slope, intercept, r_val, p_val_ols, std_err = stats.linregress(vec_a, vec_b)
            r2 = float(r_val ** 2)
    else:
        r, p_val, rho, slope, intercept, r2 = 0.0, 1.0, 0.0, 0.0, 0.0, 0.0

    W = build_spatial_weight_matrix(spatial_coords if spatial_coords is not None else adata)
    bivariate_i = compute_bivariate_morans_i(vec_a, vec_b, W)
    is_circ, reason = check_circularity_dependency(feat_a, feat_b)

    N = len(vec_a)
    indices = np.arange(N)
    if N > 2000:
        sample_idx = np.random.choice(N, size=2000, replace=False)
        sample_idx.sort()
    else:
        sample_idx = indices

    cell_ids = [str(common_ids[i]) for i in sample_idx]

    clusters = []
    cluster_obs = cluster_source.obs.iloc[cluster_idx[sample_idx]]
    if 'leiden' in cluster_source.obs:
        clusters = list(cluster_obs['leiden'].astype(str))
    elif 'cell_type' in cluster_source.obs:
        clusters = list(cluster_obs['cell_type'].astype(str))
    else:
        clusters = ["0"] * len(sample_idx)

    points = [
        {
            "cell_id": cell_ids[i],
            "x": float(vec_a[idx]),
            "y": float(vec_b[idx]),
            "cluster": clusters[i]
        }
        for i, idx in enumerate(sample_idx)
    ]

    bivariate_coords = {
        "cell_ids": [str(c) for c in common_ids],
        "x": [float(x) for x in vec_a],
        "y": [float(y) for y in vec_b]
    }

    return {
        # canonical_name: the one casing to display (genes: var['symbol'] when the dataset has it)
        "feature_a": {"id": feat_a["id"], "name": feat_a["name"], "category": feat_a["category"], "canonical_name": _canonical_name(feat_a)},
        "feature_b": {"id": feat_b["id"], "name": feat_b["name"], "category": feat_b["category"], "canonical_name": _canonical_name(feat_b)},
        "stats": {
            "pearson_r": float(r),
            "pearson_p": float(p_val),
            "spearman_rho": float(rho),
            "r_squared": float(r2),
            "slope": float(slope),
            "intercept": float(intercept),
            "bivariate_moran_i": float(bivariate_i),
            "is_dependent": is_circ,
            "dependency_reason": reason,
            "total_cells": int(N),
            "composition_adjusted": bool(adjust_composition),
            "composition_table": composition_key,
            "depth_adjusted": bool(adjust_depth),
            "depth_columns": depth_cols if adjust_depth else [],
            "depth_available": bool(depth_cols),
            "n_covariates": int(n_covariates),
        },
        "points": points,
        "bivariate_coords": bivariate_coords,
        # How the two features' spots were paired (check_same_section)
        "pairing": pairing,
    }
