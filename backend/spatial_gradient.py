"""Spatial gradients: how every feature of one score layer changes with the distance to a reference region.

The Group Contrast tab compares two groups of spots. This module takes one reference region (annotated classes, the spots
with the highest values of a score, or the spots with value 1 in a 0/1 attribute column), measures the distance of every tested spot to its nearest region spot, and
relates each feature of a layer to that distance:

  distance    Euclidean distance to the nearest spot of the region, in spot pitches (median nearest-neighbour distance).
  effect      (partial) Spearman correlation r between distance and feature, given the covariates of the Spatial
              Correlation tab (sequencing depth, cell-type composition). r > 0: the feature rises away from the region.
  reference   where r lies among the r of random compact regions of the same size (a random centre spot and its nearest
              spots, drawn from the spots the region could have covered), evaluated on the same tested spots.
              p is the two-sided empirical p (resolution 1 / (1 + regions)), q is Benjamini-Hochberg within the layer.
  profile     mean of the feature in distance bins of (nearly) equal counts that keep tied distances together, with the pointwise 5-95 % range of the random regions.

This is the design of the use-case scripts (use_cases/gbm/analysis/102, 50b and use_cases/brca/analysis/71). It is an
exploratory analysis: p says how unusual the region's position is among compact regions of this section. It does not
control a centre-to-edge trend of the tissue, a region made of many small patches, or a region that was defined from the
same data as the tested features. The result lists these cases when they apply (`RandomRegions.check`, `_region_notes`).

CHANGING THE METHOD. Everything that depends on the statistical approach sits in a `GradientMethod` (see METHODS at the
end of the method section). A method receives a `Problem` (distances, features, covariates, coordinates) and returns an
`effect` and a `p` per feature, optionally a reference interval and more columns. The options route sends the labels,
columns and caveats of all METHODS to the panel, which draws its selects, table and plots from them. So a new approach,
e.g. a spatial mixed model, is one new class in this file and needs no change in main.py or the frontend.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
from scipy.stats import rankdata

import group_contrast as gc
import spatial_correlation as scorr

GradientError = scorr.CorrelationError  # same {code, message, status} error body as the correlation routes

N_BINS = 6
MIN_REGION = 5
MIN_TESTED = 30            # at least 5 spots per distance bin
MAX_SPOTS = 20000
MAX_PROFILE_FEATURES = 60  # features per profile request (the panel asks page by page)
BAND = (5.0, 95.0)         # percentiles of the reference interval and of the profile band
# A random region drawn from a pool it nearly fills is always about the same region: warn, then refuse.
POOL_SHARE_WARN, POOL_SHARE_MAX = 0.5, 0.8


# ---------------------------------------------------------------------------------------------------------------------
# The reference region and the tested spots
# ---------------------------------------------------------------------------------------------------------------------
@dataclass(frozen=True)
class RegionSpec:
    """What the user chose. Region: `levels` of `group_col`, or (region_feature set) the top `region_top` % of a score. If
    region_feature is a 0/1 attribute column, its spots with value 1 are the region and `region_top` is not used.
    tested: 'outside' = all spots outside the region, 'all' = the whole section (region spots have distance 0),
    'levels' = the classes `tested_levels` of `group_col`."""
    group_col: Optional[str] = None
    levels: Tuple[str, ...] = ()
    region_feature: Optional[str] = None
    region_top: float = 10.0
    tested: str = "outside"
    tested_levels: Tuple[str, ...] = ()


@dataclass
class Region:
    """Resolved against one dataset. All index arrays are rows of adata; xy is in spot pitches."""
    label: str
    source: str                 # 'annotation' | 'score' | 'column' (0/1 attribute column)
    tested_label: str
    xy: np.ndarray              # all spots x 2
    region: np.ndarray          # rows of the region
    tested: np.ndarray          # rows of the tested spots
    pool: np.ndarray            # rows random regions are drawn from
    distance: np.ndarray        # of the tested spots
    feature_id: Optional[str] = None

    @property
    def pool_share(self) -> float:
        return len(self.region) / len(self.pool)


def _feature_values(adata: sc.AnnData, feature_id: str) -> Tuple[str, np.ndarray]:
    """(name, values of all spots) of a gene or of a feature of the catalogue."""
    if feature_id.startswith(f"{gc.GENE_LAYER}::"):
        gene = feature_id.split("::", 1)[1]
        hits = np.flatnonzero(adata.var_names.astype(str) == gene)
        if len(hits):
            return f"Gene: {gene}", gc._gene_columns(adata, [int(hits[0])], np.arange(adata.n_obs))[:, 0]
        if adata.raw is not None and gene in adata.raw.var_names:   # the feature search also offers genes of adata.raw
            col = adata.raw[:, gene].X
            col = col.toarray() if hasattr(col, "toarray") else np.asarray(col)
            return f"Gene: {gene}", np.nan_to_num(np.asarray(col, dtype=float).ravel())
    else:
        info = scorr.get_feature_catalog(adata).features.get(feature_id)
        if info is not None:
            return info["name"], np.asarray(scorr.get_feature_vector(adata, info), dtype=float)
    raise GradientError("feature_not_found", f"Feature '{feature_id}' is not in this dataset", 404)


def _zero_one_values(adata: sc.AnnData, info: Optional[Dict[str, Any]]) -> Optional[np.ndarray]:
    """Values of an attribute column that holds only 0 and 1 (NaN = unknown); None for every other feature. Only obs columns
    count: a gene that happens to have 0/1 counts is a score, not an annotation."""
    if not info or "obs_col" not in info:
        return None
    v = pd.to_numeric(adata.obs[info["obs_col"]], errors="coerce").to_numpy(dtype=float, na_value=np.nan)
    known = v[~np.isnan(v)]
    return v if len(known) and np.isin(known, (0.0, 1.0)).all() else None


def _coordinates(adata: sc.AnnData) -> np.ndarray:
    if "spatial" not in adata.obsm:
        raise GradientError("no_coordinates", "This dataset has no spatial coordinates", 422)
    xy = np.asarray(adata.obsm["spatial"], dtype=float)[:, :2]
    pitch = float(np.median(cKDTree(xy).query(xy, k=2)[0][:, 1]))
    if not np.isfinite(pitch) or pitch <= 0:
        raise GradientError("no_coordinates", "The spot coordinates of this dataset are not usable", 422)
    return xy / pitch


def _nearest(sources: np.ndarray, targets: np.ndarray) -> np.ndarray:
    """Distance of every target to its nearest source. Rounded, so that equal distances on the spot lattice stay ties
    instead of being ranked by floating-point noise."""
    return np.round(cKDTree(sources).query(targets)[0], 6)


def resolve_region(adata: sc.AnnData, spec: RegionSpec) -> Region:
    xy = _coordinates(adata)
    labels = gc._group_labels(adata, spec.group_col) if spec.group_col else None

    info = scorr.get_feature_catalog(adata).features.get(spec.region_feature) if spec.region_feature else None
    flags = _zero_one_values(adata, info)
    if flags is not None:
        hot, usable = flags == 1, ~np.isnan(flags)          # spots without a value may belong to the region: not used at all
        source, label = "column", f"{info['name']} (value 1)"
    elif spec.region_feature:
        name, v = _feature_values(adata, spec.region_feature)
        hot = v >= np.quantile(v, 1 - spec.region_top / 100.0)
        if hot.sum() > 2 * max(1.0, len(v) * spec.region_top / 100.0):
            raise GradientError(
                "score_ties", f"'{name}' has the same value in too many spots to pick its top {spec.region_top:g} %. "
                "Choose another score.", 422)
        source, label = "score", f"top {spec.region_top:g} % of {name}"
        usable = np.ones(adata.n_obs, dtype=bool)
    else:
        if labels is None or not spec.levels:
            raise GradientError("no_region", "Choose the classes that form the reference region", 422)
        unknown = [lv for lv in spec.levels if not (labels == lv).any()]
        if unknown:
            raise GradientError("unknown_class", f"'{unknown[0]}' is not a class of '{spec.group_col}'", 404)
        hot = labels.isin(spec.levels).to_numpy()
        source, label = "annotation", " + ".join(spec.levels)
        usable = labels.notna().to_numpy()      # spots without a label may belong to the region: not used at all

    if spec.tested == "levels":
        if labels is None or not spec.tested_levels:
            raise GradientError("no_tested_class", "Choose the class of spots to test", 422)
        if source == "annotation" and set(spec.tested_levels) & set(spec.levels):
            raise GradientError("same_class", "The tested class must not be part of the reference region", 422)
        tested = labels.isin(spec.tested_levels).to_numpy() & ~hot
        usable = usable & labels.notna().to_numpy()
        # The region could only have been anywhere outside the tested class, so random regions are drawn from there.
        pool, tested_label = usable & ~tested, " + ".join(spec.tested_levels)
    elif spec.tested == "all":
        tested, pool, tested_label = usable, usable, "whole section"
    elif spec.tested == "outside":
        tested, pool, tested_label = usable & ~hot, usable, "all spots outside the region"
    else:
        raise GradientError("unknown_tested", f"Unknown choice of spots to test: '{spec.tested}'", 422)

    region, rows = np.flatnonzero(hot), np.flatnonzero(tested)
    if len(region) < MIN_REGION:
        raise GradientError("region_too_small", f"The region needs at least {MIN_REGION} spots (got {len(region)})", 422)
    if len(rows) < MIN_TESTED:
        raise GradientError("too_few_spots", f"At least {MIN_TESTED} spots must be tested (got {len(rows)})", 422)
    if len(rows) > MAX_SPOTS:
        raise GradientError("too_many_spots", f"{len(rows)} spots to test; the limit is {MAX_SPOTS}.", 422)
    distance = _nearest(xy[region], xy[rows])
    if np.ptp(distance) <= 1e-9:
        raise GradientError("no_distance_range", "All tested spots have the same distance to the region", 422)
    return Region(label=label, source=source, tested_label=tested_label, xy=xy, region=region, tested=rows,
                  pool=np.flatnonzero(pool), distance=distance, feature_id=spec.region_feature)


def _patches(xy: np.ndarray, rows: np.ndarray) -> Tuple[int, float]:
    """Number of connected patches of the spots `rows` (neighbours within 1.5 pitches) and the share of the largest."""
    pairs = cKDTree(xy[rows]).query_pairs(1.5, output_type="ndarray")
    n = len(rows)
    graph = sparse.coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n))
    k, lab = connected_components(graph, directed=False)
    return int(k), float(np.bincount(lab).max() / n)


def _region_summary(reg: Region) -> Dict[str, Any]:
    n_patches, largest = _patches(reg.xy, reg.region)
    centre = reg.xy.mean(0)
    to_centre = np.linalg.norm(reg.xy[reg.tested] - centre, axis=1)
    rc = float(np.corrcoef(rankdata(reg.distance), rankdata(to_centre))[0, 1])
    return {
        "label": reg.label, "source": reg.source, "n_region": len(reg.region), "tested_label": reg.tested_label,
        "n_tested": len(reg.tested), "n_pool": len(reg.pool), "pool_share": reg.pool_share,
        "n_patches": n_patches, "largest_patch": largest, "r_centre": rc,
        "max_distance": float(reg.distance.max()), "median_distance": float(np.median(reg.distance)),
    }


def _region_notes(s: Dict[str, Any]) -> List[str]:
    """What limits the reading of this particular result, in words. Independent of the method."""
    notes = []
    if s["source"] == "score":
        notes.append("The region was defined from a score of this dataset. Features related to that score change with "
                     "distance by construction, so read the result as a description, not as a test.")
    elif s["source"] == "column":
        notes.append("The region comes from a 0/1 column. If that column was derived from a score of this dataset (a hotspot, "
                     "for example), features related to that score change with distance by construction: read the result as "
                     "a description then, not as a test.")
    if abs(s["r_centre"]) > 0.5:
        way = "towards the edge" if s["r_centre"] > 0 else "towards the centre"
        notes.append(f"Distance to this region also increases {way} of the section (r = {s['r_centre']:.2f}). Any "
                     "centre-to-edge trend of the tissue would look like a gradient here.")
    return notes


# ---------------------------------------------------------------------------------------------------------------------
# Methods: the exchangeable part
# ---------------------------------------------------------------------------------------------------------------------
@dataclass
class Problem:
    """The input of every method. Y: tested spots x features (raw values), Q: orthonormal basis of [1, covariates]."""
    adata: sc.AnnData
    reg: Region
    Y: np.ndarray
    Q: np.ndarray
    draws: int
    seed: int = 0


@dataclass
class MethodResult:
    """One value per feature. `effect` is signed (> 0: the feature rises away from the region), `p` is two-sided.
    lo / hi: the interval drawn behind the effect in the overview plot. extra: more columns, named in `columns`."""
    effect: np.ndarray
    p: np.ndarray
    lo: Optional[np.ndarray] = None
    hi: Optional[np.ndarray] = None
    extra: Dict[str, np.ndarray] = field(default_factory=dict)
    n_draws: int = 0
    notes: List[str] = field(default_factory=list)


class GradientMethod:
    """Base class of the approaches. Override the texts, `fit` and (for a band in the profile plot) `null_distances`."""
    id = ""
    label = ""
    description = ""
    caveat = ""                           # shown under every result of this method
    draws_label = ""                      # '' = the method has no number of draws to choose
    draws_default = 0
    draws_options: Tuple[int, ...] = ()
    max_spots = MAX_SPOTS
    effect_label = "r"
    effect_info = ""
    interval_label = ""                   # '' = no interval
    p_info = ""
    columns: Tuple[Dict[str, str], ...] = ()   # more table columns: {"key", "label", "info"}; key = a key of `extra`

    def check(self, reg: Region) -> List[str]:
        """Raise GradientError when the method cannot be used for this region; return notes when it is borderline."""
        return []

    def fit(self, pb: Problem) -> MethodResult:
        raise NotImplementedError

    def null_distances(self, adata: sc.AnnData, reg: Region, draws: int, seed: int = 0) -> Optional[np.ndarray]:
        """draws x tested spots: distance maps of the reference distribution, for the profile band. None = no band."""
        return None

    def info(self) -> Dict[str, Any]:
        return {
            "id": self.id, "label": self.label, "description": self.description, "caveat": self.caveat,
            "draws": {"label": self.draws_label, "default": self.draws_default, "options": list(self.draws_options)}
            if self.draws_label else None,
            "effect_label": self.effect_label, "effect_info": self.effect_info, "interval_label": self.interval_label,
            "p_info": self.p_info, "columns": list(self.columns),
        }


def _unit(V: np.ndarray, Q: np.ndarray) -> np.ndarray:
    """Rows of V without the covariates, scaled to length 1: the product of two such rows is a partial correlation."""
    e = scorr.residualise(Q, V)
    return e / np.maximum(np.linalg.norm(e, axis=-1, keepdims=True), 1e-12)


class RandomRegions(GradientMethod):
    """(Partial) Spearman correlation with distance, compared with the r of random compact regions of the same size.
    Another reference for the same correlation only needs its own `null_distances`."""
    id = "rank_region"
    label = "Rank correlation, random regions"
    description = ("Compares the correlation with distance with that of random compact regions of the same size in the same "
                   "section (a random centre spot and its nearest spots). It asks whether this region's position matters, "
                   "compared with any other place in the tissue.")
    caveat = ("p compares the region with random compact regions of the same size in this section. It does not account for "
              "a centre-to-edge trend, for a fragmented region, or for a region defined from the same data. Treat small "
              "p-values as leads for follow-up, and look for the same direction in other sections.")
    draws_label, draws_default, draws_options = "Random regions", 300, (300, 1000)
    effect_label = "r with distance"
    effect_info = ("Spearman correlation between the distance to the region and the feature over the tested spots (partial "
                   "correlation of the ranks when covariates are chosen). Positive = the feature rises away from the "
                   "region, negative = it is highest close to it.")
    interval_label = "5-95 % of the random regions"
    p_info = ("Two-sided empirical p: the share of random regions whose correlation is at least as strong, in "
              "either direction. It cannot get "
              "smaller than 1 / (1 + number of regions).")

    def check(self, reg: Region) -> List[str]:
        text = (f"The region fills {reg.pool_share:.0%} of the spots from which random regions are drawn, so every random "
                "region overlaps it")
        if reg.pool_share > POOL_SHARE_MAX:
            raise GradientError("no_comparison_regions", f"{text} heavily and p would have no meaning. Use a smaller "
                                "region or test other spots.", 422)
        notes = [f"{text}. p is unreliable here."] if reg.pool_share > POOL_SHARE_WARN else []
        n_patches, largest = _patches(reg.xy, reg.region)
        if largest < 0.8:
            notes.append(f"The region consists of {n_patches} separate patches (the largest holds {largest:.0%} of its "
                         "spots). It is compared with single compact areas, so p is less reliable.")
        return notes

    def null_distances(self, adata: sc.AnnData, reg: Region, draws: int, seed: int = 0) -> np.ndarray:
        rng = np.random.default_rng(seed)
        centres = rng.choice(reg.pool, size=min(draws, len(reg.pool)), replace=False)
        members = cKDTree(reg.xy[reg.pool]).query(reg.xy[centres], k=len(reg.region))[1]
        return np.stack([_nearest(reg.xy[reg.pool[m]], reg.xy[reg.tested]) for m in members])

    def fit(self, pb: Problem) -> MethodResult:
        y = _unit(np.apply_along_axis(rankdata, 0, pb.Y).T, pb.Q)              # features x tested spots
        r = (_unit(rankdata(pb.reg.distance)[None, :], pb.Q) @ y.T)[0]
        maps = self.null_distances(pb.adata, pb.reg, pb.draws, pb.seed)
        null = _unit(np.apply_along_axis(rankdata, 1, maps), pb.Q) @ y.T       # draws x features
        p = (1 + (np.abs(null) >= np.abs(r)[None, :] - 1e-12).sum(0)) / (1 + len(null))
        lo, hi = np.percentile(null, BAND, axis=0)
        return MethodResult(effect=r, p=p, lo=lo, hi=hi, n_draws=len(null))


# Moran surrogates of the distance (the null of Group Contrast) are left out on purpose: for randomly placed compact
# regions of the four BRCA sections they called 29-41 % of the features significant at p < 0.05, random regions 3-6 %
# (whole section tested; use_cases/brca/analysis/155_gradient_region_null_calibration.py).
# The first method is the default of the panel and of the routes.
METHODS: Dict[str, GradientMethod] = {m.id: m for m in (RandomRegions(),)}
DEFAULT_METHOD = next(iter(METHODS))


def _method(method: Optional[str], draws: Optional[int], reg: Region) -> Tuple[GradientMethod, int, List[str]]:
    m = METHODS.get(method or DEFAULT_METHOD)
    if m is None:
        raise GradientError("unknown_method", f"Unknown method '{method}'", 422)
    if len(reg.tested) > m.max_spots:
        raise GradientError("too_many_spots", f"{len(reg.tested)} spots to test; '{m.label}' is limited to {m.max_spots}.", 422)
    if m.draws_options:
        draws = int(np.clip(draws or m.draws_default, 100, max(m.draws_options)))
    return m, int(draws or 0), m.check(reg)


# ---------------------------------------------------------------------------------------------------------------------
# What the routes call
# ---------------------------------------------------------------------------------------------------------------------
def gradient_options(adata: sc.AnnData) -> Dict[str, Any]:
    """Groupings, layers and adjustments (those of Group Contrast) plus the 0/1 columns that can be a region and the methods."""
    base = gc.contrast_options(adata)
    flags = ((i, _zero_one_values(adata, i)) for i in scorr.get_feature_catalog(adata).features.values())
    return {k: base[k] for k in ("groupings", "layers", "composition_table", "depth_columns")} | {
        "methods": [m.info() for m in METHODS.values()], "default_method": DEFAULT_METHOD, "n_bins": N_BINS,
        "has_coordinates": "spatial" in adata.obsm,
        "zero_one_columns": [{"id": i["id"], "name": i["name"], "label": i["label"], "n": int((v == 1).sum())}
                             for i, v in flags if v is not None],
    }


def _layer_matrix(adata: sc.AnnData, category: str, rows: np.ndarray, skip: Dict[str, Any]) -> Tuple[str, np.ndarray, List[Dict[str, Any]], List[str]]:
    """(layer label, spots x features, feature infos, names left out). skip: the covariates and the region's own score."""
    catalog = scorr.get_feature_catalog(adata)
    cols, infos, dropped = [], [], []
    if category == gc.GENE_LAYER:
        positions = gc._top_variable_genes(adata, catalog)
        if len(positions) < 2:
            raise GradientError("unknown_layer", "This dataset has no gene expression matrix", 404)
        label = "Gene expression, most variable genes"
        G = gc._gene_columns(adata, positions, rows)
        genes = [str(adata.var_names[i]) for i in positions]
        candidates = [({"id": f"{gc.GENE_LAYER}::{g}", "name": f"Gene: {g}", "symbol": g, "category": gc.GENE_LAYER,
                        "column": g}, G[:, j]) for j, g in enumerate(genes)]
    else:
        cat = catalog.categories.get(category)
        if cat is None or len(cat["ids"]) > gc.MAX_FEATURES:
            raise GradientError("unknown_layer", f"Layer '{category}' is not available", 404)
        label = cat["label"]
        candidates = ((catalog.features[f], np.asarray(scorr.get_feature_vector(adata, catalog.features[f]), dtype=float)[rows])
                      for f in cat["ids"])
    for info, v in candidates:
        covariate = (skip["obsm_key"] and info.get("obsm_key") == skip["obsm_key"]) or info.get("obs_col") in skip["obs_cols"]
        if covariate or info["id"] == skip["feature_id"] or not np.isfinite(v).all() or np.ptp(v) <= 1e-12:
            dropped.append(info["name"])
            continue
        cols.append(v)
        infos.append(info)
    if not cols:
        raise GradientError("no_features", "No feature of this layer varies within the tested spots", 422)
    return label, np.column_stack(cols), infos, dropped


def _bin_sizes(distance: np.ndarray) -> List[int]:
    """Sizes of the distance bins: as equal as possible, but spots with the same distance stay in the same bin. On a spot
    lattice many spots share a distance (all neighbours of a region spot are 1 pitch away), and splitting such a group
    would give neighbouring bins overlapping distance ranges. A tie group larger than a bin (the region itself, at distance
    0, with 'whole section') becomes one bin, so there can be fewer than N_BINS bins."""
    d = np.sort(distance)
    n = len(d)
    ends = np.flatnonzero(np.r_[d[1:] != d[:-1], True]) + 1      # possible cut positions: after the last spot of a tie group
    cuts = []
    for k in range(1, N_BINS):
        c = int(ends[np.argmin(np.abs(ends - k * n / N_BINS))])
        if 0 < c < n and (not cuts or c > cuts[-1]):
            cuts.append(c)
    return list(np.diff([0, *cuts, n]))


def _bins(order: np.ndarray, sizes: List[int]) -> List[np.ndarray]:
    """Split the spots in `order` (near to far; on the last axis) into consecutive bins of the given sizes."""
    return np.split(order, np.cumsum(sizes)[:-1], axis=-1)


def _num(x: Any, digits: int = 6) -> Optional[float]:
    return float(f"{float(x):.{digits}g}") if np.isfinite(x) else None


def compute_gradient(
    adata: sc.AnnData,
    spec: RegionSpec,
    category: str,
    method: Optional[str] = None,
    draws: Optional[int] = None,
    adjust_composition: bool = False,
    adjust_depth: bool = False,
    seed: int = 0,
) -> Dict[str, Any]:
    """Every feature of one layer against the distance to the region."""
    reg = resolve_region(adata, spec)
    m, draws, method_notes = _method(method, draws, reg)

    comp_key = scorr.find_composition_table(adata) if adjust_composition else None
    if adjust_composition and comp_key is None:
        raise GradientError("no_composition", "This dataset has no cell-type composition table to adjust for.", 422)
    depth_cols = scorr.find_depth_columns(adata) if adjust_depth else []
    if adjust_depth and not depth_cols:
        raise GradientError("no_depth", "This dataset has no sequencing-depth column (n_counts / n_genes) to adjust for.", 422)
    Q = scorr.adjustment_basis(adata, composition_key=comp_key, depth_columns=depth_cols or None, rows=reg.tested)

    label, Y, infos, dropped = _layer_matrix(
        adata, category, reg.tested, {"obsm_key": comp_key, "obs_cols": depth_cols, "feature_id": reg.feature_id})
    R = np.apply_along_axis(rankdata, 0, Y)
    left = np.linalg.norm(scorr.residualise(Q, R.T), axis=1)
    keep = left > 1e-8 * np.maximum(np.linalg.norm(R - R.mean(0), axis=0), 1.0)
    dropped += [i["name"] for i, k in zip(infos, keep) if not k]            # fully explained by the covariates
    Y, infos = Y[:, keep], [i for i, k in zip(infos, keep) if k]
    if not infos:
        raise GradientError("no_features", "The covariates explain every feature of this layer", 422)

    res = m.fit(Problem(adata=adata, reg=reg, Y=Y, Q=Q, draws=draws, seed=seed))
    q = gc._bh(res.p)
    bins = _bins(np.argsort(reg.distance, kind="stable"), _bin_sizes(reg.distance))
    near, far = Y[bins[0]].mean(0), Y[bins[-1]].mean(0)
    rows = [{
        "id": info["id"], "name": info["name"], "symbol": info.get("symbol") or info["name"],
        "category": info.get("category"), "obsm_key": info.get("obsm_key"), "column": info.get("column"),
        "obs_col": info.get("obs_col"),
        "near": _num(near[j]), "far": _num(far[j]), "effect": _num(res.effect[j]),
        "lo": None if res.lo is None else _num(res.lo[j]), "hi": None if res.hi is None else _num(res.hi[j]),
        "p": _num(res.p[j]), "q": _num(q[j]), "extra": {k: _num(v[j]) for k, v in res.extra.items()},
    } for j, info in enumerate(infos)]
    rows.sort(key=lambda x: (x["q"] if x["q"] is not None else 2, x["p"] if x["p"] is not None else 2, -abs(x["effect"] or 0)))

    summary = _region_summary(reg)
    return {
        "region": summary, "category": category, "label": label, "method": m.info(), "n_draws": res.n_draws,
        "n_bins": len(bins), "near_range": [_num(reg.distance[bins[0]].min(), 3), _num(reg.distance[bins[0]].max(), 3)],
        "far_range": [_num(reg.distance[bins[-1]].min(), 3), _num(reg.distance[bins[-1]].max(), 3)],
        "p_resolution": 1.0 / (1 + res.n_draws) if res.n_draws else None,
        "adjustment": {
            "composition_applied": bool(comp_key), "composition_table": comp_key,
            "depth_applied": bool(depth_cols), "depth_columns": depth_cols, "n_covariates": int(Q.shape[1] - 1),
        },
        "notes": method_notes + res.notes + _region_notes(summary), "dropped": dropped, "features": rows,
    }


def gradient_profiles(
    adata: sc.AnnData,
    spec: RegionSpec,
    feature_ids: List[str],
    method: Optional[str] = None,
    draws: Optional[int] = None,
    seed: int = 0,
) -> Dict[str, Any]:
    """Mean of some features in up to N_BINS distance bins of nearly equal counts (raw values), with the pointwise range of the method's
    reference maps. Every reference map bins the same spots by its own distances, so the band shows how far a bin leaves
    the overall mean for other positions of the region."""
    ids = list(dict.fromkeys(feature_ids))
    if not ids:
        raise GradientError("no_features", "Give at least one feature", 422)
    if len(ids) > MAX_PROFILE_FEATURES:
        raise GradientError("too_many_features", f"At most {MAX_PROFILE_FEATURES} features per request", 422)
    reg = resolve_region(adata, spec)
    m, draws, _ = _method(method, draws, reg)
    sizes = _bin_sizes(reg.distance)
    bins = _bins(np.argsort(reg.distance, kind="stable"), sizes)
    maps = m.null_distances(adata, reg, draws, seed)
    # every reference map fills bins of the same sizes with its own nearest ... farthest spots
    null_bins = None if maps is None else _bins(np.argsort(maps, axis=1, kind="stable"), sizes)

    features, missing = [], []
    for fid in ids:
        try:
            name, v = _feature_values(adata, fid)
        except GradientError:
            missing.append(fid)
            continue
        v = v[reg.tested]
        item = {"feature_id": fid, "name": name, "overall": _num(v.mean(), 4), "mean": [_num(v[b].mean(), 4) for b in bins],
                "lo": None, "hi": None}
        if null_bins is not None:
            lo, hi = np.percentile(np.stack([v[b].mean(1) for b in null_bins]), BAND, axis=1)
            item["lo"], item["hi"] = [_num(x, 4) for x in lo], [_num(x, 4) for x in hi]
        features.append(item)
    if not features:
        raise GradientError("feature_not_found", "None of these features is in this dataset", 404)
    d = reg.distance
    return {
        "bins": [{"from": _num(d[b].min(), 4), "to": _num(d[b].max(), 4), "mean": _num(d[b].mean(), 4), "n": len(b)} for b in bins],
        "band_label": m.interval_label if null_bins is not None else "", "features": features, "missing": missing,
    }


def gradient_region(adata: sc.AnnData, spec: RegionSpec) -> Dict[str, Any]:
    """The region, the tested spots and their distances, for the panel's distance map. role: 2 region, 1 tested,
    0 neither (a tested region spot, with 'whole section', counts as region)."""
    reg = resolve_region(adata, spec)
    n = len(reg.xy)
    dist = np.full(n, np.nan)
    dist[reg.tested] = reg.distance
    role = np.zeros(n, dtype=int)
    role[reg.tested] = 1
    role[reg.region] = 2
    summary = _region_summary(reg)
    return {
        "region": summary, "notes": _region_notes(summary),
        "x": np.round(reg.xy[:, 0], 2).tolist(), "y": np.round(reg.xy[:, 1], 2).tolist(), "role": role.tolist(),
        "distance": [None if np.isnan(t) else round(float(t), 2) for t in dist],
    }
