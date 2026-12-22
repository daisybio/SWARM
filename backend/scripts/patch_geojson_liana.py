#!/usr/bin/env python3
"""
Add the LIANA ligand-receptor and PROGENy pathway-activity entries of an AnnData to an
existing hexagons.geojson, without rebuilding the GeoJSON.

Why this exists
---------------
`backfill_liana_scores.py` writes the ligand-receptor and pathway tables into the h5ad, and
its docstring says to regenerate the GeoJSON with `visium_to_geojson.py` afterwards. For
pipeline-made datasets (swarm_nextflow result folders, e.g. the GBM sets) a full rebuild is
not safe: their GeoJSONs also carry entries that were patched in later and are not in the
h5ad (e.g. `meta.regulatory_networks` from `backfill_regulatory_networks.py --geojson`). This
script writes only what `visium_to_geojson.py` derives from these two score families, the
same way it does there:

  * ligand-receptor (obsm `ligand_receptor_cosine_similarity`, uns `ligand_receptor_global_scores`):
      - `meta.ligand_receptor_global_scores`: the global table sorted by `cosine_similarity_std`
        (descending), as `DataFrame.to_dict()`
      - `meta.nmf_factors`: the columns of obsm `ligand_receptor_NMF_factors` (pipeline: `ligand_receptor_nmf_factors`)
      - per feature `ligand_receptor_relationships`: the spot's cosine similarity of the top pair
  * pathway activity (obsm `pathway_activity_score_mlm`):
      - `meta.pathway_names`: its columns
      - per feature `pathway_activity`: the spot's score of the first pathway

The per-spot tables themselves are read by the backend from the h5ad (`/obsm/{table}/{column}`),
so the GeoJSON only needs these entries for the tabs to appear. A family that is not in the
h5ad is left alone; one that is already in the GeoJSON is skipped unless `--force`.

Examples
--------
    python3 backend/scripts/patch_geojson_liana.py \\
        --adata backend/data/gbm_at10_4a_dissociated/at10_4a_dissociated_swarm_tool.h5ad \\
        --geojson backend/data/gbm_at10_4a_dissociated/hexagons.geojson --dry-run

    python3 backend/scripts/patch_geojson_liana.py --adata <h5ad> --geojson <geojson> --backup
"""

import argparse
import os
import shutil
import sys

import anndata as ad
import numpy as np
import pandas as pd

try:
    import simplejson as json
except ImportError:  # the backend uses simplejson; plain json needs NaN handled by hand
    import json

FAMILIES = ("ligand_receptor", "pathway_activity")


def _log(message: str) -> None:
    print(f"[patch-geojson-liana] {message}", flush=True)


def _obsm_frame(adata, key: str, liana_group: str | None = None) -> pd.DataFrame | None:
    """obsm table as a DataFrame; wide LIANA tables are stored as arrays with their column
    names in uns['liana_columns'][group] (merge_outputs.py, backfill_liana_scores.py)."""
    if key not in adata.obsm:
        return None
    value = adata.obsm[key]
    if isinstance(value, pd.DataFrame):
        frame = value.copy()
        frame.index = adata.obs_names
        return frame
    columns = None
    if liana_group and "liana_columns" in adata.uns and liana_group in adata.uns["liana_columns"]:
        columns = [str(c) for c in adata.uns["liana_columns"][liana_group]]
    array = np.asarray(value.toarray() if hasattr(value, "toarray") else value)
    if columns is None or len(columns) != array.shape[1]:
        raise SystemExit(f"obsm['{key}'] is an array and uns['liana_columns']['{liana_group}'] does not name its columns")
    return pd.DataFrame(array, index=adata.obs_names, columns=columns)


def _clean(value):
    value = float(value)
    return None if not np.isfinite(value) else value


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--adata", required=True, help="h5ad that holds the scores")
    parser.add_argument("--geojson", required=True, help="hexagons.geojson to update in place")
    parser.add_argument("--families", nargs="*", default=list(FAMILIES), choices=FAMILIES)
    parser.add_argument("--force", action="store_true", help="Rewrite families already in the GeoJSON")
    parser.add_argument("--backup", action="store_true", help="Copy the GeoJSON to <name>.pre-liana before writing")
    parser.add_argument("--dry-run", action="store_true", help="Report and exit")
    args = parser.parse_args()

    adata = ad.read_h5ad(args.adata)
    with open(args.geojson) as fh:
        geo = json.load(fh)
    meta = geo.setdefault("meta", {})
    constant = meta.get("constant_properties") or {}

    props_by_family = {"ligand_receptor": "ligand_receptor_relationships", "pathway_activity": "pathway_activity"}
    values: dict[str, pd.Series] = {}
    meta_updates: dict[str, object] = {}

    for family in args.families:
        prop = props_by_family[family]
        in_geojson = (family == "ligand_receptor" and "ligand_receptor_global_scores" in meta) or (
            family == "pathway_activity" and "pathway_names" in meta
        )
        if in_geojson and not args.force:
            _log(f"{family}: already in the GeoJSON, skipping (--force to rewrite)")
            continue
        if family == "ligand_receptor":
            cos = _obsm_frame(adata, "ligand_receptor_cosine_similarity", "ligand_receptor")
            glob = adata.uns.get("ligand_receptor_global_scores")
            if cos is None or glob is None:
                _log("ligand_receptor: not in the h5ad, skipping")
                continue
            glob = glob if isinstance(glob, pd.DataFrame) else pd.DataFrame(glob)
            glob = glob.sort_values("cosine_similarity_std", ascending=False)
            top = str(glob.index[0])
            values[prop] = cos[top]
            meta_updates["ligand_receptor_global_scores"] = glob.to_dict()
            # pipeline-made h5ads store it as ligand_receptor_nmf_factors (merge_outputs lower-cases file names)
            nmf = _obsm_frame(adata, "ligand_receptor_NMF_factors")
            if nmf is None:
                nmf = _obsm_frame(adata, "ligand_receptor_nmf_factors")
            if nmf is not None:
                meta_updates["nmf_factors"] = [str(c) for c in nmf.columns]
            _log(f"ligand_receptor: {cos.shape[1]} pairs, top by cosine_similarity_std = {top}, "
                 f"{0 if nmf is None else nmf.shape[1]} NMF factors")
        else:
            score = _obsm_frame(adata, "pathway_activity_score_mlm")
            if score is None:
                _log("pathway_activity: not in the h5ad, skipping")
                continue
            values[prop] = score.iloc[:, 0]
            meta_updates["pathway_names"] = [str(c) for c in score.columns]
            _log(f"pathway_activity: {score.shape[1]} pathways")

    if not values:
        _log("nothing to write")
        return 0

    features = geo.get("features", [])
    missing = 0
    for feature in features:
        properties = feature.setdefault("properties", {})
        barcode = properties.get("barcode")
        for prop, series in values.items():
            if barcode in series.index:
                properties[prop] = _clean(series.loc[barcode])
            else:
                properties[prop] = None
                missing += 1
    for prop in values:
        constant.pop(prop, None)  # now per feature (geojson_compaction moved constant ones to meta)
    meta.update(meta_updates)
    _log(f"{len(features)} features updated ({missing} property values without a matching barcode)")

    if args.dry_run:
        _log("dry run, nothing written")
        return 0
    if args.backup:
        backup = args.geojson + ".pre-liana"
        if os.path.exists(backup):
            _log(f"backup exists, leaving it: {backup}")
        else:
            shutil.copy2(args.geojson, backup)
            _log(f"backup: {backup}")
    tmp = args.geojson + ".tmp"
    with open(tmp, "w") as fh:
        if json.__name__ == "simplejson":
            json.dump(geo, fh, ignore_nan=True)
        else:
            json.dump(geo, fh)
    os.replace(tmp, args.geojson)
    _log(f"written {args.geojson}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
